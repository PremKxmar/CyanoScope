"""Multiple sequence alignment by progressive profile alignment.

The original version of this project used *star alignment*: pick the sequence with
the best summed pairwise score, align everything else to it, done. That has two
serious problems. It forces every sequence through one arbitrary centre, so two
closely related sequences are aligned to each other only indirectly; and gaps
introduced by a later pairwise alignment were never propagated back into the
earlier ones, so the "alignment" was not even column-consistent.

Progressive alignment (the Feng-Doolittle / CLUSTAL strategy) fixes both. It
builds a guide tree, then aligns along it from the closest pairs outward,
carrying whole *profiles* forward so that "once a gap, always a gap" -- a gap
opened early is preserved as later sequences join. Aligning similar sequences
first also means the hardest, least reliable comparisons are made last, when a
profile already summarises what the conserved columns look like.

Star alignment is kept available for comparison, since seeing the difference is
the point.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
import numpy.typing as npt

from .alphabet import GAP, PROFILE_ALPHABET, encode
from .pairwise import align_scored, score
from .scoring import AlignmentParams
from .sketch import DEFAULT_K, jaccard, sketch
from .tree import Clade, neighbor_joining, upgma

Method = Literal["progressive", "star"]


@dataclass(slots=True)
class MSA:
    """A multiple sequence alignment: equal-length gapped rows plus their names."""

    names: list[str]
    rows: list[str]
    score: float
    guide_tree: Clade | None = None
    method: Method = "progressive"

    def __post_init__(self) -> None:
        lengths = {len(r) for r in self.rows}
        if len(lengths) > 1:
            raise ValueError(f"alignment rows have differing lengths: {sorted(lengths)}")

    @property
    def length(self) -> int:
        return len(self.rows[0]) if self.rows else 0

    @property
    def depth(self) -> int:
        return len(self.rows)

    def column(self, i: int) -> str:
        return "".join(row[i] for row in self.rows)

    def counts(self) -> npt.NDArray[np.int64]:
        """``(length, 5)`` matrix of A, C, G, T and gap counts per column."""
        codes = np.vstack([encode(row) for row in self.rows])
        out = np.zeros((self.length, 5), dtype=np.int64)
        for base in range(4):
            out[:, base] = (codes == base).sum(axis=0)
        out[:, 4] = (codes == GAP).sum(axis=0)
        return out

    def frequencies(self, pseudocount: float = 0.0) -> npt.NDArray[np.float64]:
        """``(length, 4)`` base frequencies per column, gaps excluded."""
        counts = self.counts()[:, :4].astype(np.float64) + pseudocount
        totals = counts.sum(axis=1, keepdims=True)
        totals[totals == 0] = 1.0
        return counts / totals

    def consensus(self, threshold: float = 0.5) -> str:
        """Most common base per column; ``N`` where no base reaches ``threshold``."""
        freqs = self.frequencies()
        gap_frac = self.counts()[:, 4] / self.depth
        out = []
        for i in range(self.length):
            if gap_frac[i] > 0.5:
                out.append("-")
                continue
            best = int(np.argmax(freqs[i]))
            out.append(PROFILE_ALPHABET[best] if freqs[i, best] >= threshold else "N")
        return "".join(out)

    def sum_of_pairs(self, params: AlignmentParams | None = None) -> float:
        """Sum-of-pairs score: every pair of rows, every column.

        The standard objective for judging an MSA. Computed here from the column
        base counts rather than by looping over pairs, so it stays fast as depth grows.
        """
        params = params or AlignmentParams()
        counts = self.counts()
        total = 0.0
        sub = params.matrix
        for i in range(self.length):
            col = counts[i]
            for a in range(4):
                if not col[a]:
                    continue
                total += sub[a, a] * col[a] * (col[a] - 1) / 2.0
                for b in range(a + 1, 4):
                    total += sub[a, b] * col[a] * col[b]
            # A gap opposite a residue costs one gap-open equivalent; gap/gap is free.
            total -= params.gap_open * col[4] * (self.depth - col[4])
        return float(total)

    def to_fasta(self, width: int = 60) -> str:
        out = []
        for name, row in zip(self.names, self.rows, strict=True):
            out.append(f">{name}")
            for i in range(0, len(row), width):
                out.append(row[i : i + width])
        return "\n".join(out) + "\n"

    def to_clustal(self, width: int = 60) -> str:
        """CLUSTAL-format block view with a conservation line."""
        label = max((len(n) for n in self.names), default=6)
        cons = []
        counts = self.counts()
        for i in range(self.length):
            col = counts[i]
            cons.append(
                "*"
                if col[:4].max() == self.depth
                else ":"
                if col[:4].max() >= self.depth * 0.7
                else " "
            )
        conservation = "".join(cons)
        out = ["CLUSTAL W (cyanoscope) multiple sequence alignment", ""]
        for start in range(0, self.length, width):
            for name, row in zip(self.names, self.rows, strict=True):
                out.append(f"{name[:label]:<{label}} {row[start : start + width]}")
            out.append(f"{'':<{label}} {conservation[start : start + width]}")
            out.append("")
        return "\n".join(out)


def _profile(rows: list[str], params: AlignmentParams) -> npt.NDArray[np.float64]:
    """``(length, 5)`` column frequency matrix over A, C, G, T and gap."""
    codes = np.vstack([encode(row) for row in rows])
    length = codes.shape[1]
    prof = np.zeros((length, 5), dtype=np.float64)
    for base in range(4):
        prof[:, base] = (codes == base).sum(axis=0)
    prof[:, 4] = (codes == GAP).sum(axis=0)
    # Ambiguous bases contribute nothing rather than being forced into a base.
    totals = prof.sum(axis=1, keepdims=True)
    totals[totals == 0] = 1.0
    return prof / totals


def align_profiles(
    left: list[str],
    right: list[str],
    params: AlignmentParams | None = None,
) -> tuple[list[str], list[str], float]:
    """Align two already-aligned blocks against each other.

    Column-versus-column similarity is the expected substitution score under the
    two columns' base distributions,

    .. math:: s(u, v) = \\sum_{a,b} f_u(a)\\, f_v(b)\\, S_{ab}

    which is a single matrix product over all column pairs. The gap channel is
    excluded from the product and instead damps the score in proportion to how
    gappy the columns already are, so the aligner does not treat an all-gap column
    as a strong match to another all-gap column.
    """
    params = params or AlignmentParams()
    pl, pr = _profile(left, params), _profile(right, params)
    sub = np.asarray(params.matrix[:4, :4])
    grid = pl[:, :4] @ sub @ pr[:, :4].T
    occupancy = np.outer(1.0 - pl[:, 4], 1.0 - pr[:, 4])
    grid = grid * occupancy

    _, runs = align_scored(grid, params, mode="global")
    out_left = ["" for _ in left]
    out_right = ["" for _ in right]
    i = j = 0
    for op, length in runs:
        if op == "M":
            for r, row in enumerate(left):
                out_left[r] += row[i : i + length]
            for r, row in enumerate(right):
                out_right[r] += row[j : j + length]
            i += length
            j += length
        elif op == "I":
            for r, row in enumerate(left):
                out_left[r] += row[i : i + length]
            for r in range(len(right)):
                out_right[r] += "-" * length
            i += length
        else:
            for r in range(len(left)):
                out_left[r] += "-" * length
            for r, row in enumerate(right):
                out_right[r] += row[j : j + length]
            j += length
    return out_left, out_right, 0.0


def kmer_distance_matrix(seqs: list[str], k: int = 8) -> npt.NDArray[np.float64]:
    """Fast approximate distances from shared k-mer content, for the guide tree.

    The guide tree only decides *merge order*, so it does not need alignment-grade
    distances -- and computing O(n^2) full alignments just to decide what to align
    would defeat the purpose. k=8 is small enough to stay sensitive on short genes.
    """
    sketches = [sketch(s, name=str(i), k=min(k, DEFAULT_K), size=2000) for i, s in enumerate(seqs)]
    n = len(seqs)
    d = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            similarity = jaccard(sketches[i], sketches[j])
            d[i, j] = d[j, i] = 1.0 - similarity
    return d


def alignment_distance_matrix(
    seqs: list[str], params: AlignmentParams | None = None
) -> npt.NDArray[np.float64]:
    """Exact pairwise distances from global alignment scores.

    Converts each score to a distance by normalising against the self-alignment
    scores, which keeps the matrix well behaved when sequences differ in length.
    """
    params = params or AlignmentParams()
    n = len(seqs)
    self_scores = [score(s, s, params, mode="global") for s in seqs]
    d = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            s_ij = score(seqs[i], seqs[j], params, mode="global")
            denominator = max((self_scores[i] + self_scores[j]) / 2.0, 1e-9)
            d[i, j] = d[j, i] = max(0.0, 1.0 - s_ij / denominator)
    return d


def align(
    seqs: list[str],
    names: list[str] | None = None,
    params: AlignmentParams | None = None,
    *,
    method: Method = "progressive",
    guide: Literal["nj", "upgma"] = "upgma",
    exact_distances: bool = False,
) -> MSA:
    """Align many sequences.

    :param method: ``progressive`` (default) or ``star`` for the naive centre-star
        algorithm, kept so the two can be compared directly.
    :param guide: clustering used for the guide tree. UPGMA is the CLUSTAL default
        and is the better choice *here* -- merge order is all that matters and its
        strictly nested clusters map directly onto the merge schedule.
    :param exact_distances: build the guide tree from full alignments instead of
        k-mer similarity. Slower and rarely changes the result.
    """
    params = params or AlignmentParams()
    if len(seqs) < 2:
        raise ValueError("need at least two sequences to align")
    if any(not s for s in seqs):
        raise ValueError("cannot align an empty sequence")
    names = names or [f"seq{i + 1}" for i in range(len(seqs))]
    if len(names) != len(seqs):
        raise ValueError(f"got {len(names)} names for {len(seqs)} sequences")

    if method == "star":
        return _star_align(seqs, names, params)

    d = alignment_distance_matrix(seqs, params) if exact_distances else kmer_distance_matrix(seqs)
    tree = upgma(d, names) if guide == "upgma" else neighbor_joining(d, names)

    index = {name: i for i, name in enumerate(names)}
    blocks = _merge(tree, seqs, index, params)
    ordered_names, rows = zip(*blocks, strict=True) if blocks else ((), ())

    msa = MSA(
        names=list(ordered_names),
        rows=list(rows),
        score=0.0,
        guide_tree=tree,
        method="progressive",
    )
    msa.score = msa.sum_of_pairs(params)
    return msa


def _merge(
    node: Clade,
    seqs: list[str],
    index: dict[str, int],
    params: AlignmentParams,
) -> list[tuple[str, str]]:
    """Post-order walk of the guide tree, returning (name, gapped row) pairs."""
    if node.is_leaf:
        assert node.name is not None
        return [(node.name, seqs[index[node.name]])]
    blocks = [_merge(child, seqs, index, params) for child in node.children]
    merged = blocks[0]
    for nxt in blocks[1:]:
        left_rows = [row for _, row in merged]
        right_rows = [row for _, row in nxt]
        new_left, new_right, _ = align_profiles(left_rows, right_rows, params)
        merged = [(name, row) for (name, _), row in zip(merged, new_left, strict=True)] + [
            (name, row) for (name, _), row in zip(nxt, new_right, strict=True)
        ]
    return merged


def _star_align(seqs: list[str], names: list[str], params: AlignmentParams) -> MSA:
    """Centre-star alignment, retained for comparison against progressive alignment.

    Picks the sequence with the highest summed similarity as the centre, aligns
    every other sequence to it, then merges by propagating each pairwise alignment's
    centre gaps into all previously merged rows -- the step the original naive
    implementation of this project omitted, which is why its output columns did
    not line up.
    """
    from .pairwise import align as pairwise_align

    n = len(seqs)
    sums = np.zeros(n)
    scores: dict[tuple[int, int], float] = {}
    for i in range(n):
        for j in range(i + 1, n):
            s = score(seqs[i], seqs[j], params, mode="global")
            scores[i, j] = s
            sums[i] += s
            sums[j] += s
    centre = int(np.argmax(sums))

    merged_centre = seqs[centre]
    others: list[tuple[int, str]] = []
    for i in range(n):
        if i == centre:
            continue
        aln = pairwise_align(seqs[centre], seqs[i], params, mode="global")
        merged_centre, others = _propagate(
            merged_centre, others, aln.query_aligned, aln.target_aligned, i
        )

    rows_by_index = {centre: merged_centre}
    for i, row in others:
        rows_by_index[i] = row
    width = len(merged_centre)
    rows = [rows_by_index[i].ljust(width, "-") for i in range(n)]
    msa = MSA(names=names, rows=rows, score=0.0, guide_tree=None, method="star")
    msa.score = msa.sum_of_pairs(params)
    return msa


def _propagate(
    merged_centre: str,
    others: list[tuple[int, str]],
    new_centre: str,
    new_other: str,
    other_index: int,
) -> tuple[str, list[tuple[int, str]]]:
    """Merge a fresh centre-vs-other alignment into the accumulated block."""
    out_centre: list[str] = []
    out_existing: list[list[str]] = [[] for _ in others]
    out_new: list[str] = []
    i = j = 0  # cursors into merged_centre and new_centre
    while i < len(merged_centre) or j < len(new_centre):
        old_gap = i < len(merged_centre) and merged_centre[i] == "-"
        new_gap = j < len(new_centre) and new_centre[j] == "-"
        if old_gap and not new_gap:
            out_centre.append("-")
            for r, (_, row) in enumerate(others):
                out_existing[r].append(row[i] if i < len(row) else "-")
            out_new.append("-")
            i += 1
        elif new_gap and not old_gap:
            out_centre.append("-")
            for r in range(len(others)):
                out_existing[r].append("-")
            out_new.append(new_other[j])
            j += 1
        else:
            if i < len(merged_centre):
                out_centre.append(merged_centre[i])
                for r, (_, row) in enumerate(others):
                    out_existing[r].append(row[i] if i < len(row) else "-")
            if j < len(new_centre):
                out_new.append(new_other[j])
            i += 1
            j += 1
    updated = [(idx, "".join(out_existing[r])) for r, (idx, _) in enumerate(others)]
    updated.append((other_index, "".join(out_new)))
    return "".join(out_centre), updated

"""Seed-and-extend homology search: find a gene inside a genome.

Full dynamic programming between a 1.5 kb gene and a 6.4 Mbp genome is ~10^10
cells. The BLAST insight is that homologous regions almost always share exact
short words, so you can find *candidate* loci with a hash lookup and pay for
dynamic programming only inside a few kilobases around each candidate.

The pipeline here is the classic one:

1. index every k-mer of the (small) query;
2. stream the (large) target, collecting seed hits;
3. bin hits by diagonal ``target_pos - query_pos``, since a gap-free homology
   lies on a single diagonal and an indel merely shifts it;
4. keep diagonal clusters carrying enough seeds to beat chance;
5. run exact Gotoh local alignment in a window around each cluster;
6. score the survivors with Karlin-Altschul statistics.

Unlike BLAST this reports the *optimal* local alignment within each window --
the heuristic is only in choosing where to look, not in what is reported there.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass

import numpy as np

from .alphabet import reverse_complement
from .kmers import encode_kmers
from .pairwise import Alignment, align
from .scoring import AlignmentParams
from .stats import KarlinAltschul, calibrate_gapped

#: Seed length. 11 gives ~0.7 chance hits per query word in a 3 Mbp genome
#: (4^11 = 4.2e6), which keeps the candidate list short without missing homology
#: at the ~70-75% identity typical between cyanobacterial genera.
DEFAULT_SEED_K = 11

#: Diagonals within this many bases are pooled, so an indel does not split a hit.
DIAGONAL_TOLERANCE = 32

#: Extra context aligned either side of a seed cluster.
WINDOW_MARGIN = 200


@dataclass(frozen=True, slots=True)
class Hit:
    """One high-scoring segment pair between query and target."""

    alignment: Alignment
    target_start: int
    """Start of the aligned region in the *original* target, 0-based."""
    target_end: int
    query_start: int
    query_end: int
    strand: str
    """``'+'`` or ``'-'``; ``'-'`` means the query matches the reverse complement."""
    score: float
    bit_score: float
    e_value: float
    identity: float
    seeds: int
    """Number of exact seed matches supporting this locus."""

    @property
    def length(self) -> int:
        return self.alignment.length


def _seed_index(query: str, k: int) -> dict[int, list[int]]:
    """Map each query k-mer code to the positions where it occurs."""
    codes, valid = encode_kmers(query, k, canonical=False)
    index: dict[int, list[int]] = defaultdict(list)
    for pos in np.flatnonzero(valid):
        index[int(codes[pos])].append(int(pos))
    return index


def _cluster_diagonals(
    query: str,
    target: str,
    k: int,
    max_clusters: int,
) -> list[tuple[int, int, int]]:
    """Return ``(target_lo, target_hi, seed_count)`` for promising diagonal bands."""
    index = _seed_index(query, k)
    if not index:
        return []
    t_codes, t_valid = encode_kmers(target, k, canonical=False)
    if t_codes.size == 0:
        return []

    # Bucket seeds by coarse diagonal so an indel of up to DIAGONAL_TOLERANCE
    # keeps its hits together.
    buckets: dict[int, list[int]] = defaultdict(list)
    for t_pos in np.flatnonzero(t_valid):
        hits = index.get(int(t_codes[t_pos]))
        if not hits:
            continue
        tp = int(t_pos)
        for q_pos in hits:
            buckets[(tp - q_pos) // DIAGONAL_TOLERANCE].append(tp)

    if not buckets:
        return []

    # Merge each bucket with its neighbours: a homology straddling a bucket
    # boundary would otherwise be counted twice at half strength.
    merged: dict[int, list[int]] = defaultdict(list)
    for diag, positions in buckets.items():
        merged[diag].extend(positions)
        merged[diag].extend(buckets.get(diag + 1, ()))

    ranked = sorted(merged.items(), key=lambda kv: len(kv[1]), reverse=True)
    clusters: list[tuple[int, int, int]] = []
    claimed: list[tuple[int, int]] = []
    for _diag, positions in ranked:
        if len(clusters) >= max_clusters:
            break
        lo = max(0, min(positions) - WINDOW_MARGIN)
        hi = min(len(target), max(positions) + k + WINDOW_MARGIN)
        if any(lo < c_hi and hi > c_lo for c_lo, c_hi in claimed):
            continue  # already covered by a stronger cluster
        clusters.append((lo, hi, len(positions)))
        claimed.append((lo, hi))
    return clusters


def search(
    query: str,
    target: str,
    params: AlignmentParams | None = None,
    *,
    k: int = DEFAULT_SEED_K,
    max_hits: int = 10,
    min_seeds: int = 3,
    e_cutoff: float = 1e-3,
    min_identity: float = 0.65,
    both_strands: bool = True,
    calibrate: bool = True,
) -> list[Hit]:
    """Find occurrences of ``query`` within ``target``.

    :param min_seeds: a locus needs this many exact k-mer matches to be aligned.
        Raising it trades sensitivity for speed.
    :param e_cutoff: discard alignments expected to occur this often by chance.
    :param min_identity: discard alignments below this fraction of identical
        columns. This is not redundant with ``e_cutoff``: a lenient nucleotide
        matrix such as EDNAFULL (+5/-4) scores a long, gap-riddled, ~40%-identity
        path highly enough to clear any E-value threshold, because the ungapped
        Karlin-Altschul parameters underestimate what gapped alignment can reach
        by chance. Percent identity is the check that actually rejects those.
    :param both_strands: also search the reverse complement, which is required
        for genes -- roughly half of any bacterial genome's genes are on the
        minus strand.
    :param calibrate: fit gapped Gumbel parameters by simulation
        (:func:`~cyanoscope.core.stats.calibrate_gapped`) instead of using the
        optimistic ungapped ones. Cached per scoring scheme.

    >>> genome = "TTTTTT" + "ACGTACGTGGCATTACCGTAAGCTT" * 4 + "GGGGGG"
    >>> hits = search("ACGTACGTGGCATTACCGTAAGCTT", genome, k=8, min_seeds=1)
    >>> hits[0].identity == 1.0
    True
    """
    params = params or AlignmentParams()
    if not query or not target:
        raise ValueError("both sequences must be non-empty")
    if len(query) < k:
        raise ValueError(f"query ({len(query)} bp) is shorter than the seed length k={k}")

    stats = calibrate_gapped(params) if calibrate else KarlinAltschul.for_params(params)
    search_space = len(query) * len(target)
    hits: list[Hit] = []

    strands: list[tuple[str, str]] = [("+", query)]
    if both_strands:
        strands.append(("-", reverse_complement(query)))

    for strand, q in strands:
        for lo, hi, n_seeds in _cluster_diagonals(q, target, k, max_clusters=max_hits * 3):
            if n_seeds < min_seeds:
                continue
            window = target[lo:hi]
            if not window:
                continue
            aln = align(q, window, params, mode="local")
            if aln.length == 0 or aln.identity < min_identity:
                continue
            e = stats.e_value(aln.score, search_space)
            if e > e_cutoff:
                continue
            hits.append(
                Hit(
                    alignment=aln,
                    target_start=lo + aln.target_start,
                    target_end=lo + aln.target_end,
                    query_start=aln.query_start,
                    query_end=aln.query_end,
                    strand=strand,
                    score=aln.score,
                    bit_score=stats.bit_score(aln.score),
                    e_value=e,
                    identity=aln.identity,
                    seeds=n_seeds,
                )
            )

    hits.sort(key=lambda h: h.score, reverse=True)
    return _drop_overlaps(hits)[:max_hits]


def _drop_overlaps(hits: list[Hit]) -> list[Hit]:
    """Keep the best hit at each locus; the same region often surfaces on both strands."""
    kept: list[Hit] = []
    for hit in hits:
        if any(hit.target_start < k.target_end and hit.target_end > k.target_start for k in kept):
            continue
        kept.append(hit)
    return kept


def extract(
    query: str, target: str, params: AlignmentParams | None = None, **kwargs: object
) -> str | None:
    """Return the region of ``target`` homologous to ``query``, or None if absent.

    This is how marker genes are pulled out of an unannotated genome: give it a
    reference 16S rRNA or *psbA* sequence and it returns this genome's copy, on
    the correct strand and trimmed to the aligned extent.
    """
    hits = search(query, target, params, **kwargs)  # type: ignore[arg-type]
    if not hits:
        return None
    best = hits[0]
    region = target[best.target_start : best.target_end]
    return reverse_complement(region) if best.strand == "-" else region

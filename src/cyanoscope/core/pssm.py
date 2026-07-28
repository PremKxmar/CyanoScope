"""Position-specific scoring matrices, information content and motif scanning.

A PSSM turns an alignment of known sites into a scorer for unknown sequence. The
two things that make one usable rather than merely plausible are pseudocounts --
without them, any base unobserved in a shallow alignment gets a log-odds score of
negative infinity and vetoes otherwise perfect matches -- and a score threshold
derived from the actual null distribution rather than guessed.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

from .alphabet import PROFILE_ALPHABET, encode, is_canonical

#: Uniform background. Override with the host genome's real composition: at 31% GC
#: in *Prochlorococcus*, assuming 0.25 each systematically overstates how surprising
#: an AT-rich motif is.
UNIFORM_BACKGROUND = np.full(4, 0.25)


@dataclass(slots=True)
class PSSM:
    """A position-specific scoring matrix over A, C, G, T."""

    counts: npt.NDArray[np.float64]
    """``(width, 4)`` observed base counts per position."""
    log_odds: npt.NDArray[np.float64]
    """``(width, 4)`` log2 scores versus the background."""
    background: npt.NDArray[np.float64]
    pseudocount: float
    n_sites: int

    @property
    def width(self) -> int:
        return int(self.log_odds.shape[0])

    @property
    def probabilities(self) -> npt.NDArray[np.float64]:
        """``(width, 4)`` smoothed base probabilities per position."""
        smoothed = self.counts + self.pseudocount
        return smoothed / smoothed.sum(axis=1, keepdims=True)

    def information_content(self) -> npt.NDArray[np.float64]:
        """Information content per position, in bits.

        .. math:: IC_i = \\sum_a p_{ia}\\log_2\\frac{p_{ia}}{b_a}

        This is the height of a sequence-logo column: 2 bits for a position fixed
        to one base under a uniform background, 0 for one that carries no
        preference at all.
        """
        p = self.probabilities
        with np.errstate(divide="ignore", invalid="ignore"):
            terms = p * np.log2(p / self.background)
        return np.nan_to_num(terms).sum(axis=1)

    def total_information(self) -> float:
        """Total bits across the motif -- roughly how specific it is overall."""
        return float(self.information_content().sum())

    def consensus(self) -> str:
        """Highest-scoring base at each position."""
        return "".join(PROFILE_ALPHABET[i] for i in np.argmax(self.log_odds, axis=1))

    def degenerate_consensus(self) -> str:
        """IUPAC consensus, collapsing positions with no single dominant base.

        More honest than a plain consensus: ``W`` says "A or T here" instead of
        arbitrarily picking whichever was marginally more common.
        """
        codes = {
            "A": "A",
            "C": "C",
            "G": "G",
            "T": "T",
            "AG": "R",
            "CT": "Y",
            "CG": "S",
            "AT": "W",
            "GT": "K",
            "AC": "M",
            "CGT": "B",
            "AGT": "D",
            "ACT": "H",
            "ACG": "V",
            "ACGT": "N",
        }
        out = []
        for row in self.probabilities:
            order = np.argsort(row)[::-1]
            if row[order[0]] >= 0.6:
                out.append(PROFILE_ALPHABET[order[0]])
            elif row[order[0]] + row[order[1]] >= 0.75:
                pair = "".join(sorted(PROFILE_ALPHABET[i] for i in order[:2]))
                out.append(codes.get(pair, "N"))
            else:
                trio = "".join(sorted(PROFILE_ALPHABET[i] for i in order[:3]))
                out.append(codes.get(trio, "N"))
        return "".join(out)

    def logo_data(self) -> list[dict[str, object]]:
        """Per-position letter heights for rendering a sequence logo in the UI.

        Each letter's height is its probability scaled by the column's information
        content, which is what makes a logo readable: tall stacks are constrained
        positions, and within a stack the tallest letter is the preferred base.
        """
        ic = self.information_content()
        p = self.probabilities
        out: list[dict[str, object]] = []
        for i in range(self.width):
            letters = sorted(
                ({"base": PROFILE_ALPHABET[j], "height": float(p[i, j] * ic[i])} for j in range(4)),
                key=lambda d: d["height"],  # type: ignore[arg-type,return-value]
            )
            out.append({"position": i + 1, "bits": float(ic[i]), "letters": letters})
        return out

    def score_sequence(self, seq: str) -> npt.NDArray[np.float64]:
        """Score every window of ``seq``, returning one value per start position.

        Windows containing an ambiguous base score ``-inf`` so they can never be
        reported as hits.
        """
        codes = encode(seq)
        n = len(codes) - self.width + 1
        if n <= 0:
            return np.empty(0, dtype=np.float64)
        scores = np.zeros(n, dtype=np.float64)
        valid = np.ones(n, dtype=bool)
        for offset in range(self.width):
            column = codes[offset : offset + n]
            ok = is_canonical(column)
            scores += np.where(ok, self.log_odds[offset][np.where(ok, column, 0)], 0.0)
            valid &= ok
        return np.where(valid, scores, -np.inf)

    def max_score(self) -> float:
        return float(self.log_odds.max(axis=1).sum())

    def min_score(self) -> float:
        return float(self.log_odds.min(axis=1).sum())

    def score_threshold(
        self, p_value: float = 1e-4, samples: int = 200_000, seed: int = 0
    ) -> float:
        """Score cutoff achieving a given per-position false-positive rate.

        Estimated by sampling the null: draw random windows from the background and
        take the appropriate quantile. Sampling rather than the exact dynamic
        programming over the score lattice, because at this width the difference is
        far below the uncertainty in the background model itself.
        """
        rng = np.random.default_rng(seed)
        draws = rng.choice(4, size=(samples, self.width), p=self.background)
        totals = self.log_odds[np.arange(self.width), draws].sum(axis=1)
        return float(np.quantile(totals, 1.0 - p_value))

    def as_dict(self) -> dict[str, object]:
        return {
            "width": self.width,
            "n_sites": self.n_sites,
            "consensus": self.consensus(),
            "degenerate_consensus": self.degenerate_consensus(),
            "total_information_bits": round(self.total_information(), 4),
            "information_content": [round(float(x), 4) for x in self.information_content()],
            "log_odds": [[round(float(v), 4) for v in row] for row in self.log_odds],
            "probabilities": [[round(float(v), 4) for v in row] for row in self.probabilities],
            "alphabet": list(PROFILE_ALPHABET),
        }


@dataclass(frozen=True, slots=True)
class MotifHit:
    """One above-threshold match of a PSSM against a sequence."""

    position: int
    strand: str
    score: float
    sequence: str

    @property
    def end(self) -> int:
        return self.position + len(self.sequence)


def build(
    sites: list[str],
    *,
    background: npt.NDArray[np.float64] | None = None,
    pseudocount: float | None = None,
) -> PSSM:
    """Build a PSSM from equal-length aligned sites.

    :param pseudocount: defaults to ``sqrt(n_sites)`` spread over the four bases,
        the standard Lawrence/Liu choice. It matters most exactly where naive
        counting fails -- a shallow alignment, where a base absent from five
        examples is not evidence that it is forbidden.

    >>> p = build(["ACGT", "ACGT", "ACGA"])
    >>> p.consensus()
    'ACGT'
    """
    if not sites:
        raise ValueError("need at least one site to build a PSSM")
    widths = {len(s) for s in sites}
    if len(widths) != 1:
        raise ValueError(f"all sites must be the same length; got {sorted(widths)}")
    width = widths.pop()
    if width == 0:
        raise ValueError("sites must be non-empty")

    bg = UNIFORM_BACKGROUND if background is None else np.asarray(background, dtype=np.float64)
    if bg.shape != (4,) or abs(bg.sum() - 1.0) > 1e-6:
        raise ValueError("background must be four probabilities summing to 1")

    codes = np.vstack([encode(s) for s in sites])
    counts = np.zeros((width, 4), dtype=np.float64)
    for base in range(4):
        counts[:, base] = (codes == base).sum(axis=0)

    pc = float(np.sqrt(len(sites))) / 4.0 if pseudocount is None else pseudocount
    smoothed = counts + pc
    probs = smoothed / smoothed.sum(axis=1, keepdims=True)
    with np.errstate(divide="ignore"):
        log_odds = np.log2(probs / bg)

    return PSSM(counts=counts, log_odds=log_odds, background=bg, pseudocount=pc, n_sites=len(sites))


def from_alignment(rows: list[str], min_occupancy: float = 0.5, **kwargs: object) -> PSSM:
    """Build a PSSM from an MSA, dropping columns that are mostly gaps.

    Gappy columns are alignment uncertainty, not motif structure; keeping them
    would dilute the information content with positions that mean nothing.
    """
    if not rows:
        raise ValueError("need at least one aligned row")
    depth = len(rows)
    width = len(rows[0])
    keep = [i for i in range(width) if sum(1 for r in rows if r[i] != "-") / depth >= min_occupancy]
    if not keep:
        raise ValueError(f"no column reaches {min_occupancy:.0%} occupancy; lower min_occupancy")
    sites = ["".join(r[i] for i in keep) for r in rows]
    return build(sites, **kwargs)  # type: ignore[arg-type]


def scan(
    matrix: PSSM,
    seq: str,
    *,
    threshold: float | None = None,
    p_value: float = 1e-4,
    both_strands: bool = True,
    max_hits: int = 1000,
) -> list[MotifHit]:
    """Find motif occurrences in a sequence.

    :param threshold: absolute score cutoff. If omitted, derived from ``p_value``
        via :meth:`PSSM.score_threshold`.
    """
    from .alphabet import reverse_complement

    cutoff = matrix.score_threshold(p_value) if threshold is None else threshold
    hits: list[MotifHit] = []

    for strand, target in (
        (("+", seq), ("-", reverse_complement(seq))) if both_strands else (("+", seq),)
    ):
        scores = matrix.score_sequence(target)
        for idx in np.flatnonzero(scores >= cutoff):
            pos = int(idx)
            window = target[pos : pos + matrix.width]
            genome_pos = pos if strand == "+" else len(seq) - pos - matrix.width
            hits.append(
                MotifHit(
                    position=genome_pos, strand=strand, score=float(scores[pos]), sequence=window
                )
            )

    hits.sort(key=lambda h: h.score, reverse=True)
    return hits[:max_hits]

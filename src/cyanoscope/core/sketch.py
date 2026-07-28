"""MinHash sketching, Mash distance and average nucleotide identity.

This is the module that makes whole-genome comparison tractable. Dynamic
programming between two 4 Mbp genomes is ~1.6e13 cells -- not happening. A MinHash
sketch reduces each genome to a few thousand 64-bit hashes; comparing two sketches
is a linear merge, and the resulting Jaccard estimate converts analytically to
a mutation rate (Ondov et al., *Genome Biology* 2016).

The whole 5-genome panel sketches and compares in a couple of seconds, which is
what makes the phylogeny in this project honest: it is built from the entire
genome rather than from an arbitrary prefix.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

from .kmers import encode_kmers

#: Default k. 21 is the standard choice for bacterial genomes: long enough that
#: chance occurrence in a ~5 Mbp genome is negligible (4^21 >> 5e6), short enough
#: to survive the substitution density between related species.
DEFAULT_K = 21

#: Number of hashes retained per sketch. 5000 gives a Jaccard standard error of
#: roughly 1/sqrt(5000) ~ 1.4%, which is well below the resolution we report.
DEFAULT_SKETCH_SIZE = 5000

_MASK64 = (1 << 64) - 1


@dataclass(frozen=True, slots=True)
class Sketch:
    """A bottom-``s`` MinHash sketch of one sequence."""

    name: str
    k: int
    hashes: npt.NDArray[np.uint64]
    """Sorted, deduplicated smallest hash values."""
    n_kmers: int
    """Total canonical k-mers observed (before sketching)."""

    def __len__(self) -> int:
        return len(self.hashes)


def _splitmix64(x: npt.NDArray[np.uint64]) -> npt.NDArray[np.uint64]:
    """SplitMix64 finaliser -- a fast, well-distributed integer hash.

    Used instead of MurmurHash so the sketch is reproducible from pure NumPy with
    no native dependency, while still passing avalanche behaviour good enough that
    the bottom-s sample is unbiased.
    """
    with np.errstate(over="ignore"):
        x = x + np.uint64(0x9E3779B97F4A7C15)
        z = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        return z ^ (z >> np.uint64(31))


def canonical_kmer_hashes(seq: str, k: int = DEFAULT_K) -> npt.NDArray[np.uint64]:
    """Hash every canonical k-mer in ``seq``.

    A k-mer and its reverse complement hash to the same value (the numerically
    smaller 2-bit encoding wins), so a genome compares identically regardless of
    which strand it was assembled on. k-mers spanning ambiguous bases are dropped.
    """
    codes, valid = encode_kmers(seq, k, canonical=True)
    if codes.size == 0:
        return np.empty(0, dtype=np.uint64)
    return _splitmix64(codes[valid])


def sketch(seq: str, name: str = "", k: int = DEFAULT_K, size: int = DEFAULT_SKETCH_SIZE) -> Sketch:
    """Build a bottom-``size`` MinHash sketch of one sequence."""
    h = canonical_kmer_hashes(seq, k)
    uniq = np.unique(h)  # sorted ascending
    return Sketch(name=name, k=k, hashes=uniq[:size].astype(np.uint64), n_kmers=int(h.size))


def jaccard(a: Sketch, b: Sketch) -> float:
    """Estimate the Jaccard index of the two k-mer sets from their sketches.

    Uses the bottom-s estimator: merge both sketches, take the s smallest values
    overall, and measure what fraction of those appear in both. Taking the size
    from the merged set (rather than each sketch independently) is what makes the
    estimate unbiased when the genomes differ in size.
    """
    if a.k != b.k:
        raise ValueError(f"cannot compare sketches with different k ({a.k} vs {b.k})")
    if len(a) == 0 or len(b) == 0:
        return 0.0
    s = min(len(a), len(b))
    merged = np.union1d(a.hashes, b.hashes)[:s]
    shared = np.intersect1d(
        merged, np.intersect1d(a.hashes, b.hashes, assume_unique=True), assume_unique=True
    )
    return float(len(shared) / s)


def mash_distance(a: Sketch, b: Sketch) -> float:
    """Convert a Jaccard estimate to an expected per-base mutation rate.

    Under a Poisson model of independent substitutions, the probability that a
    given k-mer survives unmutated is ``(1 - d)^k``, and that relates to Jaccard
    ``j`` by ``j = (1-d)^k / (2 - (1-d)^k)``. Inverting:

    .. math:: d = -\\frac{1}{k}\\ln\\frac{2j}{1+j}

    Returns 1.0 when the sketches share nothing (infinite distance, clamped).
    """
    j = jaccard(a, b)
    if j <= 0.0:
        return 1.0
    if j >= 1.0:
        return 0.0
    return min(1.0, max(0.0, -math.log(2 * j / (1 + j)) / a.k))


def ani(a: Sketch, b: Sketch) -> float:
    """Average nucleotide identity estimate, as a percentage.

    The 95% ANI line is the conventional prokaryotic species boundary, so this
    number is directly interpretable: two cyanobacteria above 95% are the same
    species, 80-95% is same genus territory, below ~75% the estimate saturates
    and should be read as "distantly related" only.
    """
    return 100.0 * (1.0 - mash_distance(a, b))


def containment(a: Sketch, b: Sketch) -> float:
    """Fraction of ``a``'s k-mers also present in ``b``.

    Unlike Jaccard this is asymmetric, which is what you want when the sequences
    differ wildly in size -- asking whether a 1.5 kb gene sits inside a 5 Mbp
    genome, where Jaccard is near zero however complete the containment.

    The comparison is restricted to hashes below ``b``'s sketch threshold. A
    bottom-``s`` sketch is only a *complete* record of the hash space below its
    largest retained value; above that, absence from the sketch says nothing
    about absence from the sequence. Comparing the raw hash lists instead would
    score a fully contained gene near zero, because a large genome's sketch
    covers only a thin slice of the space its k-mers actually occupy.
    """
    if len(a) == 0 or len(b) == 0:
        return 0.0
    threshold = b.hashes[-1]
    comparable = a.hashes[a.hashes <= threshold]
    if comparable.size == 0:
        return 0.0
    shared = np.intersect1d(comparable, b.hashes, assume_unique=True)
    return float(len(shared) / len(comparable))


#: Below roughly this ANI, too few k-mers survive for the estimate to mean anything.
#: At k=21 two genomes 80% identical share (0.8)^21 ~ 1% of their k-mers; by 75%
#: it is 0.2% and the sketch is measuring sampling noise. Comparisons under this
#: threshold are reported as saturated rather than as a number.
ANI_RELIABLE_FLOOR = 80.0


@dataclass(frozen=True, slots=True)
class Comparison:
    """Result of comparing two sketches, with an explicit reliability verdict."""

    a: str
    b: str
    jaccard: float
    shared_hashes: int
    sketch_size: int
    mash_distance: float
    ani: float
    saturated: bool
    """True when the genomes are too divergent for the estimate to be meaningful.

    This is the honest failure mode of MinHash and it matters for this project:
    the five cyanobacterial genera here span well over a billion years, so most
    pairs saturate. Use marker-gene alignment (:mod:`cyanoscope.core.chain` plus
    :mod:`cyanoscope.core.tree`) for relationships that deep.
    """

    @property
    def verdict(self) -> str:
        if self.saturated:
            return "too divergent to quantify by k-mer sketching"
        if self.ani >= 95.0:
            return "same species (>=95% ANI)"
        if self.ani >= 90.0:
            return "same genus, different species"
        return "related, below the species boundary"


def compare(a: Sketch, b: Sketch) -> Comparison:
    """Full comparison of two sketches, including whether the answer is trustworthy."""
    if a.k != b.k:
        raise ValueError(f"cannot compare sketches with different k ({a.k} vs {b.k})")
    s = min(len(a), len(b))
    shared = len(np.intersect1d(a.hashes, b.hashes, assume_unique=True))
    j = jaccard(a, b)
    d = mash_distance(a, b)
    identity = 100.0 * (1.0 - d)
    return Comparison(
        a=a.name,
        b=b.name,
        jaccard=j,
        shared_hashes=shared,
        sketch_size=s,
        mash_distance=d,
        ani=identity,
        saturated=identity < ANI_RELIABLE_FLOOR,
    )


def distance_matrix(sketches: list[Sketch]) -> npt.NDArray[np.float64]:
    """Symmetric Mash distance matrix over a list of sketches."""
    n = len(sketches)
    d = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(i + 1, n):
            d[i, j] = d[j, i] = mash_distance(sketches[i], sketches[j])
    return d


def tnf_distance_matrix(seqs: list[str], k: int = 4) -> npt.NDArray[np.float64]:
    """Distance matrix from k-mer composition, as ``1 - Pearson correlation``.

    Composition-based distance degrades gracefully where MinHash saturates: it
    compares *frequencies* rather than requiring exact shared k-mers, so it still
    separates genera that share almost no 21-mers. It is a weaker signal than
    alignment -- convergent base composition (GC content, codon bias) can pull
    unrelated genomes together -- so treat it as a coarse grouping, not a phylogeny.
    """
    profiles = np.vstack([kmer_profile(s, k) for s in seqs])
    centred = profiles - profiles.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(centred, axis=1, keepdims=True)
    norms[norms == 0] = 1.0
    corr = (centred / norms) @ (centred / norms).T
    d = 1.0 - corr
    np.fill_diagonal(d, 0.0)
    return np.clip(d, 0.0, None)


def kmer_profile(seq: str, k: int = 4) -> npt.NDArray[np.float64]:
    """Normalised frequency of every k-mer, as a ``4**k`` vector.

    Tetranucleotide frequency (k=4) is a classic genome signature: it is stable
    across a genome but distinctive between taxa, so it detects horizontally
    transferred islands as regions whose local signature departs from the whole.
    """
    if k < 1 or k > 8:
        raise ValueError("k must be in 1..8 for a dense profile")
    codes, valid = encode_kmers(seq, k, canonical=False)
    if codes.size == 0:
        return np.zeros(4**k, dtype=np.float64)
    counts = np.bincount(codes[valid].astype(np.int64), minlength=4**k).astype(np.float64)
    total = counts.sum()
    return counts / total if total else counts

"""Whole-genome descriptive analysis: composition, skew, ORFs and codon usage.

These are the measurements that turn a FASTA file into biology. GC skew in
particular is worth understanding: it locates the replication origin without any
annotation at all, purely from base composition, which is a genuinely surprising
thing to be able to do.
"""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

from .alphabet import DNA, encode, is_canonical, reverse_complement

#: NCBI translation table 11 (bacterial, archaeal and plant plastid). Cyanobacteria
#: use this, and it is also the ancestor of the chloroplast code -- chloroplasts are
#: descended from an endosymbiotic cyanobacterium, which is why the same table applies.
BACTERIAL_CODE: dict[str, str] = {}
_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for _i, _aa in enumerate(_AAS):
    BACTERIAL_CODE[_BASES[_i // 16] + _BASES[(_i // 4) % 4] + _BASES[_i % 4]] = _aa

#: Table 11 allows GTG and TTG as starts alongside ATG; they are common in
#: cyanobacteria and skipping them loses real genes.
START_CODONS = ("ATG", "GTG", "TTG")
STOP_CODONS = ("TAA", "TAG", "TGA")


@dataclass(frozen=True, slots=True)
class Composition:
    """Base composition of a sequence."""

    length: int
    a: int
    c: int
    g: int
    t: int
    ambiguous: int

    @property
    def gc_content(self) -> float:
        """GC as a fraction of unambiguous bases.

        Ranges from 0.31 in *Prochlorococcus* to 0.55 in *Synechocystis* across
        this project's genomes -- a spread that tracks ecology, since the
        streamlined open-ocean species economise on the nitrogen atoms that
        G and C cost more of.
        """
        called = self.a + self.c + self.g + self.t
        return (self.g + self.c) / called if called else 0.0

    @property
    def at_content(self) -> float:
        return 1.0 - self.gc_content

    def as_dict(self) -> dict[str, float | int]:
        return {
            "length": self.length,
            "A": self.a,
            "C": self.c,
            "G": self.g,
            "T": self.t,
            "ambiguous": self.ambiguous,
            "gc_content": round(self.gc_content, 5),
        }


def composition(seq: str) -> Composition:
    """Count bases in one pass."""
    codes = encode(seq)
    counts = np.bincount(codes, minlength=6)
    return Composition(
        length=len(seq),
        a=int(counts[0]),
        c=int(counts[1]),
        g=int(counts[2]),
        t=int(counts[3]),
        ambiguous=int(counts[4]),
    )


def gc_content(seq: str) -> float:
    return composition(seq).gc_content


def sliding_gc(
    seq: str, window: int = 10_000, step: int | None = None
) -> tuple[npt.NDArray[np.int64], npt.NDArray[np.float64]]:
    """GC fraction in sliding windows.

    Sharp local departures from the genome-wide mean flag horizontally acquired
    islands, prophages and rRNA operons.

    :returns: ``(window_start_positions, gc_fraction)``.
    """
    step = step or window
    codes = encode(seq)
    gc = ((codes == DNA.index("G")) | (codes == DNA.index("C"))).astype(np.int64)
    called = is_canonical(codes).astype(np.int64)
    cum_gc = np.concatenate([[0], np.cumsum(gc)])
    cum_called = np.concatenate([[0], np.cumsum(called)])
    starts = np.arange(0, max(len(seq) - window + 1, 1), step)
    ends = np.minimum(starts + window, len(seq))
    total = cum_called[ends] - cum_called[starts]
    hits = cum_gc[ends] - cum_gc[starts]
    with np.errstate(invalid="ignore", divide="ignore"):
        frac = np.where(total > 0, hits / np.maximum(total, 1), np.nan)
    return starts, frac


@dataclass(frozen=True, slots=True)
class SkewResult:
    """Cumulative GC skew and the replication boundaries it implies."""

    positions: npt.NDArray[np.int64]
    skew: npt.NDArray[np.float64]
    cumulative: npt.NDArray[np.float64]
    origin: int
    """Estimated replication origin (*oriC*): the cumulative skew minimum."""
    terminus: int
    """Estimated replication terminus: the cumulative skew maximum."""
    strength: float
    """How far the V stands out from what an unbiased random walk would produce.

    The cumulative skew of a genome with *no* strand asymmetry is still a random
    walk, and a random walk of ``n`` steps wanders about ``sigma * sqrt(n)`` from
    where it started -- so it produces a V-shaped-looking curve with a clear
    minimum for free. Dividing the observed range by that expectation says whether
    the structure is real. Values around 1 mean the "origin" is noise.
    """

    @property
    def confident(self) -> bool:
        """Whether the origin call is worth reporting.

        Matters for this dataset: cyanobacteria are known to have unusually weak
        GC skew, and of the five genomes here only *Prochlorococcus* shows a
        convincing signal. Reporting the other four as located origins would be
        making numbers up.
        """
        return self.strength >= 3.0


def gc_skew(seq: str, window: int = 10_000, step: int | None = None) -> SkewResult:
    """Compute ``(G - C) / (G + C)`` in windows, plus its cumulative sum.

    The leading and lagging strands of a replicating chromosome are subject to
    different mutational pressures -- cytosine deaminates faster while single
    stranded, which the leading strand spends more time being. The result is a
    measurable excess of G over C on the leading strand that flips sign at the
    origin and again at the terminus.

    So the *cumulative* skew traces a V: it falls all the way round one replichore
    and rises back on the other. Its minimum marks *oriC* and its maximum the
    terminus, recovered from composition alone with no genes and no annotation.

    The signal is clean in most bacteria but weaker in some cyanobacteria, so the
    caller should sanity-check the depth of the V before trusting the position.
    """
    step = step or window
    codes = encode(seq)
    g = (codes == DNA.index("G")).astype(np.int64)
    c = (codes == DNA.index("C")).astype(np.int64)
    cum_g = np.concatenate([[0], np.cumsum(g)])
    cum_c = np.concatenate([[0], np.cumsum(c)])
    starts = np.arange(0, max(len(seq) - window + 1, 1), step)
    ends = np.minimum(starts + window, len(seq))
    gs = cum_g[ends] - cum_g[starts]
    cs = cum_c[ends] - cum_c[starts]
    denominator = gs + cs
    with np.errstate(invalid="ignore", divide="ignore"):
        skew = np.where(denominator > 0, (gs - cs) / np.maximum(denominator, 1), 0.0)
    cumulative = np.cumsum(skew)
    centres = starts + window // 2
    spread = float(skew.std()) * np.sqrt(len(skew))
    observed = float(cumulative.max() - cumulative.min())
    return SkewResult(
        positions=centres,
        skew=skew,
        cumulative=cumulative,
        origin=int(centres[int(np.argmin(cumulative))]),
        terminus=int(centres[int(np.argmax(cumulative))]),
        strength=observed / spread if spread > 0 else 0.0,
    )


@dataclass(frozen=True, slots=True)
class ORF:
    """An open reading frame."""

    start: int
    """0-based start of the start codon on the forward strand."""
    end: int
    """0-based exclusive end, including the stop codon."""
    strand: str
    frame: int
    """Reading frame 1-3 (forward) or -1 to -3 (reverse)."""
    length_nt: int
    protein: str

    @property
    def length_aa(self) -> int:
        return len(self.protein)


def translate(seq: str, table: dict[str, str] | None = None, to_stop: bool = False) -> str:
    """Translate a nucleotide sequence in frame 1.

    Codons containing an ambiguous base become ``X``.

    >>> translate("ATGGCTTAA")
    'MA*'
    """
    table = table or BACTERIAL_CODE
    out: list[str] = []
    for i in range(0, len(seq) - 2, 3):
        aa = table.get(seq[i : i + 3].upper(), "X")
        if to_stop and aa == "*":
            break
        out.append(aa)
    return "".join(out)


def find_orfs(
    seq: str,
    min_length_aa: int = 100,
    *,
    both_strands: bool = True,
    require_start: bool = True,
) -> list[ORF]:
    """Find open reading frames in all six frames.

    :param min_length_aa: 100 codons is the conventional cutoff. Shorter ORFs occur
        by chance often enough in a megabase-scale genome to be uninformative
        without further evidence.
    :param require_start: anchor each ORF at the first permitted start codon.
        Turning this off reports the full stop-to-stop stretch instead.

    Purely *ab initio*: no ribosome binding site model, no coding-potential score,
    so treat the output as candidates rather than a gene set.
    """
    orfs: list[ORF] = []
    strands: list[tuple[str, str]] = [("+", seq)]
    if both_strands:
        strands.append(("-", reverse_complement(seq)))

    for strand, working in strands:
        for offset in range(3):
            for start, end in _frame_orfs(working, offset, min_length_aa, require_start):
                protein = translate(working[start:end], to_stop=True)
                if len(protein) < min_length_aa:
                    continue
                if strand == "+":
                    g_start, g_end = start, end
                else:
                    g_start, g_end = len(seq) - end, len(seq) - start
                orfs.append(
                    ORF(
                        start=g_start,
                        end=g_end,
                        strand=strand,
                        frame=(offset + 1) if strand == "+" else -(offset + 1),
                        length_nt=end - start,
                        protein=protein,
                    )
                )
    orfs.sort(key=lambda o: o.length_nt, reverse=True)
    return orfs


def _frame_orfs(
    seq: str, offset: int, min_length_aa: int, require_start: bool
) -> Iterator[tuple[int, int]]:
    """Yield (start, end) codon-aligned ORF spans within one reading frame."""
    n = len(seq)
    last_stop = offset
    pending_start: int | None = None
    for i in range(offset, n - 2, 3):
        codon = seq[i : i + 3].upper()
        if require_start and pending_start is None and codon in START_CODONS:
            pending_start = i
        if codon in STOP_CODONS:
            begin = pending_start if require_start else last_stop
            if begin is not None and (i + 3 - begin) // 3 - 1 >= min_length_aa:
                yield begin, i + 3
            pending_start = None
            last_stop = i + 3
    # Trailing ORF running off the end of the sequence is not reported: without a
    # stop codon we cannot tell a gene from an assembly artefact.


def codon_usage(seq: str, table: dict[str, str] | None = None) -> dict[str, dict[str, float]]:
    """Codon counts and relative synonymous codon usage (RSCU).

    RSCU divides each codon's frequency by what it would be if all synonyms for
    that amino acid were used equally, so 1.0 means "no preference" regardless of
    how many synonyms exist. Values far from 1 indicate translational selection,
    which is strongest in highly expressed genes.
    """
    table = table or BACTERIAL_CODE
    counts: dict[str, int] = dict.fromkeys(table, 0)
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i : i + 3].upper()
        if codon in counts:
            counts[codon] += 1

    by_aa: dict[str, list[str]] = {}
    for codon, aa in table.items():
        by_aa.setdefault(aa, []).append(codon)

    out: dict[str, dict[str, float]] = {}
    for codon, count in counts.items():
        aa = table[codon]
        synonyms = by_aa[aa]
        total = sum(counts[c] for c in synonyms)
        expected = total / len(synonyms) if total else 0.0
        out[codon] = {
            "amino_acid": aa,  # type: ignore[dict-item]
            "count": count,
            "rscu": round(count / expected, 4) if expected else 0.0,
        }
    return out


def melting_temperature(seq: str) -> float:
    """Approximate primer melting temperature in Celsius.

    Wallace rule (``2*(A+T) + 4*(G+C)``) under 14 bp, otherwise the salt-adjusted
    GC formula. Adequate for picking PCR primers against these genomes; a
    nearest-neighbour thermodynamic model would be needed for tight design work.
    """
    comp = composition(seq)
    n = comp.a + comp.c + comp.g + comp.t
    if n == 0:
        return 0.0
    if n < 14:
        return 2.0 * (comp.a + comp.t) + 4.0 * (comp.g + comp.c)
    return 64.9 + 41.0 * (comp.g + comp.c - 16.4) / n

"""Substitution matrices and affine gap parameters.

Gap convention throughout the codebase: a gap run of length ``L`` is penalised
``gap_open + gap_extend * (L - 1)``. This is the EMBOSS/Biopython convention, which
means scores are directly comparable against ``needle``/``water`` and against
``Bio.Align.PairwiseAligner`` — the test suite relies on that.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

import numpy as np
import numpy.typing as npt

from .alphabet import AMBIGUOUS

Mode = Literal["global", "local", "semiglobal", "glocal"]

#: Substitution score matrix over (A, C, G, T, N), shape (5, 5), float64.
SubstitutionMatrix = npt.NDArray[np.float64]


def simple_matrix(
    match: float = 5.0, mismatch: float = -4.0, ambiguous: float = 0.0
) -> SubstitutionMatrix:
    """Build a 5x5 match/mismatch matrix.

    The fifth row/column is the ambiguous class (``N`` and friends). Scoring it 0
    by default makes ambiguous stretches neutral rather than actively attractive
    or repulsive, which is the right behaviour for draft assemblies full of ``N``.
    """
    m = np.full((5, 5), mismatch, dtype=np.float64)
    np.fill_diagonal(m, match)
    m[AMBIGUOUS, :] = ambiguous
    m[:, AMBIGUOUS] = ambiguous
    return m


def transition_transversion_matrix(
    match: float = 5.0, transition: float = -1.0, transversion: float = -4.0
) -> SubstitutionMatrix:
    """Matrix that penalises transitions (A<->G, C<->T) less than transversions.

    Purines and pyrimidines interconvert far more readily than they cross classes,
    so for coding regions of related genomes this scores substantially better than
    a flat mismatch penalty.
    """
    m = np.full((5, 5), transversion, dtype=np.float64)
    np.fill_diagonal(m, match)
    for a, b in (("A", "G"), ("C", "T")):
        i, j = "ACGT".index(a), "ACGT".index(b)
        m[i, j] = m[j, i] = transition
    m[AMBIGUOUS, :] = 0.0
    m[:, AMBIGUOUS] = 0.0
    return m


def _frozen(m: SubstitutionMatrix) -> SubstitutionMatrix:
    """Mark a matrix read-only; these are module-level singletons shared by every caller."""
    m.setflags(write=False)
    return m


#: NCBI ``NUC.4.4`` (EDNAFULL) core scores, the default for nucleotide alignment.
EDNAFULL = _frozen(simple_matrix(match=5.0, mismatch=-4.0))

MATRICES: dict[str, SubstitutionMatrix] = {
    "EDNAFULL": EDNAFULL,
    "SIMPLE": _frozen(simple_matrix(match=1.0, mismatch=-1.0)),
    "TRANSITION": _frozen(transition_transversion_matrix()),
}


@dataclass(frozen=True, slots=True)
class AlignmentParams:
    """Scoring configuration for a pairwise or profile alignment."""

    matrix: SubstitutionMatrix = field(default_factory=lambda: EDNAFULL)
    gap_open: float = 10.0
    """Penalty (positive) charged for the first residue of a gap run."""
    gap_extend: float = 0.5
    """Penalty (positive) charged for each subsequent residue of a gap run."""

    def __post_init__(self) -> None:
        if self.matrix.shape != (5, 5):
            raise ValueError(f"substitution matrix must be 5x5, got {self.matrix.shape}")
        if self.gap_open < 0 or self.gap_extend < 0:
            raise ValueError("gap penalties are given as positive magnitudes")
        if self.gap_extend > self.gap_open:
            raise ValueError(
                "gap_extend > gap_open makes long gaps cheaper per-residue than short ones"
            )

    @classmethod
    def named(
        cls, matrix: str = "EDNAFULL", gap_open: float = 10.0, gap_extend: float = 0.5
    ) -> AlignmentParams:
        """Look up a matrix by name. Raises ``KeyError`` with the valid options listed."""
        key = matrix.upper()
        if key not in MATRICES:
            raise KeyError(f"unknown matrix {matrix!r}; available: {sorted(MATRICES)}")
        return cls(matrix=MATRICES[key], gap_open=gap_open, gap_extend=gap_extend)

    def gap_cost(self, length: int) -> float:
        """Total penalty (positive) for a gap run of ``length`` residues."""
        if length <= 0:
            return 0.0
        return self.gap_open + self.gap_extend * (length - 1)

    @property
    def expected_score(self) -> float:
        """Mean substitution score under a uniform base composition.

        Karlin-Altschul statistics only apply when this is negative; if it is not,
        the optimal local alignment grows with sequence length and E-values are
        meaningless. :mod:`cyanoscope.core.stats` checks this.
        """
        return float(self.matrix[:4, :4].mean())

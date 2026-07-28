"""Nucleotide alphabet handling and sequence encoding.

Everything downstream works on ``uint8`` code arrays rather than Python strings.
Encoding once at the boundary keeps the hot loops in NumPy and makes the
IUPAC-ambiguity policy explicit in exactly one place.
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt

#: Canonical DNA bases, in the order used for every count/frequency matrix.
DNA = "ACGT"

#: Code assigned to any residue that is not A/C/G/T (N, R, Y, ... and lowercase junk).
AMBIGUOUS = 4

#: Code assigned to an alignment gap.
GAP = 5

#: Column labels for profile matrices produced by :mod:`cyanoscope.core.pssm`.
PROFILE_ALPHABET = ("A", "C", "G", "T")

#: IUPAC ambiguity codes mapped to the set of bases they may represent.
IUPAC: dict[str, str] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "U": "T",
    "R": "AG",
    "Y": "CT",
    "S": "CG",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}

_COMPLEMENT = str.maketrans(
    "ACGTURYSWKMBDHVNacgturyswkmbdhvn-",
    "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn-",
)


def _build_encode_table() -> npt.NDArray[np.uint8]:
    """Byte -> code lookup table. Index with raw ASCII for a branch-free encode."""
    table = np.full(256, AMBIGUOUS, dtype=np.uint8)
    for code, base in enumerate(DNA):
        table[ord(base)] = code
        table[ord(base.lower())] = code
    table[ord("U")] = table[ord("u")] = DNA.index("T")
    table[ord("-")] = table[ord(".")] = GAP
    return table


_ENCODE = _build_encode_table()
_DECODE = np.frombuffer(b"ACGTN-", dtype=np.uint8)


def encode(seq: str | bytes) -> npt.NDArray[np.uint8]:
    """Encode a nucleotide string to a ``uint8`` array of base codes.

    Unknown characters collapse to :data:`AMBIGUOUS` rather than raising, because
    real genome assemblies contain runs of ``N`` at contig boundaries and refusing
    to parse them would make the tool useless on actual NCBI downloads.

    >>> encode("ACGTN-").tolist()
    [0, 1, 2, 3, 4, 5]
    """
    raw = seq.encode("ascii", "replace") if isinstance(seq, str) else seq
    return _ENCODE[np.frombuffer(raw, dtype=np.uint8)]


def decode(codes: npt.NDArray[np.uint8]) -> str:
    """Inverse of :func:`encode`. Ambiguous codes render as ``N``, gaps as ``-``."""
    return _DECODE[codes].tobytes().decode("ascii")


def reverse_complement(seq: str) -> str:
    """Reverse complement, preserving case and IUPAC ambiguity codes.

    >>> reverse_complement("ATGCryn")
    'nryGCAT'
    """
    return seq.translate(_COMPLEMENT)[::-1]


def is_canonical(codes: npt.NDArray[np.uint8]) -> npt.NDArray[np.bool_]:
    """Mask selecting positions that hold an unambiguous, ungapped base."""
    return codes < 4


def base_counts(codes: npt.NDArray[np.uint8]) -> npt.NDArray[np.int64]:
    """Counts of A, C, G, T, ambiguous and gap, in that order (length 6)."""
    return np.bincount(codes, minlength=6).astype(np.int64)

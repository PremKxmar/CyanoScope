"""Rolling 2-bit k-mer encoding.

The obvious implementation -- ``sliding_window_view`` then reduce along the window
axis -- materialises an ``(n-k+1, k)`` array the moment you do arithmetic on it.
For a 6.4 Mbp genome at k=21 that is over a gigabyte. Shifting a single 1-D
accumulator ``k`` times instead keeps peak memory at a few multiples of ``n`` and
is what lets the whole 5-genome panel be sketched on a free-tier container.
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt

from .alphabet import encode, is_canonical


def encode_kmers(
    seq: str, k: int, *, canonical: bool = True
) -> tuple[npt.NDArray[np.uint64], npt.NDArray[np.bool_]]:
    """Encode every length-``k`` window of ``seq`` as a 2-bit-packed ``uint64``.

    :param canonical: collapse each k-mer with its reverse complement by taking
        the numerically smaller encoding, so results are strand-independent.
    :returns: ``(codes, valid)`` where ``valid[i]`` is False if window ``i``
        contains an ambiguous base. Codes at invalid positions are meaningless.

    >>> codes, valid = encode_kmers("ACGT", 4, canonical=False)
    >>> int(codes[0]) == 0b00_01_10_11
    True
    """
    if not 1 <= k <= 32:
        raise ValueError("k must be in 1..32 (two bits per base in a uint64)")
    codes = encode(seq)
    n = len(codes)
    if n < k:
        return np.empty(0, dtype=np.uint64), np.empty(0, dtype=np.bool_)

    good = is_canonical(codes)
    vals = np.where(good, codes, 0).astype(np.uint64)
    length = n - k + 1
    two = np.uint64(2)

    fwd = np.zeros(length, dtype=np.uint64)
    valid = np.ones(length, dtype=np.bool_)
    with np.errstate(over="ignore"):
        for p in range(k):
            fwd = (fwd << two) | vals[p : p + length]
            valid &= good[p : p + length]

    if not canonical:
        return fwd, valid

    rev = np.zeros(length, dtype=np.uint64)
    three = np.uint64(3)
    with np.errstate(over="ignore"):
        for p in range(k):
            off = k - 1 - p
            rev = (rev << two) | (three - vals[off : off + length])

    return np.minimum(fwd, rev), valid

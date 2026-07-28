"""Pairwise sequence alignment with affine gap penalties (Gotoh, 1982).

Four modes share one implementation, differing only in how the DP boundary is
initialised and where the optimum is sought:

===========  ==========================  ===============================
mode         free end gaps               typical use
===========  ==========================  ===============================
``global``   none                        two full genes of similar length
``local``    n/a (zero-floored)          best conserved island in two genomes
``semiglobal`` all four ends             overlapping reads / contig joins
``glocal``   target ends only            locate a gene inside a genome
===========  ==========================  ===============================

Implementation note
-------------------
The recurrence is evaluated one row at a time with NumPy rather than cell by cell.
``M`` and ``Ix`` depend only on row ``i-1``, so they vectorise directly. ``Iy``
depends on earlier columns of the *same* row, which looks inherently sequential --
but it is a linear recurrence in the (max, +) semiring, so it unrolls to

.. math::  I_y[i,j] = e \\cdot j + \\max_{k < j}\\bigl(M[i,k] + o - e(k+1)\\bigr)

and that running maximum is one ``np.maximum.accumulate``. The result is exact
Gotoh -- no heuristics, no band -- with the inner loop entirely in NumPy.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Literal

import numpy as np
import numpy.typing as npt

from .alphabet import decode, encode
from .scoring import AlignmentParams, Mode

#: Finite stand-in for negative infinity. Kept finite so the (max, +) scan never
#: evaluates ``inf - inf``; large enough that it can never win an optimum.
NEG = -1e15

#: Refuse full-traceback alignment above this many DP cells (~48 MB of pointers).
#: Whole genomes go through :mod:`cyanoscope.core.chain` instead.
MAX_CELLS = 16_000_000

_FROM_M, _FROM_X, _FROM_Y, _FROM_ZERO = 0, 1, 2, 3


@dataclass(frozen=True, slots=True)
class Alignment:
    """A completed pairwise alignment.

    Coordinates are 0-based half-open intervals into the *original* input strings,
    so ``query[alignment.query_start:alignment.query_end]`` recovers the aligned
    region with gaps removed.
    """

    query_aligned: str
    target_aligned: str
    score: float
    query_start: int
    query_end: int
    target_start: int
    target_end: int
    mode: Mode

    @property
    def length(self) -> int:
        """Number of alignment columns."""
        return len(self.query_aligned)

    @property
    def matches(self) -> int:
        return sum(
            a == b and a != "-"
            for a, b in zip(self.query_aligned, self.target_aligned, strict=True)
        )

    @property
    def mismatches(self) -> int:
        return sum(
            a != b and a != "-" and b != "-"
            for a, b in zip(self.query_aligned, self.target_aligned, strict=True)
        )

    @property
    def gap_columns(self) -> int:
        return sum(
            a == "-" or b == "-"
            for a, b in zip(self.query_aligned, self.target_aligned, strict=True)
        )

    @property
    def identity(self) -> float:
        """Fraction of columns that are identical residue pairs, over alignment length."""
        return self.matches / self.length if self.length else 0.0

    @property
    def gap_fraction(self) -> float:
        return self.gap_columns / self.length if self.length else 0.0

    @property
    def cigar(self) -> str:
        """CIGAR string in SAM convention, with the target as reference.

        ``M`` = aligned column, ``I`` = residue present in query only,
        ``D`` = residue present in target only.
        """
        ops: list[str] = []
        run_op, run_len = "", 0
        for a, b in zip(self.query_aligned, self.target_aligned, strict=True):
            op = "D" if a == "-" else "I" if b == "-" else "M"
            if op == run_op:
                run_len += 1
            else:
                if run_op:
                    ops.append(f"{run_len}{run_op}")
                run_op, run_len = op, 1
        if run_op:
            ops.append(f"{run_len}{run_op}")
        return "".join(ops)

    def format(
        self, width: int = 60, query_name: str = "query", target_name: str = "target"
    ) -> str:
        """Render a BLAST-style block alignment with a match bar between the rows."""
        bar = "".join(
            "|" if a == b and a != "-" else " " if "-" in (a, b) else "."
            for a, b in zip(self.query_aligned, self.target_aligned, strict=True)
        )
        label = max(len(query_name), len(target_name), 6)
        qpos, tpos = self.query_start, self.target_start
        out = [
            f"score={self.score:.1f}  length={self.length}  "
            f"identity={self.identity:.1%} ({self.matches}/{self.length})  gaps={self.gap_fraction:.1%}",
            "",
        ]
        for i in range(0, self.length, width):
            q, t, b = (
                self.query_aligned[i : i + width],
                self.target_aligned[i : i + width],
                bar[i : i + width],
            )
            qn, tn = qpos + sum(c != "-" for c in q), tpos + sum(c != "-" for c in t)
            out.append(f"{query_name:<{label}} {qpos + 1:>9} {q} {qn:>9}")
            out.append(f"{'':<{label}} {'':>9} {b}")
            out.append(f"{target_name:<{label}} {tpos + 1:>9} {t} {tn:>9}")
            out.append("")
            qpos, tpos = qn, tn
        return "\n".join(out)


def _boundary_flags(mode: Mode) -> tuple[bool, bool, bool, bool]:
    """(free query prefix, free target prefix, free query suffix, free target suffix)."""
    match mode:
        case "global":
            return False, False, False, False
        case "semiglobal":
            return True, True, True, True
        case "glocal":
            return False, True, False, True
        case "local":
            return False, False, False, False
        case _:  # pragma: no cover - exhaustive over Mode
            raise ValueError(f"unknown alignment mode {mode!r}")


def _fill(
    row_scores: Callable[[int], npt.NDArray[np.float64]],
    n: int,
    m: int,
    params: AlignmentParams,
    mode: Mode,
    keep_pointers: bool,
) -> tuple[float, tuple[int, int, int], npt.NDArray[np.uint8] | None]:
    """Run the DP over an ``n x m`` grid. Returns (best score, optimum cell, pointers).

    ``row_scores(i)`` supplies the length-``m`` vector of substitution scores for
    row ``i`` (1-based). Keeping this a callback is what lets profile-profile
    alignment in :mod:`cyanoscope.core.msa` reuse this exact recurrence rather
    than reimplementing -- and re-validating -- Gotoh a second time.
    """
    o, e = -params.gap_open, -params.gap_extend
    local = mode == "local"
    free_q_pre, free_t_pre, free_q_suf, free_t_suf = _boundary_flags(mode)

    ptr = np.zeros((3, n + 1, m + 1), dtype=np.uint8) if keep_pointers else None

    # --- boundary row i = 0 -------------------------------------------------
    M_prev = np.full(m + 1, NEG)
    X_prev = np.full(m + 1, NEG)
    Y_prev = np.full(m + 1, NEG)
    M_prev[0] = 0.0
    if local or free_t_pre:
        M_prev[1:] = 0.0
    else:
        cols = np.arange(1, m + 1, dtype=np.float64)
        Y_prev[1:] = o + e * (cols - 1)
        if keep_pointers and ptr is not None:
            ptr[2, 0, 1:] = _FROM_Y
            ptr[2, 0, 1] = _FROM_M

    # Optimum bookkeeping. `last_col` holds max(M, X, Y) at j == m for every row,
    # with `last_col_layer` recording which layer achieved it -- that is what a free
    # query suffix needs in order to start its traceback in the right matrix.
    best_score, best_cell = 0.0, (0, 0, _FROM_M)
    last_col = np.full(n + 1, NEG)
    last_col_layer = np.zeros(n + 1, dtype=np.uint8)
    last_col[0] = max(M_prev[m], X_prev[m], Y_prev[m])
    last_col_layer[0] = _layer_at(M_prev[m], X_prev[m], Y_prev[m])

    M_cur = np.empty(m + 1)
    X_cur = np.empty(m + 1)
    Y_cur = np.empty(m + 1)
    col_idx = np.arange(1, m + 1, dtype=np.float64)

    for i in range(1, n + 1):
        # --- column 0 boundary ---------------------------------------------
        if local or free_q_pre:
            M_cur[0], X_cur[0], Y_cur[0] = 0.0, NEG, NEG
        else:
            M_cur[0], Y_cur[0] = NEG, NEG
            X_cur[0] = o + e * (i - 1)
            if keep_pointers and ptr is not None:
                ptr[1, i, 0] = _FROM_X if i > 1 else _FROM_M

        # --- M: diagonal from the best of the three layers ------------------
        dM, dX, dY = M_prev[:-1], X_prev[:-1], Y_prev[:-1]
        diag = np.maximum(dM, np.maximum(dX, dY))
        M_cur[1:] = diag + row_scores(i)
        if keep_pointers and ptr is not None:
            ptr[0, i, 1:] = np.where(diag == dM, _FROM_M, np.where(diag == dX, _FROM_X, _FROM_Y))
        if local:
            np.maximum(M_cur, 0.0, out=M_cur)
            if keep_pointers and ptr is not None:
                ptr[0, i, 1:][M_cur[1:] == 0.0] = _FROM_ZERO

        # --- Ix: gap in target, consumes a query residue --------------------
        open_x = M_prev[1:] + o
        ext_x = X_prev[1:] + e
        X_cur[1:] = np.maximum(open_x, ext_x)
        if keep_pointers and ptr is not None:
            ptr[1, i, 1:] = np.where(ext_x > open_x, _FROM_X, _FROM_M)

        # --- Iy: gap in query, consumes a target residue --------------------
        # Sequential in j, unrolled into a (max, +) prefix scan; see module docstring.
        w = M_cur[:m] + o - e * col_idx
        w[0] = max(w[0], Y_cur[0])
        np.maximum.accumulate(w, out=w)
        Y_cur[1:] = e * col_idx + w
        if keep_pointers and ptr is not None:
            open_y = M_cur[:m] + o
            ext_y = Y_cur[:m] + e
            ptr[2, i, 1:] = np.where(ext_y > open_y, _FROM_Y, _FROM_M)

        if local:
            j = int(np.argmax(M_cur))
            if M_cur[j] > best_score:
                best_score, best_cell = float(M_cur[j]), (i, j, _FROM_M)

        last_col[i] = max(M_cur[m], X_cur[m], Y_cur[m])
        last_col_layer[i] = _layer_at(M_cur[m], X_cur[m], Y_cur[m])
        M_prev, M_cur = M_cur, M_prev
        X_prev, X_cur = X_cur, X_prev
        Y_prev, Y_cur = Y_cur, Y_prev

    if not local:
        # M_prev/X_prev/Y_prev now hold row n.
        candidates: list[tuple[float, tuple[int, int, int]]] = []
        end_row = np.maximum(M_prev, np.maximum(X_prev, Y_prev))
        if free_t_suf:
            j = int(np.argmax(end_row))
            candidates.append(
                (float(end_row[j]), (n, j, _layer_at(M_prev[j], X_prev[j], Y_prev[j])))
            )
        if free_q_suf:
            i = int(np.argmax(last_col))
            candidates.append((float(last_col[i]), (i, m, int(last_col_layer[i]))))
        if not candidates:
            candidates.append(
                (float(end_row[m]), (n, m, _layer_at(M_prev[m], X_prev[m], Y_prev[m])))
            )
        best_score, best_cell = max(candidates, key=lambda c: c[0])

    return best_score, best_cell, ptr


def _layer_at(m_val: float, x_val: float, y_val: float) -> int:
    """Which layer holds the maximum at a cell, preferring M then Ix then Iy."""
    if m_val >= x_val and m_val >= y_val:
        return _FROM_M
    return _FROM_X if x_val >= y_val else _FROM_Y


def _traceback(
    ptr: npt.NDArray[np.uint8],
    qc: npt.NDArray[np.uint8],
    tc: npt.NDArray[np.uint8],
    start: tuple[int, int, int],
    mode: Mode,
) -> tuple[str, str, int, int, int, int]:
    """Walk pointers back from ``start``, returning aligned strings and coordinates."""
    i, j, layer = start
    end_i, end_j = i, j
    q_parts: list[str] = []
    t_parts: list[str] = []
    q_seq, t_seq = decode(qc), decode(tc)
    local = mode == "local"

    # Free prefixes need no special casing here: the fill sets M to 0 along the
    # corresponding boundary, so the path simply arrives at i == 0 or j == 0 and
    # stops, leaving the unconsumed flank to `_pad_terminals`.
    while i > 0 or j > 0:
        if layer == _FROM_M:
            if i == 0 or j == 0:
                break
            if local and ptr[0, i, j] == _FROM_ZERO:
                break  # M[i, j] was floored to zero: the local alignment starts here
            q_parts.append(q_seq[i - 1])
            t_parts.append(t_seq[j - 1])
            layer = int(ptr[0, i, j])
            i, j = i - 1, j - 1
        elif layer == _FROM_X:
            if i == 0:
                break
            q_parts.append(q_seq[i - 1])
            t_parts.append("-")
            layer = int(ptr[1, i, j])
            i -= 1
        else:
            if j == 0:
                break
            q_parts.append("-")
            t_parts.append(t_seq[j - 1])
            layer = int(ptr[2, i, j])
            j -= 1

    q_aln = "".join(reversed(q_parts))
    t_aln = "".join(reversed(t_parts))
    return q_aln, t_aln, i, end_i, j, end_j


def _pad_terminals(
    q_aln: str,
    t_aln: str,
    q_seq: str,
    t_seq: str,
    q_start: int,
    q_end: int,
    t_start: int,
    t_end: int,
) -> tuple[str, str]:
    """Show unaligned flanks against gaps, so both full sequences remain visible."""
    lead_q, lead_t = q_seq[:q_start], t_seq[:t_start]
    head_q = lead_q + "-" * len(lead_t)
    head_t = "-" * len(lead_q) + lead_t
    tail_q, tail_t = q_seq[q_end:], t_seq[t_end:]
    foot_q = tail_q + "-" * len(tail_t)
    foot_t = "-" * len(tail_q) + tail_t
    return head_q + q_aln + foot_q, head_t + t_aln + foot_t


def align(
    query: str,
    target: str,
    params: AlignmentParams | None = None,
    mode: Mode = "global",
    max_cells: int = MAX_CELLS,
) -> Alignment:
    """Optimally align two nucleotide sequences under affine gap penalties.

    :param mode: see the module docstring for what each mode makes free.
    :raises MemoryError: if the DP matrix would exceed ``max_cells``; use
        :func:`score` for a score-only answer or :mod:`cyanoscope.core.chain`
        for genome-scale comparison.

    >>> aln = align("ACGTACGT", "ACGACGT", mode="global")
    >>> aln.query_aligned, aln.target_aligned
    ('ACGTACGT', 'ACG-ACGT')
    """
    params = params or AlignmentParams()
    if not query or not target:
        raise ValueError("both sequences must be non-empty")
    cells = (len(query) + 1) * (len(target) + 1)
    if cells > max_cells:
        raise MemoryError(
            f"alignment needs {cells:,} DP cells (limit {max_cells:,}). "
            f"Use score() for a score-only result, or chain.align_long() for genome-scale input."
        )

    qc, tc = encode(query), encode(target)
    sub = params.matrix
    best, cell, ptr = _fill(
        lambda i: sub[qc[i - 1], tc], len(qc), len(tc), params, mode, keep_pointers=True
    )
    assert ptr is not None
    q_aln, t_aln, q_start, q_end, t_start, t_end = _traceback(ptr, qc, tc, cell, mode)

    if mode != "local":
        q_aln, t_aln = _pad_terminals(q_aln, t_aln, query, target, q_start, q_end, t_start, t_end)
        q_start, q_end, t_start, t_end = 0, len(query), 0, len(target)

    return Alignment(
        query_aligned=q_aln,
        target_aligned=t_aln,
        score=best,
        query_start=q_start,
        query_end=q_end,
        target_start=t_start,
        target_end=t_end,
        mode=mode,
    )


def score(
    query: str,
    target: str,
    params: AlignmentParams | None = None,
    mode: Mode = "global",
) -> float:
    """Optimal alignment score without traceback, in O(min(n, m)) memory.

    Use this when building distance matrices, where only the number matters.
    """
    params = params or AlignmentParams()
    if not query or not target:
        raise ValueError("both sequences must be non-empty")
    qc, tc = encode(query), encode(target)
    sub = params.matrix
    best, _, _ = _fill(
        lambda i: sub[qc[i - 1], tc], len(qc), len(tc), params, mode, keep_pointers=False
    )
    return best


def align_scored(
    score_grid: npt.NDArray[np.float64],
    params: AlignmentParams,
    mode: Mode = "global",
) -> tuple[float, list[tuple[str, int]]]:
    """Align two profiles given a precomputed ``(n, m)`` column-similarity grid.

    Returns the score and the alignment as a run-length encoded op list, where
    ``M`` consumes a column from both profiles, ``I`` from the first only and
    ``D`` from the second only. Used by progressive MSA; see
    :func:`cyanoscope.core.msa.align_profiles`.
    """
    n, m = score_grid.shape
    best, cell, ptr = _fill(lambda i: score_grid[i - 1], n, m, params, mode, keep_pointers=True)
    assert ptr is not None
    i, j, layer = cell
    ops: list[str] = []
    while i > 0 or j > 0:
        if layer == _FROM_M:
            if i == 0 or j == 0:
                break
            if mode == "local" and ptr[0, i, j] == _FROM_ZERO:
                break
            ops.append("M")
            layer = int(ptr[0, i, j])
            i, j = i - 1, j - 1
        elif layer == _FROM_X:
            if i == 0:
                break
            ops.append("I")
            layer = int(ptr[1, i, j])
            i -= 1
        else:
            if j == 0:
                break
            ops.append("D")
            layer = int(ptr[2, i, j])
            j -= 1
    ops.reverse()
    runs: list[tuple[str, int]] = []
    for op in ops:
        if runs and runs[-1][0] == op:
            runs[-1] = (op, runs[-1][1] + 1)
        else:
            runs.append((op, 1))
    return best, runs


def percent_identity(query: str, target: str, params: AlignmentParams | None = None) -> float:
    """Global percent identity, the usual input to a distance matrix.

    >>> round(percent_identity("ACGTACGT", "ACGTACGT"), 3)
    1.0
    """
    return align(query, target, params, mode="global").identity


PairwiseMethod = Literal["needleman-wunsch", "smith-waterman", "semiglobal", "glocal"]

#: Textbook names for the four modes, kept so the API can speak either dialect.
METHOD_TO_MODE: dict[PairwiseMethod, Mode] = {
    "needleman-wunsch": "global",
    "smith-waterman": "local",
    "semiglobal": "semiglobal",
    "glocal": "glocal",
}

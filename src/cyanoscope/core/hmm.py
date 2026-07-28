"""Profile hidden Markov models: build from an alignment, score new sequences.

A profile HMM is what a PSSM becomes once you let it handle insertions and
deletions. Instead of a fixed-width matrix it is a chain of *match* states, each
with its own emission distribution, threaded with *insert* and *delete* states so
a sequence can carry extra residues or skip conserved ones and still be scored.
That is why profile HMMs (HMMER, Pfam) supplanted PSSMs for remote homology.

The architecture here follows Krogh et al. (1994) / the Plan 7 layout: for each
of ``L`` consensus columns there is a triple ``(M_i, I_i, D_i)``, with transitions
only to the next column's triple or within it. Everything runs in log space,
because a 1.5 kb sequence multiplies together thousands of probabilities and
would otherwise underflow to zero within the first few hundred positions.

For contrast, the version this project started with had a ``train_hmm`` that
assigned every transition a hardcoded 0.33 and never looked at the data. Nothing
was trained and the model could not score anything.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

from .alphabet import PROFILE_ALPHABET, encode, is_canonical

#: Log of zero. Using a large finite negative keeps ``-inf + inf`` out of the
#: recursions while remaining unreachable in any real path.
LOG_ZERO = -1e30

MATCH, INSERT, DELETE = 0, 1, 2
_STATE_NAMES = ("M", "I", "D")


def _log(x: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    with np.errstate(divide="ignore"):
        return np.where(x > 0, np.log(np.maximum(x, 1e-300)), LOG_ZERO)


def _logsumexp(values: npt.NDArray[np.float64]) -> float:
    """Log of a sum of exponentials, computed without leaving log space.

    Subtracting the peak first is what keeps this stable: the largest term becomes
    ``exp(0) = 1`` and everything else is a fraction, so no intermediate underflows
    even when the individual log-probabilities are in the thousands.
    """
    peak = float(np.max(values))
    if peak <= LOG_ZERO / 2:
        return LOG_ZERO
    return peak + float(np.log(np.sum(np.exp(values - peak))))


@dataclass(slots=True)
class ProfileHMM:
    """A profile HMM with ``length`` match states.

    Probabilities are stored as logs throughout.
    """

    length: int
    log_match_emit: npt.NDArray[np.float64]
    """``(length + 1, 4)``; index 0 is the begin state and emits nothing."""
    log_insert_emit: npt.NDArray[np.float64]
    """``(length + 1, 4)`` emissions for the insert state after each column."""
    log_transitions: npt.NDArray[np.float64]
    """``(length + 1, 3, 3)`` log transitions from column ``i`` state to ``i+1``."""
    background: npt.NDArray[np.float64]
    consensus: str
    match_columns: list[int]
    """Which alignment columns became match states."""

    def as_dict(self) -> dict[str, object]:
        return {
            "length": self.length,
            "consensus": self.consensus,
            "match_columns": self.match_columns,
            "match_emissions": [
                [round(float(v), 5) for v in np.exp(row)] for row in self.log_match_emit[1:]
            ],
            "transitions": [
                {
                    "from_column": i,
                    "matrix": {
                        f"{_STATE_NAMES[a]}->{_STATE_NAMES[b]}": round(
                            float(np.exp(self.log_transitions[i, a, b])), 5
                        )
                        for a in range(3)
                        for b in range(3)
                    },
                }
                for i in range(min(self.length, 50))
            ],
            "alphabet": list(PROFILE_ALPHABET),
        }


def build(
    rows: list[str],
    *,
    match_threshold: float = 0.5,
    pseudocount: float = 1.0,
    background: npt.NDArray[np.float64] | None = None,
) -> ProfileHMM:
    """Build a profile HMM from a multiple sequence alignment.

    :param match_threshold: alignment columns with at least this fraction of
        non-gap residues become match states; the rest are treated as inserts.
        This is HMMER's ``symfrac`` heuristic, and it is what stops a handful of
        ragged insertions in one sequence from inflating the model's length.
    :param pseudocount: Laplace pseudocount added to every emission and transition
        count. Essential at these alignment depths -- an unobserved transition
        must stay merely unlikely, not impossible, or a single novel indel makes a
        sequence unscoreable.

    >>> model = build(["ACGT", "ACGT", "ACGA"])
    >>> model.length
    4
    """
    if not rows:
        raise ValueError("need at least one aligned row")
    widths = {len(r) for r in rows}
    if len(widths) != 1:
        raise ValueError(f"alignment rows have differing lengths: {sorted(widths)}")
    width = widths.pop()
    depth = len(rows)
    bg = np.full(4, 0.25) if background is None else np.asarray(background, dtype=np.float64)

    arr = np.array([list(r) for r in rows])
    occupancy = (arr != "-").sum(axis=0) / depth
    match_columns = [i for i in range(width) if occupancy[i] >= match_threshold]
    if not match_columns:
        raise ValueError(
            f"no alignment column reaches {match_threshold:.0%} occupancy; "
            "the alignment is too gappy to build a profile from"
        )
    length = len(match_columns)
    is_match_col = np.zeros(width, dtype=bool)
    is_match_col[match_columns] = True

    match_counts = np.full((length + 1, 4), pseudocount)
    insert_counts = np.full((length + 1, 4), pseudocount)
    transition_counts = np.full((length + 1, 3, 3), pseudocount)

    for row in rows:
        # Walk the row, tracking which model column we are in and what state each
        # residue occupies, then count the state-to-state moves that implies.
        path: list[tuple[int, int, int]] = []  # (column index, state, base code)
        column = 0
        for pos in range(width):
            char = row[pos]
            code = int(encode(char)[0])
            if is_match_col[pos]:
                column += 1
                if char == "-":
                    path.append((column, DELETE, -1))
                else:
                    path.append((column, MATCH, code))
            elif char != "-":
                path.append((column, INSERT, code))

        for col, state, code in path:
            if code >= 0 and code < 4:
                if state == MATCH:
                    match_counts[col, code] += 1
                elif state == INSERT:
                    insert_counts[col, code] += 1

        previous_col, previous_state = 0, MATCH
        for col, state, _ in path:
            if state == INSERT:
                transition_counts[previous_col, previous_state, INSERT] += 1
                previous_state = INSERT
                previous_col = col
                continue
            transition_counts[previous_col, previous_state, state] += 1
            previous_col, previous_state = col, state
        transition_counts[previous_col, previous_state, MATCH] += 1  # transition to END

    match_probs = match_counts / match_counts.sum(axis=1, keepdims=True)
    insert_probs = insert_counts / insert_counts.sum(axis=1, keepdims=True)
    transition_probs = transition_counts / transition_counts.sum(axis=2, keepdims=True)

    consensus = "".join(
        PROFILE_ALPHABET[int(np.argmax(match_probs[i]))] for i in range(1, length + 1)
    )

    return ProfileHMM(
        length=length,
        log_match_emit=_log(match_probs),
        log_insert_emit=_log(insert_probs),
        log_transitions=_log(transition_probs),
        background=bg,
        consensus=consensus,
        match_columns=match_columns,
    )


@dataclass(frozen=True, slots=True)
class Decoding:
    """Result of running a sequence through a profile HMM."""

    log_odds: float
    """Log2 score relative to the background model -- the number to threshold on."""
    log_likelihood: float
    path: str
    """State path as a string of ``M``/``I``/``D``, Viterbi decoding only."""
    aligned: str
    """The sequence aligned to the model's consensus columns."""


def viterbi(model: ProfileHMM, seq: str) -> Decoding:
    """Most probable state path for ``seq`` through the model.

    Answers "where exactly does this sequence match the family?", as opposed to
    :func:`forward`, which answers "how well does it match overall?".
    """
    codes = encode(seq)
    valid = is_canonical(codes)
    n = len(codes)
    L = model.length

    scores = np.full((n + 1, L + 1, 3), LOG_ZERO)
    pointers = np.zeros((n + 1, L + 1, 3, 2), dtype=np.int32)
    scores[0, 0, MATCH] = 0.0

    # Deletions before consuming any residue.
    for j in range(1, L + 1):
        prev = scores[0, j - 1, DELETE] if j > 1 else scores[0, 0, MATCH]
        from_state = DELETE if j > 1 else MATCH
        scores[0, j, DELETE] = prev + model.log_transitions[j - 1, from_state, DELETE]
        pointers[0, j, DELETE] = (0, from_state)

    for i in range(1, n + 1):
        emit_index = int(codes[i - 1]) if valid[i - 1] else -1
        for j in range(L + 1):
            if j > 0:
                emission = model.log_match_emit[j, emit_index] if emit_index >= 0 else np.log(0.25)
                best, best_from = LOG_ZERO, (0, 0)
                for state in (MATCH, INSERT, DELETE):
                    value = scores[i - 1, j - 1, state] + model.log_transitions[j - 1, state, MATCH]
                    if value > best:
                        best, best_from = value, (j - 1, state)
                scores[i, j, MATCH] = best + emission
                pointers[i, j, MATCH] = best_from

                best, best_from = LOG_ZERO, (0, 0)
                for state in (MATCH, INSERT, DELETE):
                    value = scores[i, j - 1, state] + model.log_transitions[j - 1, state, DELETE]
                    if value > best:
                        best, best_from = value, (j - 1, state)
                scores[i, j, DELETE] = best
                pointers[i, j, DELETE] = best_from

            emission = model.log_insert_emit[j, emit_index] if emit_index >= 0 else np.log(0.25)
            best, best_from = LOG_ZERO, (0, 0)
            for state in (MATCH, INSERT):
                value = scores[i - 1, j, state] + model.log_transitions[j, state, INSERT]
                if value > best:
                    best, best_from = value, (j, state)
            scores[i, j, INSERT] = best + emission
            pointers[i, j, INSERT] = best_from

    end_state = int(np.argmax(scores[n, L]))
    log_likelihood = float(scores[n, L, end_state])

    path: list[str] = []
    aligned: list[str] = []
    i, j, state = n, L, end_state
    while i > 0 or j > 0:
        path.append(_STATE_NAMES[state])
        if state == MATCH:
            aligned.append(seq[i - 1])
            j_prev, s_prev = pointers[i, j, MATCH]
            i, j, state = i - 1, int(j_prev), int(s_prev)
        elif state == INSERT:
            j_prev, s_prev = pointers[i, j, INSERT]
            i, j, state = i - 1, int(j_prev), int(s_prev)
        else:
            aligned.append("-")
            j_prev, s_prev = pointers[i, j, DELETE]
            j, state = int(j_prev), int(s_prev)
        if i <= 0 and j <= 0:
            break

    null = float(np.sum(_log(model.background)[codes[valid]])) if valid.any() else 0.0
    return Decoding(
        log_odds=(log_likelihood - null) / np.log(2.0),
        log_likelihood=log_likelihood,
        path="".join(reversed(path)),
        aligned="".join(reversed(aligned)),
    )


def forward(model: ProfileHMM, seq: str) -> float:
    """Log2 odds that ``seq`` was generated by the model rather than the background.

    Sums over *every* alignment of the sequence to the model instead of only the
    best one. That is the statistically right question for homology detection: a
    sequence matching the family moderately well in many ways is real evidence,
    and Viterbi throws all but one of those ways away.
    """
    codes = encode(seq)
    valid = is_canonical(codes)
    n = len(codes)
    L = model.length

    scores = np.full((n + 1, L + 1, 3), LOG_ZERO)
    scores[0, 0, MATCH] = 0.0
    for j in range(1, L + 1):
        from_state = DELETE if j > 1 else MATCH
        scores[0, j, DELETE] = (
            scores[0, j - 1, from_state] + model.log_transitions[j - 1, from_state, DELETE]
        )

    uniform = float(np.log(0.25))
    for i in range(1, n + 1):
        emit_index = int(codes[i - 1]) if valid[i - 1] else -1
        for j in range(L + 1):
            if j > 0:
                emission = (
                    float(model.log_match_emit[j, emit_index]) if emit_index >= 0 else uniform
                )
                scores[i, j, MATCH] = emission + _logsumexp(
                    scores[i - 1, j - 1, :] + model.log_transitions[j - 1, :, MATCH]
                )
                scores[i, j, DELETE] = _logsumexp(
                    scores[i, j - 1, :] + model.log_transitions[j - 1, :, DELETE]
                )
            emission = float(model.log_insert_emit[j, emit_index]) if emit_index >= 0 else uniform
            scores[i, j, INSERT] = emission + _logsumexp(
                scores[i - 1, j, :] + model.log_transitions[j, :, INSERT]
            )

    total = float(_logsumexp(scores[n, L, :]))
    null = float(np.sum(_log(model.background)[codes[valid]])) if valid.any() else 0.0
    return (total - null) / float(np.log(2.0))


def search(
    model: ProfileHMM, seq: str, *, window: int | None = None, step: int | None = None
) -> list[dict[str, float]]:
    """Slide the model along a long sequence, scoring each window.

    Windows are sized to the model by default, with 50% overlap so a match
    straddling a boundary is not missed.
    """
    window = window or int(model.length * 1.5)
    step = step or max(window // 2, 1)
    out: list[dict[str, float]] = []
    for start in range(0, max(len(seq) - window + 1, 1), step):
        chunk = seq[start : start + window]
        if len(chunk) < model.length // 2:
            break
        out.append(
            {"start": float(start), "end": float(start + len(chunk)), "bits": forward(model, chunk)}
        )
    return out

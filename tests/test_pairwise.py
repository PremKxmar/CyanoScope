"""Alignment correctness.

The important tests here compare against an *external* reference rather than
against our own output, so they can actually catch a wrong implementation:
Biopython's ``PairwiseAligner`` for scores, and independent re-scoring of the
emitted alignment for tracebacks.
"""

from __future__ import annotations

import random

import pytest

from cyanoscope.core.pairwise import METHOD_TO_MODE, align, score
from cyanoscope.core.scoring import AlignmentParams, simple_matrix

MATCH, MISMATCH, GAP_OPEN, GAP_EXTEND = 5.0, -4.0, 10.0, 0.5
PARAMS = AlignmentParams(
    matrix=simple_matrix(MATCH, MISMATCH), gap_open=GAP_OPEN, gap_extend=GAP_EXTEND
)
MODES = ["global", "local", "semiglobal", "glocal"]


def random_seq(n: int, rng: random.Random) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(seq: str, rate: float, rng: random.Random) -> str:
    out = []
    for base in seq:
        roll = rng.random()
        if roll < rate * 0.6:
            out.append(rng.choice("ACGT"))
        elif roll < rate * 0.8:
            continue
        elif roll < rate:
            out.extend([base, rng.choice("ACGT")])
        else:
            out.append(base)
    return "".join(out) or seq


def rescore(query_aligned: str, target_aligned: str, mode: str) -> float:
    """Independently score an aligned pair, honouring the mode's free end gaps."""
    n = len(query_aligned)
    lead = trail = 0
    if mode in ("semiglobal", "glocal"):
        i = 0
        while i < n and (query_aligned[i] == "-" or target_aligned[i] == "-"):
            if mode == "glocal" and query_aligned[i] != "-":
                break
            i += 1
        lead = i
        j = n
        while j > lead and (query_aligned[j - 1] == "-" or target_aligned[j - 1] == "-"):
            if mode == "glocal" and query_aligned[j - 1] != "-":
                break
            j -= 1
        trail = n - j

    total = 0.0
    open_run: str | None = None
    for k in range(lead, n - trail):
        a, b = query_aligned[k], target_aligned[k]
        if a == "-":
            total -= GAP_OPEN if open_run != "q" else GAP_EXTEND
            open_run = "q"
        elif b == "-":
            total -= GAP_OPEN if open_run != "t" else GAP_EXTEND
            open_run = "t"
        else:
            total += MATCH if a == b else MISMATCH
            open_run = None
    return total


@pytest.mark.parametrize("mode", MODES)
def test_matches_biopython(mode: str) -> None:
    """Scores must equal Biopython's optimum on randomised inputs, in every mode."""
    bio = pytest.importorskip("Bio.Align")
    aligner = bio.PairwiseAligner()
    aligner.match_score = MATCH
    aligner.mismatch_score = MISMATCH
    aligner.open_gap_score = -GAP_OPEN
    aligner.extend_gap_score = -GAP_EXTEND
    if mode == "local":
        aligner.mode = "local"
    else:
        aligner.mode = "global"
        if mode in ("semiglobal", "glocal"):
            aligner.target_end_gap_score = 0.0
        if mode == "semiglobal":
            aligner.query_end_gap_score = 0.0

    rng = random.Random(20240607)
    for _ in range(60):
        query = random_seq(rng.randint(5, 70), rng)
        target = (
            mutate(query, rng.choice([0.05, 0.2, 0.4]), rng)
            if rng.random() < 0.75
            else random_seq(rng.randint(5, 70), rng)
        )
        ours = align(query, target, PARAMS, mode=mode)  # type: ignore[arg-type]
        assert ours.score == pytest.approx(aligner.score(query, target), abs=1e-6), (
            f"{mode}: {query} vs {target}"
        )


@pytest.mark.parametrize("mode", MODES)
def test_traceback_rescores_to_reported_score(mode: str) -> None:
    """A correct score with a broken traceback is the classic DP bug; this catches it."""
    rng = random.Random(11)
    for _ in range(60):
        query = random_seq(rng.randint(6, 60), rng)
        target = mutate(query, rng.choice([0.05, 0.3]), rng)
        result = align(query, target, PARAMS, mode=mode)  # type: ignore[arg-type]
        assert rescore(result.query_aligned, result.target_aligned, mode) == pytest.approx(
            result.score, abs=1e-6
        )


@pytest.mark.parametrize("mode", MODES)
def test_aligned_rows_project_back_to_inputs(mode: str) -> None:
    """Removing gaps must recover exactly the reported input slice."""
    rng = random.Random(3)
    for _ in range(40):
        query = random_seq(rng.randint(6, 50), rng)
        target = mutate(query, 0.2, rng)
        result = align(query, target, PARAMS, mode=mode)  # type: ignore[arg-type]
        assert result.query_aligned.replace("-", "") == query[result.query_start : result.query_end]
        assert (
            result.target_aligned.replace("-", "")
            == target[result.target_start : result.target_end]
        )
        assert len(result.query_aligned) == len(result.target_aligned)


def test_score_matches_align_without_traceback() -> None:
    """The linear-memory score path must agree with the full alignment."""
    rng = random.Random(99)
    for mode in MODES:
        for _ in range(20):
            query = random_seq(rng.randint(5, 60), rng)
            target = mutate(query, 0.25, rng)
            assert score(query, target, PARAMS, mode=mode) == pytest.approx(  # type: ignore[arg-type]
                align(query, target, PARAMS, mode=mode).score,
                abs=1e-6,  # type: ignore[arg-type]
            )


def test_identical_sequences_align_perfectly() -> None:
    result = align("ACGTACGTACGT", "ACGTACGTACGT", PARAMS, mode="global")
    assert result.identity == 1.0
    assert result.score == 12 * MATCH
    assert result.cigar == "12M"
    assert "-" not in result.query_aligned


def test_single_deletion_produces_one_gap() -> None:
    result = align("ACGTACGT", "ACGACGT", PARAMS, mode="global")
    assert result.query_aligned == "ACGTACGT"
    assert result.target_aligned == "ACG-ACGT"
    assert result.cigar == "3M1I4M"


def test_affine_gaps_prefer_one_long_gap_over_several_short_ones() -> None:
    """The point of affine penalties: opening is dear, extending is cheap."""
    query = "AAAACCCCGGGGTTTT"
    target = "AAAATTTT"
    result = align(query, target, PARAMS, mode="global")
    runs = [r for r in result.target_aligned.split("A") if r]
    assert result.target_aligned.count("-") == 8
    # A single contiguous run, not scattered gaps.
    assert "-" * 8 in result.target_aligned
    assert runs


def test_local_alignment_finds_embedded_island() -> None:
    island = "ACGTACGTTGCAACGTTGCA"
    result = align(island, "TTTTTTTT" + island + "GGGGGGGG", PARAMS, mode="local")
    assert result.identity == 1.0
    assert result.target_start == 8
    assert result.target_end == 8 + len(island)


def test_glocal_places_query_inside_target_without_end_penalties() -> None:
    query = "ACGTACGTTGCA"
    target = "TTTTTTTTTT" + query + "GGGGGGGGGG"
    glocal = align(query, target, PARAMS, mode="glocal")
    global_ = align(query, target, PARAMS, mode="global")
    assert glocal.score > global_.score
    assert glocal.score == len(query) * MATCH


def test_empty_sequence_rejected() -> None:
    with pytest.raises(ValueError, match="non-empty"):
        align("", "ACGT", PARAMS)


def test_oversized_alignment_refused_with_actionable_message() -> None:
    with pytest.raises(MemoryError, match=r"chain\.align_long|score\(\)"):
        align("A" * 5000, "C" * 5000, PARAMS, max_cells=1000)


def test_ambiguous_bases_do_not_crash() -> None:
    result = align("ACGTNNNNACGT", "ACGTNNNNACGT", PARAMS, mode="global")
    assert result.length == 12


def test_method_names_map_to_modes() -> None:
    assert METHOD_TO_MODE["needleman-wunsch"] == "global"
    assert METHOD_TO_MODE["smith-waterman"] == "local"

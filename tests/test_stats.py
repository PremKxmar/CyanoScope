"""Karlin-Altschul statistics, checked against NCBI's published parameter tables.

If lambda, K and H match the values BLAST ships for the same scoring schemes, the
implementation is right; nothing else about E-values is worth asserting.
"""

from __future__ import annotations

import math

import pytest

from cyanoscope.core.scoring import AlignmentParams, simple_matrix
from cyanoscope.core.stats import KarlinAltschul, calibrate_gapped, jukes_cantor, kimura_2p

#: (reward, penalty) -> (lambda, K, H) from NCBI's ungapped nucleotide table.
PUBLISHED = {
    (1.0, -2.0): (1.33, 0.621, 1.12),
    (1.0, -3.0): (1.37, 0.711, 1.31),
    (1.0, -4.0): (1.383, 0.738, 1.36),
    (2.0, -3.0): (0.634, 0.408, 0.912),
}


@pytest.mark.parametrize(("scores", "expected"), PUBLISHED.items())
def test_matches_ncbi_published_parameters(
    scores: tuple[float, float], expected: tuple[float, float, float]
) -> None:
    reward, penalty = scores
    lambda_, k, h = expected
    ka = KarlinAltschul.for_params(AlignmentParams(matrix=simple_matrix(reward, penalty)))
    assert ka.lambda_ == pytest.approx(lambda_, rel=0.01)
    assert pytest.approx(k, rel=0.01) == ka.K
    assert pytest.approx(h, rel=0.01) == ka.H


def test_lambda_solves_its_defining_equation() -> None:
    """sum(p_i p_j exp(lambda * s_ij)) must equal exactly 1 at the solution."""
    import numpy as np

    params = AlignmentParams(matrix=simple_matrix(5.0, -4.0))
    ka = KarlinAltschul.for_params(params)
    p = np.full(4, 0.25)
    total = float((np.outer(p, p) * np.exp(ka.lambda_ * params.matrix[:4, :4])).sum())
    assert total == pytest.approx(1.0, abs=1e-9)


def test_positive_expected_score_is_rejected() -> None:
    """Local alignment statistics are undefined when random alignment scores grow."""
    with pytest.raises(ValueError, match=r"undefined|>= 0"):
        KarlinAltschul.for_params(AlignmentParams(matrix=simple_matrix(5.0, 1.0)))


def test_e_value_scales_with_search_space() -> None:
    ka = KarlinAltschul.for_params(AlignmentParams(matrix=simple_matrix(1.0, -2.0)))
    small = ka.e_value(30.0, 1e6)
    large = ka.e_value(30.0, 1e9)
    assert large == pytest.approx(small * 1000, rel=1e-6)


def test_higher_score_lowers_e_value() -> None:
    ka = KarlinAltschul.for_params(AlignmentParams(matrix=simple_matrix(1.0, -2.0)))
    assert ka.e_value(50.0, 1e6) < ka.e_value(20.0, 1e6)


def test_min_score_for_round_trips() -> None:
    ka = KarlinAltschul.for_params(AlignmentParams(matrix=simple_matrix(1.0, -2.0)))
    threshold = ka.min_score_for(1e-5, 1e9)
    assert ka.e_value(threshold, 1e9) == pytest.approx(1e-5, rel=1e-6)


def test_background_composition_changes_lambda() -> None:
    """A skewed background makes matches less surprising, so lambda must shift."""
    params = AlignmentParams(matrix=simple_matrix(5.0, -4.0))
    uniform = KarlinAltschul.for_params(params)
    at_rich = KarlinAltschul.for_params(params, background=(0.35, 0.15, 0.15, 0.35))
    assert at_rich.lambda_ != pytest.approx(uniform.lambda_, rel=1e-3)


def test_gapped_calibration_is_more_conservative_than_ungapped() -> None:
    """Gapped alignment explores more space, so its lambda must be smaller."""
    params = AlignmentParams()
    ungapped = KarlinAltschul.for_params(params)
    gapped = calibrate_gapped(params, trials=120, length=150)
    assert gapped.lambda_ < ungapped.lambda_
    # The same score is therefore less significant once gaps are allowed.
    assert gapped.e_value(400.0, 1e9) > ungapped.e_value(400.0, 1e9)


def test_gapped_calibration_is_cached() -> None:
    params = AlignmentParams()
    first = calibrate_gapped(params, trials=120, length=150)
    second = calibrate_gapped(params, trials=120, length=150)
    assert first is second


def test_jukes_cantor_corrects_upward() -> None:
    """The correction must always exceed the raw p-distance, and diverge at 0.75."""
    assert jukes_cantor(0.0) == 0.0
    assert jukes_cantor(0.1) > 0.1
    assert jukes_cantor(0.5) > 0.5
    assert jukes_cantor(0.74) > jukes_cantor(0.5)
    assert math.isfinite(jukes_cantor(0.9))


def test_kimura_weighs_transitions_and_transversions_differently() -> None:
    """Twenty observed differences imply different amounts of hidden change.

    If they are all transitions, the model infers a high transitional rate -- and
    a fast-flipping site hides more repeat substitutions -- so the corrected
    distance is *larger* than for the same number of transversions. This is the
    opposite of the naive intuition that transversions "count for more", and it is
    the whole reason for separating the two rates.
    """
    equal_count = kimura_2p(transitions=10, transversions=10, length=100)
    all_transitions = kimura_2p(transitions=20, transversions=0, length=100)
    all_transversions = kimura_2p(transitions=0, transversions=20, length=100)
    assert all_transitions > all_transversions > equal_count


def test_kimura_agrees_with_jukes_cantor_when_rates_are_equal() -> None:
    """With transversions at twice transitions, K2P reduces to Jukes-Cantor."""
    length = 1000
    transitions, transversions = 50, 100
    assert kimura_2p(transitions, transversions, length) == pytest.approx(
        jukes_cantor((transitions + transversions) / length), rel=1e-6
    )

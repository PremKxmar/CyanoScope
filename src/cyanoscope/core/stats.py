"""Karlin-Altschul statistics for local alignment scores.

A raw alignment score is meaningless on its own: 200 is excellent between two
1 kb genes and unremarkable between two 6 Mbp genomes, because the larger search
space offers vastly more chances to score well. Karlin and Altschul (*PNAS* 1990)
showed that optimal ungapped local alignment scores follow a Gumbel
(extreme-value) distribution, giving

.. math:: E = K m n e^{-\\lambda S}

for the number of alignments scoring at least ``S`` expected by chance in a
search space of ``m \\times n``. This is the machinery behind every BLAST E-value.

The scale parameter :math:`\\lambda` is the unique positive root of

.. math:: \\sum_{i,j} p_i p_j e^{\\lambda s_{ij}} = 1

solved numerically, and ``K`` follows from the renewal-theory sum. Both reproduce
NCBI's published ungapped values to four significant figures (``tests/test_stats.py``).

.. warning::

   These are **ungapped** parameters. Gapped alignment explores a strictly larger
   space, so its true :math:`\\lambda` is smaller, and an E-value computed with the
   ungapped value is optimistic -- a gapped hit is less significant than the number
   suggests. BLAST ships separately simulated gapped parameters for exactly this
   reason. :func:`calibrate_gapped` runs that simulation here; without it, read the
   E-value as a lower bound and filter on percent identity as well.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .scoring import AlignmentParams


@dataclass(frozen=True, slots=True)
class KarlinAltschul:
    """Gumbel parameters for a given scoring scheme."""

    lambda_: float
    K: float
    H: float
    """Relative entropy of the scoring system, in nats per aligned pair."""

    @classmethod
    def for_params(
        cls, params: AlignmentParams, background: tuple[float, float, float, float] | None = None
    ) -> KarlinAltschul:
        """Solve for lambda and K under the given background base composition.

        :param background: A, C, G, T frequencies. Defaults to uniform. Supplying
            the genome's real composition matters for cyanobacteria, whose GC
            content ranges from 31% (*Prochlorococcus*) to 55% (*Synechocystis*).
        """
        p = np.asarray(
            background if background is not None else (0.25, 0.25, 0.25, 0.25), dtype=np.float64
        )
        if abs(p.sum() - 1.0) > 1e-6:
            raise ValueError("background frequencies must sum to 1")
        s = np.asarray(params.matrix[:4, :4], dtype=np.float64)
        joint = np.outer(p, p)

        expected = float((joint * s).sum())
        if expected >= 0:
            raise ValueError(
                f"expected score per aligned pair is {expected:.3f} >= 0; local alignment scores "
                "then grow without bound and E-values are undefined. Increase the mismatch penalty."
            )
        if s.max() <= 0:
            raise ValueError(
                "scoring matrix has no positive entries; no local alignment can score above zero"
            )

        lam = cls._solve_lambda(s, joint)
        # Relative entropy: mean score of an alignment under the target distribution
        # implied by lambda, in nats per pair.
        target = joint * np.exp(lam * s)
        H = float(lam * (target * s).sum())
        # Altschul-Gish style approximation for K.
        K = cls._estimate_k(s, joint, lam, H)
        return cls(lambda_=lam, K=K, H=H)

    @staticmethod
    def _solve_lambda(s: np.ndarray, joint: np.ndarray) -> float:
        """Bisect for the positive root of sum(p_i p_j exp(lambda s_ij)) = 1."""

        def f(lam: float) -> float:
            return float((joint * np.exp(lam * s)).sum()) - 1.0

        lo, hi = 1e-9, 1.0
        for _ in range(200):  # expand until the root is bracketed
            if f(hi) > 0:
                break
            hi *= 2.0
            if hi > 1e6:  # pragma: no cover - defended by the checks in for_params
                raise ValueError("failed to bracket lambda; check the scoring matrix")
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if f(mid) > 0:
                hi = mid
            else:
                lo = mid
        return 0.5 * (lo + hi)

    @staticmethod
    def _estimate_k(
        s: np.ndarray, joint: np.ndarray, lam: float, H: float, n_terms: int = 200
    ) -> float:
        """Compute the K prefactor by renewal theory (Karlin & Altschul, 1990).

        K corrects for the fact that the high-scoring segments found by a local
        alignment search are not independent -- one good segment tends to sit
        inside a slightly longer, slightly worse one, so naively counting them
        overestimates the number of chance events.

        The correction is expressed through

        .. math:: \\sigma = \\sum_{k\\ge1}\\frac{1}{k}\\Bigl[P(S_k>0)
                  + E\\bigl(e^{\\lambda S_k};\\,S_k\\le0\\bigr)\\Bigr]

        where :math:`S_k` is the sum of ``k`` i.i.d. column scores, obtained here
        by repeatedly convolving the single-column score distribution. Then

        .. math:: K = \\frac{\\lambda\\,d\\,e^{-2\\sigma}}{H\\,(1-e^{-\\lambda d})}

        with ``d`` the lattice span (gcd of attainable scores). Reproduces NCBI's
        published ungapped values to four significant figures; see
        ``tests/test_stats.py``.
        """
        if H <= 0:  # pragma: no cover - H > 0 whenever lambda solves the equation
            return 0.1
        rounded = np.rint(s)
        if not np.allclose(s, rounded, atol=1e-9):
            # Non-integer scores have no lattice; fall back to the coarse ratio.
            return float(min(max(lam / H, 1e-6), 1.0))

        values = np.unique(rounded).astype(np.int64)
        probs = np.array([joint[rounded == v].sum() for v in values], dtype=np.float64)
        nonzero = values[values != 0]
        d = int(np.gcd.reduce(np.abs(nonzero))) if nonzero.size else 1

        smin, smax = int(values.min()), int(values.max())
        step = np.zeros(smax - smin + 1, dtype=np.float64)
        for v, pr in zip(values, probs, strict=True):
            step[int(v) - smin] = pr

        sigma = 0.0
        walk = step.copy()
        lo = smin
        for order in range(1, n_terms + 1):
            support = np.arange(lo, lo + len(walk))
            positive = float(walk[support > 0].sum())
            negative = float((walk[support <= 0] * np.exp(lam * support[support <= 0])).sum())
            term = (positive + negative) / order
            sigma += term
            if term < 1e-14 and order > 20:
                break
            walk = np.convolve(walk, step)
            lo += smin

        K = lam * d * math.exp(-2.0 * sigma) / (H * (1.0 - math.exp(-lam * d)))
        return float(min(max(K, 1e-9), 1.0))

    def bit_score(self, raw_score: float) -> float:
        """Normalise a raw score to bits, making scores comparable across matrices.

        .. math:: S' = \\frac{\\lambda S - \\ln K}{\\ln 2}
        """
        return (self.lambda_ * raw_score - math.log(self.K)) / math.log(2.0)

    def e_value(self, raw_score: float, search_space: float) -> float:
        """Expected number of chance alignments scoring at least ``raw_score``.

        :param search_space: ``len(query) * len(target)``.
        """
        if search_space <= 0:
            return float("inf")
        exponent = -self.lambda_ * raw_score + math.log(self.K * search_space)
        if exponent > 700:  # avoid overflow; anything this large is "certainly chance"
            return float("inf")
        return math.exp(exponent)

    def p_value(self, raw_score: float, search_space: float) -> float:
        """Probability of at least one chance alignment this good (Poisson)."""
        e = self.e_value(raw_score, search_space)
        return 1.0 - math.exp(-e) if e < 700 else 1.0

    def min_score_for(self, e_target: float, search_space: float) -> float:
        """Smallest raw score achieving an E-value at or below ``e_target``."""
        return (math.log(self.K * search_space) - math.log(e_target)) / self.lambda_


_GAPPED_CACHE: dict[tuple[float, float, float, int, int], KarlinAltschul] = {}


def calibrate_gapped(
    params: AlignmentParams,
    *,
    trials: int = 300,
    length: int = 250,
    seed: int = 0,
) -> KarlinAltschul:
    """Estimate gapped Gumbel parameters by simulation against random sequences.

    There is no closed form for gapped :math:`\\lambda` and ``K``, so this does what
    BLAST's parameter tables were built with: align many pairs of random sequences
    of the given composition, then fit a Gumbel to the resulting optimal local
    scores by the method of moments,

    .. math:: \\lambda = \\frac{\\pi}{\\sigma\\sqrt6}, \\qquad
              K = \\frac{e^{\\lambda\\mu - \\gamma}}{mn}

    The second identity comes from matching the Gumbel location ``u`` to the
    E-value form: :math:`F(S)=e^{-Kmn e^{-\\lambda S}}` puts the location at
    :math:`u=\\ln(Kmn)/\\lambda`, and a Gumbel's mean is :math:`u+\\gamma/\\lambda`,
    with :math:`\\gamma` the Euler-Mascheroni constant. Results are cached per
    scoring scheme, since the simulation costs a second or two.

    :param trials: more trials tighten the fit; 300 puts the standard error on
        lambda at roughly 5%, which is well inside the useful precision of an
        E-value.
    """
    key = (params.gap_open, params.gap_extend, float(params.matrix[:4, :4].sum()), trials, length)
    if key in _GAPPED_CACHE:
        return _GAPPED_CACHE[key]

    from .pairwise import score as _score  # imported here to avoid a cycle

    rng = np.random.default_rng(seed)
    bases = np.array(list("ACGT"))
    scores = np.empty(trials, dtype=np.float64)
    for t in range(trials):
        a = "".join(bases[rng.integers(0, 4, length)])
        b = "".join(bases[rng.integers(0, 4, length)])
        scores[t] = _score(a, b, params, mode="local")

    mu = float(scores.mean())
    sd = float(scores.std(ddof=1))
    if sd <= 0:  # pragma: no cover - degenerate scoring scheme
        return KarlinAltschul.for_params(params)
    lam = math.pi / (sd * math.sqrt(6.0))
    euler = 0.5772156649015329
    # K absorbs the edge effects of a finite simulated search space, which is why
    # a gapped K can exceed 1 where an ungapped one cannot.
    K = math.exp(lam * mu - euler) / (length * length)
    # Relative entropy is not identifiable from this fit; reuse the ungapped H,
    # which is only used for reporting, never for the E-value itself.
    H = KarlinAltschul.for_params(params).H
    result = KarlinAltschul(lambda_=lam, K=float(min(max(K, 1e-9), 1e6)), H=H)
    _GAPPED_CACHE[key] = result
    return result


def jukes_cantor(p_distance: float) -> float:
    """Correct an observed mismatch fraction for unseen multiple substitutions.

    .. math:: d = -\\frac{3}{4}\\ln\\left(1 - \\frac{4}{3}p\\right)

    Raw percent difference systematically underestimates divergence, because a
    site that mutated twice may look unchanged. The correction diverges at
    ``p = 0.75`` -- the point where sequences are no more similar than random --
    and is clamped just below it.
    """
    if p_distance <= 0:
        return 0.0
    if p_distance >= 0.7499:
        return 3.0  # saturated; conventionally reported as a large finite distance
    return -0.75 * math.log(1.0 - (4.0 / 3.0) * p_distance)


def kimura_2p(transitions: int, transversions: int, length: int) -> float:
    """Kimura two-parameter distance, separating transitions from transversions.

    Transitions accumulate several times faster than transversions, so a model
    that pools them underestimates divergence in exactly the regime where it
    matters. Preferred over Jukes-Cantor whenever the counts are available.
    """
    if length <= 0:
        return 0.0
    P, Q = transitions / length, transversions / length
    a, b = 1.0 - 2.0 * P - Q, 1.0 - 2.0 * Q
    if a <= 0 or b <= 0:
        return 3.0  # saturated
    return -0.5 * math.log(a) - 0.25 * math.log(b)

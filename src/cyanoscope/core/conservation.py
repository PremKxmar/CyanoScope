"""Column-wise conservation analysis of a multiple sequence alignment.

Three views of the same alignment, each answering a different question:

* **Shannon entropy** -- how variable is this column, on its own terms?
* **Information content** -- how surprising is it relative to background composition?
  The distinction matters in a 31% GC genome, where an all-A column is much less
  remarkable than an all-G one.
* **Bayesian posterior** -- given how few sequences we have, how confident are we
  that this column is genuinely constrained rather than uniform by luck?

The last is the one the original version of this project attempted. It computed
``conservation * (1 - prior) + prior``, which is not a posterior of anything: it
is a linear rescaling of the observed frequency that returns a number bounded
away from 0 regardless of the evidence. The version here does the actual
Dirichlet-multinomial calculation, which -- unlike a rescaling -- gets *less*
confident when there are fewer sequences.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

from .alphabet import PROFILE_ALPHABET

#: ``math.lgamma`` over an array. Avoids a SciPy dependency for the one special
#: function this module needs; the arrays involved are four elements wide.
_lgamma = np.frompyfunc(math.lgamma, 1, 1)


def gammaln(x: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """Log of the gamma function, elementwise."""
    result = _lgamma(np.asarray(x, dtype=np.float64))
    return np.asarray(result, dtype=np.float64)


@dataclass(frozen=True, slots=True)
class ConservationProfile:
    """Per-column conservation statistics for an alignment."""

    entropy: npt.NDArray[np.float64]
    """Shannon entropy in bits; 0 = invariant, 2 = maximally variable."""
    information: npt.NDArray[np.float64]
    """Bits of information relative to the background distribution."""
    posterior: npt.NDArray[np.float64]
    """Posterior probability that the column is conserved rather than uniform."""
    gap_fraction: npt.NDArray[np.float64]
    identity: npt.NDArray[np.float64]
    """Fraction of the most common base among non-gap residues."""
    consensus: str

    @property
    def length(self) -> int:
        return len(self.entropy)

    def windowed(self, window: int = 20) -> npt.NDArray[np.float64]:
        """Information content smoothed over a sliding window.

        Individual columns are noisy at these alignment depths; conserved *regions*
        are the biologically meaningful unit.
        """
        # Clamp to the alignment length: np.convolve(mode="same") returns
        # max(len(signal), len(kernel)), so a window wider than the alignment
        # would silently return more values than there are columns.
        window = min(window, self.length)
        if window <= 1:
            return self.information
        kernel = np.ones(window) / window
        return np.convolve(self.information, kernel, mode="same")

    def as_dict(self) -> dict[str, object]:
        return {
            "length": self.length,
            "consensus": self.consensus,
            "entropy": [round(float(x), 4) for x in self.entropy],
            "information": [round(float(x), 4) for x in self.information],
            "posterior": [round(float(x), 4) for x in self.posterior],
            "gap_fraction": [round(float(x), 4) for x in self.gap_fraction],
            "identity": [round(float(x), 4) for x in self.identity],
        }


@dataclass(frozen=True, slots=True)
class Region:
    """A contiguous run of conserved columns."""

    start: int
    end: int
    mean_information: float
    mean_posterior: float
    consensus: str

    @property
    def length(self) -> int:
        return self.end - self.start


def _log_beta_multinomial(counts: npt.NDArray[np.float64], alpha: npt.NDArray[np.float64]) -> float:
    """Log marginal likelihood of counts under a Dirichlet-multinomial."""
    return float(
        math.lgamma(float(alpha.sum()))
        - math.lgamma(float(counts.sum() + alpha.sum()))
        + float(np.sum(gammaln(counts + alpha)) - np.sum(gammaln(alpha)))
    )


def profile(
    rows: list[str],
    *,
    background: npt.NDArray[np.float64] | None = None,
    concentration: float = 0.1,
    prior_conserved: float = 0.3,
) -> ConservationProfile:
    """Compute per-column conservation statistics.

    The posterior compares two models for each column, using the counts as
    evidence rather than a point estimate:

    * **conserved** -- a Dirichlet prior with concentration well below 1, which
      favours distributions concentrated on a single base;
    * **variable** -- a Dirichlet matching the background composition.

    Their marginal likelihoods (Dirichlet-multinomial, so the unknown base
    frequencies are integrated out rather than fitted) combine with the prior
    through Bayes' rule. Because the evidence is integrated, a column of three
    identical bases yields a visibly weaker posterior than a column of twenty --
    which is the entire point of doing this probabilistically.

    :param concentration: Dirichlet concentration for the conserved model. Lower
        means a stronger prior belief that conserved columns are near-pure.
    :param prior_conserved: prior probability that any given column is conserved.
    """
    if not rows:
        raise ValueError("need at least one aligned row")
    widths = {len(r) for r in rows}
    if len(widths) != 1:
        raise ValueError(f"alignment rows have differing lengths: {sorted(widths)}")

    depth = len(rows)
    width = widths.pop()
    bg = np.full(4, 0.25) if background is None else np.asarray(background, dtype=np.float64)

    arr = np.array([list(r) for r in rows])
    counts = np.zeros((width, 4), dtype=np.float64)
    for j, base in enumerate(PROFILE_ALPHABET):
        counts[:, j] = (arr == base).sum(axis=0)
    gaps = (arr == "-").sum(axis=0).astype(np.float64)

    totals = counts.sum(axis=1)
    safe = np.where(totals > 0, totals, 1.0)
    freqs = counts / safe[:, None]

    with np.errstate(divide="ignore", invalid="ignore"):
        entropy = -np.nansum(np.where(freqs > 0, freqs * np.log2(freqs), 0.0), axis=1)
        information = np.nansum(np.where(freqs > 0, freqs * np.log2(freqs / bg), 0.0), axis=1)

    alpha_conserved = np.full(4, concentration)
    alpha_variable = bg * 4.0
    posterior = np.zeros(width)
    log_prior_ratio = np.log(prior_conserved / (1.0 - prior_conserved))
    for i in range(width):
        if totals[i] == 0:
            posterior[i] = 0.0
            continue
        log_bf = _log_beta_multinomial(counts[i], alpha_conserved) - _log_beta_multinomial(
            counts[i], alpha_variable
        )
        posterior[i] = 1.0 / (1.0 + np.exp(-(log_bf + log_prior_ratio)))

    identity = np.where(totals > 0, counts.max(axis=1) / safe, 0.0)
    consensus = "".join(
        "-" if gaps[i] > depth / 2 else PROFILE_ALPHABET[int(np.argmax(counts[i]))]
        for i in range(width)
    )

    return ConservationProfile(
        entropy=entropy,
        information=information,
        posterior=posterior,
        gap_fraction=gaps / depth,
        identity=identity,
        consensus=consensus,
    )


def conserved_regions(
    prof: ConservationProfile,
    *,
    min_posterior: float = 0.9,
    min_length: int = 10,
    max_gap_fraction: float = 0.5,
    allowed_breaks: int = 2,
) -> list[Region]:
    """Merge conserved columns into contiguous regions.

    :param allowed_breaks: tolerate this many consecutive non-conserved columns
        inside a region. Without this, a single variable site splits one conserved
        domain into two, which is an artefact of per-column thresholding rather
        than a real boundary.
    """
    passing = (prof.posterior >= min_posterior) & (prof.gap_fraction <= max_gap_fraction)
    regions: list[Region] = []
    start: int | None = None
    breaks = 0

    for i in range(prof.length + 1):
        ok = bool(passing[i]) if i < prof.length else False
        if ok:
            if start is None:
                start = i
            breaks = 0
        elif start is not None:
            breaks += 1
            if breaks > allowed_breaks or i == prof.length:
                end = i - breaks + 1
                if end - start >= min_length:
                    regions.append(
                        Region(
                            start=start,
                            end=end,
                            mean_information=float(prof.information[start:end].mean()),
                            mean_posterior=float(prof.posterior[start:end].mean()),
                            consensus=prof.consensus[start:end],
                        )
                    )
                start = None
                breaks = 0
    return regions


def jensen_shannon(p: npt.NDArray[np.float64], q: npt.NDArray[np.float64]) -> float:
    """Jensen-Shannon divergence between two distributions, in bits.

    Symmetric and bounded by 1, unlike KL divergence, which makes it usable as a
    distance between two alignment columns or two whole profiles.
    """
    p = np.asarray(p, dtype=np.float64)
    q = np.asarray(q, dtype=np.float64)
    m = 0.5 * (p + q)
    with np.errstate(divide="ignore", invalid="ignore"):
        kl_pm = np.nansum(np.where(p > 0, p * np.log2(p / m), 0.0))
        kl_qm = np.nansum(np.where(q > 0, q * np.log2(q / m), 0.0))
    return float(0.5 * (kl_pm + kl_qm))

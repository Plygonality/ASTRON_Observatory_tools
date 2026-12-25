"""Bayesian parameter estimation with emcee, with explicit priors and convergence checks."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from astropy.table import Table

from achird_radio.core.errors import ConvergenceError, InvalidDataError, need


@dataclass(frozen=True)
class Uniform:
    lo: float
    hi: float

    def __post_init__(self) -> None:
        if not (np.isfinite([self.lo, self.hi]).all() and self.lo < self.hi):
            raise InvalidDataError("A uniform prior needs finite limits with lo < hi.")

    def logp(self, x: float) -> float:
        return -np.log(self.hi - self.lo) if self.lo <= x <= self.hi else -np.inf

    def draw(self, r: np.random.Generator, n: int) -> np.ndarray:
        return r.uniform(self.lo, self.hi, n)


@dataclass(frozen=True)
class Normal:
    mean: float
    sigma: float
    lo: float = -np.inf  # truncation; the density is not renormalised, which only matters for evidences
    hi: float = np.inf

    def logp(self, x: float) -> float:
        return -0.5 * ((x - self.mean) / self.sigma) ** 2 if self.lo <= x <= self.hi else -np.inf

    def draw(self, r: np.random.Generator, n: int) -> np.ndarray:
        return np.clip(r.normal(self.mean, self.sigma, n), self.lo, self.hi)


@dataclass
class Posterior:
    names: tuple[str, ...]
    samples: np.ndarray  # (sample, parameter), thinned to about independent ones
    log_prob: np.ndarray
    autocorr: np.ndarray
    acceptance: float
    priors: dict

    def summary(self, confidence: float = 0.68) -> Table:
        a = 50 * (1 - confidence)
        q = np.percentile(self.samples, [a, 50, 100 - a], axis=0)
        t = Table({"parameter": self.names, "median": q[1], "minus": q[1] - q[0], "plus": q[2] - q[1], "best": self.samples[np.argmax(self.log_prob)]})
        t.meta.update(confidence=confidence, n_independent=len(self.samples), priors={k: str(v) for k, v in self.priors.items()})
        return t


def sample(log_likelihood: Callable[[np.ndarray], float], priors: dict[str, Uniform | Normal], start: np.ndarray | None = None, n_walkers: int | None = None, max_steps: int = 50_000, check_every: int = 1000,
           seed: int = 0, require_convergence: bool = True) -> Posterior:
    """Sample a posterior until the chain is at least 50 autocorrelation times long and that time is stable to 5 %.

    A chain that has not converged after ``max_steps`` raises :class:`ConvergenceError`, unless ``require_convergence`` is false. Ensemble samplers mix badly above some 20 parameters and between separate modes.
    """
    emcee = need("emcee", "stats", "Bayesian fits")
    names, pr = tuple(priors), list(priors.values())
    nd = len(names)
    nw = n_walkers or max(4 * nd, 24)
    rng = np.random.default_rng(seed)

    def lnp(t: np.ndarray) -> float:
        p = sum(q.logp(x) for q, x in zip(pr, t))
        if not np.isfinite(p):
            return -np.inf
        v = log_likelihood(t)
        return p + v if np.isfinite(v) else -np.inf

    p0 = np.array([q.draw(rng, 50 * nw) for q in pr]).T
    if start is not None:
        width = np.array([np.std(p0[:, i]) for i in range(nd)])
        p0 = np.asarray(start, float) + 1e-3 * width * rng.normal(size=(50 * nw, nd))
    good = np.array([np.isfinite(lnp(x)) for x in p0])
    if good.sum() < nw:
        raise InvalidDataError("Too few starting points have a finite probability. Check the priors, or give a start.")
    p0 = p0[good]
    if start is None:  # start from the better points of a prior sample
        p0 = p0[np.argsort([-lnp(x) for x in p0])]
    legacy = np.random.RandomState(seed)  # noqa: NPY002 - emcee needs the legacy generator
    s = emcee.EnsembleSampler(nw, nd, lnp)
    s.random_state = legacy.get_state()
    state, old = p0[:nw], np.full(nd, np.inf)
    ok = False
    for _ in range(max(1, max_steps // check_every)):
        state = s.run_mcmc(state, check_every, skip_initial_state_check=True)
        tau = s.get_autocorr_time(tol=0)
        ok = bool(np.all(tau * 50 < s.iteration) and np.all(np.abs(old - tau) < 0.05 * tau))
        old = tau
        if ok:
            break
    if not ok and require_convergence:
        raise ConvergenceError(f"The chain did not converge in {s.iteration} steps (autocorrelation times {np.round(tau, 1)}).")
    burn, thin = int(5 * np.nanmax(tau)), max(1, int(np.nanmax(tau) / 2))
    return Posterior(names, s.get_chain(discard=burn, thin=thin, flat=True), s.get_log_prob(discard=burn, thin=thin, flat=True), tau, float(np.mean(s.acceptance_fraction)), dict(priors))


def fit_line(x: np.ndarray, y: np.ndarray, ex: np.ndarray | float = 0.0, ey: np.ndarray | float = 0.0, upper_limit: np.ndarray | None = None, **kw) -> Posterior:
    """Straight line ``y = a (x − x̄) + b`` with Gaussian intrinsic scatter, errors in both coordinates and upper limits in y.

    Marginalises over the true x with a flat prior, which is accurate when the errors in x are small compared with the spread in x; otherwise the slope is biased low (Kelly 2007). The slope has a prior that is flat in angle.
    """
    from scipy.special import log_ndtr

    x, y = np.asarray(x, float), np.asarray(y, float)
    ex, ey = np.broadcast_to(np.asarray(ex, float), x.shape), np.broadcast_to(np.asarray(ey, float), x.shape)
    lim = np.zeros(len(x), bool) if upper_limit is None else np.asarray(upper_limit, bool)
    if (~lim).sum() < 4:
        raise InvalidDataError("A line with scatter needs at least 4 detections.")
    if np.median(ex) > 0.3 * np.std(x):
        raise InvalidDataError("The errors in x are not small compared with the spread in x; this likelihood would bias the slope. Use a full hierarchical model.")
    x0 = float(np.mean(x))
    a0, b0 = np.polyfit(x[~lim] - x0, y[~lim], 1)
    sd = float(np.std(y[~lim] - a0 * (x[~lim] - x0) - b0)) or 1e-3

    def ll(t: np.ndarray) -> float:
        th, b, lns = t
        a = np.tan(th)
        v = np.exp(2 * lns) + ey**2 + (a * ex) ** 2
        r = (y - a * (x - x0) - b) / np.sqrt(v)
        return float(np.sum(np.where(lim, log_ndtr(r), -0.5 * r**2 - 0.5 * np.log(2 * np.pi * v))))

    sy = max(np.ptp(y), sd)
    p = sample(ll, {"theta": Uniform(-np.pi / 2 + 1e-6, np.pi / 2 - 1e-6), "intercept": Uniform(b0 - 20 * sy, b0 + 20 * sy), "ln_scatter": Uniform(np.log(1e-4 * sd), np.log(20 * sd))},
               start=np.array([np.arctan(a0), b0, np.log(0.7 * sd)]), **kw)
    p.samples = np.c_[np.tan(p.samples[:, 0]), p.samples[:, 1], np.exp(p.samples[:, 2])]
    p.names = ("slope", "intercept_at_mean_x", "scatter")
    p.priors["x_mean"] = x0
    return p

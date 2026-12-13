"""Model C: Bayesian Arrival-Time Spread Likelihood (Eddy-Trapped vs Untrapped Release)
against 2015-2016 Western Indian Ocean (WIO) MH370 Debris Recoveries.

Uses historical NOAA GDP drifters (2005-2024, strictly excluding 2014) to derive
empirical 7th-arc -> WIO transit-time kernels P_0(t_transit | lat_band), then
evaluates exact marginal likelihoods and Bayes Factors ln BF_10 via deterministic
quadrature comparing:
  M0: Untrapped release (T = T_transit + delta_beach)
  M1: Eddy-trapped mixture (prob 1-f escapes; prob f trapped for Exp(tau_trap))
  M2: Pure uniform trap (f = 1)
"""
from __future__ import annotations

import datetime as dt
import numpy as np
from scipy import stats

from src.arc_geometry import get_debris_days


LAT_BANDS = [
    ("25S-30S", -30.0, -25.0),
    ("30S-35S", -35.0, -30.0),
    ("35S-40S", -40.0, -35.0),
]


def extract_historical_wio_transits(
    gdp: dict[str, np.ndarray],
    exclude_year: int = 2014,
    corridor_lon: tuple[float, float] = (85.0, 108.0),
    wio_lon_max: float = 60.0,
    wio_lat_bounds: tuple[float, float] = (-35.0, -5.0),
) -> dict[str, dict]:
    """Extract empirical transit times (days) from 7th-arc corridor to WIO (lon <= 60E)
    using historical NOAA GDP drifters (excluding `exclude_year` to prevent leakage).
    """
    t_excl_0 = dt.datetime(exclude_year, 1, 1, tzinfo=dt.timezone.utc).timestamp()
    t_excl_1 = dt.datetime(exclude_year, 12, 31, 23, 59, 59, tzinfo=dt.timezone.utc).timestamp()

    ids = gdp["drifter_id"]
    ts = gdp["time_sec"]
    lats = gdp["lat"]
    lons = gdp["lon"]

    # Pre-filter to drifters that ever visit corridor AND ever reach WIO
    in_corr = (lons >= corridor_lon[0]) & (lons <= corridor_lon[1]) & (lats >= -40.0) & (lats <= -25.0)
    in_wio = (lons <= wio_lon_max) & (lats >= wio_lat_bounds[0]) & (lats <= wio_lat_bounds[1])
    cand_ids = np.intersect1d(np.unique(ids[in_corr]), np.unique(ids[in_wio]))

    transits_by_band: dict[str, list[float]] = {name: [] for name, _, _ in LAT_BANDS}

    for did in cand_ids:
        m = ids == did
        t_d = ts[m]
        la_d = lats[m]
        lo_d = lons[m]
        order = np.argsort(t_d)
        t_d, la_d, lo_d = t_d[order], la_d[order], lo_d[order]

        c_mask = (lo_d >= corridor_lon[0]) & (lo_d <= corridor_lon[1]) & (la_d >= -40.0) & (la_d <= -25.0)
        if not np.any(c_mask):
            continue
        c_idx = int(np.argmax(c_mask))
        t_start = float(t_d[c_idx])
        if t_excl_0 <= t_start <= t_excl_1:
            continue
        lat_start = float(la_d[c_idx])

        # First WIO arrival strictly after corridor passage
        after = np.arange(len(t_d)) > c_idx
        w_mask = after & (lo_d <= wio_lon_max) & (la_d >= wio_lat_bounds[0]) & (la_d <= wio_lat_bounds[1])
        if not np.any(w_mask):
            continue
        w_idx = int(np.argmax(w_mask))
        dt_days = (float(t_d[w_idx]) - t_start) / 86400.0
        if 60.0 <= dt_days <= 1500.0:
            for name, lo_lat, hi_lat in LAT_BANDS:
                if lo_lat <= lat_start < hi_lat or (hi_lat == -25.0 and lat_start == -25.0):
                    transits_by_band[name].append(dt_days)
                    break

    # Fit Log-Normal distribution per band (with fallback pooled prior if a band is sparse)
    all_transits = [x for vals in transits_by_band.values() for x in vals]
    if len(all_transits) < 5:
        raise RuntimeError(f"Insufficient historical WIO-reaching drifters: {len(all_transits)}")

    all_log = np.log(np.asarray(all_transits, dtype=np.float64))
    pool_mu = float(np.mean(all_log))
    pool_sd = float(np.std(all_log, ddof=1))

    kernels = {}
    for name, lo_lat, hi_lat in LAT_BANDS:
        vals = np.asarray(transits_by_band[name], dtype=np.float64)
        n = len(vals)
        if n >= 5:
            lv = np.log(vals)
            # Empirical Bayes shrinkage toward pooled log-sd for stability when n is moderate
            w = n / (n + 5.0)
            mu = float(np.mean(lv))
            sd = float(np.sqrt(w * np.var(lv, ddof=1) + (1.0 - w) * (pool_sd ** 2)))
            ks_stat, ks_p = stats.kstest(vals, "lognorm", args=(sd, 0.0, np.exp(mu)))
        else:
            mu, sd = pool_mu, pool_sd
            ks_stat, ks_p = float("nan"), float("nan")
        kernels[name] = {
            "band": name,
            "lat_min": lo_lat,
            "lat_max": hi_lat,
            "n_drifters": n,
            "median_days": float(np.median(vals)) if n else float(np.exp(mu)),
            "iqr_days": float(np.percentile(vals, 75) - np.percentile(vals, 25)) if n else 0.0,
            "lognorm_mu": mu,
            "lognorm_sigma": sd,
            "ks_stat": float(ks_stat),
            "ks_p": float(ks_p),
        }
    return kernels


def _convolve_lognorm_exp(
    t_grid: np.ndarray,
    ln_mu: float,
    ln_sigma: float,
    exp_means: list[float],
) -> np.ndarray:
    """Numerically convolve LogNormal(ln_mu, ln_sigma) with one or more Exponential(mean) PDFs
    on a uniform positive time grid `t_grid` (dt = 1 day).
    """
    dt = float(t_grid[1] - t_grid[0])
    pdf = stats.lognorm.pdf(t_grid, s=ln_sigma, scale=np.exp(ln_mu))
    pdf = np.nan_to_num(pdf, nan=0.0, posinf=0.0, neginf=0.0)
    s = np.sum(pdf) * dt
    if s > 0:
        pdf /= s

    n = len(t_grid)
    for m in exp_means:
        if m <= 0.0:
            continue
        k = (1.0 / m) * np.exp(-t_grid / m)
        k /= np.sum(k) * dt
        # Causal discrete convolution truncated to grid length
        conv = np.convolve(pdf, k, mode="full")[:n] * dt
        s2 = np.sum(conv) * dt
        if s2 > 0:
            conv /= s2
        pdf = conv
    return np.clip(pdf, 1e-300, None)


class BayesianArrivalModel:
    """Precomputed quadrature grid for fast, exact marginal likelihood & Bayes Factor evaluation."""

    def __init__(
        self,
        kernels: dict[str, dict],
        beach_grid: np.ndarray | None = None,
        f_trap_grid: np.ndarray | None = None,
        tau_trap_grid: np.ndarray | None = None,
        t_max: int = 1600,
    ) -> None:
        self.kernels = kernels
        self.bands = list(kernels.keys())
        self.beach_grid = beach_grid if beach_grid is not None else np.array([15.0, 30.0, 60.0, 90.0, 120.0])
        self.f_trap_grid = f_trap_grid if f_trap_grid is not None else np.array([0.2, 0.4, 0.6, 0.8, 1.0])
        self.tau_trap_grid = tau_trap_grid if tau_trap_grid is not None else np.array([30.0, 60.0, 90.0, 120.0, 150.0, 180.0])
        self.t_grid = np.arange(0.5, t_max + 0.5, 1.0)  # 1-day grid

        # Precompute base (untrapped) PDFs: shape (n_bands, n_beach, n_t)
        nb, nbe = len(self.bands), len(self.beach_grid)
        nt = len(self.t_grid)
        ntau = len(self.tau_trap_grid)
        self.pdf_base = np.zeros((nb, nbe, nt), dtype=np.float64)
        self.pdf_trapped = np.zeros((nb, nbe, ntau, nt), dtype=np.float64)

        for bi, bname in enumerate(self.bands):
            mu = kernels[bname]["lognorm_mu"]
            sd = kernels[bname]["lognorm_sigma"]
            for ei, m_beach in enumerate(self.beach_grid):
                self.pdf_base[bi, ei] = _convolve_lognorm_exp(self.t_grid, mu, sd, [float(m_beach)])
                for ti, tau in enumerate(self.tau_trap_grid):
                    self.pdf_trapped[bi, ei, ti] = _convolve_lognorm_exp(
                        self.t_grid, mu, sd, [float(m_beach), float(tau)]
                    )

    def evaluate(self, obs_days: np.ndarray, is_real_mh370: bool = False, allow_unblind: bool = False) -> dict:
        """Evaluate M0 (untrapped), M1 (mixture trapped), M2 (pure trapped) marginal log-likelihoods."""
        if is_real_mh370 and not allow_unblind:
            raise PermissionError("BLINDING VIOLATION: Real MH370 arrival scoring locked until allow_unblind=True!")

        idx = np.clip(np.round(obs_days - 0.5).astype(int), 0, len(self.t_grid) - 1)

        # M0: uniform prior over (band, beach)
        ll0 = np.sum(np.log(self.pdf_base[:, :, idx]), axis=-1)  # (nb, nbe)
        log_z0 = float(np.logaddexp.reduce(ll0.ravel()) - np.log(ll0.size))

        # M1: uniform prior over (band, beach, f_trap, tau_trap)
        nb, nbe = len(self.bands), len(self.beach_grid)
        nf, ntau = len(self.f_trap_grid), len(self.tau_trap_grid)
        ll1 = np.zeros((nb, nbe, nf, ntau), dtype=np.float64)
        p_base_obs = self.pdf_base[:, :, idx]  # (nb, nbe, n_obs)
        p_trap_obs = self.pdf_trapped[:, :, :, idx]  # (nb, nbe, ntau, n_obs)
        for fi, f in enumerate(self.f_trap_grid):
            mix = (1.0 - f) * p_base_obs[:, :, None, :] + f * p_trap_obs
            ll1[:, :, fi, :] = np.sum(np.log(np.clip(mix, 1e-300, None)), axis=-1)

        log_z1 = float(np.logaddexp.reduce(ll1.ravel()) - np.log(ll1.size))

        # M2: pure uniform trap (f = 1.0, last index of f_trap_grid)
        ll2 = ll1[:, :, -1, :]
        log_z2 = float(np.logaddexp.reduce(ll2.ravel()) - np.log(ll2.size))

        # Posterior expectations under M1
        w1 = np.exp(ll1 - np.max(ll1))
        w1 /= np.sum(w1)
        band_post = {self.bands[bi]: float(np.sum(w1[bi])) for bi in range(nb)}
        post_f = float(np.sum(w1 * self.f_trap_grid[None, None, :, None]))
        post_tau = float(np.sum(w1 * self.tau_trap_grid[None, None, None, :]))
        post_beach = float(np.sum(w1 * self.beach_grid[None, :, None, None]))

        # Posterior over bands under M0
        w0 = np.exp(ll0 - np.max(ll0))
        w0 /= np.sum(w0)
        band_post_m0 = {self.bands[bi]: float(np.sum(w0[bi])) for bi in range(nb)}

        return {
            "n_obs": int(len(obs_days)),
            "obs_median_days": float(np.median(obs_days)),
            "obs_iqr_days": float(np.percentile(obs_days, 75) - np.percentile(obs_days, 25)),
            "log_Z_M0_untrapped": log_z0,
            "log_Z_M1_eddy_mix": log_z1,
            "log_Z_M2_pure_trap": log_z2,
            "ln_BF_10": float(log_z1 - log_z0),
            "ln_BF_20": float(log_z2 - log_z0),
            "post_M1_band_probs": band_post,
            "post_M0_band_probs": band_post_m0,
            "post_M1_mean_f_trap": post_f,
            "post_M1_mean_tau_trap_days": post_tau,
            "post_M1_mean_beach_days": post_beach,
            "max_ll_M0": float(np.max(ll0)),
            "max_ll_M1": float(np.max(ll1)),
        }

    def sample_synthetic_catalog(
        self,
        n_obs: int,
        band: str,
        f_trap: float,
        tau_trap: float,
        beach_mean: float,
        rng: np.random.Generator,
    ) -> np.ndarray:
        """Draw synthetic WIO recovery times from the generative model."""
        k = self.kernels[band]
        t_tr = rng.lognormal(mean=k["lognorm_mu"], sigma=k["lognorm_sigma"], size=n_obs)
        t_beach = rng.exponential(scale=beach_mean, size=n_obs)
        if f_trap > 0.0 and tau_trap > 0.0:
            is_trapped = rng.random(n_obs) < f_trap
            t_trap = np.where(is_trapped, rng.exponential(scale=tau_trap, size=n_obs), 0.0)
        else:
            t_trap = np.zeros(n_obs)
        return np.sort(t_tr + t_beach + t_trap)


def score_real_mh370(
    model: BayesianArrivalModel,
    include_secondary: bool = False,
    allow_unblind: bool = False,
) -> dict:
    """Score real published MH370 WIO debris dates (requires allow_unblind=True)."""
    days = get_debris_days(include_secondary=include_secondary)
    return model.evaluate(days, is_real_mh370=True, allow_unblind=allow_unblind)

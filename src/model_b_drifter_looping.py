"""Model B: Real NOAA GDP Drifter-Looping & Residence-Time Classifier.

Operates independently of satellite altimetry on 6-hourly NOAA Global Drifter Program
trajectories (2005-2024) crossing the 7th-arc corridor (25S-40S, 85E-108E).
Applies a 2-day low-pass filter to remove near-inertial oscillations (T_i = 18.6-28.3 h
at 25S-40S) before computing sub-inertial mesoscale winding number and Veneziani spin.
"""
from __future__ import annotations

import datetime as dt
import pathlib
import numpy as np
from scipy.ndimage import uniform_filter1d

from src.arc_geometry import haversine_km, min_dist_to_arc7_km

METERS_PER_DEG = 111_319.49079327358


def load_gdp_tracks(npz_path: str | pathlib.Path) -> dict[str, np.ndarray]:
    """Load raw NOAA GDP Indian Ocean tracks (.npz)."""
    d = np.load(npz_path, allow_pickle=False)
    return {
        "drifter_id": d["drifter_id"],
        "time_sec": d["time_sec"],
        "lat": d["lat"].astype(np.float64),
        "lon": d["lon"].astype(np.float64),
        "undrogued": d["undrogued"].astype(bool),
    }


def classify_drifter_segment(
    time_days: np.ndarray,
    lat: np.ndarray,
    lon: np.ndarray,
    undrogued: bool = False,
    loop_thresh: float = 1.5,
    trap_radius_km: float = 250.0,
) -> dict | None:
    """Classify a single drifter segment (regularly or quasi-regularly sampled)."""
    if len(time_days) < 20:
        return None
    order = np.argsort(time_days)
    t = time_days[order]
    la = lat[order]
    lo = lon[order]
    # Remove duplicate timestamps
    keep = np.concatenate([[True], np.diff(t) > 1e-4])
    t, la, lo = t[keep], la[keep], lo[keep]
    if len(t) < 20 or (t[-1] - t[0]) < 10.0:
        return None

    # Resample onto uniform 0.25-day (6-hour) grid for clean filtering
    dt_step = 0.25
    t_grid = np.arange(t[0], t[-1] + 1e-9, dt_step)
    if len(t_grid) < 40:
        return None
    la_g = np.interp(t_grid, t, la)
    lo_g = np.interp(t_grid, t, lo)

    # Compute velocities (m/s)
    dt_sec = dt_step * 86400.0
    v = np.gradient(la_g) * METERS_PER_DEG / dt_sec
    u = np.gradient(lo_g) * METERS_PER_DEG * np.cos(np.deg2rad(la_g)) / dt_sec

    # 2.25-day (9-sample) boxcar low-pass filter to remove near-inertial oscillations
    # (Inertial period at 25S-40S is 18.6-28.3 h < 48 h)
    win_lp = 9  # 2.25 days
    la_lp = uniform_filter1d(la_g, size=win_lp, mode="nearest")
    lo_lp = uniform_filter1d(lo_g, size=win_lp, mode="nearest")
    u_lp = uniform_filter1d(u, size=win_lp, mode="nearest")
    v_lp = uniform_filter1d(v, size=win_lp, mode="nearest")
    speed_lp = np.hypot(u_lp, v_lp)

    # Sub-inertial velocity anomalies (relative to segment mean drift)
    u_p = u_lp - np.mean(u_lp)
    v_p = v_lp - np.mean(v_lp)
    du_p = np.gradient(u_p) / dt_sec
    dv_p = np.gradient(v_p) / dt_sec
    eke = float(0.5 * np.mean(u_p ** 2 + v_p ** 2))
    if eke > 1e-6:
        # Veneziani spin (rad/s -> rad/day)
        spin_rad_day = float(np.mean(u_p * dv_p - v_p * du_p) / (2.0 * eke) * 86400.0)
    else:
        spin_rad_day = 0.0

    # Unwrapped heading on anomaly velocity (robust to mean background translation)
    theta = np.unwrap(np.arctan2(v_p, u_p))
    dtheta_step = np.abs(np.diff(theta))
    step_dist_km = haversine_km(la_lp[:-1], lo_lp[:-1], la_lp[1:], lo_lp[1:])

    # Max coherent cumulative rotation over any sliding window up to 60 days (240 steps)
    # Must satisfy ALL FOUR physical mesoscale-looper criteria (eliminates Brownian/inertial FPs):
    #   1. Spatial confinement: r_max <= 350 km
    #   2. Sub-inertial speed: median speed >= 0.03 m/s
    #   3. Low-pass spatial tortuosity: path_len / net_disp >= 2.5 (true looping vs steady translation)
    #   4. Phase coherence & Veneziani spin: |net dtheta| / total_abs_dtheta >= 0.65 AND |spin_w| >= 0.20 rad/day
    max_loops = 0.0
    best_sign = 0
    best_spin = spin_rad_day
    best_tort = 1.0
    n_pts = len(t_grid)
    max_w = min(n_pts - 1, 240)
    for i in range(0, n_pts - 24, 4):
        j_end = min(n_pts, i + max_w + 1)
        dtheta = theta[i:j_end] - theta[i]
        idx_rel = int(np.argmax(np.abs(dtheta)))
        if idx_rel < 20:  # at least 5 days
            continue
        loops_here = abs(float(dtheta[idx_rel])) / (2.0 * np.pi)
        if loops_here <= max_loops:
            continue
        j = i + idx_rel
        # Phase coherence (monotonic rotation rather than Brownian phase wobble)
        tot_rot = float(np.sum(dtheta_step[i:j]))
        coherence = abs(float(dtheta[idx_rel])) / max(tot_rot, 1e-9)
        if coherence < 0.65:
            continue
        seg_la = la_lp[i : j + 1]
        seg_lo = lo_lp[i : j + 1]
        r_max = float(np.max(haversine_km(np.median(seg_la), np.median(seg_lo), seg_la, seg_lo)))
        if r_max > 350.0 or float(np.median(speed_lp[i : j + 1])) < 0.03:
            continue
        # Tortuosity: low-pass smoothed path length / net displacement
        path_km = float(np.sum(step_dist_km[i:j]))
        net_km = float(haversine_km(seg_la[0], seg_lo[0], seg_la[-1], seg_lo[-1]))
        tort = path_km / max(net_km, 1.0)
        if tort < 2.5:
            continue
        # Window Veneziani spin
        uw = u_lp[i : j + 1] - np.mean(u_lp[i : j + 1])
        vw = v_lp[i : j + 1] - np.mean(v_lp[i : j + 1])
        eke_w = float(0.5 * np.mean(uw ** 2 + vw ** 2))
        if eke_w <= 1e-6:
            continue
        duw = np.gradient(uw) / dt_sec
        dvw = np.gradient(vw) / dt_sec
        spin_w = float(np.mean(uw * dvw - vw * duw) / (2.0 * eke_w) * 86400.0)
        if abs(spin_w) < 0.20:
            continue
        max_loops = loops_here
        best_sign = 1 if dtheta[idx_rel] > 0 else -1
        best_spin = spin_w
        best_tort = tort

    # Residence time within trap_radius_km of entry point
    d_from_entry = haversine_km(la_g[0], lo_g[0], la_g, lo_g)
    res_days = float(np.sum(d_from_entry <= trap_radius_km) * dt_step)
    is_looper = bool(max_loops >= loop_thresh)

    return {
        "duration_days": float(t_grid[-1] - t_grid[0]),
        "entry_lat": float(la_g[0]),
        "entry_lon": float(lo_g[0]),
        "min_dist_arc7_km": float(np.min(min_dist_to_arc7_km(la_g, lo_g))),
        "max_loops": float(max_loops),
        "loop_sense": "anticyclonic" if best_sign > 0 else ("cyclonic" if best_sign < 0 else "none"),
        "spin_rad_day": best_spin,
        "tortuosity": best_tort,
        "res_days_250km": res_days,
        "is_looper": is_looper,
        "undrogued": bool(undrogued),
    }


def analyze_gdp_year(
    gdp: dict[str, np.ndarray],
    year: int,
    allow_unblind: bool = False,
    lat_bounds: tuple[float, float] = (-40.0, -25.0),
    lon_bounds: tuple[float, float] = (85.0, 108.0),
    max_arc_dist_km: float | None = None,
) -> dict:
    """Analyze all GDP drifters entering the 7th-arc corridor during March-June of `year`."""
    if year == 2014 and not allow_unblind:
        raise PermissionError("BLINDING VIOLATION: 2014 GDP drifters are locked until allow_unblind=True!")

    t_start = dt.datetime(year, 3, 1, tzinfo=dt.timezone.utc).timestamp()
    t_entry_end = dt.datetime(year, 6, 30, 23, 59, 59, tzinfo=dt.timezone.utc).timestamp()
    t_follow_end = t_entry_end + 120.0 * 86400.0  # follow up to 120d past June 30

    in_time = (gdp["time_sec"] >= t_start) & (gdp["time_sec"] <= t_follow_end)
    if not np.any(in_time):
        return {
            "year": year,
            "n_drifters": 0,
            "n_loopers": 0,
            "looper_frac": 0.0,
            "median_res_days": 0.0,
            "p90_res_days": 0.0,
            "mean_max_loops": 0.0,
            "drifters": [],
        }

    ids = gdp["drifter_id"][in_time]
    ts = gdp["time_sec"][in_time]
    lats = gdp["lat"][in_time]
    lons = gdp["lon"][in_time]
    und = gdp["undrogued"][in_time]

    # Find drifters that visit the corridor during March 1 - June 30
    in_entry_win = (
        (ts <= t_entry_end)
        & (lats >= lat_bounds[0]) & (lats <= lat_bounds[1])
        & (lons >= lon_bounds[0]) & (lons <= lon_bounds[1])
    )
    cand_ids = np.unique(ids[in_entry_win])

    results = []
    for did in cand_ids:
        m = ids == did
        t_d = ts[m]
        la_d = lats[m]
        lo_d = lons[m]
        u_d = und[m]
        # Find first corridor entry timestamp
        in_box = (
            (t_d <= t_entry_end)
            & (la_d >= lat_bounds[0]) & (la_d <= lat_bounds[1])
            & (lo_d >= lon_bounds[0]) & (lo_d <= lon_bounds[1])
        )
        if not np.any(in_box):
            continue
        t0 = float(np.min(t_d[in_box]))
        # Follow for up to 150 days from entry
        seg = (t_d >= t0) & (t_d <= t0 + 150.0 * 86400.0)
        t_days = (t_d[seg] - t0) / 86400.0
        und_frac = float(np.mean(u_d[seg])) >= 0.5
        rec = classify_drifter_segment(t_days, la_d[seg], lo_d[seg], undrogued=und_frac)
        if rec is None:
            continue
        if max_arc_dist_km is not None and rec["min_dist_arc7_km"] > max_arc_dist_km:
            continue
        rec["drifter_id"] = int(did)
        rec["entry_day_from_mar8"] = (t0 - dt.datetime(year, 3, 8, tzinfo=dt.timezone.utc).timestamp()) / 86400.0
        results.append(rec)

    n_d = len(results)
    if n_d == 0:
        return {
            "year": year,
            "n_drifters": 0,
            "n_loopers": 0,
            "looper_frac": 0.0,
            "median_res_days": 0.0,
            "p90_res_days": 0.0,
            "mean_max_loops": 0.0,
            "drifters": [],
        }
    n_loop = sum(1 for r in results if r["is_looper"])
    res_arr = np.array([r["res_days_250km"] for r in results])
    loops_arr = np.array([r["max_loops"] for r in results])
    return {
        "year": year,
        "n_drifters": n_d,
        "n_loopers": n_loop,
        "looper_frac": float(n_loop / n_d),
        "median_res_days": float(np.median(res_arr)),
        "p90_res_days": float(np.percentile(res_arr, 90)),
        "mean_max_loops": float(np.mean(loops_arr)),
        "max_loops_observed": float(np.max(loops_arr)),
        "drifters": results,
    }


def generate_synthetic_drifter(
    trapped: bool,
    rng: np.random.Generator,
    duration_days: float = 90.0,
    center_lat: float = -33.0,
    center_lon: float = 95.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Generate a synthetic 6-hourly drifter (trapped mesoscale looper vs untrapped diffusive)."""
    dt_step = 0.25
    t = np.arange(0.0, duration_days + 1e-9, dt_step)
    n = len(t)
    cos_lat = np.cos(np.deg2rad(center_lat))

    # Near-inertial oscillation noise (period ~ 22 h at 33S) — MUST be rejected by low-pass!
    t_in_days = 22.0 / 24.0
    in_amp_km = rng.uniform(2.0, 6.0)
    in_phase = rng.uniform(0, 2 * np.pi)
    dx_in = in_amp_km * np.cos(2 * np.pi * t / t_in_days + in_phase)
    dy_in = in_amp_km * np.sin(2 * np.pi * t / t_in_days + in_phase)

    if trapped:
        # Coherent mesoscale orbital motion: radius 40-95 km, period 8-18 days, slow westward drift 2.5 km/d
        R_km = rng.uniform(40.0, 95.0)
        period_d = rng.uniform(8.0, 18.0)
        sense = rng.choice([-1.0, 1.0])
        phi0 = rng.uniform(0, 2 * np.pi)
        drift_u_km_d = rng.uniform(-3.5, -1.0)
        drift_v_km_d = rng.uniform(-0.8, 0.8)
        x_km = drift_u_km_d * t + R_km * np.cos(sense * 2 * np.pi * t / period_d + phi0) + dx_in
        y_km = drift_v_km_d * t + R_km * np.sin(sense * 2 * np.pi * t / period_d + phi0) + dy_in
    else:
        # Untrapped: steady westward/northward advection + Brownian diffusion (no coherent loops)
        u_km_d = rng.uniform(-16.0, -6.0)
        v_km_d = rng.uniform(-3.0, 5.0)
        step_noise = rng.normal(0.0, 3.0, size=(2, n))
        x_km = u_km_d * t + np.cumsum(step_noise[0]) + dx_in
        y_km = v_km_d * t + np.cumsum(step_noise[1]) + dy_in

    lat = center_lat + y_km / 111.32
    lon = center_lon + x_km / (111.32 * cos_lat)
    return t, lat, lon

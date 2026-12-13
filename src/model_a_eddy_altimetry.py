"""Model A: Okubo-Weiss & Closed-Contour SSH Eddy Identification, Lifetime Tracking,
and RK4 Lagrangian Retention on NOAA Delayed-Time Altimetry (noaa_sla_dt).

Also provides synthetic geostrophic Gaussian eddy injection for pre-unblinding
validation and calibration.
"""
from __future__ import annotations

import datetime as dt
import pathlib
from dataclasses import dataclass
import numpy as np
import netCDF4 as nc
from scipy import ndimage
from scipy.interpolate import RegularGridInterpolator

from src.arc_geometry import (
    EARTH_RADIUS_KM,
    arc7_lon_for_lat,
    haversine_km,
    min_dist_to_arc7_km,
)

G_ACCEL = 9.80665
OMEGA_EARTH = 7.2921159e-5
METERS_PER_DEG = 111_319.49079327358


@dataclass
class AltimetryField:
    year: int
    times_days_from_mar8: np.ndarray  # shape (nt,)
    lats: np.ndarray  # shape (nlat,) ascending
    lons: np.ndarray  # shape (nlon,) ascending
    sla: np.ndarray   # shape (nt, nlat, nlon) in meters (NaN on land)
    u: np.ndarray     # shape (nt, nlat, nlon) m/s
    v: np.ndarray     # shape (nt, nlat, nlon) m/s


def load_altimetry_year(nc_path: str | pathlib.Path, year: int, allow_unblind: bool = False) -> AltimetryField:
    """Load a single year of noaa_sla_dt NetCDF. Blocks 2014 unless allow_unblind=True."""
    if year == 2014 and not allow_unblind:
        raise PermissionError("BLINDING VIOLATION: 2014 altimetry is locked until allow_unblind=True!")
    with nc.Dataset(nc_path) as ds:
        t_raw = np.asarray(ds.variables["time"][:], dtype=np.float64)
        lats = np.asarray(ds.variables["latitude"][:], dtype=np.float64)
        lons = np.asarray(ds.variables["longitude"][:], dtype=np.float64)
        sla = np.ma.filled(ds.variables["sla"][:], np.nan).astype(np.float64)
        u = np.ma.filled(ds.variables["currents_U"][:], np.nan).astype(np.float64)
        v = np.ma.filled(ds.variables["currents_V"][:], np.nan).astype(np.float64)

    # Convert unix epoch seconds to days relative to YYYY-03-08T00:00:00Z
    mar8_ts = dt.datetime(year, 3, 8, tzinfo=dt.timezone.utc).timestamp()
    times_rel = (t_raw - mar8_ts) / 86400.0
    return AltimetryField(
        year=year,
        times_days_from_mar8=times_rel,
        lats=lats,
        lons=lons,
        sla=sla,
        u=u,
        v=v,
    )


def compute_okubo_weiss(u: np.ndarray, v: np.ndarray, lats: np.ndarray, lons: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Compute Okubo-Weiss W = s_n^2 + s_s^2 - omega^2 and relative vorticity omega (s^-1).

    u, v: shape (..., nlat, nlon) in m/s.
    """
    dlat_rad = np.deg2rad(np.gradient(lats))
    dlon_rad = np.deg2rad(np.gradient(lons))
    dy = (EARTH_RADIUS_KM * 1000.0) * dlat_rad[:, None]  # (nlat, 1)
    dx = (EARTH_RADIUS_KM * 1000.0) * np.cos(np.deg2rad(lats))[:, None] * dlon_rad[None, :]  # (nlat, nlon)

    u_clean = np.nan_to_num(u, nan=0.0)
    v_clean = np.nan_to_num(v, nan=0.0)

    du_dy = np.gradient(u_clean, axis=-2) / dy
    du_dx = np.gradient(u_clean, axis=-1) / dx
    dv_dy = np.gradient(v_clean, axis=-2) / dy
    dv_dx = np.gradient(v_clean, axis=-1) / dx

    s_n = du_dx - dv_dy
    s_s = dv_dx + du_dy
    omega = dv_dx - du_dy
    W = s_n ** 2 + s_s ** 2 - omega ** 2

    mask = np.isnan(u) | np.isnan(v)
    W = np.where(mask, np.nan, W)
    omega = np.where(mask, np.nan, omega)
    return W, omega


def detect_eddies_frame(
    sla_2d: np.ndarray,
    W_2d: np.ndarray,
    lats: np.ndarray,
    lons: np.ndarray,
    sla_thresh: float = 0.05,
    ow_sigma_factor: float = 0.2,
    min_cells: int = 4,
    max_radius_km: float = 260.0,
) -> list[dict]:
    """Detect closed-contour SLA eddies via local-extremum half-maximum core extraction
    (Chelton et al. 2011 style, preventing merger with broad background gyre lobes)
    confirmed by Okubo-Weiss rotation dominance (W < -0.2 sigma_W).
    """
    valid_W = W_2d[np.isfinite(W_2d)]
    if valid_W.size == 0:
        return []
    sigma_W = float(np.std(valid_W))
    ow_thresh = -ow_sigma_factor * sigma_W

    dlat_km = float(np.median(np.diff(lats))) * (METERS_PER_DEG / 1000.0)
    dlon_km_row = float(np.median(np.diff(lons))) * (METERS_PER_DEG / 1000.0) * np.cos(np.deg2rad(lats))
    cell_area_km2 = dlat_km * dlon_km_row[:, None] * np.ones((1, len(lons)))

    sla_fill_hi = np.where(np.isfinite(sla_2d), sla_2d, -1e9)
    sla_fill_lo = np.where(np.isfinite(sla_2d), sla_2d, +1e9)
    local_max = (sla_fill_hi == ndimage.maximum_filter(sla_fill_hi, size=5)) & np.isfinite(sla_2d) & (sla_2d >= sla_thresh)
    local_min = (sla_fill_lo == ndimage.minimum_filter(sla_fill_lo, size=5)) & np.isfinite(sla_2d) & (sla_2d <= -sla_thresh)

    eddies = []
    for polarity, peaks_mask in ((+1, local_max), (-1, local_min)):
        py, px = np.where(peaks_mask)
        # Sort peaks by amplitude descending so strongest cores claim pixels first
        amps = np.abs(sla_2d[py, px])
        order = np.argsort(-amps)
        claimed = np.zeros_like(sla_2d, dtype=bool)

        for idx in order:
            iy0, ix0 = int(py[idx]), int(px[idx])
            if claimed[iy0, ix0]:
                continue
            amp = float(abs(sla_2d[iy0, ix0]))
            # Half-maximum contour (floor at sla_thresh) isolates individual eddy peak from gyre lobes
            level = max(sla_thresh, 0.5 * amp)
            if polarity == +1:
                comp_mask = np.isfinite(sla_2d) & (sla_2d >= level) & (~claimed)
            else:
                comp_mask = np.isfinite(sla_2d) & (sla_2d <= -level) & (~claimed)
            labeled, _ = ndimage.label(comp_mask)
            cid = int(labeled[iy0, ix0])
            if cid == 0:
                continue
            pts = labeled == cid
            n_cells = int(np.sum(pts))
            if n_cells < min_cells:
                continue
            area = float(np.sum(cell_area_km2[pts]))
            eq_radius = float(np.sqrt(area / np.pi))
            if eq_radius < 25.0 or eq_radius > max_radius_km:
                continue
            ow_vals = W_2d[pts]
            ow_vals = ow_vals[np.isfinite(ow_vals)]
            if ow_vals.size == 0:
                continue
            if float(np.percentile(ow_vals, 25)) > ow_thresh:
                continue

            claimed |= pts
            sla_vals = sla_2d[pts]
            weights = np.abs(sla_vals)
            iy, ix = np.where(pts)
            lat_c = float(np.sum(lats[iy] * weights) / np.sum(weights))
            lon_c = float(np.sum(lons[ix] * weights) / np.sum(weights))
            eddies.append({
                "polarity": polarity,
                "lat": lat_c,
                "lon": lon_c,
                "amp_m": amp,
                "radius_km": eq_radius,
                "area_km2": area,
                "ow_min": float(np.min(ow_vals)),
                "ow_med": float(np.median(ow_vals)),
            })
    return eddies


def track_eddies(field: AltimetryField, max_step_km: float = 50.0) -> list[dict]:
    """Track eddies across all frames in an AltimetryField using nearest-centroid matching."""
    W, _ = compute_okubo_weiss(field.u, field.v, field.lats, field.lons)
    active_tracks: list[dict] = []
    finished_tracks: list[dict] = []
    next_id = 1

    for t_idx, t_day in enumerate(field.times_days_from_mar8):
        frame_eddies = detect_eddies_frame(field.sla[t_idx], W[t_idx], field.lats, field.lons)
        used = set()
        still_active = []
        for tr in active_tracks:
            last = tr["obs"][-1]
            dt_days = float(t_day - last["day"])
            if dt_days > 4.5:  # allow 1 missing frame (4 days)
                finished_tracks.append(tr)
                continue
            best_j = -1
            best_d = max_step_km * (dt_days / 2.0)
            for j, ed in enumerate(frame_eddies):
                if j in used or ed["polarity"] != tr["polarity"]:
                    continue
                d = float(haversine_km(last["lat"], last["lon"], ed["lat"], ed["lon"]))
                if d <= best_d:
                    best_d = d
                    best_j = j
            if best_j >= 0:
                used.add(best_j)
                ed = dict(frame_eddies[best_j])
                ed["day"] = float(t_day)
                ed["dist_arc7_km"] = float(min_dist_to_arc7_km(ed["lat"], ed["lon"]))
                tr["obs"].append(ed)
                still_active.append(tr)
            else:
                # Keep alive for 1 skipped frame if dt <= 2.5
                if dt_days <= 2.5:
                    still_active.append(tr)
                else:
                    finished_tracks.append(tr)
        for j, ed in enumerate(frame_eddies):
            if j not in used:
                ed_copy = dict(ed)
                ed_copy["day"] = float(t_day)
                ed_copy["dist_arc7_km"] = float(min_dist_to_arc7_km(ed["lat"], ed["lon"]))
                still_active.append({
                    "track_id": next_id,
                    "polarity": ed["polarity"],
                    "obs": [ed_copy],
                })
                next_id += 1
        active_tracks = still_active

    all_tracks = finished_tracks + active_tracks
    # Annotate summary metrics
    summarized = []
    for tr in all_tracks:
        obs = tr["obs"]
        days = np.array([o["day"] for o in obs])
        lifetime = float(days[-1] - days[0])
        # Check intersection with 7th arc during post-crash window (day 0 to day 38: Mar 8 - Apr 15)
        in_win = [o for o in obs if -2.0 <= o["day"] <= 38.0]
        if in_win:
            min_arc_d = float(min(o["dist_arc7_km"] for o in in_win))
            closest = min(in_win, key=lambda o: o["dist_arc7_km"])
            arc_lat = closest["lat"]
            arc_lon = closest["lon"]
            arc_day = closest["day"]
        else:
            min_arc_d = float(min(o["dist_arc7_km"] for o in obs))
            arc_lat = obs[0]["lat"]
            arc_lon = obs[0]["lon"]
            arc_day = obs[0]["day"]

        summarized.append({
            "track_id": tr["track_id"],
            "polarity": "anticyclonic" if tr["polarity"] == 1 else "cyclonic",
            "n_obs": len(obs),
            "start_day": float(days[0]),
            "end_day": float(days[-1]),
            "lifetime_days": lifetime,
            "max_amp_m": float(max(o["amp_m"] for o in obs)),
            "mean_radius_km": float(np.mean([o["radius_km"] for o in obs])),
            "min_dist_arc7_win_km": min_arc_d,
            "in_post_crash_window": bool(len(in_win) > 0),
            "closest_lat": arc_lat,
            "closest_lon": arc_lon,
            "closest_day": arc_day,
            "obs": obs,
        })
    return summarized


def advect_particles_rk4(
    field: AltimetryField,
    release_lats: np.ndarray | None = None,
    n_per_bin: int = 64,
    duration_days: float = 120.0,
    dt_days: float = 0.5,
    kh_m2_s: float = 20.0,
    seed: int = 42,
    trap_radius_km: float = 250.0,
) -> dict:
    """RK4 Lagrangian advection along the 7th arc from day 0 (Mar 8) to duration_days."""
    rng = np.random.default_rng(seed)
    if release_lats is None:
        release_lats = np.arange(-40.0, -24.5, 1.0)
    release_lons = arc7_lon_for_lat(release_lats)

    u_clean = np.nan_to_num(field.u, nan=0.0)
    v_clean = np.nan_to_num(field.v, nan=0.0)
    W, _ = compute_okubo_weiss(field.u, field.v, field.lats, field.lons)
    valid_W = W[np.isfinite(W)]
    ow_thresh = -0.2 * float(np.std(valid_W)) if valid_W.size else -1e-11
    in_eddy_grid = (np.nan_to_num(W, nan=0.0) < ow_thresh).astype(np.float64)

    interp_u = RegularGridInterpolator(
        (field.times_days_from_mar8, field.lats, field.lons), u_clean,
        bounds_error=False, fill_value=0.0
    )
    interp_v = RegularGridInterpolator(
        (field.times_days_from_mar8, field.lats, field.lons), v_clean,
        bounds_error=False, fill_value=0.0
    )
    interp_ow = RegularGridInterpolator(
        (field.times_days_from_mar8, field.lats, field.lons), in_eddy_grid,
        method="nearest", bounds_error=False, fill_value=0.0
    )

    n_bins = len(release_lats)
    n_tot = n_bins * n_per_bin
    bin_idx = np.repeat(np.arange(n_bins), n_per_bin)
    # Initial release cloud: +/- 0.20 deg Gaussian around 7th arc (matches ~25 km BTO uncertainty)
    lat0 = np.repeat(release_lats, n_per_bin) + rng.normal(0.0, 0.18, size=n_tot)
    lon0 = np.repeat(release_lons, n_per_bin) + rng.normal(0.0, 0.18, size=n_tot)
    lat = lat0.copy()
    lon = lon0.copy()

    n_steps = int(round(duration_days / dt_days))
    dt_sec = dt_days * 86400.0
    diff_std_m = np.sqrt(2.0 * kh_m2_s * dt_sec)

    res_days = np.zeros(n_tot, dtype=np.float64)
    res_days_150 = np.zeros(n_tot, dtype=np.float64)
    eddy_days_60 = np.zeros(n_tot, dtype=np.float64)
    still_in_60 = np.zeros(n_tot, dtype=bool)
    first_exit_day = np.full(n_tot, duration_days, dtype=np.float64)
    exited = np.zeros(n_tot, dtype=bool)

    def vel_deg_per_day(t_d: float, la: np.ndarray, lo: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        pts = np.column_stack([np.full(n_tot, t_d), la, lo])
        uu = interp_u(pts)
        vv = interp_v(pts)
        dlat_dt = (vv * 86400.0) / METERS_PER_DEG
        dlon_dt = (uu * 86400.0) / (METERS_PER_DEG * np.clip(np.cos(np.deg2rad(la)), 0.2, 1.0))
        return dlat_dt, dlon_dt

    for step in range(n_steps):
        t = step * dt_days
        k1_la, k1_lo = vel_deg_per_day(t, lat, lon)
        k2_la, k2_lo = vel_deg_per_day(t + 0.5 * dt_days, lat + 0.5 * dt_days * k1_la, lon + 0.5 * dt_days * k1_lo)
        k3_la, k3_lo = vel_deg_per_day(t + 0.5 * dt_days, lat + 0.5 * dt_days * k2_la, lon + 0.5 * dt_days * k2_lo)
        k4_la, k4_lo = vel_deg_per_day(t + dt_days, lat + dt_days * k3_la, lon + dt_days * k3_lo)

        lat += (dt_days / 6.0) * (k1_la + 2 * k2_la + 2 * k3_la + k4_la)
        lon += (dt_days / 6.0) * (k1_lo + 2 * k2_lo + 2 * k3_lo + k4_lo)

        # Subgrid isotropic diffusion
        lat += rng.normal(0.0, diff_std_m / METERS_PER_DEG, size=n_tot)
        lon += rng.normal(0.0, diff_std_m / (METERS_PER_DEG * np.clip(np.cos(np.deg2rad(lat)), 0.2, 1.0)), size=n_tot)

        d_km = haversine_km(lat0, lon0, lat, lon)
        inside = d_km <= trap_radius_km
        res_days += inside * dt_days
        res_days_150 += (d_km <= 150.0) * dt_days
        newly_exited = (~exited) & (~inside)
        first_exit_day[newly_exited] = t + dt_days
        exited |= newly_exited

        if t + dt_days <= 60.0:
            pts = np.column_stack([np.full(n_tot, t + dt_days), lat, lon])
            eddy_days_60 += interp_ow(pts) * dt_days
        if abs((t + dt_days) - 60.0) < 0.5 * dt_days:
            still_in_60 = inside.copy()

    bins = []
    for b in range(n_bins):
        m = bin_idx == b
        bins.append({
            "lat": float(release_lats[b]),
            "lon": float(release_lons[b]),
            "median_res_days": float(np.median(res_days[m])),
            "median_res_150km_days": float(np.median(res_days_150[m])),
            "p90_res_days": float(np.percentile(res_days[m], 90)),
            "median_first_exit_days": float(np.median(first_exit_day[m])),
            "trapped_frac_60d": float(np.mean(still_in_60[m])),
            "eddy_core_frac_60d": float(np.mean(eddy_days_60[m] / 60.0)),
            "final_lon_median": float(np.median(lon[m])),
            "final_lon_iqr": float(np.percentile(lon[m], 75) - np.percentile(lon[m], 25)),
        })

    return {
        "year": field.year,
        "bins": bins,
        "T_A1_max_trapped_frac_60d": float(max(b["trapped_frac_60d"] for b in bins)),
        "T_A2_max_median_res_days": float(max(b["median_res_days"] for b in bins)),
        "T_A2_best_lat": float(max(bins, key=lambda b: b["median_res_days"])["lat"]),
        "T_A5_max_eddy_core_frac_60d": float(max(b["eddy_core_frac_60d"] for b in bins)),
        "T_A5_best_lat": float(max(bins, key=lambda b: b["eddy_core_frac_60d"])["lat"]),
        "T_A6_max_median_res_150km_days": float(max(b["median_res_150km_days"] for b in bins)),
        "T_A6_best_lat": float(max(bins, key=lambda b: b["median_res_150km_days"])["lat"]),
    }


def inject_synthetic_eddy(
    base_field: AltimetryField,
    center_lat: float,
    center_lon: float,
    amp_m: float = 0.18,
    radius_km: float = 85.0,
    polarity: int = 1,
    lifetime_days: float = 90.0,
    start_day: float = -10.0,
    westward_km_per_day: float = 2.5,
) -> AltimetryField:
    """Superpose a geostrophically balanced Gaussian mesoscale eddy on a background field.

    polarity = +1 (anticyclonic in SH, SLA > 0), -1 (cyclonic in SH, SLA < 0).
    """
    sla_new = base_field.sla.copy()
    u_new = base_field.u.copy()
    v_new = base_field.v.copy()

    LAT, LON = np.meshgrid(base_field.lats, base_field.lons, indexing="ij")
    f_cor = 2.0 * OMEGA_EARTH * np.sin(np.deg2rad(LAT))  # negative in SH
    R_m = radius_km * 1000.0

    for ti, t_day in enumerate(base_field.times_days_from_mar8):
        if t_day < start_day or t_day > start_day + lifetime_days:
            continue
        # Smooth ramp up/down over 8 days at birth/decay
        env = 1.0
        if t_day - start_day < 8.0:
            env = max(0.0, (t_day - start_day) / 8.0)
        elif (start_day + lifetime_days) - t_day < 8.0:
            env = max(0.0, ((start_day + lifetime_days) - t_day) / 8.0)

        age = t_day - start_day
        dlon_drift = -(westward_km_per_day * age) / (111.32 * np.cos(np.deg2rad(center_lat)))
        c_lon = center_lon + dlon_drift
        c_lat = center_lat

        dy_m = (LAT - c_lat) * METERS_PER_DEG
        dx_m = (LON - c_lon) * METERS_PER_DEG * np.cos(np.deg2rad(LAT))
        r2 = dx_m ** 2 + dy_m ** 2
        gauss = np.exp(-r2 / (2.0 * R_m ** 2))

        eta = polarity * amp_m * env * gauss
        deta_dx = eta * (-dx_m / (R_m ** 2))
        deta_dy = eta * (-dy_m / (R_m ** 2))

        # Geostrophic balance: u = -(g/f) deta/dy, v = +(g/f) deta/dx
        ug = -(G_ACCEL / f_cor) * deta_dy
        vg = +(G_ACCEL / f_cor) * deta_dx

        ocean = np.isfinite(sla_new[ti])
        sla_new[ti] = np.where(ocean, sla_new[ti] + eta, np.nan)
        u_new[ti] = np.where(ocean, u_new[ti] + ug, np.nan)
        v_new[ti] = np.where(ocean, v_new[ti] + vg, np.nan)

    return AltimetryField(
        year=base_field.year,
        times_days_from_mar8=base_field.times_days_from_mar8.copy(),
        lats=base_field.lats.copy(),
        lons=base_field.lons.copy(),
        sla=sla_new,
        u=u_new,
        v=v_new,
    )


def summarize_year_model_a(field: AltimetryField, seed: int = 42, n_per_bin: int = 64) -> dict:
    """Run full Model A analysis (tracking + Lagrangian RK4) on an AltimetryField."""
    tracks = track_eddies(field)
    named_arc_eddies = [
        {k: v for k, v in tr.items() if k != "obs"}
        for tr in tracks
        if tr["in_post_crash_window"] and tr["min_dist_arc7_win_km"] <= 150.0 and tr["lifetime_days"] >= 30.0
    ]
    named_arc_eddies.sort(key=lambda e: (-e["lifetime_days"], -e["max_amp_m"]))

    lagr = advect_particles_rk4(field, n_per_bin=n_per_bin, seed=seed)
    return {
        "year": field.year,
        "n_total_tracks": len(tracks),
        "n_named_arc7_eddies": len(named_arc_eddies),
        "named_arc7_eddies": named_arc_eddies[:10],
        "T_A1_max_trapped_frac_60d": lagr["T_A1_max_trapped_frac_60d"],
        "T_A2_max_median_res_days": lagr["T_A2_max_median_res_days"],
        "T_A2_best_lat": lagr["T_A2_best_lat"],
        "T_A3_max_eddy_lifetime_days": float(named_arc_eddies[0]["lifetime_days"]) if named_arc_eddies else 0.0,
        "T_A4_max_eddy_amp_m": float(max(e["max_amp_m"] for e in named_arc_eddies)) if named_arc_eddies else 0.0,
        "T_A5_max_eddy_core_frac_60d": lagr["T_A5_max_eddy_core_frac_60d"],
        "T_A5_best_lat": lagr["T_A5_best_lat"],
        "T_A6_max_median_res_150km_days": lagr["T_A6_max_median_res_150km_days"],
        "T_A6_best_lat": lagr["T_A6_best_lat"],
        "lagrangian_bins": lagr["bins"],
    }

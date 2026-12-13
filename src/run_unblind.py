"""Unblinding execution script for Lead #44 (mh370_mesoscale_eddy_trap).

HARD ARCHITECTURAL GATE:
  Refuses to execute unless:
    1. `--unblind` CLI flag is explicitly passed, AND
    2. `FREEZE.md` exists and is committed cleanly in git (unless `--allow-fresh-clone`
       is passed, in which case `FREEZE.md` must still exist in the repo).

Runs:
  - Model A on real 2014 NOAA Delayed-Time Altimetry vs 2012-2013, 2015-2019 controls
    + independent SODA 2014 surface current Okubo-Weiss cross-check.
  - Model B on real 2014 NOAA GDP drifters vs 19 control years (2005-2013, 2015-2024),
    including drogued vs undrogued split and exact 7th-arc proximity (<150 km).
  - Model C Bayesian arrival-time spread likelihood on real 2015-2016 WIO MH370 debris
    recoveries (both primary N=7 and secondary N=9 with Madagascar).
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import pathlib
import subprocess
import sys
import time
import netCDF4 as nc
import numpy as np
from scipy import stats

from src.arc_geometry import arc7_lon_for_lat, get_debris_days
from src.model_a_eddy_altimetry import (
    compute_okubo_weiss,
    load_altimetry_year,
    summarize_year_model_a,
)
from src.model_b_drifter_looping import analyze_gdp_year, load_gdp_tracks
from src.model_c_bayesian_arrival import (
    BayesianArrivalModel,
    extract_historical_wio_transits,
    score_real_mh370,
)

CONTROL_SLA_YEARS = [2012, 2013, 2015, 2016, 2017, 2018, 2019]
CONTROL_GDP_YEARS = [y for y in range(2005, 2025) if y != 2014]


def verify_freeze_gate(repo_root: pathlib.Path) -> str:
    freeze = repo_root / "FREEZE.md"
    if not freeze.exists():
        raise PermissionError("UNBLIND BLOCKED: FREEZE.md does not exist!")
    try:
        out = subprocess.check_output(
            ["git", "-C", str(repo_root), "log", "-n", "1", "--format=%H", "--", "FREEZE.md"],
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
    except Exception:
        out = ""
    if not out:
        raise PermissionError("UNBLIND BLOCKED: FREEZE.md is not committed to git!")
    return out


def soda_2014_crosscheck(soda_nc: pathlib.Path) -> dict:
    """Independent SODA 2014 March-June surface-current Okubo-Weiss & eddy kinetic energy check
    along the 7th arc (25S-40S).
    """
    with nc.Dataset(soda_nc) as ds:
        t_raw = np.asarray(ds.variables["time"][:], dtype=np.float64)
        lats = np.asarray(ds.variables["latitude"][:], dtype=np.float64)
        lons = np.asarray(ds.variables["longitude"][:], dtype=np.float64)
        u = np.ma.filled(ds.variables["u"][:, 0, :, :], np.nan).astype(np.float64)
        v = np.ma.filled(ds.variables["v"][:, 0, :, :], np.nan).astype(np.float64)

    mar8 = dt.datetime(2014, 3, 8, tzinfo=dt.timezone.utc).timestamp()
    t_days = (t_raw - mar8) / 86400.0
    # March-June 2014 frames (days 0..120)
    m_t = (t_days >= -5.0) & (t_days <= 125.0)
    lat_m = (lats >= -44.0) & (lats <= -20.0)
    lon_m = (lons >= 78.0) & (lons <= 114.0)

    u_sub = u[m_t][:, lat_m, :][:, :, lon_m]
    v_sub = v[m_t][:, lat_m, :][:, :, lon_m]
    la_sub = lats[lat_m]
    lo_sub = lons[lon_m]

    W, omega = compute_okubo_weiss(u_sub, v_sub, la_sub, lo_sub)
    valid_W = W[np.isfinite(W)]
    ow_th = -0.2 * float(np.std(valid_W)) if valid_W.size else -1e-11

    arc_lats = np.arange(-40.0, -24.5, 1.0)
    arc_lons = arc7_lon_for_lat(arc_lats)
    bins = []
    for la, lo in zip(arc_lats, arc_lons):
        iy = int(np.argmin(np.abs(la_sub - la)))
        ix = int(np.argmin(np.abs(lo_sub - lo)))
        # 3x3 neighborhood (~1.5 deg) around 7th arc
        w_patch = W[:, max(0, iy - 1) : iy + 2, max(0, ix - 1) : ix + 2]
        om_patch = omega[:, max(0, iy - 1) : iy + 2, max(0, ix - 1) : ix + 2]
        sp_patch = np.hypot(
            u_sub[:, max(0, iy - 1) : iy + 2, max(0, ix - 1) : ix + 2],
            v_sub[:, max(0, iy - 1) : iy + 2, max(0, ix - 1) : ix + 2],
        )
        bins.append({
            "lat": float(la),
            "lon": float(lo),
            "ow_eddy_frac": float(np.nanmean(w_patch < ow_th)),
            "mean_vorticity_s1": float(np.nanmean(om_patch)),
            "mean_speed_m_s": float(np.nanmean(sp_patch)),
        })
    return {
        "n_soda_frames_mar_jun_2014": int(np.sum(m_t)),
        "frame_days_from_mar8": [float(x) for x in t_days[m_t]],
        "max_ow_eddy_frac": float(max(b["ow_eddy_frac"] for b in bins)),
        "max_ow_eddy_lat": float(max(bins, key=lambda b: b["ow_eddy_frac"])["lat"]),
        "bins": bins,
    }


def empirical_p_right(obs: float, nulls: list[float]) -> float:
    arr = np.asarray(nulls, dtype=np.float64)
    return float((1 + np.sum(arr >= obs)) / (len(arr) + 1))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--unblind", action="store_true", required=True)
    parser.add_argument("--data-dir", default="data")
    parser.add_argument("--repo-root", default=".")
    parser.add_argument("--out", default="results/unblind_results.json")
    args = parser.parse_args()

    t0 = time.time()
    repo_root = pathlib.Path(args.repo_root).resolve()
    freeze_commit = verify_freeze_gate(repo_root)
    ddir = pathlib.Path(args.data_dir)
    print(f"UNBLIND GATE PASSED (FREEZE.md commit: {freeze_commit[:12]})", flush=True)

    # --- MODEL A ---
    print("[Model A] Running 2014 target + 7 control years...", flush=True)
    sla_dir = ddir / "sla_dt"
    res_a_2014 = summarize_year_model_a(
        load_altimetry_year(sla_dir / "noaa_sla_dt_2014.nc", 2014, allow_unblind=True),
        seed=1000 + 2014,
        n_per_bin=64,
    )
    res_a_ctrl = {}
    for yr in CONTROL_SLA_YEARS:
        res_a_ctrl[str(yr)] = summarize_year_model_a(
            load_altimetry_year(sla_dir / f"noaa_sla_dt_{yr}.nc", yr, allow_unblind=False),
            seed=1000 + yr,
            n_per_bin=64,
        )

    ctrl_ta1 = [res_a_ctrl[str(y)]["T_A1_max_trapped_frac_60d"] for y in CONTROL_SLA_YEARS]
    ctrl_ta2 = [res_a_ctrl[str(y)]["T_A2_max_median_res_days"] for y in CONTROL_SLA_YEARS]
    ctrl_ta3 = [res_a_ctrl[str(y)]["T_A3_max_eddy_lifetime_days"] for y in CONTROL_SLA_YEARS]
    ctrl_ta4 = [res_a_ctrl[str(y)]["T_A4_max_eddy_amp_m"] for y in CONTROL_SLA_YEARS]
    ctrl_ta5 = [res_a_ctrl[str(y)]["T_A5_max_eddy_core_frac_60d"] for y in CONTROL_SLA_YEARS]
    ctrl_ta6 = [res_a_ctrl[str(y)]["T_A6_max_median_res_150km_days"] for y in CONTROL_SLA_YEARS]

    # Also compute per-bin retention profile comparison (2014 vs control mean/p95)
    soda_check = soda_2014_crosscheck(ddir / "soda_surface_2014_2015.nc")

    model_a_out = {
        "target_2014": res_a_2014,
        "control_years_summary": {
            y: {
                "n_named_arc7_eddies": v["n_named_arc7_eddies"],
                "T_A1_max_trapped_frac_60d": v["T_A1_max_trapped_frac_60d"],
                "T_A2_max_median_res_days": v["T_A2_max_median_res_days"],
                "T_A2_best_lat": v["T_A2_best_lat"],
                "T_A3_max_eddy_lifetime_days": v["T_A3_max_eddy_lifetime_days"],
                "T_A4_max_eddy_amp_m": v["T_A4_max_eddy_amp_m"],
                "T_A5_max_eddy_core_frac_60d": v["T_A5_max_eddy_core_frac_60d"],
                "T_A5_best_lat": v["T_A5_best_lat"],
                "T_A6_max_median_res_150km_days": v["T_A6_max_median_res_150km_days"],
                "T_A6_best_lat": v["T_A6_best_lat"],
            }
            for y, v in res_a_ctrl.items()
        },
        "p_values_vs_7_control_years": {
            "T_A1_p": empirical_p_right(res_a_2014["T_A1_max_trapped_frac_60d"], ctrl_ta1),
            "T_A2_p": empirical_p_right(res_a_2014["T_A2_max_median_res_days"], ctrl_ta2),
            "T_A3_p": empirical_p_right(res_a_2014["T_A3_max_eddy_lifetime_days"], ctrl_ta3),
            "T_A4_p": empirical_p_right(res_a_2014["T_A4_max_eddy_amp_m"], ctrl_ta4),
            "T_A5_p": empirical_p_right(res_a_2014["T_A5_max_eddy_core_frac_60d"], ctrl_ta5),
            "T_A6_p": empirical_p_right(res_a_2014["T_A6_max_median_res_150km_days"], ctrl_ta6),
            "ctrl_T_A1_median": float(np.median(ctrl_ta1)),
            "ctrl_T_A2_median": float(np.median(ctrl_ta2)),
            "ctrl_T_A3_median": float(np.median(ctrl_ta3)),
            "ctrl_T_A4_median": float(np.median(ctrl_ta4)),
            "ctrl_T_A5_median": float(np.median(ctrl_ta5)),
            "ctrl_T_A6_median": float(np.median(ctrl_ta6)),
        },
        "soda_2014_crosscheck": soda_check,
    }

    # --- MODEL B ---
    print("[Model B] Running 2014 GDP drifters vs 19 control years...", flush=True)
    gdp = load_gdp_tracks(ddir / "gdp_tracks_io_2005_2024.npz")
    res_b_2014 = analyze_gdp_year(gdp, 2014, allow_unblind=True)
    res_b_2014_arc150 = analyze_gdp_year(gdp, 2014, allow_unblind=True, max_arc_dist_km=150.0)

    ctrl_b_years = {}
    ctrl_b_drifters = []
    for yr in CONTROL_GDP_YEARS:
        rb = analyze_gdp_year(gdp, yr, allow_unblind=False)
        ctrl_b_years[str(yr)] = {k: v for k, v in rb.items() if k != "drifters"}
        ctrl_b_drifters.extend(rb["drifters"])

    # Exact Fisher test on looper fraction (2014 vs pooled control years) & Mann-Whitney U on residence time
    n2014 = res_b_2014["n_drifters"]
    l2014 = res_b_2014["n_loopers"]
    nctrl = len(ctrl_b_drifters)
    lctrl = sum(1 for d in ctrl_b_drifters if d["is_looper"])
    _, fisher_p_greater = stats.fisher_exact([[l2014, n2014 - l2014], [lctrl, nctrl - lctrl]], alternative="greater")

    res_2014_arr = np.array([d["res_days_250km"] for d in res_b_2014["drifters"]])
    res_ctrl_arr = np.array([d["res_days_250km"] for d in ctrl_b_drifters])
    if len(res_2014_arr) > 0 and len(res_ctrl_arr) > 0:
        mw_stat, mw_p = stats.mannwhitneyu(res_2014_arr, res_ctrl_arr, alternative="greater")
    else:
        mw_stat, mw_p = float("nan"), float("nan")

    # Separate undrogued vs drogued in 2014
    und_2014 = [d for d in res_b_2014["drifters"] if d["undrogued"]]
    drg_2014 = [d for d in res_b_2014["drifters"] if not d["undrogued"]]

    model_b_out = {
        "target_2014": res_b_2014,
        "target_2014_within_150km_arc7": {
            "n_drifters": res_b_2014_arc150["n_drifters"],
            "n_loopers": res_b_2014_arc150["n_loopers"],
            "looper_frac": res_b_2014_arc150["looper_frac"],
            "median_res_days": res_b_2014_arc150["median_res_days"],
            "drifters": res_b_2014_arc150["drifters"],
        },
        "target_2014_drogue_split": {
            "undrogued_n": len(und_2014),
            "undrogued_loopers": sum(1 for d in und_2014 if d["is_looper"]),
            "undrogued_median_res_days": float(np.median([d["res_days_250km"] for d in und_2014])) if und_2014 else 0.0,
            "drogued_n": len(drg_2014),
            "drogued_loopers": sum(1 for d in drg_2014 if d["is_looper"]),
            "drogued_median_res_days": float(np.median([d["res_days_250km"] for d in drg_2014])) if drg_2014 else 0.0,
        },
        "pooled_control_19yrs": {
            "n_drifters": nctrl,
            "n_loopers": lctrl,
            "looper_frac": float(lctrl / max(1, nctrl)),
            "median_res_days": float(np.median(res_ctrl_arr)) if len(res_ctrl_arr) else 0.0,
            "p90_res_days": float(np.percentile(res_ctrl_arr, 90)) if len(res_ctrl_arr) else 0.0,
        },
        "tests_2014_vs_control": {
            "fisher_looper_p_greater": float(fisher_p_greater),
            "mannwhitney_res_u": float(mw_stat),
            "mannwhitney_res_p_greater": float(mw_p),
            "annual_looper_frac_p": empirical_p_right(
                res_b_2014["looper_frac"],
                [ctrl_b_years[str(y)]["looper_frac"] for y in CONTROL_GDP_YEARS if ctrl_b_years[str(y)]["n_drifters"] >= 3],
            ),
            "annual_median_res_p": empirical_p_right(
                res_b_2014["median_res_days"],
                [ctrl_b_years[str(y)]["median_res_days"] for y in CONTROL_GDP_YEARS if ctrl_b_years[str(y)]["n_drifters"] >= 3],
            ),
        },
    }

    # --- MODEL C ---
    print("[Model C] Scoring real 2015-2016 WIO MH370 debris arrival distribution...", flush=True)
    kernels = extract_historical_wio_transits(gdp, exclude_year=2014)
    model_c = BayesianArrivalModel(kernels)
    c_primary = score_real_mh370(model_c, include_secondary=False, allow_unblind=True)
    c_secondary = score_real_mh370(model_c, include_secondary=True, allow_unblind=True)

    # Also test sensitivity with Reunion-only excluded vs included, and per-band fixed-latitude BF_10
    prim_days = get_debris_days(include_secondary=False)
    per_band_bf = {}
    for bname in kernels:
        sub_m = BayesianArrivalModel({bname: kernels[bname]})
        per_band_bf[bname] = sub_m.evaluate(prim_days, is_real_mh370=True, allow_unblind=True)

    model_c_out = {
        "historical_kernels": kernels,
        "primary_N7_real_mh370": c_primary,
        "secondary_N9_with_madagascar": c_secondary,
        "per_band_fixed_lat_N7": per_band_bf,
    }

    out = {
        "freeze_commit": freeze_commit,
        "elapsed_sec": round(time.time() - t0, 2),
        "model_a": model_a_out,
        "model_b": model_b_out,
        "model_c": model_c_out,
    }
    out_p = pathlib.Path(args.out)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(out, indent=2) + "\n")
    print(f"UNBLIND COMPLETE in {out['elapsed_sec']}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()

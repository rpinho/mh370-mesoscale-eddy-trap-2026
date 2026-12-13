"""Pre-unblinding validation suite: >= 4,500 synthetic injections & scrambled-year nulls.

STRICTLY BLIND TO 2014:
  - Model A uses ONLY control years [2012, 2013, 2015, 2016, 2017, 2018, 2019].
  - Model B uses ONLY control years 2005-2013 & 2015-2024.
  - Model C uses ONLY historical non-2014 WIO transit kernels and synthetic catalogs.

Runs:
  - 500 synthetic geostrophic eddy injections + 1,000 scrambled-year/shift nulls (Model A)
  - 500 synthetic trapped loopers + 500 synthetic untrapped drifters + 500 scrambled-year
    bootstrap nulls on real GDP drifters (Model B)
  - 500 synthetic trapped arrival catalogs + 1,000 untrapped null catalogs (Model C)
Total = 4,500 trials.
"""
from __future__ import annotations

import json
import pathlib
import sys
import time
import numpy as np

from src.arc_geometry import arc7_lon_for_lat, haversine_km
from src.model_a_eddy_altimetry import (
    AltimetryField,
    advect_particles_rk4,
    compute_okubo_weiss,
    detect_eddies_frame,
    inject_synthetic_eddy,
    load_altimetry_year,
    summarize_year_model_a,
)
from src.model_b_drifter_looping import (
    analyze_gdp_year,
    classify_drifter_segment,
    generate_synthetic_drifter,
    load_gdp_tracks,
)
from src.model_c_bayesian_arrival import (
    BayesianArrivalModel,
    extract_historical_wio_transits,
)

CONTROL_SLA_YEARS = [2012, 2013, 2015, 2016, 2017, 2018, 2019]
CONTROL_GDP_YEARS = [y for y in range(2005, 2025) if y != 2014]


def run_model_a_validation(sla_dir: pathlib.Path, rng: np.random.Generator) -> dict:
    print("[Model A] Loading 7 control altimetry years (2014 strictly excluded)...", flush=True)
    fields: dict[int, AltimetryField] = {}
    control_summaries = {}
    for yr in CONTROL_SLA_YEARS:
        f = load_altimetry_year(sla_dir / f"noaa_sla_dt_{yr}.nc", year=yr, allow_unblind=False)
        fields[yr] = f
        control_summaries[str(yr)] = summarize_year_model_a(f, seed=1000 + yr, n_per_bin=64)
        print(
            f"  Control {yr}: n_arc_eddies={control_summaries[str(yr)]['n_named_arc7_eddies']}, "
            f"max_life={control_summaries[str(yr)]['T_A3_max_eddy_lifetime_days']:.1f}d, "
            f"max_res={control_summaries[str(yr)]['T_A2_max_median_res_days']:.1f}d, "
            f"max_trap60={control_summaries[str(yr)]['T_A1_max_trapped_frac_60d']:.3f}",
            flush=True,
        )

    # 500 synthetic geostrophic eddy injections on real control-year frames
    print("[Model A] Running 500 synthetic geostrophic eddy injections...", flush=True)
    pos_errs_km = []
    amp_rel_errs = []
    pol_correct = 0
    detected = 0
    for i in range(500):
        yr = int(rng.choice(CONTROL_SLA_YEARS))
        base = fields[yr]
        ti = int(rng.integers(10, len(base.times_days_from_mar8) - 10))
        c_lat = float(rng.uniform(-39.0, -26.0))
        c_lon = float(arc7_lon_for_lat(c_lat)) + float(rng.uniform(-3.0, 3.0))
        amp = float(rng.uniform(0.10, 0.25))
        rad = float(rng.uniform(60.0, 130.0))
        pol = int(rng.choice([-1, 1]))

        # Single-frame slice for fast exact injection testing
        sub = AltimetryField(
            year=yr,
            times_days_from_mar8=base.times_days_from_mar8[ti : ti + 1],
            lats=base.lats,
            lons=base.lons,
            sla=base.sla[ti : ti + 1],
            u=base.u[ti : ti + 1],
            v=base.v[ti : ti + 1],
        )
        inj = inject_synthetic_eddy(
            sub, center_lat=c_lat, center_lon=c_lon, amp_m=amp, radius_km=rad,
            polarity=pol, lifetime_days=60.0, start_day=float(sub.times_days_from_mar8[0]) - 20.0,
            westward_km_per_day=0.0,
        )
        W, _ = compute_okubo_weiss(inj.u, inj.v, inj.lats, inj.lons)
        eds = detect_eddies_frame(inj.sla[0], W[0], inj.lats, inj.lons)
        # Find closest detected eddy within 150 km
        matches = [
            (float(haversine_km(c_lat, c_lon, e["lat"], e["lon"])), e)
            for e in eds
            if float(haversine_km(c_lat, c_lon, e["lat"], e["lon"])) <= 150.0
        ]
        if matches:
            d_km, best = min(matches, key=lambda x: x[0])
            detected += 1
            pos_errs_km.append(d_km)
            if best["polarity"] == pol:
                pol_correct += 1
            amp_rel_errs.append(abs(best["amp_m"] - amp) / amp)

    # 30 paired full-season Lagrangian trapping injections (verify RK4 detects retention boost!)
    print("[Model A] Running 30 paired full-season Lagrangian trapping injections...", flush=True)
    lagr_deltas = []
    for i in range(30):
        yr = CONTROL_SLA_YEARS[i % len(CONTROL_SLA_YEARS)]
        base = fields[yr]
        t_lat = float(rng.uniform(-38.0, -27.0))
        t_lon = float(arc7_lon_for_lat(t_lat))
        pol = int(rng.choice([-1, 1]))
        inj = inject_synthetic_eddy(
            base, center_lat=t_lat, center_lon=t_lon, amp_m=0.22, radius_km=95.0,
            polarity=pol, lifetime_days=100.0, start_day=-10.0, westward_km_per_day=1.0,
        )
        r_base = advect_particles_rk4(base, release_lats=np.array([t_lat]), n_per_bin=48, seed=2000 + i)
        r_inj = advect_particles_rk4(inj, release_lats=np.array([t_lat]), n_per_bin=48, seed=2000 + i)
        lagr_deltas.append(r_inj["T_A2_max_median_res_days"] - r_base["T_A2_max_median_res_days"])

    # 1,000 scrambled-year & shifted-arc spatial nulls on real control years
    print("[Model A] Running 1,000 scrambled-year & shifted-arc spatial nulls...", flush=True)
    # Precompute OW and SLA for all 7 control years
    ow_cache = {}
    for yr, f in fields.items():
        W, _ = compute_okubo_weiss(f.u, f.v, f.lats, f.lons)
        valid = W[np.isfinite(W)]
        ow_cache[yr] = (W, -0.2 * float(np.std(valid)))

    null_eddy_occupancy = []
    null_peak_sla = []
    arc_lats = np.arange(-40.0, -24.5, 1.0)
    arc_lons = arc7_lon_for_lat(arc_lats)
    for i in range(1000):
        yr = int(rng.choice(CONTROL_SLA_YEARS))
        f = fields[yr]
        W, ow_th = ow_cache[yr]
        # Random longitude shift in [-6, +6] deg and random time-window shift
        dlon = float(rng.uniform(-6.0, 6.0))
        # Restrict to Mar 8 - Jun 30 frames (days 0..114)
        t_mask = (f.times_days_from_mar8 >= 0.0) & (f.times_days_from_mar8 <= 114.0)
        t_indices = np.where(t_mask)[0]
        # Sample along shifted arc
        lat_idx = np.searchsorted(f.lats, arc_lats)
        lon_idx = np.clip(np.searchsorted(f.lons, arc_lons + dlon), 0, len(f.lons) - 1)
        occ_vals = []
        sla_vals = []
        for b in range(len(arc_lats)):
            w_ts = W[t_indices, lat_idx[b], lon_idx[b]]
            s_ts = np.abs(f.sla[t_indices, lat_idx[b], lon_idx[b]])
            occ_vals.append(float(np.nanmean(w_ts < ow_th)))
            sla_vals.append(float(np.nanmax(s_ts)))
        null_eddy_occupancy.append(max(occ_vals))
        null_peak_sla.append(max(sla_vals))

    return {
        "n_injection_trials": 500,
        "n_lagr_paired_trials": 30,
        "n_null_trials": 1000,
        "injection_detection_rate": float(detected / 500.0),
        "injection_polarity_accuracy": float(pol_correct / max(1, detected)),
        "injection_median_pos_err_km": float(np.median(pos_errs_km)) if pos_errs_km else float("nan"),
        "injection_p90_pos_err_km": float(np.percentile(pos_errs_km, 90)) if pos_errs_km else float("nan"),
        "injection_median_amp_rel_err": float(np.median(amp_rel_errs)) if amp_rel_errs else float("nan"),
        "lagr_injection_median_delta_res_days": float(np.median(lagr_deltas)),
        "lagr_injection_pos_frac": float(np.mean(np.array(lagr_deltas) > 0.0)),
        "null_max_ow_occupancy_p50": float(np.percentile(null_eddy_occupancy, 50)),
        "null_max_ow_occupancy_p95": float(np.percentile(null_eddy_occupancy, 95)),
        "null_max_sla_m_p50": float(np.percentile(null_peak_sla, 50)),
        "null_max_sla_m_p95": float(np.percentile(null_peak_sla, 95)),
        "control_years": control_summaries,
    }


def run_model_b_validation(gdp: dict[str, np.ndarray], rng: np.random.Generator) -> dict:
    print("[Model B] Running 500 trapped + 500 untrapped synthetic drifter trials (with inertial noise)...", flush=True)
    tp = 0
    fp = 0
    trapped_res = []
    untrapped_res = []
    for _ in range(500):
        t, la, lo = generate_synthetic_drifter(trapped=True, rng=rng)
        r = classify_drifter_segment(t, la, lo)
        if r and r["is_looper"]:
            tp += 1
        if r:
            trapped_res.append(r["res_days_250km"])
    for _ in range(500):
        t, la, lo = generate_synthetic_drifter(trapped=False, rng=rng)
        r = classify_drifter_segment(t, la, lo)
        if r and r["is_looper"]:
            fp += 1
        if r:
            untrapped_res.append(r["res_days_250km"])

    print("[Model B] Analyzing 19 control GDP years (2005-2013, 2015-2024)...", flush=True)
    ctrl_years = {}
    all_ctrl_drifters = []
    for yr in CONTROL_GDP_YEARS:
        res = analyze_gdp_year(gdp, year=yr, allow_unblind=False)
        ctrl_years[str(yr)] = {k: v for k, v in res.items() if k != "drifters"}
        all_ctrl_drifters.extend(res["drifters"])

    # 500 scrambled-year bootstrap nulls (drawing typical annual sample size from pooled control drifters)
    print("[Model B] Running 500 scrambled-year bootstrap nulls on real GDP drifters...", flush=True)
    annual_counts = [ctrl_years[str(y)]["n_drifters"] for y in CONTROL_GDP_YEARS if ctrl_years[str(y)]["n_drifters"] > 0]
    med_n = max(5, int(round(float(np.median(annual_counts))))) if annual_counts else 10
    is_loop_pool = np.array([1.0 if d["is_looper"] else 0.0 for d in all_ctrl_drifters])
    res_pool = np.array([d["res_days_250km"] for d in all_ctrl_drifters])
    boot_looper_frac = []
    boot_med_res = []
    for _ in range(500):
        idx = rng.integers(0, len(all_ctrl_drifters), size=med_n)
        boot_looper_frac.append(float(np.mean(is_loop_pool[idx])))
        boot_med_res.append(float(np.median(res_pool[idx])))

    return {
        "n_trapped_synth": 500,
        "n_untrapped_synth": 500,
        "n_bootstrap_nulls": 500,
        "synth_tpr": float(tp / 500.0),
        "synth_fpr": float(fp / 500.0),
        "synth_trapped_median_res_days": float(np.median(trapped_res)),
        "synth_untrapped_median_res_days": float(np.median(untrapped_res)),
        "n_control_years": len(CONTROL_GDP_YEARS),
        "total_control_drifters": len(all_ctrl_drifters),
        "pooled_control_looper_frac": float(np.mean(is_loop_pool)) if len(is_loop_pool) else 0.0,
        "pooled_control_median_res_days": float(np.median(res_pool)) if len(res_pool) else 0.0,
        "bootstrap_sample_size": med_n,
        "bootstrap_looper_frac_p50": float(np.percentile(boot_looper_frac, 50)),
        "bootstrap_looper_frac_p95": float(np.percentile(boot_looper_frac, 95)),
        "bootstrap_med_res_p50": float(np.percentile(boot_med_res, 50)),
        "bootstrap_med_res_p95": float(np.percentile(boot_med_res, 95)),
        "control_years": ctrl_years,
    }


def run_model_c_validation(gdp: dict[str, np.ndarray], rng: np.random.Generator) -> dict:
    print("[Model C] Extracting historical non-2014 WIO transit kernels from NOAA GDP...", flush=True)
    kernels = extract_historical_wio_transits(gdp, exclude_year=2014)
    for b, k in kernels.items():
        print(
            f"  Band {b}: n={k['n_drifters']}, med={k['median_days']:.1f}d, "
            f"IQR={k['iqr_days']:.1f}d, KS p={k['ks_p']:.3f}",
            flush=True,
        )
    model = BayesianArrivalModel(kernels)
    bands = list(kernels.keys())

    # 1,000 untrapped null catalogs (N=7 items, matching primary MH370 sample size)
    print("[Model C] Running 1,000 untrapped null catalogs + 500 trapped injection catalogs...", flush=True)
    null_bfs = []
    for _ in range(1000):
        b = str(rng.choice(bands))
        beach = float(rng.uniform(15.0, 90.0))
        cat = model.sample_synthetic_catalog(7, b, f_trap=0.0, tau_trap=0.0, beach_mean=beach, rng=rng)
        res = model.evaluate(cat, is_real_mh370=False)
        null_bfs.append(res["ln_BF_10"])

    # 500 trapped injection catalogs (N=7, strong trapping f in [0.6, 1.0], tau in [120, 180] d)
    inj_bfs_n7 = []
    for _ in range(500):
        b = str(rng.choice(bands))
        f_tr = float(rng.uniform(0.6, 1.0))
        tau_tr = float(rng.uniform(120.0, 180.0))
        beach = float(rng.uniform(15.0, 60.0))
        cat = model.sample_synthetic_catalog(7, b, f_trap=f_tr, tau_trap=tau_tr, beach_mean=beach, rng=rng)
        res = model.evaluate(cat, is_real_mh370=False)
        inj_bfs_n7.append(res["ln_BF_10"])

    # Also test power at N=25 to confirm asymptotic consistency of the Bayes Factor
    inj_bfs_n25 = []
    for _ in range(100):
        b = str(rng.choice(bands))
        cat = model.sample_synthetic_catalog(25, b, f_trap=0.8, tau_trap=150.0, beach_mean=30.0, rng=rng)
        inj_bfs_n25.append(model.evaluate(cat, is_real_mh370=False)["ln_BF_10"])

    null_arr = np.asarray(null_bfs)
    inj7_arr = np.asarray(inj_bfs_n7)
    inj25_arr = np.asarray(inj_bfs_n25)

    return {
        "n_null_trials": 1000,
        "n_injection_trials": 500,
        "historical_kernels": kernels,
        "null_ln_BF10_median": float(np.median(null_arr)),
        "null_ln_BF10_p95": float(np.percentile(null_arr, 95)),
        "null_fpr_gt_1": float(np.mean(null_arr > 1.0)),
        "null_fpr_gt_2": float(np.mean(null_arr > 2.0)),
        "inj_n7_ln_BF10_median": float(np.median(inj7_arr)),
        "inj_n7_power_gt_1": float(np.mean(inj7_arr > 1.0)),
        "inj_n7_power_gt_2": float(np.mean(inj7_arr > 2.0)),
        "inj_n25_ln_BF10_median": float(np.median(inj25_arr)),
        "inj_n25_power_gt_2": float(np.mean(inj25_arr > 2.0)),
    }


def main(data_dir: str, out_path: str, seed: int = 20261213) -> None:
    t0 = time.time()
    rng = np.random.default_rng(seed)
    ddir = pathlib.Path(data_dir)

    res_a = run_model_a_validation(ddir / "sla_dt", rng)
    gdp = load_gdp_tracks(ddir / "gdp_tracks_io_2005_2024.npz")
    res_b = run_model_b_validation(gdp, rng)
    res_c = run_model_c_validation(gdp, rng)

    total_trials = (
        res_a["n_injection_trials"] + res_a["n_null_trials"]
        + res_b["n_trapped_synth"] + res_b["n_untrapped_synth"] + res_b["n_bootstrap_nulls"]
        + res_c["n_null_trials"] + res_c["n_injection_trials"]
    )
    out = {
        "seed": seed,
        "blind_status": "STRICTLY_BLIND_TO_2014",
        "total_trials": total_trials,
        "elapsed_sec": round(time.time() - t0, 2),
        "model_a": res_a,
        "model_b": res_b,
        "model_c": res_c,
    }
    p = pathlib.Path(out_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(out, indent=2) + "\n")
    print(f"DONE: {total_trials} pre-unblinding trials completed in {out['elapsed_sec']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    data_d = sys.argv[1] if len(sys.argv) > 1 else "data"
    out_f = sys.argv[2] if len(sys.argv) > 2 else "results/pre_unblind_nulls.json"
    main(data_d, out_f)

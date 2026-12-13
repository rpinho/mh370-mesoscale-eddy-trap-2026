"""Permanent pytest regression suite for Lead #44 (mh370_mesoscale_eddy_trap)."""
from __future__ import annotations

import numpy as np
import pytest

from src.arc_geometry import (
    arc7_lon_for_lat,
    arc7_waypoints,
    get_debris_days,
    haversine_km,
    min_dist_to_arc7_km,
)
from src.model_a_eddy_altimetry import (
    AltimetryField,
    compute_okubo_weiss,
    detect_eddies_frame,
    inject_synthetic_eddy,
    load_altimetry_year,
)
from src.model_b_drifter_looping import (
    analyze_gdp_year,
    classify_drifter_segment,
    generate_synthetic_drifter,
)
from src.model_c_bayesian_arrival import (
    BayesianArrivalModel,
    _convolve_lognorm_exp,
    score_real_mh370,
)


def test_arc7_geometry_matches_atsb_focal_point():
    # ATSB / CSIRO focal region near 35.6S is ~92.8E (within <0.6 deg of spherical 7th arc)
    lon_356 = float(arc7_lon_for_lat(-35.6))
    assert 92.0 <= lon_356 <= 93.6
    lats, lons = arc7_waypoints(-40.0, -25.0, step=1.0)
    # Moving north from 40S to 25S, eastern 7th-arc longitude strictly increases
    assert np.all(np.diff(lons) > 0.0)
    # Regression test: 0.05-deg discretization must keep on-arc error < 5 km
    assert float(min_dist_to_arc7_km(-35.6, lon_356)) < 5.0


def test_blinding_guards_block_2014_without_flag():
    with pytest.raises(PermissionError):
        load_altimetry_year("nonexistent_2014.nc", year=2014, allow_unblind=False)
    dummy_gdp = {
        "drifter_id": np.array([1], dtype=np.uint64),
        "time_sec": np.array([1394236800], dtype=np.int64),
        "lat": np.array([-33.0]),
        "lon": np.array([95.0]),
        "undrogued": np.array([False]),
    }
    with pytest.raises(PermissionError):
        analyze_gdp_year(dummy_gdp, year=2014, allow_unblind=False)

    dummy_kernels = {
        "30S-35S": {"lognorm_mu": np.log(500.0), "lognorm_sigma": 0.25},
    }
    m = BayesianArrivalModel(dummy_kernels)
    with pytest.raises(PermissionError):
        score_real_mh370(m, allow_unblind=False)


def test_model_a_synthetic_geostrophic_eddy_physics_and_recovery():
    lats = np.arange(-42.0, -22.0, 0.25)
    lons = np.arange(82.0, 110.0, 0.25)
    zeros = np.zeros((1, len(lats), len(lons)), dtype=np.float64)
    bg = AltimetryField(
        year=2012,
        times_days_from_mar8=np.array([10.0]),
        lats=lats,
        lons=lons,
        sla=zeros,
        u=zeros,
        v=zeros,
    )
    # Inject Southern Hemisphere anticyclonic eddy (SLA > 0 => CCW rotation => omega > 0)
    inj = inject_synthetic_eddy(
        bg, center_lat=-33.0, center_lon=95.0, amp_m=0.20, radius_km=85.0,
        polarity=+1, lifetime_days=60.0, start_day=-10.0, westward_km_per_day=0.0,
    )
    W, omega = compute_okubo_weiss(inj.u, inj.v, inj.lats, inj.lons)
    iy = int(np.argmin(np.abs(lats - (-33.0))))
    ix = int(np.argmin(np.abs(lons - 95.0)))
    # Core must be rotation-dominated (W < 0) and anticyclonic in SH (omega > 0)
    assert W[0, iy, ix] < 0.0
    assert omega[0, iy, ix] > 0.0

    eds = detect_eddies_frame(inj.sla[0], W[0], lats, lons)
    assert len(eds) == 1
    ed = eds[0]
    assert ed["polarity"] == +1
    assert float(haversine_km(-33.0, 95.0, ed["lat"], ed["lon"])) < 25.0
    assert abs(ed["amp_m"] - 0.20) < 0.02


def test_model_a_half_max_contour_prevents_gyre_lobe_merger():
    """Regression test: eddy embedded in a broad +0.07m background gyre lobe must NOT merge and vanish."""
    lats = np.arange(-42.0, -22.0, 0.25)
    lons = np.arange(82.0, 110.0, 0.25)
    # Uniform +0.07m background SLA pedestal (above 0.05m threshold!)
    sla_bg = np.full((1, len(lats), len(lons)), 0.07, dtype=np.float64)
    zeros = np.zeros_like(sla_bg)
    bg = AltimetryField(
        year=2012,
        times_days_from_mar8=np.array([10.0]),
        lats=lats,
        lons=lons,
        sla=sla_bg,
        u=zeros,
        v=zeros,
    )
    inj = inject_synthetic_eddy(
        bg, center_lat=-33.0, center_lon=95.0, amp_m=0.18, radius_km=85.0,
        polarity=+1, lifetime_days=60.0, start_day=-10.0, westward_km_per_day=0.0,
    )
    W, _ = compute_okubo_weiss(inj.u, inj.v, inj.lats, inj.lons)
    eds = detect_eddies_frame(inj.sla[0], W[0], lats, lons)
    assert len(eds) == 1
    assert float(haversine_km(-33.0, 95.0, eds[0]["lat"], eds[0]["lon"])) < 25.0


def test_model_b_rejects_inertial_oscillations_and_recovers_mesoscale_loopers():
    rng = np.random.default_rng(12345)
    # 20 trapped mesoscale loopers -> high TPR
    trapped_hits = 0
    for _ in range(20):
        t, la, lo = generate_synthetic_drifter(trapped=True, rng=rng)
        res = classify_drifter_segment(t, la, lo)
        assert res is not None
        trapped_hits += int(res["is_looper"])
    assert trapped_hits >= 18

    # 20 untrapped drifters WITH strong 22-h near-inertial circles -> must reject!
    untrapped_fps = 0
    for _ in range(20):
        t, la, lo = generate_synthetic_drifter(trapped=False, rng=rng)
        res = classify_drifter_segment(t, la, lo)
        assert res is not None
        untrapped_fps += int(res["is_looper"])
    assert untrapped_fps <= 2


def test_model_c_convolution_and_bayes_factor_consistency():
    t_grid = np.arange(0.5, 1600.5, 1.0)
    p0 = _convolve_lognorm_exp(t_grid, np.log(450.0), 0.22, [30.0])
    p1 = _convolve_lognorm_exp(t_grid, np.log(450.0), 0.22, [30.0, 120.0])
    assert abs(float(np.sum(p0)) - 1.0) < 1e-3
    assert abs(float(np.sum(p1)) - 1.0) < 1e-3
    mean0 = float(np.sum(t_grid * p0))
    mean1 = float(np.sum(t_grid * p1))
    # Adding Exp(120d) shifts mean by ~120d (within minor tail truncation at 1600d)
    assert 105.0 <= (mean1 - mean0) <= 125.0

    # Large-N asymptotic Bayes Factor test (accounting for beaching-lag confounding up to 120d)
    kernels = {"30S-35S": {"lognorm_mu": np.log(450.0), "lognorm_sigma": 0.22}}
    model = BayesianArrivalModel(kernels)
    rng = np.random.default_rng(77)
    cat_trapped = model.sample_synthetic_catalog(40, "30S-35S", f_trap=0.85, tau_trap=150.0, beach_mean=30.0, rng=rng)
    cat_trapped_big = model.sample_synthetic_catalog(80, "30S-35S", f_trap=0.85, tau_trap=180.0, beach_mean=30.0, rng=rng)
    cat_untrapped = model.sample_synthetic_catalog(40, "30S-35S", f_trap=0.0, tau_trap=0.0, beach_mean=30.0, rng=rng)
    r_tr = model.evaluate(cat_trapped, is_real_mh370=False)
    r_tr_big = model.evaluate(cat_trapped_big, is_real_mh370=False)
    r_un = model.evaluate(cat_untrapped, is_real_mh370=False)
    assert r_tr["ln_BF_10"] > 1.5
    assert r_tr_big["ln_BF_10"] > 3.0
    assert r_un["ln_BF_10"] < 0.5


def test_published_debris_table_reunion_day_508():
    days = get_debris_days(include_secondary=False)
    assert len(days) == 7
    assert int(days[0]) == 508  # 2015-07-29 minus 2014-03-08

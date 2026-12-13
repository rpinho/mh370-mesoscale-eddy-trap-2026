# FREEZE.md — Pre-Unblinding Protocol Lock (Lead #44: `mh370_mesoscale_eddy_trap`)

**Date:** 2026-12-13 (UTC)  
**Blinding Status at Freeze:** **100% STRICTLY BLIND TO 2014.**  
No 2014 altimetry (`noaa_sla_dt_2014.nc`), no 2014 SODA currents, no 2014 NOAA GDP drifters, and no Model C evaluation of the real 2015–2016 MH370 WIO debris dates have been inspected or scored prior to this commit. All 2014 access paths are hard-locked behind `allow_unblind=True` and a git-commit check on `FREEZE.md`.

---

## 1. Scientific Question & Competing Hypotheses

- **$H_1$ (Anomalous 2014 7th-Arc Mesoscale Eddy Trap):** In March–June 2014, a named long-lived mesoscale eddy intersecting the MH370 7th arc (`25°S–40°S`) produced anomalously strong debris trapping (relative to typical SIO March–June years), AND/OR an eddy-trapping retention lag ($\Delta\tau_{\text{trap}} > 0$) significantly improves the Bayesian likelihood of the 2015–2016 Western Indian Ocean (WIO) debris arrival-time spread (508-day Réunion flaperon + late 2015–mid 2016 arrivals across Mozambique, South Africa, Mauritius, Tanzania, Madagascar).
- **$H_0$ (Null — Typical SIO Eddy Field / Untrapped Baseline):** The March–June 2014 mesoscale eddy field along the 7th arc is statistically typical of Southern Indian Ocean March–June seasons (control years: 2012, 2013, 2015–2019 in NOAA Delayed-Time SLA; 2005–2013 & 2015–2024 in NOAA GDP drifters), AND the 2015–2016 WIO arrival spread does not show decisive Bayesian preference for excess eddy trapping over the historical non-2014 GDP transit kernel + beaching discovery lag.

---

## 2. Pre-Registered Models & Primary Test Statistics

### Model A — NOAA Delayed-Time Altimetry (`noaa_sla_dt`) Eddy Tracking + RK4 Lagrangian Retention
- **Data:** `noaa_sla_dt` (0.25°, 2-day cadence, Feb 15 – Jul 15, 2012–2019; 7 control years vs 2014 target).
- **Detector:** Local-extremum half-maximum closed-contour SLA (`|SLA| >= 0.05 m`, area $\ge 4$ cells, $R_{\text{eq}} \in [25, 260]\text{ km}$) confirmed by Okubo-Weiss rotation dominance (25th-percentile $W < -0.2\sigma_W$).
- **Primary Unsaturated Statistics (2014 vs 7 control years):**
  - `T_A4_max_eddy_amp_m`: Peak SLA amplitude (m) of any named long-lived ($\ge 30\text{ d}$) eddy intersecting within `150 km` of the 7th arc during March 8 – April 15.
  - `T_A5_max_eddy_core_frac_60d`: Maximum 60-day Lagrangian eddy-core occupancy ($W < -0.2\sigma_W$) across `25°S–40°S` 7th-arc release bins (`64` particles per `1°` bin, RK4 + $K_h = 20\text{ m}^2/\text{s}$).
  - `T_A6_max_median_res_150km_days`: Maximum median residence time within `150 km` of 7th-arc release point over 120 days.
- **Secondary Cross-Check:** Independent SODA 2014 March–June surface-current Okubo-Weiss check (`soda_surface_2014_2015.nc`) + named eddy catalog listing (`lat, lon, polarity, lifetime, max_amp`).

### Model B — Real NOAA GDP Drifter-Looping & Residence-Time Classifier
- **Data:** `gdp_tracks_io_2005_2024.npz` (1.11M observations; 19 control years 2005–2013 & 2015–2024 vs 2014 target) entering `25°S–40°S, 85°E–108°E` during March 1 – June 30.
- **Classifier:** 2.25-day low-pass filter (removes near-inertial oscillations), requiring $\ge 1.5$ coherent sub-inertial loops, phase coherence $\ge 0.65$, low-pass tortuosity $\ge 2.5$, and Veneziani spin $|\Omega_{\text{spin}}| \ge 0.20\text{ rad/day}$.
- **Primary Statistics (2014 vs 19 control years, $N_{\text{ctrl}} = 559$ drifters):**
  - One-sided Fisher exact $p$-value on `looper_frac` (`2014 > control`).
  - One-sided Mann-Whitney U $p$-value on `res_days_250km` (`2014 > control`).
- **Secondary Splits:** Drifters within `150 km` of the 7th arc; undrogued vs drogued cohort split.

### Model C — Bayesian Arrival-Time Spread Likelihood
- **Data:** Empirical WIO transit-time kernels (`25S-30S`, `30S-35S`, `35S-40S`) from historical non-2014 NOAA GDP drifters ($N = 152$ WIO-reaching drifters; KS $p \in [0.51, 0.89]$) evaluated against the primary $N = 7$ ATSB/MIASIT dated WIO recoveries (and secondary $N = 9$ with Madagascar).
- **Primary Statistic:** Exact quadrature Bayes Factor $\ln \text{BF}_{10} = \ln P(D \mid M_1\text{ [eddy trap mixture]}) - \ln P(D \mid M_0\text{ [untrapped + beaching lag]})$, plus $\ln \text{BF}_{20}$ (pure uniform trap $f = 1$).
- **Pre-Unblinding Power Caveat (Disclosed Before Unblinding):** At $N = 7$, the historical WIO transit IQR (`149–378 d`) + beaching lag (`15–120 d`) limits Model C power to `16%` at $\ln \text{BF}_{10} > 1$ (`1%` at $> 2$), while FPR is strictly controlled (`1.8%` at $> 1$, `0.0%` at $> 2$).

---

## 3. Pre-Registered Decision Thresholds

To claim **POSITIVE SUPPORT for $H_1$ (Anomalous 2014 Eddy Trap)**, we require **convergent evidence across at least 2 of the 3 independent models**:
1. **Model A:** At least one unsaturated retention/amplitude statistic (`T_A4`, `T_A5`, or `T_A6`) ranks #1 of 8 years ($p_{\text{emp}} = 0.125$, the minimum possible with 7 control years) AND exceeds the 1,000-trial spatial-null 95th percentile (`max_sla > 0.407 m` or `max_ow_occ > 0.684`).
2. **Model B:** Real 2014 GDP drifters show statistically significant excess looping or residence time vs the 19 control years ($p_{\text{Fisher}} < 0.05$ or $p_{\text{MW}} < 0.05$, and above the 500-trial bootstrap 95th percentile: `looper_frac > 0.652` or `median_res > 57.3 d`).
3. **Model C:** Real MH370 WIO arrival dates yield $\ln \text{BF}_{10} > 2.0$ (decisive Bayesian evidence for excess eddy trapping, calibrated FPR $= 0.000$ in 1,000 nulls).

If these criteria are NOT met, we report an **honest NULL (or descriptive catalog of real 2014 7th-arc eddies without anomalous trapping)**, regardless of whether individual named eddies existed on the 7th arc in March 2014.

---

## 4. Pre-Unblinding Validation Summary (4,500 Trials + 7/7 Pytest)

- **Pytest:** `7 passed in 5.99s` (`tests/test_eddy_trap.py`, covering 7th-arc geometry, blinding guards, SH geostrophic Okubo-Weiss sign, gyre-lobe merger regression, near-inertial rejection, Model C convolution & asymptotic BF).
- **Model A (1,500 trials):** 500 synthetic geostrophic eddy injections on real control SLA: detection rate `70.6%`, polarity accuracy `95.5%`; 30 paired full-season Lagrangian RK4 injections: `96.7%` (29/30) positive retention boost, median `+29.5 days`; 1,000 scrambled-year spatial nulls: `max_sla p95 = 0.407 m`, `max_ow_occ p95 = 0.684`.
- **Model B (1,500 trials):** 500 synthetic trapped loopers + 500 untrapped (with 22h inertial circles): `TPR = 0.946`, `FPR = 0.000` (median residence `86.6 d` vs `22.0 d`); 500 bootstrap nulls on 559 real control drifters: `looper_frac p50 = 0.478, p95 = 0.652`; `median_res p50 = 37.3 d, p95 = 57.3 d`.
- **Model C (1,500 trials):** 1,000 untrapped null catalogs ($N=7$): `null_fpr(ln BF > 1) = 0.018`, `null_fpr(ln BF > 2) = 0.000`; 500 trapped injection catalogs ($N=7$): median `ln BF_10 = +0.277` (vs `-0.245` null).

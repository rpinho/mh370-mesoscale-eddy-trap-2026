# REFEREE_R1.md — Independent Blind CLEAN_ROOM Referee Audit (Lead #44: `mh370_mesoscale_eddy_trap`)

**Audited Commit:** `8963f29313a99c95b302f122113b20a9abd02c7d` (`HEAD`)  
**Freeze Commit:** `273c46ff028f63c5945697d44b26c68675a99d19`  
**Audit Date (UTC):** 2026-12-13  
**Policy:** Strict social embargo (MH370 — GitHub + Zenodo archival only; zero X/social posting).  
**Verdict:** **`VERDICT: ACCEPT`** (Honest NULL upheld; 3 non-blocking technical notes documented below for archival completeness).

---

## 1. Pre-Registration & Blinding Audit — **PASS**

- **Commit Ordering:** Verified via `git log --format="%H %ai %ci %s"` and `git diff --stat 273c46ff 8963f293`:
  - `273c46ff` (`2026-12-13 14:34:30 -0500`) committed all analysis code (`src/*.py`), regression tests (`tests/test_eddy_trap.py`), `ASSUMPTIONS.md`, `FREEZE.md`, `data/sla_dt/manifest.json`, and 4,500 blind pre-unblinding null/injection trials (`results/pre_unblind_nulls.json`).
  - `8963f293` (`2026-12-13 14:37:33 -0500`) modified **only** `GRIEF.md`, `STATUS.md`, and `results/unblind_results.json` (zero edits to `src/`, `tests/`, or `FREEZE.md` after freeze).
- **Architectural Blinding Guards:** Verified hard `PermissionError` guards blocking 2014 access without `allow_unblind=True` in `src/model_a_eddy_altimetry.py:42-43`, `src/model_b_drifter_looping.py:175-176`, and `src/model_c_bayesian_arrival.py:189-190`, plus mandatory git-commit verification of `FREEZE.md` in `src/run_unblind.py:47-61`. All three guards are unit-tested in `tests/test_eddy_trap.py:44-62`.

---

## 2. Reproducibility & Verification — **PASS**

- **Fresh-Clone `pytest`:** Created an independent `git bundle` from `HEAD` (`8963f293`), cloned cleanly into a fresh temporary directory (`CPython 3.12.13`, `pytest 9.2.0`), and executed `pytest -v`:
  - **`7 passed in 4.26s`** (matches claimed `7/7`).
- **Raw Data Integrity (SHA-256):**
  - All 8 `noaa_sla_dt_{2012..2019}.nc` files matched byte counts and SHA-256 digests in `data/sla_dt/manifest.json:1-82`.
  - `data/gdp_tracks_io_2005_2024.npz` (`a1448fd6306db1e9eb65aef889d2a1259f297cee8dfd89c6390f0e9c449e79d2`) and `data/soda_surface_2014_2015.nc` (`9ba723d95834d17c3c583bbf0526f3f1b63b888ddde6fb9a30aa72c57f639fc2`) matched identically across local and clean-room verification environments.
- **Bit-for-Bit Unblind Rerun:** Executed `PYTHONPATH=. python src/run_unblind.py --unblind` in the clean clone (`70.46s`). Comparing the freshly generated JSON against committed `results/unblind_results.json` (excluding `elapsed_sec`) yielded an **EXACT BIT-FOR-BIT MATCH** across all keys and floating-point values.

---

## 3. Technical & Statistical Audit of Models A, B, and C

### (a) Model A — NOAA DT Altimetry (`noaa_sla_dt`) + SODA 2014 + RK4 Retention
- **Physics & Verification:** Southern Hemisphere geostrophic polarity and Okubo-Weiss sign ($W = s_n^2 + s_s^2 - \omega^2 < 0$, $\omega > 0$ for anticyclonic SLA $> 0$) are mathematically exact (`src/model_a_eddy_altimetry.py:66-92`, `ASSUMPTIONS.md:12-14`, `tests/test_eddy_trap.py:65-95`). Half-maximum contour extraction prevents gyre-lobe merger (`src/model_a_eddy_altimetry.py:138-162`, `tests/test_eddy_trap.py:98-121`).
- **Independent Verification of Eddy `ID=6`:** Direct inspection of `noaa_sla_dt_2014.nc` and `track_eddies()` confirms `ID=6` is a real, westward-propagating Leeuwin Current anticyclonic eddy:
  - Start (day `-21.0`, Feb 15): `-27.25°S, 101.64°E`, `0.346 m`.
  - Closest approach to 7th arc (day `7.0`, Mar 15): `-27.02°S, 100.57°E`, `5.51 km` (`results/unblind_results.json:11-23`).
  - Peak amplitude (day `97.0`, Jun 13): `-26.85°S, 96.40°E`, `0.4632 m` (`365.7 km` west of arc).
  - End (day `129.0`, Jul 15): `-26.90°S, 95.16°E`, `0.407 m` (~`4.3 km/day` westward Rossby drift).
  - Independently confirmed by SODA 2014 (`max_ow_eddy_frac = 0.9167` at `-27.0°S`, `results/unblind_results.json:368-369,463-468`).
- **Non-Blocking Technical Note 1 (Literal Pre-Registered Gate Accounting, `FREEZE.md:45` vs `STATUS.md:32`):** `FREEZE.md:45` specifies an `OR` criterion for Model A ("At least one unsaturated retention/amplitude statistic (`T_A4`, `T_A5`, or `T_A6`) ranks #1 of 8 years (`p_emp = 0.125`) AND exceeds the 1,000-trial spatial-null 95th percentile (`max_sla > 0.407 m` or `max_ow_occ > 0.684`)"). Because `T_A4 = 0.4632 m` (`p_emp = 0.125`, `> 0.407 m`), Model A **literally satisfied its pre-registered gate** (`1/3` models passed, still below the required `>= 2/3` in `FREEZE.md:44`), whereas `STATUS.md:32` summarizes this as `0/3 models fully pass` (though `STATUS.md:24` accurately notes `Amplitude passes, BUT retention fails`). The overall NULL verdict (`1/3 < 2/3`) is completely unaffected.
- **Non-Blocking Technical Note 2 (Eulerian Fixed-Point vs Moving-Core Retention, `src/model_a_eddy_altimetry.py:351-354`):** `res_days_150` (`T_A6 = 59.0 d` at `-36°S` vs control median `82.0 d`, `p = 1.000`) measures distance from the *fixed* release point `(lat0, lon0)`. Particles released at `-26°S` inside `ID=6` remained tightly trapped inside the westward-propagating eddy core (`eddy_core_frac_60d = 0.808`, `final_lon_median = 95.76°E`, `final_lon_iqr = 0.65°`, `results/unblind_results.json:235-245`) while exiting the fixed 150 km circle (`20.25 d`). Crucially, the moving-core metric `T_A5 = 0.808` (`p = 0.250`, rank #2/8 behind 2013's `0.928`) *does* track the moving eddy core and still fails to rank #1/8, so the NULL conclusion is robust to this distinction.

### (b) Model B — Real NOAA GDP Drifter-Looping & Residence-Time Classifier
- **Validation & Filtering:** 2.25-day (`9`-sample) boxcar low-pass filter (`src/model_b_drifter_looping.py:68-72`) combined with 4 physical looper criteria (`r_max <= 350 km`, `speed >= 0.03 m/s`, `tortuosity >= 2.5`, `coherence >= 0.65`, `|spin| >= 0.20 rad/day`; lines `115-140`) cleanly rejects 22 h near-inertial circles (`TPR = 0.946`, `FPR = 0.000` in 1,000 synthetic trials, `results/pre_unblind_nulls.json`).
- **Unblinded Test Verification:** 2014 (`n = 16`, `9` loopers = `56.25%`, median res `43.0 d`, `p90 = 58.75 d`) vs 19 control years (`n_ctrl = 559`, `275` loopers = `49.19%`, median res `37.25 d`, `p90 = 104.55 d`): Fisher exact one-sided `p = 0.3812`, Mann-Whitney U one-sided `p = 0.7177` (`U = 4095.0 < 4472`, reflecting the absence of a >75-day residence tail in 2014; `results/unblind_results.json:845-858`). The drogue split (`undrogued_median_res = 32.25 d` vs `drogued_median_res = 47.75 d`, lines `837-844`) and `<150 km` arc subset (`1/6 = 16.7%` loopers, lines `739-744`) further reinforce the NULL.

### (c) Model C — Bayesian Arrival-Time Spread Likelihood
- **Historical Kernels & Quadrature:** Non-2014 GDP WIO transit kernels ($N = 152$, KS $p \in [0.512, 0.888]$, `results/unblind_results.json:861-898`) and exact marginal likelihood quadrature (`src/model_c_bayesian_arrival.py:194-225`) are properly implemented. The published ATSB/MIASIT recovery dates (`src/arc_geometry.py:69-160`, Réunion day `508` through Tanzania day `835`) are accurate. Low statistical power at $N=7$ (`16%` at `ln BF > 1`, `1%` at `ln BF > 2`) was transparently pre-disclosed in `FREEZE.md:38` and `GRIEF.md:15-19`.
- **Non-Blocking Technical Note 3 (Conservative WIO Longitude Cutoff `lon <= 60°E`, `src/model_c_bayesian_arrival.py:32,72`):** Historical transit times measure first crossing of `lon <= 60.0°E` (Réunion/Mauritius longitude), whereas 4 of the 7 primary MH370 recoveries beached 2,000–3,500 km farther west in Mozambique (`35.3°–35.5°E`), Tanzania (`39.85°E`), and South Africa (`22.15°E`). Unmodeled westward transit beyond `60°E` conservatively biases `ln_BF_10` *upward* (toward trapping/delay); yet even with this conservative bias, `ln_BF_10 = +0.515` (`N=7`, `+0.853` for `N=9`, far below `> 2.0`) remains inconclusive, and the latitude posterior strongly favors `35°S–40°S` (`74.2%–81.6%` under $M_1$, `77.7%–83.5%` under $M_0$) over `25°S–30°S` (`5.7%–10.1%`, `results/unblind_results.json:906-942`), contradicting eddy `ID=6` at `27°S`. (A minor 0.5-day/convolution grid-indexing offset in `_convolve_lognorm_exp` at `src/model_c_bayesian_arrival.py:144` is `< 0.2%` of 500–800 d transit times and negligible.)

---

## 4. Final Referee Verdict

**`VERDICT: ACCEPT`**

All pre-registration, blinding, regression-test, and bit-for-bit fresh-clone reproducibility gates are fully satisfied. The headline **HONEST NULL** on anomalous 2014 7th-arc mesoscale eddy trapping—paired with the verified descriptive documentation of the northern Leeuwin Current anticyclonic eddy `ID=6` at `-27.02°S, 100.57°E`—is scientifically sound, reproducible, and ready for private/archival GitHub + Zenodo release under the MH370 social embargo.

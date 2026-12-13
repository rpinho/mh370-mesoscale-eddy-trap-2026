# MH370 7th-Arc Mesoscale Eddy Trapping Audit (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25165245.svg)](https://doi.org/10.5281/zenodo.25165245)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

> **AI-Assistance & Peer-Review Disclosure:** Directed by Ricardo Pinho (`ORCID: 0009-0006-2744-2599`); analysis, code, and independent blind `CLEAN_ROOM` refereeing (R1) were performed by AI agents; all headline numbers were reproduced bit-for-bit from a fresh clone (`7/7` pytest passing). **Not externally peer-reviewed.**

## Overview

This repository provides a strictly pre-registered (`FREEZE.md`), blinded, reproducible test of whether anomalous March–June 2014 mesoscale eddy trapping along the Malaysia Airlines Flight 370 (MH370) 7th arc (`25°S–40°S`) explains the 2015–2016 Western Indian Ocean (WIO) debris arrival-time spread.

Three independent models were frozen and calibrated across **4,500 blind pre-unblinding null and injection trials** (`results/pre_unblind_nulls.json`) before any 2014 data or real MH370 recovery dates were accessed:

1. **Model A (NOAA/NESDIS/STAR Delayed-Time Altimetry + SODA 2014 + RK4 Lagrangian Retention):** `noaa_sla_dt` (`0.25°`, 2-day cadence, Feb 15 – Jul 15 across `2012–2019`; 7 control years vs 2014 target), half-maximum closed-contour + Okubo-Weiss eddy tracking, 1,024-particle RK4 advection, and independent SODA 2014 surface-current cross-check.
2. **Model B (Real NOAA GDP Drifter-Looping & Residence-Time Classifier):** Real NOAA Global Drifter Program (`2005–2024`, `1.11M` observations; 19 control years `n = 559` vs `n = 16` in 2014) with a 2.25-day low-pass filter rejecting near-inertial oscillations (`TPR = 0.946`, `FPR = 0.000` in synthetic calibration) plus drogued vs undrogued cohort split.
3. **Model C (Bayesian WIO Arrival-Time Spread Likelihood):** Empirical non-2014 GDP WIO transit-time kernels (`N = 152` WIO-reaching drifters; KS `p ∈ [0.512, 0.888]`) evaluated via exact marginal-likelihood quadrature against the `N = 7` primary (and `N = 9` secondary) dated ATSB/MIASIT WIO debris recoveries.

---

## Key Verified Findings (R1 `VERDICT: ACCEPT`, Commit `8963f293`)

### Overall Verdict: **HONEST NULL**
Anomalous 2014 7th-arc mesoscale eddy trapping is **NOT** supported by the pre-registered multi-model criteria (`>= 2/3` independent models required).

- **Documented Northern Eddy `ID=6`:** Model A did identify a real, unusually strong long-lived anticyclonic Leeuwin Current eddy (**`ID=6`**) at **`-27.02°S, 100.57°E`**, with **`0.463 m`** peak SLA (**#1/8 yr**, `p_emp = 0.125`, exceeding the 1,000-trial spatial-null `p95 = 0.407 m`), **`150 d`** lifetime, **`R = 175 km`**, passing **`6 km`** (`5.51 km`) from the northern 7th arc on Day +7 (15 March 2014), independently confirmed by SODA 2014 (`0.917` Okubo-Weiss eddy fraction at `-27.0°S`).
- **No Anomalous Full-Arc Retention (Model A):** Full-arc fixed-point Lagrangian retention (`T_A6 = 59.0 d`) was *shorter* than the 7-year control median (`82.0 d`, `p = 1.000`), and moving-core eddy occupancy (`T_A5 = 0.808`) ranked **#2/8** (`p = 0.250`, behind 2013's `0.928`).
- **No Excess Drifter Looping (Model B):** Real 2014 NOAA GDP drifters showed no excess looping (`56.2%` vs `49.2%` in 19 control years, Fisher `p = 0.3812`) and no excess residence time (`43.0 d` vs `37.2 d`, Mann-Whitney `p = 0.7177`; `<150 km` near-arc subset `1/6 = 16.7%`). Moreover, **undrogued** surface drifters had *shorter* median residence (**`32.3 d`**) than **drogued** 15 m drifters (**`47.8 d`**), confirming that windage/Stokes drift reduces surface eddy retention.
- **Inconclusive Arrival Spread & Latitude Mismatch (Model C):** Bayesian WIO arrival-time spread yielded **`ln BF_10 = +0.515`** (`N = 7`, `ln BF_20 = +0.801`; `N = 9`: `ln BF_10 = +0.853`, far below pre-registered `> 2.0`), and the latitude posterior strongly favors **`35°S–40°S`** (**`74%–82%`**) rather than `27°S` (`25°S–30°S` receives only `6%–10%`).

| Model | Primary 2014 / MH370 Metric | Control / Null Baseline | Test Statistic / $p$-value | Pre-Registered Gate (`FREEZE.md`) |
|---|---|---|---|---|
| **Model A** (NOAA DT SLA + RK4) | `T_A4` peak amp **`0.463 m`** (`ID=6`, `-27.02°S, 100.57°E`, `150 d`, `R=175 km`, `6 km` from arc); `T_A5 = 0.808`; `T_A6 = 59.0 d` | 7-yr ctrl med `0.282 m` (`p95 = 0.407 m`); ctrl med `T_A6 = 82.0 d` | `T_A4`: `p = 0.125` (#1/8); `T_A5`: `p = 0.250` (#2/8); `T_A6`: `p = 1.000` | Amplitude passes OR-gate, **retention fails** |
| **Model A Cross-Check** (SODA 2014) | Peak Mar–Jun 2014 OW eddy fraction **`0.917`** at `-27.0°S` | Independent reanalysis | Confirms `ID=6` at `27°S` | Descriptive confirmation at `27°S` only |
| **Model B** (NOAA GDP Drifters) | `9/16` loopers (**`56.2%`**), med res **`43.0 d`**; undrogued **`32.3 d`** vs drogued **`47.8 d`** | 19-yr ctrl (`n = 559`): **`49.2%`** loopers, med res **`37.2 d`** | Fisher `p = 0.3812`, MW `p = 0.7177` | **FAIL (NULL)** |
| **Model C** (Bayesian WIO Arrival) | Primary `N = 7`: **`ln BF_10 = +0.515`** (`N = 9`: `+0.853`) | Pre-registered threshold `ln BF_10 > 2.0` | Posterior favors **`35°S–40°S`** (`74–82%`), not `27°S` (`6–10%`) | **FAIL (INCONCLUSIVE / NULL)** |

---

## Repository Structure

- `FREEZE.md` — Pre-registration frozen strictly prior to unblinding (`273c46ff`, verified unaltered).
- `ASSUMPTIONS.md` — Explicit physical, statistical, and observational assumptions (`A1`–`A6`) with proofs and counterexamples.
- `GRIEF.md` — Adversarial self-critique covering `ID=6` vs global null, Model C low power at `N=7`, windage/Stokes drift, drifter sparsity, and control-year count.
- `REFEREE_R1.md` — Independent blind `CLEAN_ROOM` referee audit (`VERDICT: ACCEPT`, bit-for-bit fresh-clone reproducibility verified).
- `STATUS.md` — Summary of pre-unblinding calibration and unblinded results.
- `LAUNCH_FACTS.md` — Canonical verified numbers, SHA-256 checksums, and social embargo notice.
- `data/sla_dt/manifest.json` — SHA-256 provenance manifest for all 8 NOAA/NESDIS/STAR delayed-time altimetry NetCDF files (`2012–2019`).
- `src/` — Altimetry fetcher (`fetch_altimetry.py`), 7th-arc geometry (`arc_geometry.py`), Model A (`model_a_eddy_altimetry.py`), Model B (`model_b_drifter_looping.py`), Model C (`model_c_bayesian_arrival.py`), pre-unblinding null/injection suite (`run_nulls_and_injections.py`), and unblinding runner (`run_unblind.py`).
- `tests/test_eddy_trap.py` — 7 permanent pytest unit and regression tests (7th-arc geometry, hard 2014 blinding guards, SH geostrophic Okubo-Weiss sign, half-maximum gyre-lobe merger regression, near-inertial oscillation rejection, Model C convolution/Bayes Factor consistency, published Réunion day-508 table).
- `results/` — Committed JSON outputs (`pre_unblind_nulls.json`, `unblind_results.json`).

---

## Quick Reproduction

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy netCDF4 xarray requests pytest

# 1. Run permanent unit & regression suite (7/7 pass without network or raw data)
pytest -v

# 2. (Optional) Re-fetch public NOAA/NESDIS/STAR delayed-time altimetry (2012-2019)
python -m src.fetch_altimetry

# 3. (Optional, requires raw NetCDF/NPZ inputs in data/) Re-run blind calibration & unblinding
python -m src.run_nulls_and_injections
python -m src.run_unblind --unblind
```

## Citation

If you use this code, data provenance, or analysis, please cite:

> Pinho, R. (2026). *Pre-Registered Test of 2014 Southern Indian Ocean Mesoscale Eddy Trapping Along the MH370 7th Arc (Altimetry, SODA, NOAA GDP Drifters, and Bayesian WIO Arrival Spread)* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25165245 (Concept DOI: `10.5281/zenodo.25165244`)

See [`CITATION.cff`](CITATION.cff) for machine-readable citation metadata.

## License

Released under **Creative Commons Attribution 4.0 International (CC BY 4.0)** — see [`LICENSE`](LICENSE).

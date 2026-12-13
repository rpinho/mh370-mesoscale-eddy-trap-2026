# STATUS.md — Lead #44 (`mh370_mesoscale_eddy_trap`)

**Last updated (UTC):** 2026-12-13T19:39:00Z  
**Status:** **COMPLETE — HONEST NULL (with documented northern 7th-arc anticyclonic eddy `ID=6`)**  
**Social Embargo:** STRICTLY PRIVATE (MH370 — zero social posts, zero outreach).  
**Freeze Commit:** `273c46ff028f63c5945697d44b26c68675a99d19` (`FREEZE.md` committed strictly before unblinding).  
**Compute Environment:** Executed on CPython 3.12.13.

---

## Pre-Unblinding Validation (Strictly Blind to 2014)
- **Pytest Regression Suite:** `7 passed in 5.99s` (`tests/test_eddy_trap.py`) — caught & permanently fixed 3 bugs before unblinding (7th-arc discretization error, Brownian+inertial false-looper contamination in Model B, and single-contour gyre-lobe merging in Model A).
- **4,500 Pre-Unblinding Null & Injection Trials (`results/pre_unblind_nulls.json`, 174.7 s):**
  - **Model A (1,500 trials + 30 paired RK4):** Synthetic geostrophic eddy recovery `70.6%`, polarity accuracy `95.5%`; paired RK4 injections `96.7%` positive retention boost (median `+29.5 d`); 1,000 scrambled-year spatial nulls: `p95 max_sla = 0.407 m`, `p95 max_ow_occ = 0.684`.
  - **Model B (1,500 trials):** Synthetic trapped vs untrapped (with 22 h inertial noise): `TPR = 0.946`, `FPR = 0.000` (median residence `86.6 d` vs `22.0 d`); 500 bootstrap nulls on 559 real control GDP drifters (19 years, 2005–2013 & 2015–2024): `looper_frac p50 = 0.478 (p95 = 0.652)`, `median_res p50 = 37.3 d (p95 = 57.3 d)`.
  - **Model C (1,500 trials):** Historical non-2014 WIO GDP transit kernels ($N = 152$, KS $p \in [0.512, 0.888]$); 1,000 untrapped nulls ($N=7$): `FPR(ln BF > 1) = 0.018`, `FPR(ln BF > 2) = 0.000`; 500 trapped injections ($N=7$): median `ln BF_10 = +0.277` (vs `-0.245` null), power at `ln BF > 2` = `0.01` (low power disclosed prior to unblinding).

---

## Unblinded Headline Results (`results/unblind_results.json`)

| Model | Primary Metric (2014 / Real MH370) | Control / Null Baseline | Test Statistic / $p$-value | Pre-Registered Gate (`FREEZE.md`) |
|---|---|---|---|---|
| **Model A** (NOAA DT SLA + RK4) | `T_A4` max eddy amp = **`0.463 m`** (`ID=6`, anticyclonic, 150 d, `-27.02°S, 100.57°E`, 6 km from arc) | 7-yr ctrl med `0.282 m`; spatial null `p95 = 0.407 m` | `p_emp = 0.125` (rank #1/8) | Amplitude passes, **BUT** retention fails: `T_A5 = 0.808` (`p=0.250`), `T_A6 = 59.0 d` vs ctrl `82.0 d` (`p=1.000`) |
| **Model A Cross-Check** (SODA 2014) | Peak Mar–Jun 2014 OW eddy fraction = **`0.917` at `-27.0°S`** | Independent hydrodynamic reanalysis | Confirms `ID=6` at `27°S` | Confirms northern eddy, not southern trapping |
| **Model B** (NOAA GDP Drifters) | `n = 16` (`9` loopers, `56.2%`), med res = **`43.0 d`**; undrogued med res = **`32.3 d`**; within 150 km of arc: `1/6` loopers (`16.7%`) | 19-yr ctrl (`n = 559`): `49.2%` loopers, med res = `37.2 d` | Fisher `p = 0.3812`, MW `p = 0.7177` | **FAIL (NULL)** |
| **Model C** (Bayesian WIO Arrival) | Primary $N=7$: **`ln_BF_10 = +0.515`** (`ln_BF_20 = +0.801`); Secondary $N=9$: `ln_BF_10 = +0.853` | Pre-registered threshold `ln_BF_10 > 2.0` | Posterior favors `35S–40S` (`74.2%–81.6%`), NOT `25S–30S` (`6%–10%`) | **FAIL (INCONCLUSIVE / NULL)** |

---

## Verdict
**NULL on anomalous global 7th-arc mesoscale eddy trapping explaining the 2015–2016 WIO arrival spread (0/3 models fully pass pre-registered criteria; required $\ge 2/3$).**  
A real, unusually strong long-lived anticyclonic eddy (`ID=6`, `0.463 m` peak SLA, `150+ d` lifetime, `R = 175 km`) did intersect the northern 7th arc at `27.0°S, 100.6°E` (`6 km` from the arc on 15 March 2014, independently confirmed by SODA 2014), but it lies far north of the `35°S–40°S` band favored by WIO arrival times (`74–82%` posterior), and both full-arc Lagrangian retention (`59.0 d` vs `82.0 d` control) and 2014 real GDP drifters (`Fisher p = 0.3812`, `MW p = 0.7177`) show no anomalous trapping relative to typical SIO seasons.

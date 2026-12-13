# LAUNCH_FACTS.md — MH370 7th-Arc Mesoscale Eddy Trapping Audit (2026)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

## Publication & Provenance
- **Repository:** https://github.com/rpinho/mh370-mesoscale-eddy-trap-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25165245 (Concept DOI: `10.5281/zenodo.25165244`; Record: https://zenodo.org/records/25165245)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis, code, and independent blind `CLEAN_ROOM` refereeing (R1) were performed by AI agents; all headline numbers were reproduced bit-for-bit from a fresh clone (`7/7` pytest passed). Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R1 **`VERDICT: ACCEPT`** (`7/7` pytest passed; fresh-clone bit-for-bit reproducibility verified — see `REFEREE_R1.md`).
- **License:** CC-BY-4.0 (`LICENSE`).
- **Pre-Registration Commit:** `FREEZE.md` committed strictly prior to unblinding (`273c46ff`, verified unaltered); R1 audited commit `8963f293` (Lead #44).
- **Canonical Determinism SHA-256:**
  - `results/pre_unblind_nulls.json`: `c068293a27e3e73cbe6b6f9b5a73e8183e236150aba077d8f214ec9c659d4de7`
  - `results/unblind_results.json`: `dd02cfdb72ca1a0de6033068ef4995b120b200a0b84da89311e7e07f328b3b16`
  - `data/sla_dt/manifest.json`: `f31a810242ed466c2dc31d8b92ce83680eeca4c221a8128d89bdf701f78875b9`

## Verified R1 Headline Numbers

### Overall Verdict: **HONEST NULL**
- **Pre-registered decision rule (`FREEZE.md`):** Required convergent positive support across `>= 2/3` independent models. Neither full-arc Lagrangian retention (Model A), real 2014 NOAA GDP drifters (Model B), nor Bayesian Western Indian Ocean (WIO) arrival-time spread (Model C) supports anomalous 2014 7th-arc mesoscale eddy trapping (`1/3` literal OR-gate via peak eddy amplitude `T_A4`, `< 2/3` required; `0/3` on retention/drifter/arrival metrics).

### 1. Public Data Inputs & Pre-Unblinding Calibration
- **NOAA/NESDIS/STAR Delayed-Time Altimetry (`noaa_sla_dt`):** `0.25°`, 2-day cadence, Feb 15 – Jul 15 across `2012–2019` (7 control years vs 2014 target).
- **SODA 2014 Surface Currents (`soda_surface_2014_2015.nc`):** Independent hydrodynamic reanalysis cross-check for March–June 2014.
- **Real NOAA GDP Drifters (`gdp_tracks_io_2005_2024.npz`):** `1.11M` observations spanning `2005–2024` (19 control years, `n = 559` vs `n = 16` in 2014; `N = 152` non-2014 WIO-reaching drifters for Model C transit kernels, KS `p in [0.512, 0.888]`).
- **4,500 Blind Pre-Unblinding Null & Injection Trials (`results/pre_unblind_nulls.json`):** 1,500 trials per model (plus 30 paired RK4 injections in Model A), strictly blind to 2014.

### 2. Model A — Documented Northern Eddy `ID=6` vs Full-Arc Retention Null
- **Named Eddy `ID=6` (Real, Documented Feature):** Long-lived anticyclonic Leeuwin Current eddy at **`-27.02°S, 100.57°E`**, peak SLA **`0.463 m`** (`0.4632 m`, rank **#1/8 yr**, `p_emp = 0.125`, > spatial-null `p95 = 0.407 m`), **`150 d`** lifetime, **`R = 175 km`**, passing **`6 km`** (`5.51 km`) from the northern 7th arc on Day +7 (15 March 2014). Independently confirmed by SODA 2014 (`0.917` Okubo-Weiss eddy fraction at `-27.0°S`).
- **Full-Arc Lagrangian Retention (NULL):** Fixed-point 150 km median residence `T_A6 = 59.0 d` (`59 d`) was *shorter* than the 7-year control median `82.0 d` (`82 d`, `p = 1.000`).
- **Moving-Core Occupancy (NULL):** `T_A5 = 0.808` ranked **#2/8** (`p = 0.250`, behind 2013's `0.928`).

### 3. Model B — Real NOAA GDP Drifters (NULL)
- **Corridor Looping:** `9/16` (`56.2%`) loopers in 2014 vs `275/559` (`49.2%`) in 19 control years (`Fisher p = 0.3812`).
- **Residence Time:** Median residence `43.0 d` in 2014 vs `37.2 d` in controls (`Mann-Whitney p = 0.7177`).
- **Near-Arc Subset (`<150 km`):** `1/6` (`16.7%`) loopers.
- **Drogue Split:** Undrogued surface drifters had *shorter* median residence (**`32.3 d`**, `32.25 d`) than drogued 15 m drifters (**`47.8 d`**, `47.75 d`), confirming that surface windage/Stokes drift reduces eddy retention.

### 4. Model C — Bayesian WIO Arrival-Time Spread (INCONCLUSIVE / NULL)
- **Primary (`N = 7` dated WIO recoveries):** **`ln BF_10 = +0.515`** (`ln BF_20 = +0.801`; secondary `N = 9`: `ln BF_10 = +0.853`), far below the pre-registered threshold `ln BF_10 > 2.0`.
- **Latitude Posterior Mismatch:** Posterior strongly favors **`35°S–40°S`** (**`74.2%–81.6%`** under `M_1`, `77.7%–83.5%` under `M_0`) rather than `27°S` (`25°S–30°S` receives only `5.7%–10.1%`).

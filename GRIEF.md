# GRIEF.md — Adversarial Referee Audit (Lead #44: `mh370_mesoscale_eddy_trap`)

Acting as the harshest possible physical-oceanography & statistics referee, here is every weakness, potential flaw, and counter-argument against our own findings — and how each is either resolved or transparently disclosed.

---

## Critique 1: "Your Model A found a rank-#1/8, `0.463 m`, 150-day anticyclonic eddy (`ID=6`) sitting 6 km from the 7th arc at `27.0°S, 100.6°E` — why did you call this a NULL instead of a discovery?"
- **Attack:** Could `ID=6` be a real eddy trap at `27°S` that your global `25°S–40°S` summary diluted?
- **Audit & Verdict:**
  1. **Pre-registered criteria (`FREEZE.md`)** required convergent evidence across $\ge 2$ of 3 independent models. Even within Model A alone, `ID=6` failed to produce anomalous Lagrangian 150 km retention (`T_A6 = 59.0 d` at `36°S` vs control median `82.0 d`, `p = 1.000`; `T_A5 = 0.808` at `26°S`, `p = 0.250`).
  2. **Spatial mismatch with Model C:** If MH370 crashed at `27°S` (inside `ID=6`), Model C's posterior probability for `25°S–30°S` is only `10.1%` (under $M_1$) and `5.7%` (under $M_0$), vs `74.2%–77.7%` for `35°S–40°S`. Even fixing the latitude to `25°S–30°S`, `ln_BF_10 = +1.087` (still below decisive `> 2.0`).
  3. **SIO climatology:** In `noaa_sla_dt`, *every single control year* (2012, 2013, 2015–2019) had `3–8` long-lived ($\ge 30\text{ d}$) eddies intersecting the 7th arc with lifetimes up to `148–150 d` (e.g., 2017 had `0.435 m` amp, 2013 had `0.928` OW eddy-core occupancy!). A `0.463 m` eddy at `27°S` is large (rank #1 of 8 years), not unprecedented in SIO mesoscale variability (`p = 0.125` is the floor for $N=8$).
  4. **Disclosure:** We explicitly report `ID=6` (`-27.02°S, 100.57°E`, anticyclonic, `0.463 m`, `R = 175 km`, confirmed by SODA 2014 `0.917` OW fraction at `27°S`) as a real documented oceanographic feature of March–June 2014, while strictly upholding our pre-registered NULL verdict on the anomalous-trapping hypothesis.

## Critique 2: "Model C had only 16% power at $N=7$ — isn't your Model C null an absence of evidence rather than evidence of absence?"
- **Attack:** With `inj_n7_power_gt_1 = 0.16` and `inj_n7_power_gt_2 = 0.01`, Model C could almost never reach `ln_BF_10 > 2.0` even if a real 120–180 day eddy trap existed!
- **Audit & Verdict:** **100% VALID CRITIQUE — FULLY DISCLOSED.** That is *precisely* why we ran 1,500 pre-unblinding synthetic power/null trials! The physical reason for low power is fundamental, not a coding artifact:
  - Real non-2014 WIO drifters from `25°S–40°S` already have a huge intrinsic transit-time spread (`IQR = 149–378 days`), AND unknown beaching-discovery lag (`15–120 days`) is partially degenerate with a 60–150 day eddy trap.
  - Therefore, **no Bayesian arrival-time model on $N = 7$ WIO discovery dates alone can decisively prove or rule out a 60–150 day mesoscale eddy trap**, especially given the post-July-2015 beachcomber search-effort surge (Assumption A5).

## Critique 3: "Model A only used geostrophic currents (`currents_U, currents_V`) without windage/Stokes drift (`ascat_wind_2014_2016.nc`)."
- **Attack:** High-freeboard debris (like the flaperon) feels ~1–2% windage + Stokes drift. Wouldn't adding windage change retention?
- **Audit & Verdict:** Adding windage/Stokes drift *reduces* eddy trapping (by blowing floating objects across closed geostrophic streamlines), as directly confirmed in Model B: 2014 **undrogued** surface drifters had *shorter* median residence (`32.25 d`) than **drogued** 15 m drifters (`47.75 d`). Thus omitting windage in Model A is *conservative* (biases toward MORE geostrophic trapping, yet Model A still found lower-than-control retention in 2014!).

## Critique 4: "Model B only had $n = 16$ drifters in the 2014 corridor (`n = 6` within 150 km of the 7th arc)."
- **Attack:** Sparse real drifter coverage in 2014 could miss a localized eddy trap if no GDP drifter happened to enter the specific eddy at the crash site.
- **Audit & Verdict:** **VALID.** Real GDP drifters provide an unbiased basin-corridor check (`Fisher p = 0.3812`, `MW p = 0.7177`, 56.2% vs 49.2% loopers), showing that 2014 was not a basin-wide high-trapping year, though $n=6$ within `150 km` of the 7th arc cannot rule out a localized single-eddy trap at an unsampled latitude. Model A's dense `1,024`-particle RK4 grid covers every `1°` latitude bin continuously (`25°S–40°S`) to close that spatial-sampling gap.

## Critique 5: "Model A's `noaa_sla_dt` only has 7 control years (2012–2013, 2015–2019), limiting the minimum empirical $p$-value to `1/8 = 0.125`."
- **Attack:** Seven control years is a small annual sample.
- **Audit & Verdict:** **VALID.** We mitigated this in two ways: (1) adding 1,000 scrambled-year & spatially-shifted nulls in Model A (`p95 max_sla = 0.407 m`, `p95 max_ow_occ = 0.684`), and (2) using 19 control years (`2005–2013, 2015–2024`, $N = 559$ drifters) in Model B. Extending Model A to a 25-year DUACS/CMEMS altimetry record (1993–2019) would refine the exact tail percentile of `ID=6` (`0.463 m`), but would not change the negative Lagrangian retention (`T_A6 = 59.0 d` vs `82.0 d`) or Model B/C nulls.

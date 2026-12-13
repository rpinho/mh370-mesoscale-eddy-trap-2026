# ASSUMPTIONS.md — Lead #44 (`mh370_mesoscale_eddy_trap`)

Every implicit physical, statistical, and observational assumption in Models A, B, and C is enumerated below, along with its mathematical/numerical proof or concrete counterexample.

---

## A1. Geostrophic Surface Velocity Approximation (Model A)
- **Assumption:** In `noaa_sla_dt`, mesoscale eddy trapping of floating debris is dominated by geostrophic velocities `(currents_U, currents_V)` derived from Sea Surface Height Anomalies (SLA), plus small subgrid eddy diffusivity $K_h = 20\text{ m}^2/\text{s}$.
- **Limitation / Counterexample:** Surface-floating debris (e.g., the Réunion flaperon, with ~1–2% windage/Stokes drift) also experiences Ekman surface drift and Stokes drift from Southern Ocean westerlies/trade winds. A strong sustained wind event ($15\text{ m/s}$ for 10 days $\Rightarrow 0.2\text{ m/s}$ Stokes+windage $\Rightarrow 170\text{ km}$ displacement) can blow high-freeboard debris *out* of a coherent geostrophic eddy core even when a passive geostrophic tracer remains trapped. Conversely, low-freeboard/submerged debris (like a drogued drifter at 15 m) stays locked to geostrophic eddies longer.
- **Mitigation:** Model B explicitly splits real NOAA GDP drifters into **undrogued** (surface-floating, closer to flaperon/debris windage) vs **drogued** (15 m depth) cohorts, and we cross-check Model A against SODA 2014 total surface currents (`soda_surface_2014_2015.nc`, which includes wind-driven Ekman flow).

## A2. Southern Hemisphere Polarity & Okubo-Weiss Rotation Criterion (Model A)
- **Assumption:** In the Southern Hemisphere ($f = 2\Omega \sin\phi < 0$), geostrophic balance $u_g = -(g/f)\partial\eta/\partial y$, $v_g = +(g/f)\partial\eta/\partial x$ implies that a positive SLA core ($\eta > 0$) rotates **counter-clockwise** ($\omega = \partial v/\partial x - \partial u/\partial y > 0$, anticyclonic) and has Okubo-Weiss $W = s_n^2 + s_s^2 - \omega^2 < 0$ at its core.
- **Proof:** For a circular Gaussian eddy $\eta(r) = A \exp(-r^2 / 2R^2)$ with $A > 0$, $v_\theta = (g/f)\partial\eta/\partial r = -(gA / (f R^2)) r \exp(-r^2/2R^2)$. Since $f < 0$, $v_\theta > 0$ (CCW), and at $r = 0$, $s_n = s_s = 0$ while $\omega = 2 v_\theta / r = -2gA / (fR^2) > 0$, hence $W(0) = -\omega^2 < 0$. Verified numerically in `tests/test_eddy_trap.py::test_model_a_synthetic_geostrophic_eddy_physics_and_recovery`.

## A3. 0.25° Grid & 2-Day Temporal Cadence Resolution (Model A)
- **Assumption:** A `0.25°` ($\sim 23\text{–}25\text{ km}$ at $33^\circ\text{S}$) spatial grid and 2-day temporal cadence resolve long-lived mesoscale eddies capable of trapping debris for $\ge 30$ days.
- **Proof:** At $25^\circ\text{S}–40^\circ\text{S}$, the first baroclinic Rossby radius of deformation is $R_d \approx 30\text{–}50\text{ km}$, and coherent mesoscale eddies in the Southern Indian Ocean have typical radii $R \approx 60\text{–}140\text{ km}$ ($2.5\text{–}6$ grid cells radius) and westward propagation speeds $c_R \approx 2\text{–}6\text{ km/day}$ ($4\text{–}12\text{ km}$ per 2-day frame, far below our `50 km` tracking search radius).
- **Counterexample:** Sub-mesoscale filaments/eddies ($R < 25\text{ km}$, lifetimes 2–7 days) are unresolved by 0.25° altimetry; however, sub-mesoscale features cannot sustain multi-month (30–180 day) debris trapping.

## A4. Near-Inertial Oscillation Contamination in Drifter Looping (Model B)
- **Assumption:** Unfiltered 6-hourly GDP drifter trajectories contain strong near-inertial oscillations (period $T_i = 12\text{ h} / |\sin\phi| = 18.6\text{–}28.3\text{ h}$ across $25^\circ\text{S}–40^\circ\text{S}$) that produce rapid apparent heading rotations without true mesoscale eddy trapping.
- **Proof & Mitigation:** Applying a 2.25-day (`9`-sample) low-pass filter attenuates periods $\le 28\text{ h}$ by $>90\%$ while preserving mesoscale orbital periods ($T_{\text{meso}} \approx 8\text{–}25\text{ days}$). Verified numerically on 500 synthetic untrapped drifters injected with 22-hour inertial circles (`tests/test_eddy_trap.py::test_model_b_rejects_inertial_oscillations_and_recovers_mesoscale_loopers` and `results/pre_unblind_nulls.json`).

## A5. Independence of Debris Recovery Times & Beaching-Discovery Lag (Model C)
- **Assumption:** Observed WIO debris discovery dates $T_{\text{obs}, i}$ are modeled as conditionally independent draws from $T_{\text{transit}}(\phi) + \Delta\tau_{\text{trap}} + \delta_{\text{beach}}$ given release latitude band $\phi$ and trapping parameters $(f_{\text{trap}}, \tau_{\text{trap}})$.
- **Counterexample (Observation Bias & Coupled Beaching):**
  1. **Discovery-effort surge after July 2015:** Before the Réunion flaperon discovery on 29 July 2015 (day 508), beachcombers in Mozambique, Madagascar, Mauritius, and Tanzania were not actively looking for MH370 debris. Afterward, targeted searches (e.g., Blaine Gibson's 2016 beach campaigns) increased detection probability in late 2015–mid 2016, which can artificially create an apparent "late arrival cluster" or bimodal spread even without an eddy trap!
  2. **Correlated trajectories:** Two debris items trapped in the *same* eddy escape with correlated timing rather than independent draws from $\text{Exp}(\tau_{\text{trap}})$, which makes $N_{\text{eff}} < N = 7$ and can overstate Bayes Factor magnitudes if not audited.
- **Mitigation:** Both caveats are explicitly audited in `GRIEF.md` and evaluated via sensitivity runs (primary $N=7$ vs secondary $N=9$, fixed-latitude band Bayes Factors, and explicit power/FPR calibration at $N=7$).

## A6. Historical Non-2014 GDP Transit Kernel Representativeness (Model C)
- **Assumption:** Real NOAA GDP drifters (2005–2024, strictly excluding 2014) that cross `25°S–40°S, 85°E–108°E` and reach WIO (`lon <= 60°E`) follow a Log-Normal transit-time distribution per latitude band (`25S–30S`, `30S–35S`, `35S–40S`).
- **Verification:** Checked directly via Kolmogorov-Smirnov goodness-of-fit tests (`ks_p`) on every band in `results/pre_unblind_nulls.json`. Furthermore, real GDP drifters *already* experience average background mesoscale eddies in typical years — so Model C's $\tau_{\text{trap}} > 0$ specifically tests for *excess* eddy trapping above typical SIO eddy diffusivity!

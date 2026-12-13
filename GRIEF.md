# GRIEF.md — Harsh Referee Audit & Self-Attack

This document attacks our own null result as the harshest possible referee would, testing every potential loophole, blind spot, and sensitivity limit.

---

## Critique 1: "Your Gaia DR3 30 pc catalog is contaminated by spurious crowded-plane parallaxes, inflating your null rate!"
- **Status**: **CONFIRMED & QUANTIFIED** (see `ASSUMPTIONS.md` A2).
- **Evidence**: Raw `parallax >= 33.3333 & parallax_over_error >= 5` (`N = 9,374`) has a `+51.5%` density excess at $|b| < 5^\circ$ (`0.317` vs `0.209 deg^-2`), driven by `993` faint `G >= 18` sources with a `15.8×` Galactic-plane crowding spike. Indeed, 4 of our 8 unblinded Tier 1 matches have `G = 19.2–20.5`, and one (`Gaia 4043315786362194176`) is confirmed by SIMBAD as `OGLE BLG-LPV-151300`, a ~8 kpc Galactic Bulge giant with a spurious Gaia parallax!
- **Does this hide a real signal?**: **NO.** Removing all `G >= 18` stars leaves `4` Tier 1 matches (all with `Flags != 0`, 3 vetoed by SIMBAD confounders or `ruwe = 2.74`, and 1 on the 98% outer rim with `Flags = 8193`) and `1` Tier 2 match (`4FGL J0859.2-4729`, `r95 = 0.98`, `32` X-ray confounders in RCW 38). Clean `Flags == 0` surviving candidates remain **0**.

## Critique 2: "Gaia DR3 saturates and omits the brightest nearby stars ($G < 3$) — what if Sirius, Alpha Centauri, Procyon, or Vega is a Fermi pion-bump source?"
- **Status**: **TESTED & RULED OUT.**
- **Evidence**: We explicitly cross-matched the `14` brightest stars within 30 pc missing/saturated in Gaia DR3 (`Sirius`, `Alpha Cen`, `Arcturus`, `Vega`, `Capella`, `Procyon`, `Altair`, `Fomalhaut`, `Pollux`, `Castor`, `Aldebaran`, `Regulus`, `Beta Car`, `Epsilon Eri`) against all `2,407` point-localized unassociated 4FGL-DR4 sources using exact 95% error ellipses: **0 matches**.

## Critique 3: "You excluded 16 unassociated 4FGL-DR4 sources with `NaN` error ellipses — could a nearby extended antimatter halo be hiding there?"
- **Status**: **DISCLOSED LIMITATION.**
- **Evidence**: `16` of `2,423` unassociated 4FGL-DR4 sources (`0.66%`) lack point-source `Conf_95_SemiMajor`/`Conf_95_SemiMinor` (extended templates or unlocalized diffuse excesses). Because a stellar-system technosignature at $d = 1\text{–}30\text{ pc}$ subtends $< 1''$ (unresolved by Fermi-LAT's $\sim 0.1^\circ\text{–}1^\circ$ PSF), excluding extended templates is physically motivated; however, a hypothetical parsec-scale antimatter halo around a nearby star would be missed by point-source elliptical matching.

## Critique 4: "What if an antimatter propulsion engine is *intermittent/pulsed* (high `Variability_Index`)? Your `Variability_Index < 27.69` cut would reject it!"
- **Status**: **DISCLOSED SENSITIVITY BOUND.**
- **Evidence**: Our frozen Model A targets **steady** pion-bump emission (`Variability_Index < 27.69`, matching W 44 = `9.10` and IC 443 = `16.11`). Even when we remove ALL spectral and variability cuts (`all_unassoc_matches`, all `2,407` unassociated sources regardless of `Variability_Index`), we observe **`28`** total matches vs **`29.74 ± 6.12`** expected by chance (`p = 0.650`) — no population excess even for variable unassociated sources! Still, an individual strongly variable pion-bump flare near a 30 pc star would not appear in our Tier 1/2 table; our upper limit strictly constrains **steady** 14-year Fermi-detectable pion-bump sources.

## Critique 5: "Your SIMBAD veto initially had two bugs (Strasbourg 404 and self-vetoing on 4FGL's own `[gam]` entry) — did fixing them change any frozen threshold?"
- **Status**: **FIXED, REGRESSION-TESTED, AND DISCLOSED.**
- **Evidence**: Both bugs were in Model C's external query implementation (`src/model_veto.py`), NOT in any frozen Model A/B threshold or selection cut. Switching to the official CfA Harvard SIMBAD TAP mirror (`simbad.cfa.harvard.edu`) and removing `"gam"` from `CONFOUNDER_OTYPES` restored clean multi-wavelength vetting (with permanent regression tests in `tests/test_pipeline.py`). Observed counts (`28` all, `8` Tier 1, `2` Tier 2, `0` clean, `0` surviving) are unchanged.

## Critique 6: "What physical upper limit does a null result actually place (with matched numerator, efficiency, denominator, and flux sensitivity)?"
- **Internally Consistent 95% CL Upper Limit (Computed in `src/upper_limit.py`, locked by `tests/test_pipeline.py`)**:
  - **Primary bound (from `tier2_clean_matches == 0` — requires NO SIMBAD veto and NO `ruwe` cut)**:
    - Denominator: `N = 8,119` clean isotropic Gaia DR3 stars within 30 pc (`G < 17`, `parallax_over_error >= 10`).
    - Combined efficiency: `eff_inj_tier2 (0.9200)` $\times$ sky-weighted isotropic `Flags == 0` survival (`0.76902`, from `42/138 = 30.43%` at $|b| < 10^\circ$ weighted by $\sin 10^\circ = 0.17365$ plus `39/45 = 86.67%` at $|b| \ge 10^\circ$ weighted by $1 - \sin 10^\circ = 0.82635$) = **`0.70750`**.
    - One-sided 95% CL Poisson bound: $N_{\text{true}} < -\ln(0.05) / 0.70750 = 4.234$ sources, yielding:
      $$f_{<30\text{ pc}} < 5.22 \times 10^{-4} \quad (95\%\text{ CL, primary `tier2_clean == 0` bound})$$
  - **Post-`ruwe` sensitivity bound (Model-C eligible denominator)**:
    - Among the `8,119` clean stars, `1,147` (`14.1%`) have `ruwe >= 2.0` (mostly unresolved nearby binaries) and are vetoed by Model C, leaving `N = 6,972` stars. Applying `eff = 0.70750` yields $f_{<30\text{ pc}} < 6.07 \times 10^{-4}$ (95% CL, prior to any additional SIMBAD chance-confounder veto loss).
  - **Actual Tier 2 Flux & Luminosity Sensitivity (plus injection regime disclosure)**:
    - Clean unassociated Tier 2 sources (`N = 81`) have measured `Energy_Flux100` median = **`5.00e-12 erg cm^-2 s^-1`** (`p10 = 2.37e-12`, `p90 = 1.42e-11`, 2.5× brighter than the general high-latitude 4FGL detection median `1.75e-12`).
    - At 30 pc, `5.00e-12 erg cm^-2 s^-1` corresponds to isotropic gamma-ray luminosity **$L_\gamma \gtrsim 5.39 \times 10^{29}\text{ erg s}^{-1}$** ($\sim 5.4 \times 10^{22}\text{ W}$, or $\sim 6 \times 10^5\text{ kg s}^{-1}$ of $p\bar{p}$ annihilation), and **$L_\gamma \gtrsim 5.39 \times 10^{27}\text{ erg s}^{-1}$** at 3 pc.
    - **Injection regime disclosure**: Synthetic injections draw `LP_SigCurv ~ U(4.2, 18.0)` strictly above the Tier 2 cut (`4.0`), so `eff_inj_tier2 = 0.920` applies to bright, well-curved sources above the Tier 2 curvature threshold rather than near-threshold `LP_SigCurv ~ 4.0` sources.

## Critique 7: "W 44 and IC 443 templates are taken from 4FGL-DR4 itself — isn't `best_pion_corr = 1.000` circular?"
- **Status**: **DISCLOSED & NON-CIRCULAR LEAVE-ONE-OUT VERIFIED (R1 M1).**
- **Evidence**: Hardcoding `W44_NUFNU` and `IC443_NUFNU` from 4FGL-DR4 makes their self-correlations `1.000` by construction. However:
  1. Both W 44 and IC 443 pass all non-template Tier 1 & Tier 2 cuts (`LP_SigCurv`, `LP_beta`, `E_peak`, `Variability_Index`, `has_bump_shape`) independently of `best_pion_corr`.
  2. Evaluated strictly **leave-one-out** (`src/upper_limit.py`), W 44 achieves `corr = 0.9651` against IC 443 (`0.8471` against `p-pbar`), and IC 443 achieves `corr = 0.9605` against W 44 (`0.7777` against `p-pbar`) — both easily exceed the Tier 2 threshold (`0.75`) without self-correlation.

## Critique 8: "Your 500-trial solid-body `GLON` null holds equatorial `PA` fixed under Galactic longitude rotation!"
- **Status**: **DISCLOSED (R1 M4).**
- **Evidence**: Rotating `(l, b) -> (l + Δl, b)` in `src/run_preunblind_controls.py` while keeping `scr_pa = pa` neglects the change in Galactic-to-equatorial parallactic angle. Because unassociated 4FGL ellipses have modest eccentricity and our primary 2,000-trial independent-`GLON` null randomizes `PA ~ U(0, 180)` (`29.74 ± 6.12` all, `8.91 ± 3.31` Tier 1, `1.62 ± 1.39` Tier 2), agreeing closely with the solid-body null (`28.97 ± 6.77`, `8.56 ± 3.45`, `1.61 ± 1.42`), the impact on null rates is negligible.

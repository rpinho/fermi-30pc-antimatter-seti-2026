# STATUS.md — Blind Fermi-LAT 4FGL-DR4 <-> Gaia DR3 30 pc Search

**Last Updated (UTC):** 2026-12-13T17:49:00Z  
**Status:** **COMPLETE (R1 REVISIONS APPLIED) — CLEAN NULL RESULT (0 surviving candidates)**  
**Pre-Unblinding Freeze Commit:** `f65920abb18427c00780e3872ae9443a99551054`

## Key Exact Metrics

- **Catalogs**:
  - Fermi-LAT 4FGL-DR4 (`gll_psc_v35.fit`): `7,195` total; `2,423` unassociated (`CLASS1 == ""` and `ASSOC1 == ""`); `2,407` point-localized (finite 95% ellipses); `16` NaN-ellipse extended/unlocalized.
  - Gaia DR3 ($d \le 30\text{ pc}$, `parallax >= 33.3333 mas`, `parallax_over_error >= 5`): `9,374` stars (`8,119` clean `G < 17 & poe >= 10`).
- **Positive Controls (Model A)**:
  - **W 44** (`4FGL J1855.9+0121e`): **PASS Tier 1 & Tier 2** (`E_peak = 946.0 MeV`, `LP_SigCurv = 27.54`, `delta_LP_PLEC = +0.72`, leave-one-out `corr = 0.9651` vs IC 443 / `0.8471` vs `p-pbar`).
  - **IC 443** (`4FGL J0617.2+2234e`): **PASS Tier 1 & Tier 2** (`E_peak = 1365.1 MeV`, `LP_SigCurv = 24.62`, `delta_LP_PLEC = +3.77`, leave-one-out `corr = 0.9605` vs W 44 / `0.7777` vs `p-pbar`).
- **Associated Background Calibration (Model A)**:
  - Blazars (`N = 3,933`): Tier 1 FPR = `2.64%` (`104/3933`), Tier 2 FPR = `0.79%` (`31/3933`).
  - Pulsars (`PSR_MSP`, `N = 320`): Tier 1 = `82.50%` (`264/320`), Tier 2 = `55.63%` (`178/320`) — severe spectral degeneracy documented in `ASSUMPTIONS.md`.
- **Pre-Unblinding Nulls & Synthetic Injections (M4, 4 workers)**:
  - `2,000` independent-GLON sky-scrambled nulls: All = `29.74 ± 6.12`, $|b|<10^\circ$ = `15.96 ± 4.41`, $|b|\ge 10^\circ$ = `13.77 ± 4.16`, Tier 1 = `8.91 ± 3.31`, Tier 2 = `1.62 ± 1.39`, Tier 1 Clean = `1.84 ± 1.48`, Tier 2 Clean = `0.454 ± 0.746`.
  - `500` solid-body GLON-shift nulls: All = `28.97 ± 6.77`, Tier 1 = `8.56 ± 3.45`, Tier 2 = `1.61 ± 1.42`.
  - `2,000` synthetic pion-bump nearby-star injections: Pos = `95.65%`, Spec Tier 1 = `99.15%`, Spec Tier 2 = `96.15%`, Combined Tier 1 = `94.90%`, Combined Tier 2 = `92.00%`, median LR = `251.6`.
- **Unblinded Yield (Models A + B + C; empirical 2,000-trial $p_{\text{emp}}$ / Poisson $p_{\text{pois}}$)**:
  - All unassociated matches: **28** vs `29.74 ± 6.12` null (`p_emp = 0.631`, `p_pois = 0.650`) — no excess ($|b| < 10^\circ$: **16** vs `15.96 ± 4.41`, `p_emp = 0.515`; $|b| \ge 10^\circ$: **12** vs `13.77 ± 4.16`, `p_emp = 0.701`).
  - Tier 1 matches: **8** vs `8.91 ± 3.31` (`p_emp = 0.645`, `p_pois = 0.666`), `max_lr = 108.3` (null median `152.7`).
  - Tier 2 matches: **2** vs `1.62 ± 1.39` (`p_emp = 0.461`, `p_pois = 0.480`), `max_lr = 34.4` (null median `43.0`).
  - Tier 1 Clean (`Flags == 0`): **0** vs `1.84 ± 1.48` (`p_emp = 1.000`).
  - Tier 2 Clean (`Flags == 0`): **0** vs `0.454 ± 0.746` (`p_emp = 1.000`).
  - **Surviving candidates after Model C Veto**: **0** (all 8 Tier 1 matches have `|b| <= 5.68°` and `Flags != 0`; 5 vetoed by SIMBAD radio/X-ray/CV confounders, 2 vetoed by Gaia `ruwe > 2.0`, 1 on outer 98% rim with `Flags = 8193`).
  - Bright Gaia-saturated stars ($G < 3$, `N = 14`): **0** matches.
- **95% CL Upper Limits (`src/upper_limit.py`, locked by pytest)**:
  - **Primary (`tier2_clean == 0`, `N = 8,119` clean stars, `eff = 0.920 × 0.7690 = 0.7075`, no SIMBAD/RUWE loss)**: **$f_{<30\text{ pc}} < 5.22 \times 10^{-4}$** at median clean Tier 2 `Energy_Flux100 = 5.00e-12 erg cm^-2 s^-1` ($L_\gamma \gtrsim 5.39 \times 10^{29}\text{ erg s}^{-1}$ at 30 pc; $5.39 \times 10^{27}\text{ erg s}^{-1}$ at 3 pc).
  - **Post-`ruwe` sensitivity (`N = 6,972` clean stars with `ruwe < 2.0`, pre-SIMBAD-chance-veto)**: **$f_{<30\text{ pc}} < 6.07 \times 10^{-4}$**.

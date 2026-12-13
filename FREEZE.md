# FREEZE.md — Pre-Unblinding Analysis Specification

**Date (UTC):** 2026-12-13  
**Lane:** `alien_fermi_nearby_stars` (Blind Clean-Room Technosignature Search)  
**Blinding Status:** **BLINDED** — Real unassociated Fermi-LAT 4FGL-DR4 coordinates have **NEVER** been cross-matched against the Gaia DR3 30 pc star catalog prior to this git commit.

---

## 1. Frozen Public Data Inputs

1. **Fermi-LAT 4FGL-DR4 Catalog**: Official FSSC FITS release `gll_psc_v35.fit` (`LAT_Point_Source_Catalog`, 7,195 total sources).
   - **Target sample**: Strictly unassociated point-localized sources with `CLASS1 == ""` (all 2,423 also have `ASSOC1 == ""`) and finite positive `Conf_95_SemiMajor` and `Conf_95_SemiMinor` (**N = 2,407** point-localized unassociated sources; **16** unassociated sources with `NaN` 95% error ellipses are tracked separately and excluded from point-source elliptical matching).
2. **Gaia DR3 Nearby Stars ($d \le 30$ pc)**: Official ESA Gaia Archive TAP query (`gaiadr3.gaia_source` with `parallax >= 33.3333333 AND parallax_over_error >= 5`), yielding **N = 9,374** stars, propagated from Gaia DR3 epoch J2016.0 to Fermi 4FGL-DR4 mean epoch J2015.5 via exact linear proper motion.
3. **Multi-Wavelength Veto**: Official CDS SIMBAD TAP cone search (`https://simbad.cds.unistra.fr/simbad/sim-tap/sync`) within `1.05 * Conf_95_SemiMajor` of each unblinded Tier 1 candidate.

---

## 2. Three Independent Models (Frozen Parameters)

### Model A — Pion-Bump / Antimatter-Annihilation Spectral-Shape Classifier (`src/model_spectral.py`)
Calibrated exclusively on associated positive controls **W 44** (`4FGL J1855.9+0121e`) and **IC 443** (`4FGL J0617.2+2234e`), plus a theoretical $p\bar{p}$ annihilation-at-rest $\pi^0 \to 2\gamma$ template, against associated blazar (`N=3,933`) and pulsar (`N=320`) populations:
- **Tier 1 (Broad Curved Pion-Regime Steady Source)**:
  - `LP_SigCurv >= 3.0`
  - `LP_beta >= 0.08`
  - `150.0 MeV <= E_peak <= 2500.0 MeV` (catalog `LP_EPeak` with analytic fallback $E_0 \exp((2 - \alpha)/(2\beta))$)
  - `Variability_Index < 27.69` ($\chi^2_{13}$ $p = 0.01$ steady-source gate for 14-year 4FGL-DR4)
- **Tier 2 (Strict Pion-Bump-Like)**:
  - Passes Tier 1 AND `LP_SigCurv >= 4.0`
  - Weighted $\log_{10}(\nu F_\nu)$ 8-band SED correlation `best_pion_corr >= 0.75` against `{W44, IC443, p-pbar}` templates
  - `has_bump_shape == True` (detected $\nu F_\nu$ peak in bands 1–3 [100 MeV–3 GeV] with lower/undetected flux at 50–100 MeV and 10–1000 GeV)
- **Diagnostic (not hard-cut)**: $\Delta\sigma_{\text{LP-PLEC}} = \text{LP\_SigCurv} - \text{PLEC\_SigCurv}$ (positive favors hadronic LogParabola over sharp pulsar PLEC4 cutoff, though $p\bar{p}$ annihilation at rest can also exhibit a sharp cutoff near $m_p \approx 938\text{ MeV}$).

### Model B — Elliptical Positional-Coincidence Likelihood Ratio (`src/model_positional.py`)
- Exact 95% confidence ellipse match: normalized elliptical radius $r_{95} \le 1.0$, using `Conf_95_SemiMajor`, `Conf_95_SemiMinor`, and `Conf_95_PosAng` (East of North) in the local tangent plane.
- Mahalanobis distance $r_M = r_{95} \sqrt{\chi^2_2(0.95)} = r_{95} \sqrt{5.9914645}$.
- Sutherland & Saunders (1992) Likelihood Ratio:
  $$LR = \frac{\frac{1}{2\pi \sigma_a \sigma_b} \exp(-r_M^2 / 2)}{\rho_\star(|b|)}$$
  where $\rho_\star(|b|)$ is the empirical Gaia DR3 30 pc surface density in $|b|$ bins `[0, 5, 10, 20, 40, 90]` deg.

### Model C — Multi-Wavelength Counter-Association Veto (`src/model_veto.py`)
- `VETOED_BAD_ASTROMETRY`: `parallax_over_error < 5` or `ruwe >= 2.0`.
- `VETOED_CONFOUNDER`: Any SIMBAD object inside the 95% Fermi error ellipse with non-stellar gamma-ray confounder `otype` (`AGN`, `QSO`, `BLL`, `BLA`, `Sy*`, `Rad`, `X`, `Psr`, `SNR`, `PWN`, `XB*`, `CV*`, `ClG`, etc.).
- `FLAGGED_DIFFUSE_CONFUSION`: 4FGL-DR4 `Flags != 0` (diffuse-model sensitivity / crowding / localization warning).
- `SURVIVING_CANDIDATE`: Passes astrometry, zero SIMBAD confounders inside 95% ellipse, and `Flags == 0`.

---

## 3. Pre-Unblinding Control & Gate Verification (ALL PASSED)

| Gate | Requirement | Observed Result | Status |
|---|---|---|---|
| Positive Control: **W 44** (`4FGL J1855.9+0121e`) | Pass Tier 1 & Tier 2 | Tier 1 = PASS, Tier 2 = PASS (`E_peak=946 MeV`, `LP_SigCurv=27.54`, `corr=1.000`) | **PASS** |
| Positive Control: **IC 443** (`4FGL J0617.2+2234e`) | Pass Tier 1 & Tier 2 | Tier 1 = PASS, Tier 2 = PASS (`E_peak=1365 MeV`, `LP_SigCurv=24.62`, `corr=1.000`) | **PASS** |
| Blazar Background Rejection (`N=3,933`) | Tier 2 FPR < 2% | Tier 1 FPR = `2.64%` (`104/3933`), Tier 2 FPR = `0.79%` (`31/3933`) | **PASS** |
| Synthetic Injections (`N=2,000`) | Pos recovery ~95%, Combined Tier 2 >= 85% | Pos = `95.65%`, Spec T1 = `99.15%`, Spec T2 = `96.15%`, Combined T1 = `94.90%`, Combined T2 = `92.00%` | **PASS** |
| Independent-GLON Null Swarm (`N=2,000`) | Match analytic chance rate (`30.11` all, `1.83` T2) | All = `29.74 ± 6.12`, Tier 1 = `8.91 ± 3.31`, Tier 2 = `1.62 ± 1.39`, Tier 2 Clean = `0.454 ± 0.746` | **PASS** |
| Solid-Body GLON Null Swarm (`N=500`) | Consistent with independent-GLON nulls | All = `28.97 ± 6.77`, Tier 1 = `8.56 ± 3.45`, Tier 2 = `1.61 ± 1.42`, Tier 2 Clean = `0.444 ± 0.731` | **PASS** |
| Pytest Regression Suite (`tests/test_pipeline.py`) | 100% pass, 0 RuntimeWarnings | 7/7 passed | **PASS** |

---

## 4. Frozen Discovery / Rejection Thresholds for Unblinding

1. **Population-level excess**: Requires observed Tier 2 (or Tier 2 Clean) match count with one-sided null $p < 0.00135$ ($> 3\sigma$, i.e., Tier 2 $\ge 7$ or Tier 2 Clean $\ge 4$ given the 2,000-trial null 99th percentiles of `6` and `3`).
2. **Individual candidate**: Must survive Model A (Tier 2), Model B ($r_{95} \le 1.0$, $LR$ exceeding the 99th percentile of the Tier 2 null `max_lr = 1222.5`), AND Model C (`SURVIVING_CANDIDATE`: `Flags == 0`, clean Gaia astrometry `ruwe < 2.0`, zero SIMBAD radio/X-ray/AGN/pulsar/SNR confounders inside the 95% ellipse).
3. Any excess or surviving candidate that fails any gate is reported transparently as a **null result** or **confounded/flagged candidate**, never overstated.

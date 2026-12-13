# ASSUMPTIONS.md — Implicit Assumptions, Proofs, and Concrete Counterexamples

Every implicit assumption in the `alien_fermi_nearby_stars` pipeline is enumerated below and either **proved** mathematically/numerically or refuted with a **concrete counterexample** from our catalogs.

---

## A1. 95% Error-Ellipse Chance Coincidence Rate at $|b| < 10^\circ$ vs $|b| \ge 10^\circ$

- **Assumption**: Because unassociated Fermi-LAT 4FGL-DR4 sources cluster along the Galactic plane ($|b| < 10^\circ$) and have larger localization ellipses in bright diffuse-emission regions, the chance coincidence rate with 30 pc stars is strongly elevated at $|b| < 10^\circ$ and must be modeled with Galactic-latitude-preserving nulls.
- **Proof (Analytic + 2,000-Trial Monte Carlo)**:
  - Out of `2,407` point-localized unassociated 4FGL-DR4 sources, `1,128` (`46.9%`) lie at $|b| < 10^\circ$ (only `17.4%` of the sky) and `1,279` (`53.1%`) lie at $|b| \ge 10^\circ$ (`82.6%` of the sky).
  - Analytic expectation $\sum_i \pi a_{95,i} b_{95,i} \rho_\star(|b_i|)$:
    - $|b| < 10^\circ$: **`16.36`** expected chance matches
    - $|b| \ge 10^\circ$: **`13.74`** expected chance matches
    - Total: **`30.11`** expected chance matches
  - 2,000 independent-`GLON` sky-scrambled nulls:
    - $|b| < 10^\circ$: **`15.96 ± 4.41`** (54% of all false positives in 17.4% of the sky — **5.4× higher chance-match rate per steradian** than $|b| \ge 10^\circ$!)
    - $|b| \ge 10^\circ$: **`13.77 ± 4.16`**
    - Total: **`29.74 ± 6.12`** (500 solid-body `GLON`-shift nulls: `28.97 ± 6.77`).
  - **Conclusion**: **PROVED**. Ignoring $|b|$ stratification underestimates Galactic-plane false positives by $> 5\times$ per unit solid angle.

---

## A2. Isotropy of the Gaia DR3 30 pc Star Catalog (`parallax >= 33.333 mas, poe >= 5`)

- **Assumption**: A 30 pc sphere is $10\times$ smaller than the Galactic thin-disk scale height ($h_z \approx 300\text{ pc}$), so the Gaia DR3 30 pc sample should be nearly isotropic across Galactic latitude.
- **Concrete Counterexample (DISPROVED for raw `poe >= 5` Gaia DR3!)**:
  - Empirical surface density $\rho_\star(|b|)$ across `N = 9,374` Gaia DR3 sources (`parallax >= 33.3333 mas`, `parallax_over_error >= 5`):
    - $|b| < 5^\circ$: **`0.3171 deg^-2`**
    - $5^\circ \le |b| < 10^\circ$: **`0.2783 deg^-2`**
    - $10^\circ \le |b| < 20^\circ$: **`0.2197 deg^-2`**
    - $20^\circ \le |b| < 40^\circ$: **`0.2120 deg^-2`**
    - $|b| \ge 40^\circ$: **`0.2093 deg^-2`**
  - That is a **+51.5% excess** at $|b| < 5^\circ$!
  - **Root cause proven numerically**:
    - Restricting to `G < 17 & parallax_over_error >= 10` (`N = 8,119`): `[0.1911, 0.1995, 0.1998, 0.1971, 0.1959] deg^-2` — **isotropic to within 2.3%!**
    - Restricting to `G >= 18` (`N = 993`): `[0.1188, 0.0734, 0.0130, 0.0084, 0.0075] deg^-2` — a **15.8× crowded-plane spike** of spurious faint Gaia DR3 parallax solutions!
  - **Mitigation**: Model B uses the exact empirical $\rho_\star(|b|)$ in the Likelihood Ratio, and Model C flags/vets faint high-RUWE / no-color crowded-plane Gaia sources (`G > 19`, `ruwe >= 2.0`).

---

## A3. Pulsar vs Pion-Bump Spectral Degeneracy in 4FGL-DR4

- **Assumption**: A LogParabola / 8-band SED pion-bump classifier calibrated on W 44 and IC 443 can cleanly isolate hadronic/antimatter-annihilation spectra from astrophysical backgrounds.
- **Concrete Counterexample (PARTIALLY REFUTED — Severe Pulsar Degeneracy!)**:
  - Against **Blazars** (`N = 3,933`): Model A cleanly rejects **`97.36%`** at Tier 1 (`104/3933 = 2.64%` FPR) and **`99.21%`** at Tier 2 (`31/3933 = 0.79%` FPR).
  - Against **Pulsars (`PSR` + `MSP`, `N = 320`)**: **`82.50%`** (`264/320`) pass Tier 1 and **`55.63%`** (`178/320`) pass strict Tier 2!
  - Why? Both gamma-ray pulsars and hadronic pion-bump sources are non-variable (`Variability_Index` median `11.8` vs `9.6`), strongly curved (`LP_SigCurv` median `8.36`), and peak in $\nu F_\nu$ around `0.7–1.6 GeV` (`PSR_MSP` `LP_EPeak` IQR `754–1,590 MeV`, overlapping W 44 `946 MeV` and IC 443 `1,365 MeV`).
  - **Partial discriminant**: $\Delta\sigma_{\text{LP-PLEC}} = \text{LP\_SigCurv} - \text{PLEC\_SigCurv}$ is positive for **`93.75%`** (`15/16`) of Tier 1 SNRs (W 44: `+0.72`, IC 443: `+3.77`, SNR median `+0.89`) vs only **`21.59%`** of Tier 1 pulsars (median `-0.20`). However, because $p\bar{p}$ annihilation at rest has a sharp kinematic cutoff at $m_p \approx 938\text{ MeV}$, we do NOT hard-cut on $\Delta\sigma_{\text{LP-PLEC}}$; instead we report it explicitly and recognize that any surviving unassociated Tier 2 candidate would require timing/multi-wavelength follow-up to rule out a radio-quiet pulsar.

---

## A4. Proper-Motion Epoch Offset Between Gaia DR3 (J2016.0) and Fermi 4FGL-DR4

- **Assumption**: Linear proper-motion propagation from Gaia DR3 (J2016.0) to Fermi 4FGL-DR4 mean epoch (J2015.5) is sufficient, and proper motion does not cause true 30 pc stellar counterparts to drift outside 4FGL 95% error ellipses.
- **Proof + Boundary Counterexample**:
  - Across all `9,374` Gaia DR3 30 pc stars: median total PM = `276.7 mas/yr`, p95 = `1,010.4 mas/yr`, p99 = `1,915.6 mas/yr`, max = `10,393.3 mas/yr` (Barnard's Star).
  - Over the `0.5 yr` mean-epoch difference (J2016.0 $\to$ J2015.5): p99 shift = **`0.96"`**, max shift = **`5.20"`**, completely negligible compared to the median unassociated 4FGL $a_{95} = 347.8"$ (min $a_{95} = 64.1"$).
  - **Boundary Counterexample** over the full 14-year 4FGL-DR4 span ($\pm 7\text{ yr}$, 2008.6–2022.6): Barnard's Star moves **`72.75"`**, exceeding the smallest unassociated 4FGL $a_{95}$ (`64.1"`), and **`9` stars** move $> 10\%$ of the median $a_{95}$ (`34.8"`). For any transient/flaring emission localized to a single year of the 14-year mission on one of the ~9 highest-PM stars, epoch propagation to the flare epoch is required.

---

## A5. 2D Gaussian 95% Error Ellipse & Tangent-Plane Geometry

- **Assumption**: 4FGL-DR4 `Conf_95_SemiMajor`/`Conf_95_SemiMinor` follow a 2D Gaussian with $\chi^2_2(0.95) = 5.9914645$, and the local tangent-plane projection is accurate for matching.
- **Proof**:
  - Verified in `tests/test_pipeline.py::test_elliptical_95pct_gaussian_containment` (`10,000` draws yield `95% ± 1%` containment) and in `2,000` full-sky synthetic injections (`95.65%` exact positional recovery).
  - At the maximum unassociated $a_{95} \lesssim 0.5^\circ$, spherical vs tangent-plane error is $\mathcal{O}(\theta^3 / 6) < 10^{-7}\text{ rad}$ ($< 0.02"$).
  - **Caveat**: 16 unassociated 4FGL-DR4 sources have `NaN` error ellipses (extended/unlocalized); they are excluded from point-source elliptical matching and logged explicitly.

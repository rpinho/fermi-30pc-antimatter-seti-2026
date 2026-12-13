# REFEREE_R1.md — Independent Clean-Room Audit

**Target Repo:** `alien_fermi_nearby_stars` (`rpinho/fermi-30pc-antimatter-seti-2026`)  
**Audited Commit:** `16630fc` (Pre-unblinding freeze commit: `f65920a`)  
**Audit Date (UTC):** 2026-12-13  

## VERDICT: REVISE

**Executive Summary:**  
The **core null detection result is independently verified and solid**: all catalog counts, 95% error-ellipse geometry, pre-unblinding freeze discipline, positive controls, null-swarm comparisons (`28` observed vs `29.74 ± 6.12` null, `p = 0.650`; Tier 1 `8` vs `8.91`; Tier 2 `2` vs `1.62`; `0/0` clean `Flags == 0`; `0` surviving after Model C veto), 14-bright-star check (`0` matches), and unit tests (`7/7` passing) reproduce accurately from raw public data.

However, the **headline 95% CL upper limit ($f_{<30\text{ pc}} < 4.0 \times 10^{-4}$ at $L_\gamma \gtrsim 2 \times 10^{29}\text{ erg s}^{-1}$)** suffers from a **FATAL accounting mismatch**: it pairs a **post-Model-C** surviving count (`0`) with a **pre-Model-C** synthetic injection efficiency (`0.920`) and a **pre-`ruwe`-cut** denominator (`8,119` instead of `6,972`), while also omitting `Flags == 0` and SIMBAD chance-veto survival losses and citing a `2.5×` too-optimistic flux threshold for Tier 2 curvature detection. Correcting just `ruwe < 2.0` and sky-weighted `Flags == 0` already loosens the 95% CL bound from `4.0e-4` to `~6.1e-4` (before SIMBAD chance-veto losses). Fixing this upper-limit accounting and the minor reproducibility/hygiene items below will bring the lane cleanly to `ACCEPT`.

---

## Independent Verification Receipts

All checks below were executed directly against `data/gll_psc_v35.fit` and `data/gaia_dr3_30pc.csv` using `python3`:

| Check | Claimed | Independently Verified | Status |
|---|---|---|---|
| `pytest` suite (`tests/test_pipeline.py`) | 7/7 passed, 0 warnings | `7 passed in 0.92s`, 0 warnings | **VERIFIED** |
| Pre-unblinding freeze git history | `f65920a` frozen before unblinding | `git diff f65920a..16630fc` touches only `model_veto.py` (SIMBAD mirror/`gam` fix), `tests/test_pipeline.py`, docs, and `results_unblind.json` | **VERIFIED** |
| 4FGL-DR4 catalog counts | 7,195 total; 2,423 unassoc; 2,407 point-localized; 16 NaN-ellipse | Exact match (`7,195 / 2,423 / 2,407 / 16`) | **VERIFIED** |
| Gaia DR3 30 pc counts & isotropy | 9,374 total; 8,119 clean (`G<17 & poe>=10`); 993 `G>=18` | Exact match; densities `[0.3171, 0.2783, 0.2197, 0.2120, 0.2093]` (all), `[0.1911, 0.1995, 0.1998, 0.1971, 0.1959]` (clean), `[0.1188, 0.0734, 0.0130, 0.0084, 0.0075]` (`G>=18`) | **VERIFIED** |
| Positive controls (W 44, IC 443) | Both pass Tier 1 & Tier 2 (`E_peak=946, 1365 MeV`) | Exact match (see Minor M1 on template circularity) | **VERIFIED** |
| Coordinate & 95% ellipse geometry | Tangent-plane `elliptical_offset`, East-of-North PA | `radec_to_gal` matches Gaia `l, b` to `4.0e-13 deg`; vs exact spherical gnomonic projection across all 28 matches max `|Δr95| = 3.48e-3`, **0 boundary flips** across all 2,407 sources; 0 sources with `a95 < b95` or NaN PA | **VERIFIED** |
| Unblinded counts (`run_unblind.py --no-simbad`) | 28 all (16 low-b, 12 high-b), 8 T1, 2 T2, 0/0 clean, `max_lr` 108.3 / 34.4 | Bit-for-bit identical (`28` unique Fermi sources, `28` unique Gaia stars) | **VERIFIED** |
| Synthetic injections (`n_inj=2000`, `seed=20261213`) | Pos `95.65%`, Spec T1 `99.15%`, T2 `96.15%`, Comb T1 `94.90%`, T2 `92.00%` | Exact match on all 5 recovery rates | **VERIFIED** |
| Bright Gaia-saturated stars (`G < 3`, `N = 14`) | 0 matches (`GRIEF.md` Critique 2) | Independently verified: `0` matches | **VERIFIED** |

---

## FATAL Items (Must Fix Before ACCEPT)

### F1. Invalid 95% CL Upper Limit Accounting: Pre-Veto Efficiency & Denominator Mixed with Post-Veto Count (`GRIEF.md:28-32`, `STATUS.md:31`)
The headline upper limit $f_{<30\text{ pc}} < 4.0 \times 10^{-4}$ is computed as $2.996 / (0.920 \times 8119) = 4.011 \times 10^{-4}$. This understates the true 95% CL upper limit by **$>50\%$** due to three compounding inconsistencies:

1. **Denominator includes `1,147` stars that Model C unconditionally vetoes (`ruwe >= 2.0`)**:
   - `src/model_veto.py:152-156` rejects every match with `ruwe >= 2.0` as `VETOED_BAD_ASTROMETRY`.
   - Direct check on `data/gaia_dr3_30pc.csv`: among the `8,119` clean stars (`G < 17 & parallax_over_error >= 10`), **`1,147` (`14.1%`) have `ruwe >= 2.0`** (mostly nearby unresolved binaries). Only **`6,972`** clean stars are actually eligible to survive Model C. (Across all `9,374` stars, `1,380` have `ruwe >= 2.0`, leaving `7,994`.)
2. **Efficiency (`92.0%`) completely omits Model C survival losses (`Flags == 0` and SIMBAD chance confounders)**:
   - `combined_tier2_recovery_rate = 0.920` (`src/run_preunblind_controls.py:213-231`) measures ONLY Model A (Tier 2) + Model B (`r95 <= 1.0`). Model C is never applied to synthetic injections.
   - In `data/gll_psc_v35.fit`, only **`44.3%`** (`81/183`) of unassociated Tier 2 sources have `Flags == 0` (`30.4%` at $|b| < 10^\circ$, `86.7%` at $|b| \ge 10^\circ$). For an isotropic 30 pc star population (`17.4%` at $|b|<10^\circ$, `82.6%` at $|b|\ge 10^\circ$), the sky-weighted `Flags == 0` survival fraction is `~76.9%`.
   - Worse, Model C vetoes any source whose 95% ellipse happens to contain *any* SIMBAD object in `CONFOUNDER_OTYPES` (`Rad`, `X`, `mm`, `smm`, `AGN`, `QSO`, `HII`, `CV*`, etc.). That chance-veto rate on random sky ellipses is non-zero and unmeasured.
   - Correcting just for `ruwe < 2.0` (`6,972`) and sky-weighted `Flags == 0` (`0.769`) gives $N_{\text{true}} < 2.996 / (0.920 \times 0.769) = 4.23$ and $f_{<30\text{ pc}} < 4.23 / 6972 = 6.1 \times 10^{-4}$ — **before** accounting for SIMBAD chance-veto losses.
   - *Clean fix option*: Either (a) compute the 95% CL upper limit from **`tier2_clean_matches == 0`** (which requires NO SIMBAD veto and NO `ruwe` cut, so `N = 8,119` is valid, while multiplying `0.920` by the measured sky-weighted `Flags == 0` efficiency `~0.769`, yielding $f_{<30\text{ pc}} < 5.2 \times 10^{-4}$), OR (b) measure the empirical SIMBAD chance-veto rate on a random sample of ellipses and use the true Model-C-eligible denominator `6,972`.
3. **Flux sensitivity mismatch (`GRIEF.md:32`) & optimistic injection curvature (`src/run_preunblind_controls.py:181-196`)**:
   - `src/run_preunblind_controls.py:184,189,194` hardcode `lp_sig = rng.uniform(4.2, 18.0)` — strictly above the Tier 2 threshold `4.0` — so `96.15%` spectral recovery applies only to bright, high-curvature sources.
   - `GRIEF.md:32` quotes $F_\gamma \sim 2 \times 10^{-12}\text{ erg cm}^{-2}\text{ s}^{-1}$ ($L_\gamma \gtrsim 2 \times 10^{29}\text{ erg s}^{-1}$ at 30 pc), which is the general high-latitude 4FGL-DR4 detection median (`p50 = 1.75e-12`), NOT the Tier 2 (`LP_SigCurv >= 4.0`) sensitivity. Direct check on `data/gll_psc_v35.fit`: clean Tier 2 unassociated sources have **`Energy_Flux100` median = `5.00e-12 erg cm^-2 s^-1`** (`p10 = 2.37e-12`, `p90 = 1.42e-11`) — **`2.5×` brighter** ($L_\gamma \gtrsim 5.4 \times 10^{29}\text{ erg s}^{-1}$ at 30 pc). State the luminosity bound at the actual Tier 2 flux sensitivity and disclose the `LP_SigCurv >= 4.2` injection regime explicitly.

---

## MINOR Items

### M1. Partial Template Circularity in Positive Controls & Synthetic Injections (`src/model_spectral.py:20-22`, `src/run_preunblind_controls.py:168-175`)
- `W44_NUFNU` and `IC443_NUFNU` are hardcoded from 4FGL-DR4's own `nuFnu_Band` for W 44 and IC 443 (max relative difference `2.49e-4` and `1.94e-4`), so reporting `best_pion_corr = 1.000` on W 44 and IC 443 (`FREEZE.md:52-53`, `STATUS.md:13-14`) is circular by construction. They still pass all non-template cuts (`LP_SigCurv`, `LP_beta`, `E_peak`, `Variability_Index`, `has_bump_shape`), and `15/44` associated SNRs pass Tier 2, so this is non-fatal, but it should be noted explicitly (e.g., evaluate W 44 against `{IC443, PPBAR}` leave-one-out).

### M2. Parametric Poisson p-values vs Empirical Null p-values (`src/run_unblind.py:9, 142-145`)
- `src/run_unblind.py:9` claims `"Computes exact empirical p-values against the pre-unblinding 2,000-trial null swarm"`, but lines `142-145` actually compute parametric `poisson.sf(obs - 1, null_mean)` because the 2,000 raw trial counts are not saved in `results_preunblind.json`.
- The null distributions are mildly overdispersed relative to Poisson (`all_matches`: `std = 6.12` vs $\sqrt{29.74} = 5.45$; `tier1`: `3.31` vs `2.99`; `tier2`: `1.39` vs `1.27`). While this does not affect the null conclusion (`28 < 29.74`, `8 < 8.91`, `2 vs 1.62`), either save/compute true empirical tail p-values from the 2,000 trials or correct the docstring/labels to state Poisson approximation.

### M3. Reproducibility & Packaging Hygiene Gaps
- **No dependency manifest or data-fetch script**: The repo has no `pyproject.toml` / `requirements.txt`, and `data/` is gitignored without a download script documenting the exact FSSC URL and Gaia TAP query needed for a fresh-clone rerun.
- **Uncommitted auxiliary checks**: The 14-bright-star check (`GRIEF.md` Critique 2, `STATUS.md:30`) and the `ASSUMPTIONS.md` A2 Gaia crowding breakdown (`8,119` clean vs `993` `G >= 18`) have no script in `src/` (all numbers were verified independently by this audit, but they should live in a reproducible script).
- **Docstring vs code guard (`src/run_unblind.py:4, 39-41`)**: Docstring claims `run_unblind.py` refuses to run unless `--unblind-confirmed` is passed **AND `FREEZE.md` exists**, but the code only checks `--unblind-confirmed`.
- **Bare `pytest` hygiene**: `pytest` passes `7/7` once invoked from a Python environment containing `numpy`, `scipy`, `requests`, and `pytest` (`tests/test_pipeline.py` properly inserts `src/` on `sys.path`). Adding `pyproject.toml` will make fresh-clone test invocation self-contained.

### M4. Fixed Equatorial PA Under Solid-Body GLON Shift (`src/run_preunblind_controls.py:89`)
- Rotating `(l, b) -> (l + Δl, b)` while holding equatorial `PA` fixed (`scr_pa = pa`) neglects the change in Galactic-to-equatorial parallactic angle. Impact is negligible here because ellipses are modestly eccentric and independent-GLON nulls (`29.74 ± 6.12`, randomized PA) agree closely with solid-body nulls (`28.97 ± 6.77`). Note or rotate PA properly if updating the null script.

---

## Summary of Required Fixes for R2 (`ACCEPT`)
1. **(Fatal F1)** Recompute the 95% CL upper limit in `GRIEF.md` and `STATUS.md` with a strictly matched numerator, efficiency, and denominator (e.g., using `tier2_clean_matches = 0` with `N = 8,119` and sky-weighted `Flags == 0` efficiency `~0.769` × `0.920`, OR measuring SIMBAD chance-veto efficiency and using `N = 6,972` `ruwe < 2.0` clean stars), and quote the luminosity bound at the actual Tier 2 flux sensitivity (`~5.0e-12 erg cm^-2 s^-1`) rather than `2e-12`.
2. **(Minor M1–M3)** Note leave-one-out template correlation for W 44 / IC 443, fix the empirical-vs-Poisson p-value docstring/calculation, add `pyproject.toml` / `requirements.txt`, commit the bright-star & Gaia-crowding audit script, and enforce the `FREEZE.md` existence check in `run_unblind.py`.

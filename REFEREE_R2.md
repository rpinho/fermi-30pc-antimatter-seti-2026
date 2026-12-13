# REFEREE_R2.md — Independent Clean-Room Re-Audit

**Target Repo:** `alien_fermi_nearby_stars` (`rpinho/fermi-30pc-antimatter-seti-2026`)  
**Audited Commit:** `40cb571` (R1 commit: `16630fc`; Pre-unblinding freeze commit: `f65920a`)  
**Audit Date (UTC):** 2026-12-13  

## VERDICT: ACCEPT

**Executive Summary:**  
All `FATAL` (F1) and `MINOR` (M1–M4) findings from `REFEREE_R1.md` have been completely resolved, regression-tested, and independently verified bit-for-bit against raw public data (`data/gll_psc_v35.fit`, `data/gaia_dr3_30pc.csv`). No fatal or open methodological issues remain.

---

## R1 Issue Closure & Verification Receipts

| R1 Item | Resolution in `40cb571` | Independent R2 Verification | Status |
|---|---|---|---|
| **F1 (FATAL)**: Upper-limit accounting mismatch (`4.0e-4`) & flux sensitivity (`2e-12`) | Implemented `src/upper_limit.py` + `results/results_upper_limit.json`, updated `GRIEF.md` & `STATUS.md`: primary 95% CL bound from `tier2_clean_matches == 0` (`N = 8,119`, `eff = 0.920 × 0.76902 = 0.70750`, no SIMBAD/RUWE loss) -> **`f_<30pc < 5.22e-4`**; post-`ruwe` (`N = 6,972`, 0 NaN RUWE) sensitivity -> **`6.07e-4`** (explicitly pre-SIMBAD-chance-veto); actual clean Tier 2 median `Energy_Flux100 = 5.00e-12 erg cm^-2 s^-1` -> **`L_gamma >= 5.39e29 erg/s`** at 30 pc (`5.39e27` at 3 pc); `LP_SigCurv ~ U(4.2, 18.0)` regime disclosed. | Ran `compute_upper_limit_and_audits()` directly on raw data: **bit-for-bit identical** to `results/results_upper_limit.json`; confirmed `0` NaN RUWE among the `8,119` clean stars. | **CLOSED** |
| **M1 (MINOR)**: W 44 / IC 443 self-template circularity | Leave-one-out SED correlations computed in `src/upper_limit.py` and reported in `GRIEF.md` Critique 7 & `STATUS.md`: W 44 = `0.9651` vs IC 443 (`0.8471` vs `p-pbar`), IC 443 = `0.9605` vs W 44 (`0.7777` vs `p-pbar`), both `>= 0.75`. | Bit-for-bit verified via `src/upper_limit.py`. | **CLOSED** |
| **M2 (MINOR)**: Parametric Poisson vs empirical null p-values | `src/run_preunblind_controls.py` now stores exact integer `hist` counts for all 2,000 independent-GLON and 500 solid-body-GLON trials; `src/run_unblind.py` computes exact `(n_ge + 1) / (n_trials + 1)` empirical p-values alongside Poisson p-values. | Re-ran `src/run_unblind.py --unblind-confirmed --no-simbad`: `null_comparison_indep_2000` and `null_comparison_solid_500` **bit-for-bit identical** (`all_unassoc`: `p_emp = 0.6312`; `tier1`: `0.6447`; `tier2`: `0.4613`; `tier1_clean/tier2_clean`: `1.0000`). | **CLOSED** |
| **M3 (MINOR)**: Packaging, data manifest, auxiliary scripts, `FREEZE.md` guard | Added `pyproject.toml`, `scripts/fetch_data.sh`, `src/upper_limit.py` (including 14-bright-star & Gaia crowding checks), enforced `FREEZE.md` file check in `src/run_unblind.py`, and added regression tests in `tests/test_pipeline.py`. | `pytest -v` passes **`9/9` in `1.06s`** with 0 warnings using `configfile: pyproject.toml`. | **CLOSED** |
| **M4 (MINOR)**: Fixed equatorial PA under solid-body GLON shift | Disclosed in `GRIEF.md` Critique 8 alongside agreement with randomized-PA independent-GLON nulls (`29.74 ± 6.12` vs `28.97 ± 6.77`). | Verified in `GRIEF.md:48-50`. | **CLOSED** |

---

## Final Sign-Off
- **Core Result**: Clean null result (`0` surviving candidates, `0` clean `Flags == 0` Tier 1/Tier 2 matches, `28` all unassociated matches vs `29.74 ± 6.12` null, `p_emp = 0.631`), **95% CL upper limit $f_{<30\text{ pc}} < 5.22 \times 10^{-4}$** for steady Tier 2 pion-bump sources above median $F_\gamma \sim 5.0 \times 10^{-12}\text{ erg cm}^{-2}\text{ s}^{-1}$ ($L_\gamma \gtrsim 5.4 \times 10^{29}\text{ erg s}^{-1}$ at 30 pc).
- **Verdict**: **`VERDICT: ACCEPT`**

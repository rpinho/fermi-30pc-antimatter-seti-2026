# Blind Search for Unassociated Fermi-LAT 4FGL-DR4 Pion-Bump Gamma-Ray Sources Coincident with Gaia DR3 Stars Within 30 pc

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25162624.svg)](https://doi.org/10.5281/zenodo.25162624)

A blind, pre-registered technosignature search for steady proton-antiproton ($p\bar{p} \to \pi^0 \to 2\gamma$) annihilation emission around nearby stars within 30 pc, cross-matching the 14-year Fermi-LAT 4FGL-DR4 catalog (`gll_psc_v35.fit`) against ESA Gaia DR3 (`parallax >= 33.3333 mas`, `parallax_over_error >= 5`).

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; pipeline implementation, statistical analysis, and independent blind `CLEAN_ROOM` refereeing were performed with AI assistance; all metrics and upper limits are reproduced bit-for-bit from public NASA Fermi-LAT and ESA Gaia DR3 catalogs and locked by automated regression tests. Not externally peer-reviewed.
- **Independent Blind Audit:** **`VERDICT: ACCEPT`** in Round 2 ([`REFEREE_R2.md`](REFEREE_R2.md)), after resolving all R1 items (`F1` fatal + `M1`–`M4` minor in [`REFEREE_R1.md`](REFEREE_R1.md)).

---

## Headline Result

**Clean null result (`0` surviving candidates):**
- **`0 / 8,119`** clean isotropic Gaia DR3 stars within 30 pc (`G < 17`, `parallax_over_error >= 10`) match unassociated, clean (`Flags == 0`) Fermi-LAT 4FGL-DR4 Tier 2 pion-bump gamma-ray sources (`p_emp = 1.000` across 2,000 sky-scrambled null trials; expected null `0.454 ± 0.746`).
- **Primary 95% CL upper limit:** **`f_<30pc < 5.22e-4`** (`N = 8,119`, combined efficiency `0.920 × 0.76902 = 0.70750`, no SIMBAD/RUWE loss) for steady Tier 2 pion-bump sources above the median clean Tier 2 flux **`5.00e-12 erg cm^-2 s^-1`** (**`L_gamma >= 5.39e29 erg/s`** at 30 pc; `5.39e27 erg/s` at 3 pc).
- **Post-`ruwe < 2.0` sensitivity bound:** **`f_<30pc < 6.07e-4`** (`N = 6,972` clean stars with `ruwe < 2.0`, 0 NaN RUWE, prior to SIMBAD chance-veto losses).
- **All unassociated positional matches (any spectrum):** `28` observed vs `29.74 ± 6.12` independent-GLON null (`p_emp = 0.631`) and `28.97 ± 6.77` solid-body-GLON null — zero excess across both Galactic plane (`|b| < 10°`: `16` vs `15.96 ± 4.41`, `p_emp = 0.515`) and high latitude (`|b| >= 10°`: `12` vs `13.77 ± 4.16`, `p_emp = 0.701`).
- **Bright Gaia-saturated stars (`G < 3`, `N = 14`):** `0` matches.

---

## Summary of Controls & Unblinded Counts

| Check / Tier | Observed | Null Expectation (2,000 indep. GLON) | Empirical `p_emp` | Notes |
|---|---|---|---|---|
| Positive controls: W 44 / IC 443 | PASS / PASS | — | — | Leave-one-out SED `corr = 0.9651` / `0.9605` (both `>= 0.75`) |
| Blazar false-positive rate (`N = 3,933`) | `0.79%` (`31`) | — | — | Tier 2 (`2.64%` Tier 1) |
| Pulsar spectral degeneracy (`N = 320`) | `55.63%` (`178`) | — | — | Documented in [`ASSUMPTIONS.md`](ASSUMPTIONS.md) |
| Synthetic pion-bump injections (`N = 2,000`) | `92.00%` | — | — | Combined positional + Tier 2 recovery (`LP_SigCurv ~ U(4.2, 18.0)`) |
| All unassociated matches | `28` | `29.74 ± 6.12` | `0.631` | No excess |
| Tier 1 pion-bump matches | `8` | `8.91 ± 3.31` | `0.645` | All 8 have `|b| <= 5.68°` and `Flags != 0` |
| Tier 2 pion-bump matches | `2` | `1.62 ± 1.39` | `0.461` | Both flagged & vetoed by Model C |
| Tier 1 Clean (`Flags == 0`) | `0` | `1.84 ± 1.48` | `1.000` | Clean null |
| Tier 2 Clean (`Flags == 0`) | `0` | `0.454 ± 0.746` | `1.000` | Primary upper-limit tier (`f_<30pc < 5.22e-4`) |
| Surviving candidates after Model C veto | `0` | — | — | 5 SIMBAD confounders, 2 `ruwe > 2.0`, 1 outer 98% rim (`Flags = 8193`) |

---

## Repository Structure

```text
.
├── ASSUMPTIONS.md                  # Model assumptions, pulsar degeneracy, and physical bounds
├── CITATION.cff                    # Machine-readable citation metadata
├── FREEZE.md                       # Pre-unblinding freeze specification (commit f65920a)
├── GRIEF.md                        # Adversarial self-critique (Critiques 1–8)
├── LICENSE                         # CC-BY-4.0
├── README.md                       # This file
├── REFEREE_R1.md                   # Independent blind CLEAN_ROOM referee report (Round 1)
├── REFEREE_R2.md                   # Independent blind CLEAN_ROOM referee re-audit (VERDICT: ACCEPT)
├── STATUS.md                       # Exact metrics & audit receipt
├── pyproject.toml                  # Package & pytest configuration
├── results/
│   ├── results_preunblind.json     # 2,500 null trials + 2,000 synthetic injections + positive controls
│   ├── results_unblind.json        # Unblinded match tables, veto verdicts & empirical p-values
│   └── results_upper_limit.json    # 95% CL upper limits, flux sensitivity, LOO SED & bright-star audits
├── scripts/
│   └── fetch_data.sh               # Reproducible downloader for 4FGL-DR4 FITS & Gaia DR3 TAP CSV
├── src/
│   ├── data_loader.py              # Catalog loaders & clean-sample filters
│   ├── fits_reader.py              # Pure-NumPy FITS binary table reader
│   ├── inspect_controls.py         # Positive-control & background calibration diagnostics
│   ├── model_positional.py         # Model B: proper-motion propagation, 95% ellipses & LR matcher
│   ├── model_spectral.py           # Model A: pion-bump spectral classifier (Tier 1 & Tier 2)
│   ├── model_veto.py               # Model C: 4FGL flags, Gaia RUWE/CMD & SIMBAD TAP veto
│   ├── run_preunblind_controls.py  # Pre-unblinding 2,500-null & 2,000-injection runner
│   ├── run_unblind.py              # Blinding-guarded unblinded runner (requires FREEZE.md & confirmation)
│   └── upper_limit.py              # 95% CL upper-limit, LOO correlation, bright-star & crowding audits
└── tests/
    └── test_pipeline.py            # 9 permanent pytest regression tests
```

---

## Quick Reproduction

```bash
# 1. Run the 9 permanent regression tests (works directly against committed results/*.json)
pytest -v

# 2. (Optional) Download public NASA Fermi-LAT 4FGL-DR4 and ESA Gaia DR3 catalogs (~9.5 MB total)
./scripts/fetch_data.sh

# 3. Recompute upper-limit & auxiliary audits from raw catalogs
python3 src/upper_limit.py

# 4. Re-run unblinded matching offline (without live SIMBAD queries)
python3 src/run_unblind.py data/gll_psc_v35.fit data/gaia_dr3_30pc.csv \
  results/results_preunblind.json results/results_unblind.json \
  --unblind-confirmed --no-simbad
```

---

## Citation

If you use this code, data manifest, or analysis, please cite:

- Pinho, R. (2026). *Blind Search for Unassociated Fermi-LAT 4FGL-DR4 Pion-Bump Gamma-Ray Sources Coincident with Gaia DR3 Stars Within 30 pc* (Version 1.1.0). Zenodo. https://doi.org/10.5281/zenodo.25162624 (Concept DOI: https://doi.org/10.5281/zenodo.25162623)

See [`CITATION.cff`](CITATION.cff) for machine-readable metadata.

---

## License

This repository is released under **Creative Commons Attribution 4.0 International (CC BY 4.0)**. See [`LICENSE`](LICENSE).

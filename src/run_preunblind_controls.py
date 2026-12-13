"""Pre-unblinding control, calibration, null-swarm, and synthetic injection suite.

STRICT BLINDING:
- Evaluates Model A ONLY on associated 4FGL-DR4 classes (W 44, IC 443, SNR, PSR/MSP, Blazars).
- For unassociated 4FGL-DR4 sources, NEVER evaluates true (RAJ2000, DEJ2000) against Gaia stars.
  Instead scrambles Galactic longitude GLON by random offsets excluding +-5 deg of true GLON
  (preserving GLAT, 95% error ellipses, and spectral properties) across N_NULL >= 2,000 realizations.
- Runs N_INJ >= 2,000 synthetic pion-bump nearby-star injections to verify end-to-end recovery.
- Computes exact assumption stress tests for ASSUMPTIONS.md.
"""

from __future__ import annotations

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from data_loader import load_4fgl, load_gaia_30pc
from model_positional import (
    CHI2_95_2D,
    SQRT_CHI2_95,
    SpatialMatcher,
    gal_to_radec,
    propagate_gaia_epoch,
)
from model_spectral import (
    DEFAULT_CRITERIA,
    IC443_NUFNU,
    PPBAR_NUFNU,
    W44_NUFNU,
    classify_pion_bump,
)

# Globals for multiprocessing worker fork/spawn efficiency
_G_MATCHER: SpatialMatcher | None = None
_G_UNASSOC_DATA: dict[str, np.ndarray] | None = None


def _init_worker(star_ra, star_dec, star_glat, unassoc_data):
    global _G_MATCHER, _G_UNASSOC_DATA
    _G_MATCHER = SpatialMatcher(star_ra, star_dec, star_glat)
    _G_UNASSOC_DATA = unassoc_data


def _run_null_batch(args: tuple[int, int, str]) -> dict[str, list[float]]:
    seed_start, count, mode = args
    matcher = _G_MATCHER
    ud = _G_UNASSOC_DATA
    assert matcher is not None and ud is not None

    glon = ud["glon"]
    glat = ud["glat"]
    a95 = ud["a95"]
    b95 = ud["b95"]
    pa = ud["pa"]
    tier1 = ud["tier1"]
    tier2 = ud["tier2"]
    clean = ud["clean"]
    low_b = np.abs(glat) < 10.0

    n_src = len(glon)
    res: dict[str, list[float]] = {
        "all_matches": [],
        "all_lowb": [],
        "all_highb": [],
        "tier1_matches": [],
        "tier2_matches": [],
        "tier1_clean": [],
        "tier2_clean": [],
        "max_lr_tier1": [],
        "max_lr_tier2": [],
    }

    for k in range(count):
        rng = np.random.default_rng(seed_start + k)
        if mode == "indep":
            # Random shift in [5, 355] deg per source -> strictly blind to true sky coincidences
            delta_l = rng.uniform(5.0, 355.0, size=n_src)
            scr_glon = (glon + delta_l) % 360.0
            scr_pa = rng.uniform(0.0, 180.0, size=n_src)
        else:
            # Solid-body Galactic longitude shift preserving source-source clustering
            delta_l = float(rng.uniform(10.0, 350.0))
            scr_glon = (glon + delta_l) % 360.0
            scr_pa = pa

        scr_ra, scr_dec = gal_to_radec(scr_glon, glat)
        matches = matcher.match_sources(scr_ra, scr_dec, glat, a95, b95, scr_pa, r95_max=1.0)

        n_all = len(matches)
        n_low = sum(1 for m in matches if low_b[m.src_idx])
        n_t1 = sum(1 for m in matches if tier1[m.src_idx])
        n_t2 = sum(1 for m in matches if tier2[m.src_idx])
        n_t1_c = sum(1 for m in matches if tier1[m.src_idx] and clean[m.src_idx])
        n_t2_c = sum(1 for m in matches if tier2[m.src_idx] and clean[m.src_idx])
        lr_t1 = [m.lr for m in matches if tier1[m.src_idx]]
        lr_t2 = [m.lr for m in matches if tier2[m.src_idx]]

        res["all_matches"].append(float(n_all))
        res["all_lowb"].append(float(n_low))
        res["all_highb"].append(float(n_all - n_low))
        res["tier1_matches"].append(float(n_t1))
        res["tier2_matches"].append(float(n_t2))
        res["tier1_clean"].append(float(n_t1_c))
        res["tier2_clean"].append(float(n_t2_c))
        res["max_lr_tier1"].append(max(lr_t1) if lr_t1 else 0.0)
        res["max_lr_tier2"].append(max(lr_t2) if lr_t2 else 0.0)

    return res


def run_synthetic_injections(
    matcher: SpatialMatcher,
    star_ra: np.ndarray,
    star_dec: np.ndarray,
    star_glat: np.ndarray,
    unassoc_a95: np.ndarray,
    unassoc_b95: np.ndarray,
    unassoc_pa: np.ndarray,
    n_inj: int = 2000,
    seed: int = 20261213,
) -> dict[str, float]:
    """Inject n_inj synthetic pion-bump nearby-star sources and measure exact recovery."""
    rng = np.random.default_rng(seed)
    n_stars = len(star_ra)
    valid_ell = np.isfinite(unassoc_a95) & np.isfinite(unassoc_b95) & (unassoc_a95 > 0) & (unassoc_b95 > 0)
    a95_pool = unassoc_a95[valid_ell]
    b95_pool = unassoc_b95[valid_ell]
    pa_pool = np.where(np.isfinite(unassoc_pa[valid_ell]), unassoc_pa[valid_ell], 0.0)

    # Pick random target 30 pc stars & random realistic 4FGL error ellipses
    s_idx = rng.integers(0, n_stars, size=n_inj)
    e_idx = rng.integers(0, len(a95_pool), size=n_inj)
    a95 = a95_pool[e_idx]
    b95 = b95_pool[e_idx]
    pa = pa_pool[e_idx]
    sig_a = a95 / SQRT_CHI2_95
    sig_b = b95 / SQRT_CHI2_95

    # Draw true 2D Gaussian localization offset in ellipse principal axes (u, v)
    u = rng.normal(0.0, sig_a)
    v = rng.normal(0.0, sig_b)
    theta = np.deg2rad(pa)
    dx = u * np.sin(theta) + v * np.cos(theta)
    dy = u * np.cos(theta) - v * np.sin(theta)

    inj_dec = np.clip(star_dec[s_idx] + dy, -89.9, 89.9)
    cos_dec = np.clip(np.cos(np.deg2rad(star_dec[s_idx])), 0.05, 1.0)
    inj_ra = (star_ra[s_idx] + dx / cos_dec) % 360.0
    inj_glat = star_glat[s_idx]

    # Generate synthetic pion-bump spectra: 1/3 W44-like, 1/3 IC443-like, 1/3 p-pbar-like
    archetypes = rng.integers(0, 3, size=n_inj)
    lp_sig = np.zeros(n_inj)
    plec_sig = np.zeros(n_inj)
    lp_beta = np.zeros(n_inj)
    lp_idx = np.zeros(n_inj)
    lp_epeak = np.zeros(n_inj)
    pivot_e = np.full(n_inj, 1500.0)
    var_idx = rng.chisquare(df=13, size=n_inj)
    nufnu = np.zeros((n_inj, 8))
    sqrt_ts = np.zeros((n_inj, 8))

    templates = [W44_NUFNU, IC443_NUFNU, PPBAR_NUFNU]
    for i in range(n_inj):
        arch = archetypes[i]
        base_sed = templates[arch]
        # Add realistic 20% log-normal flux scatter + scale to faint unassociated source flux
        scale = 10.0 ** rng.uniform(-1.5, -0.3)
        noise = np.exp(rng.normal(0.0, 0.22, size=8))
        nufnu[i] = base_sed * scale * noise
        # Realistic band TS proportional to sqrt(flux)
        rel = base_sed / np.max(base_sed)
        snr_peak = rng.uniform(5.0, 20.0)
        sqrt_ts[i] = np.clip(snr_peak * np.sqrt(rel) + rng.normal(0.0, 0.4, size=8), 0.0, 40.0)

        if arch == 0:  # W44-like
            lp_epeak[i] = rng.normal(950.0, 180.0)
            lp_beta[i] = rng.uniform(0.18, 0.35)
            lp_sig[i] = rng.uniform(4.2, 18.0)
            plec_sig[i] = lp_sig[i] - rng.uniform(0.2, 1.5)
        elif arch == 1:  # IC 443-like
            lp_epeak[i] = rng.normal(1350.0, 250.0)
            lp_beta[i] = rng.uniform(0.10, 0.22)
            lp_sig[i] = rng.uniform(4.2, 18.0)
            plec_sig[i] = lp_sig[i] - rng.uniform(0.5, 3.0)
        else:  # p-pbar annihilation-like
            lp_epeak[i] = rng.uniform(220.0, 550.0)
            lp_beta[i] = rng.uniform(0.30, 0.85)
            lp_sig[i] = rng.uniform(4.2, 18.0)
            plec_sig[i] = lp_sig[i] + rng.uniform(-0.5, 0.5)
        lp_epeak[i] = max(lp_epeak[i], 160.0)
        lp_idx[i] = 2.0 - 2.0 * lp_beta[i] * np.log(lp_epeak[i] / pivot_e[i])

    syn_tab = {
        "LP_SigCurv": lp_sig,
        "PLEC_SigCurv": plec_sig,
        "LP_beta": lp_beta,
        "LP_Index": lp_idx,
        "LP_EPeak": lp_epeak,
        "Pivot_Energy": pivot_e,
        "Variability_Index": var_idx,
        "nuFnu_Band": nufnu,
        "Sqrt_TS_Band": sqrt_ts,
    }
    spec = classify_pion_bump(syn_tab, DEFAULT_CRITERIA)

    # Positional recovery: did matcher recover the TRUE injected star inside 95% ellipse?
    matches = matcher.match_sources(inj_ra, inj_dec, inj_glat, a95, b95, pa, r95_max=1.0)
    recovered_pos = np.zeros(n_inj, dtype=bool)
    recovered_lr = np.zeros(n_inj, dtype=np.float64)
    for m in matches:
        if m.star_idx == int(s_idx[m.src_idx]):
            recovered_pos[m.src_idx] = True
            recovered_lr[m.src_idx] = m.lr

    both_t1 = recovered_pos & spec["tier1_pion"]
    both_t2 = recovered_pos & spec["tier2_pion"]
    lr_valid = recovered_lr[recovered_pos]

    return {
        "n_injections": int(n_inj),
        "pos_recovery_rate": float(np.mean(recovered_pos)),  # Expected ~0.950 (95% ellipse!)
        "spec_tier1_recovery_rate": float(np.mean(spec["tier1_pion"])),
        "spec_tier2_recovery_rate": float(np.mean(spec["tier2_pion"])),
        "combined_tier1_recovery_rate": float(np.mean(both_t1)),
        "combined_tier2_recovery_rate": float(np.mean(both_t2)),
        "median_recovered_lr": float(np.median(lr_valid)) if len(lr_valid) else 0.0,
        "p10_recovered_lr": float(np.percentile(lr_valid, 10)) if len(lr_valid) else 0.0,
        "p90_recovered_lr": float(np.percentile(lr_valid, 90)) if len(lr_valid) else 0.0,
    }


def main(fits_path: str, gaia_csv: str, out_json: str, n_null: int = 2000, n_null_solid: int = 500, n_inj: int = 2000, workers: int = 4) -> None:
    t0 = time.time()
    tab = load_4fgl(fits_path)
    gaia = load_gaia_30pc(gaia_csv)

    # Propagate Gaia J2016.0 -> Fermi mean epoch J2015.5
    star_ra, star_dec = propagate_gaia_epoch(
        gaia["ra"], gaia["dec"], gaia["pmra"], gaia["pmdec"],
        gaia_epoch=2016.0, target_epoch=2015.5,
    )
    star_glat = gaia["b"]
    matcher = SpatialMatcher(star_ra, star_dec, star_glat)

    # 1. Model A evaluation on ASSOCIATED populations & Positive Controls (W 44, IC 443)
    spec = classify_pion_bump(tab, DEFAULT_CRITERIA)
    c1 = np.array([str(x).strip() for x in tab["CLASS1"]])
    a1 = np.array([str(x).strip() for x in tab["ASSOC1"]])

    pos_controls = {}
    for pname in ["W 44", "IC 443"]:
        idx = int(np.where(a1 == pname)[0][0])
        pos_controls[pname] = {
            "source_name": str(tab["Source_Name"][idx]),
            "epeak_mev": float(spec["epeak_mev"][idx]),
            "lp_sigcurv": float(spec["lp_sigcurv"][idx]),
            "plec_sigcurv": float(spec["plec_sigcurv"][idx]),
            "delta_sig_lp_plec": float(spec["delta_sig_lp_plec"][idx]),
            "lp_beta": float(spec["lp_beta"][idx]),
            "variability_index": float(spec["variability_index"][idx]),
            "best_pion_corr": float(spec["best_pion_corr"][idx]),
            "has_bump_shape": bool(spec["has_bump_shape"][idx]),
            "tier1_pass": bool(spec["tier1_pion"][idx]),
            "tier2_pass": bool(spec["tier2_pion"][idx]),
        }

    assoc_groups = {
        "SNR": np.isin(c1, ["SNR", "snr"]),
        "PSR_MSP": np.isin(c1, ["PSR", "psr", "MSP", "msp"]),
        "BLAZAR": np.isin(c1, ["bll", "BLL", "fsrq", "FSRQ", "bcu", "BCU"]),
    }
    assoc_calibration = {}
    for gname, mask in assoc_groups.items():
        n_g = int(np.sum(mask))
        t1_g = int(np.sum(mask & spec["tier1_pion"]))
        t2_g = int(np.sum(mask & spec["tier2_pion"]))
        dlp = spec["delta_sig_lp_plec"][mask & spec["tier1_pion"]]
        assoc_calibration[gname] = {
            "n_total": n_g,
            "n_tier1": t1_g,
            "rate_tier1": float(t1_g / n_g) if n_g else 0.0,
            "n_tier2": t2_g,
            "rate_tier2": float(t2_g / n_g) if n_g else 0.0,
            "tier1_median_delta_lp_plec": float(np.nanmedian(dlp)) if len(dlp) else float("nan"),
            "tier1_frac_lp_gt_plec": float(np.mean(dlp > 0)) if len(dlp) else float("nan"),
        }

    # 2. Unassociated catalog metadata (NO true-sky matching!)
    unassoc = (c1 == "") & np.isfinite(tab["Conf_95_SemiMajor"]) & np.isfinite(tab["Conf_95_SemiMinor"])
    n_unassoc_all = int(np.sum(c1 == ""))
    n_unassoc_pt = int(np.sum(unassoc))
    un_glon = np.asarray(tab["GLON"][unassoc], dtype=np.float64)
    un_glat = np.asarray(tab["GLAT"][unassoc], dtype=np.float64)
    un_a95 = np.asarray(tab["Conf_95_SemiMajor"][unassoc], dtype=np.float64)
    un_b95 = np.asarray(tab["Conf_95_SemiMinor"][unassoc], dtype=np.float64)
    un_pa = np.asarray(tab["Conf_95_PosAng"][unassoc], dtype=np.float64)
    un_t1 = spec["tier1_pion"][unassoc]
    un_t2 = spec["tier2_pion"][unassoc]
    un_clean = (tab["Flags"][unassoc] == 0)

    # Analytic chance coincidence expectation stratified by |b| < 10 vs |b| >= 10
    low_b = np.abs(un_glat) < 10.0
    exp_all = matcher.expected_chance_matches(un_glat, un_a95, un_b95)
    exp_lowb = matcher.expected_chance_matches(un_glat[low_b], un_a95[low_b], un_b95[low_b])
    exp_highb = matcher.expected_chance_matches(un_glat[~low_b], un_a95[~low_b], un_b95[~low_b])
    exp_t1 = matcher.expected_chance_matches(un_glat[un_t1], un_a95[un_t1], un_b95[un_t1])
    exp_t2 = matcher.expected_chance_matches(un_glat[un_t2], un_a95[un_t2], un_b95[un_t2])

    # Proper-motion epoch offset diagnostic for ASSUMPTIONS.md
    pm_tot_mas_yr = np.hypot(
        np.where(np.isfinite(gaia["pmra"]), gaia["pmra"], 0.0),
        np.where(np.isfinite(gaia["pmdec"]), gaia["pmdec"], 0.0),
    )
    shift_05yr_arcsec = pm_tot_mas_yr * 0.5 / 1000.0
    shift_7yr_arcsec = pm_tot_mas_yr * 7.0 / 1000.0
    med_a95_arcsec = float(np.median(un_a95) * 3600.0)
    min_a95_arcsec = float(np.min(un_a95) * 3600.0)
    pm_diag = {
        "n_stars": int(len(star_ra)),
        "pm_median_mas_yr": float(np.median(pm_tot_mas_yr)),
        "pm_p95_mas_yr": float(np.percentile(pm_tot_mas_yr, 95)),
        "pm_p99_mas_yr": float(np.percentile(pm_tot_mas_yr, 99)),
        "pm_max_mas_yr": float(np.max(pm_tot_mas_yr)),
        "shift_0p5yr_p99_arcsec": float(np.percentile(shift_05yr_arcsec, 99)),
        "shift_0p5yr_max_arcsec": float(np.max(shift_05yr_arcsec)),
        "shift_7yr_p99_arcsec": float(np.percentile(shift_7yr_arcsec, 99)),
        "shift_7yr_max_arcsec": float(np.max(shift_7yr_arcsec)),
        "unassoc_a95_median_arcsec": med_a95_arcsec,
        "unassoc_a95_min_arcsec": min_a95_arcsec,
        "n_stars_7yr_shift_gt_min_a95": int(np.sum(shift_7yr_arcsec > min_a95_arcsec)),
        "n_stars_7yr_shift_gt_10pct_med_a95": int(np.sum(shift_7yr_arcsec > 0.1 * med_a95_arcsec)),
    }

    # 3. Swarm >= 2,000 sky-scrambled Galactic-longitude-preserving null catalogs
    ud = {
        "glon": un_glon, "glat": un_glat, "a95": un_a95, "b95": un_b95, "pa": un_pa,
        "tier1": un_t1, "tier2": un_t2, "clean": un_clean,
    }

    def run_null_ensemble(n_trials: int, mode: str, base_seed: int) -> dict[str, dict[str, float]]:
        chunk = max(1, n_trials // workers)
        tasks = []
        s = base_seed
        rem = n_trials
        while rem > 0:
            c = min(chunk, rem)
            tasks.append((s, c, mode))
            s += c
            rem -= c
        merged: dict[str, list[float]] = {}
        with ProcessPoolExecutor(
            max_workers=workers,
            initializer=_init_worker,
            initargs=(star_ra, star_dec, star_glat, ud),
        ) as ex:
            for part in ex.map(_run_null_batch, tasks):
                for k, vals in part.items():
                    merged.setdefault(k, []).extend(vals)
        summary = {}
        for k, vals in merged.items():
            arr = np.asarray(vals, dtype=np.float64)
            entry: dict[str, object] = {
                "n_trials": int(len(arr)),
                "mean": float(np.mean(arr)),
                "std": float(np.std(arr)),
                "p50": float(np.percentile(arr, 50)),
                "p95": float(np.percentile(arr, 95)),
                "p99": float(np.percentile(arr, 99)),
                "max": float(np.max(arr)),
                "frac_ge_1": float(np.mean(arr >= 1.0)),
            }
            if not k.startswith("max_lr"):
                uvals, ucnts = np.unique(arr.astype(np.int64), return_counts=True)
                entry["hist"] = {str(int(u)): int(c) for u, c in zip(uvals, ucnts)}
            summary[k] = entry
        return summary

    print(f"Running {n_null} independent-GLON nulls + {n_null_solid} solid-body nulls with {workers} workers...", flush=True)
    null_indep = run_null_ensemble(n_null, "indep", base_seed=100000)
    null_solid = run_null_ensemble(n_null_solid, "solid", base_seed=200000)

    # 4. Swarm >= 2,000 synthetic pion-bump nearby-star injections
    print(f"Running {n_inj} synthetic pion-bump nearby-star injections...", flush=True)
    inj_res = run_synthetic_injections(
        matcher, star_ra, star_dec, star_glat, un_a95, un_b95, un_pa, n_inj=n_inj
    )

    elapsed = time.time() - t0
    report = {
        "elapsed_s": round(elapsed, 2),
        "catalog_summary": {
            "total_4fgl": int(len(c1)),
            "unassoc_total": n_unassoc_all,
            "unassoc_point_localized": n_unassoc_pt,
            "unassoc_nan_ellipse": n_unassoc_all - n_unassoc_pt,
            "unassoc_low_b_lt10": int(np.sum(low_b)),
            "unassoc_high_b_ge10": int(np.sum(~low_b)),
            "unassoc_tier1_count": int(np.sum(un_t1)),
            "unassoc_tier2_count": int(np.sum(un_t2)),
            "unassoc_tier1_clean_count": int(np.sum(un_t1 & un_clean)),
            "unassoc_tier2_clean_count": int(np.sum(un_t2 & un_clean)),
            "gaia_30pc_stars": int(len(star_ra)),
            "star_density_by_glat_edges": matcher.glat_edges.tolist(),
            "star_density_deg2": matcher.star_densities.tolist(),
        },
        "positive_controls": pos_controls,
        "associated_calibration": assoc_calibration,
        "analytic_chance_expectation": {
            "all_unassoc": exp_all,
            "low_b_lt10": exp_lowb,
            "high_b_ge10": exp_highb,
            "tier1": exp_t1,
            "tier2": exp_t2,
        },
        "proper_motion_diagnostics": pm_diag,
        "null_indep_glon_2000": null_indep,
        "null_solid_glon_500": null_solid,
        "synthetic_injections_2000": inj_res,
    }
    Path(out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(out_json).write_text(json.dumps(report, indent=2))
    print(f"Done in {elapsed:.1f}s. Saved to {out_json}")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main(
        fits_path=sys.argv[1],
        gaia_csv=sys.argv[2],
        out_json=sys.argv[3],
        n_null=int(sys.argv[4]) if len(sys.argv) > 4 else 2000,
        n_null_solid=int(sys.argv[5]) if len(sys.argv) > 5 else 500,
        n_inj=int(sys.argv[6]) if len(sys.argv) > 6 else 2000,
        workers=int(sys.argv[7]) if len(sys.argv) > 7 else 4,
    )

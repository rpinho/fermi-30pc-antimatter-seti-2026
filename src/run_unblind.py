"""Unblinding pipeline for 4FGL-DR4 unassociated pion-bump <-> Gaia DR3 30 pc star search.

SAFETY GUARD:
Refuses to run unless --unblind-confirmed is passed AND FREEZE.md exists.
Runs all 3 independent models:
  - Model A: Pion-bump / antimatter-annihilation spectral-shape classifier (Tier 1 & Tier 2)
  - Model B: Elliptical positional-coincidence likelihood ratio (95% confidence ellipse)
  - Model C: Multi-wavelength Gaia / SIMBAD / radio / X-ray counter-association veto
Computes exact empirical p-values against the pre-unblinding 2,000-trial null swarm.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import asdict
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from data_loader import load_4fgl, load_gaia_30pc
from model_positional import SpatialMatcher, propagate_gaia_epoch
from model_spectral import DEFAULT_CRITERIA, classify_pion_bump
from model_veto import vet_candidate


def main() -> None:
    ap = argparse.ArgumentParser(description="Unblind 4FGL-DR4 unassociated <-> Gaia DR3 30 pc search")
    ap.add_argument("fits_path")
    ap.add_argument("gaia_csv")
    ap.add_argument("preunblind_json")
    ap.add_argument("out_json")
    ap.add_argument("--unblind-confirmed", action="store_true", help="Required flag confirming FREEZE.md is committed")
    ap.add_argument("--freeze-path", default=str(Path(__file__).resolve().parents[1] / "FREEZE.md"), help="Path to FREEZE.md guard file")
    ap.add_argument("--no-simbad", action="store_true", help="Skip live SIMBAD TAP queries (for offline tests)")
    args = ap.parse_args()

    if not args.unblind_confirmed:
        raise SystemExit("REFUSING TO UNBLIND: pass --unblind-confirmed after committing FREEZE.md to git.")
    if not Path(args.freeze_path).is_file():
        raise SystemExit(f"REFUSING TO UNBLIND: required freeze file not found at {args.freeze_path}")

    t0 = time.time()
    pre = json.loads(Path(args.preunblind_json).read_text())
    tab = load_4fgl(args.fits_path)
    gaia = load_gaia_30pc(args.gaia_csv)

    # Propagate Gaia DR3 J2016.0 -> Fermi 4FGL-DR4 mean epoch J2015.5
    star_ra, star_dec = propagate_gaia_epoch(
        gaia["ra"], gaia["dec"], gaia["pmra"], gaia["pmdec"],
        gaia_epoch=2016.0, target_epoch=2015.5,
    )
    matcher = SpatialMatcher(star_ra, star_dec, gaia["b"])

    # Model A across full catalog
    spec = classify_pion_bump(tab, DEFAULT_CRITERIA)
    c1 = np.array([str(x).strip() for x in tab["CLASS1"]])
    unassoc_mask = (c1 == "") & np.isfinite(tab["Conf_95_SemiMajor"]) & np.isfinite(tab["Conf_95_SemiMinor"])
    un_idx = np.where(unassoc_mask)[0]

    src_ra = np.asarray(tab["RAJ2000"][un_idx], dtype=np.float64)
    src_dec = np.asarray(tab["DEJ2000"][un_idx], dtype=np.float64)
    src_glon = np.asarray(tab["GLON"][un_idx], dtype=np.float64)
    src_glat = np.asarray(tab["GLAT"][un_idx], dtype=np.float64)
    a95 = np.asarray(tab["Conf_95_SemiMajor"][un_idx], dtype=np.float64)
    b95 = np.asarray(tab["Conf_95_SemiMinor"][un_idx], dtype=np.float64)
    pa = np.asarray(tab["Conf_95_PosAng"][un_idx], dtype=np.float64)
    flags = np.asarray(tab["Flags"][un_idx], dtype=np.int64)
    tier1 = spec["tier1_pion"][un_idx]
    tier2 = spec["tier2_pion"][un_idx]
    low_b = np.abs(src_glat) < 10.0

    # Model B: Exact 95% elliptical positional matching on TRUE sky
    matches = matcher.match_sources(src_ra, src_dec, src_glat, a95, b95, pa, r95_max=1.0)

    n_all = len(matches)
    n_lowb = sum(1 for m in matches if low_b[m.src_idx])
    n_highb = n_all - n_lowb
    t1_matches = [m for m in matches if tier1[m.src_idx]]
    t2_matches = [m for m in matches if tier2[m.src_idx]]
    t1_clean = [m for m in t1_matches if flags[m.src_idx] == 0]
    t2_clean = [m for m in t2_matches if flags[m.src_idx] == 0]

    # Model C: Vet all Tier 1 (which includes all Tier 2) candidates via Gaia + 4FGL Flags + SIMBAD
    vetted_candidates = []
    for m in sorted(t1_matches, key=lambda x: -x.lr):
        g_idx = int(un_idx[m.src_idx])
        s_idx = m.star_idx
        pa_val = float(pa[m.src_idx]) if np.isfinite(pa[m.src_idx]) else 0.0
        veto = vet_candidate(
            src_ra=float(src_ra[m.src_idx]),
            src_dec=float(src_dec[m.src_idx]),
            a95_deg=float(a95[m.src_idx]),
            b95_deg=float(b95[m.src_idx]),
            pa_deg=pa_val,
            flags_4fgl=int(flags[m.src_idx]),
            star_ra=float(star_ra[s_idx]),
            star_dec=float(star_dec[s_idx]),
            parallax_mas=float(gaia["parallax"][s_idx]),
            parallax_over_error=float(gaia["parallax_over_error"][s_idx]),
            ruwe=float(gaia["ruwe"][s_idx]),
            g_mag=float(gaia["phot_g_mean_mag"][s_idx]),
            bp_rp=float(gaia["bp_rp"][s_idx]),
            query_simbad=(not args.no_simbad),
        )
        dist_pc = 1000.0 / float(gaia["parallax"][s_idx])
        vetted_candidates.append({
            "fermi_name": str(tab["Source_Name"][g_idx]),
            "fermi_ra": float(src_ra[m.src_idx]),
            "fermi_dec": float(src_dec[m.src_idx]),
            "fermi_glon": float(src_glon[m.src_idx]),
            "fermi_glat": float(src_glat[m.src_idx]),
            "a95_deg": float(a95[m.src_idx]),
            "b95_deg": float(b95[m.src_idx]),
            "pa_deg": pa_val,
            "signif_avg": float(tab["Signif_Avg"][g_idx]),
            "tier1_pion": bool(tier1[m.src_idx]),
            "tier2_pion": bool(tier2[m.src_idx]),
            "epeak_mev": float(spec["epeak_mev"][g_idx]),
            "lp_sigcurv": float(spec["lp_sigcurv"][g_idx]),
            "plec_sigcurv": float(spec["plec_sigcurv"][g_idx]),
            "delta_sig_lp_plec": float(spec["delta_sig_lp_plec"][g_idx]),
            "lp_beta": float(spec["lp_beta"][g_idx]),
            "variability_index": float(spec["variability_index"][g_idx]),
            "best_pion_corr": float(spec["best_pion_corr"][g_idx]),
            "has_bump_shape": bool(spec["has_bump_shape"][g_idx]),
            "r95": m.r95,
            "r_m": m.r_m,
            "sep_arcmin": m.sep_deg * 60.0,
            "lr": m.lr,
            "gaia_source_id": int(gaia["source_id"][s_idx]),
            "dist_pc": round(dist_pc, 3),
            "g_mag": float(gaia["phot_g_mean_mag"][s_idx]),
            "bp_rp": float(gaia["bp_rp"][s_idx]) if np.isfinite(gaia["bp_rp"][s_idx]) else None,
            "ruwe": float(gaia["ruwe"][s_idx]) if np.isfinite(gaia["ruwe"][s_idx]) else None,
            "veto": asdict(veto),
        })

    # Compare observed counts against pre-unblinding null expectations
    null_indep = pre["null_indep_glon_2000"]
    null_solid = pre["null_solid_glon_500"]

    from scipy.stats import poisson

    def pois_p(obs: int, mu: float) -> float:
        return float(poisson.sf(obs - 1, mu)) if obs > 0 else 1.0

    def emp_p(obs: int, null_entry: dict) -> dict[str, float]:
        hist = null_entry.get("hist")
        if not hist:
            return {"emp_frac_ge": float("nan"), "emp_p_ge": float("nan")}
        n_trials = sum(int(c) for c in hist.values())
        n_ge = sum(int(c) for k_str, c in hist.items() if int(k_str) >= obs)
        return {
            "emp_frac_ge": float(n_ge / n_trials),
            "emp_p_ge": float((n_ge + 1) / (n_trials + 1)),
        }

    def compare_entry(obs: int, null_entry: dict) -> dict[str, float]:
        return {
            "obs": obs,
            "null_mean": null_entry["mean"],
            "null_std": null_entry["std"],
            **emp_p(obs, null_entry),
            "pois_p_ge": pois_p(obs, null_entry["mean"]),
        }

    summary = {
        "elapsed_s": round(time.time() - t0, 2),
        "observed_counts": {
            "all_unassoc_matches": n_all,
            "low_b_lt10_matches": n_lowb,
            "high_b_ge10_matches": n_highb,
            "tier1_matches": len(t1_matches),
            "tier2_matches": len(t2_matches),
            "tier1_clean_matches": len(t1_clean),
            "tier2_clean_matches": len(t2_clean),
            "max_lr_tier1": max((m.lr for m in t1_matches), default=0.0),
            "max_lr_tier2": max((m.lr for m in t2_matches), default=0.0),
            "surviving_after_veto_tier1": sum(1 for c in vetted_candidates if c["veto"]["verdict"] == "SURVIVING_CANDIDATE"),
            "surviving_after_veto_tier2": sum(1 for c in vetted_candidates if c["tier2_pion"] and c["veto"]["verdict"] == "SURVIVING_CANDIDATE"),
        },
        "null_comparison_indep_2000": {
            "all_unassoc": compare_entry(n_all, null_indep["all_matches"]),
            "low_b_lt10": compare_entry(n_lowb, null_indep["all_lowb"]),
            "high_b_ge10": compare_entry(n_highb, null_indep["all_highb"]),
            "tier1": compare_entry(len(t1_matches), null_indep["tier1_matches"]),
            "tier2": compare_entry(len(t2_matches), null_indep["tier2_matches"]),
            "tier1_clean": compare_entry(len(t1_clean), null_indep["tier1_clean"]),
            "tier2_clean": compare_entry(len(t2_clean), null_indep["tier2_clean"]),
        },
        "null_comparison_solid_500": {
            "all_unassoc": compare_entry(n_all, null_solid["all_matches"]),
            "tier1": compare_entry(len(t1_matches), null_solid["tier1_matches"]),
            "tier2": compare_entry(len(t2_matches), null_solid["tier2_matches"]),
        },
        "vetted_tier1_candidates": vetted_candidates,
    }

    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_json).write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

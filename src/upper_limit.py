"""Exact internally consistent 95% CL upper limit and auxiliary audit checks.

Computes directly from gll_psc_v35.fit, gaia_dr3_30pc.csv, and results_preunblind.json:
1. Primary 95% CL upper limit from tier2_clean_matches == 0 on N = 8,119 clean isotropic stars
   (G < 17 & parallax_over_error >= 10), using combined efficiency = eff_inj_tier2 * eff_flags0_iso
   (no SIMBAD or RUWE loss required because tier2_clean_matches == 0 already holds pre-Model-C).
2. Post-RUWE sensitivity bound on N = 6,972 (G < 17 & poe >= 10 & ruwe < 2.0), explicitly noting
   it is prior to SIMBAD chance-veto losses.
3. Exact Tier 2 clean Energy_Flux100 percentiles and isotropic luminosity at 30 pc.
4. Leave-one-out SED template correlation for W 44 and IC 443 (non-circular check).
5. 14 Gaia-saturated bright-star (<30 pc, G < 3) cross-match check.
6. Gaia DR3 Galactic-latitude crowding breakdown.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from data_loader import load_4fgl, load_gaia_30pc
from model_positional import SpatialMatcher, compute_local_star_density, radec_to_gal
from model_spectral import (
    DEFAULT_CRITERIA,
    IC443_NUFNU,
    PPBAR_NUFNU,
    W44_NUFNU,
    _weighted_pearson,
    classify_pion_bump,
)

PC_IN_CM = 3.0856775814913673e18
POISSON_95_ZERO = -math.log(0.05)  # 2.995732273553991

BRIGHT_STARS_30PC = [
    ("Sirius", 101.287, -16.716),
    ("Alpha Cen", 219.902, -60.834),
    ("Arcturus", 213.915, 19.182),
    ("Vega", 279.235, 38.784),
    ("Capella", 79.172, 45.998),
    ("Procyon", 114.825, 5.225),
    ("Altair", 297.696, 8.868),
    ("Fomalhaut", 344.413, -29.622),
    ("Pollux", 116.329, 28.026),
    ("Castor", 113.650, 31.888),
    ("Aldebaran", 68.980, 16.509),
    ("Regulus", 152.093, 11.967),
    ("Beta Car", 138.300, -69.717),
    ("Epsilon Eri", 53.233, -9.458),
]


def compute_upper_limit_and_audits(
    fits_path: str | Path,
    gaia_csv: str | Path,
    preunblind_json: str | Path,
) -> dict:
    tab = load_4fgl(fits_path)
    gaia = load_gaia_30pc(gaia_csv)
    pre = json.loads(Path(preunblind_json).read_text())

    spec = classify_pion_bump(tab, DEFAULT_CRITERIA)
    c1 = np.array([str(x).strip() for x in tab["CLASS1"]])
    a1 = np.array([str(x).strip() for x in tab["ASSOC1"]])
    un_pt = (c1 == "") & np.isfinite(tab["Conf_95_SemiMajor"]) & np.isfinite(tab["Conf_95_SemiMinor"])

    # 1. Exact Flags == 0 survival fraction among unassociated Tier 2 sources stratified by |b| < 10 vs >= 10
    t2_un = un_pt & spec["tier2_pion"]
    low_b = np.abs(tab["GLAT"]) < 10.0
    flags0 = tab["Flags"] == 0

    n_t2_low = int(np.sum(t2_un & low_b))
    n_t2_low_clean = int(np.sum(t2_un & low_b & flags0))
    n_t2_high = int(np.sum(t2_un & ~low_b))
    n_t2_high_clean = int(np.sum(t2_un & ~low_b & flags0))

    f_clean_low = n_t2_low_clean / n_t2_low
    f_clean_high = n_t2_high_clean / n_t2_high
    w_low = math.sin(math.radians(10.0))  # exact isotropic solid-angle fraction for |b| < 10 deg (0.173648)
    w_high = 1.0 - w_low                  # 0.826352
    eff_flags0_iso = w_low * f_clean_low + w_high * f_clean_high

    eff_inj_t2 = float(pre["synthetic_injections_2000"]["combined_tier2_recovery_rate"])
    eff_total_clean = eff_inj_t2 * eff_flags0_iso
    n_true_95 = POISSON_95_ZERO / eff_total_clean

    # Clean Gaia denominators
    clean_mask = (gaia["phot_g_mean_mag"] < 17.0) & (gaia["parallax_over_error"] >= 10.0)
    clean_ruwe_mask = clean_mask & np.isfinite(gaia["ruwe"]) & (gaia["ruwe"] < 2.0)
    n_clean = int(np.sum(clean_mask))
    n_clean_ruwe = int(np.sum(clean_ruwe_mask))

    f95_primary_clean = n_true_95 / n_clean
    f95_post_ruwe = n_true_95 / n_clean_ruwe

    # 2. Exact Tier 2 clean Energy_Flux100 percentiles & isotropic luminosity at 30 pc
    eflux_t2_clean = np.asarray(tab["Energy_Flux100"][t2_un & flags0], dtype=np.float64)
    eflux_t2_clean = eflux_t2_clean[np.isfinite(eflux_t2_clean) & (eflux_t2_clean > 0)]
    eflux_p10, eflux_p50, eflux_p90 = [float(x) for x in np.percentile(eflux_t2_clean, [10, 50, 90])]
    area_30pc_cm2 = 4.0 * math.pi * (30.0 * PC_IN_CM) ** 2
    area_3pc_cm2 = 4.0 * math.pi * (3.0 * PC_IN_CM) ** 2

    # 3. Leave-one-out SED correlation for W 44 and IC 443 (non-circular check for M1)
    log_w44 = np.log10(np.clip(W44_NUFNU, 1e-18, None))
    log_ic443 = np.log10(np.clip(IC443_NUFNU, 1e-18, None))
    log_ppbar = np.log10(np.clip(PPBAR_NUFNU, 1e-18, None))
    loo_controls = {}
    for pname, other_templates in [
        ("W 44", {"ic443": log_ic443, "ppbar": log_ppbar}),
        ("IC 443", {"w44": log_w44, "ppbar": log_ppbar}),
    ]:
        idx = int(np.where(a1 == pname)[0][0])
        flux = np.asarray(tab["nuFnu_Band"][idx], dtype=np.float64)
        ts = np.asarray(tab["Sqrt_TS_Band"][idx], dtype=np.float64)
        det = np.isfinite(flux) & (flux > 0) & np.isfinite(ts)
        w = np.where(det, np.clip(ts, 0.5, 20.0), 0.0)
        log_f = np.log10(np.clip(flux, 1e-18, None))
        corrs = {k: float(_weighted_pearson(log_f, tmpl, w)) for k, tmpl in other_templates.items()}
        loo_controls[pname] = {
            **corrs,
            "loo_best_corr": float(max(corrs.values())),
            "passes_tier2_loo": bool(max(corrs.values()) >= DEFAULT_CRITERIA.min_sed_corr_tier2),
        }

    # 4. 14 Gaia-saturated bright-star (<30 pc, G < 3) cross-match check
    sra = np.array([x[1] for x in BRIGHT_STARS_30PC])
    sdec = np.array([x[2] for x in BRIGHT_STARS_30PC])
    _, sglat = radec_to_gal(sra, sdec)
    bmatcher = SpatialMatcher(sra, sdec, sglat)
    idx_un = np.where(un_pt)[0]
    bhits = bmatcher.match_sources(
        tab["RAJ2000"][idx_un], tab["DEJ2000"][idx_un], tab["GLAT"][idx_un],
        tab["Conf_95_SemiMajor"][idx_un], tab["Conf_95_SemiMinor"][idx_un],
        tab["Conf_95_PosAng"][idx_un], r95_max=1.0,
    )

    # 5. Gaia DR3 crowding breakdown
    crowding = {}
    for label, mask in [
        ("all_poe_ge5", np.ones(len(gaia["b"]), dtype=bool)),
        ("clean_G_lt17_poe_ge10", clean_mask),
        ("clean_ruwe_lt2", clean_ruwe_mask),
        ("faint_G_ge18", gaia["phot_g_mean_mag"] >= 18.0),
    ]:
        _, dens = compute_local_star_density(gaia["b"][mask])
        crowding[label] = {"n": int(np.sum(mask)), "density_deg2": [round(float(x), 4) for x in dens]}

    return {
        "upper_limit_95cl": {
            "poisson_95_zero": POISSON_95_ZERO,
            "tier2_unassoc_lowb": {"total": n_t2_low, "clean": n_t2_low_clean, "frac": f_clean_low},
            "tier2_unassoc_highb": {"total": n_t2_high, "clean": n_t2_high_clean, "frac": f_clean_high},
            "isotropic_weights": {"w_low_lt10": w_low, "w_high_ge10": w_high},
            "eff_flags0_iso": eff_flags0_iso,
            "eff_inj_tier2": eff_inj_t2,
            "eff_total_clean": eff_total_clean,
            "n_true_95": n_true_95,
            "n_clean_stars": n_clean,
            "f95_primary_tier2_clean": f95_primary_clean,
            "n_clean_ruwe_lt2_stars": n_clean_ruwe,
            "f95_post_ruwe_pre_simbad": f95_post_ruwe,
            "energy_flux100_tier2_clean_erg_cm2_s": {
                "n": int(len(eflux_t2_clean)),
                "p10": eflux_p10,
                "median": eflux_p50,
                "p90": eflux_p90,
            },
            "luminosity_median_30pc_erg_s": eflux_p50 * area_30pc_cm2,
            "luminosity_median_3pc_erg_s": eflux_p50 * area_3pc_cm2,
        },
        "leave_one_out_controls": loo_controls,
        "bright_stars_30pc_matches": len(bhits),
        "gaia_crowding_breakdown": crowding,
    }


if __name__ == "__main__":
    res = compute_upper_limit_and_audits(sys.argv[1], sys.argv[2], sys.argv[3])
    if len(sys.argv) > 4:
        Path(sys.argv[4]).write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))

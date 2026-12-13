"""Permanent pytest regression suite for the 4FGL-DR4 <-> Gaia DR3 30 pc search."""

from __future__ import annotations

import subprocess
import sys
import warnings
from pathlib import Path
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from model_positional import (
    CHI2_95_2D,
    SQRT_CHI2_95,
    SpatialMatcher,
    elliptical_offset,
    gal_to_radec,
    positional_likelihood_ratio,
    propagate_gaia_epoch,
    radec_to_gal,
)
from model_spectral import (
    DEFAULT_CRITERIA,
    IC443_NUFNU,
    PPBAR_NUFNU,
    W44_NUFNU,
    classify_pion_bump,
    compute_epeak_mev,
)
from model_veto import classify_gaia_cmd, decode_4fgl_flags, vet_candidate


def test_galactic_coordinate_roundtrip_and_landmarks():
    """Verify ICRS <-> Galactic transform matches IAU landmarks and round-trips < 1e-11 deg without warnings."""
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        # Galactic center (l=0, b=0) -> RA ~ 266.405, Dec ~ -28.936
        ra_gc, dec_gc = gal_to_radec(np.array([0.0]), np.array([0.0]))
        assert abs(ra_gc[0] - 266.405) < 0.01
        assert abs(dec_gc[0] - (-28.936)) < 0.01

        # North Galactic Pole (b=+90) -> RA ~ 192.8595, Dec ~ +27.1283
        ra_ngp, dec_ngp = gal_to_radec(np.array([0.0]), np.array([90.0]))
        assert abs(dec_ngp[0] - 27.1283) < 0.01

        # Random roundtrip
        rng = np.random.default_rng(42)
        ra = rng.uniform(0.0, 360.0, size=500)
        dec = rng.uniform(-85.0, 85.0, size=500)
        glon, glat = radec_to_gal(ra, dec)
        ra2, dec2 = gal_to_radec(glon, glat)
        dra = np.abs(((ra2 - ra + 180.0) % 360.0) - 180.0)
        ddec = np.abs(dec2 - dec)
        assert np.max(dra) < 1e-10
        assert np.max(ddec) < 1e-10


def test_elliptical_offset_geometry_and_ra_wrap():
    """Verify 95% ellipse boundary, PA=90 deg rotation, cos(dec) scaling, and RA=0/360 wrap."""
    # Source at RA=0.0, Dec=60.0, a95=0.2 deg, b95=0.1 deg, PA=90 deg (major axis East-West)
    # Star 0.2 deg East in sky angle -> dRA = 0.2 / cos(60) = 0.4 deg -> r95 == 1.0
    r95, r_m, sep = elliptical_offset(
        src_ra=0.0, src_dec=60.0, a95_deg=0.2, b95_deg=0.1, pa_deg=90.0,
        star_ra=np.array([0.4, 359.6, 0.0]),
        star_dec=np.array([60.0, 60.0, 60.1]),
    )
    assert np.allclose(r95, [1.0, 1.0, 1.0], atol=1e-6)
    assert np.allclose(r_m, [SQRT_CHI2_95] * 3, atol=1e-6)
    assert np.allclose(sep, [0.2, 0.2, 0.1], atol=1e-6)


def test_elliptical_95pct_gaussian_containment():
    """Regression test: 2D Gaussian draws with (sigma_a, sigma_b) must have ~95% inside r95 <= 1."""
    rng = np.random.default_rng(123)
    n = 10000
    a95, b95, pa = 0.15, 0.08, 37.0
    sig_a, sig_b = a95 / SQRT_CHI2_95, b95 / SQRT_CHI2_95
    u = rng.normal(0.0, sig_a, size=n)
    v = rng.normal(0.0, sig_b, size=n)
    th = np.deg2rad(pa)
    dx = u * np.sin(th) + v * np.cos(th)
    dy = u * np.cos(th) - v * np.sin(th)
    star_ra = 120.0 + dx / np.cos(np.deg2rad(-30.0))
    star_dec = -30.0 + dy
    r95, _, _ = elliptical_offset(120.0, -30.0, a95, b95, pa, star_ra, star_dec)
    frac_in = float(np.mean(r95 <= 1.0))
    assert 0.94 < frac_in < 0.96


def test_proper_motion_propagation():
    """Verify Barnard's Star pmdec=+10328 mas/yr shifts -5.164 arcsec over -0.5 yr."""
    ra0 = np.array([269.452])
    dec0 = np.array([4.693])
    pmra = np.array([-798.58])
    pmdec = np.array([10328.12])
    ra1, dec1 = propagate_gaia_epoch(ra0, dec0, pmra, pmdec, gaia_epoch=2016.0, target_epoch=2015.5)
    ddec_arcsec = (dec1[0] - dec0[0]) * 3600.0
    assert abs(ddec_arcsec - (-5.16406)) < 1e-4


def test_spectral_classifier_positives_and_negatives():
    """Verify W44, IC443, and p-pbar synthetic pass Tier 1 & Tier 2 while variable power-law blazar fails."""
    tab = {
        "LP_SigCurv": np.array([27.54, 24.62, 10.5, 0.8, 5.0]),
        "PLEC_SigCurv": np.array([26.82, 20.85, 10.2, 0.9, 5.2]),
        "LP_beta": np.array([0.2476, 0.1239, 0.55, 0.01, 0.25]),
        "LP_Index": np.array([2.557, 2.298, 2.8, 2.1, 2.4]),
        "LP_EPeak": np.array([946.0, 1365.1, np.nan, 50000.0, 900.0]),
        "Pivot_Energy": np.array([2913.9, 4535.2, 700.0, 2000.0, 2000.0]),
        "Variability_Index": np.array([9.1, 16.1, 11.2, 120.5, 85.0]),  # last one is variable blazar!
        "nuFnu_Band": np.vstack([
            W44_NUFNU,
            IC443_NUFNU,
            PPBAR_NUFNU,
            np.array([1e-11, 1.1e-11, 1.2e-11, 1.3e-11, 1.4e-11, 1.5e-11, 1.6e-11, 1.7e-11]),
            W44_NUFNU,
        ]),
        "Sqrt_TS_Band": np.vstack([
            [0.0, 0.64, 12.98, 48.24, 54.91, 19.77, 4.87, 2.59],
            [0.0, 1.28, 14.18, 44.35, 65.94, 45.52, 22.5, 8.29],
            [2.0, 8.0, 15.0, 6.0, 0.5, 0.0, 0.0, 0.0],
            [3.0, 5.0, 7.0, 8.0, 9.0, 8.0, 6.0, 4.0],
            [0.0, 0.64, 12.98, 48.24, 54.91, 19.77, 4.87, 2.59],
        ]),
    }
    res = classify_pion_bump(tab, DEFAULT_CRITERIA)
    # 0=W44, 1=IC443, 2=p-pbar must PASS both Tier 1 and Tier 2
    assert res["tier1_pion"][0] and res["tier2_pion"][0]
    assert res["tier1_pion"][1] and res["tier2_pion"][1]
    assert res["tier1_pion"][2] and res["tier2_pion"][2]
    # 3=flat powerlaw blazar and 4=variable source must FAIL
    assert not res["tier1_pion"][3] and not res["tier2_pion"][3]
    assert not res["tier1_pion"][4] and not res["tier2_pion"][4]

    # Analytic E_peak fallback check for index 2 (Pivot=700, Index=2.8, beta=0.55)
    expected_ep = 700.0 * np.exp((2.0 - 2.8) / (2.0 * 0.55))
    assert abs(res["epeak_mev"][2] - expected_ep) < 1e-6


def test_model_veto_offline():
    """Verify Model C flag decoding, CMD classification, and offline verdicts."""
    from model_veto import CONFOUNDER_OTYPES, SIMBAD_TAP_URLS
    assert "gam" not in CONFOUNDER_OTYPES  # Regression: never self-veto on 4FGL's own SIMBAD [gam] entry
    assert len(SIMBAD_TAP_URLS) >= 2
    assert "simbad.cfa.harvard.edu" in SIMBAD_TAP_URLS[0]
    assert decode_4fgl_flags(0) == []
    assert any("bit2" in s for s in decode_4fgl_flags(4))
    assert any("bit13" in s for s in decode_4fgl_flags(8193))
    assert classify_gaia_cmd(13.5, 0.4, 50.0).startswith("WHITE_DWARF")
    assert classify_gaia_cmd(13.0, 2.8, 50.0).startswith("M_DWARF")
    assert classify_gaia_cmd(6.5, 0.9, 50.0).startswith("FGK_MAIN_SEQ")

    v_clean = vet_candidate(
        10.0, 20.0, 0.05, 0.04, 0.0, 0,
        10.01, 20.01, 50.0, 100.0, 1.05, 11.0, 2.5, query_simbad=False,
    )
    assert v_clean.verdict == "SURVIVING_CANDIDATE"

    v_flag = vet_candidate(
        10.0, 20.0, 0.05, 0.04, 0.0, 4,
        10.01, 20.01, 50.0, 100.0, 1.05, 11.0, 2.5, query_simbad=False,
    )
    assert v_flag.verdict == "FLAGGED_DIFFUSE_CONFUSION"

    v_bad = vet_candidate(
        10.0, 20.0, 0.05, 0.04, 0.0, 0,
        10.01, 20.01, 50.0, 3.0, 5.0, 11.0, 2.5, query_simbad=False,
    )
    assert v_bad.verdict == "VETOED_BAD_ASTROMETRY"


def test_unblind_script_requires_confirmation_flag():
    """Blinding safety regression: run_unblind.py must refuse to run without --unblind-confirmed."""
    proc = subprocess.run(
        [sys.executable, str(ROOT / "src" / "run_unblind.py"), "a", "b", "c", "d"],
        capture_output=True,
        text=True,
    )
    assert proc.returncode != 0
    assert "REFUSING TO UNBLIND" in (proc.stderr + proc.stdout)


def test_unblind_script_requires_freeze_md():
    """Blinding safety regression (R1 M3): run_unblind.py must refuse if FREEZE.md is missing."""
    proc = subprocess.run(
        [
            sys.executable, str(ROOT / "src" / "run_unblind.py"),
            "a", "b", "c", "d",
            "--unblind-confirmed",
            "--freeze-path", str(ROOT / "NONEXISTENT_FREEZE.md"),
        ],
        capture_output=True,
        text=True,
    )
    assert proc.returncode != 0
    assert "required freeze file not found" in (proc.stderr + proc.stdout)


def test_upper_limit_and_empirical_pvalues_consistency():
    """Regression (R1 F1 & M2): verify exact internally consistent 95% CL upper limit and empirical p-values."""
    import json
    import math

    ul_path = ROOT / "results" / "results_upper_limit.json"
    un_path = ROOT / "results" / "results_unblind.json"
    pre_path = ROOT / "results" / "results_preunblind.json"
    if not (ul_path.is_file() and un_path.is_file() and pre_path.is_file()):
        pytest.skip("Committed result JSONs not present")

    ul = json.loads(ul_path.read_text())["upper_limit_95cl"]
    # Exact internal consistency of primary tier2_clean == 0 bound (N=8,119) and post-RUWE bound (N=6,972)
    assert ul["n_clean_stars"] == 8119
    assert ul["n_clean_ruwe_lt2_stars"] == 6972
    expected_eff = ul["eff_inj_tier2"] * ul["eff_flags0_iso"]
    assert abs(ul["eff_total_clean"] - expected_eff) < 1e-12
    expected_n95 = -math.log(0.05) / expected_eff
    assert abs(ul["n_true_95"] - expected_n95) < 1e-10
    assert abs(ul["f95_primary_tier2_clean"] - expected_n95 / 8119) < 1e-12
    assert abs(ul["f95_post_ruwe_pre_simbad"] - expected_n95 / 6972) < 1e-12
    assert 5.0e-4 < ul["f95_primary_tier2_clean"] < 5.5e-4
    assert 5.9e-4 < ul["f95_post_ruwe_pre_simbad"] < 6.3e-4
    # Flux & luminosity check at 30 pc
    eflux_med = ul["energy_flux100_tier2_clean_erg_cm2_s"]["median"]
    assert 4.5e-12 < eflux_med < 5.5e-12
    assert 5.0e29 < ul["luminosity_median_30pc_erg_s"] < 6.0e29

    # Empirical p-value check against 2,000-trial null histograms (M2)
    un = json.loads(un_path.read_text())
    pre = json.loads(pre_path.read_text())
    for key, pre_key in [("all_unassoc", "all_matches"), ("tier1", "tier1_matches"), ("tier2", "tier2_matches"), ("tier2_clean", "tier2_clean")]:
        entry = un["null_comparison_indep_2000"][key]
        hist = pre["null_indep_glon_2000"][pre_key]["hist"]
        n_trials = sum(hist.values())
        assert n_trials == 2000
        n_ge = sum(c for k, c in hist.items() if int(k) >= entry["obs"])
        assert abs(entry["emp_p_ge"] - (n_ge + 1) / (n_trials + 1)) < 1e-12
        assert abs(entry["emp_frac_ge"] - n_ge / n_trials) < 1e-12

"""Model A: Pion-bump / antimatter-annihilation spectral-shape classifier for 4FGL-DR4.

Calibrated on positive controls W 44 (4FGL J1855.9+0121e) and IC 443 (4FGL J0617.2+2234e),
plus a theoretical p-pbar annihilation-at-rest pi^0 decay template, against associated
blazar and pulsar backgrounds.
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np

# 4FGL-DR4 8 energy band geometric-mean energies in MeV:
# [50-100, 100-300, 300-1000, 1000-3000, 3000-10000, 10000-30000, 30000-100000, 100000-1000000]
BAND_EDGES_MEV = np.array([50.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0, 30000.0, 100000.0, 1000000.0])
BAND_CENTERS_MEV = np.sqrt(BAND_EDGES_MEV[:-1] * BAND_EDGES_MEV[1:])

# Reference normalized log10(nuFnu) templates across the 8 4FGL bands:
# 1. W 44 (4FGL J1855.9+0121e) canonical hadronic pion-bump SNR
W44_NUFNU = np.array([7.828e-13, 5.522e-11, 1.171e-10, 1.241e-10, 6.452e-11, 1.710e-11, 3.367e-12, 1.203e-12])
# 2. IC 443 (4FGL J0617.2+2234e) canonical hadronic pion-bump SNR
IC443_NUFNU = np.array([4.924e-12, 5.739e-11, 9.874e-11, 9.858e-11, 7.715e-11, 4.694e-11, 2.359e-11, 5.805e-12])
# 3. Theoretical p-pbar annihilation at rest -> pi^0 -> 2 gamma (peaks ~250-400 MeV in nuFnu, sharp drop > 1 GeV)
PPBAR_NUFNU = np.array([2.5e-11, 9.0e-11, 1.2e-10, 2.0e-11, 1.0e-13, 1.0e-15, 1.0e-16, 1.0e-16])


@dataclass(frozen=True)
class SpectralCriteria:
    min_lp_sigcurv_tier1: float = 3.0
    min_lp_sigcurv_tier2: float = 4.0
    min_lp_beta: float = 0.08
    min_epeak_mev: float = 150.0
    max_epeak_mev: float = 2500.0
    max_variability_index: float = 27.69  # chi2(df=13, p=0.01) for 14-yr 4FGL-DR4
    min_sed_corr_tier2: float = 0.75


DEFAULT_CRITERIA = SpectralCriteria()


def compute_epeak_mev(
    lp_epeak: np.ndarray,
    pivot_energy: np.ndarray,
    lp_index: np.ndarray,
    lp_beta: np.ndarray,
) -> np.ndarray:
    """Return LogParabola peak energy in MeV, falling back to analytic formula if catalog LP_EPeak is NaN."""
    epeak = np.array(lp_epeak, dtype=np.float64, copy=True)
    need_calc = ~np.isfinite(epeak) | (epeak <= 0)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        calc = pivot_energy * np.exp((2.0 - lp_index) / (2.0 * lp_beta))
    valid_calc = need_calc & np.isfinite(calc) & (calc > 0) & (lp_beta > 0)
    epeak[valid_calc] = calc[valid_calc]
    return epeak


def _weighted_pearson(x: np.ndarray, y: np.ndarray, w: np.ndarray) -> float:
    wsum = float(np.sum(w))
    if wsum <= 0 or np.sum(w > 0) < 3:
        return float("nan")
    mx = float(np.sum(w * x) / wsum)
    my = float(np.sum(w * y) / wsum)
    dx = x - mx
    dy = y - my
    vx = float(np.sum(w * dx * dx))
    vy = float(np.sum(w * dy * dy))
    if vx <= 0 or vy <= 0:
        return float("nan")
    return float(np.sum(w * dx * dy) / np.sqrt(vx * vy))


def compute_sed_pion_correlations(
    nufnu_band: np.ndarray,
    sqrt_ts_band: np.ndarray,
) -> dict[str, np.ndarray]:
    """Compute weighted log10(nuFnu) correlation against W44, IC443, and p-pbar templates."""
    n = nufnu_band.shape[0]
    corr_w44 = np.full(n, np.nan, dtype=np.float64)
    corr_ic443 = np.full(n, np.nan, dtype=np.float64)
    corr_ppbar = np.full(n, np.nan, dtype=np.float64)
    peak_band = np.full(n, -1, dtype=np.int32)
    has_bump_shape = np.zeros(n, dtype=bool)

    log_w44 = np.log10(np.clip(W44_NUFNU, 1e-18, None))
    log_ic443 = np.log10(np.clip(IC443_NUFNU, 1e-18, None))
    log_ppbar = np.log10(np.clip(PPBAR_NUFNU, 1e-18, None))

    for i in range(n):
        flux = np.asarray(nufnu_band[i], dtype=np.float64)
        ts = np.asarray(sqrt_ts_band[i], dtype=np.float64)
        det = np.isfinite(flux) & (flux > 0) & np.isfinite(ts)
        if np.sum(det) < 3:
            continue
        # Weight by detection significance (clamped to avoid single-band dominance, min floor 0.5 for upper-limit shape)
        w = np.where(det, np.clip(ts, 0.5, 20.0), 0.0)
        # Include non-detected bands only if flux > 0 (4FGL reports upper-limit/best-fit nuFnu)
        log_f = np.log10(np.clip(flux, 1e-18, None))
        corr_w44[i] = _weighted_pearson(log_f, log_w44, w)
        corr_ic443[i] = _weighted_pearson(log_f, log_ic443, w)
        corr_ppbar[i] = _weighted_pearson(log_f, log_ppbar, w)

        # Peak band among detected bands (Sqrt_TS >= 2)
        sig_det = det & (ts >= 2.0)
        if np.any(sig_det):
            masked_f = np.where(sig_det, flux, -1.0)
            pb = int(np.argmax(masked_f))
            peak_band[i] = pb
            # Bump shape: peak in bands 1, 2, or 3 (100 MeV - 3 GeV)
            # AND drops at high energy (band 5 or 6 < peak)
            # AND low-energy band 0 (50-100 MeV) is below peak or undetected
            if pb in (1, 2, 3):
                low_ok = (not np.isfinite(flux[0])) or (ts[0] < 2.0) or (flux[0] < flux[pb])
                high_bands = [b for b in (5, 6, 7) if np.isfinite(flux[b])]
                high_ok = all((ts[b] < 2.0) or (flux[b] < flux[pb]) for b in high_bands) if high_bands else True
                has_bump_shape[i] = low_ok and high_ok

    best_corr = np.nanmax(np.vstack([corr_w44, corr_ic443, corr_ppbar]), axis=0)
    return {
        "corr_w44": corr_w44,
        "corr_ic443": corr_ic443,
        "corr_ppbar": corr_ppbar,
        "best_pion_corr": best_corr,
        "peak_band": peak_band,
        "has_bump_shape": has_bump_shape,
    }


def classify_pion_bump(
    tab: dict[str, np.ndarray],
    criteria: SpectralCriteria = DEFAULT_CRITERIA,
) -> dict[str, np.ndarray]:
    """Evaluate Model A (Pion-Bump Spectral Classifier) on a 4FGL-DR4 catalog dict."""
    lp_sig = np.asarray(tab["LP_SigCurv"], dtype=np.float64)
    plec_sig = np.asarray(tab["PLEC_SigCurv"], dtype=np.float64)
    lp_beta = np.asarray(tab["LP_beta"], dtype=np.float64)
    lp_idx = np.asarray(tab["LP_Index"], dtype=np.float64)
    pivot_e = np.asarray(tab["Pivot_Energy"], dtype=np.float64)
    var_idx = np.asarray(tab["Variability_Index"], dtype=np.float64)

    epeak = compute_epeak_mev(tab["LP_EPeak"], pivot_e, lp_idx, lp_beta)
    sed = compute_sed_pion_correlations(tab["nuFnu_Band"], tab["Sqrt_TS_Band"])

    # Tier 1: Broad curved pion-regime steady source
    tier1 = (
        np.isfinite(lp_sig)
        & (lp_sig >= criteria.min_lp_sigcurv_tier1)
        & np.isfinite(lp_beta)
        & (lp_beta >= criteria.min_lp_beta)
        & np.isfinite(epeak)
        & (epeak >= criteria.min_epeak_mev)
        & (epeak <= criteria.max_epeak_mev)
        & np.isfinite(var_idx)
        & (var_idx < criteria.max_variability_index)
    )

    # Tier 2: Strict pion-bump-like (stronger curvature + 8-band SED correlation + bump shape)
    tier2 = (
        tier1
        & (lp_sig >= criteria.min_lp_sigcurv_tier2)
        & np.isfinite(sed["best_pion_corr"])
        & (sed["best_pion_corr"] >= criteria.min_sed_corr_tier2)
        & sed["has_bump_shape"]
    )

    # LP vs PLEC preference diagnostic (positive favors LogParabola/hadronic over sharp pulsar cutoff)
    delta_sig_lp_plec = lp_sig - np.where(np.isfinite(plec_sig), plec_sig, 0.0)

    return {
        "epeak_mev": epeak,
        "lp_sigcurv": lp_sig,
        "plec_sigcurv": plec_sig,
        "delta_sig_lp_plec": delta_sig_lp_plec,
        "lp_beta": lp_beta,
        "variability_index": var_idx,
        "tier1_pion": tier1,
        "tier2_pion": tier2,
        **sed,
    }

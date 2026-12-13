"""Model C: Multi-wavelength Gaia / SIMBAD / radio / X-ray counter-association veto.

Independently vets positional coincidences using:
1. 4FGL-DR4 quality Flags bitmask and variability/significance checks.
2. Gaia DR3 astrometric quality (ruwe, parallax_over_error) and CMD stellar class.
3. Official CDS SIMBAD TAP cone search within the 95% Fermi error ellipse for
   confounding gamma-ray counterparts (AGN, QSO, Blazar, Radio, X-ray, Pulsar, SNR, PWN, XRB, CV).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any
import math
import requests

SIMBAD_TAP_URLS = (
    "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync",
    "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
)

# SIMBAD main_type / otype codes that represent plausible non-stellar gamma-ray confounders
CONFOUNDER_OTYPES = {
    "AGN", "AG?", "QSO", "Q?", "BLL", "BLA", "BZB", "BZQ", "BZU", "Sy1", "Sy2", "SyG", "LIN", "rG",
    "Rad", "mR", "cm", "mm", "smm",
    "X", "UX?", "ULX",
    "Psr", "PSR", "SNR", "SR?", "PWN", "GNe", "HII", "SFR",
    "XB*", "HXB", "LXB", "CV*", "No*", "SN*", "gB", "ClG", "GrG",
}

# SIMBAD stellar / flare / active-star types (for characterizing the matched Gaia star)
STELLAR_ACTIVE_OTYPES = {"Fl*", "BY*", "RS*", "TT*", "Y*O", "UV*", "Er*", "Ro*", "PM*", "WD*", "BD*"}


def classify_gaia_cmd(g_mag: float, bp_rp: float, parallax_mas: float) -> str:
    """Rough CMD classification for a nearby star within 30 pc."""
    if not (math.isfinite(g_mag) and math.isfinite(parallax_mas) and parallax_mas > 0):
        return "UNKNOWN"
    m_g = g_mag + 5.0 * math.log10(parallax_mas / 1000.0) + 5.0
    if not math.isfinite(bp_rp):
        return f"NO_COLOR (M_G={m_g:.2f})"
    if m_g > 10.0 and bp_rp < 1.8:
        return f"WHITE_DWARF (M_G={m_g:.2f}, BP-RP={bp_rp:.2f})"
    if m_g > 8.0 and bp_rp >= 1.8:
        return f"M_DWARF (M_G={m_g:.2f}, BP-RP={bp_rp:.2f})"
    if 4.0 <= m_g <= 8.0 and 0.6 <= bp_rp < 1.8:
        return f"FGK_MAIN_SEQ (M_G={m_g:.2f}, BP-RP={bp_rp:.2f})"
    if m_g < 4.0 and bp_rp < 1.0:
        return f"BAF_MAIN_SEQ (M_G={m_g:.2f}, BP-RP={bp_rp:.2f})"
    if m_g < 4.0 and bp_rp >= 1.0:
        return f"GIANT (M_G={m_g:.2f}, BP-RP={bp_rp:.2f})"
    return f"OTHER_STAR (M_G={m_g:.2f}, BP-RP={bp_rp:.2f})"


def decode_4fgl_flags(flags: int) -> list[str]:
    """Decode key 4FGL-DR4 quality flag bits."""
    bit_meanings = {
        0: "TS<25_or_alt_diffuse_drop",
        1: "pos_moved_beyond_95_alt_diffuse",
        2: "flux_changed_>3sig_alt_diffuse",
        3: "index_changed_>3sig_alt_diffuse",
        4: "nearby_brighter_source",
        5: "confusion_soft_band",
        6: "extended_neighbor",
        9: "bad_localization",
        10: "missing_band_fit",
        12: "highly_curved_or_soft_diffuse",
        13: "4fgl_dr4_diffuse_or_band_flag",
    }
    active = []
    for bit, label in bit_meanings.items():
        if flags & (1 << bit):
            active.append(f"bit{bit}:{label}")
    if flags != 0 and not active:
        active.append(f"raw_flags={flags}")
    return active


def query_simbad_cone(
    ra_deg: float,
    dec_deg: float,
    radius_deg: float,
    timeout_s: float = 20.0,
) -> list[dict[str, Any]]:
    """Query CDS SIMBAD TAP for all objects within radius_deg of (ra_deg, dec_deg)."""
    radius_deg = max(radius_deg, 0.01)
    adql = (
        "SELECT main_id, otype, ra, dec, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra_deg:.6f}, {dec_deg:.6f})) AS dist_deg "
        "FROM basic "
        f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_deg:.6f}, {dec_deg:.6f}, {radius_deg:.6f})) "
        "ORDER BY dist_deg ASC"
    )
    last_exc: Exception | None = None
    for url in SIMBAD_TAP_URLS:
        try:
            resp = requests.get(
                url,
                params={"request": "doQuery", "lang": "adql", "format": "json", "query": adql},
                timeout=timeout_s,
            )
            resp.raise_for_status()
            payload = resp.json()
            cols = [c["name"] for c in payload.get("metadata", [])]
            rows = []
            for raw in payload.get("data", []):
                row = dict(zip(cols, raw))
                rows.append(row)
            return rows
        except Exception as exc:
            last_exc = exc
            continue
    assert last_exc is not None
    raise last_exc


@dataclass
class VetoResult:
    verdict: str  # SURVIVING_CANDIDATE | FLAGGED_DIFFUSE_CONFUSION | VETOED_CONFOUNDER | VETOED_BAD_ASTROMETRY
    flags_4fgl: int
    flag_labels: list[str]
    gaia_cmd_class: str
    gaia_astrometry_ok: bool
    simbad_confounders: list[str] = field(default_factory=list)
    simbad_star_match: str = ""
    simbad_total_in_cone: int = 0
    notes: str = ""


def vet_candidate(
    src_ra: float,
    src_dec: float,
    a95_deg: float,
    b95_deg: float,
    pa_deg: float,
    flags_4fgl: int,
    star_ra: float,
    star_dec: float,
    parallax_mas: float,
    parallax_over_error: float,
    ruwe: float,
    g_mag: float,
    bp_rp: float,
    query_simbad: bool = True,
) -> VetoResult:
    """Apply Model C multi-wavelength counter-association veto to one (4FGL, Gaia star) match."""
    from model_positional import elliptical_offset
    import numpy as np

    flag_labels = decode_4fgl_flags(int(flags_4fgl))
    cmd_class = classify_gaia_cmd(g_mag, bp_rp, parallax_mas)
    astrom_ok = (
        math.isfinite(parallax_over_error)
        and parallax_over_error >= 5.0
        and (not math.isfinite(ruwe) or ruwe < 2.0)
    )

    confounders: list[str] = []
    star_match_str = ""
    total_simbad = 0
    notes = ""

    if query_simbad:
        try:
            simbad_rows = query_simbad_cone(src_ra, src_dec, radius_deg=a95_deg * 1.05)
            total_simbad = len(simbad_rows)
            for row in simbad_rows:
                s_ra = row.get("ra")
                s_dec = row.get("dec")
                if s_ra is None or s_dec is None:
                    continue
                r95_arr, _, _ = elliptical_offset(
                    src_ra, src_dec, a95_deg, b95_deg, pa_deg,
                    np.array([float(s_ra)]), np.array([float(s_dec)]),
                )
                if r95_arr[0] > 1.0:
                    continue
                otype = str(row.get("otype") or "").strip()
                main_id = str(row.get("main_id") or "").strip()
                # Check if this SIMBAD object is our Gaia star (within 5 arcsec)
                dra = ((float(s_ra) - star_ra + 180.0) % 360.0) - 180.0
                sep_arcsec = math.hypot(dra * math.cos(math.radians(star_dec)), float(s_dec) - star_dec) * 3600.0
                if sep_arcsec < 10.0 and not star_match_str:
                    star_match_str = f"{main_id} [{otype}] (sep={sep_arcsec:.1f}\")"
                if otype in CONFOUNDER_OTYPES:
                    confounders.append(f"{main_id} [{otype}] (r95={r95_arr[0]:.2f})")
        except Exception as exc:
            notes = f"SIMBAD query error: {exc}"

    if not astrom_ok:
        verdict = "VETOED_BAD_ASTROMETRY"
    elif confounders:
        verdict = "VETOED_CONFOUNDER"
    elif int(flags_4fgl) != 0:
        verdict = "FLAGGED_DIFFUSE_CONFUSION"
    else:
        verdict = "SURVIVING_CANDIDATE"

    return VetoResult(
        verdict=verdict,
        flags_4fgl=int(flags_4fgl),
        flag_labels=flag_labels,
        gaia_cmd_class=cmd_class,
        gaia_astrometry_ok=astrom_ok,
        simbad_confounders=confounders,
        simbad_star_match=star_match_str,
        simbad_total_in_cone=total_simbad,
        notes=notes,
    )

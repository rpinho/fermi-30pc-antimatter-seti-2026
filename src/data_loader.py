"""Catalog loaders for Fermi-LAT 4FGL-DR4 FITS and Gaia DR3 30 pc CSV."""

from __future__ import annotations

import csv
from pathlib import Path
import numpy as np

from fits_reader import read_bintable


def load_4fgl(fits_path: str | Path) -> dict[str, np.ndarray]:
    tab, _ = read_bintable(fits_path, extname="LAT_Point_Source_Catalog")
    return tab


def load_gaia_30pc(csv_path: str | Path) -> dict[str, np.ndarray]:
    cols = [
        "source_id", "ra", "dec", "l", "b",
        "parallax", "parallax_error", "parallax_over_error",
        "pmra", "pmdec", "phot_g_mean_mag", "bp_rp",
        "ruwe", "radial_velocity", "astrometric_excess_noise",
    ]
    buf: dict[str, list] = {c: [] for c in cols}
    with Path(csv_path).open("r", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            for c in cols:
                val = row[c].strip()
                if c == "source_id":
                    buf[c].append(int(val))
                else:
                    buf[c].append(float(val) if val != "" else float("nan"))
    out: dict[str, np.ndarray] = {}
    for c in cols:
        out[c] = np.array(buf[c], dtype=np.int64 if c == "source_id" else np.float64)
    return out

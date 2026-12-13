"""Inspect ONLY associated 4FGL-DR4 sources (W44, IC 443, SNR, PSR/MSP, Blazars).

Strictly blinded: never prints or evaluates unassociated source coordinates or star matches.
"""

from __future__ import annotations

import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fits_reader import read_bintable


def main(fits_path: str) -> None:
    tab, hdr = read_bintable(fits_path, extname="LAT_Point_Source_Catalog")
    c1 = np.array([str(x).strip() for x in tab["CLASS1"]])
    a1 = np.array([str(x).strip() for x in tab["ASSOC1"]])
    print("Total 4FGL-DR4 rows:", len(c1))
    print("CLASS1==empty:", int(np.sum(c1 == "")), "of which ASSOC1==empty:", int(np.sum((c1 == "") & (a1 == ""))))
    print("Remaining cols:", list(tab.keys())[45:])

    # Check energy band definitions in header if present
    for k, v in hdr.items():
        if "BAND" in k.upper() or "UNIT" in k.upper() and ("46" in k or "47" in k or "48" in k):
            print(f"  HDR {k} = {v}")

    for name_q in ["W 44", "IC 443"]:
        idx = int(np.where(a1 == name_q)[0][0])
        sname = tab["Source_Name"][idx]
        print(f"\n=== {name_q} ({sname}) ===")
        for k in [
            "LP_Index", "LP_beta", "LP_SigCurv", "LP_EPeak",
            "PLEC_IndexS", "PLEC_ExpfactorS", "PLEC_Exp_Index", "PLEC_SigCurv", "PLEC_EPeak",
            "Pivot_Energy", "Variability_Index", "Flags", "Conf_95_SemiMajor", "Conf_95_SemiMinor", "Conf_95_PosAng",
        ]:
            print(f"  {k}: {tab[k][idx]}")
        print("  nuFnu_Band:", np.array2string(tab["nuFnu_Band"][idx], precision=3))
        print("  Sqrt_TS_Band:", np.array2string(tab["Sqrt_TS_Band"][idx], precision=2))

    groups = {
        "SNR": np.isin(c1, ["SNR", "snr"]),
        "PSR_MSP": np.isin(c1, ["PSR", "psr", "MSP", "msp"]),
        "BLAZAR": np.isin(c1, ["bll", "BLL", "fsrq", "FSRQ", "bcu", "BCU"]),
    }
    for gname, mask in groups.items():
        print(f"\n--- {gname} (N={int(mask.sum())}) ---")
        for col in ["LP_SigCurv", "LP_beta", "LP_EPeak", "PLEC_SigCurv", "PLEC_ExpfactorS", "PLEC_EPeak", "Variability_Index"]:
            v = tab[col][mask]
            v = v[np.isfinite(v) & (v > 0)]
            if len(v):
                q = np.percentile(v, [10, 25, 50, 75, 90])
                print(f"  {col:18s} (n={len(v):4d}): p10={q[0]:.3g} p25={q[1]:.3g} p50={q[2]:.3g} p75={q[3]:.3g} p90={q[4]:.3g}")


if __name__ == "__main__":
    main(sys.argv[1])

"""Minimal, dependency-free FITS BINTABLE reader using only Python stdlib + NumPy.

Designed for reading Fermi-LAT 4FGL-DR4 catalog FITS files (e.g. gll_psc_v35.fit)
without requiring astropy. Supports big-endian scalar and vector BINTABLE columns
(A, L, B, I, J, K, E, D), TZERO/TSCAL scaling, and exact header key/value parsing.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import numpy as np

BLOCK_SIZE = 2880

_TFORM_RE = re.compile(r"^(\d*)([A-Z])(.*)$")

_FITS_DTYPE_MAP: dict[str, tuple[str, int]] = {
    "L": ("S1", 1),
    "B": ("u1", 1),
    "I": (">i2", 2),
    "J": (">i4", 4),
    "K": (">i8", 8),
    "E": (">f4", 4),
    "D": (">f8", 8),
    "A": ("S1", 1),
}


def _parse_header_block(raw: bytes) -> tuple[dict[str, Any], list[tuple[str, str]], bool]:
    """Parse one 2880-byte FITS header block."""
    cards: list[tuple[str, str]] = []
    meta: dict[str, Any] = {}
    ended = False
    for i in range(0, len(raw), 80):
        card = raw[i : i + 80].decode("ascii", errors="replace")
        key = card[:8].strip()
        if key == "END":
            ended = True
            break
        if not key or key in ("COMMENT", "HISTORY") or card[8:10] != "= ":
            continue
        val_part = card[10:]
        # Strip inline comment outside single quotes
        val_str = _strip_fits_comment(val_part).strip()
        cards.append((key, val_str))
        meta[key] = _parse_fits_value(val_str)
    return meta, cards, ended


def _strip_fits_comment(s: str) -> str:
    in_quote = False
    i = 0
    while i < len(s):
        ch = s[i]
        if ch == "'":
            if in_quote and i + 1 < len(s) and s[i + 1] == "'":
                i += 2
                continue
            in_quote = not in_quote
        elif ch == "/" and not in_quote:
            return s[:i]
        i += 1
    return s


def _parse_fits_value(val_str: str) -> Any:
    if val_str.startswith("'") and val_str.endswith("'"):
        return val_str[1:-1].replace("''", "'").rstrip()
    if val_str == "T":
        return True
    if val_str == "F":
        return False
    try:
        return int(val_str)
    except ValueError:
        pass
    try:
        return float(val_str.replace("D", "E"))
    except ValueError:
        return val_str


def _read_header(fh) -> dict[str, Any]:
    meta: dict[str, Any] = {}
    while True:
        block = fh.read(BLOCK_SIZE)
        if len(block) < BLOCK_SIZE:
            raise EOFError("Unexpected EOF while reading FITS header")
        block_meta, _, ended = _parse_header_block(block)
        meta.update(block_meta)
        if ended:
            return meta


def _data_size_bytes(header: dict[str, Any]) -> int:
    naxis = int(header.get("NAXIS", 0))
    if naxis == 0:
        return 0
    bitpix = abs(int(header["BITPIX"]))
    n_elems = 1
    for ax in range(1, naxis + 1):
        n_elems *= int(header[f"NAXIS{ax}"])
    pcount = int(header.get("PCOUNT", 0))
    gcount = int(header.get("GCOUNT", 1))
    return (bitpix // 8) * gcount * (pcount + n_elems)


def _pad_to_block(nbytes: int) -> int:
    rem = nbytes % BLOCK_SIZE
    return 0 if rem == 0 else (BLOCK_SIZE - rem)


def read_bintable(
    fits_path: str | Path,
    extname: str | None = None,
    hdu_index: int | None = None,
    columns: list[str] | None = None,
) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    """Read a FITS BINTABLE HDU into a dict of NumPy arrays and its header dict.

    Parameters
    ----------
    fits_path : path to FITS file
    extname : optional EXTNAME to match (e.g. 'LAT_Point_Source_Catalog')
    hdu_index : optional 0-based HDU index (e.g. 1)
    columns : optional subset of column names to extract
    """
    path = Path(fits_path)
    with path.open("rb") as fh:
        idx = 0
        while True:
            pos = fh.tell()
            peek = fh.read(1)
            if not peek:
                raise KeyError(
                    f"BINTABLE HDU not found (extname={extname!r}, hdu_index={hdu_index!r})"
                )
            fh.seek(pos)
            header = _read_header(fh)
            dbytes = _data_size_bytes(header)
            is_bintable = header.get("XTENSION") == "BINTABLE"
            matched = is_bintable and (
                (extname is not None and header.get("EXTNAME") == extname)
                or (hdu_index is not None and idx == hdu_index)
                or (extname is None and hdu_index is None)
            )
            if matched:
                raw_data = fh.read(dbytes)
                return _decode_bintable(raw_data, header, columns), header
            # Skip data + padding
            fh.seek(dbytes + _pad_to_block(dbytes), 1)
            idx += 1


def _decode_bintable(
    raw_data: bytes, header: dict[str, Any], columns: list[str] | None
) -> dict[str, np.ndarray]:
    nrows = int(header["NAXIS2"])
    row_bytes = int(header["NAXIS1"])
    tfields = int(header["TFIELDS"])
    wanted = set(columns) if columns is not None else None

    dtype_fields: list[tuple[str, Any]] = []
    col_specs: list[tuple[str, str, int, float | None, float | None]] = []

    for i in range(1, tfields + 1):
        name = str(header[f"TTYPE{i}"]).strip()
        tform = str(header[f"TFORM{i}"]).strip()
        m = _TFORM_RE.match(tform)
        if not m:
            raise ValueError(f"Unsupported TFORM{i}={tform!r} for column {name!r}")
        repeat = int(m.group(1)) if m.group(1) else 1
        code = m.group(2)
        if code not in _FITS_DTYPE_MAP:
            raise ValueError(f"Unsupported FITS type code {code!r} for column {name!r}")
        base_dt, _ = _FITS_DTYPE_MAP[code]

        if code == "A":
            field_dt: Any = f"S{repeat}"
        elif repeat == 1:
            field_dt = base_dt
        else:
            field_dt = (base_dt, (repeat,))

        dtype_fields.append((name, field_dt))
        tzero = header.get(f"TZERO{i}")
        tscal = header.get(f"TSCAL{i}")
        col_specs.append((name, code, repeat, tzero, tscal))

    struct_dt = np.dtype(dtype_fields)
    if struct_dt.itemsize != row_bytes:
        raise ValueError(
            f"Row byte size mismatch: parsed {struct_dt.itemsize} != NAXIS1 {row_bytes}"
        )

    table = np.frombuffer(raw_data, dtype=struct_dt, count=nrows)
    out: dict[str, np.ndarray] = {}
    for name, code, repeat, tzero, tscal in col_specs:
        if wanted is not None and name not in wanted:
            continue
        arr = table[name]
        if code == "A":
            # Decode ASCII strings and strip trailing spaces/nulls
            out[name] = np.array(
                [b.decode("ascii", errors="replace").strip(" \x00") for b in arr],
                dtype=object,
            )
        elif code == "L":
            out[name] = arr == b"T"
        else:
            # Convert big-endian to native byte order
            native = arr.astype(arr.dtype.newbyteorder("="), copy=True)
            if tscal is not None or tzero is not None:
                scale = float(tscal) if tscal is not None else 1.0
                zero = float(tzero) if tzero is not None else 0.0
                native = native.astype(np.float64) * scale + zero
            out[name] = native

    return out

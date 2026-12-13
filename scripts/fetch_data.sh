#!/usr/bin/env bash
# Reproducible public data manifest & fetcher for alien_fermi_nearby_stars
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA_DIR="${ROOT_DIR}/data"
mkdir -p "${DATA_DIR}"

FITS_URL="https://fermi.gsfc.nasa.gov/ssc/data/access/lat/14yr_catalog/gll_psc_v35.fit"
FITS_OUT="${DATA_DIR}/gll_psc_v35.fit"

GAIA_URL="https://gea.esac.esa.int/tap-server/tap/sync"
GAIA_QUERY="SELECT source_id, ra, dec, l, b, parallax, parallax_error, parallax_over_error, pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe, radial_velocity, astrometric_excess_noise FROM gaiadr3.gaia_source WHERE parallax >= 33.3333333 AND parallax_over_error >= 5"
GAIA_OUT="${DATA_DIR}/gaia_dr3_30pc.csv"

if [[ ! -f "${FITS_OUT}" ]]; then
  echo "Downloading Fermi-LAT 4FGL-DR4 catalog (${FITS_URL})..."
  curl -fsSL -o "${FITS_OUT}" "${FITS_URL}"
else
  echo "Found existing ${FITS_OUT}"
fi

if [[ ! -f "${GAIA_OUT}" ]]; then
  echo "Querying ESA Gaia DR3 TAP for stars within 30 pc..."
  curl -fsS -G "${GAIA_URL}" \
    --data-urlencode "REQUEST=doQuery" \
    --data-urlencode "LANG=ADQL" \
    --data-urlencode "FORMAT=csv" \
    --data-urlencode "QUERY=${GAIA_QUERY}" \
    -o "${GAIA_OUT}"
else
  echo "Found existing ${GAIA_OUT}"
fi

echo "Data manifest:"
ls -lh "${FITS_OUT}" "${GAIA_OUT}"
shasum -a 256 "${FITS_OUT}" "${GAIA_OUT}"

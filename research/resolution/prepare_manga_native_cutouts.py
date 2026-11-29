#!/usr/bin/env python3
"""Extract fixed central native DR17 LOGCUBE cutouts without DAP products.

The 12x12 footprint and observed-vacuum 5000--5100 A interval are fixed study
settings. Large FITS sources remain outside Git; CSV cutouts are intermediate.
"""
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def prepare(path, root):
    with fits.open(path, memmap=True) as hdus:
        header = hdus[0].header
        ident = header.get("PLATEIFU")
        if not ident or path.name != f"manga-{ident}-LOGCUBE.fits":
            raise ValueError("Cube identity does not match the file name")
        if header.get("VERSDRP3") != "v3_1_1" or header.get("DRP3QUAL") != 0:
            raise ValueError("Unexpected DR17 reduction or DRP quality")
        wave = np.asarray(hdus["WAVE"].data, dtype=np.float64)
        if not np.all(np.diff(wave) > 0):
            raise ValueError("Native wavelengths are not strictly increasing")
        selected = np.flatnonzero((wave >= 5000) & (wave <= 5100))
        if len(selected) < 50:
            raise ValueError("Insufficient native channels in fixed window")
        flux_hdu = hdus["FLUX"]
        if flux_hdu.header.get("CTYPE3") != "WAVE-LOG":
            raise ValueError("Unexpected wavelength WCS")
        ny, nx = flux_hdu.data.shape[1:]
        if min(nx, ny) < 12:
            raise ValueError("Cube smaller than fixed 12x12 footprint")
        x0 = (nx - 12) // 2
        y0 = (ny - 12) // 2
        sl = np.s_[selected[0] : selected[-1] + 1, y0 : y0 + 12, x0 : x0 + 12]
        f = np.asarray(flux_hdu.data[sl], dtype=np.float64)
        ivar = np.asarray(hdus["IVAR"].data[sl], dtype=np.float64)
        mask = np.asarray(hdus["MASK"].data[sl], dtype=np.int64)
        lsf = np.asarray(hdus["LSFPOST"].data[sl], dtype=np.float64)
        valid = np.isfinite(f) & np.isfinite(ivar) & (ivar > 0) & ((mask & 1024) == 0)
        f[~valid] = np.nan
        variance = np.full_like(f, np.nan)
        variance[valid] = 1 / ivar[valid]
        # R array order: axis 1 (FITS x) varies fastest, then axis 2, then channel.
        def rows(a):
            return np.transpose(a, (2, 1, 0)).reshape((144, len(selected)), order="F")

        dest = root / ident
        dest.mkdir(parents=True, exist_ok=False)
        np.savetxt(dest / "flux.csv", rows(f), delimiter=",", fmt="%.10g")
        np.savetxt(dest / "variance.csv", rows(variance), delimiter=",", fmt="%.10g")
        np.savetxt(dest / "valid.csv", rows(valid.astype(np.int8)), delimiter=",", fmt="%d")
        with (dest / "wavelength.csv").open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["wavelength_angstrom_vacuum_observed"])
            writer.writerows([[float(w)] for w in wave[selected]])
        meta = {
            "schema": "capivara-native-cutout-v1",
            "object": ident,
            "source_path": str(path),
            "source_sha256": sha256(path),
            "drp_version": header["VERSDRP3"],
            "drp_quality": header["DRP3QUAL"],
            "source_shape_fits_wave_y_x": list(flux_hdu.data.shape),
            "cutout_origin_zero_based_x_y": [x0, y0],
            "cutout_shape_r_axis1_axis2_channel": [12, 12, len(selected)],
            "selected_native_channel_indices_zero_based": selected.tolist(),
            "wavelength_frame": "observed",
            "wavelength_medium": "vacuum",
            "wavelength_interval_angstrom": [float(wave[selected[0]]), float(wave[selected[-1]])],
            "flux_unit": header.get("BUNIT"),
            "mask_rule": "(MANGA_DRP3PIXMASK & DONOTUSE=1024) == 0; IVAR>0; finite FLUX",
            "valid_entries": int(valid.sum()),
            "eligible_pixels_70pct": int((valid.mean(axis=0) >= 0.7).sum()),
            "r_band_psf_fwhm_arcsec_header_proxy": float(header["RFWHM"]),
            "lsfpost_median_native_header_values": float(np.nanmedian(lsf[valid])),
            "spatial_covariance": "not available from this cutout; no held-out selection",
            "source_url": f"https://data.sdss.org/sas/dr17/manga/spectro/redux/v3_1_1/{ident.split('-')[0]}/stack/{path.name}.gz",
            "dap_dependency": "none",
        }
        (dest / "metadata.json").write_text(json.dumps(meta, indent=2) + "\n")
        print(ident, meta["valid_entries"], meta["eligible_pixels_70pct"], meta["source_sha256"])


if __name__ == "__main__":
    if len(sys.argv) < 4:
        raise SystemExit("Usage: prepare_manga_native_cutouts.py output_directory LOGCUBE.fits [LOGCUBE.fits ...]")
    root = Path(sys.argv[1])
    root.mkdir(parents=True, exist_ok=True)
    for item in sys.argv[2:]:
        prepare(Path(item).resolve(strict=True), root)

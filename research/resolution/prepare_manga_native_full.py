#!/usr/bin/env python3
"""Stage the entire native MaNGA LOGCUBE for R without DAP products.

Binary intermediates are in R array order (FITS x, y, wavelength) and stay
outside Git. No spectral rebinning, spatial crop, or interpolation is applied.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main(source, destination):
    destination.mkdir(parents=True, exist_ok=False)
    with fits.open(source, memmap=True) as hdus:
        header = hdus[0].header
        object_id = header["PLATEIFU"]
        if source.name != f"manga-{object_id}-LOGCUBE.fits":
            raise ValueError("Source identity and file name disagree")
        if header["VERSDRP3"] != "v3_1_1" or header["DRP3QUAL"] != 0:
            raise ValueError("Unexpected DRP version or quality flag")
        flux_hdu = hdus["FLUX"]
        if flux_hdu.header["CTYPE3"] != "WAVE-LOG":
            raise ValueError("Expected native MaNGA log wavelength grid")
        wave = np.asarray(hdus["WAVE"].data, dtype=np.float64)
        if wave.ndim != 1 or wave.size != flux_hdu.data.shape[0] or not np.all(np.diff(wave) > 0):
            raise ValueError("Unaligned wavelength axis")
        flux = np.asarray(flux_hdu.data, dtype=np.float32)
        ivar = np.asarray(hdus["IVAR"].data, dtype=np.float32)
        mask = np.asarray(hdus["MASK"].data, dtype=np.int32)
        if flux.shape != ivar.shape or flux.shape != mask.shape:
            raise ValueError("FLUX, IVAR and MASK geometry disagree")
        valid = np.isfinite(flux) & np.isfinite(ivar) & (ivar > 0) & ((mask & 1024) == 0)
        variance = np.full(flux.shape, np.nan, dtype=np.float32)
        variance[valid] = 1 / ivar[valid]
        flux[~valid] = np.nan
        for filename, array in (("flux.f32", flux), ("variance.f32", variance),
                                ("valid.u8", valid.astype(np.uint8))):
            # The C-ordered FITS [wave,y,x] stream is R's [x,y,wave] order.
            (destination / filename).write_bytes(array.tobytes(order="C"))
        np.savetxt(destination / "wavelength.csv", wave, delimiter=",", fmt="%.10f")
        lsf = np.asarray(hdus["LSFPOST"].data, dtype=np.float32)
        metadata = dict(schema="capivara-native-full-logcube-v1", object=object_id,
                        source_path=str(source), source_sha256=sha256(source),
                        source_url=f"https://data.sdss.org/sas/dr17/manga/spectro/redux/v3_1_1/{object_id.split('-')[0]}/stack/{source.name}.gz",
                        drp_version=header["VERSDRP3"], drp_quality=header["DRP3QUAL"],
                        shape_fits_wave_y_x=list(flux.shape),
                        shape_r_x_y_wave=[flux.shape[2], flux.shape[1], flux.shape[0]],
                        native_channels=int(wave.size), wavelength_interval_angstrom=[float(wave[0]), float(wave[-1])],
                        wavelength_frame="observed", wavelength_medium="vacuum",
                        flux_unit=flux_hdu.header.get("BUNIT", "unknown"),
                        mask_rule="finite FLUX; finite IVAR>0; MANGA_DRP3PIXMASK DONOTUSE bit 1024 clear",
                        valid_entries=int(valid.sum()),
                        eligible_pixels_70pct=int((valid.mean(axis=0) >= .7).sum()),
                        r_band_psf_fwhm_arcsec_header_proxy=float(header["RFWHM"]),
                        pixel_scale_arcsec=abs(float(flux_hdu.header["CD1_1"])) * 3600,
                        lsfpost_median_native_values=float(np.nanmedian(lsf[valid])),
                        spatial_covariance="not reconstructed from RSS or DRP covariance kernel",
                        spectral_covariance="not reconstructed from DRP",
                        dap_dependency="none")
        (destination / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
        print(object_id, metadata["shape_r_x_y_wave"], metadata["eligible_pixels_70pct"], flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Usage: prepare_manga_native_full.py LOGCUBE.fits output_directory")
    main(Path(sys.argv[1]).resolve(strict=True), Path(sys.argv[2]))

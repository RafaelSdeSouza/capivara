#!/usr/bin/env python3
"""Reconstruct disjoint MaNGA dither-set cubes on the released cube grid.

The reconstruction follows the DRP's 0.7 arcsec Gaussian, 1.6 arcsec
truncation, and 1/(4*pi) fiber-to-spaxel conversion. It retains every native
LOGRSS wavelength. The arrays are research intermediates kept outside Git.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree


def checksum(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def reconstruct(row, col, weight, flux, ivar, selected, npixel):
    keep = selected[col]
    pixel = row[keep]
    fiber = col[keep]
    raw = weight[keep]
    denominator = np.bincount(pixel, weights=raw, minlength=npixel)
    numerator = np.bincount(pixel, weights=raw * flux[fiber], minlength=npixel)
    variance_num = np.bincount(
        pixel, weights=raw * raw / ivar[fiber], minlength=npixel
    )
    good = denominator > 0
    out_flux = np.full(npixel, np.nan, dtype=np.float32)
    out_var = np.full(npixel, np.nan, dtype=np.float32)
    scale = 1 / (4 * np.pi)
    out_flux[good] = scale * numerator[good] / denominator[good]
    out_var[good] = scale**2 * variance_num[good] / denominator[good] ** 2
    return out_flux, out_var, good


def main(rss_path, cube_path, output, held_out_set):
    if (output / "metadata.json").exists():
        raise FileExistsError(output)
    output.mkdir(parents=True, exist_ok=True)
    with fits.open(rss_path, memmap=False) as rss, fits.open(cube_path, memmap=True) as cube:
        h = cube["FLUX"].header
        assert rss[0].header["PLATEIFU"] == cube[0].header["PLATEIFU"]
        assert rss[0].header["VERSDRP3"] == cube[0].header["VERSDRP3"] == "v3_1_1"
        wave = np.asarray(rss["WAVE"].data, dtype=np.float64)
        assert np.array_equal(wave, cube["WAVE"].data)
        flux = np.asarray(rss["FLUX"].data)
        ivar = np.asarray(rss["IVAR"].data)
        mask = np.asarray(rss["MASK"].data)
        xpos = np.asarray(rss["XPOS"].data)
        ypos = np.asarray(rss["YPOS"].data)
        nw = len(wave)
        ny, nx = cube["FLUX"].data.shape[1:]
        nfiber = flux.shape[0] // len(rss["OBSINFO"].data)
        assert flux.shape == ivar.shape == mask.shape == xpos.shape == ypos.shape
        assert flux.shape == (nfiber * 9, nw) and nfiber == 127
        obs = rss["OBSINFO"].data
        sets = np.asarray(obs["SET"], dtype=int)
        assert set(sets) == {1, 2, 3} and all(np.sum(sets == k) == 3 for k in (1, 2, 3))
        assert all(set(obs["MGDPOS"][sets == k].astype(str)) == {"N", "S", "E"} for k in (1, 2, 3))
        row_sets = np.repeat(sets, nfiber)
        discovery = row_sets != held_out_set
        validation = row_sets == held_out_set
        assert not np.any(discovery & validation)
        y, x = np.mgrid[:ny, :nx]
        # The released WCS stores 0.5 arcsec with a rounded FITS decimal.
        # DRP reconstruction used exactly 0.5; the rounded value can move a
        # fiber across the hard 1.6 arcsec kernel boundary at rare pixels.
        assert abs(abs(h["CD1_1"]) * 3600 - 0.5) < 1e-5
        assert abs(h["CD2_2"] * 3600 - 0.5) < 1e-5
        grid_xy = np.column_stack(((x.ravel() + 1 - h["CRPIX1"]) * 0.5,
                                   (y.ravel() + 1 - h["CRPIX2"]) * 0.5))
        npixel = nx * ny
        grid = cKDTree(grid_xy)
        arrays = {}
        for name in ("discovery", "validation"):
            for quantity, dtype in (("flux", "float32"), ("variance", "float32"),
                                    ("valid", "uint8")):
                suffix = "u8" if quantity == "valid" else "f32"
                arrays[name, quantity] = np.memmap(
                    output / f"{name}-{quantity}.{suffix}", mode="w+",
                    dtype=dtype, shape=(nw, ny, nx)
                )
        qa = []
        qa_channels = set(np.linspace(0, nw - 1, 33, dtype=int))
        for j in range(nw):
            observed = (np.isfinite(flux[:, j]) & np.isfinite(ivar[:, j]) &
                        (ivar[:, j] > 0) & ((mask[:, j] & 1024) == 0))
            distances = grid.sparse_distance_matrix(
                cKDTree(np.column_stack((xpos[:, j], ypos[:, j]))),
                1.6, output_type="coo_matrix"
            )
            row, col = distances.row, distances.col
            weight = np.exp(-0.5 * (distances.data / 0.7) ** 2)
            for name, selected in (("discovery", discovery), ("validation", validation)):
                f, v, good = reconstruct(row, col, weight, flux[:, j], ivar[:, j],
                                         selected & observed, npixel)
                arrays[name, "flux"][j] = f.reshape(ny, nx)
                arrays[name, "variance"][j] = v.reshape(ny, nx)
                arrays[name, "valid"][j] = good.reshape(ny, nx)
            if j in qa_channels:
                full, _, good = reconstruct(row, col, weight, flux[:, j], ivar[:, j],
                                             observed, npixel)
                ref = cube["FLUX"].data[j].ravel()
                usable = good & (cube["IVAR"].data[j].ravel() > 0) & np.isfinite(ref)
                if np.any(usable):
                    qa.append(dict(channel=j, n=int(usable.sum()),
                                   rms=float(np.sqrt(np.mean((full[usable] - ref[usable]) ** 2))),
                                   max_abs=float(np.max(np.abs(full[usable] - ref[usable])))))
            if j % 1000 == 0:
                print(f"channel {j}/{nw}", flush=True)
        for array in arrays.values():
            array.flush()
        if not qa or max(item["rms"] for item in qa) > 1e-4:
            raise RuntimeError("RSS reconstruction does not match the released LOGCUBE")
        np.savetxt(output / "wavelength.csv", wave, delimiter=",", fmt="%.10f")
        coverage = {}
        for name in ("discovery", "validation"):
            valid = arrays[name, "valid"]
            coverage[name] = dict(valid_entries=int(valid.sum()),
                                  pixels_70pct=int((valid.mean(axis=0) >= 0.7).sum()))
        lsf = rss["LSFPOST"].data
        metadata = dict(schema="capivara-manga-disjoint-dither-cubes-v1",
                        object=rss[0].header["PLATEIFU"], rss_sha256=checksum(rss_path),
                        cube_sha256=checksum(cube_path),
                        rss_source_url=f"https://data.sdss.org/sas/dr17/manga/spectro/redux/v3_1_1/8602/stack/{rss_path.name}",
                        drp_version="v3_1_1", shape_r_x_y_wave=[nx, ny, nw],
                        held_out_set=held_out_set,
                        discovery_exposures=[str(v).strip() for v in obs["EXPNUM"][sets != held_out_set]],
                        validation_exposures=[str(v).strip() for v in obs["EXPNUM"][sets == held_out_set]],
                        discovery_pf_fwhm_r_arcsec=list(map(float, obs["PF_FWHM_R"][sets != held_out_set])),
                        validation_pf_fwhm_r_arcsec=list(map(float, obs["PF_FWHM_R"][sets == held_out_set])),
                        discovery_lsfpost_median=float(np.nanmedian(lsf[discovery])),
                        validation_lsfpost_median=float(np.nanmedian(lsf[validation])),
                        reconstruction=dict(kernel_sigma_arcsec=0.7, radius_arcsec=1.6,
                                            pixel_scale_arcsec=0.5,
                                            crpix_x=float(h["CRPIX1"]),
                                            crpix_y=float(h["CRPIX2"]),
                                            flux_factor="1/(4*pi)",
                                            wavelength_dependent_positions=True,
                                            mask_rule="IVAR>0 and DONOTUSE bit 1024 clear"),
                        coverage=coverage, full_cube_reconstruction_qa=qa,
                        caveat="The two subsets have independent exposure rows, but different PSFs/LSFs and shared calibration. Spectral covariance of RSS resampling is not available here.")
        (output / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
        print("finished", coverage, "max QA rms", max(z["rms"] for z in qa), flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit("Usage: prepare_manga_exposure_split.py LOGRSS.fits.gz LOGCUBE.fits output_dir held_out_set")
    main(Path(sys.argv[1]).resolve(strict=True), Path(sys.argv[2]).resolve(strict=True),
         Path(sys.argv[3]), int(sys.argv[4]))

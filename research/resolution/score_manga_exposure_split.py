#!/usr/bin/env python3
"""Score a disjoint MaNGA dither set with exact within-channel RSS covariance.

The independent-channel interval is a sensitivity calculation, not a validated
confidence interval: RSS resampling and common calibration leave unknown
cross-channel covariance, while the exposure subsets have unmatched PSFs/LSFs.
"""
import csv
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy.stats import norm


def main(split, hierarchy, rss_path):
    meta = json.loads((split / "metadata.json").read_text())
    setup = json.loads((hierarchy / "hierarchy-metadata.json").read_text())
    assert meta["schema"] == "capivara-manga-disjoint-dither-cubes-v1"
    assert setup["schema"] == "capivara-manga-exposure-hierarchy-v1"
    assert meta["held_out_set"] == setup["held_out_set"]
    nx, ny, nw = meta["shape_r_x_y_wave"]
    npixel = nx * ny
    candidate = [int(k) for k in setup["candidate_k"]]
    labels = [np.fromfile(hierarchy / f"labels-k{k}.i32", dtype="<i4") for k in candidate]
    means = [np.fromfile(hierarchy / f"means-k{k}.f64", dtype="<f8").reshape(k, nw)
             for k in candidate]
    assert all(len(lab) == npixel for lab in labels)
    assert all(np.array_equal(lab > 0, labels[0] > 0) for lab in labels)
    shape = (nw, ny, nx)
    discovery_valid = np.memmap(split / "discovery-valid.u8", dtype="uint8", mode="r", shape=shape)
    validation_valid = np.memmap(split / "validation-valid.u8", dtype="uint8", mode="r", shape=shape)
    validation_flux = np.memmap(split / "validation-flux.f32", dtype="<f4", mode="r", shape=shape)
    ncontrast = len(candidate) - 1
    heldout_sse = np.zeros(len(candidate))
    gain_raw = np.zeros(ncontrast)
    spatial_var_by_wave = np.zeros((ncontrast, nw))
    scored = 0
    with fits.open(rss_path, memmap=False) as rss:
        obs = rss["OBSINFO"].data
        nper = rss["FLUX"].data.shape[0] // len(obs)
        rows = np.flatnonzero(np.repeat(np.asarray(obs["SET"], dtype=int), nper) == meta["held_out_set"])
        flux = rss["FLUX"].data[rows]
        ivar = rss["IVAR"].data[rows]
        mask = rss["MASK"].data[rows]
        xpos = rss["XPOS"].data[rows]
        ypos = rss["YPOS"].data[rows]
        yy, xx = np.mgrid[:ny, :nx]
        geometry = meta["reconstruction"]
        scale = geometry["pixel_scale_arcsec"]
        grid = cKDTree(np.column_stack(((xx.ravel() + 1 - geometry["crpix_x"]) * scale,
                                         (yy.ravel() + 1 - geometry["crpix_y"]) * scale)))
        for j in range(nw):
            domain = ((labels[0] > 0) & (discovery_valid[j].ravel() > 0) &
                      (validation_valid[j].ravel() > 0))
            scored += int(domain.sum())
            y = validation_flux[j].ravel()
            prediction = np.stack([mu[np.maximum(lab - 1, 0), j]
                                   for mu, lab in zip(means, labels)])
            residual = y[domain][None, :] - prediction[:, domain]
            heldout_sse += np.sum(residual**2, axis=1)
            gain_raw += np.sum(residual[:-1]**2 - residual[1:]**2, axis=1)
            observed = (np.isfinite(flux[:, j]) & np.isfinite(ivar[:, j]) &
                        (ivar[:, j] > 0) & ((mask[:, j] & 1024) == 0))
            distance = grid.sparse_distance_matrix(
                cKDTree(np.column_stack((xpos[:, j], ypos[:, j]))),
                1.6, output_type="coo_matrix"
            )
            use = observed[distance.col]
            pixel = distance.row[use]
            fiber = distance.col[use]
            weight = np.exp(-0.5 * (distance.data[use] / 0.7) ** 2)
            denominator = np.bincount(pixel, weights=weight, minlength=npixel)
            usable_pair = domain[pixel] & (denominator[pixel] > 0)
            pixel = pixel[usable_pair]
            fiber = fiber[usable_pair]
            normalized = weight[usable_pair] / denominator[pixel]
            for i in range(ncontrast):
                # The gain is linear in held-out flux. Move its pixel
                # coefficient through the known RSS-to-cube operator.
                a = prediction[i + 1, pixel] - prediction[i, pixel]
                coef = np.bincount(fiber, weights=2 * a * normalized / (4 * np.pi),
                                   minlength=len(rows))
                spatial_var_by_wave[i, j] = np.sum(coef[observed] ** 2 / ivar[observed, j])
            if j % 1000 == 0:
                print(f"scored channel {j}/{nw}", flush=True)
    assert scored == int(setup["observed_entries"]), (scored, setup["observed_entries"])
    kdiff = np.diff(candidate)
    heldout_mse = heldout_sse / scored
    gain = gain_raw / scored / kdiff
    if not np.allclose(gain, -np.diff(heldout_mse) / kdiff,
                       rtol=1e-8, atol=1e-10):
        raise RuntimeError("Paired gain does not equal the held-out loss difference")
    # Conditional on independent spectral channels after their RSS resampling.
    sd_independent = np.sqrt(spatial_var_by_wave.sum(axis=1)) / scored / kdiff
    # Cauchy bound allows arbitrary correlation across wavelength channels.
    sd_arbitrary = np.sqrt(spatial_var_by_wave).sum(axis=1) / scored / kdiff
    threshold_independent = norm.isf(0.05 / ncontrast) * sd_independent
    threshold_arbitrary = norm.isf(0.05 / ncontrast) * sd_arbitrary
    rows_out = []
    for i, k in enumerate(candidate):
        rows_out.append(dict(k=k, heldout_mse=heldout_mse[i],
            marginal_heldout_gain_per_region="" if i == 0 else gain[i - 1],
            threshold_spatial_cov_independent_channels="" if i == 0 else threshold_independent[i - 1],
            threshold_spatial_cov_arbitrary_channel_correlation="" if i == 0 else threshold_arbitrary[i - 1],
            lower_gain_independent_channels="" if i == 0 else gain[i - 1] - threshold_independent[i - 1],
            lower_gain_arbitrary_channel_correlation="" if i == 0 else gain[i - 1] - threshold_arbitrary[i - 1]))
    with (hierarchy / "heldout-loss-profile.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows_out[0]))
        writer.writeheader()
        writer.writerows(rows_out)
    def candidate_crossing(threshold):
        supported = gain > threshold
        first = np.flatnonzero(~supported)
        if not len(first):
            return candidate[-1], "no crossing within evaluated counts"
        i = int(first[0])
        return candidate[i], f"first unsupported interval {candidate[i]} to {candidate[i+1]}"
    independent_count, independent_reason = candidate_crossing(threshold_independent)
    arbitrary_count, arbitrary_reason = candidate_crossing(threshold_arbitrary)
    summary = dict(schema="capivara-manga-exposure-score-v1",
        object=meta["object"], held_out_set=meta["held_out_set"], scored_native_entries=scored,
        full_native_channels=nw, eligible_pixels=setup["eligible_pixels"],
        candidate_independent_channels=independent_count,
        candidate_arbitrary_channel_correlation=arbitrary_count,
        independent_crossing=independent_reason, arbitrary_crossing=arbitrary_reason,
        statistical_scope="Within-channel spatial covariance exact under independent RSS fiber errors; cross-channel covariance not supplied",
        scientific_scope="Descriptive held-out diagnostic; unequal subset PSFs/LSFs and shared calibration prevent validated resolution selection")
    (hierarchy / "heldout-summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False, "savefig.facecolor": "white"})
    fig, axes = plt.subplots(2, 3, figsize=(13.2, 7.5), constrained_layout=True)
    for ax, k in zip(axes.flat[:4], (4, 6, 8, 12)):
        i = candidate.index(k)
        image = np.ma.masked_where(labels[i].reshape(ny, nx) == 0, labels[i].reshape(ny, nx))
        ax.imshow(image, origin="lower", interpolation="nearest", cmap="tab20")
        ax.set_title(f"{k} regions")
        ax.set_xlabel("Native x pixel")
        ax.set_ylabel("Native y pixel")
    ax = axes.flat[4]
    ax.plot(candidate, heldout_mse, "o-", color="#1E295B", label="Held-out squared loss")
    ax.set_xscale("log")
    ax.set_xticks(candidate)
    ax.set_xticklabels([str(k) for k in candidate], rotation=45)
    ax.set_xlabel("Regions")
    ax.set_ylabel("Mean squared flux density")
    ax = axes.flat[5]
    ax.plot(candidate[1:], gain, "o-", color="#1E295B", label="Held-out gain")
    ax.plot(candidate[1:], threshold_independent, "s--", color="#B58B2B",
            label="Spatial covariance; channels independent")
    ax.plot(candidate[1:], threshold_arbitrary, ":", color="#C96442",
            label="Arbitrary channel correlation")
    ax.axvline(independent_count, color="#6B3F2A", lw=1, ls="--")
    ax.set_xscale("log")
    ax.set_yscale("symlog", linthresh=1e-8)
    ax.set_xticks(candidate[1:])
    ax.set_xticklabels([str(k) for k in candidate[1:]], rotation=45)
    ax.set_xlabel("Finer cut (regions)")
    ax.set_ylabel("Gain per added region")
    ax.legend(frameon=False, fontsize=8)
    fig.suptitle("MaNGA 8602-12705: exposure-held-out spatial resolution", fontsize=13)
    fig.text(0.5, -0.02,
        "Six discovery and three held-out dithered exposures; 4,563 native wavelengths. "
        "Counts are diagnostic nominations because subset PSFs/LSFs and calibration are not matched.",
        ha="center", fontsize=9)
    fig.savefig(hierarchy / "manga-exposure-heldout-resolution.pdf")
    fig.savefig(hierarchy / "manga-exposure-heldout-resolution.png", dpi=210)
    plt.close(fig)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit("Usage: score_manga_exposure_split.py staged_split hierarchy_output LOGRSS.fits.gz")
    main(Path(sys.argv[1]).resolve(strict=True), Path(sys.argv[2]).resolve(strict=True),
         Path(sys.argv[3]).resolve(strict=True))

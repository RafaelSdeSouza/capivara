#!/usr/bin/env python3
"""Compare three disjoint held-out MaNGA dither-set resolution profiles."""
import csv
import json
import shutil
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy.stats import norm


def read_rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def main(output_root, publication_dir=None):
    folds = []
    for setno in (1, 2, 3):
        path = output_root / f"manga-8602-split-set{setno}"
        score = read_rows(path / "heldout-loss-profile.csv")
        discovery = read_rows(path / "discovery-loss-profile.csv")
        summary = json.loads((path / "heldout-summary.json").read_text())
        split = json.loads((output_root.parent / "work" / f"manga-8602-split-set{setno}" /
                            "metadata.json").read_text())
        k = np.array([int(row["k"]) for row in score])
        assert np.array_equal(k, [int(row["k"]) for row in discovery])
        folds.append(dict(path=path, score=score, discovery=discovery,
                          summary=summary, split=split, k=k))
    # Require every held-out dither set to support the next refinement.
    # Bonferroni covers the 11 intervals in each of the three folds.
    ncontrast = len(folds[0]["k"]) - 1
    critical_ratio = norm.isf(0.05 / (len(folds) * ncontrast)) / norm.isf(0.05 / ncontrast)
    across_fold_candidate = int(folds[0]["k"][-1])
    for i in range(1, len(folds[0]["k"])):
        supported = all(
            float(f["score"][i]["marginal_heldout_gain_per_region"]) >
            critical_ratio * float(f["score"][i]["threshold_spatial_cov_arbitrary_channel_correlation"])
            for f in folds
        )
        if not supported:
            across_fold_candidate = int(folds[0]["k"][i - 1])
            break
    fig, axes = plt.subplots(2, 3, figsize=(13, 8), constrained_layout=True)
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False})
    reference = folds[2]
    shape = reference["split"]["shape_r_x_y_wave"]
    nx, ny = shape[:2]
    categorical = ListedColormap((
        "#1E295B", "#E3D75A", "#4E74A6", "#B58B2B", "#68A69C", "#C96442",
        "#80538A", "#44312A", "#82B7D3", "#D6A65A", "#2D6B68", "#A74E62",
    ))
    categorical.set_bad("#DEDCD5")
    region_norm = BoundaryNorm(np.arange(0.5, 13.5), categorical.N)
    for ax, k in zip(axes[0], (4, 8, 12)):
        lab = np.fromfile(reference["path"] / f"labels-k{k}.i32", dtype="<i4").reshape(ny, nx)
        ax.imshow(np.ma.masked_where(lab == 0, lab), origin="lower",
                  interpolation="nearest", cmap=categorical, norm=region_norm)
        ax.set_title(f"{k} regions")
        ax.set_xlabel("Native x pixel")
        ax.set_ylabel("Native y pixel")
    colors = ("#1E295B", "#B58B2B", "#C96442")
    ax = axes[1, 0]
    for color, fold in zip(colors, folds):
        loss = np.array([float(row["heldout_mse"]) for row in fold["score"]])
        ax.plot(fold["k"], loss, "o-", color=color, ms=3,
                label=f"set {fold['summary']['held_out_set']} held out")
    ax.axvline(8, color="0.3", ls="--", lw=1)
    ax.set(xscale="log", xlabel="Regions", ylabel="Held-out mean squared flux")
    ax.set_xticks(folds[0]["k"])
    ax.set_xticklabels(folds[0]["k"], rotation=45)
    ax.legend(frameon=False, fontsize=8)
    ax = axes[1, 1]
    for color, fold in zip(colors, folds):
        x = fold["k"][1:]
        gain = np.array([float(row["marginal_heldout_gain_per_region"])
                         for row in fold["score"][1:]])
        bound = np.array([float(row["threshold_spatial_cov_arbitrary_channel_correlation"])
                          for row in fold["score"][1:]])
        ax.plot(x, np.where(gain > 0, gain, np.nan), "o-", color=color, ms=3,
                label=f"set {fold['summary']['held_out_set']} gain")
        if np.any(gain <= 0):
            ax.plot(x[gain <= 0], np.full(np.sum(gain <= 0), 1e-7),
                    "v", mfc="none", color=color, ms=6)
        ax.plot(x, bound, ":", color=color, lw=1.4)
    ax.axvline(8, color="0.3", ls="--", lw=1)
    ax.axvline(across_fold_candidate, color="0.5", ls="-.", lw=1)
    ax.set(xscale="log", yscale="log", ylim=(8e-8, 5e-2),
           xlabel="Finer cut (regions)",
           ylabel="Gain and conservative threshold per region")
    ax.set_xticks(folds[0]["k"][1:])
    ax.set_xticklabels(folds[0]["k"][1:], rotation=45)
    ax.legend(frameon=False, fontsize=7)
    ax = axes[1, 2]
    for color, fold in zip(colors, folds):
        minimum = np.array([int(row["minimum_region_pixels"]) for row in fold["discovery"]])
        ax.plot(fold["k"], minimum, "o-", color=color, ms=3,
                label=f"set {fold['summary']['held_out_set']} held out")
    ax.axhline(22, color="0.3", ls=":", label="22-pixel PSF-area screen")
    ax.axvline(8, color="0.3", ls="--", lw=1)
    ax.set(xscale="log", yscale="log", xlabel="Regions", ylabel="Smallest region (pixels)")
    ax.set_xticks(folds[0]["k"])
    ax.set_xticklabels(folds[0]["k"], rotation=45)
    ax.legend(frameon=False, fontsize=7)
    fig.savefig(output_root / "manga-8602-three-fold-real-data.pdf", bbox_inches="tight")
    fig.savefig(output_root / "manga-8602-three-fold-real-data.png", dpi=220,
                bbox_inches="tight")
    plt.close(fig)
    with (output_root / "manga-8602-three-fold-summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["held_out_set", "eligible_pixels",
            "scored_native_entries", "independent_channel_crossing_k",
            "arbitrary_channel_correlation_crossing_k", "k8_regions_below_22_pixels",
            "min_region_pixels_k8", "psf_fwhm_r_discovery_median_arcsec",
            "psf_fwhm_r_validation_median_arcsec", "lsfpost_discovery_median_native_pixels",
            "lsfpost_validation_median_native_pixels"])
        writer.writeheader()
        for fold in folds:
            k8 = next(r for r in fold["discovery"] if int(r["k"]) == 8)
            s = fold["summary"]
            m = fold["split"]
            writer.writerow(dict(held_out_set=s["held_out_set"],
                eligible_pixels=s["eligible_pixels"],
                scored_native_entries=s["scored_native_entries"],
                independent_channel_crossing_k=s["candidate_independent_channels"],
                arbitrary_channel_correlation_crossing_k=s["candidate_arbitrary_channel_correlation"],
                k8_regions_below_22_pixels=k8["regions_below_minimum"],
                min_region_pixels_k8=k8["minimum_region_pixels"],
                psf_fwhm_r_discovery_median_arcsec=float(np.median(m["discovery_pf_fwhm_r_arcsec"])),
                psf_fwhm_r_validation_median_arcsec=float(np.median(m["validation_pf_fwhm_r_arcsec"])),
                lsfpost_discovery_median_native_pixels=m["discovery_lsfpost_median"],
                lsfpost_validation_median_native_pixels=m["validation_lsfpost_median"]))
    evidence = dict(schema="capivara-resolution-evidence-v1", object="8602-12705",
        representation_id="full_flux", suggested_display_k=8,
        across_fold_competing_curve_candidate_k=across_fold_candidate,
        across_fold_criterion="First interval lacking positive gain in any held-out fold, with Gaussian Bonferroni threshold across 3 folds and 11 intervals and arbitrary cross-wavelength correlation bound",
        selection_status="ABSTAIN: instrumental matching and spectral covariance incomplete",
        scope="Three disjoint-exposure discovery hierarchies; curves do not score the displayed nine-exposure partition",
        data_source_url=folds[0]["split"]["rss_source_url"],
        rss_sha256=folds[0]["split"]["rss_sha256"],
        released_cube_sha256=folds[0]["split"]["cube_sha256"],
        drp_version=folds[0]["split"]["drp_version"],
        native_channels=shape[2],
        candidate_grid=list(map(int, folds[0]["k"])),
        psf_area_screen_pixels=22,
        folds=[dict(held_out_set=f["summary"]["held_out_set"],
                    discovery_exposures=f["split"]["discovery_exposures"],
                    validation_exposures=f["split"]["validation_exposures"],
                    eligible_pixels=f["summary"]["eligible_pixels"],
                    scored_native_entries=f["summary"]["scored_native_entries"],
                    crossing_independent_channels_k=f["summary"]["candidate_independent_channels"],
                    crossing_arbitrary_channel_correlation_k=f["summary"]["candidate_arbitrary_channel_correlation"],
                    crossing_independent_channels_reason=f["summary"]["independent_crossing"],
                    regions_below_psf_area_at_8=int(next(r for r in f["discovery"] if int(r["k"]) == 8)["regions_below_minimum"]),
                    heldout_mse_by_k=[float(r["heldout_mse"]) for r in f["score"]],
                    gain_by_interval=[float(r["marginal_heldout_gain_per_region"]) for r in f["score"][1:]],
                    threshold_independent_channels_by_interval=[float(r["threshold_spatial_cov_independent_channels"]) for r in f["score"][1:]],
                    threshold_arbitrary_channel_correlation_by_interval=[float(r["threshold_spatial_cov_arbitrary_channel_correlation"]) for r in f["score"][1:]],
                    minimum_region_pixels_by_k=[int(r["minimum_region_pixels"]) for r in f["discovery"]])
               for f in folds])
    (output_root / "manga-8602-resolution-evidence.json").write_text(
        json.dumps(evidence, indent=2) + "\n")
    if publication_dir is not None:
        publication_dir.mkdir(parents=True, exist_ok=True)
        for source, target in (("manga-8602-resolution-evidence.json", "resolution-evidence.json"),
                               ("manga-8602-three-fold-summary.csv", "resolution-evidence-summary.csv"),
                               ("manga-8602-three-fold-real-data.pdf", "resolution-evidence.pdf"),
                               ("manga-8602-three-fold-real-data.png", "resolution-evidence.png")):
            shutil.copyfile(output_root / source, publication_dir / target)


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        raise SystemExit("Usage: summarize_manga_exposure_splits.py output_root [publication_dir]")
    main(Path(sys.argv[1]).resolve(strict=True),
         Path(sys.argv[2]).resolve() if len(sys.argv) == 3 else None)

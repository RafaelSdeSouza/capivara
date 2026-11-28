#!/usr/bin/env python3
"""Plot all-native-channel regional spectra and native per-channel errors."""
import csv
import json
import sys
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def main(staged, products):
    meta = json.loads((staged / "metadata.json").read_text())
    n_x, n_y, n_w = meta["shape_r_x_y_wave"]
    variance = np.fromfile(staged / "variance.f32", dtype="<f4")
    if variance.size != n_x * n_y * n_w:
        raise ValueError("Incomplete staged variance array")
    variance = variance.reshape(n_w, n_y, n_x)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        median_sigma = np.nanmedian(np.sqrt(variance), axis=0)
    with (products / "suggested-cut-regional-spectra-all-native-channels.csv").open() as handle:
        rows = list(csv.DictReader(handle))
    wave = np.array([float(row["wavelength_angstrom_vacuum_observed"]) for row in rows])
    if len(wave) != n_w or not np.all(np.diff(wave) > 0):
        raise ValueError("Regional spectra do not span the full native wavelength axis")
    n_regions = len(rows[0]) - 1
    if n_regions != 8:
        raise ValueError("This observational figure expects the nominated k=8 cut")
    spectra = [np.array([float(row[f"X{k}"]) if row[f"X{k}"] != "NA" else np.nan
                         for row in rows]) for k in range(1, n_regions+1)]
    colors = ("#1E295B", "#D0B71E", "#4E74A6", "#B58B2B", "#68A69C",
              "#C96442", "#80538A", "#44312A")
    fig = plt.figure(figsize=(13, 9), constrained_layout=True)
    grid = fig.add_gridspec(3, 3)
    for i, spectrum in enumerate(spectra):
        ax = fig.add_subplot(grid[i // 3, i % 3])
        ax.plot(wave, spectrum, color=colors[i], lw=.75, rasterized=True)
        ax.set_xlim(wave[0], wave[-1])
        ax.set_title(f"Region {i+1}", fontsize=10)
        ax.set_ylabel("Flux density")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", lw=.4, alpha=.25)
        if i < 6:
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel("Observed vacuum wavelength (Å)")
    ax = fig.add_subplot(grid[2, 2])
    im = ax.imshow(median_sigma, origin="lower", cmap="viridis", interpolation="none")
    ax.set_xlabel("Native axis 1")
    ax.set_ylabel("Native axis 2")
    ax.set_title("Median native channel error", fontsize=10)
    fig.colorbar(im, ax=ax, fraction=.046, pad=.04,
                 label="Flux density error (diagonal IVAR only)")
    fig.suptitle(f"MaNGA {meta['object']} · full native spectra at nominated k = 8", fontsize=13)
    fig.savefig(products / "manga-full-cube-spectra-uncertainty.pdf", dpi=300)
    fig.savefig(products / "manga-full-cube-spectra-uncertainty.png", dpi=220)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Usage: plot_manga_native_full.py staged_directory products_directory")
    main(Path(sys.argv[1]), Path(sys.argv[2]))

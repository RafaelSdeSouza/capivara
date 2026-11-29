#!/usr/bin/env python3
"""Use MaNGA DRP r-band sparse spatial correlation at its reference slice.

This diagnoses one wavelength slice, not a covariance model for the entire
LOGCUBE or independent validation of the segmentation.
"""
import csv
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits


def main(source, products):
    bundle = json.loads((products / "views.json").read_text())
    rep = bundle["resolutions"]["representations"][0]
    labels = np.asarray(next(c["values"] for c in rep["cuts"] if c["k"] == 8))
    with fits.open(source, memmap=True) as h:
        table = h["RCORREL"].data
        x1, y1 = table["INDXI_C1"], table["INDXI_C2"]
        x2, y2 = table["INDXJ_C1"], table["INDXJ_C2"]
        rho = table["RHOIJ"]
        channel = int(h["RCORREL"].header["BBINDEX"])
        wave = float(h["WAVE"].data[channel])
        ivar = np.asarray(h["IVAR"].data[channel], dtype=float)
        psf = float(h[0].header["RFWHM"])
        pixel_arcsec = abs(float(h["FLUX"].header["CD1_1"])) * 3600
        if labels.shape != ivar.shape:
            raise ValueError("Atlas map and native IVAR are misaligned")
        self_pair = (x1 == x2) & (y1 == y2)
        if np.sum(self_pair) != np.sum(ivar > 0):
            raise ValueError("Sparse correlation diagonals and native IVAR disagree")
        distance = np.hypot(x1-x2, y1-y2) * pixel_arcsec
        summary = []
        for k in range(1, 9):
            region = labels == k
            region &= np.isfinite(ivar) & (ivar > 0)
            sigma = np.zeros_like(ivar)
            sigma[region] = np.sqrt(1 / ivar[region])
            diagonal = float(np.sum(sigma**2))
            in_pair = region[y1,x1] & region[y2,x2] & ~self_pair
            correlated = diagonal + 2*float(np.sum(rho[in_pair]*sigma[y1[in_pair],x1[in_pair]]*
                                                  sigma[y2[in_pair],x2[in_pair]]))
            summary.append(dict(region=k, spaxels=int(region.sum()),
                                diagonal_sigma=float(np.sqrt(diagonal)/max(region.sum(),1)),
                                correlated_sigma=float(np.sqrt(correlated)/max(region.sum(),1)),
                                sigma_inflation=float(np.sqrt(correlated/diagonal))))
    with (products / "r-band-spatial-covariance.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary[0]))
        writer.writeheader(); writer.writerows(summary)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5), constrained_layout=True)
    edges = np.arange(0, 4.1, .25)
    mid = (edges[1:]+edges[:-1])/2
    med = [np.median(rho[(distance>=a)&(distance<b)&~self_pair])
           if np.any((distance>=a)&(distance<b)&~self_pair) else np.nan
           for a,b in zip(edges[:-1],edges[1:])]
    ax1.plot(mid, med, marker="o", lw=1.4, ms=3, color="#1E295B")
    ax1.axvline(psf, color="#C96442", ls="--", lw=1.2)
    ax1.set(xlabel="Spaxel separation (arcsec)", ylabel="Median DRP correlation",
            title=f"r-band reference slice · {wave:.1f} Å")
    ax1.spines[["top","right"]].set_visible(False)
    x = np.arange(1,9)
    ax2.bar(x-.18,[s["diagonal_sigma"] for s in summary],.36,color="#4E74A6",label="IVAR diagonal")
    ax2.bar(x+.18,[s["correlated_sigma"] for s in summary],.36,color="#B58B2B",label="RCORREL")
    ax2.set(xlabel="Nominated k = 8 region",ylabel="Error of regional mean flux density",
            title="Same-slice covariance effect",xticks=x)
    ax2.legend(frameon=False,fontsize=8)
    ax2.spines[["top","right"]].set_visible(False)
    fig.savefig(products / "manga-rband-covariance.pdf",dpi=300)
    fig.savefig(products / "manga-rband-covariance.png",dpi=220)
    print("PSF r-band FWHM arcsec",psf,"pixel arcsec",pixel_arcsec)
    for s in summary: print(s)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Usage: inspect_manga_covariance.py LOGCUBE.fits products_directory")
    main(Path(sys.argv[1]),Path(sys.argv[2]))

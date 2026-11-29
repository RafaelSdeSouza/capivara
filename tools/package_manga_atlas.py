#!/usr/bin/env python3
"""Package the compact observed MaNGA preview produced by the CI pilot."""

import json
import shutil
import sys
from pathlib import Path


FILES = ("views.json", "status.json", "sessionInfo.txt", "full_flux.json",
         "spectral_shape.json", "preflight.json")


def package(source: Path, destination: Path) -> None:
    if destination.exists():
        raise FileExistsError(f"Preview destination already exists: {destination}")
    missing = [name for name in FILES if not (source / name).is_file()]
    if missing:
        raise FileNotFoundError(f"Missing observed pilot products: {', '.join(missing)}")
    views = json.loads((source / "views.json").read_text())
    if (views.get("schema") != "capivara-galaxy-views-v1" or
            views.get("object") != "8602-12705" or
            views.get("nx") != 74 or views.get("ny") != 74 or
            not isinstance(views.get("maps"), list) or not views["maps"]):
        raise ValueError("Observed pilot views have an unexpected target or grid")
    status = json.loads((source / "status.json").read_text())
    preflight = json.loads((source / "preflight.json").read_text())
    if not isinstance(status, dict) or not isinstance(preflight, dict):
        raise ValueError("Pilot status and preflight products must be JSON objects")
    repo = Path(__file__).resolve().parents[1]
    site = repo / "docs"
    viewer = repo / "inst" / "atlas" / "views.html"
    logo = repo / "images" / "logo_capivara.png"
    if not site.is_dir() or not viewer.is_file() or not logo.is_file():
        raise FileNotFoundError("Website, viewer or original CAPIVARA logo is unavailable")

    shutil.copytree(site, destination)
    shutil.copytree(repo / "inst" / "atlas", destination / "atlas")
    atlas = destination / "atlas"
    data = atlas / "data" / "8602-12705"
    diagnostics = destination / "diagnostics"
    data.mkdir(parents=True, exist_ok=True)
    diagnostics.mkdir()
    (destination / "reference" / "figures").mkdir(parents=True, exist_ok=True)
    shutil.copy2(logo, destination / "reference" / "figures" / "logo_capivara.png")
    shutil.copy2(source / "views.json", data / "views.json")
    for name in FILES[1:]:
        shutil.copy2(source / name, diagnostics / name)
    (destination / "index.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8">'
        '<meta http-equiv="refresh" content="0;url=atlas/views.html?object=8602-12705">'
        '<title>CAPIVARA MaNGA observational preview</title>'
        '<a href="atlas/views.html?object=8602-12705">Open the observed Galaxy Atlas</a>'
        '</html>\n')
    (destination / "README.txt").write_text(
        "CAPIVARA MaNGA 8602-12705 observational CI preview.\n"
        "From this directory run: python -m http.server 8000\n"
        "Then open http://localhost:8000/ in a browser.\n"
        "The native cube is not included. The linked numerical maps and "
        "diagnostics retain their source provenance.\n")
    print(f"Packaged observed preview: {destination}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Usage: package_manga_atlas.py atlas-results/web preview-directory")
    package(Path(sys.argv[1]).resolve(strict=True), Path(sys.argv[2]).resolve())

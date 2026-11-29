#!/usr/bin/env python3
"""Render a native-grid categorical thumbnail from an exported resolution cut."""

import argparse
import json
from html import escape
from pathlib import Path


VAN_GOGH = (
    "#1E295B", "#E3D75A", "#4E74A6", "#B58B2B", "#68A69C", "#C96442",
    "#80538A", "#44312A", "#82B7D3", "#D6A65A", "#2D6B68", "#A74E62",
)


def render(source: Path, destination: Path, representation: str, k: int) -> None:
    data = json.loads(source.read_text())
    if data.get("schema") != "capivara-galaxy-views-v1":
        raise ValueError("Unsupported galaxy-views export")
    matches = [r for r in data["resolutions"]["representations"] if r["id"] == representation]
    if len(matches) != 1:
        raise ValueError("Representation is missing or duplicated")
    cuts = [c for c in matches[0]["cuts"] if c["k"] == k]
    if len(cuts) != 1:
        raise ValueError("Resolution cut is missing or duplicated")
    nx, ny = data["nx"], data["ny"]
    rows = cuts[0]["values"]
    if len(rows) != ny or any(len(row) != nx for row in rows):
        raise ValueError("Cut is not aligned with the native grid")
    title = f"MaNGA {data['object']}: {k} full-cube spectral regions"
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {nx} {ny}" '
        'shape-rendering="crispEdges" '
        f'role="img" aria-label="{escape(title)}">',
        f"<title>{escape(title)}</title>",
        "<desc>Native spatial pixels. Colours identify regions; grey marks unavailable cells. "
        "This cut is an exploratory display suggestion.</desc>",
        f'<rect width="{nx}" height="{ny}" fill="#DEDCD5"/>',
    ]
    # The JSON rows increase in native y; SVG rows increase downwards.
    for y, row in enumerate(reversed(rows)):
        start = 0
        while start < nx:
            region = row[start]
            end = start + 1
            while end < nx and row[end] == region:
                end += 1
            if region is not None:
                if not isinstance(region, int) or region < 1 or region > k:
                    raise ValueError("Invalid region ID")
                colour = VAN_GOGH[(region - 1) % len(VAN_GOGH)]
                parts.append(
                    f'<rect x="{start}" y="{y}" width="{end - start}" '
                    f'height="1.01" fill="{colour}"/>'
                )
            start = end
    parts.append("</svg>")
    destination.write_text("".join(parts) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--representation", default="full_flux")
    parser.add_argument("--k", type=int, default=8)
    args = parser.parse_args()
    render(args.source, args.destination, args.representation, args.k)

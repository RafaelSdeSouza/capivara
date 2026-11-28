#!/usr/bin/env python3
"""Validate and stage the observed MaNGA atlas; never substitute a simulation."""
import collections
import hashlib
import json
import math
from pathlib import Path
import shutil
import sys

OBJECT = "8602-12705"
DRP_SHA = "bf473dabfa05ee67ce015a42b7d5beed951ccd6842a97568818953df4faa84a8"
DAP_SHA = "0b8a6d40f3ac3be12446fbd512cad15bc0efeb80a870fc4b1b0c11cb861097b4"
PINNED = {
    "full_flux.json": "ce218956ba2d84285fc0faf4d685d55b5c0573f4d6bb8dd409bbe7f362be0a7a",
    "spectral_shape.json": "38cb2ddf7f38651c193ac0a345d0b7d41ca112d212f6d2406cd84e01c34a0024",
    "views.json": "e84b3057f7eb7e044e17c25c96383dd606e5f76611c081325173d0bbd0b161c8",
    "preflight.json": "84ebddc891660cb3a4b5a85fdce34aa2f628f4bc2f2d2019d7f1da31a17640a8",
    "status.json": "b7ae692ed59b69ec032908cf492dd5e409143e4ba1ce0b40a3116ee74654458c",
    "sessionInfo.txt": "20ebfbd71a3a215e5b8c629154645e7a46879eb7156e3850b3e9110230db087a",
}


def need(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    def reject(s):
        raise ValueError("Non-finite JSON constant: " + s)
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=reject)


def finite(x):
    return type(x) in (int, float) and math.isfinite(x)


def posint(x):
    return type(x) is int and x > 0


def nullable(x):
    return x is None or finite(x)


def grid(a, nx, ny, predicate):
    return (isinstance(a, list) and len(a) == ny and
            all(isinstance(row, list) and len(row) == nx and
                all(predicate(x) for x in row) for row in a))


def main():
    if len(sys.argv) not in (3, 4):
        raise SystemExit("Usage: stage_manga_atlas.py SOURCE DEST [--pinned]")
    source, dest = map(Path, sys.argv[1:3])
    pinned = len(sys.argv) == 4 and sys.argv[3] == "--pinned"
    for name, expected in PINNED.items():
        path = source / name
        need(path.is_file() and path.stat().st_size > 0, "Missing " + name)
        if pinned:
            need(hashlib.sha256(path.read_bytes()).hexdigest() == expected,
                 "Pinned artifact checksum mismatch: " + name)
    meta, status = read(source / "preflight.json"), read(source / "status.json")
    need(meta["object"] == OBJECT and meta["release"] == "SDSS DR17", "Unexpected observation")
    need(meta["cube_sha256"] == DRP_SHA and meta["maps_sha256"] == DAP_SHA, "Unexpected FITS input")
    need(meta["wcs_max_separation_arcsec"] <= 1e-3, "WCS alignment failed")
    need(meta["drp3qual"] == meta["dapqual"] == 0 and status["preflight"] == "PASS", "Data quality preflight failed")
    nx, ny, nw = (meta[k] for k in ("nx", "ny", "n_wave"))
    need((nx, ny, nw) == (74, 74, 4563), "Unexpected native grid")
    products = {}
    for key in ("full_flux", "spectral_shape"):
        need(status[key]["state"] == "PASS", "Spectral partition failed: " + key)
        a = read(source / (key + ".json"))
        need(a["schema"] == "capivara-semantic-atlas-v1" and a["object"] == OBJECT and
             a["representation"] == key and (a["nx"], a["ny"]) == (nx, ny) and
             a["wavelength_frame"] == "observed" and a["wavelength_medium"] == "vacuum" and
             abs(a["redshift"] - meta["redshift"]) < 1e-9, "Spectral atlas metadata mismatch")
        wave = a["wavelength"]
        need(len(wave) == nw and all(map(finite, wave)) and all(x < y for x, y in zip(wave, wave[1:])),
             "Invalid wavelength grid")
        need(grid(a["labels"], nx, ny, lambda x: x is None or posint(x)), "Invalid region grid")
        counts = collections.Counter(x for row in a["labels"] for x in row if x is not None)
        ids = set()
        need(len(counts) == len(a["regions"]) == a["actual_k"] == status[key]["regions"] == 16 and
             sum(counts.values()) == status[key]["assigned_pixels"] <= meta["aperture_pixels"],
             "Regional population mismatch")
        for r in a["regions"]:
            rid, n = r["region"], r["n_spaxels"]
            need(posint(rid) and rid not in ids and posint(n) and counts[rid] == n,
                 "Duplicate or inconsistent region")
            ids.add(rid)
            spec, valid = r["spectrum"], r["valid_counts"]
            need(len(spec) == len(valid) == nw and all(map(nullable, spec)), "Invalid spectrum")
            need(all(type(c) is int and 0 <= c <= n and (x is None or c == n)
                     for x, c in zip(spec, valid)), "Fixed-aperture coverage mismatch")
            need(abs(sum(x is not None for x in spec) / nw - r["complete_fraction"]) < 1e-10,
                 "Coverage fraction mismatch")
        need(ids == set(counts), "Region IDs mismatch")
        for e in a["edges"]:
            need(e["region_a"] in ids and e["region_b"] in ids and e["region_a"] < e["region_b"] and
                 posint(e["shared_edges"]) and 0 <= e["common_fraction"] <= 1 and
                 (e["cosine_distance"] is None or 0 <= e["cosine_distance"] <= 2),
                 "Invalid adjacency")
        a["source"] = "SDSS DR17 MaNGA LOGCUBE · verified observational atlas"
        a["flux_unit"] = "10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹"
        a["provenance"].update({"source_flux_unit": "10⁻¹⁷ erg s⁻¹ cm⁻² Å⁻¹ spaxel⁻¹ (SDSS DR17 data model)",
                                "source_observations": meta, "pilot_status": status[key]})
        products[key] = a
    views = read(source / "views.json")
    need(views["schema"] == "capivara-galaxy-views-v1" and views["object"] == OBJECT and
         (views["nx"], views["ny"]) == (nx, ny), "Invalid map bundle")
    maps = {m["id"]: m for m in views["maps"]}
    need(len(maps) == len(views["maps"]), "Duplicate map IDs")
    for key, a in products.items():
        need(maps[key]["values"] == a["labels"], "Partition map is not identical to spectrum labels")
    need(sum(k.startswith("dap_flux_") for k in maps) == 35, "Missing DAP line flux channels")
    need({"dap_stellar_velocity", "dap_stellar_sigma", "dap_gas_velocity", "dap_oiii_sigma"} <= set(maps),
         "Missing DAP reference kinematics")
    for m in maps.values():
        need(grid(m["values"], nx, ny, nullable), "Invalid map: " + m["id"])
    # Do not promote failed native fits; their failure remains visible in provenance.
    if status["native_kinematics"]["state"] != "EXPLORATORY":
        need(not any(k.startswith("native_") for k in maps), "Unverified native maps")
    views["provenance"]["pilot_status"] = status
    views["provenance"]["source_data_model"] = "https://www.sdss4.org/dr17/manga/manga-data/data-model/"
    dest.mkdir(parents=True, exist_ok=True)
    for key, a in products.items():
        (dest / (key + ".json")).write_text(json.dumps(a, ensure_ascii=False, allow_nan=False, separators=(",", ":")), encoding="utf-8")
    (dest / "views.json").write_text(json.dumps(views, ensure_ascii=False, allow_nan=False, separators=(",", ":")), encoding="utf-8")
    for name in ("preflight.json", "status.json", "sessionInfo.txt"):
        shutil.copyfile(source / name, dest / name)
    print(f"Observed MaNGA atlas staged: {OBJECT}, {nw} wavelengths, {len(maps)} maps")


if __name__ == "__main__":
    main()

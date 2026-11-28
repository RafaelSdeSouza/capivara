#!/usr/bin/env bash
# Reuse the immutable verified pilot when available; otherwise regenerate
# from the public DR17 source observations. Never publish a missing dataset.
set -euo pipefail
pinned="$1"
dest="$2"
if python3 tools/stage_manga_atlas.py "$pinned" "$dest" --pinned; then
  exit 0
fi
echo "Verified pilot artifact unavailable or changed; regenerating from DR17."
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cube="manga-8602-12705-LOGCUBE.fits.gz"
maps="manga-8602-12705-MAPS-HYB10-MILESHC-MASTARSSP.fits.gz"
mkdir "$tmp/input"
curl --fail --location --retry 2 --connect-timeout 20 --max-time 600 \
  -o "$tmp/input/$cube" "https://data.sdss.org/sas/dr17/manga/spectro/redux/v3_1_1/8602/stack/$cube"
curl --fail --location --retry 2 --connect-timeout 20 --max-time 300 \
  -o "$tmp/input/$maps" "https://data.sdss.org/sas/dr17/manga/spectro/analysis/v3_1_1/3.1.0/HYB10-MILESHC-MASTARSSP/8602/12705/$maps"
gzip -t "$tmp/input/$cube" "$tmp/input/$maps"
gunzip "$tmp/input/$cube"
python3 -m venv "$tmp/venv"
"$tmp/venv/bin/python" -m pip install 'numpy<3' 'astropy<8'
"$tmp/venv/bin/python" tools/preflight_manga_atlas.py \
  "$tmp/input/${cube%.gz}" "$tmp/input/$maps" "$tmp/preflight"
Rscript tools/run_manga_atlas_pilot.R "$tmp/input/${cube%.gz}" "$tmp/preflight" "$tmp/results"
python3 tools/stage_manga_atlas.py "$tmp/results/web" "$dest"

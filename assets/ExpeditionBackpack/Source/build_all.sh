#!/bin/sh
# Rebuilds the backpack from scratch. Needs Python 3.13 with: pip install bpy==5.3.1 scipy pillow
# usage: S=/path/to/workdir OUT=/path/to/output ./build_all.sh
set -e
D=$(cd "$(dirname "$0")" && pwd); : "${S:?set S to a work folder}" "${OUT:?set OUT to an output folder}"; export S OUT; mkdir -p "$S/hw"; cp "$D"/hardware/*.stl "$S/hw/"
for step in tiles build low; do python3 "$D/$step.py"; done
python3 "$D/bake.py" normal 4096 3; python3 "$D/bake.py" color 4096 3; python3 "$D/bake.py" orm 4096 3; python3 "$D/bake.py" ao 2048 32
python3 "$D/export.py" tex; python3 "$D/check.py"

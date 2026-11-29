#!/usr/bin/env bash
# Run inside the dolfinx container (dolfinx 0.11, gmsh 4.15).
#   ./run.sh [main.py options]        regenerate the Milestone 1 figures (main.py)
#   ./run.sh utils/<script>.py [...]  run a utility script instead, e.g. ./run.sh utils/mms.py
cd "$(dirname "$0")"
script=main.py
if [[ "$1" == *.py ]]; then script="$1"; shift; fi
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp \
  -v "$PWD":/work -w /work dolfinx/dolfinx:stable python3 "$script" "$@"

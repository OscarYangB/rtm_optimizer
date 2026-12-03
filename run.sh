#!/usr/bin/env bash
# Run inside the dolfinx container (dolfinx 0.11, gmsh 4.15).
#   ./run.sh [main.py options]        regenerate the Milestone 1 figures (main.py)
#   ./run.sh utils/<script>.py [...]  run a utility script instead, e.g. ./run.sh utils/mms.py
#   ./run.sh optimize.py              genetic algorithm (installs pygad in the container first;
#                                     also for utils/optimize_*.py)
cd "$(dirname "$0")"
script=main.py
if [[ "$1" == *.py ]]; then script="$1"; shift; fi
setup=true
if [[ "$script" == *optimize*.py ]]; then setup="pip install -q --no-deps --target /tmp/pylib pygad cloudpickle && export PYTHONPATH=/tmp/pylib:\$PYTHONPATH"; fi
# --shm-size: MPI uses /dev/shm in every process; Docker's 64 MB default made 2 of 32
# parallel workers die with SIGBUS (Entry 52).
docker run --rm --shm-size=4g -u "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp \
  -v "$PWD":/work -w /work dolfinx/dolfinx:stable bash -c "$setup && python3 \"\$0\" \"\$@\"" "$script" "$@"

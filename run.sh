#!/usr/bin/env bash
# Run inside the dolfinx container (dolfinx 0.11, gmsh 4.15). See README.md.
#   ./run.sh [main.py options]                    demo / milestone 1 experiments (generic config rtm/config.py) -> outputs/milestone1/
#   ./run.sh milestone1/<script>.py               solver checks: mms.py, check_fan_solvers.py, plot_geometry.py
#   ./run.sh objective1/distance_search.py        objective 1: distance method only (settings objective1/config.py)
#   ./run.sh objective1/paper_check_jiang2002.py  objective 1: reproduction of Jiang et al. 2002, Model 1
#   ./run.sh objective2/optimize.py --stage 1     objective 2 stage 1: distance seeds + FAN check (settings objective2/config.py)
#   ./run.sh objective2/optimize.py --stage 2 --box 25   objective 2 stage 2: FAN GA in a +-25 (or 50) mm box
#   ./run.sh --fan-solver linearproblem ...       FAN pressure step with a new FEniCSx LinearProblem every step
#                                                 (plain FEniCSx, ~2x slower); default "fast" = DarcySolver reused
# objective2/optimize.py and objective1/paper_check_jiang2002.py get pygad installed in the container first.
cd "$(dirname "$0")"
solver=fast; args=()
while [[ $# -gt 0 ]]; do
  if [[ "$1" == --fan-solver ]]; then solver="$2"; shift 2; else args+=("$1"); shift; fi
done
set -- "${args[@]}"
script=main.py
if [[ "$1" == *.py ]]; then script="$1"; shift; fi
setup=true
if [[ "$script" == *optimize.py || "$script" == *paper_check_jiang2002.py ]]; then setup="pip install -q --no-deps --target /tmp/pylib pygad cloudpickle && export PYTHONPATH=/tmp/pylib:\$PYTHONPATH"; fi
# --shm-size: MPI uses /dev/shm in every process; Docker's 64 MB default made 2 of 32
# parallel workers die with SIGBUS (Entry 52).
docker run --rm --shm-size=4g -u "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp -e RTM_FAN_SOLVER="$solver" \
  -v "$PWD":/work -w /work dolfinx/dolfinx:stable bash -c "$setup && python3 \"\$0\" \"\$@\"" "$script" "$@"

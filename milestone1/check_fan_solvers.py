"""Check that both FAN pressure solvers give the same result, and time them (README "FAN solver").

    ./run.sh milestone1/check_fan_solvers.py      (2 layouts x 2 solvers, fine 4 / 0.8 mm mesh, in parallel; ~5 min)

  fast           DarcySolver: forms, matrix and LU built once, refilled every FAN step
  linearproblem  a new FEniCSx LinearProblem every FAN step (plain FEniCSx, nothing reused)
Layouts: the physical experiment (mid-edge -> mid-edge) and corner -> corner. Prints the largest difference in
node fill time and in the five objectives, and the run time of each solver.
"""
import os
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
import multiprocessing
import sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from rtm.config import RTMConfig   # noqa: E402

L, W = RTMConfig().L, RTMConfig().W
LAYOUTS = {"experiment mid->mid": ([(0.0, W / 2)], [(L, W / 2)]), "corner->corner": ([(0.0, 0.0)], [(L, W)])}
NAMES = ("fill_time_s", "dry_spot_m2", "weld_line_m2", "wasted_resin_m2", "trapped_air_m2")


def run(gates, vents, solver):
    from rtm.objective import simulate
    r = simulate(gates, vents, fan_solver=solver)
    return {k: r[k] for k in NAMES + ("t_fill", "run_time_s", "fan_steps")}


if __name__ == "__main__":
    jobs = [(name, g, v, s) for name, (g, v) in LAYOUTS.items() for s in ("fast", "linearproblem")]
    with ProcessPoolExecutor(len(jobs), mp_context=multiprocessing.get_context("spawn")) as ex:
        res = dict(zip([(j[0], j[3]) for j in jobs], ex.map(run, *zip(*[j[1:] for j in jobs]))))
    for name in LAYOUTS:
        a, b = res[(name, "fast")], res[(name, "linearproblem")]
        dt = np.abs(a["t_fill"] - b["t_fill"]).max()
        dobj = max(abs(a[k] - b[k]) / max(abs(a[k]), 1e-30) for k in NAMES)
        print(f"{name}: fill {a['fill_time_s']:.2f} s vs {b['fill_time_s']:.2f} s; max |node fill time diff| "
              f"{dt:.2e} s; max relative objective diff {dobj:.2e}; {a['fan_steps']} FAN steps; run time "
              f"fast {a['run_time_s']:.1f} s ({1e3 * a['run_time_s'] / a['fan_steps']:.1f} ms/step), linearproblem "
              f"{b['run_time_s']:.1f} s ({1e3 * b['run_time_s'] / b['fan_steps']:.1f} ms/step)", flush=True)

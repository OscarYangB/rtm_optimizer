"""Objective 1: the distance method (Jiang, Zhang & Wang 2002) picks the best gates and vents. No flow simulation.

    ./run.sh objective1/distance_search.py          settings: objective1/config.py
    ./run.sh objective1/distance_search.py --plot   only redraw the images from results.csv

For each placement (boundary: gates and vents on the outline; free: anywhere), each shape and each (gates,
vents) case, EVERY combination of candidate gate positions is scored with
rtm/distance.py: the vents follow from the gates (each group cut off during the fill gets a vent at its
farthest node, largest groups first) and PI = d_vent/d_max + 1000 A_v/A (paper Eq. 1). The lowest PI wins;
equal-PI layouts (symmetry) are counted, and the first in grid order is shown.
Group areas are true areas (nearest-node share of the part, so the answer does not depend on the grid; Entry 112).
Writes outputs/objective1_distance/results.csv, run.log (the printed log) and one image per configuration,
<placement>/<shape>/<case>.png.
"""
import os
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
import csv
import datetime
import multiprocessing
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from rtm.config import OUTPUTS_ROOT   # noqa: E402
from rtm.distance import DistanceModel   # noqa: E402
from objective1.config import CASES, DISTANCE_H, GATE_H, K, L, PLACEMENTS, W, config   # noqa: E402

OUT = os.path.join(ROOT, OUTPUTS_ROOT, "objective1_distance")
MODELS = {}


def model(shape):
    if shape not in MODELS:
        MODELS[shape] = DistanceModel(config(shape), h=DISTANCE_H)
    return MODELS[shape]


def candidates(shape, placement):
    """Candidate gate positions [m]. free: nodes of the GATE_H grid (odd node counts -> corners and edge
    midpoints are nodes) inside the part. boundary: points along each edge, an even number of ~GATE_H steps
    per edge (corners and edge midpoints included; on the rectangle = the grid's boundary nodes)."""
    V = np.array(config(shape).outline); E = np.roll(V, -1, 0) - V
    if placement == "boundary":
        pts = [a + k / n * e for a, e in zip(V, E) for n in [max(2, 2 * round(np.hypot(*e) / (2 * GATE_H)))] for k in range(n)]
        return [tuple(p) for p in pts]
    n = [2 * round(s / (2 * GATE_H)) + 1 for s in (L, W)]
    xy = np.stack(np.meshgrid(np.linspace(0, L, n[0]), np.linspace(0, W, n[1]), indexing="ij"), -1).reshape(-1, 2)
    inside = (E[:, 0] * (xy[:, None, 1] - V[:, 1]) - E[:, 1] * (xy[:, None, 0] - V[:, 0]) >= -1e-9).all(1)
    return [tuple(p) for p in xy[inside]]


def score_chunk(shape, n_vents, edge_only, gate_sets):
    m = model(shape)
    return [m.layout(list(g), n_vents, edge_only=edge_only)["PI"] for g in gate_sets]


def say(text):
    """Print and append to the run log, outputs/objective1_distance/run.log."""
    print(text, flush=True)
    with open(f"{OUT}/run.log", "a") as fh:
        fh.write(text + "\n")


def layout_figure(r):
    """One image per configuration: the part, its distance grid, the candidate gates, and the gates / vents picked."""
    shape, pl = r["shape"], r["placement"]; m = model(shape); cand = np.array(candidates(shape, pl)) * 1e3
    fig, ax = plt.subplots(figsize=(8, 6.2))
    ax.add_patch(plt.Polygon(np.array(config(shape).outline) * 1e3, fill=False, lw=1.5))
    ax.plot(*(m.xy * 1e3).T, ".", ms=1, c="0.8", label=f"distance grid ({DISTANCE_H * 1e3:g} mm)")
    ax.plot(*cand.T, "+", ms=5, mew=0.7, c="0.5", label=f"candidate gates ({len(cand)}, ~{GATE_H * 1e3:g} mm apart)")
    for key, mk, face, lab in (("gates (x,y) [mm]", "^", "tab:red", "gate (inlet)"), ("vents (x,y) [mm]", "s", "tab:blue", "vent (outlet)")):
        p = np.array([tuple(map(float, t.strip("()").split(","))) for t in r[key].split()])
        ax.plot(*p.T, mk, ms=15, mfc=face, mec="k", ls="", label=lab)
        for x, y in p:
            ax.annotate(f"({x:.1f}, {y:.1f})", (x, y), textcoords="offset points", xytext=(0, 12 if mk == "^" else -18),
                        ha="center", fontsize=9, color=face, fontweight="bold")
    ax.set(aspect="equal", xlim=(-30, L * 1e3 + 30), ylim=(-30, W * 1e3 + 30), xlabel="x [mm]", ylabel="y [mm]")
    ax.set_title(f"{shape}, {r['case']}, {'gates and vents on the boundary' if pl == 'boundary' else 'free placement'}: PI = {float(r['PI [-]']):.4f} (d_vent/d_max {float(r['d_vent/d_max [-]']):.4f}, "
                 f"area without vent {float(r['A_v (area without vent) [% of part]']):.2f} %)\n"
                 f"{r['layouts scored [-]']} layouts scored, {r['equal-PI layouts [-]']} with the same best PI (symmetry), first shown",
                 fontsize=9)
    ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2)
    fig.text(0.5, 0.01, f"Objective 1: distance method only (Jiang et al. 2002, Eq. 1: PI = d_vent/d_max + 1000 A_v/A), "
             f"isotropic K = {K:.0e} m², no flow simulation", ha="center", fontsize=7)
    os.makedirs(f"{OUT}/{pl}/{shape}", exist_ok=True)
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(f"{OUT}/{pl}/{shape}/{r['case']}.png", dpi=200); plt.close(fig)


if __name__ == "__main__":
    if "--plot" in sys.argv:   # redraw the images from results.csv, no search
        with open(f"{OUT}/results.csv", newline="") as fh:
            for r in csv.DictReader(fh):
                layout_figure(r)
        raise SystemExit(f"-> {OUT}/<placement>/<placement>/<shape>/<case>.png")
    t0 = time.perf_counter()
    os.makedirs(OUT, exist_ok=True)
    open(f"{OUT}/run.log", "w").close()   # one log per run
    say(f"objective 1 distance search, {datetime.datetime.now().isoformat(timespec='seconds')}, isotropic K = {K:.0e} m^2, "
        f"distance grid {DISTANCE_H * 1e3:g} mm, gate grid {GATE_H * 1e3:g} mm, {os.cpu_count()} processes")
    rows, n_evals = [], 0
    with ProcessPoolExecutor(os.cpu_count(), mp_context=multiprocessing.get_context("spawn")) as ex:
        for pl, (shape, cases) in [(pl, sc) for pl in PLACEMENTS for sc in CASES.items()]:
            cand = candidates(shape, pl)
            for ng, nv in cases:
                tic = time.perf_counter()
                combos = list(combinations(cand, ng))
                k = 4 * os.cpu_count()
                pi = np.empty(len(combos))
                for j, r in enumerate(ex.map(score_chunk, [shape] * k, [nv] * k, [pl == "boundary"] * k,
                                                    [combos[j::k] for j in range(k)])):
                    pi[j::k] = r
                best = int(np.argmin(pi)); ties = int(np.isclose(pi, pi[best], rtol=0, atol=1e-9).sum())
                gates = list(combos[best]); r = model(shape).layout(gates, nv, edge_only=pl == "boundary")
                n_evals += len(combos)
                rows.append({"placement": pl, "shape": shape, "case": f"{ng}G{nv}V", "gates [-]": ng, "vents [-]": nv,
                             "gates (x,y) [mm]": " ".join(f"({x*1e3:.1f},{y*1e3:.1f})" for x, y in gates),
                             "vents (x,y) [mm]": " ".join(f"({x*1e3:.1f},{y*1e3:.1f})" for x, y in r["vents"]),
                             "PI [-]": round(r["PI"], 4), "d_vent/d_max [-]": round(r["d_vent"] / model(shape).d_max, 4),
                             "A_v (area without vent) [% of part]": round(100 * r["A_v"] / model(shape).area.sum(), 3),
                             "groups [-]": r["n_groups"], "equal-PI layouts [-]": ties,
                             "candidate gates [-]": len(cand), "layouts scored [-]": len(combos),
                             "time [s]": round(time.perf_counter() - tic, 1)})
                say(" | ".join(f"{k} {v}" for k, v in rows[-1].items()))
    with open(f"{OUT}/results.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    for r in rows:
        layout_figure(r)

    from main import append_history
    append_history(f"{OUTPUTS_ROOT}/performance_log.csv", {
        "timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "experiment": f"objective1 isotropic K={K:.0e}",
        "fan_solver": "", "sub_run": "objective1_distance_search", "placement": "", "n_evaluations [-]": n_evals,
        "total_run_time [s]": round(time.perf_counter() - t0, 3)})
    say(f"{n_evals} layouts in {time.perf_counter() - t0:.0f} s -> {OUT}/results.csv, <placement>/<shape>/<case>.png")

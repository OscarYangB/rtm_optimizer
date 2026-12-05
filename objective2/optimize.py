"""Objective 2: two-stage gate/vent optimisation (see README.md). Settings: objective2/config.py.

    ./run.sh objective2/optimize.py --stage 1            # distance seeds + one FAN run each -> outputs/objective2_two_stage/seeds.csv
    ./run.sh objective2/optimize.py --stage 2 --box 25   # FAN GA in a +-25 mm box -> outputs/objective2_two_stage/box_25mm/
    ./run.sh objective2/optimize.py --stage 2 --box 50   # FAN GA in a +-50 mm box -> outputs/objective2_two_stage/box_50mm/
    ./run.sh objective2/optimize.py --stage 1 --plot     # redraw the seed flow figures
    ./run.sh objective2/optimize.py --stage 2 --box 25 --plot   # redraw the box figures and the seed-vs-box comparison
    add --smoke for a quick logic check (coarse mesh, tiny GA, *_smoke folder; delete it after)

Material: isotropic K = 1e-10 m^2 (objective2/config.py, = objective 1). Cases: n gates + n vents, n = 1 ... 5.
  Stage 1  distance seed (rtm/distance.py, no flow simulation): the objective-1 answer (rectangle, free placement,
           every layout scored) when objective 1 has the case (1G1V, 2G2V); otherwise a GA over gate NODE IDs
           (12 mm grid incl. corners and edge midpoints) minimising PI = d_vent/d_max + 1000 A_v/A (paper Eq. 1).
  Stage 1b every seed is simulated once with FAN on the fine 4 / 0.8 mm mesh -> seeds.csv + seeds/<case>/figures/.
  Stage 2  FAN GA (rtm/objective.py, 5 objectives: fill time, dry spot, weld line, wasted resin, trapped air;
           pygad NSGA-II sort). Every port coordinate stays within +-box of the seed; the first population is the
           seed + random layouts in the box. Runs on the COARSE 8 / 1.6 mm mesh (ranking only).
  Stage 2b the TOP_FINE best coarse layouts (no trapped air first, then fill time) + the seed are re-simulated
           on the fine mesh; only fine-mesh numbers are reported. Best = no trapped air, then shortest fill.
  Output   box_<N>mm/<case>/figures/ (flow figures of the best layout, seed vs best), and, over all finished boxes,
           comparison.csv, comparison_objectives.png (5 objectives, change vs seed), comparison_layouts.png.
"""
import os
import sys
# One BLAS/OpenMP thread per process: the parallelism comes from one simulation per CPU core.
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")   # before numpy is imported
import argparse
import csv
import datetime
import multiprocessing
import time
import numpy as np
import pygad   # ./run.sh objective2/optimize.py installs it in the container
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.chdir(ROOT)                        # outputs/ paths are relative to the project root
from rtm.config import RTMConfig, OUTPUTS_ROOT   # noqa: E402
from rtm.distance import DistanceModel   # noqa: E402
from objective2.config import (CFG, MATERIAL, OUT, OBJ1_RESULTS, MAX_PORTS, SEED_NODE_H, BOXES_MM, POP,   # noqa: E402
                               GENERATIONS, COARSE, TOP_FINE)   # noqa: E402

PENALTY = 1e9                         # fitness of a layout that cannot be simulated
NAMES = ("fill_time_s", "dry_spot_m2", "weld_line_m2", "wasted_resin_m2", "trapped_air_m2")   # = rtm.objective.NAMES
R_PORT = CFG.gate_diameter / 2        # [m] 5 mm (placeholder port size)
MIN_GAP = CFG.gate_diameter + 0.002   # [m] port centres closer than 12 mm -> holes touch


def snap(p):
    """A port centre within one port radius of an edge is moved onto the edge, so it becomes a
    clean semicircle (or quarter circle in a corner) instead of a sliver."""
    s = lambda v, hi: 0.0 if v < R_PORT else hi if v > hi - R_PORT else float(v)
    return (s(p[0], CFG.L), s(p[1], CFG.W))


def ports(solution, n_gates):
    """GA genes (x1, y1, x2, y2, ...) [m] -> (gates, vents) lists of snapped (x, y)."""
    p = [snap(solution[i:i + 2]) for i in range(0, len(solution), 2)]
    return p[:n_gates], p[n_gates:]


def overlap(points):
    P = np.asarray(points)
    D = np.hypot(*(P[:, None] - P[None]).transpose(2, 0, 1))
    return bool((D[np.triu_indices(len(P), 1)] < MIN_GAP).any())


def mm(points):
    return " ".join(f"({x*1e3:.1f},{y*1e3:.1f})" for x, y in points)   # m -> mm, display only


# ---------------- stage 1: distance-based seed (Jiang et al. 2002) ----------------
def seed_layout(n_gates, n_vents):
    """Stage 1 as in Jiang et al. 2002 Sec. 2.3: each gate is a NODE ID, not a continuous (x, y) (Entry 94).
    Candidate nodes = a coarse grid of about SEED_NODE_H spacing with an even number of intervals, so the
    corners and edge midpoints are nodes (29 x 21 = 609 nodes, close to the paper's Model 1 mesh of 562 nodes).
    Distances, vents and PI are still computed on the 4 mm distance grid."""
    model = DistanceModel(CFG)
    n = [2 * round(s / (2 * SEED_NODE_H)) + 1 for s in (CFG.L, CFG.W)]
    nodes = np.stack(np.meshgrid(np.linspace(0, CFG.L, n[0]), np.linspace(0, CFG.W, n[1]), indexing="ij"),
                     -1).reshape(-1, 2)   # [m]

    def gates_of(solution):
        return [snap(tuple(nodes[int(k)])) for k in solution]

    def fitness(ga, solution, idx):
        gates = gates_of(solution)
        r = model.layout(gates, n_vents)
        return -(r["PI"] + (1e4 if overlap(gates + r["vents"]) else 0.0))   # > any trapped-air term

    ga = pygad.GA(num_generations=100, sol_per_pop=40, num_parents_mating=10,
                  num_genes=n_gates, gene_type=int, fitness_func=fitness,
                  gene_space=range(len(nodes)),
                  keep_elitism=2, crossover_type="uniform", mutation_type="random",
                  mutation_probability=0.2, mutation_by_replacement=True,
                  random_seed=10 * n_gates + n_vents, suppress_warnings=True)
    ga.run()
    gates = gates_of(ga.best_solution(ga.last_generation_fitness)[0])
    r = model.layout(gates, n_vents)
    return dict(n_gates=n_gates, n_vents=n_vents, gates=gates, vents=[snap(v) for v in r["vents"]],
                PI=r["PI"], d_vent=r["d_vent"], A_v=r["A_v"], n_groups=r["n_groups"])


def objective1_seed(n):
    """Seed for n gates + n vents from objective 1 (rectangle, free placement, exhaustive), or None if objective 1
    does not have the case. Its gates are re-scored here, which gives the same vents (same model and K)."""
    import re
    if not os.path.exists(OBJ1_RESULTS):
        return None
    with open(OBJ1_RESULTS, newline="") as fh:
        row = next((r for r in csv.DictReader(fh) if (r["placement"], r["shape"], r["case"]) == ("free", "rectangle", f"{n}G{n}V")), None)
    if row is None:
        return None
    gates = [snap((float(a) / 1e3, float(b) / 1e3)) for a, b in re.findall(r"\(([-\d.]+),([-\d.]+)\)", row["gates (x,y) [mm]"])]
    r = DistanceModel(CFG).layout(gates, n)
    return dict(n_gates=n, n_vents=n, gates=gates, vents=[snap(v) for v in r["vents"]], PI=r["PI"], d_vent=r["d_vent"],
                A_v=r["A_v"], n_groups=r["n_groups"], source="objective 1 (all layouts scored)")


# ---------------- FAN evaluation (separate processes) ----------------
def fan_eval(gates, vents, mesh):
    from rtm.objective import simulate   # imported in the worker (MPI/PETSc never in the parent)
    r = simulate(gates, vents, **MATERIAL, **mesh)
    return {k: r[k] for k in NAMES + ("pore_volume_m2", "completed", "run_time_s")}


def fan_figures(gates, vents, mesh, figures_dir, fill_time):
    from rtm.objective import simulate
    # about 10 isochrones whatever the fill time (60 s would leave 0-1 lines for a 30-70 s fill)
    step = next((s for s in (5, 10, 15, 30, 60, 120, 300, 600, 900, 1800) if fill_time / s <= 12), 3600)
    simulate(gates, vents, figures_dir=figures_dir, isochrone_interval_s=step, **MATERIAL, **mesh)


def parallel(fn, arg_list, workers):
    """starmap in fresh (spawned) processes. ProcessPoolExecutor, not Pool: if a worker dies
    (e.g. SIGBUS), the run stops with an error instead of hanging forever (Entry 52)."""
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(min(workers, len(arg_list)), mp_context=multiprocessing.get_context("spawn")) as ex:
        return list(ex.map(fn, *zip(*arg_list)))


# ---------------- stage 2: narrow FAN GA around the seed ----------------
def make_fitness(n_gates, mesh):
    def fitness(ga, solution, idx):
        from rtm.objective import objectives   # in the worker process (gmsh needs its main thread)
        gates, vents = ports(solution, n_gates)
        if overlap(gates + vents):
            return (-PENALTY,) * len(NAMES)
        try:
            f = objectives(gates, vents, **MATERIAL, **mesh)
        except Exception as e:   # unmeshable layout
            print(f"layout {mm(gates)} / {mm(vents)} failed: {e}", flush=True)
            return (-PENALTY,) * len(NAMES)
        return tuple(-x for x in f) if np.all(np.isfinite(f)) else (-PENALTY,) * len(NAMES)
    return fitness


def rank_key(r):
    """Stage 2 priority, same as the stage 1 score: no trapped air first, then the shortest fill."""
    return (r["trapped_air_m2"] > 0, r["fill_time_s"])


def best_fill(fitness):
    """Shortest fill time [s] of the layouts without trapped air in a population (nan if none is
    free of it, Entry 73); fitness = minus the objectives."""
    F = -np.asarray(fitness)
    free = F[:, 4] == 0
    return float(F[free, 0].min()) if free.any() else float("nan")


def narrow_ga(seed, mesh, pop, generations, workers, box=BOXES_MM[0] / 1e3, rng_seed=None, include_seed=True):
    """FAN GA with every port coordinate within +-box of the seed. Defaults = objective2/config.py;
    box = --box; rng_seed / include_seed were for the old box test (legacy/optimize_box_test.py).
    Returns (evaluated layouts, wall time [s], best fill time of generation 0, 1, ..., generations)."""
    n_g = seed["n_gates"]
    rng_seed = n_g if rng_seed is None else rng_seed
    x0 = np.ravel(seed["gates"] + seed["vents"])
    top = np.tile([CFG.L, CFG.W], len(x0) // 2)
    lo, hi = np.clip(x0 - box, 0, top), np.clip(x0 + box, 0, top)
    rng = np.random.default_rng(rng_seed)
    rand = rng.uniform(lo, hi, (pop - include_seed, x0.size))
    init = np.vstack([x0, rand]) if include_seed else rand   # (seed +) random layouts in the box
    history = []

    def on_generation(g):
        if not history:
            history.append(best_fill(g.previous_generation_fitness))   # generation 0
        history.append(best_fill(g.last_generation_fitness))
        print(f"  {n_g}G{n_g}V generation {g.generations_completed}/{generations}, "
              f"{time.perf_counter() - tic:.0f} s, best coarse fill {history[-1]:.1f} s", flush=True)

    tic = time.perf_counter()
    ga = pygad.GA(num_generations=generations, initial_population=init, num_parents_mating=8,
                  fitness_func=make_fitness(n_g, mesh),
                  gene_space=[dict(low=a, high=b) for a, b in zip(lo, hi)],
                  keep_elitism=2, crossover_type="uniform", mutation_type="random",
                  mutation_probability=0.2, mutation_by_replacement=True, save_solutions=True,
                  parallel_processing=["process", workers], random_seed=rng_seed, suppress_warnings=True,
                  on_generation=on_generation)
    ga.run()
    rows = {}
    for sol, fit in zip(ga.solutions, ga.solutions_fitness):   # every layout evaluated
        gates, vents = ports(sol, n_g)
        if fit[0] > -PENALTY:
            rows[mm(gates) + mm(vents)] = dict(gates=gates, vents=vents,
                                               **{k: -v for k, v in zip(NAMES, fit)})
    return list(rows.values()), time.perf_counter() - tic, history


# ---------------- figure: distance map with seed and best layout ----------------
def fig_case(path, seed, best):
    model = DistanceModel(CFG)
    d = model.fill_distance(seed["gates"]).reshape(model.shape)
    X, Y = (model.xy[:, k].reshape(model.shape) * 1e3 for k in (0, 1))   # m -> mm for display
    fig, ax = plt.subplots(figsize=(8, 6))
    cs = ax.contourf(X, Y, d * 1e3, 20, cmap="viridis")
    fig.colorbar(cs, label="distance to nearest seed gate, stretched by √(Kx/Ky) [mm]")
    for lay, face, lab in ((seed, "white", "seed (distance)"), (best, "red", "best (FAN GA)")):
        g, v = np.array(lay["gates"]) * 1e3, np.array(lay["vents"]) * 1e3
        ax.plot(*g.T, "^", ms=11, mfc=face, mec="k", ls="", label=f"gates, {lab}")
        ax.plot(*v.T, "s", ms=10, mfc=face, mec="k", ls="", label=f"vents, {lab}")
    ax.set(xlabel="x [mm]", ylabel="y [mm]", aspect="equal", xlim=(-10, CFG.L * 1e3 + 10),
           ylim=(-10, CFG.W * 1e3 + 10))
    ax.set_title(f"{seed['n_gates']} gate(s), {seed['n_vents']} vent(s): seed PI = {seed['PI']:.3f}, "
                 f"seed fill {seed['fill_time_s']:.1f} s -> best fill {best['fill_time_s']:.1f} s", fontsize=9)
    ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2)
    caption = RTMConfig(sub_run="caption", gates=best["gates"], vents=best["vents"], **MATERIAL).param_caption()
    fig.text(0.5, 0.01, caption.replace("  μ", "\nμ"), ha="center", fontsize=6)
    fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(path, dpi=CFG.figure_dpi); plt.close(fig)


def objectives_figure(path, case, seed, best):
    """Bar chart: the 5 objectives of the distance seed and of the stage-2 best (one case; seeds.csv / results.csv rows)."""
    keys = [("fill_time [s]", "fill time [s]"), ("dry_spot [% pore]", "dry spot [% pore vol.]"),
            ("weld_line [% pore]", "weld line [% pore vol.]"), ("wasted_resin [% pore]", "wasted resin [% pore vol.]"),
            ("trapped_air [% pore]", "trapped air [% pore vol.]")]
    fig, axs = plt.subplots(1, 5, figsize=(16, 3.8))
    for ax, (k, lab) in zip(axs, keys):
        v = [float(seed["FAN " + k]), float(best["best " + k])]
        b = ax.bar(["distance seed", "GA-refined"], v, color=["0.6", "tab:red"])
        ax.bar_label(b, fmt="%.3g", fontsize=8)
        ax.set_title(lab + (f"\n{100 * (v[1] / v[0] - 1):+.1f} %" if v[0] > 0 else "\n(seed = 0)"), fontsize=9)
        ax.margins(y=0.2)
    fig.suptitle(f"{case}\nseed:       gates {seed['gates (x,y) [mm]']}   vents {seed['vents (x,y) [mm]']} mm\n"
                 f"GA-refined: gates {best['best gates (x,y) [mm]']}   vents {best['best vents (x,y) [mm]']} mm",
                 fontsize=8)
    fig.text(0.5, 0.01, "All objectives minimised; fine 4/0.8 mm mesh.  " + CFG.param_caption().split(",  1 gate")[0],
             ha="center", fontsize=6.5)
    fig.tight_layout(rect=(0, 0.04, 1, 0.9)); fig.savefig(path, dpi=CFG.figure_dpi); plt.close(fig)


def objectives_figures(out, seeds_csv):
    """objectives_seed_vs_best.png for every case of a finished objective-2 box."""
    with open(seeds_csv, newline="") as fh:
        by_case = {f"{r['n_gates']}G_{r['n_vents']}V": r for r in csv.DictReader(fh)}
    with open(f"{out}/results.csv", newline="") as fh:
        for r in csv.DictReader(fh):
            objectives_figure(f"{out}/{r['case']}/figures/objectives_seed_vs_best.png", r["case"], by_case[r["case"]], r)


METRICS = [("fill_time [s]", "fill time [s]"), ("dry_spot [% pore]", "dry spot [% pore]"),
           ("weld_line [% pore]", "weld line [% pore]"), ("wasted_resin [% pore]", "wasted resin [% pore]"),
           ("trapped_air [% pore]", "trapped air [% pore]")]


def compare_boxes(root):
    """Seed vs the best layout of each finished box (+-25, +-50 mm), every case: comparison.csv (the 5 objectives and
    the change vs the seed), comparison_objectives.png and comparison_layouts.png (where the ports moved)."""
    import re
    pts = lambda t: np.array([(float(a), float(b)) for a, b in re.findall(r"\(([-\d.]+),([-\d.]+)\)", t)])   # mm
    with open(f"{root}/seeds.csv", newline="") as fh:
        seeds = {f"{r['n_gates']}G_{r['n_vents']}V": r for r in csv.DictReader(fh)}
    boxes = {}
    for b in BOXES_MM:
        if os.path.exists(f"{root}/box_{b:g}mm/results.csv"):
            with open(f"{root}/box_{b:g}mm/results.csv", newline="") as fh:
                boxes[b] = {r["case"]: r for r in csv.DictReader(fh)}
    if not boxes:
        return
    cases = [c for c in seeds if any(c in v for v in boxes.values())]
    rows = []
    for c in cases:
        row = {"case": c, "seed gates (x,y) [mm]": seeds[c]["gates (x,y) [mm]"], "seed vents (x,y) [mm]": seeds[c]["vents (x,y) [mm]"]}
        for b, res in boxes.items():
            if c in res:
                row[f"+-{b:g} mm best gates (x,y) [mm]"] = res[c]["best gates (x,y) [mm]"]
                row[f"+-{b:g} mm best vents (x,y) [mm]"] = res[c]["best vents (x,y) [mm]"]
        for k, _ in METRICS:
            sv = float(seeds[c]["FAN " + k]); row[f"seed {k}"] = sv
            for b, res in boxes.items():
                if c in res:
                    bv = float(res[c]["best " + k]); row[f"+-{b:g} mm {k}"] = bv
                    row[f"+-{b:g} mm {k} change [%]"] = round(100 * (bv / sv - 1), 2) if sv > 0 else ""
        rows.append(row)
    write_csv(f"{root}/comparison.csv", rows)

    labels = ["seed (distance)"] + [f"best, +-{b:g} mm box" for b in boxes]
    colours = ["0.6", "tab:orange", "tab:red"]
    fig, axs = plt.subplots(len(cases), len(METRICS), figsize=(3.4 * len(METRICS), 2.6 * len(cases)), squeeze=False)
    for i, c in enumerate(cases):
        for j, (k, lab) in enumerate(METRICS):
            ax = axs[i, j]
            v = [float(seeds[c]["FAN " + k])] + [float(res[c]["best " + k]) if c in res else np.nan for res in boxes.values()]
            bars = ax.bar(range(len(v)), v, color=colours[:len(v)])
            ax.bar_label(bars, labels=[f"{x:.3g}" + ("" if n == 0 or v[0] <= 0 or not np.isfinite(x) else f"\n{100 * (x / v[0] - 1):+.0f}%")
                                       for n, x in enumerate(v)], fontsize=7)
            ax.set_xticks([]); ax.margins(y=0.35)
            ax.set_title(f"{c}: {lab}", fontsize=8)
    fig.legend([plt.Rectangle((0, 0), 1, 1, color=col) for col in colours[:len(labels)]], labels, loc="upper center",
               ncol=len(labels), fontsize=9)
    fig.text(0.5, 0.005, "Objective 2: the 5 FAN objectives (all minimised; fine 4 / 0.8 mm mesh) of the distance seed and of the "
             "stage-2 best in each search box; % = change vs the seed.  " + CFG.param_caption().split(",  1 gate")[0],
             ha="center", fontsize=6.5)
    fig.tight_layout(rect=(0, 0.02, 1, 0.96)); fig.savefig(f"{root}/comparison_objectives.png", dpi=CFG.figure_dpi); plt.close(fig)

    fig, axs = plt.subplots(1, len(cases), figsize=(4.6 * len(cases), 3.9), squeeze=False)
    for ax, c in zip(axs[0], cases):
        ax.add_patch(plt.Rectangle((0, 0), CFG.L * 1e3, CFG.W * 1e3, fill=False, lw=1.2))
        sg, sv = pts(seeds[c]["gates (x,y) [mm]"]), pts(seeds[c]["vents (x,y) [mm]"])
        for b, ls in zip(boxes, (":", "--")):
            for x, y in np.vstack([sg, sv]):
                ax.add_patch(plt.Rectangle((x - b, y - b), 2 * b, 2 * b, fill=False, ls=ls, lw=0.6, ec="0.5"))
        for (g, v), col, lab in zip([(sg, sv)] + [(pts(res[c]["best gates (x,y) [mm]"]), pts(res[c]["best vents (x,y) [mm]"]))
                                                   for res in boxes.values() if c in res], ["white", "tab:orange", "tab:red"], labels):
            ax.plot(*g.T, "^", ms=10, mfc=col, mec="k", ls="", label=f"{lab}: gate")
            ax.plot(*v.T, "s", ms=9, mfc=col, mec="k", ls="", label=f"{lab}: vent")
        ax.set(aspect="equal", xlim=(-60, CFG.L * 1e3 + 60), ylim=(-60, CFG.W * 1e3 + 60), title=c, xlabel="x [mm]", ylabel="y [mm]")
    axs[0, 0].legend(fontsize=6.5, loc="upper left", bbox_to_anchor=(0, -0.2), ncol=3)
    fig.suptitle("Objective 2: where the ports moved. White = distance seed, orange / red = best in the +-25 / +-50 mm box "
                 "(dotted / dashed squares = the boxes)", fontsize=9)
    fig.tight_layout(); fig.savefig(f"{root}/comparison_layouts.png", dpi=CFG.figure_dpi); plt.close(fig)
    print(f"-> {root}/comparison.csv, comparison_objectives.png, comparison_layouts.png", flush=True)


def load_seeds(path):
    """Seeds written by an earlier run (stage 1 + 1b) -> same dicts as seed_layout + fan_eval."""
    import re
    pts = lambda t: [(float(a) / 1e3, float(b) / 1e3) for a, b in re.findall(r"\(([-\d.]+),([-\d.]+)\)", t)]
    with open(path, newline="") as fh:
        return [dict(n_gates=int(r["n_gates"]), n_vents=int(r["n_vents"]), PI=float(r["PI [-]"]),
                     gates=pts(r["gates (x,y) [mm]"]), vents=pts(r["vents (x,y) [mm]"]),
                     fill_time_s=float(r["FAN fill_time [s]"]),
                     trapped_pct=float(r["FAN trapped_air [% pore]"]))
                for r in csv.DictReader(fh)]


def rank_corr(a, b):
    """Spearman rank correlation of two equal-length lists."""
    ra, rb = (np.argsort(np.argsort(v)) for v in (a, b))
    return float(np.corrcoef(ra, rb)[0, 1])


def write_csv(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


def pct(v, pore):
    return round(100 * v / pore, 4)   # volume as % of the total pore volume


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", type=int, choices=(1, 2), required=True,
                    help="1: distance seeds + FAN check; 2: FAN GA around the stage-1 seeds")
    ap.add_argument("--box", type=float, default=BOXES_MM[0], help="stage 2: search box half-width [mm]")
    ap.add_argument("--smoke", action="store_true", help="coarse mesh, tiny GA: logic check only")
    ap.add_argument("--plot", action="store_true", help="only redraw the figures of a finished run")
    args = ap.parse_args()
    t_start = time.perf_counter()
    workers = os.cpu_count()
    sfx = "_smoke" if args.smoke else ""
    if args.smoke:   # 20 / 4 mm GA mesh, 8 / 1.6 mm "fine" mesh, 2 cases, tiny GA
        fine, coarse, pop, gens, n_max, top_fine = COARSE, dict(h_far=0.02, h_port=0.004), 8, 2, 2, 4
    else:
        fine, coarse, pop, gens, n_max, top_fine = {}, COARSE, POP, GENERATIONS, MAX_PORTS, TOP_FINE
    seeds_csv = f"{OUT}{sfx}/seeds.csv"
    out = f"{OUT}{sfx}/box_{args.box:g}mm"

    if args.plot:   # redraw only, no optimisation
        if args.stage == 1:
            parallel(fan_figures, [(s["gates"], s["vents"], fine, f"{OUT}{sfx}/seeds/{s['n_gates']}G_{s['n_vents']}V/figures",
                                    s["fill_time_s"]) for s in load_seeds(seeds_csv)], workers)
            print(f"-> {OUT}{sfx}/seeds/<g>G_<v>V/figures/")
        else:
            objectives_figures(out, seeds_csv)
            print(f"-> {out}/<n>G_<n>V/figures/objectives_seed_vs_best.png")
            compare_boxes(f"{OUT}{sfx}")
        raise SystemExit

    if args.stage == 1:
        os.makedirs(os.path.dirname(seeds_csv), exist_ok=True)
        # stage 1: distance seed for every case n gates + n vents: objective 1's answer if it has the case,
        # otherwise the GA over the same distance score (numpy only, in parallel)
        seeds = [objective1_seed(n) for n in range(1, n_max + 1)]
        ga = [n for n, sd in zip(range(1, n_max + 1), seeds) if sd is None]
        for n, sd in zip(ga, parallel(seed_layout, [(n, n) for n in ga], workers) if ga else []):
            seeds[n - 1] = dict(sd, source="GA on the distance score")
        print(f"stage 1 (distance seeds) done, {time.perf_counter() - t_start:.0f} s", flush=True)

        # stage 1b: one fine-mesh FAN run per seed (one parallel wave)
        fan = parallel(fan_eval, [(s["gates"], s["vents"], fine) for s in seeds], workers)
        for s, f in zip(seeds, fan):
            s.update(f)
        write_csv(seeds_csv, [{
            "n_gates": s["n_gates"], "n_vents": s["n_vents"], "seed source": s["source"], "PI [-]": round(s["PI"], 4),
            "n_trapped_air_groups [-]": s["n_groups"], "d_vent (stretched) [mm]": round(s["d_vent"] * 1e3, 1),
            "A_v (dry-spot area) [% of part]": round(100 * s["A_v"] / (CFG.L * CFG.W), 3),
            "gates (x,y) [mm]": mm(s["gates"]), "vents (x,y) [mm]": mm(s["vents"]),
            "FAN fill_time [s]": round(s["fill_time_s"], 2),
            "FAN dry_spot [% pore]": pct(s["dry_spot_m2"], s["pore_volume_m2"]),
            "FAN weld_line [% pore]": pct(s["weld_line_m2"], s["pore_volume_m2"]),
            "FAN wasted_resin [% pore]": pct(s["wasted_resin_m2"], s["pore_volume_m2"]),
            "FAN trapped_air [% pore]": pct(s["trapped_air_m2"], s["pore_volume_m2"]),
            "FAN completed": s["completed"]} for s in seeds])
        # flow simulation figures of every seed (isochrones, pressure stages)
        parallel(fan_figures, [(s["gates"], s["vents"], fine, f"{OUT}{sfx}/seeds/{s['n_gates']}G_{s['n_vents']}V/figures",
                                s["fill_time_s"]) for s in seeds], workers)
        print(f"stage 1b (FAN on {len(seeds)} seeds) done, {time.perf_counter() - t_start:.0f} s -> {seeds_csv}, "
              f"{OUT}{sfx}/seeds/<n>G_<n>V/figures/", flush=True)
        from main import append_history   # dolfinx import in the parent only after every worker is done
        append_history(f"{OUTPUTS_ROOT}/performance_log.csv", {
            "timestamp": datetime.datetime.now().isoformat(timespec="seconds"), "experiment": CFG.experiment, "fan_solver": CFG.fan_solver,
            "sub_run": f"objective2{sfx}_stage1_seeds", "placement": "", "n_evaluations [-]": len(seeds),
            "total_run_time [s]": round(time.perf_counter() - t_start, 3)})
        raise SystemExit

    if not os.path.exists(seeds_csv):
        raise SystemExit(f"{seeds_csv} not found: run ./run.sh objective2/optimize.py --stage 1{' --smoke' * args.smoke} first")
    seeds = load_seeds(seeds_csv)
    os.makedirs(out, exist_ok=True)
    print(f"stage 2: {len(seeds)} seeds from {seeds_csv}, box +-{args.box:g} mm -> {out}", flush=True)

    # stage 2: narrow GA on the coarse mesh, then 2b: fine-mesh re-check of the best layouts
    results = []
    for n in range(1, n_max + 1):
        seed = next(s for s in seeds if s["n_gates"] == n and s["n_vents"] == n)
        print(f"stage 2: {n} gate(s), {n} vent(s), seed fill {seed['fill_time_s']:.1f} s (fine)", flush=True)
        rows, wall, _ = narrow_ga(seed, coarse, pop, gens, workers, box=args.box / 1e3)
        rows.sort(key=rank_key)
        tic = time.perf_counter()
        top = rows[:top_fine]
        key = mm(seed["gates"]) + mm(seed["vents"])   # the seed is always re-checked: a coarse-mesh
        top += [r for r in rows[top_fine:] if mm(r["gates"]) + mm(r["vents"]) == key]   # noise pocket must not drop it
        for r, f in zip(top, parallel(fan_eval, [(r["gates"], r["vents"], fine) for r in top], workers)):
            r["fine"] = f
        wall_fine = time.perf_counter() - tic
        top = [r for r in top if r["fine"]["completed"]]
        rho = rank_corr([r["fill_time_s"] for r in top], [r["fine"]["fill_time_s"] for r in top])
        best = dict(min(top, key=lambda r: rank_key(r["fine"])))
        best.update(best.pop("fine"))   # report the fine-mesh objectives
        case_dir = f"{out}/{n}G_{n}V"
        os.makedirs(f"{case_dir}/data", exist_ok=True)
        write_csv(f"{case_dir}/data/evaluations.csv", [{
            "gates (x,y) [mm]": mm(r["gates"]), "vents (x,y) [mm]": mm(r["vents"]),
            "coarse fill_time [s]": round(r["fill_time_s"], 2),
            **{f"coarse {k}": r[k] for k in NAMES[1:]},
            "fine fill_time [s]": round(r["fine"]["fill_time_s"], 2) if "fine" in r else "",
            **{f"fine {k[:-3]} [% pore]": pct(r["fine"][k], r["fine"]["pore_volume_m2"]) if "fine" in r else ""
               for k in NAMES[1:]}} for r in rows])
        results.append(dict(case=f"{n}G_{n}V", seed=seed, best=best, n_evals=len(rows), wall=wall,
                            wall_fine=wall_fine, rho=rho, n_fine=len(top)))
        print(f"  best fill {best['fill_time_s']:.1f} s fine (seed {seed['fill_time_s']:.1f} s); "
              f"{len(rows)} coarse layouts in {wall:.0f} s, {len(top)} fine re-checks in {wall_fine:.0f} s; "
              f"coarse/fine rank correlation {rho:.2f}", flush=True)

    # figures and summary (dolfinx only in spawned workers)
    parallel(fan_figures, [(r["best"]["gates"], r["best"]["vents"], fine, f"{out}/{r['case']}/figures",
                            r["best"]["fill_time_s"]) for r in results], workers)
    overall = min(results, key=lambda r: r["best"]["fill_time_s"])
    table = []
    for r in results:
        fig_case(f"{out}/{r['case']}/figures/seed_vs_best.png", r["seed"], r["best"])
        s, b, pore = r["seed"], r["best"], r["best"]["pore_volume_m2"]
        table.append({
            "case": r["case"], "seed PI [-]": round(s["PI"], 4), "seed fill_time [s]": round(s["fill_time_s"], 2),
            "seed trapped_air [% pore]": s["trapped_pct"],
            "best fill_time [s]": round(b["fill_time_s"], 2),
            "best fill_time ideal vacuum [s]": round(b["fill_time_s"] * CFG.dp / CFG.dp_ideal, 2),
            "best dry_spot [% pore]": pct(b["dry_spot_m2"], pore),
            "best weld_line [% pore]": pct(b["weld_line_m2"], pore),
            "best wasted_resin [% pore]": pct(b["wasted_resin_m2"], pore),
            "best trapped_air [% pore]": pct(b["trapped_air_m2"], pore),
            "best gates (x,y) [mm]": mm(b["gates"]), "best vents (x,y) [mm]": mm(b["vents"]),
            "coarse layouts evaluated [-]": r["n_evals"], "fine re-checks [-]": r["n_fine"],
            "coarse/fine fill-time rank correlation [-]": round(r["rho"], 3),
            "GA wall time (coarse) [s]": round(r["wall"], 1), "re-check wall time (fine) [s]": round(r["wall_fine"], 1),
            "overall best": r is overall})
    write_csv(f"{out}/results.csv", table)
    objectives_figures(out, seeds_csv)
    compare_boxes(f"{OUT}{sfx}")   # seed vs every finished box

    from main import append_history   # dolfinx import in the parent only after every worker is done
    stamp = datetime.datetime.now().isoformat(timespec="seconds")
    for r in results:
        append_history(f"{OUTPUTS_ROOT}/performance_log.csv", {
            "timestamp": stamp, "experiment": CFG.experiment, "fan_solver": CFG.fan_solver,
            "sub_run": f"objective2{sfx}_box_{args.box:g}mm_{r['case']}", "placement": "",
            "n_evaluations [-]": r["n_evals"] + r["n_fine"],
            "total_run_time [s]": round(r["wall"] + r["wall_fine"], 3)})
    print("\n" + "\n".join(f"{t['case']}: seed {t['seed fill_time [s]']:8.1f} s -> best {t['best fill_time [s]']:8.1f} s"
                           f"  gates {t['best gates (x,y) [mm]']}  vents {t['best vents (x,y) [mm]']}" for t in table))
    b = overall["best"]
    print(f"\nOVERALL BEST: {overall['case']}, fill {b['fill_time_s']:.1f} s (fine mesh), gates {mm(b['gates'])} mm, "
          f"vents {mm(b['vents'])} mm -> {out}/results.csv")
    print(f"Optimisation completed in {time.perf_counter() - t_start:.0f} s")

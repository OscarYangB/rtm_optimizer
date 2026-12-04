"""Gate/vent optimisation: distance-seeded (Jiang et al. 2002) narrow GA on the FAN model (Okabe et al. 2017).
Run 5 (Entry 68): both stages see trapped air (pore volume cut off from every vent before it fills).

    ./run.sh optimize.py            # full run -> outputs/ga_distance/
    ./run.sh optimize.py --smoke    # quick logic check: coarse mesh, tiny GA -> outputs/ga_distance_smoke/

Why: the wide GA (legacy/optimize_wide.py) placed ports at random over the whole part and
converged poorly. Here every case starts from a layout that is already good by geometry.

Stage 1  seed, no flow simulation (rtm/distance.py, ~50 ms per layout). For every number of
         gates and vents (1-5 x 1-5) a GA over the gate positions minimises
         PI = d_fill/d_max + 1000 A_v/A (d_fill = distance to the last point to fill, A_v = area
         cut off from every vent = trapped air; see rtm/distance.py for runs 3-5);
         the vents follow from the gates by the paper's rule (one vent at the farthest point of
         each cut-off region, largest regions first).
Stage 1b every seed is simulated once with FAN (one parallel wave) -> seeds.csv.
Stage 2  narrow FAN GA, for 1 gate + 1 vent ... 5 gates + 5 vents (rtm/objective.py): the team's
         4-objective GA (fill time, dry spot, weld line, wasted resin) + trapped air (Entry 68)
         = 5 objectives, pygad NSGA-II sort, but
         every port coordinate may move only +-SEARCH_BOX around the seed, and the first
         population is the seed plus random layouts in that box. The GA runs on the COARSE mesh
         (8 / 1.6 mm, ~10x faster) only to rank layouts (Entry 46, team decision).
Stage 2b the TOP_FINE best layouts of the coarse GA (by rank_key: no trapped air first, then coarse
         fill time) are re-simulated on the
         production 4 / 0.8 mm mesh (one parallel wave). Only these fine-mesh numbers are reported;
         the coarse-vs-fine rank correlation of fill time is printed as a check of the ranking.
The best layout of a case is the re-checked layout with no trapped air and the shortest fine-mesh
fill time (rank_key, same priority as the stage 1 score; all five objectives are reported). Material = Experiment 1 (K = diag(2e-9, 1e-9) m^2), baseline vacuum.
If outputs/ga_distance/seeds.csv exists, stages 1 and 1b are skipped and the seeds are read from it.
(Previous wide-search version: legacy/optimize_wide.py.)
"""
import os
# One BLAS/OpenMP thread per process: the parallelism comes from one simulation per CPU core.
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")   # before numpy is imported
import argparse
import csv
import datetime
import multiprocessing
import time
import numpy as np
import pygad   # ./run.sh optimize.py installs it in the container
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from rtm.config import RTMConfig, OUTPUTS_ROOT
from rtm.distance import DistanceModel

MAX_PORTS = 5                         # 1-5 gates, 1-5 vents
SEARCH_BOX = 0.025                    # [m] stage 2: each port coordinate moves +-25 mm around the seed
POP, GENERATIONS = 32, 10             # stage 2: one population = one wave on 32 cores
COARSE = dict(h_far=0.008, h_port=0.0016)   # [m] stage 2 GA mesh (ranking only)
TOP_FINE = 32                         # stage 2b: layouts re-simulated on the fine mesh
PENALTY = 1e9                         # fitness of a layout that cannot be simulated
NAMES = ("fill_time_s", "dry_spot_m2", "weld_line_m2", "wasted_resin_m2", "trapped_air_m2")   # = rtm.objective.NAMES
CFG = RTMConfig()                     # Experiment 1 material, default 4 / 0.8 mm mesh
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
    model = DistanceModel(CFG)

    def fitness(ga, solution, idx):
        gates = ports(solution, n_gates)[0]
        r = model.layout(gates, n_vents)
        return -(r["PI"] + (1e4 if overlap(gates + r["vents"]) else 0.0))   # > any trapped-air term

    ga = pygad.GA(num_generations=100, sol_per_pop=40, num_parents_mating=10,
                  num_genes=2 * n_gates, fitness_func=fitness,
                  gene_space=[dict(low=0, high=CFG.L), dict(low=0, high=CFG.W)] * n_gates,
                  keep_elitism=2, crossover_type="uniform", mutation_type="random",
                  mutation_probability=0.2, mutation_by_replacement=True,
                  random_seed=10 * n_gates + n_vents, suppress_warnings=True)
    ga.run()
    solution = ga.best_solution(ga.last_generation_fitness)[0]
    gates = ports(solution, n_gates)[0]
    r = model.layout(gates, n_vents)
    return dict(n_gates=n_gates, n_vents=n_vents, gates=gates, vents=[snap(v) for v in r["vents"]],
                PI=r["PI"], d_vent=r["d_vent"], A_v=r["A_v"], n_groups=r["n_groups"])


# ---------------- FAN evaluation (separate processes) ----------------
def fan_eval(gates, vents, mesh):
    from rtm.objective import simulate   # imported in the worker (MPI/PETSc never in the parent)
    r = simulate(gates, vents, **mesh)
    return {k: r[k] for k in NAMES + ("pore_volume_m2", "completed", "run_time_s")}


def fan_figures(gates, vents, mesh, figures_dir, fill_time):
    from rtm.objective import simulate
    # about 10 isochrones whatever the fill time (60 s would leave 0-1 lines for a 30-70 s fill)
    step = next((s for s in (5, 10, 15, 30) if fill_time / s <= 12), 60)
    simulate(gates, vents, figures_dir=figures_dir, isochrone_interval_s=step, **mesh)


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
            f = objectives(gates, vents, **mesh)
        except Exception as e:   # unmeshable layout
            print(f"layout {mm(gates)} / {mm(vents)} failed: {e}", flush=True)
            return (-PENALTY,) * len(NAMES)
        return tuple(-x for x in f) if np.all(np.isfinite(f)) else (-PENALTY,) * len(NAMES)
    return fitness


def rank_key(r):
    """Stage 2 priority, same as the stage 1 score: no trapped air first, then the shortest fill."""
    return (r["trapped_air_m2"] > 0, r["fill_time_s"])


def best_fill(fitness):
    """Shortest fill time [s] of the layouts without trapped air in a population (all layouts if
    none is free of it); fitness = minus the objectives."""
    F = -np.asarray(fitness)
    free = F[:, 4] == 0
    return float(F[free, 0].min() if free.any() else F[:, 0].min())


def narrow_ga(seed, mesh, pop, generations, workers, box=SEARCH_BOX, rng_seed=None, include_seed=True):
    """FAN GA with every port coordinate within +-box of the seed. Defaults = optimize.py run;
    box / rng_seed / include_seed are for the search-box test (utils/optimize_box_test.py).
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
    caption = RTMConfig(sub_run="caption", gates=best["gates"], vents=best["vents"]).param_caption()
    fig.text(0.5, 0.01, caption.replace("  μ", "\nμ"), ha="center", fontsize=6)
    fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(path, dpi=CFG.figure_dpi); plt.close(fig)


def load_seeds(path):
    """Seeds written by an earlier run (stage 1 + 1b) -> same dicts as seed_layout + fan_eval."""
    import re
    pts = lambda t: [(float(a) / 1e3, float(b) / 1e3) for a, b in re.findall(r"\(([-\d.]+),([-\d.]+)\)", t)]
    with open(path, newline="") as fh:
        return [dict(n_gates=int(r["n_gates"]), n_vents=int(r["n_vents"]), PI=float(r["PI [-]"]),
                     gates=pts(r["gates (x,y) [mm]"]), vents=pts(r["vents (x,y) [mm]"]),
                     fill_time_s=float(r["FAN fill_time [s]"])) for r in csv.DictReader(fh)]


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
    ap.add_argument("--smoke", action="store_true", help="coarse mesh, tiny GA: logic check only")
    args = ap.parse_args()
    t_start = time.perf_counter()
    workers = os.cpu_count()
    if args.smoke:   # 20 / 4 mm GA mesh, 8 / 1.6 mm "fine" mesh, 2 cases, tiny GA
        fine, coarse, pop, gens, n_max, top_fine, out = (COARSE, dict(h_far=0.02, h_port=0.004), 8, 2, 2, 4,
                                                         f"{OUTPUTS_ROOT}/ga_distance_smoke")
    else:
        fine, coarse, pop, gens, n_max, top_fine, out = ({}, COARSE, POP, GENERATIONS, MAX_PORTS, TOP_FINE,
                                                         f"{OUTPUTS_ROOT}/ga_distance")
    os.makedirs(out, exist_ok=True)

    if os.path.exists(f"{out}/seeds.csv"):   # stages 1 + 1b done by an earlier run
        seeds = load_seeds(f"{out}/seeds.csv")
        print(f"stages 1 + 1b skipped: {len(seeds)} seeds read from {out}/seeds.csv", flush=True)
    else:
        # stage 1: distance seeds for every (gates, vents) pair, in parallel (numpy only)
        pairs = [(g, v) for g in range(1, n_max + 1) for v in range(1, n_max + 1)]
        seeds = parallel(seed_layout, pairs, workers)
        print(f"stage 1 (distance seeds) done, {time.perf_counter() - t_start:.0f} s", flush=True)

        # stage 1b: one fine-mesh FAN run per seed (one parallel wave)
        fan = parallel(fan_eval, [(s["gates"], s["vents"], fine) for s in seeds], workers)
        for s, f in zip(seeds, fan):
            s.update(f)
        write_csv(f"{out}/seeds.csv", [{
            "n_gates": s["n_gates"], "n_vents": s["n_vents"], "PI [-]": round(s["PI"], 4),
            "n_trapped_air_groups [-]": s["n_groups"], "d_vent (stretched) [mm]": round(s["d_vent"] * 1e3, 1),
            "A_v (dry-spot area) [% of part]": round(100 * s["A_v"] / (CFG.L * CFG.W), 3),
            "gates (x,y) [mm]": mm(s["gates"]), "vents (x,y) [mm]": mm(s["vents"]),
            "FAN fill_time [s]": round(s["fill_time_s"], 2),
            "FAN dry_spot [% pore]": pct(s["dry_spot_m2"], s["pore_volume_m2"]),
            "FAN weld_line [% pore]": pct(s["weld_line_m2"], s["pore_volume_m2"]),
            "FAN wasted_resin [% pore]": pct(s["wasted_resin_m2"], s["pore_volume_m2"]),
            "FAN trapped_air [% pore]": pct(s["trapped_air_m2"], s["pore_volume_m2"]),
            "FAN completed": s["completed"]} for s in seeds])
        print(f"stage 1b (FAN on {len(seeds)} seeds) done, {time.perf_counter() - t_start:.0f} s -> "
              f"{out}/seeds.csv", flush=True)

    # stage 2: narrow GA on the coarse mesh, then 2b: fine-mesh re-check of the best layouts
    results = []
    for n in range(1, n_max + 1):
        seed = next(s for s in seeds if s["n_gates"] == n and s["n_vents"] == n)
        print(f"stage 2: {n} gate(s), {n} vent(s), seed fill {seed['fill_time_s']:.1f} s (fine)", flush=True)
        rows, wall, _ = narrow_ga(seed, coarse, pop, gens, workers)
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
            "seed trapped_air [% pore]": pct(s["trapped_air_m2"], s["pore_volume_m2"]) if "trapped_air_m2" in s else "",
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

    from main import append_history   # dolfinx import in the parent only now, after every GA
    stamp = datetime.datetime.now().isoformat(timespec="seconds")
    for r in results:
        append_history(f"{OUTPUTS_ROOT}/performance_log.csv", {
            "timestamp": stamp, "experiment": CFG.experiment,
            "sub_run": f"{os.path.basename(out)}_{r['case']}", "placement": "",
            "n_evaluations [-]": r["n_evals"] + r["n_fine"],
            "total_run_time [s]": round(r["wall"] + r["wall_fine"], 3)})
    print("\n" + "\n".join(f"{t['case']}: seed {t['seed fill_time [s]']:8.1f} s -> best {t['best fill_time [s]']:8.1f} s"
                           f"  gates {t['best gates (x,y) [mm]']}  vents {t['best vents (x,y) [mm]']}" for t in table))
    b = overall["best"]
    print(f"\nOVERALL BEST: {overall['case']}, fill {b['fill_time_s']:.1f} s (fine mesh), gates {mm(b['gates'])} mm, "
          f"vents {mm(b['vents'])} mm -> {out}/results.csv")
    print(f"Optimisation completed in {time.perf_counter() - t_start:.0f} s")

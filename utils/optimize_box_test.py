"""Does the narrow GA work? Search-box test of optimize.py (Entry 56, team request).

    ./run.sh utils/optimize_box_test.py            # ~3 h on 32 cores -> outputs/ga_distance/box_test/
    ./run.sh utils/optimize_box_test.py --smoke    # logic check, tiny GA -> outputs/ga_distance_smoke/box_test/

Question: optimize.py lets every port move only +-25 mm around its distance seed. If the box is
doubled to +-50 mm, does the GA still end at the same layout (the ±25 mm best, results.csv)?

Test 1  for 1G1V ... 5G5V: the same GA (same population, generations, mesh, objectives) with a
        +-50 mm box, REPEATS times with different random starts. The distance seed is NOT put in
        the first population, so each run has to find the good region itself; with the seed in it,
        elitism would keep every run anchored to the seed.
        The TOP_FINE_EACH best layouts of each run are re-simulated on the fine mesh (one wave per
        case); a run's best = its re-checked layout with the shortest fine fill time.
        Converged = every run ends within MATCH_MM of the ±25 mm best (each port, after pairing
        gates with gates and vents with vents) with a fill time within MATCH_PCT.
Test 2  ground truth for 1G1V (2 design variables once the vent is fixed): the gate on a GRID_MM grid over
        the whole part, vent fixed at the ±25 mm best vent, coarse mesh. Its best
        GRID_FINE points with dry spot <= DRY_MAX are re-checked on the fine mesh. The GA works for 1G1V if it lands
        within one grid step of the grid optimum.

Reads outputs/ga_distance/seeds.csv, results.csv and <case>/data/evaluations.csv (the ±25 mm optimize.py run).
Writes outputs/ga_distance/box_test/:
    summary.csv                               one row per case and run
    <n>G_<n>V/data/evaluations.csv            every layout of every run (coarse, fine if re-checked)
    <n>G_<n>V/data/history.csv                best coarse fill time per generation, per run
    <n>G_<n>V/figures/layouts.png             seed, +-25 / +-50 mm boxes, ±25 mm best, each run's best
    <n>G_<n>V/figures/convergence.png         best coarse fill time vs generation
    1G_1V/data/grid.csv, figures/grid_map.png Test 2
"""
import os
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
import argparse
import csv
import datetime
import itertools
import re
import sys
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from optimize import (CFG, COARSE, POP, GENERATIONS, NAMES, SEARCH_BOX, mm, snap, overlap, fan_eval,  # noqa: E402
                      parallel, narrow_ga, load_seeds, write_csv, pct)
from rtm.config import OUTPUTS_ROOT   # noqa: E402

BOX = 0.050             # [m] doubled search box (team request); --box changes it
LABEL = "±50 mm"
REPEATS = 3             # independent GA runs per case
TOP_FINE_EACH = 10      # fine re-checks per run (3 x 10 + 2 grid points <= 32 = one wave)
MATCH_MM = 10.0         # [mm] "same layout": every port within one port diameter
MATCH_PCT = 2.0         # [%]  and fill time within 2 %
GRID_MM = 10.0          # [mm] Test 2 gate grid
GRID_FINE = 2           # Test 2 points re-checked on the fine mesh
DRY_MAX = 0.1           # [% pore] Test 2: a gate with more dry spot does not count as a solution (a centre
                        # gate fills fast but traps air in 3 corners; fill time alone would pick it)
COLORS = ("tab:blue", "tab:green", "tab:purple", "tab:orange", "tab:brown")


def pts(text):
    return [(float(a) / 1e3, float(b) / 1e3) for a, b in re.findall(r"\(([-\d.]+),([-\d.]+)\)", text)]


def match_mm(a, b, n_g):
    """Per-port distances [mm] between layouts a and b (lists of gates + vents [m]), pairing gates
    with gates and vents with vents so that the total distance is smallest."""
    out = []
    for A, B in ((a[:n_g], b[:n_g]), (a[n_g:], b[n_g:])):
        A, B = np.array(A), np.array(B)
        out += min((np.hypot(*(A - B[list(p)]).T) for p in itertools.permutations(range(len(B)))),
                   key=lambda d: d.sum()).tolist()
    return [1e3 * d for d in out]


def fig_layouts(path, case, seed, ref, runs):
    fig, ax = plt.subplots(figsize=(8, 6.2))
    ax.add_patch(plt.Rectangle((0, 0), CFG.L * 1e3, CFG.W * 1e3, fill=False, lw=1.5))
    for p in seed["gates"] + seed["vents"]:
        for b, ls in ((SEARCH_BOX, "--"), (BOX, ":")):
            x, y = (np.clip([p[0] - b, p[0] + b], 0, CFG.L) * 1e3, np.clip([p[1] - b, p[1] + b], 0, CFG.W) * 1e3)
            ax.add_patch(plt.Rectangle((x[0], y[0]), x[1] - x[0], y[1] - y[0], fill=False, ls=ls, lw=0.8, ec="0.5"))
    lays = [("distance seed", seed, "white", 12)] + [("±25 mm best", ref, "red", 11)]
    lays += [(f"{LABEL} run {k + 1}", r, COLORS[k], 8) for k, r in enumerate(runs)]
    for lab, lay, c, ms in lays:
        g, v = np.array(lay["gates"]) * 1e3, np.array(lay["vents"]) * 1e3
        ax.plot(*g.T, "^", ms=ms, mfc=c, mec="k", ls="", label=f"{lab}: {lay['fill_time_s']:.1f} s")
        ax.plot(*v.T, "s", ms=ms - 1, mfc=c, mec="k", ls="")
    ax.plot([], [], "k--", lw=0.8, label="±25 mm box"); ax.plot([], [], "k:", lw=0.8, label=f"{LABEL} box")
    ax.set(xlabel="x [mm]", ylabel="y [mm]", aspect="equal", xlim=(-10, CFG.L * 1e3 + 10), ylim=(-10, CFG.W * 1e3 + 10),
           title=f"{case}: best layouts (▲ gates, ■ vents), fine-mesh fill time")
    ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=2)
    fig.text(0.5, 0.01, CFG.param_caption().split(",  1 gate")[0], ha="center", fontsize=6)
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(path, dpi=CFG.figure_dpi, bbox_inches="tight"); plt.close(fig)


def fig_convergence(path, case, histories, ref_coarse, seed_coarse):
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for k, h in enumerate(histories):
        ax.plot(range(len(h)), np.minimum.accumulate(h), "o-", color=COLORS[k], ms=4, label=f"{LABEL} run {k + 1}")
    ax.axhline(ref_coarse, color="red", ls="--", label=f"±25 mm best: {ref_coarse:.1f} s")
    if seed_coarse:
        ax.axhline(seed_coarse, color="0.5", ls=":", label=f"distance seed: {seed_coarse:.1f} s")
    ax.set(xlabel="generation [-]", ylabel="best fill time so far, coarse mesh [s]",
           title=f"{case}: GA convergence, population {POP}, {LABEL} box, seed not in generation 0")
    ax.title.set_fontsize(9); ax.legend(fontsize=8); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(path, dpi=CFG.figure_dpi, bbox_inches="tight"); plt.close(fig)


def fig_grid(path, X, Y, T, marks, dry, vent):
    fig, ax = plt.subplots(figsize=(8, 6))
    cs = ax.contourf(X, Y, T, 25, cmap="viridis_r")
    fig.colorbar(cs, label="fill time, coarse mesh [s]")
    ax.contour(X, Y, T, cs.levels[::3], colors="w", linewidths=0.4)
    if dry:
        ax.plot(*np.array(dry).T * 1e3, ".", color="w", ms=3, label=f"dry spot > {DRY_MAX} % pore (not a solution)")
    for lab, p, m, c in marks:
        ax.plot(p[0] * 1e3, p[1] * 1e3, m, ms=10, mfc=c, mec="k", ls="", label=lab)
    ax.set(xlabel="gate x [mm]", ylabel="gate y [mm]", aspect="equal",
           title=f"1G1V ground truth: gate on a {GRID_MM:.0f} mm grid, vent fixed at {mm([vent])} mm\n"
                 f"optimum = fastest gate with dry spot ≤ {DRY_MAX} % pore")
    ax.title.set_fontsize(9)
    ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=2)
    fig.tight_layout(); fig.savefig(path, dpi=CFG.figure_dpi, bbox_inches="tight"); plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--smoke", action="store_true", help="tiny GA, 2 cases, very coarse meshes: logic check only")
    ap.add_argument("--box", type=float, default=50.0, help="search box [mm]; 0 = whole part (Entry 58)")
    ap.add_argument("--cases", type=int, default=5, help="run 1G1V ... <cases>G<cases>V")
    args = ap.parse_args()
    BOX = args.box / 1e3 if args.box > 0 else max(CFG.L, CFG.W)   # whole part: every box clips to the part
    LABEL = f"±{args.box:.0f} mm" if args.box > 0 else "whole-part"
    t0 = time.perf_counter()
    workers = os.cpu_count()
    src = f"{OUTPUTS_ROOT}/ga_distance"
    if args.smoke:
        fine, coarse, pop, gens, n_max, reps, top_each, grid_mm = (COARSE, dict(h_far=0.02, h_port=0.004),
                                                                  8, 2, 2, 2, 3, 60.0)
        out = f"{OUTPUTS_ROOT}/ga_distance_smoke/box_test"
    else:
        fine, coarse, pop, gens, n_max, reps, top_each, grid_mm = {}, COARSE, POP, GENERATIONS, 5, REPEATS, \
                                                                  TOP_FINE_EACH, GRID_MM
        out = f"{src}/box_test_" + (f"{args.box:.0f}mm" if args.box > 0 else "whole_part")
    n_max = min(n_max, args.cases)
    seeds = {f"{s['n_gates']}G_{s['n_vents']}V": s for s in load_seeds(f"{src}/seeds.csv")}
    refs = {r["case"]: r for r in csv.DictReader(open(f"{src}/results.csv"))}
    stamp = datetime.datetime.now().isoformat(timespec="seconds")
    perf = []   # performance_log rows, written at the end (main.py imports dolfinx: never before a pygad fork)

    # ---- Test 2 first (short): 1G1V gate grid, vent fixed ----
    ref1 = refs["1G_1V"]
    vent = pts(ref1["best vents (x,y) [mm]"])[0]
    xs = np.arange(0, CFG.L * 1e3 + 1e-9, grid_mm) / 1e3
    ys = np.arange(0, CFG.W * 1e3 + 1e-9, grid_mm) / 1e3
    grid = [snap((x, y)) for x in xs for y in ys]
    ok = [g for g in grid if not overlap([g, vent])]
    tic = time.perf_counter()
    grid_res = parallel(fan_eval, [([g], [vent], coarse) for g in ok], workers)
    wall_grid = time.perf_counter() - tic
    gt = {g: r["fill_time_s"] for g, r in zip(ok, grid_res) if r["completed"]}
    gd = {g: pct(r["dry_spot_m2"], r["pore_volume_m2"]) for g, r in zip(ok, grid_res) if r["completed"]}
    grid_best = sorted([g for g in gt if gd[g] <= DRY_MAX], key=gt.get)[:GRID_FINE]
    grid_fast = min(gt, key=gt.get)   # fastest ignoring dry spot, for comparison only
    print(f"Test 2: {len(ok)} grid gates in {wall_grid:.0f} s; best coarse fill with dry spot <= {DRY_MAX} %: "
          f"{gt[grid_best[0]]:.1f} s at {mm([grid_best[0]])} mm; fastest ignoring dry spot: {gt[grid_fast]:.1f} s "
          f"at {mm([grid_fast])} mm (dry spot {gd[grid_fast]:.1f} %)", flush=True)
    perf.append({
        "timestamp": stamp, "experiment": CFG.experiment, "sub_run": f"{os.path.basename(os.path.dirname(out))}"
        f"_box_test_1G_1V_grid", "placement": "", "n_evaluations [-]": len(ok), "total_run_time [s]": round(wall_grid, 3)})

    # ---- Test 1: +-50 mm GA, REPEATS runs per case ----
    summary = []
    for n in range(1, n_max + 1):
        case = f"{n}G_{n}V"
        seed, ref = seeds[case], refs[case]
        ref_lay = dict(gates=pts(ref["best gates (x,y) [mm]"]), vents=pts(ref["best vents (x,y) [mm]"]),
                       fill_time_s=float(ref["best fill_time [s]"]))
        ref_eval = list(csv.DictReader(open(f"{src}/{case}/data/evaluations.csv")))
        ref_coarse = min(float(r["coarse fill_time [s]"]) for r in ref_eval)
        seed_key = (mm(seed["gates"]), mm(seed["vents"]))
        seed_coarse = next((float(r["coarse fill_time [s]"]) for r in ref_eval
                            if (r["gates (x,y) [mm]"], r["vents (x,y) [mm]"]) == seed_key), None)
        runs, rows_all, histories = [], [], []
        for k in range(reps):
            print(f"{case} run {k + 1}/{reps} ({LABEL}, seed not in generation 0)", flush=True)
            rows, wall, hist = narrow_ga(seed, coarse, pop, gens, workers, box=BOX,
                                         rng_seed=100 * (k + 1) + n, include_seed=False)
            rows.sort(key=lambda r: r["fill_time_s"])
            for r in rows:
                r["run"] = k + 1
            runs.append(dict(rows=rows, wall=wall)); rows_all += rows; histories.append(hist)
            perf.append({
                "timestamp": stamp, "experiment": CFG.experiment,
                "sub_run": f"{os.path.basename(os.path.dirname(out))}_box_test_{case}_run{k + 1}", "placement": "",
                "n_evaluations [-]": len(rows), "total_run_time [s]": round(wall, 3)})
        # fine re-check: top_each of every run (+ the grid optimum for 1G1V), one wave
        check = [r for run in runs for r in run["rows"][:top_each]]
        extra = [dict(gates=[g], vents=[vent], run="grid", fill_time_s=gt[g]) for g in grid_best] if n == 1 else []
        tic = time.perf_counter()
        for r, f in zip(check + extra, parallel(fan_eval, [(r["gates"], r["vents"], fine) for r in check + extra],
                                                workers)):
            r["fine"] = f
        wall_fine = time.perf_counter() - tic
        perf.append({
            "timestamp": stamp, "experiment": CFG.experiment,
            "sub_run": f"{os.path.basename(os.path.dirname(out))}_box_test_{case}_fine", "placement": "",
            "n_evaluations [-]": len(check + extra), "total_run_time [s]": round(wall_fine, 3)})
        bests = []
        for k, run in enumerate(runs):
            done = [r for r in run["rows"][:top_each] if r["fine"]["completed"]]
            b = min(done, key=lambda r: r["fine"]["fill_time_s"])
            lay = dict(gates=b["gates"], vents=b["vents"], fill_time_s=b["fine"]["fill_time_s"])
            d = match_mm(lay["gates"] + lay["vents"], ref_lay["gates"] + ref_lay["vents"], n)
            dt = 100 * (lay["fill_time_s"] / ref_lay["fill_time_s"] - 1)
            pore = b["fine"]["pore_volume_m2"]
            bests.append(lay)
            summary.append({
                "case": case, "run": k + 1, "box [mm]": LABEL, "seed fill_time [s]": round(seed["fill_time_s"], 2),
                "±25 mm best fill_time (±25 mm) [s]": ref_lay["fill_time_s"], "fill_time [s]": round(lay["fill_time_s"], 2),
                "fill_time vs ±25 mm best [%]": round(dt, 2),
                "dry_spot [% pore]": pct(b["fine"]["dry_spot_m2"], pore),
                "weld_line [% pore]": pct(b["fine"]["weld_line_m2"], pore),
                "wasted_resin [% pore]": pct(b["fine"]["wasted_resin_m2"], pore),
                "max port distance to ±25 mm best [mm]": round(max(d), 1),
                "mean port distance to ±25 mm best [mm]": round(float(np.mean(d)), 1),
                "same layout as ±25 mm best": max(d) <= MATCH_MM and abs(dt) <= MATCH_PCT,
                **({"gate distance to grid optimum [mm]": round(1e3 * float(np.hypot(*(np.array(lay["gates"][0])
                    - grid_best[0]))), 1), "grid optimum fill_time [s]": round(extra[0]["fine"]["fill_time_s"], 2)}
                   if n == 1 else {}),
                "gates (x,y) [mm]": mm(lay["gates"]), "vents (x,y) [mm]": mm(lay["vents"]),
                "best coarse fill_time gen 0 [s]": round(histories[k][0], 2),
                "best coarse fill_time final [s]": round(min(histories[k]), 2),
                "coarse layouts evaluated [-]": len(run["rows"]), "GA wall time (coarse) [s]": round(run["wall"], 1)})
            print(f"  {case} run {k + 1}: fill {lay['fill_time_s']:.2f} s ({dt:+.1f} % vs ±25 mm best), "
                  f"ports {max(d):.0f} mm max / {np.mean(d):.0f} mm mean from ±25 mm best", flush=True)

        case_dir = f"{out}/{case}"
        os.makedirs(f"{case_dir}/data", exist_ok=True); os.makedirs(f"{case_dir}/figures", exist_ok=True)
        write_csv(f"{case_dir}/data/evaluations.csv", [{
            "run": r["run"], "gates (x,y) [mm]": mm(r["gates"]), "vents (x,y) [mm]": mm(r["vents"]),
            "coarse fill_time [s]": round(r["fill_time_s"], 2),
            "fine fill_time [s]": round(r["fine"]["fill_time_s"], 2) if "fine" in r else "",
            **{f"fine {k[:-3]} [% pore]": pct(r["fine"][k], r["fine"]["pore_volume_m2"]) if "fine" in r else ""
               for k in NAMES[1:]}} for r in rows_all + extra])
        write_csv(f"{case_dir}/data/history.csv", [{"generation": g, **{f"run {k + 1} best coarse fill_time [s]":
                   round(h[g], 2) for k, h in enumerate(histories)}} for g in range(len(histories[0]))])
        fig_layouts(f"{case_dir}/figures/layouts.png", case, seed, ref_lay, bests)
        fig_convergence(f"{case_dir}/figures/convergence.png", case, histories, ref_coarse, seed_coarse)

        if n == 1:   # Test 2 outputs
            fine_of = {r["gates"][0]: r["fine"] for r in extra}
            write_csv(f"{case_dir}/data/grid.csv", [{
                "gate (x,y) [mm]": mm([g]), "vent (x,y) [mm]": mm([vent]), "coarse fill_time [s]": round(t, 2),
                "coarse dry_spot [% pore]": gd[g],
                "fine fill_time [s]": round(fine_of[g]["fill_time_s"], 2) if g in fine_of else "",
                "fine dry_spot [% pore]": pct(fine_of[g]["dry_spot_m2"], fine_of[g]["pore_volume_m2"]) if g in fine_of else ""}
                for g, t in sorted(gt.items(), key=lambda i: i[1])])
            T = np.full((len(xs), len(ys)), np.nan)
            for i, x in enumerate(xs):
                for j, y in enumerate(ys):
                    T[i, j] = gt.get(snap((x, y)), np.nan)
            X, Y = np.meshgrid(xs * 1e3, ys * 1e3, indexing="ij")
            marks = [(f"grid optimum: {extra[0]['fine']['fill_time_s']:.1f} s fine", grid_best[0], "*", "yellow"),
                     ("distance seed gate", seed["gates"][0], "^", "white"),
                     (f"±25 mm best: {ref_lay['fill_time_s']:.1f} s", ref_lay["gates"][0], "^", "red")]
            marks += [(f"{LABEL} run {k + 1}: {b['fill_time_s']:.1f} s", b["gates"][0], "o", COLORS[k])
                      for k, b in enumerate(bests)]
            marks.append((f"fastest ignoring dry spot: {gt[grid_fast]:.1f} s coarse, dry spot {gd[grid_fast]:.1f} %",
                          grid_fast, "X", "0.6"))
            wet = [g for g in gt if gd[g] > DRY_MAX]
            fig_grid(f"{case_dir}/figures/grid_map.png", X, Y, T, marks, wet, vent)
            g_ref = np.hypot(*(np.array(ref_lay["gates"][0]) - grid_best[0])) * 1e3
            print(f"Test 2: grid optimum gate {mm([grid_best[0]])} mm, fine {extra[0]['fine']['fill_time_s']:.2f} s; "
                  f"±25 mm best gate is {g_ref:.0f} mm away ({ref_lay['fill_time_s']:.2f} s)", flush=True)

    write_csv(f"{out}/summary.csv", summary)
    from main import append_history
    for row in perf if not args.smoke else []:   # smoke runs are not logged
        append_history(f"{OUTPUTS_ROOT}/performance_log.csv", row)
    print("\n" + "\n".join(f"{s['case']} run {s['run']}: {s['fill_time [s]']:7.2f} s ({s['fill_time vs ±25 mm best [%]']:+.1f} %), "
                           f"max port distance {s['max port distance to ±25 mm best [mm]']:5.1f} mm, "
                           f"same layout: {s['same layout as ±25 mm best']}" for s in summary))
    print(f"-> {out}/summary.csv\nBox test completed in {time.perf_counter() - t0:.0f} s")

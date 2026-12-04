"""Per-layout figures for the distance-seeded optimisation (optimize.py, Entries 40-49).

    ./run.sh utils/plot_ga_distance.py      (after ./run.sh optimize.py; uses all cores)

  outputs/ga_distance/seeds/<g>G_<v>V/figures/   one folder per distance seed (25):
        isochrones.png, pressure_stages.png      standard FAN figures, 4 / 0.8 mm mesh
  outputs/ga_distance/<n>G_<n>V/figures/          one folder per GA case (written by optimize.py:
        isochrones.png, pressure_stages.png       best layout; seed_vs_best.png distance map), plus
        objectives_seed_vs_best.png              the 4 objectives of the seed and of the GA-refined layout

Every figure is one layout; numbers are fine-mesh values (seeds.csv, results.csv, or the run itself).
"""
import os
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
import csv
import multiprocessing
import re
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from rtm.config import RTMConfig   # noqa: E402

OUT = os.path.join(ROOT, "outputs", "ga_distance")
CFG = RTMConfig()


def pts(text):
    """'(x,y) (x,y)' in mm -> list of (x, y) in m."""
    return [(float(a) / 1e3, float(b) / 1e3) for a, b in re.findall(r"\(([-\d.]+),([-\d.]+)\)", text)]


def seed_figures(gates, vents, fill_time, figures_dir):
    """Standard pressure-stage and isochrone figures of one seed (fine mesh)."""
    from rtm.objective import simulate
    step = next((s for s in (5, 10, 15, 30) if fill_time / s <= 12), 60)   # ~10 isochrones
    simulate(gates, vents, figures_dir=figures_dir, isochrone_interval_s=step)


def objectives_figure(path, case, seed, best):
    """Bar chart: the 5 objectives of the distance seed and of the GA-refined layout (one case)."""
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


if __name__ == "__main__":
    seeds = list(csv.DictReader(open(f"{OUT}/seeds.csv")))
    jobs = [(pts(s["gates (x,y) [mm]"]), pts(s["vents (x,y) [mm]"]), float(s["FAN fill_time [s]"]),
             f"{OUT}/seeds/{s['n_gates']}G_{s['n_vents']}V/figures") for s in seeds]
    results = list(csv.DictReader(open(f"{OUT}/results.csv"))) if os.path.exists(f"{OUT}/results.csv") else []
    jobs += [(pts(r["best gates (x,y) [mm]"]), pts(r["best vents (x,y) [mm]"]), float(r["best fill_time [s]"]),
              f"{OUT}/{r['case']}/figures") for r in results]   # GA-refined best layouts (same figures)
    from concurrent.futures import ProcessPoolExecutor   # fails loudly if a worker dies
    with ProcessPoolExecutor(min(os.cpu_count(), len(jobs)), mp_context=multiprocessing.get_context("spawn")) as ex:
        list(ex.map(seed_figures, *zip(*jobs)))
    print(f"-> {OUT}/seeds/<g>G_<v>V/figures/ ({len(seeds)} seeds), {OUT}/<n>G_<n>V/figures/ ({len(results)} best layouts)")
    if os.path.exists(f"{OUT}/results.csv"):
        by_case = {f"{s['n_gates']}G_{s['n_vents']}V": s for s in seeds}
        for r in results:
            objectives_figure(f"{OUT}/{r['case']}/figures/objectives_seed_vs_best.png", r["case"], by_case[r["case"]], r)
        print(f"-> {OUT}/<n>G_<n>V/figures/objectives_seed_vs_best.png")

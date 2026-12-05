"""Jiang, Zhang & Wang 2002 (Compos. Part A 33, 471) reproduced as closely as the paper allows: Model 1, Tables 1-5 (Entry 99).

    ./run.sh objective1/paper_check_jiang2002.py      (exhaustive scan + 5 cases x 20 GA runs; a few minutes)

What the paper fixes and we copy:
  - isotropic K, thin part, distance = mesh distance (= straight line on a convex part, paper Fig. 4);
  - every node is a possible gate (gate = node ID, Sec. 2.3); no port size, no snapping, no minimum gap;
  - vents: fill the nodes in order of distance; every group created when the unfilled nodes split needs a vent
    at its farthest node (Sec. 2.2), no minimum group size;
  - score PI = d_vent/d_max + 1000 A_v/A (Eq. 1);
  - GA on binary strings (GENESIS V5.0); the trials per case = the paper's "Total trials" for Model 1.
What the paper does NOT give, and what we assume (all stated in the output):
  - Model 1 size: a rectangle of aspect ~1.6 measured on Fig. 21 -> 16 x 10 (PI is dimensionless);
  - its 562-node FE mesh -> a 29 x 19 = 551-node structured grid (8-neighbour graph), corners and edge midpoints are nodes;
  - fewer vents than groups: the LARGEST groups get the vents (paper Eqs. 2-4 show such designs, no rule given);
  - GENESIS settings: its defaults population 50, two-point crossover rate 0.6, bit-flip mutation 0.001,
    elitist, stochastic universal sampling; a 10-bit string per gate, node ID = value mod 551.
Writes outputs/objective1_distance/paper_check_model1/{results.csv, layouts.png, ga_runs.csv}.
"""
import os
os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
import csv
import multiprocessing
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from rtm.config import RTMConfig   # noqa: E402
from rtm.distance import DistanceModel   # noqa: E402

L, W = 16.0, 10.0                      # Model 1, aspect measured on Fig. 21 (ASSUMED size; PI is dimensionless)
NX, NY = 29, 19                        # 551 nodes (paper: 562); even intervals -> edge midpoints are nodes
CFG = RTMConfig(L=L, W=W, K_xx=1.0, K_yy=1.0, sub_run="jiang2002", gates=[(0, 0)], vents=[(L, W)])
UNLIMITED = None
# case: (panel, gates, vents, paper PI (Tables 1-5), paper total trials, Fig. 21 / Table 5 layout (gates, vents))
CASES = [("a", 1, 1, 0.946, 758, [(0, 0)]),
         ("b", 1, 2, 0.677, 1000, [(L / 2, W)]),
         ("c", 2, 1, 0.668, 3071, [(0, 0), (L, 0)]),
         ("d", 2, 2, 0.526, 3012, [(L / 2, W), (L / 2, 0)]),
         ("e", 1, UNLIMITED, 0.503, 501, [(L / 2, W / 2)])]   # Table 5: gate near the centre, 4 vents
POP, P_CROSS, P_MUT, BITS = 50, 0.6, 0.001, 10
N_RUNS = 20
OUT = os.path.join(ROOT, "outputs", "objective1_distance", "paper_check_model1")
MODEL = None


def model():
    global MODEL
    MODEL = MODEL or DistanceModel(CFG, h=L / (NX - 1))
    assert MODEL.shape == (NX, NY)
    return MODEL


def score(gates, n_vents):
    """Paper Sec. 2.2 + Eq. 1 for these gates [(x, y)]; n_vents None = one vent per group (unlimited)."""
    m = model()
    if n_vents is None:
        n_vents = len(m.vent_groups(m.fill_distance(gates)))
    r = m.layout(gates, n_vents)
    return r["PI"], r["vents"]


def exhaustive(n_gates, n_vents, chunk):
    m = model()
    return [score([tuple(m.xy[i]) for i in ids], n_vents)[0] for ids in chunk]


def ga_run(n_gates, n_vents, trials, seed):
    """One GENESIS-style run: binary strings, node ID = 10-bit value mod n_nodes."""
    import pygad
    m = model(); n = len(m.xy)

    def gates_of(bits):
        return [tuple(m.xy[int("".join(map(str, map(int, bits[k * BITS:(k + 1) * BITS]))), 2) % n])
                for k in range(n_gates)]

    def fitness(ga, sol, idx):
        return -score(gates_of(sol), n_vents)[0]

    ga = pygad.GA(num_generations=max(1, round(trials / POP)) - 1, sol_per_pop=POP, num_parents_mating=POP,
                  num_genes=BITS * n_gates, gene_type=int, gene_space=[0, 1], fitness_func=fitness,
                  parent_selection_type="sus", crossover_type="two_points", crossover_probability=P_CROSS,
                  mutation_type="random", mutation_probability=P_MUT, mutation_by_replacement=True,
                  keep_elitism=1, random_seed=seed, suppress_warnings=True)
    ga.run()
    sol, fit, _ = ga.best_solution(ga.last_generation_fitness)
    return -fit, gates_of(sol)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    m = model(); ids = range(len(m.xy))
    xy = lambda g: " ".join(f"({x:.2f},{y:.2f})" for x, y in g)
    rows, ga_rows, panels = [], [], []
    with ProcessPoolExecutor(os.cpu_count(), mp_context=multiprocessing.get_context("spawn")) as ex:
        for panel, ng, nv, pi_paper, trials, paper_gates in CASES:
            combos = list(combinations(ids, ng))
            chunks = [combos[k::256] for k in range(256)]
            pis = np.empty(len(combos))
            for k, r in enumerate(ex.map(exhaustive, [ng] * 256, [nv] * 256, chunks)):
                pis[k::256] = r
            best = pis.min()
            opt = [combos[k] for k in np.flatnonzero(np.isclose(pis, best, atol=1e-9))]
            opt_gates = [tuple(m.xy[i]) for i in opt[0]]
            runs = list(ex.map(ga_run, [ng] * N_RUNS, [nv] * N_RUNS, [trials] * N_RUNS, range(N_RUNS)))
            ga_pi = np.array([r[0] for r in runs])
            pi_fig = score(paper_gates, nv)
            med = runs[int(np.argsort(ga_pi)[N_RUNS // 2])]
            rows.append({"panel": panel, "gates": ng, "vents": "unlimited" if nv is None else nv,
                         "paper PI (Tables 1-5)": pi_paper, "paper total trials": trials,
                         "paper Fig. 21 layout, our PI": round(pi_fig[0], 4),
                         "paper Fig. 21 gates": xy(paper_gates), "-> our vents": xy(pi_fig[1]),
                         "true optimum PI (all layouts)": round(best, 4), "layouts scanned": len(combos),
                         "optimal layouts (ties)": len(opt), "an optimal gate set": xy(opt_gates),
                         "-> vents": xy(score(opt_gates, nv)[1]),
                         "GA best of 20 runs": round(ga_pi.min(), 4), "GA median": round(float(np.median(ga_pi)), 4),
                         "GA worst": round(ga_pi.max(), 4),
                         "GA runs at true optimum [%]": round(100 * np.isclose(ga_pi, best, atol=1e-9).mean())})
            ga_rows += [{"panel": panel, "run": k, "PI": round(p, 4), "gates": xy(g)} for k, (p, g) in enumerate(runs)]
            panels.append((panel, ng, nv, paper_gates, pi_fig, opt_gates, best, med))
            print({k: v for k, v in rows[-1].items()}, flush=True)
    for path, data in ((f"{OUT}/results.csv", rows), (f"{OUT}/ga_runs.csv", ga_rows)):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(data[0])); w.writeheader(); w.writerows(data)

    fig, axs = plt.subplots(3, 5, figsize=(20, 9.5))
    for j, (panel, ng, nv, pg, pf, og, best, med) in enumerate(panels):
        for i, (lab, g, pi) in enumerate((("paper Fig. 21 / Table 5 layout", pg, pf[0]), ("true optimum", og, best),
                                          ("GA (paper settings), median run", med[1], med[0]))):
            ax = axs[i, j]
            ax.plot(*m.xy.T, ".", ms=1.5, c="0.8")
            ax.add_patch(plt.Rectangle((0, 0), L, W, fill=False, lw=1.2))
            v = score(g, nv)[1]
            ax.plot(*np.array(g).T, "X", ms=13, mfc="0.5", mec="k", ls="")
            ax.plot(*np.array(v).T, "o", ms=11, mfc="w", mec="k", mew=2, ls="")
            ax.set(aspect="equal", xlim=(-1, L + 1), ylim=(-1, W + 1), xticks=[], yticks=[])
            ax.set_title(f"({panel}) {ng}G {'unlim.' if nv is None else nv}V - {lab}\nPI {pi:.3f}"
                         + (f"  (paper reports {rows[j]['paper PI (Tables 1-5)']})" if i == 0 else ""), fontsize=8)
    fig.suptitle("Jiang et al. 2002, Model 1 (rectangle, assumed 16 x 10, 29 x 19 = 551 nodes, isotropic): X = gate, o = vent",
                 fontsize=10)
    fig.tight_layout(); fig.savefig(f"{OUT}/layouts.png", dpi=200); plt.close(fig)
    print(f"-> {OUT}/")

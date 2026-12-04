"""Objective-function interface for the team's multi-objective genetic algorithm (Part II).

Follows Okabe et al., Compos. Part A 92 (2017) 1-9, Sec. 2.2.
  INPUT : the port layout = the gate (inlet) and vent (outlet) positions. The NUMBER of gates
          and vents is the length of each list.
  OUTPUT: the five objectives, all to be minimised:
          fill time [s], dry spot, weld line, wasted resin  (volumes: pore m^2 per unit thickness)
          + trapped air (Entry 68, not in Okabe): pore volume cut off from every vent before it fills

The GA itself (encoding, Eq. 10 ranking, crossover, mutation, choosing the best layout) is
written by the team. This module only turns ONE layout into the five numbers.

    from rtm.objective import objectives, simulate
    gates = [(0.0, 0.0)]                  # one gate in the bottom-left corner   (x, y) [m]
    vents = [(0.3429, 0.241), (0.3429, 0.0)]  # two vents
    f = objectives(gates, vents)          # (fill_time_s, dry_spot_m2, weld_line_m2, wasted_resin_m2, trapped_air_m2)
    r = simulate(gates, vents, figures_dir="outputs/my_layout")   # full dict + pressure/isochrone figs

Positions are port CENTRES in metres, 0 <= x <= L = 0.3429, 0 <= y <= W = 0.241. A centre on
an edge gives a semicircular port, on a corner a quarter circle, inside the part a through-hole.
Keeping ports apart (no overlaps) is up to the GA code; an invalid geometry raises an exception.
Any other RTMConfig field can be overridden by keyword in SI units, e.g. the experiment's
permeability: objectives(gates, vents, K_top=(2e-9, 1e-9), K_bottom=(4e-9, 2e-9)), or a coarse
mesh for speed: h_far=0.02, h_port=0.004 (~1 s instead of ~2 min per call on the default mesh; compare all layouts on the SAME mesh, the weld-line volume depends on element size).
Calls are independent, so a GA can evaluate a whole population in parallel, e.g.
    with multiprocessing.get_context("spawn").Pool() as pool:
        F = pool.starmap(objectives, [(g, v) for g, v in population])
"""
import os
import time
import numpy as np
import matplotlib.tri as mtri
import ufl
from dolfinx import fem

from .config import RTMConfig
from .geometry import build_mesh, INLET, OUTLET
from .pressure import permeability
from .fan import run_fan
from . import plotting

NAMES = ("fill_time_s", "dry_spot_m2", "weld_line_m2", "wasted_resin_m2", "trapped_air_m2")
MIN_POCKET = 0.002   # a pocket below 0.2 % of the pore volume is mesh noise (same rule as rtm/distance.py)


def trapped_air(V, t_fill, vent, Vp, levels=500):
    """Pore volume [m^2] cut off from every vent before it fills (Entry 68).

    FAN (A5) keeps every unfilled node at the vent pressure, so a region the front cuts off from the
    vents still fills in the model. In the real part it holds the air left at that moment. Same idea
    as the stage 1 distance score (rtm/distance.py, A_v): at each of `levels` fill-time levels the
    unfilled nodes are split into connected groups (mesh edges); a group with no vent node is cut off
    and its whole pore volume, at the moment it is first cut off, counts. Pockets < MIN_POCKET ignored."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    cells, n = V.dofmap.list, t_fill.size
    e = np.vstack([cells[:, [0, 1]], cells[:, [1, 2]], cells[:, [2, 0]]])
    A = coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), (n, n)).tocsr()
    A = A + A.T                                                   # node-to-node mesh edges
    is_vent = np.zeros(n, bool); is_vent[vent] = True
    cut = np.zeros(n, bool); total = 0.0
    for T in np.quantile(t_fill[np.isfinite(t_fill)], np.linspace(0, 1, levels))[:-1]:   # inf = stalled
        idx = np.flatnonzero((t_fill > T) & ~cut)                 # unfilled, not yet counted
        if idx.size == 0:
            break
        _, lab = connected_components(A[idx][:, idx], directed=False)
        for c in np.unique(lab):
            m = idx[lab == c]
            if not is_vent[m].any():
                cut[m] = True                                     # counted once, at first cut-off
                if Vp[m].sum() >= MIN_POCKET * Vp.sum():
                    total += Vp[m].sum()
    return total


def simulate(gates=None, vents=None, figures_dir=None, **overrides) -> dict:
    """Run one filling simulation for the layout and return:

    fill_time_s        total fill time [s], baseline vacuum                (objective 1)
    dry_spot_m2        unfilled pore volume when resin first reaches a vent  (objective 2, Eq. 9)
    weld_line_m2       pore volume of nodes where fronts from different gates meet (objective 3)
    wasted_resin_m2    resin volume that flowed out of the vents           (objective 4)
    trapped_air_m2     pore volume cut off from every vent before it fills (objective 5)
    pore_volume_m2     total pore volume, to normalise objectives 2-4
    completed          False if the front stalled before filling every node
    fill_time_ideal_s  fill time for perfect vacuum [s]
    run_time_s         wall-clock time of this evaluation [s] (computer time, not fill time)
    n_nodes, fan_steps problem size
    xy, t_fill, weld   node coordinates [m], per-node fill time [s], weld-line flag
    cfg                the RTMConfig that was simulated

    gates, vents: lists of (x, y) [m]; None = the experiment layout (short-edge midpoints).
    figures_dir: if given, also write pressure_stages.png and isochrones.png there.
    """
    # sub_run marks an evaluation outside the experiment folders (skips the name check)
    cfg = RTMConfig(sub_run="objective", gates=gates, vents=vents, **overrides)
    tic = time.perf_counter()
    msh, cell_tags, facet_tags = build_mesh(cfg)
    V = fem.functionspace(msh, ("Lagrange", 1))
    gate = fem.locate_dofs_topological(V, 1, facet_tags.find(INLET))
    vent = fem.locate_dofs_topological(V, 1, facet_tags.find(OUTLET))
    snaps = cfg.pressure_snapshot_fractions if figures_dir else ()
    res = run_fan(V, permeability(cfg, msh, cell_tags), gate, vent, cfg, snaps, log=lambda *a: None)
    xy = V.tabulate_dof_coordinates()[:, :2]
    Vp = cfg.phi * fem.assemble_vector(fem.form(ufl.TestFunction(V) * ufl.dx)).array   # node pore volume [m^2]
    out = dict(fill_time_s=res["t_total"], dry_spot_m2=res["dry_spot"],
               weld_line_m2=res["weld_line"], wasted_resin_m2=res["wasted_resin"],
               trapped_air_m2=trapped_air(V, res["t_fill"], vent, Vp),
               pore_volume_m2=res["pore_volume"],
               completed=bool(np.isfinite(res["t_fill"]).all()),
               fill_time_ideal_s=res["t_total"] * cfg.dp / cfg.dp_ideal,
               run_time_s=time.perf_counter() - tic,
               n_nodes=V.dofmap.index_map.size_local, fan_steps=res["steps"],
               xy=xy, t_fill=res["t_fill"], weld=res["weld"], cfg=cfg)
    if figures_dir:
        os.makedirs(figures_dir, exist_ok=True)
        tri = mtri.Triangulation(xy[:, 0] * plotting.MM, xy[:, 1] * plotting.MM, V.dofmap.list)
        plotting.fig_pressure(f"{figures_dir}/pressure_stages.png", tri, res["snapshots"],
                              res["t_fill"], cfg)
        plotting.fig_isochrones(f"{figures_dir}/isochrones.png", tri, res["t_fill"], res["t_total"],
                                out["fill_time_ideal_s"], cfg, xy[res["weld"]], out)
    return out


def objectives(gates, vents, **overrides) -> tuple:
    """The five objectives to MINIMISE, in the order of NAMES. All inf if the fill stalls."""
    r = simulate(gates, vents, **overrides)
    return tuple(r[k] for k in NAMES) if r["completed"] else (np.inf,) * len(NAMES)

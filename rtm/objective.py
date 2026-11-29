"""Objective-function interface for the team's multi-objective genetic algorithm (Part II).

Follows Okabe et al., Compos. Part A 92 (2017) 1-9, Sec. 2.2.
  INPUT : the port layout = the gate (inlet) and vent (outlet) positions. The NUMBER of gates
          and vents is the length of each list.
  OUTPUT: the four objectives, all to be minimised:
          fill time [s], dry spot, weld line, wasted resin  (volumes: pore m^2 per unit thickness)

The GA itself (encoding, Eq. 10 ranking, crossover, mutation, choosing the best layout) is
written by the team. This module only turns ONE layout into the four numbers.

    from rtm.objective import objectives, simulate
    gates = [(0.0, 0.0)]                  # one gate in the bottom-left corner   (x, y) [m]
    vents = [(0.3429, 0.241), (0.3429, 0.0)]  # two vents
    f = objectives(gates, vents)          # (fill_time_s, dry_spot_m2, weld_line_m2, wasted_resin_m2)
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
from dolfinx import fem

from .config import RTMConfig
from .geometry import build_mesh, INLET, OUTLET
from .pressure import permeability
from .fan import run_fan
from . import plotting

NAMES = ("fill_time_s", "dry_spot_m2", "weld_line_m2", "wasted_resin_m2")


def simulate(gates=None, vents=None, figures_dir=None, **overrides) -> dict:
    """Run one filling simulation for the layout and return:

    fill_time_s        total fill time [s], baseline vacuum                (objective 1)
    dry_spot_m2        unfilled pore volume when resin first reaches a vent  (objective 2, Eq. 9)
    weld_line_m2       pore volume of nodes where fronts from different gates meet (objective 3)
    wasted_resin_m2    resin volume that flowed out of the vents           (objective 4)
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
    out = dict(fill_time_s=res["t_total"], dry_spot_m2=res["dry_spot"],
               weld_line_m2=res["weld_line"], wasted_resin_m2=res["wasted_resin"],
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
    """The four objectives to MINIMISE, in the order of NAMES. All inf if the fill stalls."""
    r = simulate(gates, vents, **overrides)
    return tuple(r[k] for k in NAMES) if r["completed"] else (np.inf,) * 4

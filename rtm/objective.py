"""Objective-function interface for the team's genetic algorithm (Part II).

The GA itself (population, selection, crossover, mutation, encoding) is written by the team.
This module only turns ONE design into ONE number by running the filling simulation.

    from rtm.objective import objective, simulate
    f = objective({"K_xx": 3e-9, "K_yy": 1e-9})     # fitness [s], lower is better
    r = simulate({"K_xx": 3e-9, "K_yy": 1e-9})      # full result dict (see below)

A design is a dict of RTMConfig field overrides in SI units (see rtm/config.py), e.g.
K_xx, K_yy, K_top, K_bottom, phi, mu, vacuum_gauge, gate_diameter, vent_diameter, h_far.
Decoding a GA chromosome into this dict is up to the GA code.
NOTE: the gate and vent POSITIONS are fixed at the short-edge midpoints in rtm/geometry.py;
they are not config fields yet.

Each call meshes and runs the full FAN loop (~4-5 min on the default mesh, see
outputs/performance_log.csv). No figures or files are written.
"""
import time
import numpy as np
from dolfinx import fem

from .config import RTMConfig
from .geometry import build_mesh, INLET, OUTLET
from .pressure import permeability
from .fan import run_fan


def simulate(design: dict | None = None) -> dict:
    """Run one filling simulation for `design` and return:

    fill_time_s        total fill time [s], baseline vacuum (the objective)
    fill_time_ideal_s  same for perfect vacuum [s]
    completed          False if the front stalled before filling every node
    run_time_s         wall-clock time of this evaluation [s] (computer time, not fill time)
    n_nodes, fan_steps problem size
    t_fill             fill time of every mesh node [s]
    cfg                the RTMConfig that was simulated
    """
    # sub_run marks an evaluation that writes no experiment folder (skips the name check)
    cfg = RTMConfig(sub_run="objective", **(design or {}))
    tic = time.perf_counter()
    msh, cell_tags, facet_tags = build_mesh(cfg)
    V = fem.functionspace(msh, ("Lagrange", 1))
    gate = fem.locate_dofs_topological(V, 1, facet_tags.find(INLET))
    vent = fem.locate_dofs_topological(V, 1, facet_tags.find(OUTLET))
    res = run_fan(V, permeability(cfg, msh, cell_tags), gate, vent, cfg, log=lambda *a: None)
    return dict(fill_time_s=res["t_total"],
                fill_time_ideal_s=res["t_total"] * cfg.dp / cfg.dp_ideal,
                completed=bool(np.isfinite(res["t_fill"]).all()),
                run_time_s=time.perf_counter() - tic,
                n_nodes=V.dofmap.index_map.size_local, fan_steps=res["steps"],
                t_fill=res["t_fill"], cfg=cfg)


def objective(design: dict | None = None) -> float:
    """Fitness to MINIMISE: total fill time [s]. Returns inf if the fill does not complete."""
    r = simulate(design)
    return r["fill_time_s"] if r["completed"] else np.inf

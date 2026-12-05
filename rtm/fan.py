"""FAN flow-front tracking (Okabe et al. 2017, Sec. 2.1, Eqs. 6-8), using FEniCSx for the FE work.

Idea: every mesh node i owns a small control volume (CV) of pore volume Vp_i = phi * |CV_i|
(A7 porosity fix) and a fill fraction f_i in [0, 1]. Repeat until every CV is full:

  1. Solve the Darcy pressure on the filled region (FEniCSx; cfg.fan_solver = "fast": `DarcySolver`, built
     once and refilled; "linearproblem": a new `LinearProblem` every step, see rtm/pressure.py):
        p = p_inlet at the gate;  p = p_vent at the vent and at every node not yet full (A5).
  2. Resin flowing into each CV (FEniCSx, assemble one form):
        Q_i = -int (K/mu) grad p . grad v_i dx      [m^2/s, per unit thickness]
     For P1 elements this is exactly the net Darcy inflow through the CV boundary of node i.
  3. Advance time so the next CV just fills (the only hand-written part; FEniCSx has no FAN):
        dt = min over front nodes of (1 - f_i) Vp_i / Q_i,   f_i += Q_i dt / Vp_i

The four optimisation targets of Okabe et al. 2017, Sec. 2.2 are recorded during the loop
(volumes are pore volumes per unit thickness [m^2], A7; multiply by thickness h for m^3):
  fill time     t when every node is full                                          [s]
  dry spot      sum (1 - f_i) Vp_i over all nodes when resin first reaches a vent  (Eq. 9)
  weld line     sum Vp_i of nodes filled where fronts from DIFFERENT gates meet: each node
                inherits the gate label of most of its already-filled neighbours, and is a weld
                node if its filled neighbours carry two or more labels (Fig. 1b). Needs >= 2 gates.
  wasted resin  resin that flows out through filled vent nodes, sum Q_i dt, until the part is full

Time convention: t = 0 when resin enters at the gate; seconds.
(Earlier versions: legacy/fan_scipy.py, legacy/fan_petsc_class.py, legacy/fan_linearproblem.py.)
"""
import time
import numpy as np
import ufl
from dolfinx import fem

from .pressure import DarcySolver, solve_linear_problem, _as_tensor


def run_fan(V, K, gate, vent, cfg, snapshot_fracs=(), log=print):
    msh = V.mesh
    v = ufl.TestFunction(V)
    K = _as_tensor(msh, K)                                     # 2x2 UFL tensor [m^2]
    area = fem.assemble_vector(fem.form(v * ufl.dx)).array     # |CV_i| [m^2]
    Vp = cfg.phi * area                                        # pore volume [m^2]
    if cfg.fan_solver == "fast":
        solve = DarcySolver(V, K, cfg.mu).solve                # forms, matrix, LU set up once
    else:
        solve = lambda bcs: solve_linear_problem(V, K, cfg.mu, bcs)   # new LinearProblem every step
    p = fem.Function(V)
    q_form = fem.form(-ufl.inner(K / cfg.mu * ufl.grad(p), ufl.grad(v)) * ufl.dx)

    n = area.size
    f = np.zeros(n); filled = np.zeros(n, bool); t_fill = np.full(n, np.inf)
    f[gate] = 1.0; filled[gate] = True; t_fill[gate] = 0.0
    is_vent = np.zeros(n, bool); is_vent[vent] = True

    # gate label of every node (-1 = not filled yet); a gate node belongs to its nearest gate
    cells = V.dofmap.list                                      # (n_cells, 3) node numbers
    xy = V.tabulate_dof_coordinates()[gate, :2]
    label = np.full(n, -1)
    label[gate] = np.argmin([np.hypot(*(xy - g).T) for g in cfg.gates], axis=0)
    weld = np.zeros(n, bool)
    dry_spot, wasted = np.nan, 0.0

    t, step, snaps = 0.0, 0, []
    todo_snaps = sorted(snapshot_fracs)
    tic = time.time()
    while not filled.all():
        # 1. pressure on the filled region [Pa abs]
        p.x.array[:] = solve([(gate, cfg.p_inlet),
                                    (np.flatnonzero(is_vent | ~filled), cfg.p_vent)]).x.array
        if step == 0:
            p_first = p.x.array.copy()                         # for the Reynolds check

        # 2. net resin inflow into every CV [m^2/s]
        Q = fem.assemble_vector(q_form).array

        # 3. fill the next CV
        front = ~filled & (Q > 0)
        if not front.any():
            log(f"[FAN] stalled at t = {t:.1f} s with {(~filled).sum()} empty nodes")
            break
        dt = np.min((1 - f[front]) * Vp[front] / Q[front])
        f[front] += Q[front] * dt / Vp[front]
        t += dt
        wasted += Q[is_vent & filled].clip(min=0).sum() * dt   # resin leaving through vents
        newly = front & (f >= 1 - 1e-10)                       # ties fill together

        # weld line: count each new node's filled neighbours per gate label
        nb = np.array([np.bincount(cells.ravel(), minlength=n,
                                   weights=np.repeat((label[cells] == g).any(1), 3))
                       for g in range(len(cfg.gates))])
        label[newly] = nb[:, newly].argmax(0)
        weld[newly] = (nb[:, newly] > 0).sum(0) >= 2

        f[newly] = 1.0; filled[newly] = True; t_fill[newly] = t
        if np.isnan(dry_spot) and filled[is_vent].any():       # resin reaches a vent
            dry_spot = ((1 - f) * Vp).sum()
        step += 1

        frac = area[filled].sum() / area.sum()                 # filled area fraction
        while todo_snaps and frac >= todo_snaps[0]:
            snaps.append(dict(t=t, frac=frac, p=p.x.array.copy(), f=f.copy()))
            todo_snaps.pop(0)
        if step % 1000 == 0:
            log(f"[FAN] step {step:5d}  t = {t:7.1f} s  filled {100*frac:5.1f} %  "
                f"({time.time()-tic:.0f} s wall)")
    log(f"[FAN] done: {step} steps, fill time {t:.1f} s, wall {time.time()-tic:.0f} s")
    return dict(t_fill=t_fill, t_total=t, steps=step, snapshots=snaps, p_first=p_first,
                dry_spot=dry_spot, weld_line=Vp[weld].sum(), wasted_resin=wasted,
                weld=weld, label=label, pore_volume=Vp.sum())

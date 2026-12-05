"""Method of Manufactured Solutions (MMS): verify the Darcy pressure solver.

Utility (not an experiment). Run:  ./run.sh milestone1/mms.py
Writes outputs/milestone1/mms/mms_convergence.csv and mms_convergence.png.

What is verified: rtm.pressure.solve_pressure, i.e. the same DarcySolver every FAN step uses,
on the real geometry (gmsh mesh with the port cut-outs), with the real permeability
(rtm.pressure.permeability: uniform anisotropic, or the two-region DG0 field) and the real
boundary-condition types (Dirichlet on the port arcs, natural no-flux walls).

Manufactured solution [Pa]
    p_e = p_vent + dp/2 * (1 + 0.6 cos(pi x/L) cos(2 pi y/W) + 0.3 cos(3 pi x/L) cos(4 pi y/W))
It is chosen so that
  * dp_e/dn = 0 on all four straight walls  -> the walls stay natural no-flux (as in the FAN runs),
  * dp_e/dy = 0 on y = W/2                  -> the normal flux is continuous across the two-region
                                               K jump, so no interface source is needed,
  * p_e lies between p_vent and p_inlet (realistic magnitudes).
Source  f = -div((K/mu) grad p_e)  (exact, by UFL, cell-wise for the DG0 K);  p = p_e on the ports.

Expected for P1 elements: L2 error ~ h^2, H1-seminorm error ~ h^1. All lengths in m.
"""
import csv
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.chdir(ROOT)

import numpy as np
import ufl
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from dolfinx import fem

from rtm.config import RTMConfig
from rtm.geometry import build_mesh, INLET, OUTLET
from rtm.pressure import solve_pressure, permeability, _as_tensor
from main import EXPERIMENTS, PLACEMENTS

OUT = "outputs/milestone1/mms"
H_FAR = [0.016, 0.008, 0.004, 0.002]      # element size away from the ports [m]; h_port = h_far / 5
CASES = [  # (label, experiment, placement number)
    ("uniform K, placement 1", "Experiment_1_P_2e-9_Symmetric", 1),
    ("two-region K (exp. 4), placement 1", "Experiment_4_P_TOP_2e-9_P_Bottom_4e-9", 1),
    ("uniform K, placement 2 (corners)", "Experiment_1_P_2e-9_Symmetric", 2),
]
COLOURS = ["#257de0", "#f47230", "#00b894"]   # categorical slots 1-3, fixed order
MARKERS = ["o", "s", "^"]


def p_exact(x, cfg):
    X, Y = ufl.pi * x[0] / cfg.L, ufl.pi * x[1] / cfg.W
    return cfg.p_vent + 0.5 * cfg.dp * (1 + 0.6 * ufl.cos(X) * ufl.cos(2 * Y)
                                        + 0.3 * ufl.cos(3 * X) * ufl.cos(4 * Y))


def run_case(experiment, placement_no, h_far):
    name = [n for n in PLACEMENTS if n.split("_")[1] == str(placement_no)][0]
    gates, vents = PLACEMENTS[name]
    cfg = RTMConfig(experiment=experiment, placement=name, gates=gates, vents=vents,
                    h_far=h_far, h_port=h_far / 5, **EXPERIMENTS[experiment])
    msh, ct, ft = build_mesh(cfg)
    V = fem.functionspace(msh, ("Lagrange", 1))
    K = permeability(cfg, msh, ct)
    Kt = _as_tensor(msh, K)
    x = ufl.SpatialCoordinate(msh)
    pe = p_exact(x, cfg)
    f = -ufl.div(Kt / cfg.mu * ufl.grad(pe))                   # [1/s]
    ports = np.concatenate([fem.locate_dofs_topological(V, 1, ft.find(t)) for t in (INLET, OUTLET)])
    ph = solve_pressure(msh, K, cfg.mu, V=V, f=f, dirichlet=[(ports, pe)])

    dx = ufl.dx(metadata={"quadrature_degree": 8})             # integrate p_e accurately
    norm = lambda e: np.sqrt(fem.assemble_scalar(fem.form(e * dx)))
    e = ph - pe
    return dict(h_far_m=h_far, n_nodes=V.dofmap.index_map.size_local,
                L2_Pa=norm(e ** 2), H1_Pa_per_m=norm(ufl.inner(ufl.grad(e), ufl.grad(e))),
                L2_rel=norm(e ** 2) / norm(pe ** 2),
                H1_rel=norm(ufl.inner(ufl.grad(e), ufl.grad(e))) / norm(ufl.inner(ufl.grad(pe), ufl.grad(pe))))


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for label, exp, pl in CASES:
        prev = None
        for h in H_FAR:
            r = dict(case=label, **run_case(exp, pl, h))
            for k in ("L2", "H1"):   # observed order between this mesh and the previous one
                r[f"{k}_rate"] = (np.log(prev[f"{k}_rel"] / r[f"{k}_rel"]) / np.log(prev["h_far_m"] / h)
                                  if prev else np.nan)
            rows.append(r); prev = r
            print(f"{label:38s} h = {1e3*h:4.1f} mm  nodes {r['n_nodes']:6d}  "
                  f"L2 rel {r['L2_rel']:.3e} (rate {r['L2_rate']:.2f})  "
                  f"H1 rel {r['H1_rel']:.3e} (rate {r['H1_rate']:.2f})", flush=True)

    with open(f"{OUT}/mms_convergence.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2), sharex=True)
    h_mm = np.array(H_FAR) * 1e3
    for ax, k, order, title in ((axes[0], "L2_rel", 2, "L2 error  ‖p_h − p_e‖ / ‖p_e‖"),
                                (axes[1], "H1_rel", 1, "H1-seminorm error  |p_h − p_e|₁ / |p_e|₁")):
        for (label, _, _), c, m in zip(CASES, COLOURS, MARKERS):
            e = [r[k] for r in rows if r["case"] == label]
            ax.loglog(h_mm, e, color=c, marker=m, ms=8, lw=2, label=label)
        e0 = max(r[k] for r in rows if r["h_far_m"] == H_FAR[0])
        ax.loglog(h_mm, e0 * 1.6 * (h_mm / h_mm[0]) ** order, color="0.45", ls="--", lw=1.2,
                  label=f"slope {order} (expected for P1)")
        ax.set_title(title, fontsize=11)
        ax.set_xlabel("element size away from the ports h_far [mm]  (h_port = h_far / 5)")
        ax.set_xticks(h_mm, [f"{v:g}" for v in h_mm]); ax.minorticks_off()
        ax.grid(True, which="major", color="0.88", lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(fontsize=9, frameon=False, loc="lower right")
    axes[0].set_ylabel("relative error [-]")
    fig.suptitle("MMS verification of the Darcy pressure solver (rtm.pressure.solve_pressure / DarcySolver)",
                 fontsize=12)
    fig.text(0.5, 0.005, "p_e = p_vent + Δp/2·(1 + 0.6 cos(πx/L) cos(2πy/W) + 0.3 cos(3πx/L) cos(4πy/W)),  "
             "Dirichlet p_e on the port arcs, natural no-flux walls, real gmsh geometry, μ = 0.8375 Pa·s, "
             "Δp = 90 kPa", ha="center", va="bottom", fontsize=8, color="0.3")
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(f"{OUT}/mms_convergence.png", dpi=200)
    print(f"-> {OUT}/mms_convergence.csv, {OUT}/mms_convergence.png")


if __name__ == "__main__":
    main()

"""Generic configuration: every RTM parameter with its default (SI units throughout).

The defaults are the demo / milestone 1 run (Experiment 1, ./run.sh). Each objective keeps its own
changes in its folder: objective1/config.py (isotropic K, part shapes, cases) and objective2/config.py
(material, GA and search-box settings).

Modelling assumptions (Okabe et al., Compos. Part A 92 (2017), Sec. 2.1)
-----------------------------------------------------------------------
A1  Darcy flow (creeping, viscous-dominated). Re is computed and printed at run time.
A2  Incompressible, Newtonian resin; constant viscosity during filling (no cure/temperature).
A3  Rigid preform, uniform porosity phi and uniform permeability K. K may be anisotropic;
    off-diagonal terms are zero in the x-y axes (K_xy kept as a parameter, default 0).
A4  Thin part -> 2D in-plane model, no through-thickness flow. Every quantity is per unit
    thickness, so the thickness h cancels from the fill times (h only matters for Q in m^3/s).
A5  The flow front is an air/resin mixture: the band of partially filled CVs (0 < f < 1).
    The air ahead of the front is evacuated to p_vent (not compressed/trapped), so p = p_vent
    on partially filled and empty nodes. Capillary pressure, intra-tow unsaturated flow and
    gravity are ignored.
A6  No race-tracking along the mould edges.
A7  The front advances with the interstitial velocity u/phi: CV volumes are PORE volumes
    phi * V_i (correction to Okabe Eq. 7, which uses V_i).

Values marked PLACEHOLDER are not measured / not provided ([TBD] in the prompt). They are
named parameters so the team can replace them; every figure prints K, phi and mu.
"""
import os
import re
from dataclasses import dataclass, field, asdict

ATM = 101_325.0  # Pa, 1 standard atmosphere
OUTPUTS_ROOT = "outputs"
# Naming convention (prompt/generic_skills.md). P = in-plane permeability Kx [m^2], e-notation:
#   symmetric (uniform K):    Experiment_<#>_P_<Kx>_Symmetric          e.g. Experiment_1_P_2e-9_Symmetric
#   two-region (top/bottom):  Experiment_<#>_P_TOP_<Kx>_P_Bottom_<Kx>  e.g. Experiment_3_P_TOP_2e-9_P_Bottom_2.4e-9
# Ky is not in the name; it is listed in prompt/experiment_configuration.md.
_KX = r"\d+(?:\.\d+)?e-\d+"
# Port layout: Placement_<#>_G_<x>-<y>[_<x>-<y>...]_V_<x>-<y>[...], port centres in mm, e.g.
#   Placement_1_G_0-120.5_V_342.9-120.5     (one gate, one vent; several ports repeat the x-y pair)
_XY = r"\d+(?:\.\d+)?-\d+(?:\.\d+)?"
PLACEMENT_RE = re.compile(rf"^Placement_(\d+)_G(?:_{_XY})+_V(?:_{_XY})+$")


def placement_name(number, gates, vents) -> str:
    """Placement folder name from the port centres [m] -> mm in the name."""
    xy = lambda ports: "_".join(f"{x*1e3:.4g}-{y*1e3:.4g}" for x, y in ports)
    return f"Placement_{number}_G_{xy(gates)}_V_{xy(vents)}"
EXPERIMENT_RE = re.compile(rf"^Experiment_(\d+)_P_(?:{_KX}_Symmetric|TOP_{_KX}_P_Bottom_{_KX})$")


def _k(x):
    """Kx [m^2] as used in names: 2e-09 -> '2e-9', 2.4e-09 -> '2.4e-9'."""
    return f"{x:.3g}".replace("e-0", "e-")


@dataclass
class RTMConfig:
    # ---- geometry [m] (converted from mm: 342.9 mm = 0.3429 m, 241 mm = 0.241 m) ----
    L: float = 0.3429                 # domain length in x [m]
    W: float = 0.241                  # domain width in y [m]
    thickness_h: float | None = None  # [m] [TBD] - not needed for fill times (A4)
    # Optional part outline: corners (x, y) [m] of a CONVEX polygon, counter-clockwise, inside the
    # L x W box (e.g. a triangle, Entry 90). None -> the L x W rectangle.
    vertices: tuple | None = None
    # Ports (gates = inlets, vents = outlets) are circular cut-outs of the given diameter centred
    # at (x, y) [m]: a centre on an edge gives a semicircle, an interior centre a through-hole.
    # Any number of each. None -> the experiment layout: one gate at the left short-edge
    # midpoint (0, W/2), one vent at the right (L, W/2). These are the optimisation's design
    # variables (Okabe et al. 2017, Sec. 2.2; see rtm/objective.py).
    gates: tuple | None = None        # ((x, y), ...) [m]
    vents: tuple | None = None        # ((x, y), ...) [m]
    # PLACEHOLDER: port diameters are [TBD]; 10 mm (= 0.010 m) is used until measured.
    gate_diameter: float = 0.010      # [m] PLACEHOLDER
    vent_diameter: float = 0.010      # [m] PLACEHOLDER

    # ---- mesh [m] ----
    # (8 / 1.6 mm was tried in Entry 32 for speed and reverted by the team: too coarse.)
    h_far: float = 0.004              # element size away from ports [m] (4 mm)
    h_port: float = 0.0008            # element size at the port arcs [m] (0.8 mm)
    refine_radius: float = 0.04       # distance over which size grows h_port -> h_far [m]

    # ---- FAN pressure solver (README "FAN solver"): "fast" = DarcySolver reused every step (default);
    # "linearproblem" = new FEniCSx LinearProblem every step (simplest, ~2x slower, same results).
    # Default from the environment variable RTM_FAN_SOLVER, set by ./run.sh --fan-solver <name>.
    fan_solver: str = os.environ.get("RTM_FAN_SOLVER", "fast")

    # ---- pressures [Pa, absolute] ----
    p_inlet: float = ATM              # gate open to the atmosphere
    vacuum_gauge: float = 90_000.0    # pump reaches -90 kPa gauge (baseline, realistic; team, Entry 32)
    p_vent_ideal: float = 0.0         # perfect vacuum bound

    # ---- resin: Aeropoxy PR2032 + hardener PH3630 (confirmed by the team, 2026-11-28) ----
    # Datasheet (AEROPOXYPR2032TDS.pdf) MIXED viscosity @ 77 F / 25 C: 800-875 cP; midpoint used.
    # (Resin alone was 1650 cP = 1.65 Pa s, used before Entry 22.)
    mu: float = 0.8375                # [Pa s] = 837.5 cP (1 cP = 1e-3 Pa s); range 0.800-0.875
    rho: float = 1160.0               # [kg/m^3] mixed specific gravity 1.16 (Re check only)

    # ---- preform: 2 layers 14k carbon (weave/areal weight [TBD]) ----
    # Permeability and porosity from the literature sensitivity table supplied by the team
    # (logs/attachments/2026-11-26_sensitivity_table1_K_phi.png). NOT measured on our preform.
    # Table pairs (Kx, Ky) [m^2]: (2e-10,1e-10) (6e-10,5e-10) (2e-9,1e-9) (6e-9,5e-9) (6e-8,5e-8).
    # Default = the median pair (2e-9, 1e-9).
    K_xx: float = 2.0e-9              # [m^2] literature Table 1
    K_yy: float = 1.0e-9              # [m^2] literature Table 1
    K_xy: float = 0.0                 # [m^2] zero in x-y axes (A3)
    # Optional TWO-REGION case (relaxes A3): diagonal K = (Kx, Ky) per region, K_bottom for
    # y < W/2 and K_top for y > W/2, split along the gate-vent centreline. None -> uniform K.
    K_top: tuple | None = None        # (Kx, Ky) [m^2] HYPOTHETICAL layout, Table-1 values
    K_bottom: tuple | None = None     # (Kx, Ky) [m^2]
    phi: float = 0.498                # [-] porosity (= 1 - V_f), literature Table 1
    fibre_diameter: float = 7.0e-6    # [m] typical carbon filament, Re length scale only

    # ---- outputs ----
    isochrone_interval_s: float = 60.0
    pressure_snapshot_fractions: tuple = (0.10, 0.35, 0.65, 0.95)  # filled-area fractions
    figure_dpi: int = 200
    experiment: str = "Experiment_1_P_2e-9_Symmetric"   # -> outputs/milestone1/<experiment>/{figures,data}/
    placement: str | None = None      # port layout name -> outputs/milestone1/<experiment>/<placement>/
    sub_run: str | None = None        # sweep member -> outputs/milestone1/<experiment>/runs/<sub_run>/

    def __post_init__(self):
        if self.fan_solver not in ("fast", "linearproblem"):
            raise ValueError(f"fan_solver {self.fan_solver!r} must be 'fast' or 'linearproblem'")
        self.vertices = tuple(map(tuple, self.vertices)) if self.vertices else None
        self.gates = tuple(map(tuple, self.gates or [(0.0, self.W / 2)]))
        self.vents = tuple(map(tuple, self.vents or [(self.L, self.W / 2)]))
        if self.placement:
            m = PLACEMENT_RE.match(self.placement)
            if not m or self.placement != placement_name(m.group(1), self.gates, self.vents):
                raise ValueError(f"placement name {self.placement!r} does not match the ports; expected "
                                 f"{placement_name(m.group(1) if m else '<#>', self.gates, self.vents)!r}")
        for x, y in self.gates + self.vents:
            if not (0 <= x <= self.L and 0 <= y <= self.W):
                raise ValueError(f"port centre ({x}, {y}) m lies outside the {self.L} x {self.W} m part")
        m = EXPERIMENT_RE.match(self.experiment)
        if not m:
            raise ValueError(f"experiment name {self.experiment!r} must be "
                             "Experiment_<#>_P_<Kx>_Symmetric or Experiment_<#>_P_TOP_<Kx>_P_Bottom_<Kx>")
        if not self.sub_run and self.experiment != self.name_for(m.group(1)):
            raise ValueError(f"name {self.experiment!r} does not match the K values; "
                             f"expected {self.name_for(m.group(1))!r}")

    def name_for(self, number) -> str:
        """Experiment name implied by this config's permeability (naming convention above)."""
        if self.two_region:
            return f"Experiment_{number}_P_TOP_{_k(self.K_top[0])}_P_Bottom_{_k(self.K_bottom[0])}"
        return f"Experiment_{number}_P_{_k(self.K_xx)}_Symmetric"

    # ---------------- derived ----------------
    @property
    def outline(self) -> tuple:
        """Corners (x, y) [m] of the part, counter-clockwise: vertices, or the L x W rectangle."""
        return self.vertices or ((0.0, 0.0), (self.L, 0.0), (self.L, self.W), (0.0, self.W))

    @property
    def experiment_dir(self) -> str:
        base = f"{OUTPUTS_ROOT}/milestone1/{self.experiment}"
        if self.placement:
            base += f"/{self.placement}"
        return f"{base}/runs/{self.sub_run}" if self.sub_run else base

    @property
    def figures_dir(self) -> str:
        return f"{self.experiment_dir}/figures"

    @property
    def data_dir(self) -> str:
        return f"{self.experiment_dir}/data"

    @property
    def p_vent(self) -> float:
        """Baseline vent pressure [Pa abs] = 101325 - 90000 = 11325 Pa."""
        return self.p_inlet - self.vacuum_gauge

    @property
    def dp(self) -> float:
        return self.p_inlet - self.p_vent

    @property
    def dp_ideal(self) -> float:
        return self.p_inlet - self.p_vent_ideal

    @property
    def two_region(self) -> bool:
        return self.K_top is not None and self.K_bottom is not None

    @property
    def K_max(self) -> float:
        return max(*self.K_top, *self.K_bottom) if self.two_region else max(self.K_xx, self.K_yy)

    @property
    def K(self):
        return [[self.K_xx, self.K_xy], [self.K_xy, self.K_yy]]

    def param_caption(self) -> str:
        k = (f"HYPOTHETICAL layout: K_top = diag({self.K_top[0]:.3g}, {self.K_top[1]:.3g}), "
             f"K_bottom = diag({self.K_bottom[0]:.3g}, {self.K_bottom[1]:.3g}) m² (split y = W/2),  "
             if self.two_region else
             f"K = diag({self.K_xx:.0e}, {self.K_yy:.0e}) m² (lit. Table 1),  ")
        return (k + f"φ = {self.phi:g} (lit.),  μ = {self.mu:g} Pa·s (PR2032/PH3630 mixed),  "
                f"Δp = {self.dp/1e3:.1f} kPa (p_vent = {self.p_vent/1e3:.2f} kPa abs),  "
                f"{len(self.gates)} gate(s), {len(self.vents)} vent(s), "
                f"placeholder port Ø = {self.gate_diameter*1e3:g} mm")

    def to_dict(self):
        d = asdict(self)
        d.update(figures_dir=self.figures_dir, data_dir=self.data_dir, p_vent=self.p_vent, dp=self.dp, dp_ideal=self.dp_ideal)
        return d


# Inputs still needed from the team (printed at run time).
NEEDED_INPUTS = [
    ("thickness_h", "Part thickness [mm]", "not needed for fill time (2D, per unit thickness)"),
    ("gate_diameter / vent_diameter", "Port diameters [mm]", "PLACEHOLDER 10 mm"),
    ("inlet model", "Line vs point/semicircle gate", "PLACEHOLDER semicircular cut-out"),
    ("mu", "Mixed viscosity at actual 100:30.3 ratio / temp", "datasheet PH3630 midpoint 0.8375 Pa s"),
    ("K_xx, K_yy", "Measured permeability of 2-layer 14k preform", "literature Table 1: 2e-9, 1e-9 m^2"),
    ("phi", "Measured porosity / fibre volume fraction", "literature Table 1: 0.498"),
    ("weave, areal weight", "Fabric architecture", "unused until K/phi measured"),
]

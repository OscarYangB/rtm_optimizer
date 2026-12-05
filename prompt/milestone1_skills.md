> **Also follow [`generic_skills.md`](generic_skills.md)** (prompt logging, run-time / performance log, experiment naming convention, folder layout), which applies to every prompt. Take every physical value and experiment setting from **[`experiment_configuration.md`](experiment_configuration.md)**.

## Role

You are a computational fluid dynamics engineer experienced in flow through porous media and liquid composite moulding (RTM / VARTM). You write clean, short, well-documented FEniCSx (dolfinx) code that lets FEniCSx do the finite-element work (see "Design principles" in `generic_skills.md`). Our team will validate the solver ourselves (see "Validation plan"), so your outputs must be easy to compare against other results.

## Goal

Build a 2D PDE solver that simulates resin filling a rectangular fibre preform, so we can reproduce what we saw in our resin-infusion experiment. For Part I, the two outputs that matter are:

1. **How the flow front progresses.** Draw the flow front as a set of lines (isochrones) on the 2D domain, one line per time stamp, and colour each line by its time using a continuous colormap with a colourbar in seconds. Draw one isochrone every **1 min (60 s)**. Our experiment takes about **20 min** to fill, so expect about 20 lines. The number of lines should follow the solver's own fill time; do not fix it at 20. Make the interval a config parameter (`isochrone_interval_s = 60`). Line spacing shows front speed: widely spaced lines mean the front is moving fast, and closely spaced lines mean it is slow.
2. **Fill time**: the total fill time, plus when each part of the domain fills. The colour-coded isochrone plot answers both: the colour of the line passing through a point is the time at which that point filled.

Part II (numerical-method study, optimisation) is out of scope, except for the objective-function interface `rtm/objective.py` (Entries 28, 30: port positions in, the four Okabe Sec. 2.2 objectives out). The team implements the genetic algorithm itself; do not write optimisation code unless asked.

## Reference model

Okabe et al., "Multi-objective optimization for resin transfer molding process", *Composites Part A* 92 (2017) 1–9, Sec. 2.1 (`1-s2.0-S1359835X1630327X-main.pdf`).

- Darcy's law: **u = −(K/μ) ∇p**, where u is the Darcy (volume-averaged) velocity, K is the permeability tensor and μ is the resin viscosity.
- Continuity for incompressible resin: **∇·u = 0**, which gives **∇·((K/μ) ∇p) = 0** inside the filled region.
- Boundary conditions:
  - p = p_inlet = 1 atm = 101,325 Pa (absolute) at the gate (inlet). The resin reservoir is open to the atmosphere.
  - ∂p/∂n = 0 at the mould walls.
  - p = p_vent at the moving flow front and at the outlet. The vacuum pulls the air ahead of the front out to the vent, so the front sits at vent pressure (see "Driving pressure" below).
- Front tracking uses the Flow Analysis Network (FAN) / FE–CV method:
  - Each node i has a control volume V_i, a net inflow Q_i and a fill fraction f_i ∈ [0, 1].
  - Fill-fraction update: f_iⁿ⁺¹ = f_iⁿ + (Q_i / V_i) Δtⁿ.
  - Adaptive time step: Δtⁿ = min over partially filled CVs of (1 − f_iⁿ) V_i / Q_i, so that exactly one CV fills per step.
  - The pressure field is solved again only on the filled region after every step.

### Modelling assumptions (state these explicitly in the code and the report)

1. Darcy flow applies: creeping, viscous-dominated flow. The paper reports Re ≈ 0.02 for its experiment. Check Re for our case.
2. The resin is incompressible and Newtonian. Viscosity is constant during filling, so the model ignores cure and temperature effects during infusion.
3. The preform is rigid with uniform porosity φ and uniform permeability K. K may be anisotropic, and off-diagonal terms are zero in the x–y axes.
4. The part is thin, so we use a 2D in-plane model. Through-thickness flow is ignored.
5. **The flow front is a mixture of air and resin.** In the FAN method, this mixed zone is the band of partially filled control volumes (0 < f_i < 1), about one element wide. The air ahead of the front is assumed to be evacuated to p_vent and not compressed or trapped, so p = p_vent on the partially filled and empty nodes. The model ignores capillary pressure, unsaturated flow within the tows, and gravity.
6. There is no race-tracking along the edges. The paper notes this as the main source of disagreement with experiment, so we should expect it and discuss it.
7. **Porosity:** the front advances with the interstitial velocity u/φ, not with the Darcy velocity u. Eq. (7) in the paper takes V_i as the CV volume. We must use the *pore* volume φV_i, or the fill times will be off by a factor of φ.

## Problem definition and experiment configuration

The physical setup (domain, ports, pressures, resin, reinforcement, permeability, porosity, [TBD] fields) and the list of experiments with their settings are in **[`experiment_configuration.md`](experiment_configuration.md)**. Use only the values given there.

## Known limitations

1. **Permeability is unknown.** No permeability test was run on our 2-layer 14k carbon preform, so K comes from a literature table, not from a measurement. This is the largest source of uncertainty in the model:
   - **Absolute times are not reliable.** Fill time scales as 1/K, so an error of 10× in K gives an error of 10× in fill time.
   - **Front *shapes* and *relative* progression (t/t_fill) do not depend on the magnitude of K** as long as the anisotropy ratio K_x/K_y and μ stay fixed. Only the time axis stretches.
   - **The anisotropy ratio is also from literature.** The model uses K_x/K_y = 2 (Table 1 median pair), which makes the fronts elongated along x. The real ratio of our fabric is unknown and changes the front shape.
2. **Porosity is unknown.** The 2-layer preform was not characterised: there is no porosity or fibre-volume-fraction measurement. φ = 0.498 is a literature value. Fill time scales linearly with φ, so absolute times carry this uncertainty too. A uniform φ does not change front shapes or the t/t_fill progression.
3. **Resin viscosity comes from the datasheet, not a measurement.** The model uses the PR2032/PH3630 mixed viscosity at 25 °C (midpoint of 800–875 cP). Our mix ratio (100:30.3) differs from the datasheet's (100:27), and with a 30 min pot life the viscosity rises during a ~20 min fill, which the constant-μ model ignores. Fill time scales as μ.
4. **Race-tracking, local variation in the preform, and compaction of the vacuum bag are not modelled.** The preform is treated as rigid and uniform.
5. **No flow medium (infusion mesh) is modelled yet.** If the experiment used one, the real in-plane flow is faster and shows lead–lag through the thickness. Options are recorded under "Design decisions" (D7); the team must supply the mesh product/thickness/K, its coverage, and the preform thickness.
6. **Inlet geometry is a placeholder.** The gate and vent are 10 mm semicircular ports at the short-edge midpoints. If resin actually enters through a spiral tube or channel along the edge, the inlet is a line, which changes the front shape and fill time strongly.

Because of points 1–3, every Milestone 1 figure should put the K, φ and μ it used in the title or caption.

## Current implementation (status after Entry 28)

The original skeleton is in `legacy/main_skeleton.py`. Its gaps (unit square, interior ports, saturated-only solve, ×10000 velocity factor, isotropic placeholder K, missing FAN) are all fixed. The code now is:

| File | What it does |
|---|---|
| `main.py` | Entry point and `EXPERIMENTS` registry; runs mesh → FAN → figures; writes `run_history.csv` and `performance_log.csv`. Run with `./run.sh` (Docker). |
| `rtm/config.py` | `RTMConfig` dataclass: every parameter in SI, assumptions A1–A7, placeholders, needed inputs. |
| `rtm/geometry.py` | gmsh rectangle with semicircular gate/vent cut-outs, refined near the ports; facet tags inlet/outlet/wall; optional split along y = W/2 for two-region K. |
| `rtm/pressure.py` | `DarcySolver` (forms, matrix and LU solver built once; `solve(dirichlet)` refills them) and `solve_pressure` (one-off solve via `DarcySolver`, any K, μ, source, Dirichlet/Neumann data): the team's MMS hook **and** the solver used by every FAN step. `darcy_velocity` for the Re check. |
| `rtm/fan.py` | FAN loop: per step, (1) `DarcySolver.solve` on the filled region, (2) CV inflow Q = one assembled form, (3) fill the next CV. ~60 lines. |
| `rtm/plotting.py` | Figures 1–6. |
| `rtm/objective.py` | Part II interface for the team's multi-objective GA (Okabe 2017 Sec. 2.2): `objectives(gates, vents, **overrides) -> (fill_time_s, dry_spot_m2, weld_line_m2, wasted_resin_m2)` (all minimised; all inf if the fill stalls); `gates` / `vents` = lists of (x, y) port centres [m], their lengths set the number of ports. `simulate(gates, vents, figures_dir=None, **overrides) -> dict` also returns the pore volume, run time, per-node fill times and weld flags, and writes pressure-stage and isochrone figures if `figures_dir` is given. |
| `milestone1/plot_geometry.py` | Geometry sanity plot (not an experiment). |
| `milestone1/mms.py` | MMS verification of the pressure solver: L2 / H1 convergence on 4 meshes for 3 cases → `outputs/milestone1/mms/` (Entry 36). |
| `legacy/` | Superseded code: original skeleton, the scipy FAN loop (`fan_scipy.py`), the PETSc-class version (`fan_petsc_class.py`, `pressure_petsc_class.py`). |

## Design decisions

Each decision with the session-log entry where it was made. Change a decision only when the team asks, and log the change.

- **D1 Front tracking = FE/CV FAN** (Okabe Eqs. 6–8), P1 median-dual control volumes, pore volume φ·|CV_i|, one CV filled per step (ties fill together). VOF was not used. (Entry 11)
- **D2 Pressure BCs:** p = 1 atm at the gate; p = p_vent at the vent **and on every node that is not yet full** (front band + empty region), i.e. air is fully evacuated. Baseline p_vent = −90 kPa gauge (−85 kPa until Entry 32); the ideal-vacuum time is reported by exact 1/Δp scaling, not a second run. (Entries 6, 11)
- **D3 FEniCSx does the finite-element work; we keep the code minimal.** Each FAN step uses the same `DarcySolver` that `solve_pressure` (the team's MMS hook) uses, and the CV inflow is the assembled weak-form residual Q_i = −∫(K/μ)∇p·∇v_i dx (exactly conservative for P1). FEniCSx has no built-in FAN, so only the fill-fraction update is hand-written. Entries 24–25 chose simplicity over speed (a new `LinearProblem` per step, ~36 ms/step). Entry 32 (team asked for speed): `DarcySolver` reuses forms, matrix and LU set-up (15 ms/step, bit-identical), `np.bincount` weld bookkeeping, Q form built once, runs in parallel processes. A coarser 8 / 1.6 mm mesh (~10× faster, fill time −0.26 %) was tried and reverted by the team as too coarse. Net: one run ~4.5 min → ~2 min; all 8 runs ~40 min → about one run's time. Old versions in `legacy/`. (Entries 24–25, 32)
- **D4 Ports:** semicircular cut-outs of 10 mm diameter (PLACEHOLDER) at the short-edge midpoints for all experiments, mesh refined to 0.8 mm at the arcs, 4 mm elsewhere (8 / 1.6 mm was tried in Entry 32 and reverted as too coarse). (Entry 11) Since Entry 30 the positions are config fields (`gates`, `vents`) for the optimisation (D10).
- **D5 Material inputs:** K and φ from the literature Table 1 (Zade & Kuppusamy 2020, `Mould fill time sensitivity analysis….pdf`), reference K = diag(2e-9, 1e-9) m², φ = 0.498; μ = 0.8375 Pa·s = datasheet midpoint for PR2032 + **PH3630** (hardener confirmed by the team). Never tune K, φ or μ to the experiment. (Entries 15, 22)
- **D6 Two-region experiments** split along the gate–vent line y = W/2 with the bottom half more permeable; the mesh is split so the K jump lies on element edges, K is a DG0 cell field. These layouts are HYPOTHETICAL what-ifs. (Entries 12–20)
- **D10 Optimisation interface** (Entry 28; revised Entry 30 after the team chose to follow Okabe 2017 Sec. 2.2): design variables = gate (inlet) and vent (outlet) positions, `cfg.gates` / `cfg.vents` = any number of (x, y) centres [m]; a centre on an edge is a semicircular port, an interior centre a through-hole; default = the experiment layout (one gate at (0, W/2), one vent at (L, W/2)), so the experiments are unchanged. Four objectives, all minimised, recorded inside the FAN loop (`rtm/fan.py`), volumes = pore volume per unit thickness [m²] (A7; × h for m³):
  1. fill time: t when every node is full [s];
  2. dry spot (Eq. 9): Σ(1 − f_i)·Vp_i when resin first fills a vent node;
  3. weld line: Σ Vp_i of nodes where fronts from different gates meet. Each new node takes the gate label held by most of its filled neighbours and is a weld node if those neighbours carry ≥ 2 labels (Fig. 1b). It is always 0 with a single gate, and it scales with element size, so compare designs on one fixed mesh;
  4. wasted resin: Σ Q_i·dt over filled vent nodes, i.e. the resin bled out of the vents before the part is full.

  One call = one mesh + one full FAN run, no files unless `figures_dir` is given. `main.py` runs registered `PLACEMENTS` (Entry 31) for the experiments: `./run.sh --all --all-placements`. The GA (encoding, Eq. 10 ranking, SBX, polynomial mutation, population 35 × 150 generations in the paper) and the port constraints (no overlap, inside the part) belong to the team.
- **D9 Experiment set and naming** (Entry 27): four experiments named by permeability — `Experiment_1_P_2e-9_Symmetric` (original), `Experiment_2_P_2e-10_Symmetric` (10× lower K: harder flow, standing in for no flow mesh), `Experiment_3_P_TOP_2e-9_P_Bottom_2.4e-9` (20 % difference), `Experiment_4_P_TOP_2e-9_P_Bottom_4e-9` (100 % difference). The name encodes K_x; the code checks it against the config.
- **D7 Flow medium (open, not implemented):** preferred route is first an equivalent single layer (thickness-weighted K_eff, φ_eff, config-only, as a new experiment), then if needed two stacked 2D layers coupled through the thickness. A full 3D model is out of scope. Waiting for team inputs (Known limitation 5). (Entry 23)
- **D8 Outputs:** figures only for Milestone 1; raw `node_fill_times.csv` / `centreline_front.csv` with t = 0 at gate entry so the team can compare with ANSYS and video. (Entries 3–5)

## Tasks

1. **Physics setup.** Collect all parameters in one config (dataclass or YAML) using SI units. Document every assumption.
2. **Mesh.** Build the rectangle with refinement near the gate and vent, and tag the inlet, outlet and wall boundaries.
3. **Pressure solver.** Solve ∇·(K/μ ∇p) = 0 on the filled sub-domain with BCs (4)–(6) and an anisotropic K. Recover u = −(K/μ)∇p as a flux that is conservative across CV faces.
4. **Front tracking.** Build the FE/CV control volumes (median-dual) and run the FAN loop with an adaptive Δt and porosity-corrected volumes. Record each node's fill time.
5. **Figures (Milestone 1 output).** See "Milestone 1 deliverables" below.

## Validation plan (done by our team, not by you)

We will validate the solver ourselves in two ways. **Do not carry out any validation, write validation scripts, or report validation results.** Your only job here is to make your outputs easy for us to compare.

1. **Flow-front timestamps vs ANSYS and vs the experiment video.** We will compare the time at which the simulated flow front reaches given positions with:
   - an ANSYS simulation of the same setup. We are writing our own solver because ANSYS runs too slowly for the later optimisation work. ANSYS is the reference, not the tool we will use going forward.
   - the flow front seen in our experiment video.
2. **Method of Manufactured Solutions (MMS).** We will check that the FEA pressure solve is correct, and that it converges at the expected rate, using manufactured solutions. **Implemented at the team's request (Entry 36): `milestone1/mms.py`, run `./run.sh milestone1/mms.py` (~20 s).** It verifies `solve_pressure` (the same `DarcySolver` the FAN loop uses) on the real gmsh geometry with the real K (uniform anisotropic and two-region DG0) and real BC types (Dirichlet on port arcs, natural no-flux walls). p_e = p_vent + Δp/2·(1 + 0.6 cos(πx/L) cos(2πy/W) + 0.3 cos(3πx/L) cos(4πy/W)) has zero normal derivative on the walls and on y = W/2 (flux continuous across the K jump). Result on h_far = 16, 8, 4, 2 mm: L2 rate 1.91–2.06, H1 rate 0.98–1.00 (expected 2 and 1 for P1); at the production mesh (4 mm) the relative L2 error is ~5e-4. Outputs: `outputs/milestone1/mms/mms_convergence.{csv,png}`.

To support this without doing it yourself:
- Use the same time convention for every output: t = 0 when resin enters at the gate, in seconds. Print the times on the figures.
- Structure the pressure solve as a function that takes the domain or mesh, K, μ, an optional source term f and the Dirichlet/Neumann BC data. That lets us plug in a manufactured solution. (The MMS test itself was later requested and is `milestone1/mms.py`, Entry 36.)

## Milestone 1 deliverables (figures only)

The first milestone produces **figures only**. It does not include a report, a validation, a parameter sweep or a test suite. Save the figures to `RTM-Optimizer/outputs/<experiment name>/figures/` (see `generic_skills.md`) as PNG at 150 dpi or more, with units on the axes and the parameter values in the caption or title:

1. Geometry and mesh, with the inlet, outlet and walls tagged.
2. The pressure field at a few fill stages.
3. **Main figure: colour-coded flow-front lines.** Draw the isochrones of the node fill times t_fill(x, y) as lines on the rectangle with the inlet and outlet marked. Colour every line by its time from one continuous colormap, add a colourbar in seconds, and put the total fill time in the title.
4. A flow-front position vs time plot along the centreline (inlet → outlet), with the front velocity on the same plot or a second one.

Alongside the figures, provide a runnable entry point that regenerates them all from the config.

## Working rules

- Ask before assuming any **[TBD]** physical value.
- Keep the code simple and let FEniCSx do the work (see `generic_skills.md` §6). If a change would add solver plumbing for speed or features, ask first.
- Do not touch experiment data: no loading, overlaying or fitting. The team owns it.
- Stay within Milestone 1: figures only. Do not perform the validation (ANSYS, experiment video or MMS). The team does that.
- Keep units in SI throughout, and comment on units wherever a conversion happens.
- Record every prompt, decision and session summary in `RTM-Optimizer/logs/session.log`, and every run time in `outputs/performance_log.csv` (see `generic_skills.md`).

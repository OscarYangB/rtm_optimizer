# Experiment configuration (RTM-Optimizer)

This file is the single place where the physical setup and every experiment's settings are written down. Milestone prompts (for example `milestone1_skills.md`) point here. Conventions for naming, logging and run time are in `generic_skills.md`.

**Keep this file in sync with the code.** Every experiment listed here must be registered in `EXPERIMENTS` in `main.py`, and the shared defaults live in `rtm/config.py` (`RTMConfig`). If a value changes, update this file and the code together, and log the change in `logs/session.log`.

## 1. Physical setup (shared by all experiments)

| Quantity | Value |
|---|---|
| Domain | Rectangle, L = 342.9 mm (x) × W = 241 mm (y) |
| Thickness h | **[TBD]** mm (needed only for flow rate and volume checks) |
| Inlet (gate) | Midpoint of one short edge: (0, W/2). Port diameter **[TBD]** mm. Modelled as a line inlet (edge segment) or as a point/semicircle? **[TBD]** |
| Outlet (vent) | Midpoint of the opposite short edge: (L, W/2). Port diameter **[TBD]** |
| Driving pressure | Inlet at 1 atm = 101,325 Pa (absolute). Vent pressure p_vent is a config parameter with two cases. **Baseline (realistic):** the vacuum pump only reaches −90 kPa gauge (team, Entry 32; was −85 kPa before), so p_vent = 101,325 − 90,000 = 11,325 Pa (absolute) and Δp = 90 kPa. **Ideal bound:** perfect vacuum, p_vent = 0 Pa (absolute) and Δp ≈ 101.3 kPa. The pressure equation is linear and the geometry is fixed, so both cases give the same front shapes, and the times scale by Δp_ideal/Δp_real ≈ 1.126. Produce the figures for the baseline case and report the ideal-case total fill time alongside. |
| Resin | AE2032-30-X = Aeropoxy resin **PR2032 + hardener PH3630** (hardener confirmed by the team, 2026-11-28; the "-30" refers to PH3630). Infused at **room temperature**, nominal 25 °C (77 °F, the datasheet reference temperature). **Mixed viscosity from the datasheet (`AEROPOXYPR2032TDS.pdf`): 800–875 cP at 77 °F. The model uses the midpoint, μ = 837.5 cP = 0.8375 Pa·s.** Fill time scales directly with μ, so the range gives about ±4.5 % on every time. Mixed specific gravity 1.16, so ρ = 1,160 kg/m³ (needed only for the Reynolds-number check). (Resin alone is 1,650 cP; that value was used up to Entry 21.) **Mix ratio:** datasheet 100 : 27 by weight (or 3 : 1 by volume); as used, 228 g resin + 69 g hardener = 100 : 30.3 by weight, slightly hardener-rich, so the real viscosity may differ a little from the datasheet value. **Pot life (PH3630): 30 min** for a 4 fl oz mass at 77 °F. The model assumes μ is constant with no cure; with a ~20 min fill and a 30 min pot life, viscosity will rise during the real infusion, which would make the real fill slower than the model. |
| Reinforcement | **14k carbon fibre fabric, 2 layers.** Weave or architecture (plain, twill or UD) and areal weight **[TBD]**. |
| Permeability | **Not measured on our preform. This is a known limitation (see "Known limitations").** Use the literature values from the sensitivity table supplied by the team (`logs/attachments/2026-11-26_sensitivity_table1_K_phi.png`). The table gives five anisotropic (K_x, K_y) pairs in m²: (2×10⁻¹⁰, 1×10⁻¹⁰), (6×10⁻¹⁰, 5×10⁻¹⁰), (2×10⁻⁹, 1×10⁻⁹), (6×10⁻⁹, 5×10⁻⁹) and (6×10⁻⁸, 5×10⁻⁸). The reference value is the median pair, **K_x = 2×10⁻⁹, K_y = 1×10⁻⁹ m²**, with off-diagonal terms zero. Keep K as config parameters and print the values used on every figure. |
| Porosity φ (= 1 − V_f) | **Not measured on our preform. This is a known limitation.** Use **φ = 0.498** from the same literature table. Keep it as a config parameter and print it on every figure. |
| Experimental data | **Not your concern.** The team handles all experiment data (video, timestamps). For reference only, the experiment filled in about 20 min. Do not load, process or tune to experiment data. |

Do not invent values for the **[TBD]** fields. Where a value is missing, make it a named parameter, list it in a "needed inputs" table and run with a clearly labelled placeholder.

## 2. Shared numerical and run settings

| Shared parameter | Value | Code |
|---|---|---|
| Domain | 342.9 × 241 mm; gate at (0, W/2), vent at (L, W/2); semicircular ports of 10 mm diameter (placeholder) | `L`, `W`, `gate_diameter`, `vent_diameter` |
| Mesh | P1 triangles; element size 4 mm away from the ports and 0.8 mm at the port arcs, graded over 40 mm. (A coarser 8 / 1.6 mm mesh was tried in Entry 32 and rejected by the team as not detailed enough.) For two-region runs the mesh is split along y = W/2 so the K jump lies on element edges. | `h_far`, `h_port`, `refine_radius` |
| Pressures | p_inlet = 101,325 Pa abs; p_vent = 11,325 Pa abs (−90 kPa gauge), so Δp = 90 kPa. The ideal-vacuum fill time (Δp = 101.3 kPa) is reported alongside. | `p_inlet`, `vacuum_gauge`, `p_vent_ideal` |
| Resin | μ = 0.8375 Pa·s (PR2032/PH3630 mixed, datasheet midpoint of 800–875 cP at 25 °C); ρ = 1,160 kg/m³ | `mu`, `rho` |
| Porosity | φ = 0.498 (literature table) | `phi` |
| Reference permeability | K_x = 2×10⁻⁹, K_y = 1×10⁻⁹ m², diagonal (median pair in the literature table) | `K_xx`, `K_yy` (`K_REF` in `main.py`) |
| Front tracking | FE/CV (FAN) method, one control volume filled per step, pore volume φ·V_i. Each step: pressure on the filled region with `DarcySolver` (forms, matrix and LU solver built once, refilled per step; same code as `solve_pressure`), then the CV inflow Q is one assembled form. Only the fill-fraction update is project code (FEniCSx has no built-in FAN). ~15 ms per step; one run ≈ 2 min. | `rtm/fan.py`, `rtm/pressure.py` |
| Outputs | isochrones every 60 s; pressure snapshots at 10 / 35 / 65 / 95 % of the area filled; PNG at 200 dpi | `isochrone_interval_s`, `pressure_snapshot_fractions`, `figure_dpi` |

## 3. Experiments

| Experiment | Permeability layout | K_x, K_y [m²] | Purpose |
|---|---|---|---|
| `Experiment_1_P_2e-9_Symmetric` | symmetric (uniform) | 2.0×10⁻⁹, 1.0×10⁻⁹ everywhere (Table 1 median pair) | Original baseline. Reference (dashed lines) in the comparison figures of experiments 3 and 4. |
| `Experiment_2_P_2e-10_Symmetric` | symmetric (uniform) | **2.0×10⁻¹⁰, 1.0×10⁻¹⁰** everywhere (Table 1 pair, 10× lower, same 2:1 anisotropy) | Harder flow: stands in for the preform **without the flow mesh** (HYPOTHETICAL). Same front shapes as experiment 1, times ×10. |
| `Experiment_3_P_TOP_2e-9_P_Bottom_2.4e-9` | two regions split along y = W/2 (the gate–vent line) | top 2.0×10⁻⁹, 1.0×10⁻⁹; **bottom 2.4×10⁻⁹, 1.2×10⁻⁹** (bottom 20 % higher in both x and y) | Smaller difference: effect of a 20 % top/bottom permeability difference (HYPOTHETICAL layout). |
| `Experiment_4_P_TOP_2e-9_P_Bottom_4e-9` | two regions split along y = W/2 | top 2.0×10⁻⁹, 1.0×10⁻⁹; **bottom 4.0×10⁻⁹, 2.0×10⁻⁹** (bottom 100 % higher, i.e. 2×, in both x and y) | Larger difference: effect of a 100 % top/bottom permeability difference (HYPOTHETICAL layout). |

### Port placements (design variables of the optimisation, Entry 31)

| Placement | Gates (x, y) [mm] | Vents (x, y) [mm] | Purpose |
|---|---|---|---|
| `Placement_1_G_0-120.5_V_342.9-120.5` | 1: (0, 120.5), semicircle | 1: (342.9, 120.5), semicircle | The physical experiment layout. |
| `Placement_2_G_0-0_V_342.9-241` | 1: (0, 0), quarter circle, bottom-left corner | 1: (342.9, 241), quarter circle, top-right corner | Demo: gate and vent on the diagonal, longest gate-to-vent path (HYPOTHETICAL); Outputs of every placement go to `outputs/<experiment>/<placement>/{figures,data}/`. |

- Every run reports the four objectives of Okabe et al. 2017, Sec. 2.2: fill time [s], dry spot, weld line and wasted resin. The three volumes are pore volumes per unit thickness [m²] and are also printed as a % of the total pore volume. They appear in fig3 (box, plus weld-line nodes as red crosses), `data/summary.json`, `data/node_weld_line.csv`, `run_history.csv` and `placement_comparison.csv`. With a single gate the weld line is always 0.
- fig4 and fig5 sample the y = W/2 centreline between the gate and the vent, so they are drawn only for placement 1. fig6 overlays experiment 1 with the same placement.
- The GA interface is `rtm/objective.py`: `objectives(gates, vents, **overrides)` returns the four values; `simulate(..., figures_dir=...)` also draws the pressure stages and isochrones for any layout.

- Run them with `./run.sh --experiment <#>` or `./run.sh --all` (in order; experiment 1 must exist before experiments 3 and 4 can draw their comparison figures).
- Outputs go to `outputs/<experiment>/figures/` and `outputs/<experiment>/data/`. Each run adds a row to `outputs/run_history.csv` (results) and to `outputs/performance_log.csv` (run time).
- Figures for each experiment: fig1 mesh, fig2 pressure stages, fig3 isochrones, fig4 centreline front. The two-region experiments (3 and 4) also get fig5 (front along the top, centre and bottom lines) and fig6 (overlay on experiment 1).
- Naming: `Experiment_<#>_P_<Kx>_Symmetric` or `Experiment_<#>_P_TOP_<Kx>_P_Bottom_<Kx>` (K_x in m²; see `generic_skills.md` §3).
- To add an experiment, give it the next free number, add a row to the table above, and register it in `main.py`. When experiments are abandoned, delete their output folders; do not archive them. Their parameters and results stay recorded in `logs/session.log`, `run_history.csv` and `performance_log.csv`.

## 4. Gate/vent optimisation (`optimize.py`, Entry 40)

Material = experiment 1 (K = diag(2e-9, 1e-9) m², φ = 0.498, μ = 0.8375 Pa·s, Δp = 90 kPa), default 4 / 0.8 mm mesh. Ports are the 10 mm placeholder holes; a centre within 5 mm of an edge is snapped onto the edge; port centres closer than 12 mm are rejected (penalty, not simulated).

| Stage | What | Settings |
|---|---|---|
| 1 Seed | Jiang, Zhang & Wang, Compos. Part A 33 (2002) 471 (`1-s2.0-S1359835X01001464-main.pdf`), `rtm/distance.py`. Distance from each node to the nearest gate on a 4 mm grid, measured in the plane stretched by √(Kx/Ky) in y (permeability weighting of the distance; the paper assumes isotropic K). Vents at the farthest node of each cut-off group, **largest groups first** (groups < 0.2 % of the area are grid noise); extra vents at the node farthest from all gates and vents. **Score PI = d_fill/d_max + 1000·A_v/A** (run 5, Entry 68): d_fill = distance to the last point to fill, A_v = area of the cut-off groups left without a vent (trapped air). The weight 1000 (paper) makes any trapped group cost more than the whole distance term, so trapped air is avoided first. History: run 3 = paper Eq. 1 (d_vent/d_max + 1000·A_v/A, `legacy/distance_paper_pi.py`); run 4 (Entry 58) = d_fill/d_max only, which put the 1G1V gate at the centre with 16.8 % of the pore volume cut off from its vent (Entry 67) because stage 2 could not see trapped air. A pygad GA over the gate positions minimises PI. | all 25 cases 1–5 gates × 1–5 vents; pop 40, 100 generations |
| 1b Check | every seed simulated once with FAN | `outputs/ga_distance/seeds.csv` |
| 2 Narrow GA | the team's 4-objective FAN GA (Okabe 2017 Sec. 2.2) **+ trapped air** (Entry 68) = 5 objectives, NSGA-II sort. Trapped air (`rtm/objective.py`, `trapped_air`) = pore volume of every unfilled region that gets cut off from all vents before it fills, from the FAN node fill times on mesh connectivity (500 fill-time levels; pockets < 0.2 % of the pore volume are mesh noise). FAN itself (A5) still fills such regions; this objective only measures them, each port coordinate limited to ±25 mm around its seed, first population = seed + random layouts in that box. Runs on the **coarse 8 / 1.6 mm mesh**, used only to rank layouts (team decision, Entry 46) | cases 1G1V, 2G2V, 3G3V, 4G4V, 5G5V; pop 32, 10 generations, 8 parents, elitism 2, uniform crossover, mutation probability 0.2 (replacement from the box) |
| 2b Fine re-check | the 32 best layouts of the coarse GA (no trapped air first, then coarse fill time) **plus the seed** re-simulated on the production 4 / 0.8 mm mesh; only these numbers are reported | coarse/fine fill-time rank correlation 0.99–1.00 in the Entry 53 run |

Best layout of a case = the re-checked layout **without trapped air** with the shortest fine-mesh fill time (if none is free of trapped air: the shortest fill); all five objectives are reported in `results.csv`. Same priority as the stage 1 score. It does not weigh dry spot or wasted resin, which grow with the number of vents (Entry 53). Run 4 results (no trapped-air term) are kept in `outputs/ga_distance_run4_no_trapped_air/`; run 3 (paper PI) in `outputs/ga_distance_paper_pi/`. Note: `utils/optimize_box_test.py` still picks its best by fill time only.

Figures: `./run.sh utils/plot_ga_distance.py` (after `optimize.py`) writes the standard isochrone and pressure-stage figures for every seed (`seeds/<g>G_<v>V/figures/`) and every best layout, plus `objectives_seed_vs_best.png` per case.

### Search-box test (`utils/optimize_box_test.py`, Entry 56)

Question (team): does the GA still end at the same layout if the box is doubled to ±50 mm? Same GA, mesh, population and generations as stage 2; reads the run 3 results (`results.csv`, `<case>/data/evaluations.csv`). Writes `outputs/ga_distance/box_test/`.

| Test | What | Settings |
|---|---|---|
| 1 ±50 mm box | for 1G1V…5G5V, 3 independent GA runs (random seeds 100k + n) with each port coordinate within ±50 mm of its distance seed; the seed is **not** in generation 0, so each run must find the good region itself. The 10 best coarse layouts of each run are re-checked on the fine mesh (one wave per case). | "same layout" = every port within 10 mm of the run 3 best (gates paired with gates, vents with vents) and fill time within 2 % |
| 2 Ground truth 1G1V | gate on a 10 mm grid over the whole part, vent fixed at the run 3 best vent (342.9, 0) mm, coarse mesh; the 2 best grid points (dry spot ≤ 0.1 %) re-checked on the fine mesh | grid optimum = fastest gate with dry spot ≤ 0.1 % pore (a centre gate fills faster but traps air in 3 corners); the GA works for 1G1V if its gate lands within one grid step of it |

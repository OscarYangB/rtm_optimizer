# RTM-Optimizer

This tool chooses the gate (inlet) and vent (outlet) positions for resin transfer moulding (RTM) of a flat
342.9 × 241 mm plate. The physical setup, materials and experiments are described in
[prompt/experiment_configuration.md](prompt/experiment_configuration.md). The project rules (logging, naming,
performance log) are in [prompt/generic_skills.md](prompt/generic_skills.md).

The project has three parts:

| Part | Question it answers | Method | Output |
|---|---|---|---|
| **Milestone 1** | Is the Darcy's law flow solver correct? | Check the pressure solver against an exact (manufactured) solution, then run the 4 lab experiments | `outputs/milestone1/` |
| **Objective 1** | Which gate/vent layout is best, using the distance method only? | Jiang, Zhang & Wang 2002 distance method, every layout scored; no flow simulation | `outputs/objective1_distance/` |
| **Objective 2** | Can a flow-simulation search improve the distance layout? | Two stages: the distance layout is the seed, then a GA runs FAN in a ±25 mm and a ±50 mm box around it and optimises the 5 metrics | `outputs/objective2_two_stage/` |

### Milestone 1: validating the Darcy's law solver

Resin flow through the fibre preform follows Darcy's law, `q = -(K/μ)∇p`. With an incompressible resin this
gives the pressure equation `∇·((K/μ)∇p) = 0`. **FAN** (Okabe et al. 2017) moves the flow front through the
mesh in steps. At each step it solves this equation with FEniCSx/dolfinx, using the inlet pressure at the gates
and the vent pressure at the vents and in the unfilled region, and then fills the control volumes.

The solver is checked in two ways:

- **Manufactured solution** (`milestone1/mms.py`). The solver is run on the real mesh with the ports cut out,
  with both uniform and two-region permeability K, and compared with a known exact pressure field. As the mesh
  is refined, the error drops at the rate expected for linear elements (L2 rate ≈ 2.0, H1 rate ≈ 1.0) for every
  case.
- **The 4 experiments** (`main.py`). Each is run with two layouts: the physical layout (mid-edge to mid-edge)
  and a corner-to-corner layout. Fill times scale as expected: 10× lower K gives 10× longer fill, and a faster
  bottom layer shortens the fill.

| Experiment | P1 mid-edge fill [s] | P2 corner fill [s] |
|---|---|---|
| 1: K = 2e-9 symmetric | 326.53 | 648.35 |
| 2: K = 2e-10 symmetric | 3265.31 | 6483.48 |
| 3: top 2e-9 / bottom 2.4e-9 | 304.83 | 548.25 |
| 4: top 2e-9 / bottom 4e-9 | 246.92 | 346.17 |

### Objective 1: the distance method alone

The distance method needs no flow simulation ([rtm/distance.py](rtm/distance.py)):

1. Every point of the part fills in order of its straight-line distance to the nearest gate.
2. Each time the unfilled region splits, the piece that splits off needs a vent, at its farthest point. Where
   regions split, the largest one carries on, so it ranks first for a vent.
3. The layout scores `PI = d_vent/d_max + 1000·A_v/A`. d_vent is the longest distance from a vent to its nearest
   gate, d_max the longest distance across the part, and A_v the area cut off from every vent (trapped air).

[objective1/distance_search.py](objective1/distance_search.py) scores **every** combination of candidate gate
positions and keeps the lowest PI, so the answer is the exact optimum of the method. Its settings are in
[objective1/config.py](objective1/config.py):

- **Material:** isotropic K = 1e-10 m². With equal K in x and y the distance is plain straight-line distance.
- **Shapes:** the plate (rectangle), a right triangle (the plate cut along its diagonal), and a hexagon (the
  paper's Model 5, sized to fill the plate's 342.9 × 241 mm box).
- **Cases:** rectangle 1G1V, 1G2V, 2G1V, 2G2V, 1G4V; triangle and hexagon 1G1V, 1G2V, 2G1V, 2G2V.
- **Placement**, two separate searches:
  - *boundary*: gates and vents only on the outline, with candidate gates every ~12 mm along each edge;
  - *free*: gates and vents anywhere, with candidate gates on a 12 mm grid inside the part.
- **Grids:** distances, regions and vents use a 4 mm grid.

Region areas are the true areas: every point of the part belongs to its nearest grid node, so even a pocket of
one node counts, and the answer does not depend on the grid (rectangle and triangle 1G1V: corner to opposite
corner, PI 1.000). The paper measures areas on its coarse finite-element mesh, where a pocket smaller than an
element has no area. That is why its Model 1 1G1V gate sits slightly off the corner (gate node 5, PI 0.946) and why
our hexagon scores are higher than the paper's (Entries 111-112).

[objective1/paper_check_jiang2002.py](objective1/paper_check_jiang2002.py) reproduces the paper's Model 1
(Tables 1–5) as a check of the method.

### Objective 2: two-stage optimisation

[objective2/optimize.py](objective2/optimize.py), settings in [objective2/config.py](objective2/config.py):

- **Material and part:** isotropic K = 1e-10 m², the 342.9 × 241 mm plate.
- **Cases:** 1G1V, 2G2V, 3G3V, 4G4V and 5G5V.
- **Stage 1 (seed):** the distance-method layout.
  - For 1G1V and 2G2V, the seed is the Objective 1 answer (free placement).
  - For 3–5 gates, scoring every layout would take days, so a GA searches the same distance score.
  - Each seed is simulated once with FAN, with its flow figures.
- **Stage 2:** a GA that runs FAN on every layout and ranks them on the 5 metrics below (NSGA-II).
  - Each port coordinate stays within the box around its seed: ±25 mm and ±50 mm are separate runs.
  - The first population is the seed plus random layouts in the box.
  - The 32 best layouts are simulated again on the fine mesh, and the best one is chosen.
- **Comparison:** after each box finishes, the seed and the best layout of every finished box are compared:
  where the ports moved, and the change in each of the 5 metrics.

### Evaluation metrics

Every layout, from any part, is judged by the same five FAN metrics, all to be minimised
([rtm/objective.py](rtm/objective.py)). The first four come from Okabe et al. 2017, Sec. 2.2; the fifth was
added in this project (Entry 68).

| Metric | Meaning |
|---|---|
| Fill time [s] | Time until the whole part is filled |
| Dry spot | Pore volume still empty when resin first reaches a vent |
| Weld line | Pore volume where flow fronts from different gates meet (a weak seam) |
| Wasted resin | Resin that flows out of the vents before the fill ends |
| Trapped air | Pore volume cut off from every vent before it fills (an air pocket that cannot escape) |

The best layout of a case is the one with no trapped air and, among those, the shortest fill time.


## Running

dolfinx is installed only in Docker. Run every command through `run.sh`, which starts `dolfinx/dolfinx:stable`.
`rtm/config.py` holds the generic settings, whose defaults are the demo run (`./run.sh`, Experiment 1). Each
objective folder has its own `config.py` with what that objective changes.

| Command | What it does | Output |
|---|---|---|
| `./run.sh` | Demo / Milestone 1: the 4 experiments × 2 placements | `outputs/milestone1/` |
| `./run.sh milestone1/mms.py` | Manufactured-solution check of the pressure solver | `outputs/milestone1/mms/` |
| `./run.sh milestone1/plot_geometry.py` | Mesh and port geometry check | `outputs/milestone1/geometry_check.png` |
| `./run.sh milestone1/check_fan_solvers.py` | Checks that both FAN solvers give the same result, and times them | printed |
| `./run.sh objective1/distance_search.py` | Objective 1: every layout, both placements, 3 shapes (~50 min); `--plot` only redraws | `outputs/objective1_distance/` |
| `./run.sh objective1/paper_check_jiang2002.py` | Reproduces Jiang 2002 Model 1, Tables 1–5 | `outputs/objective1_distance/paper_check_model1/` |
| `./run.sh objective2/optimize.py --stage 1` | Objective 2 seeds + one FAN run each, with flow figures | `outputs/objective2_two_stage/seeds.csv`, `seeds/` |
| `./run.sh objective2/optimize.py --stage 2 --box 25` | Stage 2 in a ±25 mm box (several hours); `--box 50` for ±50 mm | `outputs/objective2_two_stage/box_25mm/`, `comparison*` |

Add `--plot` to an `objective2/optimize.py` command to only redraw its figures, and `--smoke` for a quick logic
check on a coarse mesh (it writes to `*_smoke` folders; delete them afterwards).

### Choosing the FAN solver for each run

Put `--fan-solver` anywhere on the command line, for example `./run.sh --fan-solver linearproblem objective2/optimize.py --stage 1`.

| Solver | How it solves each FAN step | Speed |
|---|---|---|
| `fast` (default) | `DarcySolver` ([rtm/pressure.py](rtm/pressure.py)) builds the forms, matrix and LU once and refills them every step | 1× |
| `linearproblem` | Plain FEniCSx: a new `dolfinx.fem.petsc.LinearProblem` every step | ~2.1× slower |

Both solvers give bit-identical results; `milestone1/check_fan_solvers.py` checks this. From Python, use
`RTMConfig(fan_solver=...)` or `simulate(..., fan_solver=...)`. Every row of `performance_log.csv` records the
solver that was used.

## Key results so far

Milestone 1 results are listed above.

**Objective 1** (`outputs/objective1_distance/results.csv`; one image per case in `<placement>/<shape>/<case>.png`).
Positions in mm; equal-PI mirror images exist for most cases.

| Shape | Case | Boundary: gates → vents | PI | Free: gates → vents | PI |
|---|---|---|---|---|---|
| rectangle | 1G1V | (36.7,0) → (342.9,241) | 0.930 | (36.7,12.1) → (342.9,241) | 0.912 |
| rectangle | 1G2V | (171.4,0) → (342.9,241) (0,241) | 0.706 | (171.4,36.1) → (342.9,241) (0,241) | 0.637 |
| rectangle | 2G1V | (342.9,36.1) (0,36.2) → (171.4,241) | 0.637 | (12.2,36.1) (330.7,36.1) → (171.4,241) | 0.619 |
| rectangle | 2G2V | (171.4,0) (171.4,241) → (0,120.5) (342.9,120.5) | 0.500 | (24.5,108.5) (318.4,132.6) → (159.5,241) (183.4,0) | 0.451 |
| rectangle | 1G4V | (171.4,0) → 2 top corners, (0,60.2) (342.9,60.2) | 0.706 | centre (171.4,120.5) → the 4 corners | 0.500 |
| triangle | 1G1V | (30.3,219.7) → (342.9,0) | 0.912 | (318.4,0) → (0,241) | 0.953 |
| triangle | 1G2V | (85.7,0) → (0,241) (342.9,0) | 0.614 | (110.2,24.1) → (0,241) (342.9,0) | 0.581 |
| triangle | 2G1V | (318.4,0) (0,204.8) → (91.7,0) | 0.536 | (0,204.8) (318.4,0) → (91.7,0) | 0.536 |
| triangle | 2G2V | (318.4,0) (0,48.2) → (171.4,120.5) (0,241) | 0.460 | (0,228.9) (171.4,48.2) → (0,0) (342.9,0) | 0.425 |
| hexagon | 1G1V | (208.2,0) → (87.7,241) | 0.786 | (110.2,84.3) → (342.9,120.5) | 0.687 |
| hexagon | 1G2V | (171.4,0) → (87.7,241) (255.2,241) | 0.744 | (171.4,60.2) → (255.2,241) (87.7,241) | 0.581 |
| hexagon | 2G1V | (278.6,30.1) (64.3,30.1) → (171.4,241) | 0.690 | (171.4,60.2) (220.4,60.2) → (87.7,241) | 0.581 |
| hexagon | 2G2V | (307.2,70.3) (35.7,170.7) → (215.3,241) (127.6,0) | 0.562 | (98,96.4) (244.9,144.6) → (211.3,0) (131.6,241) | 0.433 |

The triangle's free 1G1V (0.953) is worse than its boundary answer (0.912) only because the free search uses a
12 mm grid, which has fewer points on the slanted edge than the boundary search does.

**Hexagon vs the paper (Model 5).** The paper's own layouts, read off its Fig. 23 and scored here, give 0.73,
0.70, 0.70 and 0.46, against the paper's 0.788, 0.702, 0.619 and 0.564. A centre gate with unlimited vents gives
the 6 corner vents of the paper's figure. The free 1G1V answer matches the paper's panel (a), mirrored. For
1G2V and 2G1V our exhaustive search finds lower-PI layouts than the paper's GA reported.

**Objective 2:** being run (see Status).

## Status and known limitations

- **Running:** Objective 2 stage 1, then stage 2 with ±25 mm and ±50 mm.
- **Sub-cell pockets:** a trapped pocket smaller than one 4 mm cell counts as zero area (the paper's rule on its
  mesh), and the search can place gates to exploit this; see Objective 1.
- **3–5 gate seeds:** the GA for 3–5 gates may miss the exact optimum. In the Model 1 check the paper-style GA
  found the optimum in 0–15 % of runs for 2 gates.
- **Circular-front assumption:** the distance method ignores wall effects and the port opening angle. It
  prefers a corner gate, but in FAN a corner gate fills about 2× slower than a mid-edge gate.
- **Inputs not yet measured:** K and φ are assumed values, and the port size is a placeholder.

## Folder map

```
main.py              demo / milestone 1 experiments (FAN)
run.sh               Docker wrapper (see above)
rtm/
  config.py          generic config (RTMConfig): geometry (rectangle or vertices=polygon), material, mesh, fan_solver
  geometry.py        gmsh mesh with refined ports
  pressure.py        Darcy form; DarcySolver (fast) and solve_linear_problem (plain FEniCSx)
  fan.py             FAN flow-front loop
  objective.py       simulate(): the five metrics for one layout
  distance.py        DistanceModel: Jiang 2002 fill distance, vent groups, trapped area, PI
  plotting.py        isochrone and pressure-stage figures
milestone1/          solver checks: mms.py, check_fan_solvers.py, plot_geometry.py
objective1/          config.py, distance_search.py, paper_check_jiang2002.py
objective2/          config.py, optimize.py
legacy/              superseded code, kept for reference (not used)
prompt/              experiment configuration and project rules
logs/session.log     log of every prompt and action
outputs/
  milestone1/          Experiment_1-4, mms, geometry_check.png, placement_comparison.csv
  objective1_distance/ results.csv, run.log, boundary/ and free/<shape>/<case>.png, paper_check_model1/
  objective2_two_stage/ seeds.csv, seeds/, stage*.log, box_25mm/, box_50mm/, comparison.csv, comparison_*.png
  run_history.csv      one row per FAN simulation in main.py
  performance_log.csv  one row per run: run time, evaluations, fan_solver
```

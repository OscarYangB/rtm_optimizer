# Generic skills: apply to every RTM-Optimizer prompt

Every milestone prompt in `prompt/` (for example `milestone1_skills.md`) builds on this file. Follow these rules in every session, whatever the task. If a milestone prompt conflicts with this file, the milestone prompt wins for that milestone only.

## 1. Prompt and session logging

- Log file: `RTM-Optimizer/logs/session.log`. Append to it; never rewrite or delete earlier entries.
- Add one entry for **every** user prompt, including prompts sent mid-task. Use this format:

  ```
  --------------------------------------------------------------------------------
  [YYYY-MM-DD] SESSION <session id> — Entry <n> (<short title>)
  --------------------------------------------------------------------------------
  USER PROMPT (verbatim):
  <exact text of the prompt, typos included>

  DECISIONS:   what was assumed or chosen, and why (placeholders flagged)
  ACTIONS / FILES:   files created, changed, moved or deleted
  RESULTS:     key numbers, with units (fill time, run time, mesh size, ...)
  STATUS:      done / awaiting team input (list what is needed)
  ```
- Number entries in sequence, continuing from the last entry in the file.
- Save attachments the user provides (datasheets, screenshots) to `logs/attachments/YYYY-MM-DD_<name>.<ext>`, and refer to them from the entry.

## 2. Run-time recording (performance log)

- Every solver run must append one row to `outputs/performance_log.csv`. This file is for performance analysis only and is kept separate from the results.
- Measure wall-clock time with `time.perf_counter()`. Every column header carries its unit in brackets:

  | Column | Unit | Meaning |
  |---|---|---|
  | `timestamp` | ISO 8601 | when the run finished |
  | `experiment` | — | experiment folder name (Section 3) |
  | `n_nodes [-]`, `fan_steps [-]` | count | problem size |
  | `mesh_time [s]` | s | gmsh meshing and conversion to dolfinx |
  | `assembly_time [s]` | s | FE operator and control-volume area assembly |
  | `fan_solve_time [s]` | s | FAN filling loop, including every pressure solve |
  | `solver_total_time [s]` | s | **total solver time** = assembly + FAN loop |
  | `plotting_time [s]` | s | figure generation |
  | `total_run_time [s]` | s | whole run, start to finish |
  | `time_per_fan_step [ms]` | ms | FAN loop time divided by the number of steps |

- The same timers are written to the experiment's `data/summary.json` under `run_time`. Print them to the console, and copy the solver and total run times into the session-log entry.
- Results and parameters (fill times, K, φ, μ, Δp, mesh settings) go to `outputs/run_history.csv`, also one row per run with units in the headers. Do not mix run times into this file.
- When a new column is added, the CSV helper rewrites the file with the combined header, so earlier rows are kept.

## 3. Naming convention for experiments and outputs

- Name each experiment by its permeability (P = in-plane permeability K_x in m², written in e-notation without leading zeros in the exponent, e.g. `2e-9`, `2.4e-9`, `2e-10`):
  - **Symmetric** (same K everywhere): `Experiment_<#>_P_<Kx>_Symmetric`, e.g. `Experiment_1_P_2e-9_Symmetric`.
  - **Two-region** (different K in the top and bottom halves): `Experiment_<#>_P_TOP_<Kx>_P_Bottom_<Kx>`, e.g. `Experiment_3_P_TOP_2e-9_P_Bottom_2.4e-9`.
  - `<#>` is a whole number, assigned in order. Numbers are only reused after the old experiment has been abandoned and its outputs deleted.
  - K_y is not in the name; it is listed for every experiment in `experiment_configuration.md`.
- Port placements (gate and vent layouts) are named by number plus the actual port centres in mm: `Placement_<#>_G_<x>-<y>[_<x>-<y>...]_V_<x>-<y>[_<x>-<y>...]`, e.g. `Placement_1_G_0-120.5_V_342.9-120.5` (the physical experiment: one gate at (0, 120.5), one vent at (342.9, 120.5)) and `Placement_2_G_0-0_V_342.9-241` (diagonal corners). Several ports repeat the x-y pair, e.g. `G_0-60_0-180`. Register a layout in `PLACEMENT_LAYOUTS` in `main.py` as `(gates, vents)`, lists of (x, y) in metres; the name is generated from the coordinates (`placement_name` in `rtm/config.py`) and checked by `RTMConfig`, so it can never disagree with what was simulated.
- Register each experiment in the `EXPERIMENTS` dict in `main.py`, with a comment saying what it tests and whether its values are measured, placeholder or HYPOTHETICAL. `rtm/config.py` checks the name against `EXPERIMENT_RE` **and** against the K values in the config, so a name can never disagree with what was simulated.
- Folder layout:

  ```
  outputs/
    run_history.csv                  results/params + the 4 objectives, one row per run (all experiments)
    placement_comparison.csv         the 4 objectives side by side, from the last multi-run invocation
    performance_log.csv              run times, one row per run (all experiments)
    geometry_check.png               utility output (utils/plot_geometry.py), not an experiment
    ga_distance/                     optimize.py: seeds.csv (25 distance seeds + FAN check), results.csv (best per case)
      seeds/<g>G_<v>V/figures/       utils/plot_ga_distance.py: isochrones.png, pressure_stages.png of each seed
      <n>G_<n>V/{figures,data}/      best layout: isochrones.png, pressure_stages.png, seed_vs_best.png,
                                     objectives_seed_vs_best.png; data/evaluations.csv (every layout tried)
      box_test/                      utils/optimize_box_test.py (Entry 56): summary.csv; <n>G_<n>V/figures/{layouts,convergence}.png,
                                     data/{evaluations,history}.csv; 1G_1V/{figures/grid_map.png,data/grid.csv}
    Experiment_<#>_P_.../
      Placement_<#>_G_..._V_.../     one folder per port layout, e.g. Placement_1_G_0-120.5_V_342.9-120.5
        figures/  figN_<what>.png    PNG at 150 dpi or more; units on the axes; K, φ, μ, Δp in the caption
        data/     *.csv, summary.json  SI units, t = 0 when resin enters at the gate
      runs/<sub_run>/{figures,data}/ only for sweeps: one folder per sweep member
  ```
- All physical values and experiment settings live in **`prompt/experiment_configuration.md`**: a shared-parameter table, plus one row per experiment (name, K layout, K values with units, purpose). Milestone prompts point to it rather than repeating it. Update it, together with `main.py` / `rtm/config.py`, whenever an experiment is added or changed, and log the change.
- Abandoned experiments: delete their output folders, do not archive them. Their parameters and results stay in `logs/session.log`, `run_history.csv` and `performance_log.csv`.
- Put helper scripts that are not experiments (geometry checks, converters) in `utils/`. They write to `outputs/`, using paths resolved from the project root.
- Put prompts in `prompt/`, named `milestone<N>_skills.md`. This file is `prompt/generic_skills.md`.

## 4. Running

- dolfinx is not installed on the host. Run everything in the Docker image `dolfinx/dolfinx:stable` through `./run.sh`:
  - `./run.sh` runs experiment 1.
  - `./run.sh --experiment 2` or `--experiment Experiment_2_P_2e-10_Symmetric` runs one experiment.
  - `./run.sh --all` runs every registered experiment.
  - `./run.sh utils/<script>.py` runs a utility script instead of `main.py`, e.g. `./run.sh utils/mms.py` (MMS verification, writes `outputs/mms/`).
  - `--placement 2` (or the full placement name) picks the port layout, default 1; `--all-placements` runs every layout and writes `outputs/placement_comparison.csv`. E.g. `./run.sh --all --all-placements` (all 8 runs in parallel, a few minutes).
  - Docker runs with `--shm-size=4g`: MPI needs shared memory in every process; the 64 MB default killed parallel workers with SIGBUS (Entry 52).
  - `./run.sh optimize.py` runs the distance-seeded genetic algorithm (Entry 40: Jiang et al. 2002 seed + narrow FAN GA, 1G1V ... 5G5V, writes `outputs/ga_distance/`; `--smoke` = quick logic check on a coarse mesh, delete its output after) (pygad, installed into the container at start). It evaluates each generation in parallel, one process per CPU core (32 on the team machine); threads do not work (gmsh needs the main thread).
    The previous wide-search GA is `legacy/optimize_wide.py`.
  - Runs execute in parallel, one process per run (`--workers`, default = number of CPU cores; `--workers 1` runs them one after another). The reference experiment runs first because experiments 3–4 overlay it. Run times in `performance_log.csv` are measured while other runs share the machine.
- Regenerate outputs with the code; never edit figures or CSVs by hand.

## 5. Standing technical rules

- Use SI units throughout. Comment every unit conversion (for example, "mm only for display").
- Never invent [TBD] physical values. Make each one a named config parameter, label it PLACEHOLDER or HYPOTHETICAL on every figure, and list it as a needed input.
- Do not load, overlay or fit experiment data, and do not run validation (ANSYS, video) unless a milestone prompt asks for it. The team owns that work. Exception: the team asked for the MMS verification of the pressure solver (Entry 36): `./run.sh utils/mms.py`.
- Before overwriting or deleting outputs, check what is there. Keep superseded code under `legacy/`.

## 6. Design principles (code)

- **Start from the idea, then let FEniCSx solve it.** Write the physics as a weak form and use FEniCSx built-ins (`fem.form`, `assemble_matrix` / `assemble_vector`, `apply_lifting`, `set_bc`, `dirichletbc`) rather than hand-written matrix slicing, PETSc set-up or custom linear algebra.
- **Write as little code as possible.** Prefer a short, readable loop that mirrors the equations in the reference paper over a faster but harder-to-follow version. Only hand-write what FEniCSx does not provide (for example the FAN fill-fraction update).
- **Simplicity over speed by default.** If a speed-up needs extra plumbing, ask the team first and keep the simple version as the reference; put the alternative in `legacy/` or behind a clearly named option.
- **One solver path.** The pressure solve the team verifies with MMS (`solve_pressure`) and the FAN loop both use `DarcySolver` (`rtm/pressure.py`), so verification covers the production code.
- **Speed (Entry 32, approved by the team):** `DarcySolver` creates the forms, matrix and LU solver once and refills them each FAN step (the standard dolfinx assemble / lifting / set_bc pattern), and runs go in parallel processes. The mesh stays at 4 / 0.8 mm (8 / 1.6 mm was rejected as too coarse). The previous one-`LinearProblem`-per-step version is in `legacy/` (`pressure_linearproblem.py`, `fan_linearproblem.py`); it gives bit-identical results.
- No fancy additions the team did not ask for (extra figures, CLI options, abstraction layers).


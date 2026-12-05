"""Objective 2 run configuration: distance seed (stage 1) + FAN GA in a box around it (stage 2).

Everything objective 2 sets on top of the generic config (rtm/config.py) is here.
"""
from rtm.config import RTMConfig, OUTPUTS_ROOT
from objective1.config import K

# material: isotropic K, the same as objective 1, so the stage-1 seeds are the objective-1 answers (Entry 110)
MATERIAL = dict(K_xx=K, K_yy=K)       # passed to every FAN run
CFG = RTMConfig(sub_run="objective2", **MATERIAL)   # rectangle 342.9 x 241 mm, 4 / 0.8 mm mesh
OUT = f"{OUTPUTS_ROOT}/objective2_two_stage"   # seeds.csv, seeds/<n>G_<n>V/figures/, box_<N>mm/, comparison*
OBJ1_RESULTS = f"{OUTPUTS_ROOT}/objective1_distance/results.csv"   # objective-1 answers used as seeds

# cases: n gates + n vents, n = 1 ... MAX_PORTS
MAX_PORTS = 5
# stage 1: seed = the objective-1 answer (rectangle, free placement; exhaustive, exact) when objective 1 has the
# case (1G1V, 2G2V); otherwise a GA over the same distance score (3G3V-5G5V: too many layouts to score them all)
SEED_NODE_H = 0.012                   # [m] GA gate candidates = nodes of a ~12 mm grid (as objective 1)

# stage 2: FAN GA around each seed, 5 objectives
BOXES_MM = (25.0, 50.0)               # [mm] each port coordinate within +-box of the seed; one run per box (--box)
POP, GENERATIONS = 32, 10             # one population = one wave on 32 cores
COARSE = dict(h_far=0.008, h_port=0.0016)   # [m] GA mesh (ranking only, Entry 46)
TOP_FINE = 32                         # stage 2b: best coarse layouts re-simulated on the fine mesh

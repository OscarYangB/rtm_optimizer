"""Objective 1 run configuration: the distance method alone picks the gates and vents (no flow simulation).

Everything objective 1 changes from the generic config (rtm/config.py) is here.
"""
from rtm.config import RTMConfig

K = 1.0e-10                     # [m^2] isotropic permeability, K_xx = K_yy (Entry 105). With isotropic K the
                                # distance is the plain straight-line distance; K only matters for a later FAN run.
L, W = RTMConfig.L, RTMConfig.W   # 342.9 x 241 mm plate bounding box [m]

# Part outlines: corners (x, y) [m], counter-clockwise, convex, inside the L x W box. None = the full plate.
SHAPES = {
    "rectangle": None,
    "triangle": ((0.0, 0.0), (L, 0.0), (0.0, W)),                          # the plate cut along its diagonal (Entry 90)
    "hexagon": ((L / 4, 0.0), (3 * L / 4, 0.0), (L, W / 2), (3 * L / 4, W), (L / 4, W), (0.0, W / 2)),
    # hexagon: the shape of the user's image, ASSUMED to fill the plate box: side corners at mid-height,
    # top and bottom edges from L/4 to 3L/4 (the image gives the shape, not its dimensions)
}
# (gates, vents) cases per shape
CASES = {
    "rectangle": [(1, 1), (1, 2), (2, 1), (2, 2), (1, 4)],
    "triangle": [(1, 1), (1, 2), (2, 1), (2, 2)],
    "hexagon": [(1, 1), (1, 2), (2, 1), (2, 2)],
}
# where gates and vents may go (Entry 109): "boundary" = gates and vents only on the part outline,
# "free" = anywhere in the part. Each placement is a separate search.
PLACEMENTS = ("boundary", "free")
DISTANCE_H = 0.004              # [m] grid on which distances, groups and vents are computed (vents = its nodes)
GATE_H = 0.012                  # [m] candidate gates: "free" = nodes of a 12 mm grid inside the part (29 x 21 on the plate);
                                # "boundary" = points every ~12 mm along each edge. Corners and edge midpoints included.
                                # Every candidate and every combination of them is scored.


def config(shape: str) -> RTMConfig:
    return RTMConfig(K_xx=K, K_yy=K, vertices=SHAPES[shape], sub_run=f"objective1_{shape}")

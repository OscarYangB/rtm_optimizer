"""Mesh-distance gate/vent placement (Jiang, Zhang & Wang, Compos. Part A 33 (2002) 471-481).

Idea (paper Sec. 2): resin reaches the points closest to a gate first. With only the distance
d_i from every node to its nearest gate, and no flow simulation, we can
  - find the vents (Sec. 2.2): fill the nodes in order of d. Whenever the unfilled region splits
    into separate groups, each group can trap air, so it needs a vent, placed at its farthest node;
  - score a layout (Eq. 1):   PI = d_vent / d_max + k * A_v / A
        d_vent  largest gate-to-vent distance (the last vent to be reached, i.e. the fill length)
        d_max   largest distance between two points of the part (normalises PI)
        A_v     area of the trapped-air groups that have no vent (dry spots), k = 1000
    PI < 1 is a good design; PI > 1 means a dry spot (paper Sec. 2.3).
optimize.py minimises PI (milliseconds per layout) to find the seed layout for each number of
gates and vents, and then runs the FAN GA only in a narrow box around that seed.

Two adaptations to our part:
  1. The part is a convex rectangle, so the paper's mesh distance (shortest path inside the part)
     is the straight-line distance (the paper reports a 1e-14 error on a rectangle).
     Ports are treated as points (10 mm holes are small compared with the 343 x 241 mm part).
  2. The paper assumes isotropic K and suggests weighting the distance by permeability. For a
     uniform anisotropic K the front from a point gate is an ellipse with axis ratio
     sqrt(Kx/Ky); stretching y by sqrt(Kx/Ky) turns it into a circle. So distances are measured
     in the stretched plane (x, y * sqrt(Kx/Ky)) [m].
"""
import numpy as np

K_PENALTY = 1000.0   # paper's dry-spot weight k
MIN_GROUP = 0.002    # a group smaller than 0.2 % of the area is grid noise, not trapped air


class DistanceModel:
    """Grid of nodes over the part (spacing h [m]) with the paper's distance quantities."""

    def __init__(self, cfg, h=0.004):
        nx, ny = round(cfg.L / h) + 1, round(cfg.W / h) + 1
        x, y = np.linspace(0, cfg.L, nx), np.linspace(0, cfg.W, ny)
        self.xy = np.stack(np.meshgrid(x, y, indexing="ij"), -1).reshape(-1, 2)   # [m]
        self.shape = (nx, ny)
        self.stretch = np.sqrt(cfg.K_xx / cfg.K_yy)              # y scale (adaptation 2)
        wx = np.full(nx, x[1] - x[0]); wx[[0, -1]] /= 2          # trapezoid node areas
        wy = np.full(ny, y[1] - y[0]); wy[[0, -1]] /= 2
        self.area = np.outer(wx, wy).ravel()                     # [m^2], sums to L*W
        self.d_max = np.hypot(cfg.L, cfg.W * self.stretch)       # corner to corner [m]
        # 8-neighbour graph of the grid
        idx = np.arange(nx * ny).reshape(nx, ny)
        self.nbrs = [[] for _ in range(nx * ny)]
        for a, b in ((idx[:-1], idx[1:]), (idx[:, :-1], idx[:, 1:]),
                     (idx[:-1, :-1], idx[1:, 1:]), (idx[1:, :-1], idx[:-1, 1:])):
            for i, j in zip(a.ravel(), b.ravel()):
                self.nbrs[i].append(j); self.nbrs[j].append(i)

    def dist(self, p):
        """Distance from every node to the point p = (x, y) [m], in the stretched plane."""
        return np.hypot(self.xy[:, 0] - p[0], (self.xy[:, 1] - p[1]) * self.stretch)

    def fill_distance(self, gates):
        """d_i = distance to the nearest gate: the order in which resin reaches the nodes."""
        return np.min([self.dist(g) for g in gates], axis=0)

    def vent_groups(self, d):
        """Paper Sec. 2.2: the groups of unfilled nodes that get cut off as resin fills the nodes
        in order of d. Returns [(farthest node, group area [m^2])], largest area first.

        Done backwards (largest d first) with union-find: every local maximum of d starts a
        group. Where two groups touch is where the forward fill splits them, so each group that
        has not touched another one before is recorded with its area at that moment."""
        n = d.size
        parent = np.arange(n); size = np.zeros(n); top = np.arange(n); leaf = np.zeros(n, bool)
        seen = np.zeros(n, bool); a_min = MIN_GROUP * self.area.sum(); groups = []

        def find(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]; i = parent[i]
            return i

        for i in np.argsort(-d, kind="stable"):
            seen[i], size[i], leaf[i] = True, self.area[i], True
            roots = list({find(j) for j in self.nbrs[i] if seen[j]})
            noise = [r for r in roots if leaf[r] and size[r] < a_min]
            real = [r for r in roots if r not in noise]
            if len(real) >= 2:                                   # the fill splits here
                groups += [(top[r], size[r]) for r in real if leaf[r]]
            for r in roots:                                      # merge everything into i
                parent[r] = i; size[i] += size[r]
                top[i] = top[r] if d[top[r]] > d[top[i]] else top[i]
            leaf[i] = len(real) == 0 or (len(real) == 1 and leaf[real[0]])
        root = find(0)
        if leaf[root]:                                           # never split: one group
            groups.append((top[root], size[root]))
        return sorted(groups, key=lambda g: -g[1])

    def layout(self, gates, n_vents):
        """Vents for the given gates by the paper's rule, and the performance index PI (Eq. 1).

        The n_vents largest trapped-air groups get a vent at their farthest node; groups left
        without a vent count as dry spot area A_v. If there are more vents than groups, each
        extra vent goes to the node farthest from every gate and every vent placed so far.
        Returns dict(vents=[(x, y)], PI, d_vent [m], A_v [m^2], n_groups)."""
        d = self.fill_distance(gates)
        groups = self.vent_groups(d)
        nodes = [g[0] for g in groups[:n_vents]]
        A_v = sum(g[1] for g in groups[n_vents:])
        while len(nodes) < n_vents:
            far = np.min([d] + [self.dist(self.xy[k]) for k in nodes], axis=0)
            nodes.append(int(np.argmax(far)))
        d_vent = d[nodes].max()
        PI = d_vent / self.d_max + K_PENALTY * A_v / self.area.sum()
        return dict(vents=[tuple(self.xy[k]) for k in nodes], PI=PI, d_vent=d_vent, A_v=A_v,
                    n_groups=len(groups), d=d)

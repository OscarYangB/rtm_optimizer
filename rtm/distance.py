"""Mesh-distance gate/vent placement, after Jiang, Zhang & Wang, Compos. Part A 33 (2002) 471-481.

Idea (paper Sec. 2): resin reaches the points closest to a gate first. With only the distance
d_i from every node to its nearest gate, and no flow simulation, we can
  - find the vents (Sec. 2.2): fill the nodes in order of d. Whenever the unfilled region splits
    into separate groups, each group is reached last at its farthest node, where a vent goes;
  - score a layout (paper Eq. 1, exactly):   PI = d_vent / d_max + W_TRAP * A_v / A
        d_vent  largest distance between a gate and a vent (the paper's "maximum of the
                distances between any gate and vent")
        d_max   largest distance between two points of the part (normalises PI)
        A_v     area of the regions in which vents should be placed but are not; A = part area
        W_TRAP  = k = 1000 (paper)
objective1/distance_search.py minimises PI over every gate combination (objective 1); objective2/optimize.py
minimises it with a GA to seed the FAN GA, which then runs only in a narrow box around that seed (objective 2).

History of the score:
  run 3  paper's Eq. 1, PI = d_vent/d_max + 1000 A_v/A (legacy/distance_paper_pi.py);
  run 4  (Entry 58) PI = d_fill/d_max only: the trapped-air term was dropped because the FAN GA
         (stage 2) could not see trapped air (FAN A5 keeps every unfilled node at the vent pressure),
         so the two stages disagreed. The centre gate then won, with 16.8 % of the pore volume
         cut off from its vent (Entry 67);
  run 5  (Entry 68) both stages see trapped air: stage 2 has a 5th objective (rtm/objective.py,
         trapped_air) and this score has the term back, with the paper's weight W_TRAP = 1000:
         any trapped group (>= 0.2 % of the area) costs more than the whole distance term, so the
         seed avoids trapped air first and then minimises d_fill. Vents go to the LARGEST groups
         first, which leaves the least area without a vent.
  run 6  (Entry 85) back to the paper exactly: Eq. 1 with d_vent (not d_fill), and NO minimum group
         size (MIN_GROUP = 0): the paper keeps every group created when the unfilled nodes split
         (Sec. 2.2). The old 0.2 % filter (runs 3-5) was ours; on this 4 mm grid it removed no
         false groups (same groups as a 2 mm grid), only real small pockets.
Not specified by the paper, kept from run 5: with fewer vents than groups, the LARGEST groups get
the vents (the paper's Eqs. 2-4 only show such designs, not a rule); with more vents than groups,
each extra vent goes to the node farthest from every gate and vent.

Two adaptations to our part:
  1. The part is a convex rectangle, so the paper's mesh distance (shortest path inside the part)
     is the straight-line distance (the paper reports a 1e-14 error on a rectangle).
     Ports are treated as points (10 mm holes are small compared with the 343 x 241 mm part).
  2. The paper assumes isotropic K and suggests weighting the distance by permeability. For a
     uniform anisotropic K the front from a point gate is an ellipse with axis ratio
     sqrt(Kx/Ky); stretching y by sqrt(Kx/Ky) turns it into a circle. So distances are measured
     in the stretched plane (x, y * sqrt(Kx/Ky)) [m].
  3. (Entry 90) a convex polygon part (cfg.vertices, e.g. a triangle) uses the grid nodes inside it;
     straight-line distance is still the mesh distance because the part is convex. Nodes on slanted edges are
     moved onto the edge (Entry 108), otherwise the grid staircase creates false vent groups.
"""
import numpy as np
from scipy.spatial import cKDTree

W_TRAP = 1000.0      # weight of the trapped-air term (paper's Eq. 1)


class DistanceModel:
    """Grid of nodes over the part (spacing h [m]) with the paper's distance quantities."""

    def __init__(self, cfg, h=0.004):
        nx, ny = round(cfg.L / h) + 1, round(cfg.W / h) + 1
        x, y = np.linspace(0, cfg.L, nx), np.linspace(0, cfg.W, ny)
        xy = np.stack(np.meshgrid(x, y, indexing="ij"), -1).reshape(-1, 2)   # [m]
        self.shape = (nx, ny)
        self.stretch = np.sqrt(cfg.K_xx / cfg.K_yy)              # y scale (adaptation 2)
        # adaptation 3 (Entry 90): a convex polygon part (cfg.vertices) keeps the grid nodes inside it;
        # a node with a grid neighbour outside is a boundary node. The rectangle keeps every node.
        V = np.array(cfg.outline); E = np.roll(V, -1, 0) - V
        cross = E[:, 0] * (xy[:, None, 1] - V[:, 1]) - E[:, 1] * (xy[:, None, 0] - V[:, 0])
        keep = (cross >= -1e-9).all(1)
        idx = np.arange(nx * ny).reshape(nx, ny)
        out = ~keep.reshape(nx, ny); near_out = np.zeros_like(out)
        near_out[1:] |= out[:-1]; near_out[:-1] |= out[1:]; near_out[:, 1:] |= out[:, :-1]; near_out[:, :-1] |= out[:, 1:]
        on_edge = ((xy == 0) | (xy >= [cfg.L - 1e-9, cfg.W - 1e-9])).any(1) | near_out.ravel()
        self.xy, self.on_edge = xy[keep], on_edge[keep]   # boundary nodes
        # Entry 108: on a slanted edge the kept nodes form a staircase; each stair tip is a small false distance
        # peak and became a false vent group (hexagon, centre gate: 30 groups instead of 6). Move those boundary
        # nodes onto the nearest edge, where a real mesh has them. No effect on the rectangle (no slanted edges).
        for i in np.flatnonzero(self.on_edge & ~((self.xy <= 1e-9) | (self.xy >= [cfg.L - 1e-9, cfg.W - 1e-9])).any(1)):
            q = [a + np.clip((self.xy[i] - a) @ e / (e @ e), 0, 1) * e for a, e in zip(V, E)]
            self.xy[i] = min(q, key=lambda p: np.hypot(*(self.xy[i] - p)))
        P = V * [1, self.stretch]                                # longest distance = between two corners
        self.d_max = max(np.hypot(*(p - q)) for p in P for q in P)   # [m]
        # 8-neighbour graph of the grid (nodes inside the part)
        new = np.full(nx * ny, -1); new[keep] = np.arange(keep.sum())
        self.nbrs = [[] for _ in range(keep.sum())]
        for a, b in ((idx[:-1], idx[1:]), (idx[:, :-1], idx[:, 1:]),
                     (idx[:-1, :-1], idx[1:, 1:]), (idx[1:, :-1], idx[:-1, 1:])):
            for i, j in zip(new[a.ravel()], new[b.ravel()]):
                if i >= 0 and j >= 0:
                    self.nbrs[i].append(j); self.nbrs[j].append(i)
        # Node areas (Entry 112): every point of the part belongs to its nearest node (8 x 8 samples per grid cell), so
        # a group's area = sum of its node areas is the true area up to ~h/2 at its edge and converges as h -> 0.
        # On the rectangle these are the trapezoid areas (h^2 inside, h^2/2 on edges, h^2/4 at corners). Even a
        # one-node pocket counts. (Entry 109 counted whole cells only: a pocket smaller than one cell was free, so the
        # 1G1V gate slid ~40 mm off the corner on the 4 mm grid and 22 mm on a 1 mm grid - a grid effect, Entry 111.)
        n = [8 * (nx - 1), 8 * (ny - 1)]                         # 8 x 8 samples per grid cell
        f = np.stack(np.meshgrid((np.arange(n[0]) + 0.5) * cfg.L / n[0], (np.arange(n[1]) + 0.5) * cfg.W / n[1]), -1).reshape(-1, 2)
        f = f[((E[:, 0] * (f[:, None, 1] - V[:, 1]) - E[:, 1] * (f[:, None, 0] - V[:, 0])) >= 0).all(1)]   # inside the part
        self.area = np.bincount(cKDTree(self.xy).query(f)[1], minlength=len(self.xy)) * cfg.L * cfg.W / (n[0] * n[1])   # [m^2]

    def dist(self, p):
        """Distance from every node to the point p = (x, y) [m], in the stretched plane."""
        return np.hypot(self.xy[:, 0] - p[0], (self.xy[:, 1] - p[1]) * self.stretch)

    def fill_distance(self, gates):
        """d_i = distance to the nearest gate: the order in which resin reaches the nodes."""
        return np.min([self.dist(g) for g in gates], axis=0)

    def vent_groups(self, d, allowed=None, events=None):
        """Paper Sec. 2.2: the groups of unfilled nodes that get cut off as resin fills the nodes in order of d.
        Returns [(vent node, weight [m^2])], largest weight first.

        Done backwards (largest d first) with union-find: every local maximum of d starts a group. Where groups
        touch is where the forward fill splits a region. There the LARGEST group carries on (the paper keeps the
        original region; ties: the one with the farther node) and the others end, each recorded with its area at
        that moment. The group that lasts to the end gets the whole part. So the main region ranks first and a
        pocket that splits off late cannot take its vent (Entry 110). Areas = sum of node areas (nearest-node
        share of the part), so even a pocket of one node counts (Entry 112).
        allowed (bool per node): a group's vent node is its farthest ALLOWED node; a group with no allowed node is
        returned with node -1 (it cannot get a vent).
        events (list, optional): filled with (node, roots it joins, their areas) for trapped_area()."""
        n = d.size
        kd = d if allowed is None else np.where(allowed, d, -np.inf)   # vent-node ranking
        parent = np.arange(n); size = np.zeros(n); top = np.arange(n); seen = np.zeros(n, bool); groups = []

        def find(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]; i = parent[i]
            return i

        for i in np.argsort(-d, kind="stable"):
            seen[i] = True
            size[i] = self.area[i]
            roots = list({find(j) for j in self.nbrs[i] if seen[j]})
            if events is not None:
                events.append((i, roots, [size[r] for r in roots]))
            if roots:
                keep = max(roots, key=lambda r: (size[r], kd[top[r]]))  # the region that carries on
                groups += [(top[r], size[r]) for r in roots if r != keep]   # the pockets that split off here
                top[i] = top[keep] if kd[top[keep]] >= kd[i] else i
            for r in roots:                                      # merge everything into i
                parent[r] = i; size[i] += size[r]
        root = find(0)
        groups.append((top[root], size[root]))
        groups = [(k if np.isfinite(kd[k]) else -1, a) for k, a in groups]
        return sorted(groups, key=lambda g: -g[1])

    @staticmethod
    def trapped_area(events, vents):
        """A_v [m^2] for the given vent nodes, replaying the fill (Entry 110): when a region with a vent splits,
        every piece without a vent is trapped air, with its area at that moment."""
        has = np.zeros(len(events), bool); has[list(vents)] = True; A_v = 0.0
        for i, roots, sizes in events:
            h = has[i] or any(has[r] for r in roots)
            if h:
                A_v += sum(a for r, a in zip(roots, sizes) if not has[r])
            has[i] = h
        return A_v

    def layout(self, gates, n_vents, edge_only=False):
        """Vents for the given gates, and the score PI = d_vent / d_max + W_TRAP * A_v / A (paper Eq. 1).

        The n_vents highest-ranked groups (vent_groups) get a vent at their farthest node. If there are more
        vents than groups, each extra vent goes to the node farthest from every gate and every vent placed so
        far. A_v = trapped air for these vents (trapped_area). edge_only: vents only on the part boundary
        (farthest boundary node of each group; a group that does not touch the boundary cannot be vented).
        Returns dict(vents=[(x, y)], PI, d_fill [m], d_vent [m], A_v [m^2], n_groups, d)."""
        d = self.fill_distance(gates)
        allowed = self.on_edge if edge_only else None
        events = []
        groups = self.vent_groups(d, allowed, events)                   # highest rank first
        nodes = [g[0] for g in groups if g[0] >= 0][:n_vents]
        while len(nodes) < n_vents:
            far = np.min([d] + [self.dist(self.xy[k]) for k in nodes], axis=0)
            nodes.append(int(np.argmax(far if allowed is None else np.where(allowed, far, -np.inf))))
        A_v = self.trapped_area(events, nodes)
        return dict(vents=[tuple(self.xy[k]) for k in nodes], PI=d[nodes].max() / self.d_max + W_TRAP * A_v / self.area.sum(), d_fill=d.max(),
                    d_vent=d[nodes].max(), A_v=A_v, n_groups=len(groups), d=d)

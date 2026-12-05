"""Darcy pressure solve (dolfinx, P1 Lagrange).

Strong form solved (Okabe Eq. 3 with an optional source for MMS):
        -div( (K/mu) grad p ) = f              in Omega
                            p = p_D            on Gamma_D   (gate, vent, flow front)
              (K/mu) grad p . n = g            on Gamma_N   (g = 0 on the mould walls)
Darcy velocity: u = -(K/mu) grad p   [m/s].  Note g = -u.n, i.e. g is the INFLOW flux.

`solve_pressure` is the stand-alone entry point for the team's MMS study: it takes the mesh,
K, mu, an optional source f and Dirichlet/Neumann data, and returns p_h.  The FAN filling
loop (fan.py) uses the same code, `DarcySolver`, set up once and re-solved at every step.
Two ways to solve the FAN pressure step, chosen by cfg.fan_solver (README "FAN solver"):
  "fast"           DarcySolver: forms, matrix and LU built once, refilled every step (Entry 32, ~2x faster).
  "linearproblem"  solve_linear_problem: a new FEniCSx LinearProblem every step, nothing reused; only FEniCSx
                   built-ins (the original version, legacy/pressure_linearproblem.py). Same results.
"""
import numpy as np
import ufl
from dolfinx import fem, default_scalar_type
from dolfinx.fem import petsc
from dolfinx.fem.petsc import LinearProblem
from petsc4py import PETSc

from .geometry import TOP, BOTTOM


def _as_tensor(msh, K):
    """K: scalar, 2x2 nested list/array, or a UFL expression -> UFL 2x2 tensor [m^2]."""
    if isinstance(K, ufl.core.expr.Expr):
        return K if K.ufl_shape == (2, 2) else K * ufl.Identity(2)
    K = np.asarray(K, dtype=float)
    if K.ndim == 0:
        K = K * np.eye(2)
    return fem.Constant(msh, default_scalar_type(K))


def _as_coeff(msh, V, value):
    if value is None or isinstance(value, (ufl.core.expr.Expr, fem.Function)):
        return value
    if callable(value):
        fn = fem.Function(V)
        fn.interpolate(value)
        return fn
    return fem.Constant(msh, default_scalar_type(value))


def darcy_bilinear_form(V, K, mu):
    """a(p, v) = int (K/mu) grad p . grad v dx   (units: m^3/(Pa s) * Pa -> m^2/s per m)."""
    msh = V.mesh
    p, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    Kt = _as_tensor(msh, K)
    mu_c = mu if isinstance(mu, ufl.core.expr.Expr) else fem.Constant(msh, default_scalar_type(mu))
    return ufl.inner((Kt / mu_c) * ufl.grad(p), ufl.grad(v)) * ufl.dx, Kt, mu_c


class DarcySolver:
    """The Darcy pressure problem above, set up once and solved for many Dirichlet sets.

    The forms, matrix, vector and LU solver are created in __init__; solve() refills them for
    the given Dirichlet data (the standard dolfinx assemble / apply_lifting / set_bc pattern).
    The FAN loop changes only WHICH nodes are Dirichlet, so the sparsity pattern and the
    symbolic LU factorisation are reused every step (about 2x faster than a new LinearProblem).

    K, mu, f, neumann, facet_tags, petsc_options: as in solve_pressure.
    """

    def __init__(self, V, K, mu, f=None, neumann=None, facet_tags=None, petsc_options=None):
        msh = V.mesh
        self.V, self.facet_tags = V, facet_tags
        a, _, _ = darcy_bilinear_form(V, K, mu)
        v = ufl.TestFunction(V)
        L = _as_coeff(msh, V, f if f is not None else 0.0) * v * ufl.dx
        if neumann:
            ds = ufl.Measure("ds", domain=msh, subdomain_data=facet_tags)
            for tag, g in neumann:
                L += _as_coeff(msh, V, g) * v * ds(tag)
        self.a, self.L = fem.form(a), fem.form(L)
        self.A = petsc.create_matrix(self.a)
        self.b = petsc.create_vector(V)
        self.ksp = PETSc.KSP().create(msh.comm)
        self.ksp.setOperators(self.A)
        prefix = f"darcy_{id(self)}_"
        opts = PETSc.Options()
        for k, val in (petsc_options or {"ksp_type": "preonly", "pc_type": "lu"}).items():
            opts[prefix + k] = val
        self.ksp.setOptionsPrefix(prefix)
        self.ksp.setFromOptions()

    def bcs(self, dirichlet):
        """dirichlet = list of (where, value) -> list of fem.DirichletBC (see solve_pressure)."""
        V, out = self.V, []
        for where, value in dirichlet:
            if isinstance(where, (int, np.integer)):
                dofs = fem.locate_dofs_topological(V, V.mesh.topology.dim - 1,
                                                   self.facet_tags.find(where))
            elif callable(where):
                dofs = fem.locate_dofs_geometrical(V, where)
            else:
                dofs = np.asarray(where, dtype=np.int32)
            if isinstance(value, ufl.core.expr.Expr) and not isinstance(value, fem.Function):
                g = fem.Function(V)
                g.interpolate(fem.Expression(value, V.element.interpolation_points))
                value = g
            val = _as_coeff(V.mesh, V, value)
            out.append(fem.dirichletbc(val, dofs) if isinstance(val, fem.Function)
                       else fem.dirichletbc(val, dofs, V))
        return out

    def solve(self, dirichlet) -> fem.Function:
        bcs = self.bcs(dirichlet)
        self.A.zeroEntries()
        petsc.assemble_matrix(self.A, self.a, bcs=bcs)        # Dirichlet rows/cols -> identity
        self.A.assemble()
        with self.b.localForm() as b:
            b.set(0.0)
        petsc.assemble_vector(self.b, self.L)
        petsc.apply_lifting(self.b, [self.a], bcs=[bcs])       # move known p to the RHS
        self.b.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
        petsc.set_bc(self.b, bcs)
        p = fem.Function(self.V)
        self.ksp.solve(self.b, p.x.petsc_vec)
        p.x.scatter_forward()
        return p


def solve_linear_problem(V, K, mu, dirichlet, petsc_options=None) -> fem.Function:
    """The FAN pressure step the plain FEniCSx way: weak form + Dirichlet BCs -> LinearProblem.solve().
    dirichlet = list of (dofs, value [Pa]); no source, no-flux walls (the FAN case)."""
    a, _, _ = darcy_bilinear_form(V, K, mu)
    L = fem.Constant(V.mesh, default_scalar_type(0.0)) * ufl.TestFunction(V) * ufl.dx
    bcs = [fem.dirichletbc(default_scalar_type(val), np.asarray(dofs, dtype=np.int32), V) for dofs, val in dirichlet]
    return LinearProblem(a, L, bcs=bcs, petsc_options=petsc_options or {"ksp_type": "preonly", "pc_type": "lu"},
                         petsc_options_prefix="darcy_lp_").solve()


def solve_pressure(msh, K, mu, dirichlet, f=None, neumann=None, facet_tags=None,
                   degree=1, petsc_options=None, V=None):
    """Solve the Darcy pressure problem once and return p_h (fem.Function).

    msh        : dolfinx mesh (coordinates in m)
    K          : permeability [m^2] - scalar, 2x2 array, or UFL expression (anisotropic OK)
    mu         : viscosity [Pa s] - float or UFL expression
    dirichlet  : list of (where, value). `where` is a facet-tag int (needs facet_tags), an array
                 of dofs, or a callable marker x -> bool (geometric). `value` is a float,
                 callable x -> values, UFL expression or fem.Function.  [Pa]
    f          : optional source [1/s] (float, callable, or UFL expr) - for MMS
    neumann    : optional list of (facet_tag, g); g = (K/mu) grad p . n [m/s]. Unlisted
                 boundaries are natural no-flux walls (g = 0).
    V          : optional existing P1 space (so dof numbers match the caller's); else created
    Same code path as the FAN loop (DarcySolver), so MMS verifies the production solver.
    """
    V = V if V is not None else fem.functionspace(msh, ("Lagrange", degree))
    return DarcySolver(V, K, mu, f, neumann, facet_tags, petsc_options).solve(dirichlet)


def darcy_velocity(p_h, K, mu):
    """u = -(K/mu) grad p as a DG0 vector field [m/s] (exact for P1 pressure)."""
    msh = p_h.function_space.mesh
    Kt = _as_tensor(msh, K)
    W = fem.functionspace(msh, ("DG", 0, (msh.geometry.dim,)))
    u = fem.Function(W)
    u.interpolate(fem.Expression(-(Kt / mu) * ufl.grad(p_h), W.element.interpolation_points))
    return u


def permeability(cfg, msh, cell_tags):
    """UFL permeability tensor [m^2]: uniform 2x2 constant, or cell-wise (DG0) two-region."""
    if not cfg.two_region:
        return cfg.K
    Q = fem.functionspace(msh, ("DG", 0))
    kx, ky = fem.Function(Q), fem.Function(Q)
    for tag, (Kx, Ky) in ((TOP, cfg.K_top), (BOTTOM, cfg.K_bottom)):
        kx.x.array[cell_tags.find(tag)] = Kx
        ky.x.array[cell_tags.find(tag)] = Ky
    assert np.all(kx.x.array > 0), "every cell needs a region tag"
    return ufl.as_matrix([[kx, 0], [0, ky]])   # diagonal, zero off-diagonal (A3)

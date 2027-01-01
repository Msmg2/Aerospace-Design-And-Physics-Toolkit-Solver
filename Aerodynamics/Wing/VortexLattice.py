'''
Vortex lattice method: horseshoe vortices on the mean surface. Handles taper,
twist, sweep and dihedral; Goethert rule for compressibility (method 'vlm').

_vortex_lattice  any planform; the joints between sections become strip edges
VortexLattice    the single-trapezoid call
_segment         Biot-Savart velocity of straight vortex segments
_with_breaks     strip edges with the section joints pinned on them

It returns the "linear solution" dict described in the comment below.
Overview in Aerodynamics.py, section 4.
'''
import numpy as np

from Airfoil.SectionLookup import _section
from Wing.Planform import Trapezoid, _section_tan_d


# ------------------------------------------------------------------------------
# Wing methods
#
# Every method returns the same "linear solution" dict:
#   CL0, CLa          CL = CL0 + CLa * alpha            (alpha in rad)
#   CDi_coef          CDi = c0 + c1 * alpha + c2 * alpha^2
#   e                 span efficiency CLa^2 / (pi AR c2)
#   x_ac, Cm_ac       aerodynamic centre from root LE [m], Cm about it (ref MAC)
#   y, c              spanwise stations on the right half [m] and local chord
#   cl0, cla          local cl = cl0 + cla * alpha at those stations
# ------------------------------------------------------------------------------
def _segment(P, A, B, tol):
    '''
    Velocity at the points P (nP, 3) induced by unit-strength straight vortex
    segments A -> B (nS, 3), Biot-Savart. Returns (nP, nS, 3). Points closer
    than tol to a segment's line get zero.
    '''
    r1 = P[:, None, :] - A[None, :, :]
    r2 = P[:, None, :] - B[None, :, :]
    r0 = B - A
    cr = np.cross(r1, r2)
    cr2 = np.einsum('ijk,ijk->ij', cr, cr)
    n1 = np.linalg.norm(r1, axis=-1)[..., None]
    n2 = np.linalg.norm(r2, axis=-1)[..., None]
    dot = np.einsum('jk,ijk->ij', r0, r1 / n1 - r2 / n2)
    ok = cr2 > tol ** 2 * np.einsum('jk,jk->j', r0, r0)[None, :]
    k = np.where(ok, dot / (4.0 * np.pi * np.where(ok, cr2, 1.0)), 0.0)
    return cr * k[..., None]


def _with_breaks(edges, breaks):
    '''
    Strip edges (sorted) with every value of breaks made an edge: the nearest
    inner edge is moved onto it when it is close, otherwise it is inserted.
    '''
    edges = np.array(edges, dtype=float)
    pinned = []
    for v in np.atleast_1d(breaks):
        i = int(np.argmin(np.abs(edges - v)))
        inner = 0 < i < edges.size - 1 and edges[i] not in pinned
        if inner and abs(edges[i] - v) < 0.5 * min(edges[i] - edges[i - 1], edges[i + 1] - edges[i]):
            edges[i] = v
        else:
            edges = np.sort(np.append(edges, v))
        pinned.append(v)
    return edges


def _vortex_lattice(p, airfoil=None, M=0.0, Re=None, n_span=20, n_chord=6, spacing='cosine'):
    '''
    (p = Planform(...); see VortexLattice for the single-trapezoid call. The
    joints between wing sections are made strip edges, so the lattice follows
    every section's taper, sweep and dihedral exactly.)
    Vortex lattice method with horseshoe vortices on the (flat) mean surface.

    Model assumptions
    -----------------
    * bound vortex at 1/4 and control point at 3/4 of each panel, trailing
      legs parallel to the x axis to infinity
    * camber through the zero-lift line: every panel normal is tilted by
      (local twist - alpha_L0); the airfoil Cm0 is added to Cm_ac
    * small angles: freestream (1, 0, alpha) (linear in alpha)
    * Goethert rule: influence coefficients on the planform stretched by
      1/beta in x; loads are the same, so CL = CL_stretched / beta
    * induced drag in the Trefftz plane
    n_span  : spanwise strips on one half;  n_chord: chordwise panels
    spacing : 'cosine' (strips refined towards the tip) or 'uniform'
    '''
    if spacing not in ('cosine', 'uniform'):
        raise ValueError("VortexLattice: spacing must be 'cosine' or 'uniform'")
    S, b = p['S'], p['b']
    _, aL0, Cm0, _ = _section(airfoil, Re)
    beta = np.sqrt(1.0 - M ** 2)
    half = 0.5 * b
    breaks = p['y'][1:-1] / half                  # section joints (none for one trapezoid)

    # strip edges from left tip to right tip, panel edges along the chord.
    # With cosine spacing the control stations sit at the angular midpoint
    # of each strip (semicircle method), which converges much faster.
    if spacing == 'cosine':
        phi = _with_breaks(np.linspace(0.0, 0.5 * np.pi, int(n_span) + 1), np.arcsin(breaks))
        eta = np.sin(phi)
        eta_c = np.sin(0.5 * (phi[:-1] + phi[1:]))
    else:
        eta = _with_breaks(np.linspace(0.0, 1.0, int(n_span) + 1), breaks)
        eta_c = 0.5 * (eta[:-1] + eta[1:])
    y_e = half * np.concatenate([-eta[::-1], eta[1:]])
    y_m = half * np.concatenate([-eta_c[::-1], eta_c])
    ns = y_e.size - 1
    xi = np.linspace(0.0, 1.0, int(n_chord) + 1)
    xi_q = xi[:-1] + 0.25 * np.diff(xi)           # bound vortices
    xi_c = xi[:-1] + 0.75 * np.diff(xi)           # control points

    def chord(y):
        return np.interp(np.abs(y), p['y'], p['c'])

    def points(xi_, y):                           # -> (n_chord * ns, 3)
        yy = np.broadcast_to(y, (xi_.size, y.size))
        xx = np.interp(np.abs(yy), p['y'], p['x_le']) + xi_[:, None] * chord(yy)
        zz = np.interp(np.abs(yy), p['y'], p['z'])
        return np.stack([xx, yy, zz], axis=-1).reshape(-1, 3)

    A = points(xi_q, y_e[:-1])
    B = points(xi_q, y_e[1:])
    P = points(xi_c, y_m)

    # panel normals: tilted nose-up by (twist - alpha_L0), rotated by the
    # dihedral of the section each strip belongs to
    side = np.sign(y_m)
    tan_dm = _section_tan_d(p, y_m)
    cos_dm = 1.0 / np.sqrt(1.0 + tan_dm ** 2)
    sin_dm = tan_dm * cos_dm
    eps = np.interp(np.abs(y_m), p['y'], p['twist']) - aL0
    eps, side, sin_d, cos_d = (np.broadcast_to(v, (xi_c.size, ns)).ravel()
                               for v in (eps, side, sin_dm, cos_dm))
    normal = np.stack([np.sin(eps), -side * sin_d * np.cos(eps),
                       cos_d * np.cos(eps)], axis=-1)

    # influence coefficients on the stretched planform (Goethert)
    st = np.array([1.0 / beta, 1.0, 1.0])
    As, Bs, Ps = A * st, B * st, P * st
    far = np.array([1e6 * b, 0.0, 0.0])
    tol = 1e-9 * b
    vel = (_segment(Ps, As + far, As, tol) + _segment(Ps, As, Bs, tol)
           + _segment(Ps, Bs, Bs + far, tol))
    aic = np.einsum('ijk,ik->ij', vel, normal)

    # flow tangency (unit V):  aic Gamma = -(1, 0, alpha) . n
    G_0 = np.linalg.solve(aic, -normal[:, 0])
    G_a = np.linalg.solve(aic, -normal[:, 2])

    # loads (Kutta-Joukowski on the bound vortices, original planform)
    dy = B[:, 1] - A[:, 1]
    x_b = 0.5 * (A[:, 0] + B[:, 0])
    CL0, CLa = (2.0 * np.sum(G * dy) / S for G in (G_0, G_a))
    Cm0_le, Cma_le = (-2.0 * np.sum(G * dy * x_b) / (S * p['MAC']) for G in (G_0, G_a))
    x_ac = -Cma_le / CLa * p['MAC']
    Cm_ac = Cm0_le + CL0 * x_ac / p['MAC'] + Cm0

    # strip circulation and local cl
    Gs_0 = G_0.reshape(xi_c.size, ns).sum(axis=0)
    Gs_a = G_a.reshape(xi_c.size, ns).sum(axis=0)
    c_m = chord(y_m)

    # Trefftz plane: trailing vortex at strip edge k has strength
    # Gs[k] - Gs[k-1]; normal wash at the strip centres
    z_e, z_m = (np.interp(np.abs(v), p['y'], p['z']) for v in (y_e, y_m))
    ry = y_m[:, None] - y_e[None, :]
    rz = z_m[:, None] - z_e[None, :]
    K = ((rz * (-np.sign(y_m) * sin_dm)[:, None] - ry * cos_dm[:, None])
         / (2.0 * np.pi * (ry ** 2 + rz ** 2)))
    D = np.eye(ns + 1, ns) - np.eye(ns + 1, ns, k=-1)
    ds = np.hypot(np.diff(y_e), np.diff(z_e))
    Qm = -(ds[:, None] * (K @ D)) / S             # CDi = Gs . Qm . Gs
    CDi_coef = (Gs_0 @ Qm @ Gs_0, Gs_0 @ (Qm + Qm.T) @ Gs_a, Gs_a @ Qm @ Gs_a)

    right = y_m > 0
    return dict(CL0=CL0, CLa=CLa, CDi_coef=CDi_coef,
                e=CLa ** 2 / (np.pi * p['AR'] * CDi_coef[2]),
                x_ac=x_ac, Cm_ac=Cm_ac,
                y=y_m[right], c=c_m[right],
                cl0=2.0 * Gs_0[right] / c_m[right], cla=2.0 * Gs_a[right] / c_m[right])


def VortexLattice(S, b, lmb, sweep=0.0, dihedral=0.0, twist=0.0, airfoil=None,
                  M=0.0, Re=None, n_span=20, n_chord=6, spacing='cosine'):
    '''Vortex lattice (_vortex_lattice) for a single-trapezoid wing.'''
    return _vortex_lattice(Trapezoid(S, b, lmb, sweep, dihedral, twist), airfoil=airfoil, M=M, Re=Re,
                           n_span=n_span, n_chord=n_chord, spacing=spacing)

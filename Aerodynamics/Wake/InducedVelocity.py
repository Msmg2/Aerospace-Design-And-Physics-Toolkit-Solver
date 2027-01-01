'''
Velocity induced by the tip vortices (Biot-Savart).

BiotSavart    straight vortex segments with a Vatistas n = 2 core
WakeVelocity  the induced velocity of a wake at any points
DiskInflow    the wake induced inflow over the rotor disk, with its ratio to
              momentum theory as a check
_segments     the filaments cut into straight segments

Overview in Aerodynamics.py, section 6.
'''
import numpy as np

from Common.Numerics import _trapz
from Wake.PrescribedWake import Filaments


# ------------------------------------------------------------------------------
# Induced velocity
# ------------------------------------------------------------------------------
def BiotSavart(points, A, B, gamma, core, max_pairs=400000):
    '''
    Velocity induced at points (P, 3) by straight vortex segments from A to B
    ((S, 3) each) with circulation gamma and core radius core (scalars or (S,)):
        v = gamma / (4 pi) (r1 x r2) r0.(r1/|r1| - r2/|r2|) / (|r0|^2 sqrt(rc^4 + h^4))
    r0 = B - A, r1 = P - A, r2 = P - B, h = distance from the segment line.
    With rc = 0 it is the classical segment formula; the core (Vatistas n = 2)
    keeps it finite near the vortex. Any consistent units.
    Returns (P, 3).
    '''
    P = np.asarray(points, dtype=float).reshape(-1, 3)
    A = np.asarray(A, dtype=float).reshape(-1, 3)
    B = np.asarray(B, dtype=float).reshape(-1, 3)
    S = len(A)
    gamma = np.broadcast_to(np.asarray(gamma, dtype=float), (S,))
    rc4 = np.broadcast_to(np.asarray(core, dtype=float) ** 4, (S,))
    r0 = B - A
    L2 = np.maximum(np.sum(r0 ** 2, axis=1), 1e-30)
    out = np.zeros((len(P), 3))
    step = max(1, max_pairs // max(S, 1))
    for i in range(0, len(P), step):
        p = P[i:i + step, None, :]
        r1, r2 = p - A, p - B
        cr = np.cross(r1, r2)
        h2 = np.sum(cr ** 2, axis=2) / L2
        n1 = np.maximum(np.linalg.norm(r1, axis=2), 1e-12)
        n2 = np.maximum(np.linalg.norm(r2, axis=2), 1e-12)
        dot = np.sum(r0 * (r1 / n1[..., None] - r2 / n2[..., None]), axis=2)
        fac = gamma / (4.0 * np.pi) * dot / (L2 * np.maximum(np.sqrt(rc4 + h2 ** 2), 1e-30))
        out[i:i + step] = np.sum(fac[..., None] * cr, axis=1)
    return out


def _segments(F, wake):
    '''Segments (A, B, gamma, core) of the filaments F (N, n_age, 3), young -> old.'''
    rc = 0.5 * (wake['rc'][:-1] + wake['rc'][1:])
    A, B = F[:, :-1].reshape(-1, 3), F[:, 1:].reshape(-1, 3)
    return A, B, wake['Gamma_hat'], np.tile(rc, F.shape[0])


def WakeVelocity(wake, points, psi0=0.0):
    '''Induced velocity / (W R) of the tip vortices at points (P, 3) [R units, hub frame].'''
    return BiotSavart(points, *_segments(Filaments(wake, psi0), wake))


def DiskInflow(wake, x=None, n_psi=36, n_phase=None, verbose=False):
    '''
    Wake induced inflow lam_i = -v_z / (W R) over the disk plane, from the
    Biot-Savart velocity of the tip vortices, averaged over n_phase blade
    positions (default 1 in axial flow, which is axisymmetric, 4 in edgewise
    flight).

    Returns dict: psi [deg] (n_psi,), x (n,), lam_map (n_psi, n), lam_r (azimuth
    mean), lam_min, lam_max (over azimuth), lam_mean (area weighted), lam_mom
    (momentum lam_i), ratio = lam_mean / lam_mom
    '''
    if x is None:
        x = np.linspace(wake['x0'], 0.98, 25)
    x = np.asarray(x, dtype=float)
    psi = np.arange(int(n_psi)) * 2.0 * np.pi / int(n_psi)
    pts = np.stack([np.cos(psi)[:, None] * x, np.sin(psi)[:, None] * x,
                    np.zeros((len(psi), len(x)))], axis=-1).reshape(-1, 3)
    if n_phase is None:
        n_phase = 1 if wake['mu'] == 0.0 else 4
    phases = np.arange(int(n_phase)) * 2.0 * np.pi / wake['N'] / int(n_phase)
    vz = np.mean([WakeVelocity(wake, pts, ph)[:, 2] for ph in phases], axis=0)
    lam_map = -vz.reshape(len(psi), len(x))
    lam_r = lam_map.mean(axis=0)
    lam_mean = 2.0 * _trapz(lam_r * x, x) / (x[-1] ** 2 - x[0] ** 2)
    res = dict(psi=np.degrees(psi), x=x, lam_map=lam_map, lam_r=lam_r,
               lam_min=lam_map.min(axis=0), lam_max=lam_map.max(axis=0),
               lam_mean=lam_mean, lam_mom=wake['lam_i'],
               ratio=lam_mean / wake['lam_i'] if wake['lam_i'] != 0 else np.nan)
    if verbose:
        print('  Biot-Savart inflow on the disk (%g turns of wake): mean lam_i = %.5f   '
              'momentum %.5f   ratio %.2f' % (wake['turns'], lam_mean, wake['lam_i'], res['ratio']))
    return res

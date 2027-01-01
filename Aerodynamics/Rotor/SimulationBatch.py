'''
The simulator mode for many operating points at once, for the forward-flight
stability (Controls/TransitionAnalysis), which needs hundreds of them.

SimulationBatch(th0, mu, lam_fs, ...) -> the hub load coefficients
    The same rotor as Simulation (Simulation.py): the same blade sections, the
    same flapping equation, the same inflow equations, without cyclic pitch.
    Only the way to the periodic solution differs. Simulation marches the
    flapping round the azimuth until it repeats and relaxes the inflow between
    revolutions; here the flapping at n_psi azimuths and the inflow are unknowns
    of one set of equations
        D2 beta + nu^2 beta - gamma / (2 a0 c_75) INT x U^2 c (...) dx = 0
        lam_i - (inflow equation of the model)                         = 0
    (D1, D2: the Fourier differentiation matrices), solved with Newton's method
    for all points together. The two agree within the azimuth step's own error
    (checked in Validation.py).

A point whose iteration does not come close (deep in stall) is solved again with
Simulation, and left nan when that fails too.

Inflow models: BATCH_INFLOW, all of INFLOW_MODELS but Mangler-Squire, which is
for lightly loaded rotors and so not for a rotor near hover.

Overview in Aerodynamics.py, section 5.
'''
import warnings

import numpy as np

from Airfoil.AirfoilModels import Airfoil
from Airfoil.SectionLookup import SectionCoefficients, LiftSlope
from Rotor.BladeElements import _blade, _reynolds
from Rotor.Simulation import Simulation

BATCH_INFLOW = ('uniform', 'drees', 'pitt_peters')
BATCH_KEYS = ('CT', 'CX', 'CY', 'CQ', 'CL', 'CM')
CHUNK = 48                                        # points solved together (their arrays stay in the cache)
FULL_STEPS, NEAR = 12, 3e-3                       # see _solve


def _fourier(K):
    '''first and second derivative matrices of a function given at K (even) equal steps round a circle'''
    j = np.arange(K)
    d = j[:, None] - j[None, :]
    h = 2.0 * np.pi / K
    with np.errstate(divide='ignore', invalid='ignore'):
        D1 = 0.5 * (-1.0) ** d / np.tan(0.5 * d * h)
        D2 = -0.5 * (-1.0) ** d / np.sin(0.5 * d * h) ** 2
    np.fill_diagonal(D1, 0.0)
    np.fill_diagonal(D2, -(K ** 2 + 2.0) / 12.0)
    return D1, D2


def _weights(x):
    '''trapezoidal weights: INT f dx = f @ w'''
    w = np.zeros(x.size)
    d = np.diff(x)
    w[:-1] += 0.5 * d
    w[1:] += 0.5 * d
    return w


def _solve(th0, mu, lam_fs, ctx, start=None):
    '''
    The Newton iterations of one chunk: (coefficients (m, 6), converged (m,)).
    start: (flapping, inflow) of an earlier round. After FULL_STEPS steps the points
    that still move go on by themselves with shorter steps: a section that jumps
    between stalled and not can make the full step swing to and fro. They count as
    converged when the last step is below NEAR (thrust within 1e-3).
    '''
    x, chord, twist, psi = ctx['x'], ctx['chord'], ctx['twist'], ctx['psi']
    K, m, inflow = psi.size, th0.size, ctx['inflow']
    n_in = 3 if inflow == 'pitt_peters' else 1
    spsi, cpsi = np.sin(psi), np.cos(psi)
    mu3, fs3 = mu[:, None, None], lam_fs[:, None, None]
    uT = x[None, None, :] + mu3 * spsi[None, :, None]
    pitch = th0[:, None, None] + twist[None, None, :]
    wx = ctx['w'] * x
    k_load = ctx['N'] * 0.5 * ctx['R'] / ctx['A']

    def loads(beta, dbeta, infl):
        '''Fz, Mz, Fx, Mx: the blade integrals of the lift and in-plane loading, (m, K) each'''
        li = infl[:, 0][:, None, None]
        if inflow == 'uniform':
            lam_i = li
        elif inflow == 'pitt_peters':
            lam_i = li + x[None, None, :] * (infl[:, 1][:, None] * cpsi + infl[:, 2][:, None] * spsi)[:, :, None]
        else:
            chi = np.arctan2(mu, np.abs(lam_fs + infl[:, 0]))
            kx = 4.0 / 3.0 * (1.0 - np.cos(chi) - 1.8 * mu ** 2) / np.sin(chi)
            lam_i = li * (1.0 + x[None, None, :] * (kx[:, None] * cpsi - 2.0 * mu[:, None] * spsi)[:, :, None])
        uP = fs3 + lam_i + x * dbeta[:, :, None] + mu3 * (beta * cpsi)[:, :, None]
        phi = np.arctan2(uP, uT)
        U2 = uT ** 2 + uP ** 2
        Cl, Cd, _ = SectionCoefficients(ctx['airfoil'], pitch - phi, ctx['re1'] * np.sqrt(U2) if ctx['table'] else None)
        U = np.sqrt(U2)
        U = np.where(U > 0, U, 1.0)
        c, s = uT / U, uP / U
        fz, fx = U2 * chord * (Cl * c - Cd * s), U2 * chord * (Cl * s + Cd * c)
        return fz @ ctx['w'], fz @ wx, fx @ ctx['w'], fx @ wx

    def inflow_left(infl, Fz, Mz, beta):
        '''the inflow equations: what is left over, (m, n_in)'''
        CT = k_load * np.mean(Fz * np.cos(beta), axis=1)
        lam = lam_fs + infl[:, 0]
        vT = np.sqrt(mu ** 2 + lam ** 2)
        if inflow != 'pitt_peters':
            return (2.0 * vT * infl[:, 0] - CT)[:, None]
        Cl_a, Cm_a = (-k_load * np.mean(Mz * f, axis=1) for f in (spsi, cpsi))
        vm = np.maximum((mu ** 2 + lam * (lam + infl[:, 0])) / vT, 1e-6)
        chi = np.arctan2(mu, np.abs(lam))
        g = 15.0 * np.pi / 64.0 * np.tan(0.5 * chi)
        # Simulation solves Glauert's equation with the thrust alone, then adds the moment's part
        base = infl[:, 0] - g / vm * Cm_a
        return np.stack([2.0 * np.sqrt(mu ** 2 + (lam_fs + base) ** 2) * base - CT,
                         infl[:, 1] - (g / vT * CT - 4.0 * np.cos(chi) / (vm * (1.0 + np.cos(chi))) * Cm_a),
                         infl[:, 2] + 4.0 / (vm * (1.0 + np.cos(chi))) * Cl_a], axis=1)

    nu2, k_aero, D1, D2 = ctx['nu'] ** 2, ctx['k_aero'], ctx['D1'], ctx['D2']
    stiff = D2 + nu2 * np.eye(K)
    beta = np.zeros((m, K))
    infl = np.zeros((m, n_in))
    infl[:, 0] = 0.05
    if start is not None:
        beta, infl = start[0].copy(), start[1].copy()
    done = np.zeros(m, dtype=bool)
    e_b, e_l = 1e-6, 1e-7
    for it in range(FULL_STEPS if start is None else 30):
        damp = 1.0 if start is None else (0.5 if it < 15 else 0.2)
        dbeta = beta @ D1.T
        Fz, Mz, _, _ = loads(beta, dbeta, infl)
        r_b = beta @ stiff.T - k_aero * Mz
        r_l = inflow_left(infl, Fz, Mz, beta)
        J = np.zeros((m, K + n_in, K + n_in))
        Fb, Mb = loads(beta + e_b, dbeta, infl)[:2]
        Fd, Md = loads(beta, dbeta + e_b, infl)[:2]
        dM_b, dM_d, dF_b, dF_d = ((a - b) / e_b for a, b in ((Mb, Mz), (Md, Mz), (Fb, Fz), (Fd, Fz)))
        J[:, :K, :K] = stiff - k_aero * dM_d[:, :, None] * D1
        J[:, np.arange(K), np.arange(K)] -= k_aero * dM_b
        # d(mean of the loads) / d(beta) at every azimuth, by the chain rule through D1
        cb, sb = np.cos(beta), np.sin(beta)
        dCT = k_load / K * (dF_b * cb - Fz * sb + (dF_d * cb) @ D1)
        if n_in == 1:
            J[:, K, :K] = -dCT
        else:
            dCl, dCm = (-k_load / K * (dM_b * f + (dM_d * f) @ D1) for f in (spsi, cpsi))
            # the inflow equations are linear in CT, Cl, Cm but for the moment's part of the first one
            r0 = r_l
            for j, dC in enumerate((dCT, dCl, dCm)):
                h = 1e-7
                parts = [np.zeros(m)] * 3
                parts[j] = np.full(m, h)
                slope = (_pitt_peters_left(infl, mu, lam_fs, *_means(Fz, Mz, beta, spsi, cpsi, k_load), parts) - r0) / h
                J[:, K:, :K] += slope[:, :, None] * dC[:, None, :]
        for j in range(n_in):
            step = np.zeros(n_in)
            step[j] = e_l
            Fl, Ml = loads(beta, dbeta, infl + step)[:2]
            J[:, :K, K + j] = -k_aero * (Ml - Mz) / e_l
            J[:, K:, K + j] = (inflow_left(infl + step, Fl, Ml, beta) - r_l) / e_l
        r = np.concatenate([r_b, r_l], axis=1)
        try:
            dz = np.linalg.solve(J, -r[:, :, None])[:, :, 0]
        except np.linalg.LinAlgError:
            break
        size = np.max(np.abs(dz), axis=1)
        limit = np.minimum(1.0, 0.15 / np.maximum(size, 1e-12))[:, None]
        dz = np.where(np.isfinite(dz), dz, 0.0) * np.where(np.isfinite(limit), limit, 0.0) * damp
        beta += dz[:, :K]
        infl += dz[:, K:]
        done = size < (1e-8 if start is None else 1e-6)
        if np.all(done):
            break
    more = None
    if start is not None:
        done = size < NEAR
    elif not np.all(done):
        more = ~done
        rest = _solve(th0[more], mu[more], lam_fs[more], ctx, (beta[more], infl[more]))
    Fz, Mz, Fx, Qx = loads(beta, beta @ D1.T, infl)
    sb, cb = np.sin(beta), np.cos(beta)
    hub = ctx['hub']
    out = np.stack([k_load * np.mean(Fz * cb, axis=1),
                    k_load * np.mean(-Fz * sb * cpsi + Fx * spsi, axis=1),
                    k_load * np.mean(-Fz * sb * spsi - Fx * cpsi, axis=1),
                    k_load * np.mean(Qx, axis=1),
                    -hub * np.mean(beta * spsi, axis=1), -hub * np.mean(beta * cpsi, axis=1)], axis=1)
    if more is not None:
        out[more], done[more] = rest
    return out, done & np.all(np.isfinite(out), axis=1)


def _means(Fz, Mz, beta, spsi, cpsi, k_load):
    '''CT and the aerodynamic roll and pitch moment coefficients of the disk'''
    return (k_load * np.mean(Fz * np.cos(beta), axis=1), -k_load * np.mean(Mz * spsi, axis=1),
            -k_load * np.mean(Mz * cpsi, axis=1))


def _pitt_peters_left(infl, mu, lam_fs, CT, Cl_a, Cm_a, add):
    '''the Pitt-Peters equations of _solve with add on top of CT, Cl and Cm'''
    CT, Cl_a, Cm_a = CT + add[0], Cl_a + add[1], Cm_a + add[2]
    lam = lam_fs + infl[:, 0]
    vT = np.sqrt(mu ** 2 + lam ** 2)
    vm = np.maximum((mu ** 2 + lam * (lam + infl[:, 0])) / vT, 1e-6)
    chi = np.arctan2(mu, np.abs(lam))
    g = 15.0 * np.pi / 64.0 * np.tan(0.5 * chi)
    base = infl[:, 0] - g / vm * Cm_a
    return np.stack([2.0 * np.sqrt(mu ** 2 + (lam_fs + base) ** 2) * base - CT,
                     infl[:, 1] - (g / vT * CT - 4.0 * np.cos(chi) / (vm * (1.0 + np.cos(chi))) * Cm_a),
                     infl[:, 2] + 4.0 / (vm * (1.0 + np.cos(chi))) * Cl_a], axis=1)


def SimulationBatch(th0, mu, lam_fs, n, N, airfoil, c, twist, tap, R, rcut, inflow='drees', gamma=8.0, nu_beta=1.0,
                    n_psi=24, W=100.0, rho=1.225, mu_air=None, a_sound=340.3, march=True):
    '''
    Mean hub load coefficients of a rotor in edgewise flight at many operating
    points (see the module notes).

    th0        : collective at the root cutout [deg] of every point
    mu, lam_fs : in-plane and axial (positive down through the disk: a climb)
                 flow speed / (W R) of every point; mu must be above 0
    n ... rcut : the blade, as for Simulation
    W, rho, mu_air, a_sound : rotor speed and air; they matter only for the
                 Reynolds number of a tabulated airfoil
    march      : False leaves the points that do not converge nan at once

    Returns dict(CT, CX, CY, CQ, CL, CM: arrays as Simulation's results, nan
    where there is no periodic solution; marched: how many points needed
    Simulation).
    '''
    if inflow not in BATCH_INFLOW:
        raise ValueError('SimulationBatch: inflow must be one of %s' % ', '.join(BATCH_INFLOW))
    if gamma <= 0 or nu_beta <= 0:
        raise ValueError('SimulationBatch: gamma and nu_beta must be positive')
    if int(n_psi) < 12 or int(n_psi) % 2:
        raise ValueError('SimulationBatch: n_psi must be even and >= 12')
    if airfoil is None:
        airfoil = Airfoil()
    th0, mu, lam_fs = (np.array(v, dtype=float).ravel() for v in np.broadcast_arrays(th0, mu, lam_fs))
    if np.any(mu <= 0):
        raise ValueError('SimulationBatch: mu must be positive')
    b = _blade(n, N, c, tap, twist, R, rcut)
    c_75 = float(np.interp(0.75 * R, b['r'], b['chord']))
    re1, table = _reynolds(airfoil, rho, W * R, b['chord'], mu_air)
    a0 = LiftSlope(airfoil, 0.75 * float(np.interp(0.75 * R, b['r'], re1)))
    A = np.pi * R ** 2
    D1, D2 = _fourier(int(n_psi))
    ctx = dict(x=b['x'], chord=b['chord'], twist=b['twist'], w=_weights(b['x']), psi=np.arange(int(n_psi)) * 2.0 * np.pi / int(n_psi),
               N=int(N), R=float(R), A=A, inflow=inflow, airfoil=airfoil, re1=re1, table=table, nu=float(nu_beta),
               k_aero=gamma / (2.0 * a0 * c_75), D1=D1, D2=D2,
               hub=int(N) * a0 * c_75 * R / (gamma * A) * (nu_beta ** 2 - 1.0))
    out = np.full((th0.size, len(BATCH_KEYS)), np.nan)
    good = np.zeros(th0.size, dtype=bool)
    with np.errstate(all='ignore'):
        for i in range(0, th0.size, CHUNK):
            s = slice(i, i + CHUNK)
            out[s], good[s] = _solve(np.deg2rad(th0[s]), mu[s], lam_fs[s], ctx)
    out[~good] = np.nan
    for i in np.nonzero(~good)[0] if march else ():
        U, Vz = mu[i] * W * R, lam_fs[i] * W * R
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                s = Simulation(W, (th0[i], 0.0, 0.0), n, N, airfoil, c, twist, tap, R, rcut, V=float(np.hypot(U, Vz)),
                               alpha_s=-float(np.degrees(np.arctan2(Vz, U))), rho=rho, a_sound=a_sound, inflow=inflow,
                               gamma=gamma, nu_beta=nu_beta, n_psi=max(int(n_psi), 24), max_rev=80, mu_air=mu_air)
            out[i] = [s[k] for k in BATCH_KEYS]
        except RuntimeError:
            out[i] = np.nan
    return dict(zip(BATCH_KEYS, out.T), marched=int(np.sum(~good)) if march else 0)

'''
Simulator mode: a rotor in edgewise forward flight with cyclic pitch. Blade
flapping is marched in azimuth (RK4) until periodic, the inflow is updated
every revolution (INFLOW_MODELS, InflowModels.py), and the mean hub forces
and moments are returned.

Overview in Aerodynamics.py, section 5.
'''
import warnings
import numpy as np

from MomentumCode import ForwardInflow
from Common.Numerics import _trapz
from Airfoil.AirfoilModels import Airfoil
from Airfoil.SectionLookup import SectionCoefficients, LiftSlope, ExtensionNote
from Rotor.BladeElements import _check_speed, _blade, _reynolds
from Rotor.InflowModels import (INFLOW_MODELS, ManglerSquire, ManglerSquireShape, ManglerSquireLoadType,
                                PittPeters)


# ------------------------------------------------------------------------------
# Simulator mode (edgewise forward flight)     (WHAT IS THE SOURCE OF THIS)
# ------------------------------------------------------------------------------
def Simulation(W, th, n, N, airfoil, c, twist, tap, R, rcut, V, alpha_s=0.0,
               rho=1.225, a_sound=340.3, inflow='drees', gamma=8.0, nu_beta=1.0,
               n_psi=72, tol=1e-6, max_rev=300, verbose=False, mu_air=None):
    '''
    Simulator mode: rotor in edgewise forward flight with cyclic pitch.

    The blade flapping equation (rigid blade, flap hinge at the shaft, flap
    spring through nu_beta)
        beta'' + nu_beta^2 beta = gamma / (2 a0 c_75) INT x U^2 c (Cl cos phi - Cd sin phi) dx
    is marched in azimuth (RK4) until the motion repeats every revolution,
    while the inflow is updated from the rotor thrust each revolution. Mean
    hub loads are the average over one revolution times N.

    Parameters (besides the blade geometry, see the module notes)
    ----------
    th       : (theta0, theta1s, theta1c) [deg]
    V        : flight speed [m/s];  alpha_s: shaft angle of attack [deg],
               positive tilted aft (nose up); -90 is axial flow (propeller /
               climbing rotor), 0 is a shaft perpendicular to the flight path
    inflow   : 'uniform' (Glauert), 'drees' (linear: more inflow at the back
               of the disk, less on the advancing side), 'pitt_peters'
               (linear; the gradients follow from the thrust and from the
               aerodynamic hub moments, see PittPeters) or 'mangler_squire'
               (the full disk distribution of a lightly loaded rotor, see
               ManglerSquire, for a blend of their load types I and III
               fitted to the blade's own radial loading every revolution,
               see ManglerSquireLoadType). All four keep Glauert's mean
               induced inflow. The wake skew angle is atan(mu / |lam|), 0 to
               90 deg, also when the air flows up through the disk.
    gamma    : Lock number (blade aero / inertia forces, ~ 5 to 10)
    nu_beta  : flap frequency / rotor speed (1 = articulated; > 1 hingeless,
               which gives hub moments)
    n_psi    : azimuth steps per revolution

    Model assumptions
    -----------------
    * steady flight, identical blades, quasi-steady aerodynamics, no radial
      flow effects, no compressibility; reverse flow handled by the airfoil
      model (flat plate beyond 45 deg)
    * blade flap inertia from the Lock number: I_b = rho a0 c_75 R^4 / gamma

    Returns
    -------
    dict with coefficients CT, CX (H force, aft), CY (side), CQ, CP, CL (roll),
    CM (pitch); forces T, H, Y [N], Q [N m], P [W], roll, pitch [N m];
    inflow mu, lam (mean total), lam_i (mean induced), chi [deg] (wake skew
    angle), kx, ky (fore-aft and lateral gradient of the induced inflow per
    unit of lam_i; nan for Mangler-Squire, which is not linear), lam_i_map
    (n_psi x n, induced inflow over the disk), kappa (induced power over the
    disk / the momentum ideal T v_i; 1 for uniform inflow, and a value
    below 1 is not physical), type_I (Mangler-Squire: the share of load
    type I fitted to the blade; nan otherwise); flapping beta0, beta1c,
    beta1s [deg] and beta(psi); maps psi [deg], x, alpha_map [deg]
    (n_psi x n); I_b, I_rotor [kg m^2]; M_tip, M_adv
    '''
    if inflow not in INFLOW_MODELS:
        raise ValueError('Simulation: inflow must be one of %s' % sorted(INFLOW_MODELS))
    if gamma <= 0 or nu_beta <= 0:
        raise ValueError('Simulation: gamma and nu_beta must be positive')
    if int(n_psi) < 12:
        raise ValueError('Simulation: n_psi must be >= 12')
    if airfoil is None:
        airfoil = Airfoil()
    _check_speed(W, 'Simulation')
    b = _blade(n, N, c, tap, twist, R, rcut)
    x, chord = b['x'], b['chord']
    WR = W * R
    A = np.pi * R ** 2
    th0, th1s, th1c = np.deg2rad(np.asarray(th, dtype=float))
    pitch_r = th0 + b['twist']
    a_s = np.deg2rad(alpha_s)
    mu = V * np.cos(a_s) / WR
    lam_fs = -V * np.sin(a_s) / WR                # freestream through the disk
    c_75 = np.interp(0.75 * R, b['r'], chord)
    re1, tabulated = _reynolds(airfoil, rho, WR, chord, mu_air)
    a0 = LiftSlope(airfoil, 0.75 * float(np.interp(0.75 * R, b['r'], re1)))   # at 0.75 R, hover
    I_b = rho * a0 * c_75 * R ** 4 / gamma
    K_flap = I_b * W ** 2 * (nu_beta ** 2 - 1.0)
    k_aero = gamma / (2.0 * a0 * c_75)
    n_psi = int(n_psi)
    dpsi = 2.0 * np.pi / n_psi

    def induced(psi, lam_i, kx, ky):
        # induced inflow over the disk. kx, ky: gradients per unit lam_i
        # (uniform, Drees), the gradients vc, vs themselves (Pitt-Peters) or,
        # in kx, the Fourier coefficients of Mangler-Squire
        if inflow == 'mangler_squire':
            return lam_i * ManglerSquireShape(kx, psi)
        if inflow == 'pitt_peters':
            return lam_i + x * (kx * np.cos(psi) + ky * np.sin(psi))
        return lam_i * (1.0 + kx * x * np.cos(psi) + ky * x * np.sin(psi))

    def sections(psi, beta, dbeta, lam_i, kx, ky):
        # broadcasts: psi, beta, dbeta scalars or (m, 1) columns; x is (n,)
        uT = x + mu * np.sin(psi)
        lam = lam_fs + induced(psi, lam_i, kx, ky)
        uP = lam + x * dbeta + mu * beta * np.cos(psi)
        phi = np.arctan2(uP, uT)
        alpha = pitch_r + th1s * np.sin(psi) + th1c * np.cos(psi) - phi
        U2 = uT ** 2 + uP ** 2
        Cl, Cd, _ = SectionCoefficients(airfoil, alpha, re1 * np.sqrt(U2) if tabulated else None)
        fz = U2 * chord * (Cl * np.cos(phi) - Cd * np.sin(phi))   # x rho (W R)^2 / 2
        fx = U2 * chord * (Cl * np.sin(phi) + Cd * np.cos(phi))
        return alpha, fz, fx, U2

    def rhs(psi, y, infl):
        fz = sections(psi, y[0], y[1], *infl)[1]
        return np.array([y[1], -nu_beta ** 2 * y[0] + k_aero * _trapz(x * fz, x)])

    def skew(lam_i):
        if inflow == 'pitt_peters':
            return grad[0], grad[1]
        # wake skew angle, 0 to 90 deg: |lam|, so that it stays in range when
        # the air flows up through the disk (as in PittPeters)
        chi = np.arctan2(mu, abs(lam_fs + lam_i))
        if inflow == 'mangler_squire':
            return ManglerSquire(x, chi, type_I=type_I), 0.0
        if inflow == 'uniform' or mu == 0.0:
            return 0.0, 0.0
        return 4.0 / 3.0 * (1.0 - np.cos(chi) - 1.8 * mu ** 2) / np.sin(chi), -2.0 * mu

    psi_k = np.arange(n_psi) * dpsi
    y = np.array([0.0, 0.0])
    lam_i = ForwardInflow(0.005, mu, lam_fs) - lam_fs
    grad = np.array(PittPeters(0.005, 0.0, 0.0, mu, lam_fs, lam_i)[:0:-1]) \
        if inflow == 'pitt_peters' else np.zeros(2)          # (vc, vs) of Pitt-Peters
    type_I = 0.0                                  # Mangler-Squire: share of load type I
    for rev in range(int(max_rev)):
        infl = (lam_i,) + skew(lam_i)
        type_used = type_I
        y_start = y.copy()
        states = np.empty((n_psi, 2))
        for k in range(n_psi):
            states[k] = y
            p = psi_k[k]
            k1 = rhs(p, y, infl)
            k2 = rhs(p + 0.5 * dpsi, y + 0.5 * dpsi * k1, infl)
            k3 = rhs(p + 0.5 * dpsi, y + 0.5 * dpsi * k2, infl)
            k4 = rhs(p + dpsi, y + dpsi * k3, infl)
            y = y + dpsi / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

        # mean thrust of this revolution -> new inflow (relaxed)
        alpha, fz, fx, U2 = sections(psi_k[:, None], states[:, :1], states[:, 1:], *infl)
        Fz = _trapz(fz, x, axis=1)
        CT = N * np.mean(Fz * np.cos(states[:, 0])) * 0.5 * R / A
        if inflow == 'pitt_peters':
            # aerodynamic hub moments of the lift over the disk (roll positive
            # advancing side down, pitch positive nose up)
            Mz = _trapz(fz * x, x, axis=1)
            Cl_a = -N * np.mean(Mz * np.sin(psi_k)) * 0.5 * R / A
            Cm_a = -N * np.mean(Mz * np.cos(psi_k)) * 0.5 * R / A
            lam_new, vs, vc = PittPeters(CT, Cl_a, Cm_a, mu, lam_fs, lam_i)
            change = max(np.max(np.abs(y - y_start)), abs(lam_new - lam_i),
                         abs(vc - grad[0]), abs(vs - grad[1]))
            grad += 0.5 * (np.array([vc, vs]) - grad)
        else:
            lam_new = ForwardInflow(CT, mu, lam_fs) - lam_fs
            change = max(np.max(np.abs(y - y_start)), abs(lam_new - lam_i))
        if inflow == 'mangler_squire':
            # the load type that matches the blade's loading of this revolution
            type_new = ManglerSquireLoadType(x, np.mean(fz * np.cos(states[:, :1]), axis=0))
            change = max(change, abs(type_new - type_I))
            type_I += 0.5 * (type_new - type_I)
        lam_i += 0.5 * (lam_new - lam_i)
        if change < tol:
            break
    else:
        raise RuntimeError('Simulation: no periodic solution after %d revolutions' % max_rev)

    # mean hub loads over the last revolution (shaft frame, see module notes)
    q_tip = 0.5 * rho * WR ** 2
    beta, cpsi, spsi = states[:, 0], np.cos(psi_k), np.sin(psi_k)
    Fz = q_tip * R * _trapz(fz, x, axis=1)        # per blade, per azimuth
    Fx = q_tip * R * _trapz(fx, x, axis=1)
    Qb = q_tip * R ** 2 * _trapz(fx * x, x, axis=1)
    T = N * np.mean(Fz * np.cos(beta))
    H = N * np.mean(-Fz * np.sin(beta) * cpsi + Fx * spsi)
    Y = N * np.mean(-Fz * np.sin(beta) * spsi - Fx * cpsi)
    Q = N * np.mean(Qb)
    Mx = N * np.mean(K_flap * beta * spsi)
    My = N * np.mean(-K_flap * beta * cpsi)
    roll, pitch = -Mx, My
    f_ref, m_ref = rho * A * WR ** 2, rho * A * WR ** 2 * R

    # the induced inflow the loads were computed with
    lam_used = infl[0]
    lam_i_map = induced(psi_k[:, None], *infl) * np.ones((n_psi, x.size))
    # induced power over the disk against the momentum ideal T v_i (kappa)
    load = fz * np.cos(states[:, :1])
    T_nd = np.mean(_trapz(load, x, axis=1))
    kappa = (float(np.mean(_trapz(lam_i_map * load, x, axis=1)) / (lam_used * T_nd))
             if (T_nd > 0.0 and lam_used > 0.0) else np.nan)
    ExtensionNote(airfoil, alpha, re1 * np.sqrt(U2) if tabulated else None, 'Simulation: ')
    if inflow == 'mangler_squire':
        kx = ky = np.nan
        stream = np.hypot(mu, lam_fs)
        if lam_used > 0.5 * stream:
            warnings.warn('Simulation: Mangler-Squire inflow assumes a lightly loaded rotor '
                          '(induced velocity small against the flight speed); here %s'
                          % ('there is no flight speed (hover)' if stream < 1e-9 else
                             'the induced inflow is %.0f %% of the stream (mu = %.3f)'
                             % (100.0 * lam_used / stream, mu)))
        if kappa < 0.99:
            warnings.warn('Simulation: with the Mangler-Squire inflow the induced power is %.1f %% '
                          'of the momentum ideal T v_i, which is not physically possible: even with '
                          'the load type fitted to the blade (type I share %.2f) the inflow shape '
                          'does not match the blade loading (the simulator has no tip loss). '
                          'Compare with the uniform or Pitt-Peters inflow.' % (100.0 * kappa, type_used))
    elif inflow == 'pitt_peters':
        kx, ky = (infl[1] / lam_used, infl[2] / lam_used) if abs(lam_used) > 1e-12 else (0.0, 0.0)
    else:
        kx, ky = infl[1], infl[2]

    res = dict(method='simulation', inflow=inflow, th=tuple(np.degrees([th0, th1s, th1c])),
               V=V, alpha_s=alpha_s, W=W, rpm=W * 60.0 / (2.0 * np.pi), R=R, N=int(N),
               mu=mu, lam_fs=lam_fs, lam_i=lam_i, lam=lam_fs + lam_i,
               chi=float(np.degrees(np.arctan2(mu, abs(lam_fs + lam_used)))),
               kx=float(kx), ky=float(ky), lam_i_map=lam_i_map, kappa=kappa,
               type_I=float(type_used) if inflow == 'mangler_squire' else np.nan,
               CT=T / f_ref, CX=H / f_ref, CY=Y / f_ref, CQ=Q / m_ref, CP=Q / m_ref,
               CL=roll / m_ref, CM=pitch / m_ref,
               T=T, H=H, Y=Y, Q=Q, P=Q * W, roll=roll, pitch=pitch,
               beta0=np.degrees(np.mean(beta)),
               beta1c=np.degrees(2.0 * np.mean(beta * cpsi)),
               beta1s=np.degrees(2.0 * np.mean(beta * spsi)),
               psi=np.degrees(psi_k), beta=np.degrees(beta), x=x, r=b['r'],
               alpha_map=np.degrees(alpha), sigma=b['sigma'], CT_sigma=T / f_ref / b['sigma'],
               I_b=I_b, I_rotor=int(N) * I_b, revolutions=rev + 1,
               M_tip=WR / a_sound, M_adv=(WR + V * np.cos(a_s)) / a_sound)

    if verbose:
        print('Rotor simulator mode, %s inflow (edgewise flight)' % INFLOW_MODELS[inflow])
        print('  V = %.2f m/s   alpha_s = %.2f deg   mu = %.4f   rpm = %.0f   M_adv = %.3f'
              % (V, alpha_s, mu, res['rpm'], res['M_adv']))
        print('  theta0 = %.3f   theta1s = %.3f   theta1c = %.3f deg   gamma = %.2f   nu_beta = %.3f'
              % (res['th'] + (gamma, nu_beta)))
        print('  lam = %.5f (freestream %.5f, induced %.5f)   revolutions to converge = %d'
              % (res['lam'], lam_fs, lam_i, res['revolutions']))
        print('  induced power / momentum ideal T v_i: kappa = %.3f' % kappa)
        if inflow == 'mangler_squire':
            print('  induced inflow over the disk: %.5f to %.5f (wake skew angle %.1f deg; load type I '
                  'share %.2f, fitted to the blade loading)'
                  % (lam_i_map.min(), lam_i_map.max(), res['chi'], res['type_I']))
        elif inflow != 'uniform':
            print('  inflow gradients: fore-aft kx = %.4f, lateral ky = %.4f (per unit of the '
                  'induced inflow; wake skew angle %.1f deg)' % (kx, ky, res['chi']))
        print('  beta0 = %.3f   beta1c = %.3f   beta1s = %.3f deg'
              % (res['beta0'], res['beta1c'], res['beta1s']))
        print('  CT = %.6f   CX = %.7f   CY = %.7f   CQ = %.7f   CL = %.7f   CM = %.7f'
              % (res['CT'], res['CX'], res['CY'], res['CQ'], res['CL'], res['CM']))
        print('  T = %.3f N   H = %.3f N   Y = %.3f N   Q = %.4f N m   P = %.2f W'
              % (T, H, Y, Q, res['P']))
        print('  roll = %.4f N m   pitch = %.4f N m' % (roll, pitch))
    return res

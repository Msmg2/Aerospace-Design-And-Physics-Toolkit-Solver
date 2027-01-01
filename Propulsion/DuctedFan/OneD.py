'''
The electric ducted fan at one operating point, in one dimension (moved here
unchanged from EDF.py on 2026-12-28; the guide, symbols and equations are in
EDF.py).

    radii          tip and rms radius of the annulus
    BasicEDF       the fan given (areas, K, rpm, phi, psi): thrust, jet speed,
                   powers, efficiencies, the force on the duct, the triangles
    ReverseDesign  the requirement given (T, Ps and FM_e, FM_o or eta_f): the fan
'''
import warnings

import numpy as np


def radii(A, h):
    '''(tip radius, rms radius) [m] of an annulus of area A [m^2] and hub-to-tip ratio h'''
    if not 0.0 <= h < 1.0:
        raise ValueError(f'hub-to-tip ratio h = {h} must lie in [0, 1)')
    R_tip = np.sqrt(A / (np.pi * (1.0 - h ** 2)))
    return R_tip, R_tip * np.sqrt(0.5 * (1.0 + h ** 2))


# ------------ SIMPLE EDFS -------------

def BasicEDF(K, A, Ae, Rpm, V, h, Phi, Psi, rho):
    '''
    The EDF at one operating point, from the fan and its flow and loading
    coefficients at the rms radius.

        K       duct loss coefficient [-]           A, Ae   annulus and exit areas [m^2]
        Rpm     rotor speed [rpm]                   V       flight speed [m/s], 0 at rest
        h       hub-to-tip radius ratio [-]         Phi     flow coefficient Vx / U [-]
        Psi     loading coefficient Cw2 / U [-]     rho     air density [kg/m^3]

    Returns a dict (N, m/s, W, m, kg/s; angles in degrees from the axial direction):
        eps, kappa       Ae / A and 1 + K eps^2
        R_tip, r_m, U    tip and rms radius, blade speed at r_m
        Vx, Ve, mdot     axial speed at the rotor, jet speed, mass flow
        j                V / U
        T                thrust
        T_rotor          force on rotor and stator, A dp0
        T_duct           force on lip, duct and hub, T - T_rotor (the lip thrust:
                         at rest nearly all of it acts on the lip)
        delta            T_duct / T
        Ps               shaft power, mdot psi U^2
        P_air            power given to the air, 1/2 mdot (kappa Ve^2 - V^2)
        eta_f            P_air / Ps
        eta              T V / Ps (0 at rest)
        FMe, FMo         figures of merit on the exit area and against an open rotor
                         of area A; defined at rest only, NaN when V is not 0
        Cw2              swirl speed behind the rotor
        b1, b2, a2       relative flow angle ahead of and behind the rotor, and the
                         absolute flow angle behind it
        A, Ae, phi, psi  the inputs again

    Raises ValueError for areas, rpm, phi or psi that are not positive, or K < 0.
    Warns when eta_f is not between 0 and 1: no real fan has this phi and psi.
    '''
    if A <= 0.0 or Ae <= 0.0:
        raise ValueError(f'areas A = {A} and Ae = {Ae} must be positive')
    if Rpm <= 0.0 or Phi <= 0.0 or Psi <= 0.0:
        raise ValueError(f'Rpm = {Rpm}, Phi = {Phi} and Psi = {Psi} must be positive')
    if K < 0.0:
        raise ValueError(f'duct loss K = {K} must not be negative')

    eps = Ae / A
    kappa = 1.0 + K * eps ** 2
    R_tip, r_m = radii(A, h)
    U = Rpm * np.pi / 30.0 * r_m

    # flow: continuity and momentum
    Vx = Phi * U
    Ve = Vx / eps
    mdot = rho * A * Vx
    T = mdot * (Ve - V)

    # where the thrust acts
    T_rotor = 0.5 * rho * A * (kappa * Ve ** 2 - V ** 2)
    T_duct = T - T_rotor
    delta = T_duct / T if T != 0.0 else np.nan

    # work: Euler, then energy
    Ps = mdot * Psi * U ** 2
    P_air = 0.5 * mdot * (kappa * Ve ** 2 - V ** 2)
    eta_f = P_air / Ps
    if not 0.0 < eta_f <= 1.0:
        warnings.warn(f'BasicEDF: phi = {Phi:.4g} and psi = {Psi:.4g} give eta_f = {eta_f:.4g}, '
                      'outside (0, 1]: the blades do not supply the power the duct needs')
    eta = T * V / Ps

    # figures of merit, at rest only
    if V == 0.0:
        FMe = T ** 1.5 / (2.0 * np.sqrt(rho * Ae)) / Ps
        FMo = np.sqrt(2.0 * eps) * FMe
    else:
        FMe = FMo = np.nan

    # velocity triangles at r_m
    Cw2 = Psi * U
    b1 = np.degrees(np.arctan2(U, Vx))
    b2 = np.degrees(np.arctan2(U - Cw2, Vx))
    a2 = np.degrees(np.arctan2(Cw2, Vx))

    return dict(eps=eps, kappa=kappa, R_tip=R_tip, r_m=r_m, U=U, Vx=Vx, Ve=Ve, mdot=mdot, j=V / U,
                T=T, T_rotor=T_rotor, T_duct=T_duct, delta=delta, Ps=Ps, P_air=P_air, eta_f=eta_f,
                eta=eta, FMe=FMe, FMo=FMo, Cw2=Cw2, b1=b1, b2=b2, a2=a2, A=A, Ae=Ae, phi=Phi, psi=Psi)


def ReverseDesign(T, Ps, K, eps, h, Rpm, rho, V=0.0, FMe=None, FMo=None, eta_f=None):
    '''
    The EDF that gives the thrust T [N] for the shaft power Ps [W]: BasicEDF run
    backwards. Give exactly one of
        FMe     figure of merit on the exit area        (at rest only, V = 0)
        FMo     figure of merit against an open rotor   (at rest only)
        eta_f   efficiency of rotor and stator          (any flight speed)
    At rest they are tied by FMe = eta_f / kappa = FMo / sqrt(2 eps).
    The rest fixes the shape and speed of the fan: duct loss K, eps = Ae / A,
    hub-to-tip ratio h, rotor speed Rpm [rpm], air density rho, flight speed V [m/s].

    Steps
    1. eta_f = kappa FMe, with FMe = FMo / sqrt(2 eps) when FMo is given.
    2. Jet speed. The energy equation over the momentum equation has no area left:
           c = eta_f Ps / T = (kappa Ve^2 - V^2) / (2 (Ve - V)),
       so kappa Ve^2 - 2 c Ve + V (2 c - V) = 0 and
           Ve = (c + sqrt(c^2 - kappa V (2 c - V))) / kappa,
       which is 2 c / kappa at rest. When kappa > 1 the other root is a fan as
       well: a much larger duct with Ve close to V, whose loss in the duct eats
       the difference. It is not returned.
    3. Areas: Ae = T / (rho Ve (Ve - V)), A = Ae / eps.
    4. Blades: r_m from A and h, U = Omega r_m, phi = eps Ve / U, psi = Ps / (mdot U^2).
    5. BasicEDF with these values gives every other output, and T, Ps and eta_f again.

    No fan can do it when T V / (eta_f Ps) exceeds 1 / (kappa r*), with
    r* = 1 + sqrt(1 - 1 / kappa): the best jet speed ratio Ve / V (course part 2).
    This is c < V (kappa + sqrt(kappa (kappa - 1))); it raises ValueError.
    Returns the dict of BasicEDF.
    '''
    given = [x is not None for x in (FMe, FMo, eta_f)]
    if sum(given) != 1:
        raise ValueError('give exactly one of FMe, FMo and eta_f')
    if T <= 0.0 or Ps <= 0.0:
        raise ValueError(f'thrust T = {T} and shaft power Ps = {Ps} must be positive')
    if eps <= 0.0 or K < 0.0 or V < 0.0:
        raise ValueError(f'eps = {eps} must be positive, K = {K} and V = {V} not negative')
    kappa = 1.0 + K * eps ** 2

    # 1. efficiency of the rotor
    if eta_f is None:
        if V != 0.0:
            raise ValueError('a figure of merit is defined at rest only: give eta_f in flight')
        if FMe is None:
            FMe = FMo / np.sqrt(2.0 * eps)
        eta_f = kappa * FMe
    if not 0.0 < eta_f <= 1.0:
        raise ValueError(f'eta_f = {eta_f:.4g} (= kappa FMe at rest) must lie in (0, 1]')

    # 2. jet speed
    c = eta_f * Ps / T
    c_min = V * (kappa + np.sqrt(kappa * (kappa - 1.0)))
    if c < c_min * (1.0 - 1e-12):
        r_best = 1.0 + np.sqrt(1.0 - 1.0 / kappa)
        raise ValueError(f'T V / (eta_f Ps) = {V / c:.4g} exceeds 1 / (kappa r*) = {1.0 / (kappa * r_best):.4g}: '
                         'no duct gives this thrust for this power')
    Ve = (c + np.sqrt(max(c * c - kappa * V * (2.0 * c - V), 0.0))) / kappa
    if Ve <= V:
        raise ValueError(f'the jet is not faster than the flight (Ve = {Ve:.4g} m/s): no thrust')

    # 3. areas
    Ae = T / (rho * Ve * (Ve - V))
    A = Ae / eps

    # 4. blades
    R_tip, r_m = radii(A, h)
    U = Rpm * np.pi / 30.0 * r_m
    Vx = eps * Ve
    mdot = rho * A * Vx
    phi, psi = Vx / U, Ps / (mdot * U ** 2)

    # 5. everything else
    return BasicEDF(K, A, Ae, Rpm, V, h, phi, psi, rho)

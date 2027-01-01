'''
Zero-lift (parasite) drag by Raymer's component build-up.

ParasiteDrag  wing-like body: CD0 = Cf FF Q Swet / S (skin friction, form
              factor, interference factor, wetted area)
BodyDrag      body of revolution (fuselage, pod, boom): drag area f = D / q

SurfaceAero (WingAero.py) uses ParasiteDrag for a wing with a simple airfoil;
a wing with a tabulated airfoil takes its profile drag from the polars instead.
Overview in Aerodynamics.py, section 4.
'''
import numpy as np

from Common.Atmosphere import ISA


# ------------------------------------------------------------------------------
# Planform and parasite drag
# ------------------------------------------------------------------------------
def ParasiteDrag(S, MAC, tc, x_tc, Re, M=0.0, sweep_m=0.0, Q=1.0, k_lam=0.0, Swet=None):
    '''
    Parasite (zero-lift) drag coefficient of a wing-like body, based on S.
    Raymer component build-up:  CD0 = Cf * FF * Q * Swet / S

    Parameters
    ----------
    S, MAC  : reference area [m^2] and mean aerodynamic chord [m]
    tc      : thickness / chord;  x_tc: position of max thickness / chord
    Re      : Reynolds number based on MAC
    M       : Mach number
    sweep_m : sweep of the max thickness line [deg]
    Q       : interference factor (1 = isolated wing)
    k_lam   : laminar fraction of the wetted area (0 = fully turbulent)
    Swet    : wetted area [m^2]; default S * (1.977 + 0.52 t/c) (Raymer)

    Model assumptions
    -----------------
    * Cf = k_lam * 1.328/sqrt(Re) + (1 - k_lam) * 0.455 / (log10(Re)^2.58
      (1 + 0.144 M^2)^0.65)
    * FF = (1 + 0.6/x_tc * t/c + 100 (t/c)^4) * cos(sweep_m)^0.28. Raymer's
      extra 1.34 M^0.18 factor is left out (it goes to zero at low Mach)
    * the whole wing is exposed (no fuselage yet)
    '''
    if Re <= 1.0:
        raise ValueError('ParasiteDrag: Reynolds number too small')
    if not (0.0 <= k_lam <= 1.0):
        raise ValueError('ParasiteDrag: k_lam must be in [0, 1]')
    Cf_turb = 0.455 / (np.log10(Re) ** 2.58 * (1.0 + 0.144 * M ** 2) ** 0.65)
    Cf_lam = 1.328 / np.sqrt(Re)
    Cf = k_lam * Cf_lam + (1.0 - k_lam) * Cf_turb
    FF = (1.0 + 0.6 / x_tc * tc + 100.0 * tc ** 4) * np.cos(np.deg2rad(sweep_m)) ** 0.28
    if Swet is None:
        Swet = S * (1.977 + 0.52 * tc)
    return Cf * FF * Q * Swet / S


def BodyDrag(L, D, Swet, V, h=0.0, Q=1.0):
    '''
    Zero-lift drag area f = D / q [m^2] of a body of revolution (fuselage,
    pod, boom), Raymer component build-up:  f = Cf * FF * Q * Swet
        Cf : turbulent flat plate at the Reynolds number of the length L
        FF = 1 + 60 / fr^3 + fr / 400,  fr = L / D (fineness ratio)
    L, D : length and maximum diameter [m];  Swet: wetted area [m^2]
    V, h : flight speed [m/s] and altitude [m];  Q: interference factor
    '''
    if V <= 0 or L <= 0 or D <= 0:
        raise ValueError('BodyDrag: V, L and D must be positive')
    _, _, rho, mu, a_sound = ISA(h)
    Re = rho * V * L / mu
    Cf = 0.455 / (np.log10(Re) ** 2.58 * (1.0 + 0.144 * (V / a_sound) ** 2) ** 0.65)
    fr = L / D
    return Cf * (1.0 + 60.0 / fr ** 3 + fr / 400.0) * Q * Swet

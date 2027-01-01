'''
The propeller and the rotors of Stage 6, one definition for both programs.

BLADES       {name: dict(label, R, rcut, N, c, tap, twist, rpm)}, in the terms of ADAPTS (Rotor/BladeElements.py):
             tip radius and root cutout [m], blades, root chord [m], tip chord / root chord, twist from the root
             to the tip [deg], speed [1/min]. 'propeller' and 'rotor' are those of the lift + cruise
             template; 'measured' is the rotor Caradonna and Tung measured in hover (below)
PITCH        pitch at the root [deg] of the propeller and the rotor, from the zero-lift angle of the airfoil,
             so that all airfoils are compared in the same state (as the wings of Stage 1)
SPEEDS       flight speeds of the propeller [m/s]; BASE_SPEED: the one the studies use
CASES        every case: dict(name, blade, airfoil, pitch [deg], V)
MEASURED     {pitch: dict(CT, cl)}: thrust coefficient and section lift at the radii MEASURED_AT, at
             1250 1/min
WAKE         {pitch: dict(CT, z, r)}: the measured path of its tip vortex: how far below the disk and at which
             radius (parts of R), at the ages WAKE_AGE [deg]
coefficients(case, T, P)   kT, kP of a thrust [N] and power [W]

The measured rotor: F. X. Caradonna and C. Tung, "Experimental and Analytical Studies of a Model
Helicopter Rotor in Hover", NASA TM 81232, 1981. Two blades with a NACA 0012 section, neither twisted
nor tapered, aspect ratio 6, 2.286 m across (figure 1). CT: figures 3 to 5; section lift: tables 10, 17
and 28 (in the scan the last digit is hard to read in 0.1246 and 0.5455); path of the vortex: read off
figures 9 and 10. The report does not say where the blade begins;
one chord is assumed (a quarter of the radius instead changes the thrust by less than 1 % in ADAPTS).

Overview in VSPValidation.py.
'''
import numpy as np

from NacaSections import AIRFOILS, properties

RHO = 1.225                                                # [kg/m^3] both programs; the coefficients do not depend on it


def _blade(label, R, rcut, N, c, tap, twist, rpm):
    return dict(label=label, R=R, rcut=rcut, N=N, c=c, tap=tap, twist=twist, rpm=rpm)


BLADES = {'propeller': _blade('Propeller of the template', 0.25, 0.05, 2, 0.040, 0.6, -28.0, 5000.0),
          'rotor': _blade('Lift rotor of the template', 0.38, 0.06, 2, 0.055, 0.6, -15.0, 3500.0),
          'measured': _blade('Measured rotor', 1.143, 0.1905, 2, 0.1905, 1.0, 0.0, 1250.0)}
PITCH = {'propeller': 36.0, 'rotor': 20.0}
SPEEDS = (5.0, 10.0, 15.0, 20.0, 25.0)
BASE_SPEED = 15.0

MEASURED_AT = (0.50, 0.68, 0.80, 0.89, 0.96)
MEASURED = {5: dict(CT=0.00213, cl=(0.1028, 0.1246, 0.1539, 0.1183, 0.1500)),
            8: dict(CT=0.00459, cl=(0.2345, 0.2815, 0.2886, 0.3143, 0.2683)),
            12: dict(CT=0.00796, cl=(0.4253, 0.5455, 0.4226, 0.5023, 0.5090))}
WAKE_AGE = (0.0, 50.0, 100.0, 150.0, 180.0, 240.0, 300.0, 380.0)
WAKE = {5: dict(CT=0.00213, z=(0, 0, .018, .037, .050, .099, .147, .212), r=(1, .985, .957, .930, .918, .895, .884, .880)),
        8: dict(CT=0.00459, z=(0, .006, .038, .070, .088, .150, .212, .295), r=(1, .970, .945, .920, .905, .887, .880, .876)),
        12: dict(CT=0.00796, z=(0, .013, .050, .089, .112, .207, .303, .430), r=(1, .962, .925, .893, .876, .855, .851, .851))}


def _case(blade, airfoil, V=0.0, pitch=None):
    p = PITCH[blade] + properties(airfoil)['alpha_L0'] if pitch is None else float(pitch)
    return dict(name='%s_%s_%g_%g' % (blade, airfoil, V, round(p, 3)), blade=blade, airfoil=airfoil, pitch=p, V=float(V))


CASES = [_case('propeller', a, V) for a in AIRFOILS for V in SPEEDS] + [_case('rotor', a) for a in AIRFOILS] \
    + [_case('measured', '0012', pitch=p) for p in MEASURED]


def find(blade, airfoil='0012', V=None, pitch=None):
    '''the case with these properties (V, pitch: any)'''
    return [c for c in CASES if (c['blade'], c['airfoil']) == (blade, airfoil) and V in (None, c['V']) and pitch in (None, c['pitch'])][0]


def coefficients(case, T, P):
    n, D = BLADES[case['blade']]['rpm'] / 60.0, 2.0 * BLADES[case['blade']]['R']
    return T / (RHO * n ** 2 * D ** 4), P / (RHO * n ** 3 * D ** 5)


def rotor_form(kT, kP):
    '''CT and CP of a rotor (tip speed, disk area) from kT and kP of a propeller'''
    return 4.0 * kT / np.pi ** 3, 4.0 * kP / np.pi ** 4


def merit(kT, kP):
    '''figure of merit in hover: ideal power / power'''
    CT, CP = rotor_form(kT, kP)
    return CT ** 1.5 / (np.sqrt(2.0) * CP)

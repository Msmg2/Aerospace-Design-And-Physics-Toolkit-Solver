'''
The propellers and rotors of RotorCases.py in ADAPTS, through its own functions, and a second
solution of the same equations.

numbers(case, ...)     thrust, power and loads with one of ADAPTS's rotor models (BEM.Design), without drag,
                       as VSPAERO's vortices have none. The zero-lift angle is that of the camber line in the
                       same few panels as in VSPAERO (case['panels'], or SET.ROTOR_PANELS)
at_thrust(case, kT)    the same at the root pitch that gives this thrust (BEM.DesignTrim)
second(case)           blade element momentum theory solved again, in another way: ADAPTS looks for the inflow by
                       bisection at every station and adds up with straight lines between 40 of them; here the unknown
                       is the angle of the flow, and 4000 strips are added up at their middles

Overview in VSPValidation.py.
'''
import math
import warnings

import numpy as np

import AdaptsRun                                           # noqa: F401  (puts ADAPTS's Aerodynamics folder on the path)
import BEM
import VspSettings as SET
from NacaSections import panel_zero_lift
from RotorCases import BLADES, RHO, coefficients

STATIONS = 40                                              # ADAPTS's default number of blade stations (Main.RESOLUTION)
MODELS = {'bemt_tip': 'Blade element momentum, tip loss', 'bemt': 'Blade element momentum', 'uniform': 'Uniform inflow', 'momentum': 'Momentum + profile power'}
TEMPLATE = dict(a0=5.73, Cl_max=1.3, Cd0=0.011, Cd1=0.0, Cd2=0.6)      # the blade airfoil of the template (Main.ROTOR_AIRFOIL)


def zero_lift(case):
    '''zero-lift angle [deg] of the airfoil as the lattices see it'''
    return panel_zero_lift(case['airfoil'], case.get('panels', SET.ROTOR_PANELS))


def airfoil(case, real=False):
    '''the section: lift slope 2 pi, no stall, no drag; real: the values of the template's blades'''
    own = TEMPLATE if real else dict(a0=2.0 * math.pi, Cl_max=20.0, Cd0=0.0, Cd1=0.0, Cd2=0.0)
    return BEM.Airfoil(alpha_L0=zero_lift(case), **own)


def _run(case, real, stations, blade, call):
    b = dict(BLADES[case['blade']], **(blade or {}))
    geometry = {k: b[k] for k in ('N', 'c', 'twist', 'tap', 'R', 'rcut')}
    with warnings.catch_warnings():                        # (tip Mach number of the measured rotor)
        warnings.simplefilter('ignore')
        r = call(b['rpm'] * math.pi / 30.0, dict(geometry, n=stations, airfoil=airfoil(case, real), V=case['V'], rho=RHO))
    kT, kP = coefficients(case, r['T'], r['P'])
    return dict(kT=float(kT), kP=float(kP), pitch=float(r['theta']), x=r['x'].tolist(), cl=r['Cl_r'].tolist(), alpha=r['alpha_r'].tolist(),
                dkT=(np.asarray(r['dCT']) * math.pi ** 3 / 4.0).tolist())


def numbers(case, model='bemt_tip', real=False, stations=STATIONS, blade=None):
    '''blade: other values of the blade, e.g. dict(c=...)'''
    return _run(case, real, stations, blade, lambda W, k: BEM.Design(model, W, case['pitch'], **k))


def at_thrust(case, kT, model='bemt_tip', real=False, stations=STATIONS):
    b = BLADES[case['blade']]
    T = kT * RHO * (b['rpm'] / 60.0) ** 2 * (2.0 * b['R']) ** 4
    return _run(case, real, stations, None, lambda W, k: BEM.DesignTrim(T, model, W, **k))


def second(case, strips=4000):
    '''dict(kT, kP): the thrust balance F 4 (V + v) v 2 pi r dr rho = blade force of every ring, with the angle of the flow as unknown'''
    b = BLADES[case['blade']]
    W, a0 = b['rpm'] * math.pi / 30.0, math.radians(zero_lift(case))
    dr = (b['R'] - b['rcut']) / strips
    r = b['rcut'] + (np.arange(strips) + 0.5) * dr
    s = (r - b['rcut']) / (b['R'] - b['rcut'])
    c = b['c'] + s * (b['c'] * b['tap'] - b['c'])
    pitch = np.radians(case['pitch'] + b['twist'] * s)

    def ring(phi):
        '''thrust and torque of the blade elements per metre, and the thrust of the momentum'''
        speed = W * r / np.cos(phi)
        lift = 0.5 * RHO * speed ** 2 * c * b['N'] * 2.0 * math.pi * (pitch - phi - a0)
        through = W * r * np.tan(phi)
        F = 2.0 / math.pi * np.arccos(np.exp(-0.5 * b['N'] * (b['R'] - r) / (r * np.sin(phi))))
        return lift * np.cos(phi), lift * np.sin(phi) * r, 4.0 * math.pi * r * RHO * F * through * (through - case['V'])
    lo = np.arctan2(0.5 * case['V'], W * r) + 1e-12       # (half the flight speed: the end of momentum theory)
    hi = np.full(strips, 0.5 * math.pi - 1e-6)
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        blade, _, momentum = ring(mid)
        more = momentum < blade
        lo, hi = np.where(more, mid, lo), np.where(more, hi, mid)
    blade, torque, _ = ring(0.5 * (lo + hi))
    kT, kP = coefficients(case, float(np.sum(blade) * dr), float(np.sum(torque) * dr * W))
    return dict(kT=float(kT), kP=float(kP))


if __name__ == '__main__':
    from RotorCases import CASES
    for q in CASES:
        a, z, f = numbers(q), second(q), numbers(q, stations=400)
        print('%-28s kT %.5f %+.3f %% (400 stations %+.3f %%)  kP %.5f %+.3f %% (%+.3f %%)' % (
            q['name'], a['kT'], 100 * (a['kT'] / z['kT'] - 1), 100 * (f['kT'] / z['kT'] - 1), a['kP'], 100 * (a['kP'] / z['kP'] - 1), 100 * (f['kP'] / z['kP'] - 1)))

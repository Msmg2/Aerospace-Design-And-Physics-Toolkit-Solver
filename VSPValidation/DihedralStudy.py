'''
What VSPAERO's dihedral effect of a wing depends on besides the dihedral: lift, camber and taper.
ADAPTS's depends on none of them (STAB-4 in Docs/Bug_Tracker.md).

case(w, a, up)        a case of CASES: the wing, its airfoil, degrees above zero lift
run(folder, say)      every case of CASES; returns [dict(wing, airfoil, lift, alpha, CL, Cl_beta, spread, slope)]
slope(surface, code)  [deg] how much the camber surface of a flat wing slopes sideways: with camber and
                      taper, it rises or falls towards the tip as if the wing had this dihedral

The wings are flat, but for one with 4 deg, which shows what one degree does. They have the NACA
0010 or 4212, at zero lift and 4 deg above it.

Overview in VSPValidation.py.
'''
import numpy as np

import AngleSweep
from AircraftCases import CHORDWISE, SURFACES, _case, _surface
from NacaSections import AIRFOILS, numbers, properties

BENT = '4212'
WINGS = {'taper': ('Tapered', 'wing 0'), 'rectangular': ('Rectangular', 'wing rectangular'), 'dihedral': ('Tapered, dihedral 4 deg', 'wing 4')}
SURFACES['wing rectangular'] = _surface('wing', 2.5, 0.6, 0.6, 0.90, 0.10)
CASES = [(w, a, up) for w in WINGS for a in (AIRFOILS[0], BENT) for up in (0.0, 4.0) if w != 'dihedral' or (a, up) == (AIRFOILS[0], 0.0)]


def slope(s, code, n=4000):
    camber, where, _ = numbers(code)
    if not camber:
        return 0.0
    t = (np.arange(n) + 0.5) * np.pi / n
    x = 0.5 * (1.0 - np.cos(t))
    front = x < where
    z = np.where(front, camber / where ** 2 * (2.0 * where * x - x ** 2), camber / (1.0 - where) ** 2 * (1.0 - 2.0 * where + 2.0 * where * x - x ** 2))
    dz = 2.0 * camber * (where - x) * np.where(front, 1.0 / where ** 2, 1.0 / (1.0 - where) ** 2)
    chord, edge = ((s[k][1] - s[k][0]) / s['y'][1] for k in ('c', 'x_le'))
    # the weight of thin airfoil theory for the effect of a slope on the lift
    return float(np.degrees(np.mean((1.0 - np.cos(t)) * (chord * (z - x * dz) - edge * dz))))


def case(w, a, up):
    return dict(_case('dihedral_%s_%s_%g' % (w, a, up), WINGS[w][0], WINGS[w][1], alpha=properties(a)['alpha_L0'] + up), airfoil=a)


def run(folder, say):
    jobs = [(case(*c), CHORDWISE) for c in CASES]
    return [dict(wing=w, label=WINGS[w][0], airfoil=a, above=up, alpha=c['alpha'], CL=v and v['CL'], Cl_beta=v and v['Cl_beta'], spread=s and s['Cl_beta'], slope=slope(SURFACES[WINGS[w][1]], a))
            for (w, a, up), (c, _), (v, s, _) in zip(CASES, jobs, AngleSweep.around(jobs, folder, say))]

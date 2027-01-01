'''
The aircraft of Stage 3 in ADAPTS, through its own stability code (nothing is copied
here).

model(case, controls, ...)    the stability model (AircraftStability.aircraft_model); controls:
                              the control surfaces of Stage 4, if any
derivatives(case, model)      its derivatives at the state of the case, with the names of
                              AircraftRun.NAMES
downwash(case)                d eps / d alpha at the tail, and the lift slope of the fin
typed_in(case, loads, tail)   the model with VSPAERO's lift and position of every surface
                              (AircraftRun.surface_loads) in place of its own

To compare the same things, the surfaces are solved with the vortex lattice on the same
strips as in VSPAERO, their friction drag is left out (VSPAERO's inviscid forces are
taken), the zero-lift angle of an airfoil is that of its camber line in as many panels as VSPAERO has
along the chord (with 8 panels a NACA 4212 lifts 0.4 deg less than with many), the dynamic pressure at the tail is not reduced (eta 1), and there are no bodies
and no propellers. The fin keeps its default: Nelson gives its dynamic pressure and
sidewash as one number. The wing is put at mid height of the fuselage, whose term in that
number is then zero; a fin alone gets no sidewash.

Overview in VSPValidation.py.
'''
import copy
from functools import lru_cache

import numpy as np

import AdaptsShapes                                        # noqa: F401  (puts the folders of ADAPTS on the path)
import Aerodynamics as AE
import AircraftStability as STB
import Geometry as GEO
import Main
from AircraftCases import CHORDWISE as THEIRS, MACH, REF, STRIPS, SURFACES, has_wing, parts, ref
from AircraftRun import NAMES
from NacaSections import panel_zero_lift, properties
from ShapeCases import surface

CHORDWISE = 12
SPEED = MACH * AE.ISA(0.0)[4]                              # [m/s] at sea level


def _aircraft(surfaces, controls):
    '''an ADAPTS design: the lift + cruise template with these surfaces [(name, surface)] and controls {surface: dict(cf, span0, span1)}'''
    ac = Main.upgrade(Main.template('lift_cruise'))
    ac['surfaces'] = {}
    ac['fuselage']['z'] = dict((s['kind'], s['at'][1]) for _, s in surfaces)['wing']      # the wing root on its axis
    for name, s in surfaces:
        x, z = s['at']
        ac['surfaces'][name] = dict(surface(s, x, 0.0, z, 90.0 if s['kind'] == 'vtail' else 0.0, s['kind'], tc=properties(s['airfoil'])['tc']),
                                    eta=None if s['kind'] == 'vtail' else 1.0)
        if name in controls:
            ac['surfaces'][name]['control'] = dict(controls[name], d_max=25.0)
    return ac


@lru_cache(maxsize=512)
def _solved(y, c, x_le, z, twist, kind, airfoil, alpha, speed, panels):
    '''the vortex lattice of a surface (a tuple for every list, so that the same one is solved once)'''
    q = properties(airfoil)
    return AE.SurfaceAero(AE.Planform(y, c, x_le, z, twist), alpha, speed, 0.0, airfoil=AE.Airfoil(alpha_L0=panel_zero_lift(airfoil, panels) if panels else q['alpha_L0'], Cm0=q['Cm0'], tc=q['tc']),
                          method='vlm', n_span=STRIPS[kind], n_chord=CHORDWISE, spacing='uniform')


def model(case, controls=(), friction=False, speed=SPEED, panels=THEIRS):
    '''
    The stability model of a case. A tail or a fin alone gets a wing that gives no force
    (the model needs one). controls: {surface: dict(cf, span0, span1)}. friction: with the
    parasite drag of the surfaces at the speed [m/s]. panels: VSPAERO's along the chord, for
    the zero-lift angle of the airfoils; None: that of the whole camber line.
    '''
    alone = not has_wing(case)
    full = ([('wing 0', SURFACES['wing 0'])] if alone else []) + parts(case)
    ac = _aircraft(full, controls)
    T = GEO.transforms(ac)
    aero = {}
    for name, s in full:
        aero[name] = copy.deepcopy(_solved(*(tuple(map(float, s[k])) for k in ('y', 'c', 'x_le', 'z', 'twist')), s['kind'], s['airfoil'], float(case['alpha']), float(speed), panels))
        if not friction:
            aero[name]['CD0'] = 0.0
    m = STB.aircraft_model(ac, T, aero, AE.ISA(0.0)[2], AE.ISA(0.0)[4], ac['solvers']['downwash'])
    m.update(bodies=[], props=[], slipstream=[])
    if alone:
        w = m['wings'][0]                                  # (also the first panel)
        w.update(a=1e-12, kd=0.0)
        w['lateral'] = dict(w['lateral'], Cl_beta=0.0, Cl_p=0.0, Cn_r=0.0, sweep_factor=0.0)
        for p in m['panels'][1:]:
            p.update(eps=[], eta=1.0, sidewash=0.0)
    if any(abs(m['ref'][q] / v - 1.0) > 1e-9 for q, v in ref(case).items()):
        raise RuntimeError('%s: the reference values of ADAPTS are not those of the case' % case['name'])
    return m


def derivatives(case, m=None, panels=THEIRS):
    '''The derivatives of a case, and the lift and pitching moment (CL, Cm) of its state; m: a changed model; panels: see model.'''
    m = model(case, panels=panels) if m is None else m
    a, cg = np.radians(case['alpha']), np.asarray(case['cg'], dtype=float)
    base = dict(STB.STATE0, V=SPEED, alpha=a, alpha_ref=a, V_ref=SPEED)
    d = STB.derivatives(m, cg, base, NAMES)
    F, M = STB.loads(m, cg, base)
    q = 0.5 * m['ref']['rho'] * SPEED ** 2 * ref(case)['S']
    return dict({k: d[k]['total'] for k in NAMES}, CL=float((F[2] * np.cos(a) - F[0] * np.sin(a)) / q), Cm=float(M[1] / (q * ref(case)['c'])))


def _panels(m, kind):
    '''the panels of one kind of surface'''
    return [p for p in m['panels'] if p['group'] == kind]


def downwash(case):
    '''dict(deda: d eps / d alpha at the tail, or None; a_fin: the lift slope of the fin on its own area, or None)'''
    m = model(case)
    tail, fin = _panels(m, 'htail'), _panels(m, 'vtail')
    return dict(deda=sum(e['deda'] for e in tail[0]['eps']) if tail and tail[0]['eps'] else None, a_fin=fin[0]['a'] if fin else None)


def typed_in(case, loads, tail):
    '''
    The model of a case with VSPAERO's numbers in place of its own. loads: from
    AircraftRun.surface_loads; tail: the lift slope of the tail alone (on the aircraft's
    area). Typed in: lift slope, lift, position, moment and induced drag of the wing; lift
    slope and position of the tail, and the downwash that gives its lift behind the wing.
    What is left to ADAPTS is adding up forces and moments. Also returns the downwash.
    '''
    m = model(case)
    a, a0 = loads['alphas'], np.radians(case['alpha'])
    W = m['wings'][0]                                      # (also the first panel)
    w = loads['parts'][W['name']]
    s, mid = (w['CL'][1] - w['CL'][0]) / (a[1] - a[0]), sum(w['CL']) / 2.0
    W.update(a=s * REF['S'] / W['S'], alpha0=a0 - mid / s, r=np.array([w['x'], W['r'][1], W['r'][2]]))
    W['Cm_ac'] = sum(w['Cm']) / 2.0 - (case['cg'][0] - w['x']) / REF['c'] * sum(w['CZ']) / 2.0
    W['kd'] = (w['CD'][1] - w['CD'][0]) / (w['CL'][1] ** 2 - w['CL'][0] ** 2) if abs(w['CL'][1] ** 2 - w['CL'][0] ** 2) > 1e-6 else 0.0
    W['CD0'] = w['CD'][0] - W['kd'] * w['CL'][0] ** 2
    m['panels'][0] = W
    deda = None
    for p in _panels(m, 'htail'):
        t = loads['parts'][p['name']]
        deda = 1.0 - (t['CL'][1] - t['CL'][0]) / (a[1] - a[0]) / tail
        k = deda / W['a']
        p['eps'][0].update(deda=deda, a_w=W['a'], k=k)
        p.update(a=tail * REF['S'] / (2.0 * p['S']), r=np.array([t['x'], p['r'][1], p['r'][2]]))
        p['alpha0'] = a0 - k * mid * REF['S'] / W['S'] - sum(t['CL']) / 2.0 / tail
    return m, deda

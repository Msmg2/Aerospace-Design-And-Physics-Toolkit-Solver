'''
The controls of Stage 4 in ADAPTS, through its own stability code (nothing is copied here).

derivatives(case, surface, control)     the control derivatives, with the names of ControlRun.py
area(surface, control)                  both sides of the control [m^2]
tau(cf)                                 the flap effectiveness of Nelson's chart
thin_airfoil(cf)                        that of thin airfoil theory (not in ADAPTS)
yaw_factor(case, control)               K of the yaw of the ailerons, Nelson's chart
typed_in(case, surface, control, share) the same derivatives with VSPAERO's force on the surface
                                        and its place typed in
trim(case, lift, power)                 the elevator angle for level flight

As in Stage 3 the surfaces are solved with the vortex lattice, without friction, and the
dynamic pressure at the tail is not reduced. Here that also holds for the fin: the
default (0.9 behind the wing) stands for a loss VSPAERO does not have. It would make the
rudder 10 % weaker.

Overview in VSPValidation.py.
'''
import numpy as np

import AdaptsAircraft as ADA
import AircraftStability as STB
import Geometry as GEO
from AircraftCases import SURFACES, ref
from ControlCases import VALUES, panels
from ShapeCases import surface as design
from StabilityModel.SurfaceGeometry import planform_data, span_fraction

VARIABLE = dict(ailerons='da', elevator='de', rudder='dr')
KIND = dict(elevator='htail', rudder='vtail')


def tau(cf):
    return STB.flap_effectiveness(cf)


def thin_airfoil(cf):
    '''1 - (t - sin t) / pi, with cos t = 2 cf - 1 (Glauert).'''
    t = np.arccos(2.0 * cf - 1.0)
    return float(1.0 - (t - np.sin(t)) / np.pi)


def _model(case, surface, control, along=0):
    '''along: chordwise panels for the zero-lift angle of the airfoils (0: VSPAERO's in this case; None: the whole camber line)'''
    m = ADA.model(case, {surface: {q: control[q] for q in ('cf', 'span0', 'span1')}}, panels=panels(case) if along == 0 else along)
    for p in m['panels']:
        if p['group'] == 'vtail':
            p['eta'] = 1.0
    return m


def _state(case):
    a = np.radians(case['alpha'])
    return dict(STB.STATE0, V=ADA.SPEED, alpha=a, alpha_ref=a, V_ref=ADA.SPEED)


def _derivatives(m, case, kind):
    names = ['%s_%s' % (q, VARIABLE[kind]) for q in VALUES[kind]]
    d = STB.derivatives(m, np.asarray(case['cg'], dtype=float), _state(case), names)
    return {q: float(d[n]['total']) for q, n in zip(VALUES[kind], names)}


def derivatives(case, surface, control):
    '''{coefficient: per rad}. A flap, which ADAPTS does not have, is its chart times its lift slope.'''
    if control['kind'] == 'flap':
        return dict(CL=float(tau(control['cf']) * ADA.model(case)['wings'][0]['a']))
    return _derivatives(_model(case, surface, control), case, control['kind'])


def area(surface, control):
    s = SURFACES[surface]
    d = design(s, role=s['kind'])
    pd = planform_data(d)
    half = control['cf'] * pd['A'] * span_fraction(pd, control['span0'] * pd['span'], control['span1'] * pd['span'])
    return float(half * (1.0 if s['kind'] == 'vtail' else GEO.surface_totals(d)['S'] / pd['A']))


def yaw_factor(case, control):
    w = _model(case, case['surfaces'][0], control)['wings'][0]
    return float(w['lateral']['aileron']['K'])


def _type_in(m, case, kind, share):
    '''the force of a control and its place, put into the panels of its surface'''
    force = share['CL'] if kind == 'elevator' else share['CY']
    own = [p for p in m['panels'] if p['group'] == KIND[kind]]
    for p in own:
        p['control'] = dict(p['control'], Kb=1.0, tau=abs(force) * ref(case)['S'] / (sum(q['S'] for q in own) * p['a'] * p['eta']))
        p['r'] = np.array([share['x'], p['r'][1], p['r'][2] if share['z'] is None else share['z']])


def typed_in(case, surface, control, share):
    '''share: from ControlRun.shares. What is left to ADAPTS is adding up forces and moments.'''
    m = _model(case, surface, control)
    _type_in(m, case, control['kind'], share)
    return _derivatives(m, case, control['kind'])


def trim(case, surface, control, lift, power=None):
    '''
    Level flight at the lift coefficient: dict(alpha, elevator [deg], converged). power: (CL_de,
    Cm_de) of VSPAERO in place of ADAPTS's own, everything else left to ADAPTS.
    '''
    m, cg = _model(case, surface, control, along=None), np.asarray(case['cg'], dtype=float)
    weight = lift * 0.5 * m['ref']['rho'] * ADA.SPEED ** 2 * ref(case)['S']
    if power:                                              # a control that acts like VSPAERO's, on a panel that gives nothing else
        CL, Cm = power
        p = dict([q for q in m['panels'] if q['group'] == 'htail'][0], name='elevator', side='', a=1e-9, alpha0=0.0, eps=[], kd=0.0, CD0=0.0, Cm_ac=0.0, S=ref(case)['S'], eta=1.0)
        p.update(r=np.array([cg[0] - Cm / CL * ref(case)['c'], 0.0, cg[2]]), control=dict(p['control'], Kb=1.0, tau=CL / 1e-9, sign=1.0))
        for q in m['panels']:
            q['control'] = None
        m['panels'].append(p)
    t = STB.trim(m, cg, weight, ADA.SPEED)
    return dict(alpha=float(np.degrees(t['alpha'])), elevator=float(np.degrees(t['de'])), converged=bool(t['converged']))

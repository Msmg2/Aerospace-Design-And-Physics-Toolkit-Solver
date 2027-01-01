'''
The aircraft of Stage 3 (stability): one definition feeds both programs.

SURFACES     the wings, tails and fins: a planform (as in WingCases.py) and a place
AIRCRAFT     {name: dict(label, surfaces, alpha, cg, airfoil)}: every case with the NACA 0010
ALL          every case that has a wing with each airfoil of NacaSections.py on the wing;
             the tail and the fin always have the NACA 0010
REF          the reference area, span and chord of every case (those of the wing); ref(case):
             of a case, which can have its own
CHORDWISE    chordwise panels;  MESH_STUDY: other numbers of them, for two cases
STRIPS       spanwise strips on one side of each kind of surface

The parts are those of the lift + cruise template without its fuselage, propellers and
rotors. In most cases the tail is lowered to z = -0.25 m, so that the flat wake of the
wing does not meet it; 'template' has every part where the template has it.

Overview in VSPValidation.py.
'''
import numpy as np

from NacaSections import AIRFOILS


def _surface(kind, span, c_root, c_tip, x, z, sweep=0.0, dihedral=0.0):
    '''span: of one side [m]; sweep of the leading edge and dihedral [deg]; x, z: the root leading edge [m]'''
    return dict(kind=kind, y=[0.0, span], c=[c_root, c_tip], x_le=[0.0, float(span * np.tan(np.radians(sweep)))],
                z=[0.0, float(span * np.tan(np.radians(dihedral)))], twist=[0.0, 0.0], airfoil='0010', mach=0.0, name=kind,
                at=(x, z))


SURFACES = {
    'wing 0': _surface('wing', 2.5, 0.8, 0.4, 0.90, 0.10),
    'wing 4': _surface('wing', 2.5, 0.8, 0.4, 0.90, 0.10, dihedral=4.0),
    'wing 8': _surface('wing', 2.5, 0.8, 0.4, 0.90, 0.10, dihedral=8.0),
    'wing AR 4': _surface('wing', 1.2, 0.8, 0.4, 0.90, 0.10),
    'wing AR 6': _surface('wing', 1.8, 0.8, 0.4, 0.90, 0.10),
    'wing swept': _surface('wing', 2.5, 0.8, 0.4, 0.55, 0.10, sweep=25.0),
    'wing swept 4': _surface('wing', 2.5, 0.8, 0.4, 0.55, 0.10, sweep=25.0, dihedral=4.0),
    'tail': _surface('htail', 0.5, 0.5, 0.3, 2.15, -0.25),
    'fin': _surface('vtail', 0.4, 0.5, 0.25, 2.10, 0.10),
    'fin swept': _surface('vtail', 0.4, 0.5, 0.25, 2.10, 0.10, sweep=30.0),
    'tail of the template': _surface('htail', 0.5, 0.5, 0.3, 2.15, 0.05)}
STRIPS = dict(wing=20, htail=10, vtail=10)
CHORDWISE = 8
MESH_STUDY = (('base', (6, 8, 12, 20)), ('base_4212', (6, 8, 12, 20)))
REF = dict(S=3.0, b=5.0, c=0.8 * 2.0 / 3.0 * (1.0 + 0.5 + 0.25) / 1.5)     # the wing's
CG = (1.05, 0.0, 0.10)                                     # [m] 0.24 MAC behind the leading edge of the MAC
MACH = 0.05877                                             # 20 m/s at sea level


def _case(name, label, *surfaces, alpha=2.0, cg=CG):
    return dict(name=name, case=name, label=label, surfaces=list(surfaces), alpha=alpha, cg=list(cg), airfoil='0010')


FULL = ('wing 4', 'tail', 'fin')
AIRCRAFT = {c['name']: c for c in (
    _case('wing', 'Wing alone', 'wing 0'),
    _case('wing_d4', 'Wing, dihedral 4 deg', 'wing 4'),
    _case('wing_d8', 'Wing, dihedral 8 deg', 'wing 8'),
    _case('wing_s25', 'Wing, sweep 25 deg', 'wing swept'),
    _case('tail', 'Tail alone', 'tail'),
    _case('fin', 'Fin alone', 'fin'),
    _case('wing_tail', 'Wing and tail', 'wing 4', 'tail'),
    _case('wing_fin', 'Wing and fin', 'wing 4', 'fin'),
    _case('base', 'Wing, tail and fin', *FULL),
    _case('base_a0', 'The same at 0 deg', *FULL, alpha=0.0),
    _case('base_a5', 'The same at 5 deg', *FULL, alpha=5.0),
    _case('base_fore', 'The same, CG 0.10 m forward', *FULL, cg=(0.95, 0.0, 0.10)),
    _case('base_aft', 'The same, CG 0.10 m aft', *FULL, cg=(1.15, 0.0, 0.10)),
    _case('swept', 'Swept wing, tail and swept fin', 'wing swept 4', 'tail', 'fin swept'),
    _case('template', 'Tails as in the template', 'wing 0', 'tail of the template', 'fin'))}


def ref(case):
    '''dict(S, b, c) of a case'''
    return case.get('ref', REF)


def has_wing(case):
    return any(SURFACES[n]['kind'] == 'wing' for n in case['surfaces'])


def with_airfoil(case, code):
    '''the case with another airfoil on the wing; 'case' keeps the name of the aircraft'''
    return dict(case, airfoil=code, name=case['name'] + ('' if code == case['airfoil'] else '_' + code))


def parts(case):
    '''[(name, surface)] of a case, the wing with the airfoil of the case (every surface, if the case says so)'''
    out = [(n, SURFACES[n]) for n in case['surfaces']]
    return [(n, dict(s, airfoil=case['airfoil']) if s['kind'] == 'wing' or case.get('everywhere') else s) for n, s in out]


ALL = [with_airfoil(c, a) for a in AIRFOILS for c in AIRCRAFT.values() if a == AIRFOILS[0] or has_wing(c)]

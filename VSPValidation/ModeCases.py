'''
The aircraft and flight conditions of Stage 5: what the gaps of Stages 3 and 4 do to the
modes and the flying qualities.

CONDITIONS   {name: dict(name, label, aircraft, cg, V)}: an aircraft of AircraftCases.py with a CG
             position [m] and a speed [m/s]; 'complete' is the lift + cruise template with its fuselage,
             propellers and its own CG
ALL          every condition with each airfoil of NacaSections.py on the wing
FLIGHT       the altitude and the class and flight phases the levels are given for
body()       mass [kg] and moments of inertia [kg m^2] of the template, the same for every condition
CONTROLS     the controls of the template, and their largest angles [deg]

Every aircraft flies level with the weight of the template. Its angle of attack follows from that,
and VSPAERO is run at the same angle.

Overview in VSPValidation.py.
'''
import contextlib
import io
from functools import lru_cache

import AdaptsAircraft                                      # noqa: F401  (puts the folders of ADAPTS on the path)
import Main
from AircraftCases import AIRCRAFT, CG
from NacaSections import AIRFOILS

FLIGHT = dict(h=0.0, V=20.0, fq_class='I', categories=('A', 'B', 'C'), category='B')


def _condition(name, label, aircraft='base', dx=0.0, V=FLIGHT['V']):
    return dict(name=name, label=label, aircraft=aircraft, cg=[CG[0] + dx, 0.0, CG[2]], V=V)


CONDITIONS = {c['name']: c for c in (
    _condition('base', 'Base aircraft, 20 m/s'),
    _condition('slow', 'Base aircraft, 16 m/s', V=16.0),
    _condition('fast', 'Base aircraft, 28 m/s', V=28.0),
    _condition('fore', 'Base aircraft, CG 0.10 m forward', dx=-0.10),
    _condition('aft', 'Base aircraft, CG 0.04 m aft', dx=0.04),
    _condition('swept', 'Swept wing and fin, CG 0.18 m aft', 'swept', dx=0.18),
    _condition('tails', 'Tails as in the template', 'template'),
    _condition('complete', 'Complete template', 'template'))}
ALL = [dict(c, condition=n, airfoil=a, name='mode_%s_%s' % (n, a)) for a in AIRFOILS for n, c in CONDITIONS.items()]
CONTROLS = {n: dict(Main.CONTROLS[k]) for n, k in (('wing', 'wing'), ('tail', 'htail'), ('fin', 'vtail'))}


@lru_cache(maxsize=None)
def body():
    '''(mass, dict(Ixx, Iyy, Izz, Ixz)) of the lift + cruise template'''
    with contextlib.redirect_stdout(io.StringIO()):
        w = Main.run_weight(Main.template('lift_cruise'))
    return float(w['W']), {k: float(w['inertia'][k]) for k in ('Ixx', 'Iyy', 'Izz', 'Ixz')}


def controls(surfaces):
    '''{surface name: control} for AdaptsAircraft.model: the template's control for every kind of surface'''
    out = {}
    for n in surfaces:
        kind = 'wing' if n.startswith('wing') else 'tail' if n.startswith('tail') else 'fin'
        out[n] = {k: CONTROLS[kind][k] for k in ('cf', 'span0', 'span1')}
    return out


def aircraft(condition):
    '''the case of AircraftCases.py a condition is built on'''
    return AIRCRAFT[condition['aircraft']]

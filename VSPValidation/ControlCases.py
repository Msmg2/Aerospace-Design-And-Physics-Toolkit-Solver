'''
The controls of Stage 4 and the aircraft they are on: one definition feeds both programs.

CONTROLS     {name: dict(name, label, kind, cf, span0, span1)}: every control. kind: ailerons,
             elevator, rudder, or flap (both sides of the wing the same way, to measure the
             flap effectiveness; ADAPTS has no flaps). cf: chord of the control, part of the
             chord; span0, span1: where it starts and ends, parts of the span of one side
CASES        {name: dict(..., controls: [(surface, control)])}: every aircraft, NACA 0010
ALL          every case with each airfoil: on the wing, and for the tail alone on the tail; with
             camber only the controls of CAMBER_SET, because each needs runs of its own there
CHORDWISE    chordwise panels: every hinge line lies on (or, by OpenVSP's own spacing, within
             0.3 % chord of) the edge of a panel;  FINER: more of them, for the study of the panels
panels(case) those of a case: 16 with the NACA 2412, where 20 give two strips a false chordwise force
VALUES       the coefficients a kind of control is compared in;  MAIN: those that decide
             whether VSPAERO's result counts;  WAKE: those that VSPAERO also has from the wake;
             NAMES: their names as derivatives
ADDED        the case of the adding-up check and of the trim;  TRIM_CL, SHIFTS: its lift
             coefficient and CG positions [m]
DEFLECTIONS  real angles of the elevator [deg], for the study of large deflections

The template has ailerons of 25 % chord from 55 to 95 % of the span, and an elevator and a
rudder of 35 % chord over the whole span (Main.CONTROLS).

Overview in VSPValidation.py.
'''
from AircraftCases import AIRCRAFT, REF, SURFACES, with_airfoil
from NacaSections import AIRFOILS, CAMBERED

LETTER = dict(ailerons='a', elevator='e', rudder='r', flap='f')
CHORDS = (0.20, 0.25, 0.35, 0.50)
CURVE = (0.10, 0.20, 0.25, 0.35, 0.50, 0.70)               # for the effectiveness curve
CHORDWISE, FINER = 20, 40
VALUES = dict(flap=('CL',), ailerons=('Cl', 'Cn'), elevator=('CL', 'Cm'), rudder=('CY', 'Cl', 'Cn'))
MAIN = dict(flap=('CL',), ailerons=('Cl',), elevator=('CL', 'Cm'), rudder=('CY', 'Cn'))
WAKE = dict(flap=('CL',), elevator=('CL',), rudder=('CY',))
NAMES = {('ailerons', 'Cl'): 'Cl_da', ('ailerons', 'Cn'): 'Cn_da', ('elevator', 'CL'): 'CL_de', ('elevator', 'Cm'): 'Cm_de',
         ('rudder', 'CY'): 'CY_dr', ('rudder', 'Cl'): 'Cl_dr', ('rudder', 'Cn'): 'Cn_dr', ('flap', 'CL'): 'tau'}
ADDED, TRIM_CL, SHIFTS = 'full_base', 0.4, (-0.1, 0.0, 0.1)
DEFLECTIONS = (5.0, 10.0, 15.0, 20.0, 25.0)


def _control(kind, cf, span0=0.0, span1=1.0, part=''):
    '''part: a word for the span range, where there are several'''
    text = '%.0f %% chord' % (100 * cf) + (', %.0f to %.0f %% span' % (100 * span0, 100 * span1) if (span0, span1) != (0.0, 1.0) else ', whole span')
    return dict(name='%s%.0f%s' % (LETTER[kind], 100 * cf, part and '_' + part), label='%s, %s' % (kind.capitalize(), text), kind=kind, cf=cf, span0=span0,
                span1=span1)


CONTROLS = {c['name']: c for c in (
    [_control('flap', cf) for cf in CURVE] + [_control('ailerons', cf, 0.55, 0.95) for cf in CHORDS]
    + [_control('ailerons', 0.25, 0.30, 0.95, 'long'), _control('ailerons', 0.25, 0.70, 1.00, 'tip')]
    + [_control(kind, cf) for kind in ('elevator', 'rudder') for cf in CHORDS]
    + [_control(kind, 0.35, a, b, part) for kind in ('elevator', 'rudder') for a, b, part in ((0.0, 0.6, 'inner'), (0.4, 1.0, 'outer'))])}
AILERONS = ('a20', 'a25', 'a35', 'a50', 'a25_long', 'a25_tip')
SPANS = ('a25', 'a25_long', 'a25_tip')
ELEVATORS = ('e20', 'e25', 'e35', 'e50', 'e35_inner', 'e35_outer')
RUDDERS = tuple(e.replace('e', 'r', 1) if not e.endswith(('inner', 'outer')) else 'r' + e[1:] for e in ELEVATORS)


def _case(name, label, surfaces, controls, base=None, ref=None):
    '''controls: {surface: names}; base: a case of AircraftCases.py whose angle and CG it has'''
    b = AIRCRAFT[base or 'base']
    return dict(name=name, case=name, label=label, surfaces=list(surfaces), alpha=b['alpha'], cg=list(b['cg']), airfoil='0010', ref=ref or REF,
                controls=[(s, CONTROLS[c]) for s, names in controls.items() for c in names])


def _short(name):
    '''reference values of a wing with the chords of the base wing and less span'''
    s = SURFACES[name]
    return dict(S=(s['c'][0] + s['c'][1]) * s['y'][1], b=2.0 * s['y'][1], c=REF['c'])


def _full(name):
    c = AIRCRAFT[name]
    return _case('full_' + name, c['label'], c['surfaces'], {s: (dict(wing='a25', htail='e35', vtail='r35')[SURFACES[s]['kind']],) for s in c['surfaces']}, base=name)


CASES = {c['name']: c for c in [
    _case('flaps', 'Wing with flaps', ['wing 0'], {'wing 0': ['f%.0f' % (100 * cf) for cf in CURVE]}),
    _case('wing', 'Wing', ['wing 0'], {'wing 0': AILERONS}),
    _case('wing_d4', 'Wing, dihedral 4 deg', ['wing 4'], {'wing 4': SPANS}),
    _case('wing_s25', 'Wing, sweep 25 deg', ['wing swept'], {'wing swept': SPANS}),
    _case('wing_ar6', 'Wing, aspect ratio 6', ['wing AR 6'], {'wing AR 6': SPANS}, ref=_short('wing AR 6')),
    _case('wing_ar4', 'Wing, aspect ratio 4', ['wing AR 4'], {'wing AR 4': SPANS}, ref=_short('wing AR 4')),
    _case('tail', 'Tail', ['tail'], {'tail': ELEVATORS})]
    + [_case('fin', 'Fin', ['fin'], {'fin': RUDDERS})]
    + [_full(n) for n in ('base', 'base_a0', 'base_a5', 'swept', 'template')]}
FULL = tuple(n for n in CASES if n.startswith('full_'))


def panels(case):
    return 16 if case['airfoil'] == '2412' else CHORDWISE


CAMBER_SET = ('f25', 'f35', 'f50', 'a25', 'a50', 'a25_long', 'e25', 'e35', 'e50', 'r35')
ONLY_TEMPLATE = ('wing_d4', 'wing_s25', 'wing_ar6', 'wing_ar4')                  # with camber: only the ailerons of the template


def _with(case, code):
    '''The case with an airfoil: on the wing, or on a tail alone.'''
    out = with_airfoil(case, code)
    if code in CAMBERED:
        some = ('a25',) if case['name'] in ONLY_TEMPLATE else CAMBER_SET
        out['controls'] = [(s, c) for s, c in case['controls'] if c['name'] in some]
    return dict(out, everywhere=True) if case['name'] == 'tail' else out


ALL = [_with(c, a) for a in AIRFOILS for c in CASES.values() if a == AIRFOILS[0] or c['name'] != 'fin']

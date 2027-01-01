'''
The wing cases of Stage 1. One definition feeds both programs, so their
parameters cannot drift apart.

wing(...)          one case from the numbers of a single trapezoid
CASES              every case, in the order of the report
ALL                every case with every airfoil of NacaSections.py
SIZE_STUDY         (case, strips, panels) run at every span of SIZE_SPANS
CURVE_STUDY        (case, [the middle of the two angles, deg; None: as in every other run]): how
                   straight VSPAERO's lift curve is
MESHES             (spanwise strips on one side, chordwise panels) of the wings without camber;
                   CAMBER_MESHES: of those with camber

A case: name (short key), label, group, y, c, x_le, z, twist (the breakpoints
of one side, as Aerodynamics.Planform takes them; metres and degrees), mach,
airfoil (a code of NacaSections.py; NACA 0010 unless changed by with_airfoil).

Overview in VSPValidation.py.
'''
import numpy as np

from NacaSections import AIRFOILS

MESHES = ((10, 6), (10, 20), (20, 20))
CAMBER_MESHES = ((10, 10), (10, 20), (10, 40))             # carried on to infinitely many chordwise panels
# the same wing at many model sizes, to show why VSPAERO's results need the rules in VspSettings.py
SIZE_STUDY = (('sweep30', 20, 20), ('ar4_2412', 10, 20))
CURVE_STUDY = (('base', (None, 3.65)), ('base_4212', (None, 0.0)), ('dihedral10', (None, 3.65)), ('dihedral10_4212', (None, 0.0)))
SIZE_SPANS = (5.0, 10.0, 20.0, 28.0, 40.0, 60.0, 90.0, 130.0)


def with_airfoil(case, code):
    '''the case with another airfoil (AIRFOILS); 'wing' keeps the name of the wing'''
    return dict(case, airfoil=code, wing=case['name'], name=case['name'] + ('' if code == case['airfoil'] else '_' + code))


def wing(name, label, group, AR=25.0 / 3.0, taper=0.5, sweep=0.0, dihedral=0.0, twist=0.0, mach=0.0,
         b=5.0):
    '''A single trapezoid: aspect ratio, taper, leading edge sweep, dihedral and tip twist [deg], Mach number.'''
    c_root = 2.0 * b / (AR * (1.0 + taper))
    half = 0.5 * b
    return dict(name=name, label=label, group=group, y=[0.0, half], c=[c_root, taper * c_root],
                x_le=[0.0, half * np.tan(np.radians(sweep))], z=[0.0, half * np.tan(np.radians(dihedral))],
                twist=[0.0, twist], mach=mach, airfoil='0010')


def _cranked():
    '''Two sections: a straight, untapered centre (40 % of the span) and a tapered, swept outer panel.'''
    half, y1, c = 2.5, 1.0, 0.7
    return dict(name='cranked', label='Two sections', group='Several sections',
                y=[0.0, y1, half], c=[c, c, 0.5 * c], x_le=[0.0, 0.0, (half - y1) * np.tan(np.radians(25.0))],
                z=[0.0, 0.0, 0.0], twist=[0.0, 0.0, 0.0], mach=0.0, airfoil='0010')


# the base wing (S = 3 m^2, b = 5 m, taper 0.5, straight leading edge) with one thing changed at a time
CASES = (
    [wing('base', 'Base wing', 'Base')]
    + [wing('ar%g' % a, 'Rectangular, AR %g' % a, 'Aspect ratio', AR=a, taper=1.0) for a in (2.5, 4, 6, 8.33, 12)]
    + [wing('taper03', 'Taper 0.3', 'Taper', taper=0.3)]
    + [wing('sweep%d' % s, 'Sweep %d deg' % s, 'Sweep', sweep=s) for s in (15, 30, 45)]
    + [wing('washout3', 'Tip twist -3 deg', 'Twist', twist=-3.0),
       wing('washin3', 'Tip twist +3 deg', 'Twist', twist=3.0)]
    + [wing('dihedral%d' % d, 'Dihedral %d deg' % d, 'Dihedral', dihedral=d) for d in (5, 10)]
    + [wing('mach0%d' % (10 * M), 'Straight, Mach %.1f' % M, 'Mach number', mach=M) for M in (0.3, 0.5)]
    + [wing('sweep30_mach0%d' % (10 * M), 'Sweep 30 deg, Mach %.1f' % M, 'Mach number', sweep=30.0, mach=M)
       for M in (0.3, 0.5)]
    + [_cranked(),
       wing('all', 'Everything together', 'Everything together', sweep=20.0, dihedral=5.0, twist=-3.0, mach=0.3)])

# every wing with every airfoil
ALL = [with_airfoil(c, a) for a in AIRFOILS for c in CASES]

'''
The cases of Stage 2: geometry, atmosphere, friction and mass. One definition
feeds both programs.

PLANFORMS            wing cases of Stage 1 whose area, span and MAC are compared
THICKNESSES          thickness ratios of the base wing, for its wetted area
FF_THICKNESSES       the same, for the form factors;  FF_FINENESS: of bodies
SKIN_WINGS           wing cases whose skin is weighed;  WING_T: their thickness ratio
BODIES               bodies of revolution (the keys of an ADAPTS body)
ALTITUDES, REYNOLDS, MACHS, LAMINAR
DRAG_WINGS, FLIGHTS  parasite drag, the whole chain: wing cases, (speed, altitude)
surface(case, ...)   a wing case as an ADAPTS surface
perimeter(code)      perimeter / chord of a section of NacaSections.py;  symmetric(tc): its code, NACA 00xx
apart(thick)         an ADAPTS aircraft whose parts do not touch

Overview in VSPValidation.py.
'''
import numpy as np

from NacaSections import surfaces
from WingCases import CASES

WING = {c['name']: c for c in CASES}

PLANFORMS = ('base', 'ar2.5', 'ar12', 'taper03', 'sweep45', 'dihedral5', 'dihedral10', 'cranked')
WING_T = 0.12
THICKNESSES = (0.06, 0.09, 0.12, 0.15, 0.18, 0.21, 0.24)
FF_THICKNESSES = (0.06, 0.09, 0.12, 0.15, 0.18, 0.21)
FF_FINENESS = (4.0, 6.0, 8.0, 10.0, 12.0)
SKIN_WINGS = ('base', 'sweep30', 'dihedral5', 'dihedral10', 'cranked')
INERTIA_WINGS = ('base', 'sweep30', 'dihedral10')

BODIES = {
    'fuselage': dict(label='Fuselage of the template', L=2.5, D=0.3, Ln=0.4, Lt=0.9, lmb_t=0.2, nose='parabolic'),
    'pointed': dict(label='The same, pointed tail', L=2.5, D=0.3, Ln=0.4, Lt=0.9, lmb_t=0.0, nose='parabolic'),
    'conical': dict(label='Conical nose', L=2.0, D=0.3, Ln=0.5, Lt=0.6, lmb_t=0.3, nose='conical'),
    'pod': dict(label='Pod', L=0.8, D=0.1, Ln=0.1, Lt=0.2, lmb_t=0.5, nose='parabolic'),
    'short': dict(label='Short body, L/D 3', L=0.9, D=0.3, Ln=0.3, Lt=0.4, lmb_t=0.3, nose='parabolic')}

ALTITUDES = (0.0, 1000.0, 3000.0, 6000.0, 11000.0, 15000.0, 20000.0)
REYNOLDS = (1e5, 3e5, 1e6, 1e7)
MACHS = (0.0, 0.3, 0.5)
LAMINAR = (0.1, 0.3, 0.5)                                  # laminar fraction, both programs mix in their own way

DRAG_WINGS = ('base', 'sweep30', 'cranked')
FLIGHTS = ((20.0, 500.0), (170.0, 0.0))                    # [m/s], [m]: Mach 0.06 and 0.5; the six airfoils: at the first
DRAG_BODIES = ('fuselage', 'pod')

SKIN = 1.6                                                 # [kg/m^2] of skin: 1 mm at 1600 kg/m^3


def surface(case, x=0.0, y=0.0, z=0.0, rx=0.0, role='wing', tc=WING_T):
    '''A wing case as an ADAPTS surface (its first section, and the others in 'sections').'''
    yy, c, xx, zz, tw = (np.asarray(case[k], dtype=float) for k in ('y', 'c', 'x_le', 'z', 'twist'))
    dy = np.diff(yy)
    sec = [dict(span=float(dy[i]), c_tip=float(c[i + 1]), sweep=float(np.degrees(np.arctan2(xx[i + 1] - xx[i], dy[i]))),
                dihedral=float(np.degrees(np.arctan2(zz[i + 1] - zz[i], dy[i]))), twist=float(tw[i + 1]), N=2)
           for i in range(dy.size)]
    return dict(sec[0], c_root=float(c[0]), sections=sec[1:], include=True, role=role, symmetric=True, parent=None,
                x=x, y=y, z=z, rx=rx, ry=0.0, rz=0.0, structure=None, eta=None, control=None,
                airfoil=dict(a0=2 * np.pi, alpha_L0=0.0, Cm0=0.0, Cl_max=1.2, tc=tc, x_tc=0.3), airfoil_name=None)


def symmetric(tc):
    '''the code of the NACA 00xx section with the thickness ratio tc'''
    return '00%02.0f' % (100.0 * tc)


def perimeter(code):
    '''Perimeter / chord of a section (its trailing edge left open).'''
    return float(sum(np.sum(np.hypot(np.diff(x), np.diff(z))) for x, z in surfaces(code)))


def _trapezoid(name, span, c_root, c_tip, sweep=0.0, dihedral=0.0):
    return dict(name=name, y=[0.0, span], c=[c_root, c_tip], x_le=[0.0, span * np.tan(np.radians(sweep))],
                z=[0.0, span * np.tan(np.radians(dihedral))], twist=[0.0, 0.0], mach=0.0, airfoil='0012')


# an aircraft whose parts do not touch: OpenVSP leaves out what lies inside another part, ADAPTS does not
APART = dict(
    surfaces={'wing': dict(case=_trapezoid('wing', 2.5, 0.8, 0.4, 5.0, 3.0), x=0.9, z=0.35, rx=0.0, role='wing'),
              'h-tail': dict(case=_trapezoid('h-tail', 0.5, 0.5, 0.3), x=2.15, z=-0.30, rx=0.0, role='htail'),
              'fin': dict(case=_trapezoid('fin', 0.4, 0.5, 0.25, 20.0), x=2.10, z=0.30, rx=90.0, role='vtail')},
    bodies={'fuselage': dict(BODIES['pointed'], x=0.0, y=0.0, z=0.0),
            'pod': dict(BODIES['pod'], lmb_t=0.0, x=0.6, y=1.0, z=-0.20)},
    points=[('battery', 3.0, (0.7, 0.0, -0.60), True), ('payload', 2.0, (1.0, 0.0, -0.70), True)],
    areal_surface=3.0, areal_body=1.5)                     # [kg/m^2]: of planform area, of wetted area

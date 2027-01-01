'''
Master file of the ADAPTS design code -- this is the file to run.
    python Main.py                      opens the GUI
    python Main.py --cli                runs every analysis on AIRCRAFT and
                                        prints the results
    python Main.py --cli --template quadcopter
                                        same, for one of the TEMPLATES
    python Main.py --cli --method vlm --rotor-model uniform
                                        same, with other global default
                                        models (see --help for all of them)
    python Main.py --cli --csv out      also writes every result table to
                                        CSV files in the folder out
    python Main.py --import sheet.csv   opens a parameter sheet (or a design
                                        file .json) in the GUI; with --cli it
                                        is run instead of --template
    python Main.py --convert a.csv b.json
                                        writes a sheet as a design file (or
                                        back, by the extensions), then stops
    python Main.py --legacy-gui         opens the first GUI (single column)
    python Main.py --legacy-gui-v2      opens the second GUI (fixed layout)
                                        (both run on the frozen code in Legacy)

AIRCRAFT holds the whole aircraft definition in one place. The run_*
functions take that dict and route every piece to the module that needs it:
    run_weight -> WeightEstimate (Fuselage, Wing, Assemble), MulticopterFrame,
                  Inertia (moments of inertia from the same build-up)
    run_aero   -> Aerodynamics (SurfaceAero for every surface, and the
                  whole-aircraft build-up aircraft_polar)
    run_rotor  -> BEM (Design, DesignTrim, Simulation), which uses
                  MomentumCode for the inflow
    run_wake   -> RotorWake (crude prescribed tip vortex wake of every rotor
                  group at its run_rotor design point, blade-vortex
                  interaction, wake / airframe interactions)
    run_mission-> MissionPlanner (battery-electric mission; forward flight on
                  the wing, or on the lift rotors when there is no main wing)
    run_frame  -> MulticopterFrame (hover thrust per rotor from CG balance,
                  arm stress, deflection and vibration, frame drag)
    run_stability -> AircraftStability (Controls folder; stability of a
                  fixed-wing design: trim, stability derivatives with their
                  breakdown, neutral and manoeuvre points, CG and speed
                  sweeps; the modes with their approximations and flying-
                  qualities levels, the timescales, the time responses and
                  the modes along the sweeps; Stages 1 and 2 of
                  Docs/Stability_Plan.md)
    run_hover  -> AircraftStability (stability in hover of any design with lift
                  rotors: trim, derivatives, modes, commands, an optional
                  stabiliser, and the modes against the CG, its height, the
                  altitude and the climb speed; Stage 3)
    run_forward-> AircraftStability (forward flight of a multicopter and the
                  transition of a lift + cruise design, from hover to cruise: trim,
                  power, derivatives and modes against the speed, sweeps at a chosen
                  speed, and the transition flown in time; Stage 4)
    run_performance -> AircraftSizing (stall and maximum speed, climb, ceilings, turns,
                  take-off and landing of a design with a main wing; Stage 5a of
                  Docs/Inverse_Plan.md)
    run_sizing -> AircraftSizing (the T/W or P/W against W/S chart of the requirements,
                  with the suggested and the chosen design point; Stage 5a)
    run_resize -> AircraftSizing (another design: the wing area of that point, tails for their
                  volume ratios, the wing or a point mass moved for the static margin, the
                  battery for a mission, a range or an endurance, and the propellers and lift
                  rotors for the thrust all of it needs; Stages 5b and 5c)
    run_fans   -> EDF (Propulsion folder; every ducted fan group at the flight
                  condition and over the flight speed; Stage 1 of
                  Docs/EDF_Integration_Plan.md: no other analysis uses the fans yet)
The GUI edits the same dict and calls these same functions, so the GUI and
the console always run the same code. Geometry.py places the components
(position, rotation, parent, symmetry) for all of them.

Material_Properties.py and AirfoilLibrary.py hold the libraries the design's
own lists of materials and airfoils are filled from (see below).

Adding a module: put its inputs in AIRCRAFT (or in its own settings dict),
write a run_<module>(aircraft, ...) function here returning a dict with a
'log' text, and call it from run_all() and from a GUI tab.
Not connected yet: AeroElasticity.

Aircraft frame: origin at the fuselage nose tip, +x aft, +y right, +z up.

The aircraft dict
-----------------
design     'fixed_wing' (the main body is the fuselage) or 'multicopter' (the
           main body is the frame). Only the main body differs.
fuselage   body of revolution: keyword arguments of WeightEstimate.Fuselage,
           plus its placement
frame      multicopter frame: see MulticopterFrame.py, plus its placement
surfaces   {name: wing-like surface}, any number
structure  default structure of the wing-like surfaces (keyword arguments of
           WeightEstimate.Wing); a surface with its own 'structure' dict
           uses that instead
bodies     {name: extra body of revolution} (pod, boom, nacelle), like fuselage
rotors     {name: group of identical rotors}, any number
fans       {name: group of identical ducted fans}, any number
point_masses  [(name, mass [kg], (x, y, z) [m], useful)] in the aircraft
           frame; useful = True marks the useful load (battery, payload),
           which the empty-weight fraction model needs
inertia    moments of inertia typed in, dict(Ixx, Iyy, Izz, Ixz) [kg m^2]
           (body axes, see Design/Inertia.py); None = computed from the
           weight build-up
loading_cases  [dict(case, item, present, x)]: the loading cases of the CG
           sweep (Results -> Stability). Every row changes one point mass
           (item) in the case named case: present False takes it out, x [m]
           (None = as it is) moves it; rows with the same case belong
           together
materials  {name: material} the materials used in this design (see
           Material_Properties.py): rho, E, sigma, kind, note
airfoils   {name: airfoil definition} the airfoils used in this design (see
           AirfoilLibrary.py): simple parameters or tabulated polars, loaded
           from files or made with NeuralFoil from the outline of the section
solvers    the models the analyses use (see SOLVERS): global defaults, the
           scope mode, the empty-weight fraction and the numerical
           resolution. A component can choose its own model with its
           aero_model, weight_model (surfaces, bodies, fuselage),
           rotor_model, inflow_model, wake_model (rotor groups) keys and its
           own areal_density; None = the global default. model_of() says
           which model a component really uses.

Materials: every part of a structure has a density (rho_...) and a material
key (mat_..., see MATERIAL_PARTS). mat_... = None uses the density as typed;
a name from 'materials' takes the density of that material instead (for the
frame arms also its modulus and strength).
Airfoils: a surface or rotor group with airfoil_name = None uses its own
simple parameters in 'airfoil'; a name from 'airfoils' uses that airfoil.

Every component (see Geometry.py for the details)
include    False leaves it out of every analysis
x, y, z    position [m];  rx, ry, rz: rotation about x, y, z [deg]
parent     None: position and rotation are in the aircraft frame; 'body' or
           the name of another component: they are in that component's axes
symmetric  True adds the mirror image about the centre plane (not for a
           component that already lies in it)

Wing-like surface (given for ONE side, origin at the root leading edge)
role       'wing' (main wing), 'htail', 'vtail' or 'other'
span, c_root, c_tip   of the first section [m]
sweep, dihedral, twist  leading edge sweep, dihedral, tip twist [deg]
N          ribs of the first section (both ends included)
sections   added sections [dict(span, c_tip, sweep, dihedral, twist, N)],
           each starting at the previous tip chord
airfoil    keyword arguments of Aerodynamics.Airfoil
control    None, or the control surface: dict(cf = control chord / chord,
           span0, span1 = where it starts and ends along the side's span
           (fractions, 0 root, 1 tip), d_max = largest deflection [deg]).
           Its kind follows the role: ailerons on a main wing, elevator on
           a horizontal tail, rudder on a vertical tail (see CONTROLS)
eta        dynamic pressure ratio q_surface / q; None = 0.9 for a surface
           behind the main wing, 1.0 otherwise (the main wing: always 1)
A vertical fin is a surface with rx = 90.

Rotor group
role       'lift' (carries the weight in hover / climb) or 'propulsion'
           (propeller: flies at the flight speed)
positions  hub positions [(x, y, z), ...] in the aircraft frame (or in the
           parent's axes); a symmetric group lists one side only
rx, ry, rz turn the thrust axis (0, 0, 0 = thrust up; ry = -90 = thrust
           forward)
R, rcut    radius and root cutout [m];  N = blades;  c = chord at the root
           cutout [m];  tap = taper ratio;  twist = root to tip twist [deg]
rpm        rotor speed;  theta = collective at the root cutout [deg] (lift
           rotors use it only when ROTOR['trim'] is False, or in hover when
           hover_control is 'rpm')
spin       None, or for every listed position +1 (counter-clockwise seen from
           above), -1 (clockwise) or None (automatic: neighbours alternate);
           a mirror image turns the other way (see rotor_spins)
hover_control  what trims and controls a lift rotor in run_hover:
           'collective' (rpm held) or 'rpm' (collective held at theta)
rpm_max    highest rpm (None = not known), for hover_control 'rpm'
P_max      largest shaft power of the motor of ONE rotor [W] (None = no limit): it
           limits run_performance and run_sizing; the mission, the hover and the
           forward-flight analyses only warn when they pass it
lock, nu_beta  Lock number and flap frequency / rotor speed of the blades in
           hover; None = the simulator's (ROTOR['sim'])
mass       mass of one rotor with its motor [kg] (goes into the weight)
airfoil    keyword arguments of Aerodynamics.Airfoil (Cd0, Cd1, Cd2 used)

Ducted fan group (Propulsion/EDF.py; placed like a rotor group)
role       'lift' (thrust up) or 'propulsion' (thrust forward); run_fans runs a
           lift fan at the climb speed ROTOR['climb'], a propulsion fan at
           FLIGHT['V'], both along their axis
positions, rx, ry, rz, symmetric, parent   as for a rotor group
D          tip diameter [m];  hub = hub-to-tip radius ratio;  eps = exit area /
           fan (annulus) area;  L = duct length [m] (the drawing only)
K          total pressure lost in the duct / dynamic pressure at the fan
rpm        rotor speed;  phi, psi = flow and loading coefficients at rest at that
           rpm, at the rms radius: they fix the blade (EDF.blade)
mass       mass of one fan unit (fan, motor, duct) [kg] (goes into the weight)
P_max      largest shaft power of ONE fan [W] (None = no limit): full throttle is the
           typed rpm, or the lower rpm at which the shaft power reaches P_max
f_duct     drag area D/q of the outside of ONE duct [m^2] (None = estimated as a
           smooth nacelle from D and L, EDF.duct_area); added to the zero-lift drag
The mission and the performance use the fans (Stage 2): the rpm is trimmed to the
thrust; the stability, hover and forward-flight analyses do not yet.

Designs in the older format (surfaces with kind / S / b / lmb, rotors with
axis) are converted by upgrade(), which every run_* function calls.
'''
import io
import os
import sys
import copy
import json
import argparse
import subprocess
import warnings
from contextlib import redirect_stdout

import numpy as np

# The analysis modules sit in the folders below this one; make them importable by plain name.
_HERE = os.path.dirname(os.path.abspath(__file__))
for _folder in ('Aerodynamics', 'Structures', 'Controls', 'Design', 'Propulsion',
                'functional', 'existingdata'):
    sys.path.insert(0, os.path.join(_HERE, _folder))

import WeightEstimate as WE
import Aerodynamics as AE
import BEM
import RotorWake as RW
import MissionPlanner as MP
import MulticopterFrame as MF
import Geometry as GEO
import Inertia as INR
import AircraftStability as STB
import AircraftSizing as SZ
import EDF
import Material_Properties as MAT
import AirfoilLibrary as AFL

DESIGNS = {'fixed_wing': 'Fixed Wing', 'multicopter': 'Quadcopter / multicopter'}
COMPONENT_TYPES = {'surfaces': 'Wing-like surface', 'rotors': 'Rotor group',
                   'bodies': 'Body of revolution', 'fans': 'Ducted fan group'}
SURFACE_ROLES = {'wing': 'Main wing', 'htail': 'Horizontal tail', 'vtail': 'Vertical tail',
                 'other': 'Other surface'}
ROTOR_ROLES = {'lift': 'Lift rotor', 'propulsion': 'Propulsion (propeller)'}
FAN_ROLES = {'lift': 'Lift fan', 'propulsion': 'Propulsion fan'}
# the groups placed by their positions (a rotor or fan at each)
POSITION_GROUPS = ('rotors', 'fans')

PLACEMENT = dict(x=0.0, y=0.0, z=0.0, rx=0.0, ry=0.0, rz=0.0)

# parts that can be given a material, per kind of block:
#   {density key: (material key, part name in the weight breakdown)}
MATERIAL_PARTS = {
    'structure': {'rho_sk': ('mat_sk', 'skin'), 'rho_rib': ('mat_rib', 'ribs'),
                  'rho_s': ('mat_s', 'struts'), 'rho_beam': ('mat_beam', 'beam')},
    'body': {'rho_sk': ('mat_sk', 'skin'), 'rho_fr': ('mat_fr', 'frames'),
             'rho_l': ('mat_l', 'longerons')},
    'frame': {'rho_arm': ('mat_arm', 'arms'), 'rho_plate': ('mat_plate', 'hub plates'),
              'rho_standoff': ('mat_standoff', 'standoffs')},
}
NO_MATERIAL = {kind: {mat: None for mat, _ in parts.values()} for kind, parts in MATERIAL_PARTS.items()}

# structure shared by the wing-like surfaces (keyword arguments of Wing, and
# the material of every part: None = the density given here)
STRUCTURE = dict(rho_sk=1600.0, t=0.001, Pc=2.1,
                 rho_rib=1600.0, t_rib=0.002,
                 rho_s=2700.0, t_strut=0.005,
                 rho_beam=2700.0, Ac=0.001, **NO_MATERIAL['structure'])

# solver choices a component can make for itself (None = the global default,
# see SOLVERS)
OWN_WEIGHT = dict(weight_model=None, areal_density=None)
OWN_AERO = dict(aero_model=None, **OWN_WEIGHT)
OWN_ROTOR = dict(rotor_model=None, inflow_model=None, wake_model=None)
# how a lift rotor turns, is controlled and flaps in hover (run_hover)
HOVER_ROTOR = dict(spin=None, hover_control='collective', rpm_max=None, lock=None, nu_beta=None)
# the largest shaft power of the motor of one rotor [W] (None = no limit)
ROTOR_MOTOR = dict(P_max=None)
# a new ducted fan group: a round generic 90 mm fan (Docs/EDF_Integration_Plan.md), about
# 37 N for 2.3 kW at rest at sea level (eta_f 0.735)
FAN = dict(D=0.09, hub=0.4, eps=1.0, L=0.12, K=0.2, rpm=30000.0, phi=0.7, psi=0.4, mass=0.45,
           P_max=None, f_duct=None)

FUSELAGE = dict(L=2.5, D=0.3, Ln=0.4, Lt=0.9, lmb_t=0.2, N=8,
                rho_sk=1600.0, t=0.0008,
                rho_fr=1600.0, t_fr=0.003, h_fr=0.02,
                n_long=4, rho_l=1600.0, A_l=4e-5, nose='parabolic', **PLACEMENT,
                **NO_MATERIAL['body'], **OWN_WEIGHT)
FUSELAGE_KEYS = ('L', 'D', 'Ln', 'Lt', 'N', 'rho_sk', 't', 'rho_fr', 't_fr', 'h_fr',
                 'rho_l', 'A_l', 'lmb_t', 'nose', 'n_long')

# multicopter frame (MulticopterFrame.py); carbon tube arms by default
# layout      : 'even' (n_arms from angle0), 'h' (H-frame: h_length x h_width)
#               or 'custom' (arms = [(angle [deg], length [m]), ...])
# arm_length  : hub centre to motor axis [m];  angle0: first arm, from the nose [deg]
# coaxial     : two rotors per arm tip;  rotor_dz: rotor plane above (below) the arm [m]
# arm_section : 'round' or 'square' tube, outer size arm_d, wall arm_t [m]
# E_arm, sigma_arm : arm modulus and allowable stress [Pa]
# hub_d       : plate diameter (H-frame: plate length) [m];  stack_h: plate spacing [m]
# safety      : ultimate factor on the maximum thrust;  resonance: band around
#               1/rev and blade-pass where an arm frequency is flagged
FRAME = dict(x=1.2, y=0.0, z=0.1, rx=0.0, ry=0.0, rz=0.0,
             layout='even', n_arms=4, angle0=45.0, arm_length=1.0,
             coaxial=False, rotor_dz=0.08, h_length=1.6, h_width=1.6,
             arms=[(45.0, 1.0), (135.0, 1.0), (225.0, 1.0), (315.0, 1.0)],
             arm_section='round', arm_d=0.04, arm_t=0.002,
             rho_arm=1600.0, E_arm=70e9, sigma_arm=600e6,
             hub_d=0.4, plate_t=0.003, rho_plate=1600.0, stack_h=0.06,
             n_standoff=8, standoff_d=0.008, rho_standoff=2700.0,
             mount_mass=0.08, safety=1.5, resonance=0.15, **NO_MATERIAL['frame'])

AIRFOIL = dict(a0=2 * np.pi, alpha_L0=0.0, Cm0=0.0, Cl_max=1.2, tc=0.10, x_tc=0.3)
ROTOR_AIRFOIL = dict(a0=5.73, alpha_L0=-2.0, Cl_max=1.3, Cd0=0.011, Cd1=0.0, Cd2=0.6)

# control surface a new surface of each role starts with (its kind follows the
# role, AircraftStability.CONTROL_KINDS); cf = control chord / chord, span0 and
# span1 = start and end along the side's span (fractions), d_max [deg]
CONTROLS = {'wing': dict(cf=0.25, span0=0.55, span1=0.95, d_max=20.0),
            'htail': dict(cf=0.35, span0=0.0, span1=1.0, d_max=25.0),
            'vtail': dict(cf=0.35, span0=0.0, span1=1.0, d_max=25.0)}
CONTROL_LABELS = {'wing': 'Ailerons', 'htail': 'Elevator', 'vtail': 'Rudder'}

# moments of inertia typed in (None = computed, see Design/Inertia.py)
INERTIA = dict(Ixx=None, Iyy=None, Izz=None, Ixz=None)


def control_for(role):
    '''The default control surface of a role (None for an "other" surface).'''
    return dict(CONTROLS[role]) if role in CONTROLS else None


def loading_case(case, item, present=True, x=None):
    '''One row of the loading cases: point mass item in the case named case.'''
    return dict(case=case, item=item, present=bool(present), x=x)

# materials and airfoils of the default design (the same numbers as the
# densities and the airfoil parameters above, now given by name)
CARBON, ALUMINIUM = 'Carbon/epoxy woven', 'Aluminium 6061-T6'
MATERIALS = {name: dict(MAT.LIBRARY[name]) for name in (CARBON, ALUMINIUM)}
AIRFOILS = {
    'Wing airfoil':  AFL.Simple(**dict(AIRFOIL, alpha_L0=-2.0, Cm0=-0.05, Cl_max=1.4, tc=0.12),
                                note='cambered 12 % section of the main wing'),
    'Tail airfoil':  AFL.Simple(**AIRFOIL, note='symmetric 10 % section of the tail surfaces'),
    'Blade airfoil': AFL.Simple(**ROTOR_AIRFOIL, note='blade section of the lift rotors and the propeller'),
}


def new_component(group, role=None):
    '''
    Default dict of a new component: group 'surfaces', 'rotors', 'bodies' or
    'fans', with starting values that suit its role.
    '''
    base = dict(include=True, symmetric=True, parent=None)
    if group == 'surfaces':
        role = role or 'other'
        s = dict(base, role=role, **PLACEMENT, span=1.0, c_root=0.3, c_tip=0.2,
                 sweep=0.0, dihedral=0.0, twist=0.0, N=5, sections=[], structure=None,
                 airfoil=dict(AIRFOIL), airfoil_name=None, control=control_for(role), eta=None,
                 **OWN_AERO)
        if role == 'wing':
            s.update(span=2.0, c_root=0.5, c_tip=0.3, N=8, x=0.8, z=0.1,
                     airfoil=dict(AIRFOIL, alpha_L0=-2.0, Cm0=-0.05, Cl_max=1.4, tc=0.12))
        elif role == 'htail':
            s.update(span=0.5, c_root=0.3, c_tip=0.2, N=4, x=2.1)
        elif role == 'vtail':
            s.update(span=0.4, c_root=0.4, c_tip=0.2, N=4, x=2.1, rx=90.0)
        return s
    if group == 'rotors':
        role = role or 'lift'
        r = dict(base, role=role, rx=0.0, ry=0.0, rz=0.0, positions=[(1.0, 0.8, 0.2)],
                 R=0.3, rcut=0.05, N=2, c=0.045, tap=0.6, twist=-15.0, rpm=4000.0, theta=18.0,
                 mass=0.4, airfoil=dict(ROTOR_AIRFOIL), airfoil_name=None, **OWN_ROTOR, **HOVER_ROTOR, **ROTOR_MOTOR)
        if role == 'propulsion':
            r.update(ry=-90.0, positions=[(-0.05, 0.0, 0.0)], R=0.25, c=0.04, twist=-28.0,
                     rpm=5000.0, theta=36.0, mass=0.3)
        return r
    if group == 'bodies':
        return dict(base, x=0.5, y=0.6, z=0.1, rx=0.0, ry=0.0, rz=0.0,
                    L=1.5, D=0.06, Ln=0.1, Lt=0.1, lmb_t=0.5, N=3, rho_sk=1600.0, t=0.001,
                    rho_fr=1600.0, t_fr=0.002, h_fr=0.01, n_long=0, rho_l=1600.0, A_l=2e-5,
                    nose='parabolic', **NO_MATERIAL['body'], **OWN_WEIGHT)
    if group == 'fans':
        role = role or 'propulsion'
        f = dict(base, role=role, rx=0.0, ry=0.0, rz=0.0, positions=[(1.0, 0.8, 0.2)], **FAN)
        if role == 'propulsion':
            f.update(ry=-90.0, positions=[(1.8, 0.21, 0.05)])
        return f
    raise ValueError('new_component: group must be one of %s' % sorted(COMPONENT_TYPES))


def _surface(role, span, c_root, c_tip, N, x, z, airfoil, airfoil_name=None, **more):
    return dict(include=True, symmetric=True, role=role, parent=None,
                x=x, y=0.0, z=z, rx=0.0, ry=0.0, rz=0.0,
                span=span, c_root=c_root, c_tip=c_tip, sweep=0.0, dihedral=0.0, twist=0.0, N=N,
                sections=[], structure=None, airfoil=dict(AIRFOIL, **airfoil),
                airfoil_name=airfoil_name, control=control_for(role), eta=None, **OWN_AERO, **more)


# the ADAPTS lift + cruise layout. Its parts are made of the two MATERIALS
# and its surfaces and rotors use the three AIRFOILS (the 'airfoil' dict of
# each component holds the same numbers, for when it is switched back to its
# own parameters)
AIRCRAFT = {
    'design': 'fixed_wing',
    'fuselage': dict(FUSELAGE, mat_sk=CARBON, mat_fr=CARBON, mat_l=CARBON),
    'frame': dict(FRAME, mat_arm=CARBON, mat_plate=CARBON, mat_standoff=ALUMINIUM),
    'surfaces': {
        'wing':   _surface('wing', 2.5, 0.8, 0.4, 9, 0.9, 0.1,
                           dict(alpha_L0=-2.0, Cm0=-0.05, Cl_max=1.4, tc=0.12), 'Wing airfoil'),
        'h-tail': _surface('htail', 0.5, 0.5, 0.3, 4, 2.15, 0.05, {}, 'Tail airfoil'),
        'fin':    dict(_surface('vtail', 0.4, 0.5, 0.25, 4, 2.1, 0.1, {}, 'Tail airfoil'), rx=90.0),
    },
    'structure': dict(STRUCTURE, mat_sk=CARBON, mat_rib=CARBON, mat_s=ALUMINIUM, mat_beam=ALUMINIUM),
    'bodies': {},
    'rotors': {
        'lift': dict(include=True, symmetric=True, role='lift', parent=None,
                     rx=0.0, ry=0.0, rz=0.0,
                     positions=[(0.45, 0.9, 0.2), (2.0, 0.9, 0.2)],
                     R=0.38, rcut=0.06, N=2, c=0.055, tap=0.6, twist=-15.0,
                     rpm=3500.0, theta=20.0, mass=0.6, airfoil=dict(ROTOR_AIRFOIL),
                     airfoil_name='Blade airfoil', **OWN_ROTOR, **HOVER_ROTOR, **ROTOR_MOTOR),
        'prop': dict(include=True, symmetric=True, role='propulsion', parent=None,
                     rx=0.0, ry=-90.0, rz=0.0, positions=[(-0.05, 0.0, 0.0)],
                     R=0.25, rcut=0.05, N=2, c=0.04, tap=0.6, twist=-28.0,
                     rpm=5000.0, theta=36.0, mass=0.3, airfoil=dict(ROTOR_AIRFOIL),
                     airfoil_name='Blade airfoil', **OWN_ROTOR, **HOVER_ROTOR, **ROTOR_MOTOR),
    },
    'fans': {},
    # (name, mass [kg], (x, y, z) [m], useful load) in the aircraft frame
    'point_masses': [('motor',   0.8, (0.05, 0.0, 0.0), False),
                     ('battery', 3.0, (0.7, 0.0, -0.03), True),
                     ('payload', 2.0, (1.0, 0.0, -0.05), True)],
    'inertia': dict(INERTIA),
    'loading_cases': [loading_case('No payload', 'payload', present=False),
                      loading_case('Battery 0.2 m aft', 'battery', x=0.9)],
    'materials': copy.deepcopy(MATERIALS),
    'airfoils': copy.deepcopy(AIRFOILS),
}

# ------------------------------------------------------------------------------
# Solvers (aircraft['solvers'], the Solvers tab of the GUI)
# ------------------------------------------------------------------------------
WEIGHT_MODELS = {'buildup': 'Build-up (parts)', 'areal': 'Areal density'}
SCOPES = {'override': 'Global default, components may override',
          'global': 'Global only (component choices ignored)',
          'component': 'Per component only'}
SOLVER_LABELS = {'aero': 'Aerodynamics', 'weight': 'Weight', 'rotor': 'Rotor (design mode)',
                 'inflow': 'Simulator inflow', 'wake': 'Rotor wake', 'downwash': 'Tail downwash',
                 'fq_class': 'Flying qualities: class', 'fq_category': 'Flying qualities: flight phase'}
SOLVER_CHOICES = {'aero': AE.METHOD_LABELS, 'weight': WEIGHT_MODELS, 'rotor': BEM.DESIGN_MODELS,
                  'inflow': BEM.INFLOW_MODELS, 'wake': RW.WAKE_MODELS, 'downwash': STB.DOWNWASH_MODELS,
                  'fq_class': STB.CLASS_LABELS, 'fq_category': STB.CATEGORY_LABELS}
# the key of a component that holds its own choice, and the solvers of each group
SOLVER_KEYS = {'aero': 'aero_model', 'weight': 'weight_model', 'rotor': 'rotor_model',
               'inflow': 'inflow_model', 'wake': 'wake_model'}
GROUP_SOLVERS = {'fuselage': ('weight',), 'surfaces': ('aero', 'weight'), 'bodies': ('weight',),
                 'rotors': ('rotor', 'inflow', 'wake')}

# numerical resolution (the Advanced card)
# span_n             : spanwise stations of the lifting line and the semi-empirical method
# vlm_span, vlm_chord: vortex lattice panels per side, spanwise and chordwise
# nll_n, nll_iter    : nonlinear lifting line stations and Newton iterations per angle
# blade_n            : radial stations per rotor blade;  psi_steps: simulator azimuth steps
RESOLUTION = dict(span_n=50, vlm_span=20, vlm_chord=6, nll_n=40, nll_iter=60, blade_n=40,
                  psi_steps=72)
RESOLUTION_LIMITS = dict(span_n=(6, 400), vlm_span=(2, 100), vlm_chord=(1, 30), nll_n=(6, 200),
                         nll_iter=(5, 500), blade_n=(5, 400), psi_steps=(12, 720))

# scope          : 'override'  every component uses the global default unless it
#                                makes its own choice (None = the global default)
#                  'global'    every component uses the global default; the
#                                choices of the components are kept but ignored
#                  'component' every component uses its own choice; one without
#                                a choice still falls back on the global default
#                                (the GUI fills them all in when this mode is picked)
# aero, weight, rotor, inflow, wake : global default models (SOLVER_CHOICES)
# downwash       : the main wing's downwash at a horizontal tail, for the
#                  aircraft build-up and the stability: 'datcom' (with the tail's
#                  position) or 'simple' (2 CL / (pi AR)); global only
# fq_class, fq_category : the MIL-F-8785C aircraft class and flight phase
#                  category the modes are rated for (Results -> Stability)
# overlay        : the aerodynamics plots also show the other methods
# areal_surface  : default areal density of the surfaces [kg/m^2 of planform area]
# areal_body     : default areal density of the bodies [kg/m^2 of wetted area]
#                  (the multicopter frame keeps its build-up)
# fraction       : size the structure with the empty-weight fraction (see run_weight)
# empty_fraction : empty mass / take-off mass
SOLVERS = dict(scope='override', aero='lifting_line', overlay=False, weight='buildup',
               rotor='bemt_tip', inflow='drees', wake='landgrebe', downwash='datcom', fq_class='I', fq_category='B',
               areal_surface=3.0, areal_body=1.5, fraction=False, empty_fraction=0.6,
               resolution=dict(RESOLUTION))
AIRCRAFT['solvers'] = copy.deepcopy(SOLVERS)

# flight condition; alpha = (start, stop, step) [deg]
FLIGHT = dict(V=20.0, h=500.0, alpha=(-4.0, 14.0, 1.0))

# rotor analysis settings (the models and the number of blade stations are in
# the solvers of the design; a 'model', 'n' or sim 'inflow' given here forces
# that choice on every rotor group)
# trim        : lift rotors carry the total weight in hover / climb
# climb       : climb speed of the lift rotors [m/s] (propellers fly at FLIGHT['V'])
# theta_sweep : collective sweep (start, stop, step) [deg] for the curves
# simulate    : rotor group run in simulator mode (None = no simulation)
# sim         : simulator inputs; theta0 = None uses the design collective
ROTOR = dict(trim=True, climb=0.0,
             theta_sweep=(0.0, 40.0, 2.0), simulate='lift',
             sim=dict(V=15.0, alpha_s=-5.0, theta0=None, theta1s=0.0, theta1c=0.0,
                      gamma=8.0, nu_beta=1.0))

# crude rotor wake settings (RotorWake.py), every rotor group at its design point
# V, alpha_s   : edgewise flight speed [m/s] and shaft angle [deg] seen by the
#                lift rotors (V = 0: hover / climb); propellers stay axial at
#                FLIGHT['V'] as in the design mode
# turns, dpsi  : Biot-Savart wake length [rev] and wake age step [deg]
# rc0_c, a1    : tip vortex core at release / tip chord, core growth constant
# interactions : check which airframe parts sit in each rotor's wake
WAKE = dict(V=8.0, alpha_s=-3.0, turns=6.0, dpsi=10.0, rc0_c=0.05, a1=2e-4,
            interactions=True)

# ducted fan settings (run_fans; the flight condition is FLIGHT's)
# points  : points of the curves over the flight speed, from rest to zero thrust
# The curves of the Ducted fans tab (EDF.curves; phase 2 of Docs/Results_Redesign_Plan.md), per fan:
# powers  : battery powers [W] of the curves over the speed; None = 25, 50, 75, 100 % of full throttle at rest
# thrusts : thrusts [N] of the curves of the rpm; None = 25, 50, 75 % of the thrust at full throttle at rest
# V_max   : last speed of those curves [m/s]; None = where the thrust at the typed rpm falls to zero
# P_point : battery power [W] of the fan line and the velocity triangles; None = the fan at its own rpm
# eta     : motor x ESC efficiency from the battery power to the shaft power; None = the mission's
FANS = dict(points=41, powers=None, thrusts=None, V_max=None, P_point=None, eta=None)

# static stability settings (run_stability; the flight condition is FLIGHT's)
# cg_from, cg_to : the CG sweep along x, as fractions of the main wing's MAC
#                  from its leading edge; None = from 0.40 MAC ahead of the
#                  neutral point to 0.05 MAC behind it, widened to take in the
#                  design's CG and every loading case
# cg_n           : CG positions in the sweep
# V_from, V_to   : the speed sweep of the trim and the modes [m/s]; None = from
#                  1.2 x the stall speed to 1.6 x the flight speed
# V_n            : speeds in the sweep
# H              : the altitude of the climb timescale T3 = H / V [m] (the ceiling or
#                  the cruise altitude); None = the flight altitude
STABILITY = dict(cg_from=None, cg_to=None, cg_n=21, V_from=None, V_to=None, V_n=12, H=None)

# stability in hover (run_hover; the altitude is FLIGHT's)
# controller     : the attitude stabiliser: 'off', 'typed' (the gains below) or
#                  'suggested' (gains from the targets wn, zeta and tau_yaw)
# K_phi, K_theta : roll and pitch moment per angle [N m/rad];  K_p, K_q, K_r:
#                  roll, pitch and yaw moment per rate [N m s/rad]; None = 0
# wn, zeta       : target frequency [rad/s] and damping of the attitude
# tau_yaw        : target time constant of the yaw rate [s]
# download       : the lift rotors' wakes push the surfaces below them down
# Cd_down        : drag coefficient of a surface in that flow (2.0 = a section
#                  square to the flow, as the airfoil models beyond stall)
# sweeps         : also run the four sweeps (they take most of the time)
# cg_from, cg_to : CG along x [m, aircraft frame]; None = as far as the rotors allow
# z_from, z_to   : CG height [m]; None = around the CG and the rotor plane
# h_to           : highest altitude [m]; None = 3000 or 1000 above the flight's
# climb_to       : fastest climb [m/s]; None = 5
# ..._n          : points in each sweep
HOVER = dict(controller='off', K_phi=None, K_p=None, K_theta=None, K_q=None, K_r=None, wn=4.0, zeta=0.7, tau_yaw=0.5,
             download=False, Cd_down=2.0, sweeps=True, cg_from=None, cg_to=None, cg_n=15, z_from=None, z_to=None,
             z_n=11, h_to=None, h_n=6, climb_to=None, climb_n=6)


# forward flight and transition (run_forward; the altitude is FLIGHT's; the stabiliser's
# kind, gains and targets are those of HOVER)
# attitude       : what sets the pitch attitude of a design with wing and propellers while the
#                  lift rotors turn: 'hold' (the angle of attack alpha), 'level' (as in
#                  hover) or 'power' (the lowest shaft power)
# alpha          : the angle of attack held [deg]
# control        : who balances the moments: 'blend' (from the lift rotors to the surfaces
#                  between the speeds V_0 and V_1), 'rotors' (until they stop) or 'surfaces'
#                  (first)
# V_stop         : speed the lift rotors stop at [m/s]; None = 1.2 x the stall speed, or later,
#                  when the wing can carry the weight
# V_0, V_1       : the blending [m/s]; None = half of V_stop, and V_stop
# V_to, V_n      : highest speed [m/s] (None = 1.25 x the larger of the flight speed and V_stop; at
#                  most the advance ratio 0.35 without a wing) and points of the speed sweep
# wakes          : the lift rotors' wakes act on the other rotors and on the surfaces
# Cd_plate       : drag coefficient of a surface square to the flow (beyond its stall)
# gains          : suggested stabiliser gains found again at every 'speed', or those of the
#                  'hover' kept
# sweeps         : also run the sweeps, at the speed sweep_V [m/s] (None = 0.7 V_stop, or the
#                  flight speed when the lift rotors never stop)
# cg_from, cg_to : CG along x [m, aircraft frame];  h_to: highest altitude [m];
# gamma_from, gamma_to : flight path angle [deg]; None = see STB.forward_sweeps
# simulate       : also fly the transition in time, to the speed sim_V [m/s] (None = the flight
#                  speed) at sim_accel [m/s^2], sim_hold [s] there, and back
TRANSITION = dict(attitude='hold', alpha=6.0, control='blend', V_stop=None, V_0=None, V_1=None, V_to=None, V_n=14,
                  wakes=False, Cd_plate=2.0, gains='speed', sweeps=True, sweep_V=None, cg_from=None, cg_to=None, cg_n=9,
                  h_to=None, h_n=5, gamma_from=None, gamma_to=None, gamma_n=11, alpha_n=9, simulate=True, sim_V=None,
                  sim_accel=1.0, sim_hold=5.0)


# performance of a design with a main wing (run_performance)
# h              : altitude of the speeds, climb and turns [m]; None = FLIGHT's
# h_runway       : altitude of the runway [m] (take-off, landing and hover thrust)
# mu_roll, mu_brake : friction of the wheels, rolling and braking
# h_obst         : height of the obstacle to clear [m]
# t_rotate, t_free : rotation before lift-off and roll before the brakes are used [s]
# V_app, gamma_app : approach speed / stall speed, approach angle [deg]
# idle           : thrust while braking / static thrust (0 = propellers stopped, below 0 = reverse)
# roc_service    : climb rate left at the service ceiling [m/s]
# CL_to, CL_ldg  : CL_max with the take-off and the landing flaps; None = clean
# dCD_to, dCD_ldg : their extra drag coefficient (on the wing area)
# CL_ground      : lift coefficient while rolling; None = that at an angle of attack of 0
# method         : ground runs 'steps' (step by step) or 'formula' (textbook)
PERFORMANCE = dict(h=None, h_runway=0.0, mu_roll=0.04, mu_brake=0.3, h_obst=15.0, t_rotate=1.0, t_free=1.0, V_app=1.3,
                   gamma_app=3.0, idle=0.0, roc_service=0.5, CL_to=None, dCD_to=0.0, CL_ldg=None, dCD_ldg=0.0,
                   CL_ground=None, method='steps')

# the T/W against W/S chart (run_sizing); every requirement None = not used
# V_stall        : highest stall speed [m/s], with the landing flaps, on the runway
# V_cruise, h_cruise, share_cruise : cruise speed [m/s], altitude [m], and the share of the full
#                  thrust it may take
# V_max, h_max   : maximum speed [m/s], altitude [m]
# s_to, to_kind  : take-off distance [m], 'total' over the obstacle or 'ground' (SZ.DISTANCES)
# s_ldg, ldg_kind : the same for landing
# roc, h_roc, V_roc : rate of climb [m/s], altitude [m], speed [m/s] (None = the best one)
# ceiling        : service ceiling [m] (PERFORMANCE roc_service)
# n_turn, V_turn, h_turn : load factor of a sustained turn, speed (None = V_cruise), altitude
# TW_hover       : largest hover thrust of the lift rotors / weight
# AR, taper, sweep : another shape of the main wing (None = as it is), sweep [deg]
# CD0, k, CL_max, eta_prop : replace the polar and the propeller's thrust per power (None = own)
# drag_rule      : 'size' or 'constant' (SZ.DRAG_RULES);  basis: 'static' or 'own' (SZ.BASES)
# axis           : 'TW' or 'PW';  WS_min, WS_max: range of the chart [N/m^2] (None = automatic)
# WS, TW, PW     : the chosen point [N/m^2, -, W/N] (None = as suggested)
SIZING = dict(V_stall=None, V_cruise=None, h_cruise=0.0, share_cruise=0.75, V_max=None, h_max=0.0, s_to=None, to_kind='total',
              s_ldg=None, ldg_kind='total', roc=None, h_roc=0.0, V_roc=None, ceiling=None, n_turn=None, V_turn=None,
              h_turn=0.0, TW_hover=None, AR=None, taper=None, sweep=None, CD0=None, k=None, CL_max=None, eta_prop=None,
              drag_rule='size', basis='static', axis='TW', WS_min=None, WS_max=None, WS=None, TW=None, PW=None)

# resizing the design (run_resize); a target None = that part of the design stays as it is
# SM             : static margin [fraction of the MAC];  margin_at: 'design' CG or the most aft of all loading 'cases'
# V_H, V_V       : tail volume ratios;  arm: measured from the wing's 'quarter' chord or from the 'cg'
# wing           : the wing area from the point of the 'chart' (chosen, else suggested), or 'keep'
# move, mass     : what gives the margin (SZ.MOVES): the 'wing', the point 'mass' called mass, or 'both' the
#                  wing and the lift rotors, whose centre is then kept at the CG
# htail, vtail   : what gives the volume: another 'area' at the same place, or another 'arm' (SZ.TAIL_RULES)
# gives          : what gives way when the targets exclude each other: 'tails', 'margin' or 'share' (SZ.GIVES)
# conflict       : 'off' (closest design, cannot be applied), 'warn' (can be applied) or 'stop' (message only)
# fuselage       : 'keep' its length, or 'stretch' it so that it still carries the tail
# x_wing_min, x_wing_max : range of the wing's root leading edge [m];  x_tail_max: of the tails' root leading
#                  edge;  x_mass_min, x_mass_max: of the point mass (None = automatic, see Resizing/Limits.py)
# payload        : mass of the point mass 'payload' [kg]
# battery        : the point mass 'battery' is sized for the typed 'mission' (landing at its reserve), for a whole 'range' [km]
#                  (its cruise segments are stretched) or 'endurance' [min] (its loiter is stretched), or 'keep'
# C_max          : largest C-rate of the battery [1/h]
# propulsion     : 'both' (propellers for the chart and the mission, lift rotors for SIZING TW_hover), 'prop'
#                  (propellers only) or 'none' (only report)
# prop_by, lift_by : another 'radius' at the same tip speed, or another 'rpm' at the same radius
# rotor_mass     : mass of a rotor with its motor: goes with the 'power', the 'torque', from W_per_kg ('specific') or 'keep'
# rotor_rule     : 'match' the need (a rotor can shrink) or only 'grow'
# motors, motor_reserve : write the shaft power a motor needs, and this fraction more, into P_max
# R_prop_max, R_lift_max : largest radii [m] (None: the lift rotors may touch neither each other nor the fuselage)
RESIZE = dict(SM=None, V_H=None, V_V=None, arm='quarter', margin_at='design', wing='chart', move='wing', mass='battery',
              htail='area', vtail='area', gives='tails', conflict='off', fuselage='keep', x_wing_min=None, x_wing_max=None,
              x_tail_max=None, x_mass_min=None, x_mass_max=None, payload=None, battery='mission', range=None, endurance=None,
              C_max=None, propulsion='both', prop_by='radius', lift_by='radius', rotor_mass='power', W_per_kg=None,
              rotor_rule='match', motors=False, motor_reserve=0.0, R_prop_max=None, R_lift_max=None)


def segment(kind, name='', h=None, V=None, rate=None, time=None, dist=None):
    '''One mission segment (MissionPlanner.SEGMENT_TYPES); unused fields None.'''
    return dict(kind=kind, name=name, h=h, V=V, rate=rate, time=time, dist=dist)


# mission (MissionPlanner.py), battery-electric
# battery_mass : [kg]; None = the point mass called 'battery'
# e_spec       : pack specific energy [Wh/kg];  reserve: state of charge to keep at landing
# eta_motor, eta_esc : efficiencies;  P_aux: avionics + payload power [W]
# f_extra      : extra drag area in forward flight [m^2] (stopped lift rotors,
#                gear, anything not in the component list)
# h0           : altitude at the start [m]
# transition   : power of the transition segments: 'hover' (the lift rotors at hover power
#                the whole time) or 'trim' (the trims of run_forward with its settings)
# segments     : flown in order; h = end altitude [m], V [m/s], rate [m/s],
#                time [s], dist [km]; cruise / loiter with V None fly at the
#                best range / endurance speed
TRANSITION_POWER = {'hover': 'Lift rotors at hover power', 'trim': 'From the transition trims'}
MISSION = dict(battery_mass=None, e_spec=200.0, reserve=0.2, eta_motor=0.90, eta_esc=0.97,
               P_aux=40.0, f_extra=0.02, h0=0.0, transition='hover',
               segments=[segment('hover', 'Take-off hover', time=30.0),
                         segment('vclimb', 'Vertical climb', h=30.0, rate=2.0),
                         segment('transition', 'Transition', V=20.0, time=15.0),
                         segment('climb', 'Climb', h=150.0, V=20.0, rate=2.0),
                         segment('cruise', 'Cruise out', dist=8.0),
                         segment('loiter', 'Loiter', time=180.0),
                         segment('cruise', 'Cruise back', dist=8.0),
                         segment('descent', 'Descent', h=30.0, V=20.0, rate=2.0),
                         segment('transition', 'Back-transition', V=0.0, time=15.0),
                         segment('vdescent', 'Vertical descent', h=0.0, rate=1.0),
                         segment('hover', 'Landing hover', time=30.0)])

G = 9.80665
_trapz = getattr(np, "trapezoid", None) or np.trapz   # np.trapz was removed in NumPy 2.4


def _warning_text(caught):
    return ''.join('WARNING: %s\n' % w.message for w in caught)


def alpha_range(alpha):
    '''(start, stop, step) [deg] -> array including stop'''
    start, stop, step = (float(v) for v in alpha)
    if step <= 0 or stop < start:
        raise ValueError('alpha range: need step > 0 and stop >= start')
    return np.arange(start, stop + 0.5 * step, step)


# ------------------------------------------------------------------------------
# Aircraft definition: old formats, templates, geometry
# ------------------------------------------------------------------------------
def _airfoil_definition(d):
    '''
    An airfoil definition with every entry present. Simple parameters are
    checked here; a polar table is only checked when it is used (build), so
    that reading a design stays quick.
    '''
    if isinstance(d, dict) and d.get('kind') == 'table':
        out = dict(kind='table', tc=float(d.get('tc', 0.12)), x_tc=float(d.get('x_tc', 0.3)),
                   note=str(d.get('note', '')), polars=d.get('polars') or [])
        if d.get('neuralfoil'):                   # what NeuralFoil made it from (AirfoilLibrary)
            out['neuralfoil'] = d['neuralfoil']
        return out
    return AFL.normalise(d)


def upgrade(aircraft):
    '''
    A complete copy of an aircraft dict in the current format. Designs in the
    older format (surfaces with kind / S / b / lmb: 'mirrored' surfaces given
    for both sides, 'vertical' fins; rotors with axis 'up' / 'forward') are
    converted, and missing entries get their defaults (a design from before
    the material and airfoil lists has none, and every part keeps its own
    density and airfoil parameters). The input is not changed, and upgrading
    twice changes nothing.
    '''
    # (the polar tables of the airfoils are not copied: they are never edited in place)
    a = copy.deepcopy({k: v for k, v in aircraft.items() if k != 'airfoils'})
    a['airfoils'] = {str(n): _airfoil_definition(d) for n, d in (aircraft.get('airfoils') or {}).items()}
    a['materials'] = {str(n): MAT.Material(m['rho'], m.get('E'), m.get('sigma'), m.get('kind', 'other'),
                                           m.get('note', ''))
                      for n, m in (a.get('materials') or {}).items()}
    a.setdefault('design', 'fixed_wing')
    if a['design'] not in DESIGNS:
        raise ValueError('design must be one of %s' % sorted(DESIGNS))
    a['solvers'] = _solvers(a.get('solvers'))
    a['fuselage'] = {**FUSELAGE, **a.get('fuselage', {})}
    a['frame'] = {**FRAME, **a.get('frame', {})}
    a['frame']['arms'] = [tuple(float(v) for v in arm) for arm in a['frame']['arms']]
    a['structure'] = {**STRUCTURE, **a.get('structure', {})}
    for group in ('surfaces', 'bodies', 'rotors', 'fans'):
        a.setdefault(group, {})

    old = [n for n, s in a['surfaces'].items() if 'c_root' not in s]
    pairs = [n for n in old if a['surfaces'][n].get('kind', 'mirrored') == 'mirrored']
    main = max(pairs, key=lambda n: a['surfaces'][n]['S']) if pairs else None
    for name, s in a['surfaces'].items():
        if name in old:
            mirrored = s.pop('kind', 'mirrored') == 'mirrored'
            S, b, lmb = s.pop('S'), s.pop('b'), s.pop('lmb')
            if mirrored:                          # both sides -> one side
                S, b = S / 2.0, b / 2.0
            # 12 digits: a 0.5 m chord comes out as 0.5, not 0.4999999999999999
            c_root = float('%.12g' % (2.0 * S / (b * (1.0 + lmb))))
            s.update(span=b, c_root=c_root, c_tip=float('%.12g' % (lmb * c_root)), symmetric=mirrored)
            s.setdefault('rx', 0.0 if mirrored else 90.0)
            s.setdefault('role', 'wing' if name == main else ('htail' if mirrored else 'vtail'))
        # (a design from before the stability module has no control surfaces: none are added)
        for key, value in dict(include=True, symmetric=True, role='other', parent=None, **PLACEMENT,
                               sweep=0.0, dihedral=0.0, twist=0.0, N=2, structure=None,
                               airfoil_name=None, control=None, eta=None, **OWN_AERO).items():
            s.setdefault(key, value)
        if s['role'] not in SURFACE_ROLES:
            raise ValueError('surface %s: role must be one of %s' % (name, sorted(SURFACE_ROLES)))
        s['control'] = _control(name, s['control'])
        if s['eta'] is not None:
            s['eta'] = float(s['eta'])
            if not s['eta'] > 0:
                raise ValueError('surface %s: the dynamic pressure ratio eta must be positive (or blank)' % name)
        if s['structure'] is not None:
            s['structure'] = {**STRUCTURE, **s['structure']}
        s['airfoil'] = {**AIRFOIL, **s.get('airfoil', {})}
        s['sections'] = [{**dict(sweep=0.0, dihedral=0.0, twist=0.0, N=2), **k}
                         for k in (s.get('sections') or [])]
    for b in a['bodies'].values():
        for key, value in new_component('bodies').items():
            b.setdefault(key, value)
    for name, r in a['rotors'].items():
        if 'axis' in r:                           # old format: every position listed
            up = r.pop('axis') == 'up'
            r.setdefault('role', 'lift' if up else 'propulsion')
            r.setdefault('ry', 0.0 if up else -90.0)
            r.setdefault('symmetric', False)
        for key, value in dict(include=True, symmetric=True, role='lift', parent=None,
                               rx=0.0, ry=0.0, rz=0.0, airfoil_name=None, **OWN_ROTOR, **HOVER_ROTOR,
                               **ROTOR_MOTOR).items():
            r.setdefault(key, value)
        if r['role'] not in ROTOR_ROLES:
            raise ValueError('rotor %s: role must be one of %s' % (name, sorted(ROTOR_ROLES)))
        r['positions'] = [tuple(float(v) for v in p) for p in r.get('positions', [])]
        _hover_rotor(name, r)
        r['airfoil'] = {**ROTOR_AIRFOIL, **r.get('airfoil', {})}
    for name, f in a['fans'].items():
        for key, value in new_component('fans', f.get('role')).items():
            f.setdefault(key, value)
        if f['role'] not in FAN_ROLES:
            raise ValueError('fan %s: role must be one of %s' % (name, sorted(FAN_ROLES)))
        f['positions'] = [tuple(float(v) for v in p) for p in f['positions']]
        for key in EDF.KEYS:
            f[key] = float(f[key])
        for key in ('P_max', 'f_duct'):
            if f[key] is not None:
                f[key] = float(f[key])
        EDF.check(f, name)
    for group, solvers in GROUP_SOLVERS.items():
        comps = {'fuselage': a['fuselage']} if group == 'fuselage' else a[group]
        for name, comp in comps.items():
            for solver in solvers:
                own = comp.get(SOLVER_KEYS[solver])
                if own is not None and own not in SOLVER_CHOICES[solver]:
                    raise ValueError('%s: the %s model "%s" is unknown (one of %s)'
                                     % (name, SOLVER_LABELS[solver].lower(), own,
                                        ', '.join(SOLVER_CHOICES[solver])))
            if 'weight' in solvers and comp.get('areal_density') is not None:
                comp['areal_density'] = float(comp['areal_density'])
                if comp['areal_density'] <= 0:
                    raise ValueError('%s: the areal density must be positive' % name)
    # point masses: (name, mass, (x, y, z), useful load). Designs from before
    # the useful-load flag have the battery and the payload as useful load
    a['point_masses'] = [(str(pm[0]), float(pm[1]), tuple(float(v) for v in pm[2]),
                          bool(pm[3]) if len(pm) > 3 else str(pm[0]).lower() in USEFUL_NAMES)
                         for pm in a.get('point_masses', [])]
    a['inertia'] = INR.check_override({**INERTIA, **(a.get('inertia') or {})})
    a['loading_cases'] = [_loading_row(r) for r in (a.get('loading_cases') or [])]
    return a


USEFUL_NAMES = ('battery', 'payload')


def _control(name, c):
    '''A surface's control surface with every entry present and checked (None: none).'''
    if not c:
        return None
    c = {**dict(cf=0.25, span0=0.0, span1=1.0, d_max=20.0), **c}
    out = {k: float(c[k]) for k in ('cf', 'span0', 'span1', 'd_max')}
    if not 0.0 < out['cf'] <= 1.0:
        raise ValueError('surface %s: the control surface chord fraction must be above 0 and at most 1' % name)
    if not 0.0 <= out['span0'] < out['span1'] <= 1.0:
        raise ValueError('surface %s: the control surface must start and end within the span '
                         '(0 <= start < end <= 1)' % name)
    if not out['d_max'] > 0:
        raise ValueError('surface %s: the largest control deflection must be positive' % name)
    return out


def _hover_rotor(name, r):
    '''The hover and motor entries of a rotor group (HOVER_ROTOR, ROTOR_MOTOR), checked in place.'''
    if r['hover_control'] not in STB.CONTROLS_HOVER:
        raise ValueError('rotor %s: the hover control must be one of %s' % (name, ', '.join(STB.CONTROLS_HOVER)))
    for key, label in (('rpm_max', 'highest rpm'), ('lock', 'Lock number'), ('nu_beta', 'flap frequency'),
                       ('P_max', 'maximum shaft power')):
        if r[key] is not None:
            r[key] = float(r[key])
            if not r[key] > 0:
                raise ValueError('rotor %s: the %s must be positive (or blank)' % (name, label))
    if r['spin'] is not None:
        spin = [None if s is None else int(s) for s in r['spin']]
        if any(s not in (None, 1, -1) for s in spin):
            raise ValueError('rotor %s: a direction of rotation is +1 (counter-clockwise), -1 (clockwise) or None' % name)
        n = len(r['positions'])                   # (positions added since are automatic, extra entries are dropped)
        spin = (spin + [None] * n)[:n]
        r['spin'] = spin if any(s is not None for s in spin) else None


def _loading_row(r):
    '''One loading case row, checked: dict(case, item, present, x).'''
    case, item = str(r.get('case', '')).strip(), str(r.get('item', '')).strip()
    if not case or not item:
        raise ValueError('Loading cases: every row needs a case name and a point mass')
    x = r.get('x')
    return dict(case=case, item=item, present=bool(r.get('present', True)),
                x=None if x is None or (isinstance(x, str) and not x.strip()) else float(x))


def _solvers(given):
    '''The solvers dict of a design with every entry present and checked.'''
    given = dict(given or {})
    s = {**copy.deepcopy(SOLVERS), **{k: v for k, v in given.items() if k != 'resolution'}}
    s['resolution'] = {**RESOLUTION, **(given.get('resolution') or {})}
    if s['scope'] not in SCOPES:
        raise ValueError('solvers: the scope must be one of %s' % ', '.join(SCOPES))
    for solver, choices in SOLVER_CHOICES.items():
        if s[solver] not in choices:
            raise ValueError('solvers: the %s model "%s" is unknown (one of %s)'
                             % (SOLVER_LABELS[solver].lower(), s[solver], ', '.join(choices)))
    for key in ('areal_surface', 'areal_body', 'empty_fraction'):
        s[key] = float(s[key])
    if s['areal_surface'] <= 0 or s['areal_body'] <= 0:
        raise ValueError('solvers: the areal densities must be positive')
    if not 0.0 < s['empty_fraction'] < 1.0:
        raise ValueError('solvers: the empty-weight fraction must be between 0 and 1')
    s['overlay'], s['fraction'] = bool(s['overlay']), bool(s['fraction'])
    for key, (lo, hi) in RESOLUTION_LIMITS.items():
        value = s['resolution'][key]
        if float(value) != int(value) or not lo <= int(value) <= hi:
            raise ValueError('solvers: %s must be a whole number from %d to %d' % (key, lo, hi))
        s['resolution'][key] = int(value)
    return s


def model_of(aircraft, solver, comp=None):
    '''
    The model a component uses for one solver ('aero', 'weight', 'rotor',
    'inflow' or 'wake'): its own choice, unless it has none or the scope of
    the design is 'global' -- then the global default. comp None: the global
    default. aircraft must be in the current format (upgrade).
    '''
    s = aircraft['solvers']
    own = None if comp is None else comp.get(SOLVER_KEYS[solver])
    return s[solver] if own is None or s['scope'] == 'global' else own


def areal_density(aircraft, comp, kind):
    '''Areal density [kg/m^2] of a surface (kind 'surface') or a body (kind 'body'), see model_of.'''
    s = aircraft['solvers']
    own = comp.get('areal_density')
    return s['areal_' + kind] if own is None or s['scope'] == 'global' else own


def solver_table(aircraft):
    '''
    Which model every component uses: [dict(group, name, solver, own, used)]
    for every included component and every solver of its group.
    '''
    ac = upgrade(aircraft)
    rows = []
    for group, solvers in GROUP_SOLVERS.items():
        if group == 'fuselage':
            comps = {} if ac['design'] == 'multicopter' else {'fuselage': ac['fuselage']}
        else:
            comps = {n: c for n, c in ac[group].items() if c['include']}
        for name, comp in comps.items():
            for solver in solvers:
                rows.append(dict(group=group, name=name, solver=solver,
                                 own=comp.get(SOLVER_KEYS[solver]), used=model_of(ac, solver, comp)))
    return rows


def _aero_options(ac, method):
    '''Numerical resolution of an aerodynamics method (keyword arguments of SurfaceAero).'''
    r = ac['solvers']['resolution']
    if method == 'vlm':
        return dict(n_span=r['vlm_span'], n_chord=r['vlm_chord'])
    if method in AE.NONLINEAR:
        return dict(n=r['nll_n'], max_iter=r['nll_iter'])
    return dict(n=r['span_n'])


TEMPLATES = {'lift_cruise': 'Lift + cruise (ADAPTS)', 'fixed_wing': 'Fixed wing',
             'edf_jet': 'EDF jet (ducted fans)', 'quadcopter': 'Quadcopter', 'hexacopter': 'Hexacopter',
             'empty': 'Empty'}


def template(name):
    '''A fresh aircraft dict for one of the TEMPLATES.'''
    a = upgrade(AIRCRAFT)
    if name == 'lift_cruise':
        return a
    if name == 'fixed_wing':
        del a['rotors']['lift']
        return a
    if name == 'edf_jet':
        # the fixed wing with a ducted fan on either side of the rear fuselage instead of
        # the propeller and its motor in the nose
        a['rotors'] = {}
        a['fans'] = {'fan': new_component('fans', 'propulsion')}
        a['point_masses'] = [pm for pm in a['point_masses'] if pm[0] != 'motor']
        return a
    if name in ('quadcopter', 'hexacopter'):
        n = 4 if name == 'quadcopter' else 6
        a.update(design='multicopter', surfaces={}, bodies={})
        a['frame'].update(x=0.0, y=0.0, z=0.0, layout='even', n_arms=n,
                          angle0=45.0 if n == 4 else 30.0, arm_length=0.65 if n == 4 else 0.85,
                          arm_d=0.03, arm_t=0.0015, hub_d=0.3, plate_t=0.002, stack_h=0.05,
                          mount_mass=0.05, rotor_dz=0.06)
        lift = a['rotors']['lift']
        lift.update(parent='body', symmetric=False, positions=frame_rotor_positions(a), rpm=2400.0)
        a['rotors'] = {'lift': lift}
        a['point_masses'] = [('battery', 3.0, (0.0, 0.0, -0.04), True),
                             ('payload', 2.0, (0.0, 0.0, -0.10), True)]
        a['loading_cases'] = [loading_case('No payload', 'payload', present=False)]
        return a
    if name == 'empty':
        a.update(surfaces={}, bodies={}, rotors={}, point_masses=[], loading_cases=[])
        return a
    raise ValueError('template must be one of %s' % sorted(TEMPLATES))


def template_mission(name):
    '''
    Mission segments that suit a template: the default MISSION for the lift +
    cruise layout, no hover for the plain fixed wing (it starts in the
    climb), and a shorter rotor-borne flight for the multicopters.
    '''
    if name in ('fixed_wing', 'edf_jet'):
        return [segment('climb', 'Climb', h=150.0, V=20.0, rate=1.5),
                segment('cruise', 'Cruise out', dist=8.0),
                segment('loiter', 'Loiter', time=180.0),
                segment('cruise', 'Cruise back', dist=8.0),
                segment('descent', 'Descent', h=0.0, V=20.0, rate=2.0)]
    if name in ('quadcopter', 'hexacopter'):
        return [segment('hover', 'Take-off hover', time=20.0),
                segment('vclimb', 'Vertical climb', h=50.0, rate=2.0),
                segment('cruise', 'Cruise out', dist=3.0),
                segment('loiter', 'Loiter', time=120.0),
                segment('cruise', 'Cruise back', dist=3.0),
                segment('vdescent', 'Vertical descent', h=0.0, rate=1.0),
                segment('hover', 'Landing hover', time=20.0)]
    return copy.deepcopy(MISSION['segments'])


def frame_rotor_positions(aircraft):
    '''
    Rotor hub positions at the arm tips of the multicopter frame, in the
    frame's own axes: for a rotor group with parent 'body' (it then follows
    the frame), symmetric = False (every position is listed).
    '''
    return [tuple(float(round(v, 9)) for v in p) for p in MF.RotorPositions(upgrade(aircraft)['frame'])]


def drawing(aircraft):
    '''Shapes of every included component for the 2D views and the 3D model (Geometry.drawables).'''
    return GEO.drawables(upgrade(aircraft))


def placements(aircraft):
    '''
    Absolute placement of every component (Geometry.transforms). Raises
    ValueError when the components cannot be placed at all: parents that
    form a loop, a parent that does not exist, a name used twice.
    '''
    return GEO.transforms(upgrade(aircraft))


def rotor_positions(aircraft, role=None):
    '''
    Hub positions [m, aircraft frame] of every included rotor, mirror images
    included: {group name: [(x, y, z), ...]}; role 'lift' or 'propulsion'
    keeps only those groups.
    '''
    ac = upgrade(aircraft)
    T = GEO.transforms(ac)
    return {name: [tuple(hub) for hub, _ in GEO.rotor_hubs(rot, T[name])]
            for name, rot in ac['rotors'].items()
            if rot['include'] and role in (None, rot['role'])}


def surface_summary(aircraft, name):
    '''
    Calculated values of a surface (Geometry.surface_totals): S, b, AR, taper
    and MAC, for both sides when it is a mirrored pair; plus pair (bool).
    '''
    ac = upgrade(aircraft)
    s = ac['surfaces'][name]
    pair = GEO.surface_pair(s, GEO.transforms(ac)[name])
    return dict(GEO.surface_totals(s, pair), pair=pair)


def reparent(aircraft, name, parent):
    '''
    Position (x, y, z) and angles (rx, ry, rz) a component needs so that it
    stays where it is when its parent becomes parent (None, 'body' or a
    component name).
    '''
    ac = upgrade(aircraft)
    T = GEO.transforms(ac)
    if parent in (None, ''):
        Rp, tp = np.eye(3), np.zeros(3)
    else:
        if parent == name or parent not in T:
            raise ValueError('"%s" cannot be the parent of "%s"' % (parent, name))
        Rp, tp = T[parent]['R'], T[parent]['t']
    return GEO.local_placement(T[name]['R'], T[name]['t'], Rp, tp)


def reparent_positions(aircraft, name, parent):
    '''
    Hub positions of a rotor group (or the fan positions of a fan group)
    expressed in the axes of a new parent (None, 'body' or a component name),
    so that the rotors stay where they are.
    '''
    ac = upgrade(aircraft)
    T = GEO.transforms(ac)
    if parent in (None, ''):
        Rp, tp = np.eye(3), np.zeros(3)
    else:
        if parent == name or parent not in T:
            raise ValueError('"%s" cannot be the parent of "%s"' % (parent, name))
        Rp, tp = T[parent]['R'], T[parent]['t']
    out = []
    group = next(g for g in POSITION_GROUPS if name in ac[g])
    for p in ac[group][name]['positions']:
        absolute = T[name]['tp'] + T[name]['Rp'] @ np.asarray(p, dtype=float)
        out.append(tuple(float(0.0 if abs(v) < 1e-9 else round(v, 9)) for v in Rp.T @ (absolute - tp)))
    return out


def component_counts(aircraft):
    '''
    How many of each component the design really has, mirror images included:
    {name: count} -- 1 or 2 for a surface or a body, the number of rotors for
    a rotor group, the number of fans for a fan group.
    '''
    ac = upgrade(aircraft)
    T = GEO.transforms(ac)
    out = {name: 2 if GEO.surface_pair(s, T[name]) else 1 for name, s in ac['surfaces'].items()}
    out.update({name: 2 if GEO.body_pair(b, T[name]) else 1 for name, b in ac['bodies'].items()})
    for group in POSITION_GROUPS:
        out.update({name: len(GEO.rotor_hubs(r, T[name])) for name, r in ac[group].items()})
    return out


def _body_kw(b):
    return {k: b[k] for k in FUSELAGE_KEYS if k in b}


def _aero_planform(s):
    p = GEO.planform(s)
    return dict(y=p['y'], c=p['c'], x_le=p['x_le'], z=p['z'], twist=p['twist'])


# ------------------------------------------------------------------------------
# Materials and airfoils of the design
# ------------------------------------------------------------------------------
def material_values(aircraft, block, kind, where=''):
    '''
    The numbers a structure block is built with: a copy of the block (kind
    'structure', 'body' or 'frame', see MATERIAL_PARTS) in which every part
    that has a material takes its density from aircraft['materials'] -- the
    frame arms also their modulus E_arm and strength sigma_arm -- and the
    mat_... keys are removed.

    Returns (block with numbers only, {part: material name, or 'own density
    ... kg/m³' for a part without one}).
    '''
    out = {k: v for k, v in block.items() if not k.startswith('mat_')}
    labels = {}
    for rho_key, (mat_key, part) in MATERIAL_PARTS[kind].items():
        name = block.get(mat_key)
        if not name:
            labels[part] = 'own density %g kg/m³' % out[rho_key]
            continue
        if name not in aircraft.get('materials', {}):
            raise ValueError('%s: the material "%s" of the %s is not in the list of materials of '
                             'this design' % (where or kind, name, part))
        m = aircraft['materials'][name]
        out[rho_key] = m['rho']
        if rho_key == 'rho_arm':
            if not m.get('E') or not m.get('sigma'):
                raise ValueError('%s: the arm material "%s" needs a modulus and a strength (the arm '
                                 'checks use them)' % (where or kind, name))
            out['E_arm'], out['sigma_arm'] = m['E'], m['sigma']
        labels[part] = name
    return out, labels


def surface_structure(aircraft, name):
    '''The structure a surface is built with (its own or the default one), see material_values.'''
    ac = upgrade(aircraft)
    return material_values(ac, ac['surfaces'][name].get('structure') or ac['structure'],
                           'structure', name)


def _named_airfoil(ac, comp, where, cache=None):
    name = comp.get('airfoil_name')
    if not name:
        return AE.Airfoil(name='own parameters', **comp['airfoil'])
    if name not in ac.get('airfoils', {}):
        raise ValueError('%s: the airfoil "%s" is not in the list of airfoils of this design'
                         % (where, name))
    if cache is None:
        cache = {}
    if name not in cache:
        try:
            cache[name] = AFL.build(ac['airfoils'][name], name)
        except (ValueError, KeyError, TypeError) as err:
            raise ValueError('airfoil "%s": %s' % (name, err))
    return cache[name]


def surface_airfoil(aircraft, name):
    '''Section data (Aerodynamics.Airfoil / AirfoilTable) of a surface: its named airfoil or its own parameters.'''
    ac = upgrade(aircraft)
    return _named_airfoil(ac, ac['surfaces'][name], name)


def rotor_airfoil(aircraft, name):
    '''Section data of the blades of a rotor group: its named airfoil or its own parameters.'''
    ac = upgrade(aircraft)
    return _named_airfoil(ac, ac['rotors'][name], 'rotor %s' % name)


def material_blocks(aircraft):
    '''
    Every block of the aircraft dict that has parts with a material:
    [(label, kind, block)] -- the blocks themselves, not copies, so a caller
    can change the mat_... keys in place (aircraft must be in the current
    format, see upgrade).
    '''
    multi = aircraft.get('design') == 'multicopter'
    out = [('frame' if multi else 'fuselage', 'frame' if multi else 'body',
            aircraft['frame'] if multi else aircraft['fuselage']),
           ('default structure', 'structure', aircraft['structure'])]
    for name, s in aircraft['surfaces'].items():
        if s.get('structure') is not None:
            out.append((name, 'structure', s['structure']))
    out += [(name, 'body', b) for name, b in aircraft['bodies'].items()]
    # the main body that is not in use keeps its allocation too
    out.append(('fuselage (not used)' if multi else 'frame (not used)', 'body' if multi else 'frame',
                aircraft['fuselage'] if multi else aircraft['frame']))
    return out


def material_use(aircraft):
    '''Where every material is used: {material name: ['wing: skin', ...]}.'''
    out = {}
    for label, kind, block in material_blocks(aircraft):
        for mat_key, part in MATERIAL_PARTS[kind].values():
            if block.get(mat_key):
                out.setdefault(block[mat_key], []).append('%s: %s' % (label, part))
    return out


def airfoil_use(aircraft):
    '''Where every airfoil is used: {airfoil name: [component names]}.'''
    out = {}
    for group in ('surfaces', 'rotors'):
        for name, comp in aircraft[group].items():
            if comp.get('airfoil_name'):
                out.setdefault(comp['airfoil_name'], []).append(name)
    return out


def airfoil_reynolds(aircraft, flight, airfoil=None):
    '''
    The Reynolds numbers the sections of a design see, for the polars made with NeuralFoil:
    {component name: (lowest, highest)} of every included surface and rotor group, or only of
    those that use the airfoil with this name.

    flight : dict(V, h)
    Surfaces: the smallest and the largest chord at V. Rotor blades: the stations from 30 % of
    the radius (or the root cutout) to the tip, at rpm, without the induced velocity; a
    propeller also has the flight speed V.
    '''
    ac = upgrade(aircraft)
    _, _, rho, mu, _ = AE.ISA(flight['h'])
    nu, out = mu / rho, {}
    for name, s in ac['surfaces'].items():
        if s['include'] and airfoil in (None, s.get('airfoil_name')):
            chords = [s['c_root'], s['c_tip']] + [k['c_tip'] for k in s['sections']]
            out[name] = (flight['V'] * min(chords) / nu, flight['V'] * max(chords) / nu)
    for name, r in ac['rotors'].items():
        if r['include'] and airfoil in (None, r.get('airfoil_name')):
            y = np.linspace(max(0.3 * r['R'], r['rcut']), r['R'], 20)
            c = r['c'] * (1.0 + (r['tap'] - 1.0) * (y - r['rcut']) / (r['R'] - r['rcut']))
            along = flight['V'] if r['role'] == 'propulsion' else 0.0
            re_ = np.hypot(r['rpm'] * 2.0 * np.pi / 60.0 * y, along) * c / nu
            out[name] = (float(re_.min()), float(re_.max()))
    return {name: v for name, v in out.items() if v[0] > 0.0}


# ------------------------------------------------------------------------------
# Weight and CG
# ------------------------------------------------------------------------------
def surface_weight(s, structure, verbose=False, parts=None):
    '''
    Mass [kg] and CG [m] (surface axes, origin at the root leading edge) of
    ONE side of a wing-like surface: one WeightEstimate.Wing panel per
    section, sheared by its sweep and dihedral and placed at its root. The
    rib at a joint between sections is counted once.

    structure : the default structure; a surface with its own uses that. The
                densities are used as numbers (material names are resolved
                by material_values / surface_structure, as run_weight does)
    parts     : a dict that receives the mass of every part of the side,
                {'skin': kg, 'ribs': kg, 'struts': kg, 'beam': kg}
    '''
    st = {k: v for k, v in (s.get('structure') or structure).items() if not k.startswith('mat_')}
    p = GEO.planform(s)
    total, moment = 0.0, np.zeros(3)
    part_mass = {}
    for k, ribs in enumerate(p['N']):
        span = p['y'][k + 1] - p['y'][k]
        ca, cb = p['c'][k], p['c'][k + 1]
        if verbose and len(p['N']) > 1:
            print('  section %d' % (k + 1))
        W, CG, masses = WE.Wing(S=0.5 * (ca + cb) * span, b=span, lmb=cb / ca, N=ribs, verbose=verbose,
                                parts=True, **st)
        for key, m in masses.items():
            part_mass[key] = part_mass.get(key, 0.0) + m
        # sweep and dihedral shear the panel: every point moves by y tan(sweep)
        # in x and y tan(dihedral) in z (masses unchanged)
        tan_s = (p['x_le'][k + 1] - p['x_le'][k]) / span
        tan_d = (p['z'][k + 1] - p['z'][k]) / span
        cg = np.array([p['x_le'][k] + CG[0] + CG[1] * tan_s, p['y'][k] + CG[1],
                       p['z'][k] + CG[2] + CG[1] * tan_d])
        if k > 0:                                 # joint rib: already in the inboard section
            w_rib = st['rho_rib'] * st['t_rib'] * st.get('Aac', 0.08) * ca ** 2
            cg_rib = np.array([p['x_le'][k] + 0.5 * ca, p['y'][k], p['z'][k]])
            cg = (W * cg - w_rib * cg_rib) / (W - w_rib)
            W -= w_rib
            part_mass['ribs'] -= w_rib
        total += W
        moment += W * cg
    if parts is not None:
        parts.update(part_mass)
    return total, moment / total


def run_weight(aircraft, verbose=False):
    '''
    Weight and CG of the whole aircraft.

    Every component is built in its own axes (one side for a wing-like
    surface), then placed with its position and rotation; symmetric
    components get their mirror image (WeightEstimate.Assemble).

    Weight models (model_of: the component's own choice or the global one)
    * 'buildup': the structure from its parts (skin, ribs, frames, ...) and
      their materials (WeightEstimate, MulticopterFrame)
    * 'areal'  : statistical; mass = areal density x area -- surfaces per
      m^2 of planform area (one side, CG at the centroid of the planform),
      bodies per m^2 of wetted area (CG at the centroid of the wetted area).
      The multicopter frame always keeps its build-up.
    Empty-weight fraction (solvers 'fraction' on): the take-off mass is
        W_TO = useful load / (1 - empty_fraction)
    with the useful load = the point masses marked useful. The rotors with
    their motors and the other point masses stay as entered; the structure
    (main body, surfaces, bodies) gets the rest of the empty mass, shared in
    proportion to the masses its models give (each component keeps its CG).
    Raises ValueError when the given items alone exceed the empty mass.

    Moments of inertia (Design/Inertia.py): every placed component's mass is
    spread over its shape (plates, shells, rods, points) about its CG, and
    summed about the aircraft CG; the typed values of aircraft['inertia']
    replace the computed ones.

    Returns
    -------
    dict: W [kg], CG [m] (aircraft frame), rows (placed components, see
          Assemble), log (breakdown text printed by the weight functions),
          inertia (Inertia.Inertia: Ixx, Iyy, Izz, Ixz [kg m^2], body axes,
          computed and typed values, by component),
          materials = dict(rows=[dict(component, part, material, mass [kg],
          mirror images included)], totals={material: mass [kg]}, largest
          first) -- the mass of every part by the material it is made of,
          models = {component: 'buildup' or 'areal'},
          fraction = None or dict(f, useful, W_TO, W_empty, given, structure
          (before scaling), k (scale factor on the structure)) [kg]
    '''
    ac = upgrade(aircraft)
    T = GEO.transforms(ac)
    use = []                                      # (component, part, material, mass)
    models = {}
    structure = []                                # names of the structure components

    def made_of(component, masses, labels, count=1):
        for part, m in masses.items():
            if m > 0:
                use.append(dict(component=component, part=part, material=labels[part],
                                mass=float(count * m)))
        print('  materials: ' + ',  '.join('%s %s' % kv for kv in labels.items()))

    def areal(component, kind, area, count, shape):
        rho_A = areal_density(ac, ac['fuselage'] if component == 'fuselage' else
                              (ac['surfaces'] if kind == 'surface' else ac['bodies'])[component], kind)
        m = rho_A * area
        print('  areal density model: %.3f kg/m^2 x %.4f m^2 of %s = %.4f kg%s'
              % (rho_A, area, shape, m, ' (each of the pair)' if count == 2 else ''))
        use.append(dict(component=component, part='structure (areal)',
                        material='areal density %g kg/m²' % rho_A, mass=float(count * m)))
        return m

    log = io.StringIO()
    with redirect_stdout(log), warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        place = dict(offset=T['body']['t'], rotation=T['body']['R'])
        if ac['design'] == 'multicopter':
            frame, labels = material_values(ac, ac['frame'], 'frame', 'frame')
            W_f, CG_f, parts = MF.Weight(frame, verbose=True)
            components = {'frame': dict(mass=W_f, cg=CG_f, **place)}
            labels['motor mounts'] = 'given mass'
            made_of('frame', {name.split(' (')[0]: m for name, m, _ in parts}, labels)
            models['frame'] = 'buildup'
            structure.append('frame')
        else:
            models['fuselage'] = model_of(ac, 'weight', ac['fuselage'])
            if models['fuselage'] == 'areal':
                print('[fuselage]')
                area, CG_f = GEO.body_wetted_centroid(ac['fuselage'])
                W_f = areal('fuselage', 'body', area, 1, 'wetted area')
            else:
                fus, labels = material_values(ac, ac['fuselage'], 'body', 'fuselage')
                W_f, CG_f, parts = WE.Fuselage(verbose=True, parts=True, **_body_kw(fus))
                made_of('fuselage', parts, labels)
            components = {'fuselage': dict(mass=W_f, cg=CG_f, **place)}
            structure.append('fuselage')

        for name, s in ac['surfaces'].items():
            if not s['include']:
                continue
            print('\n[%s]' % name)
            pair = GEO.surface_pair(s, T[name])
            models[name] = model_of(ac, 'weight', s)
            if models[name] == 'areal':
                area, CG = GEO.planform_centroid(s)
                W = areal(name, 'surface', area, 2 if pair else 1, 'planform area (one side)')
            else:
                st, labels = material_values(ac, s.get('structure') or ac['structure'], 'structure', name)
                parts = {}
                W, CG = surface_weight(dict(s, structure=None), st, verbose=True, parts=parts)
                made_of(name, parts, labels, 2 if pair else 1)
            components[name] = dict(mass=W, cg=CG, offset=T[name]['t'], rotation=T[name]['R'],
                                    mirror=pair)
            structure.append(name)

        for name, b in ac['bodies'].items():
            if not b['include']:
                continue
            print('\n[%s]' % name)
            pair = GEO.body_pair(b, T[name])
            models[name] = model_of(ac, 'weight', b)
            if models[name] == 'areal':
                area, CG = GEO.body_wetted_centroid(b)
                W = areal(name, 'body', area, 2 if pair else 1, 'wetted area')
            else:
                body, labels = material_values(ac, b, 'body', name)
                W, CG, parts = WE.Fuselage(verbose=True, parts=True, **_body_kw(body))
                made_of(name, parts, labels, 2 if pair else 1)
            components[name] = dict(mass=W, cg=CG, offset=T[name]['t'], rotation=T[name]['R'],
                                    mirror=pair)
            structure.append(name)

        # every rotor (with its motor) is a point mass at its hub
        given = 0.0
        for name, rot in ac['rotors'].items():
            if rot['include']:
                hubs = GEO.rotor_hubs(rot, T[name])
                for i, (hub, _) in enumerate(hubs):
                    components['%s #%d' % (name, i + 1)] = (rot['mass'], hub)
                if hubs and rot['mass'] > 0:
                    use.append(dict(component=name, part='rotors with motors', material='given mass',
                                    mass=rot['mass'] * len(hubs)))
                given += rot['mass'] * len(hubs)
        # and every ducted fan unit (fan, motor, duct) at the middle of its duct
        for name, fan in ac['fans'].items():
            if fan['include']:
                hubs = GEO.rotor_hubs(fan, T[name])
                for i, (hub, _) in enumerate(hubs):
                    components['%s #%d' % (name, i + 1)] = (fan['mass'], hub)
                if hubs and fan['mass'] > 0:
                    use.append(dict(component=name, part='ducted fan units', material='given mass',
                                    mass=fan['mass'] * len(hubs)))
                given += fan['mass'] * len(hubs)

        useful = 0.0
        for name, m, p, is_useful in ac['point_masses']:
            if name in components:
                raise ValueError('Point mass name "%s" is already used by a '
                                 'component; please rename it' % name)
            components[name] = (m, p)
            if m > 0:
                use.append(dict(component=name, part='useful load' if is_useful else 'point mass',
                                material='given mass', mass=m))
            if is_useful:
                useful += m
            else:
                given += m

        fraction = None
        if ac['solvers']['fraction']:
            fraction = _empty_fraction(ac, components, structure, use, useful, given)

        print()
        W, CG, rows = WE.Assemble(components, verbose=True, breakdown=True)

        totals = {}
        for u in use:
            totals[u['material']] = totals.get(u['material'], 0.0) + u['mass']
        totals = dict(sorted(totals.items(), key=lambda kv: -kv[1]))
        print('\nMass by material')
        for material, m in totals.items():
            print('  %-28s %9.4f kg (%5.1f%%)' % (material, m, 100.0 * m / W))

        inertia = INR.Inertia(ac, T, dict(W=W, CG=CG, rows=rows))
        print('\n' + '\n'.join(INR.inertia_text(inertia)))

    text = log.getvalue() + _warning_text(caught)
    if verbose:
        print(text, end='')
    return dict(W=W, CG=CG, rows=rows, log=text, materials=dict(rows=use, totals=totals),
                models=models, fraction=fraction, inertia=inertia)


def _structure_mass(entry):
    '''mass of a structure component, mirror image included'''
    return entry['mass'] * (2.0 if entry.get('mirror') else 1.0)


def _empty_fraction(ac, components, structure, use, useful, given):
    '''
    Scale the structure so the aircraft meets the empty-weight fraction (see
    run_weight). Changes components and the material rows in place and
    returns the summary dict.
    '''
    f = ac['solvers']['empty_fraction']
    if useful <= 0:
        raise ValueError('Empty-weight fraction: there is no useful load. Tick "Useful load" for '
                         'the battery and payload point masses (or switch the fraction off)')
    W_TO = useful / (1.0 - f)
    W_empty = W_TO - useful
    built = sum(_structure_mass(components[n]) for n in structure)
    if given > W_empty:
        raise ValueError('Empty-weight fraction: the rotors and the point masses that are not useful '
                         'load (%.3f kg) already exceed the empty mass %.3f kg (= %.2f x the take-off '
                         'mass %.3f kg); raise the fraction or lighten them' % (given, W_empty, f, W_TO))
    if built <= 0:
        raise ValueError('Empty-weight fraction: the design has no structure to size')
    k = (W_empty - given) / built
    for n in structure:
        components[n]['mass'] *= k
    for u in use:
        if u['component'] in structure:
            u['mass'] *= k
    print('\nEmpty-weight fraction %.3f: take-off mass = useful load %.4f kg / (1 - %.3f) = %.4f kg'
          % (f, useful, f, W_TO))
    print('  empty mass %.4f kg = rotors and other point masses %.4f kg + structure %.4f kg'
          % (W_empty, given, W_empty - given))
    print('  the structure (%s) is scaled by %.4f from %.4f kg, in proportion to the masses of its models'
          % (', '.join(structure), k, built))
    return dict(f=f, useful=useful, W_TO=W_TO, W_empty=W_empty, given=given, structure=built, k=k)


# ------------------------------------------------------------------------------
# Aerodynamics
# ------------------------------------------------------------------------------
def _drag_areas(ac, T, V, h):
    '''zero-lift drag area [m^2] of the main body and the extra bodies: {name: f}'''
    out = {}
    if ac['design'] == 'multicopter':
        out['frame'] = MF.DragArea(ac['frame'])[0]
    else:
        fus = ac['fuselage']
        out['fuselage'] = AE.BodyDrag(fus['L'], fus['D'], GEO.body_wetted_area(fus), V, h)
    for name, b in ac['bodies'].items():
        if b['include']:
            out[name] = (AE.BodyDrag(b['L'], b['D'], GEO.body_wetted_area(b), V, h)
                         * (2.0 if GEO.body_pair(b, T[name]) else 1.0))
    return out


def _duct_areas(ac, T, V, h):
    '''zero-lift drag area [m^2] of the outside of the ducts of every included fan group: {name: f of all its fans}'''
    _, _, rho, mu, a_sound = AE.ISA(h)
    return {name: len(GEO.rotor_hubs(fan, T[name])) * EDF.duct_area(fan, V, rho, mu, a_sound)
            for name, fan in ac['fans'].items() if fan['include'] and fan['positions']}


def surface_solve(ac, p, alpha, V, h, airfoil, method, grid=False, cache=None):
    '''
    SurfaceAero with the numerical resolution of the design. grid = True for
    the nonlinear lifting line: solve on a 1 deg grid from below the given
    angles to at least 30 deg (so the stall is found) and interpolate the
    lift and drag to the given angles -- much quicker for the many uneven
    angles of the aircraft build-up. cache: a dict that keeps that grid
    solution, reused while it covers the angles asked for.
    '''
    opts = _aero_options(ac, method)
    alpha = np.atleast_1d(np.asarray(alpha, dtype=float))
    if method not in AE.NONLINEAR or not grid:
        return AE.SurfaceAero(p, alpha, V, h, airfoil=airfoil, method=method, **opts)
    r = None if cache is None else cache.get('grid')
    if r is None or alpha.min() < r['alpha'][0] or alpha.max() > r['alpha'][-1]:
        lo = np.floor(alpha.min()) - 1.0
        hi = max(np.ceil(alpha.max()) + 1.0, 30.0)
        r = AE.SurfaceAero(p, np.arange(lo, hi + 0.5, 1.0), V, h, airfoil=airfoil, method=method,
                           peak=False, **opts)
        if cache is not None:
            cache['grid'] = r
    out = dict(r, alpha=alpha)
    for key in ('CL', 'CDi', 'CDp', 'CD'):
        out[key] = np.interp(alpha, r['alpha'], r[key])
    return out


def _polar(ac, T, V, h, method, alpha, foils=None, find_stall=True, grids=None):
    '''
    aircraft_polar for an upgraded aircraft with its transforms (foils: the
    airfoils already built, {airfoil name: section data}, filled as needed;
    method None: every surface uses its own model, see model_of; grids: the
    nonlinear grid solutions of this V and h, {surface: cache}, see
    surface_solve)
    '''
    foils = {} if foils is None else foils
    grids = {} if grids is None else grids
    a = np.deg2rad(alpha)
    wind = np.stack([np.cos(a), np.zeros_like(a), np.sin(a)], axis=-1)   # air velocity, aircraft axes
    items = []
    for name, s in ac['surfaces'].items():
        if not s['include']:
            continue
        R = T[name]['R']
        p = AE.Planform(**_aero_planform(s))
        pair = GEO.surface_pair(s, T[name])
        items.append(dict(name=name, role=s['role'], p=p, airfoil=_named_airfoil(ac, s, name, foils),
                          local=np.degrees(np.arctan2(wind @ R[:, 2], wind @ R[:, 0])),
                          nz=R[2, 2], area=p['S'] if pair else 0.5 * p['S'], x=T[name]['t'][0],
                          method=method or model_of(ac, 'aero', s), s=s, c4=STB.quarter_chords(s, T[name])))
    wings = [i for i in items if i['role'] == 'wing']
    ref = wings or sorted(items, key=lambda i: -i['area'])[:1]
    S_ref = sum(i['area'] for i in ref) if ref else 1.0
    parts = {}

    def solve(item, shift=0.0, eta=1.0):
        local = item['local'] - shift
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            r = surface_solve(ac, item['p'], local, V, h, item['airfoil'], item['method'], grid=True,
                              cache=grids.setdefault(item['name'], {}))
        k = item['area'] / S_ref * eta
        parts[item['name']] = dict(CL=r['CL'] * item['nz'] * k, CD=r['CD'] * k, CD0=r['CD0'] * k,
                                   local=local, alpha_stall=r['alpha_stall'], role=item['role'],
                                   method=item['method'], eta=eta)
        return r

    solved = {item['name']: solve(item) for item in wings}
    x_wing = min((i['x'] for i in wings), default=None)
    downwash = ac['solvers']['downwash']
    for item in items:
        if item['role'] != 'wing':
            behind = x_wing is not None and item['x'] > x_wing
            eps = np.zeros_like(alpha)            # downwash of the main wing(s) [deg]
            if behind and item['role'] == 'htail':
                for w in wings:
                    r = solved[w['name']]
                    l_H, h_H = STB.tail_distances(w['c4'][0], item['c4'][1])
                    deda = STB.downwash_gradient(downwash, r['CL_alpha'], w['p']['AR'], w['p']['lmb'],
                                                 np.arctan(w['p']['tan_sweep'](0.25)), w['p']['b'], l_H, h_H)
                    eps = eps + np.degrees(deda / r['CL_alpha'] * r['CL']) * w['area'] / S_ref
            solve(item, eps, STB.tail_eta(item['s'], behind))

    CL, CD = np.zeros_like(alpha), np.zeros_like(alpha)
    for part in parts.values():
        CL = CL + part['CL']
        CD = CD + part['CD']
    areas = _drag_areas(ac, T, V, h)
    areas.update(_duct_areas(ac, T, V, h))        # (the ducts of the fans, by group name)
    CD = CD + sum(areas.values()) / S_ref

    # stall: the first main wing to reach its stall angle. With linear lift
    # curves the aircraft CL there comes from the straight line through the
    # polar; when a main wing has the nonlinear lifting line the build-up is
    # evaluated at that angle (its curve bends)
    stall, CL_max = np.nan, np.nan
    for item in wings:
        loc = parts[item['name']]['local']
        if len(alpha) > 1 and loc[-1] > loc[0]:
            a_s = alpha[0] + (parts[item['name']]['alpha_stall'] - loc[0]) * (alpha[-1] - alpha[0]) / (loc[-1] - loc[0])
            stall = a_s if np.isnan(stall) else min(stall, a_s)
    curved = any(i['method'] in AE.NONLINEAR for i in wings)
    if not np.isnan(stall) and curved and find_stall:
        CL_max = float(_polar(ac, T, V, h, method, np.array([stall]), foils, find_stall=False,
                              grids=grids)['CL'][0])
    elif not np.isnan(stall) and len(alpha) > 1 and not curved:
        CL_max = float(np.polyval(np.polyfit(alpha, CL, 1), stall))
    with np.errstate(divide='ignore', invalid='ignore'):
        L_D = np.where(CD > 0, CL / CD, np.nan)
    used = sorted({i['method'] for i in items})
    return dict(alpha=alpha, CL=CL, CD=CD, L_D=L_D, S_ref=S_ref, CL_max=CL_max, alpha_stall=stall,
                parts=parts, drag_areas=areas, reference=[i['name'] for i in ref],
                winged=bool(wings), V=V, h=h,
                method=method or (used[0] if len(used) == 1 else 'mixed' if used else ac['solvers']['aero']))


def aircraft_polar(aircraft, V, h, method=None, alpha=None):
    '''
    Whole-aircraft lift and drag build-up at the speed V [m/s] and altitude
    h [m], over the aircraft angles of attack alpha [deg]. method None: every
    surface uses the aerodynamics model of the design's solvers (model_of);
    a method name forces it on every surface.

    Model assumptions
    -----------------
    * every surface is analysed on its own (Aerodynamics.SurfaceAero) at its
      local angle of attack: the aircraft angle of attack seen in the
      surface's rotated axes, so a tail set at an incidence (ry) or a canted
      surface is handled; its lift acts along its normal, so only the
      vertical part counts (a vertical fin gives none)
    * horizontal tails (role 'htail') behind the main wing sit in its
      downwash, eps = (d eps / d alpha) CL_wing / CL_alpha,wing with
      d eps / d alpha from the design's downwash model (solvers 'downwash':
      DATCOM with the tail's position, or the simple 2 CL_alpha / (pi AR))
    * every surface other than the main wing works at its dynamic pressure
      ratio eta (its own, or 0.9 behind the main wing, 1.0 otherwise); its
      lift and drag are scaled by it
    * the main body, the extra bodies and the multicopter frame add
      zero-lift drag only; no interference, no body lift, no trim
    * coefficients are based on the main wing area (role 'wing'; without one,
      on the largest surface)
    * the aircraft stalls when the first main wing reaches its stall angle;
      a surface with the nonlinear lifting line is solved on a 1 deg grid
      (see surface_solve) and its lift curve bends over at the stall

    Returns
    -------
    dict: alpha [deg], CL, CD, L_D (arrays), S_ref [m^2], CL_max and
          alpha_stall (first main wing to stall), parts {surface: dict(CL, CD
          contributions, local alpha, method)}, drag_areas {body: D/q [m^2]},
          reference (surfaces that give S_ref), winged (has a main wing),
          method (the one method of every surface, or 'mixed')
    '''
    ac = upgrade(aircraft)
    alpha = (np.arange(-8.0, 25.01, 0.5) if alpha is None
             else np.atleast_1d(np.asarray(alpha, dtype=float)))
    return _polar(ac, GEO.transforms(ac), V, h, method, alpha)


def run_aero(aircraft, flight, method=None, surfaces=None, verbose=False):
    '''
    Aerodynamics of every included surface, each on its own in its own axes
    (isolated wing), and the whole-aircraft build-up (aircraft_polar).

    A surface without a mirror image (a fin, a one-sided panel) is analysed
    as one half of a mirrored wing, i.e. with a reflection plane at its root;
    its coefficients are based on its own area.

    Parameters
    ----------
    flight   : dict(V=..., h=..., alpha=(start, stop, step))
    method   : None: every surface uses its model from the design's solvers
               (model_of); or one of Aerodynamics.METHOD_LABELS for every
               surface ('lifting_line', 'semi_empirical', 'vlm',
               'nonlinear_ll')
    surfaces : names to analyse (default: all included surfaces, and the
               aircraft build-up)

    Returns
    -------
    dict: surfaces = {name: SurfaceAero results + pair, role, area},
          aircraft = aircraft_polar results (None when surfaces is given),
          method (the one method of every surface, or 'mixed'), log (text)
    '''
    ac = upgrade(aircraft)
    T = GEO.transforms(ac)
    alpha = alpha_range(flight['alpha'])
    results, total, foils = {}, None, {}
    log = io.StringIO()
    with redirect_stdout(log), warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        for name, s in ac['surfaces'].items():
            if surfaces is not None and name not in surfaces:
                continue
            if not s['include']:
                continue
            pair = GEO.surface_pair(s, T[name])
            print('[%s]' % name)
            if not pair:
                print('  single panel: analysed with a reflection plane at its root '
                      '(S, b, L and D below are for the panel and its mirror image)')
            m = method or model_of(ac, 'aero', s)
            res = AE.SurfaceAero(AE.Planform(**_aero_planform(s)), alpha=alpha,
                                 V=flight['V'], h=flight['h'], airfoil=_named_airfoil(ac, s, name, foils),
                                 method=m, verbose=True, **_aero_options(ac, m))
            res.update(pair=pair, role=s['role'], area=res['S'] if pair else 0.5 * res['S'])
            if not pair:
                res['L'], res['D'] = 0.5 * res['L'], 0.5 * res['D']
            results[name] = res
            print()

        if surfaces is None:
            total = _polar(ac, T, flight['V'], flight['h'], method, alpha, foils)
            print('[aircraft] lift and drag build-up, reference area %.4f m^2 (%s)'
                  % (total['S_ref'], ', '.join(total['reference']) or 'no surface'))
            print('  each surface at its own local angle of attack, lift along its normal; horizontal')
            print('  tails in the wing downwash (%s); bodies add zero-lift drag; no trim'
                  % STB.DOWNWASH_MODELS[ac['solvers']['downwash']])
            etas = ['%s %.2f' % (n, p['eta']) for n, p in total['parts'].items() if p['role'] != 'wing']
            if etas:
                print('  dynamic pressure ratio eta of the other surfaces: ' + ',  '.join(etas))
            print('  zero-lift drag areas: ' + ',  '.join('%s %.5f m^2' % kv
                                                           for kv in total['drag_areas'].items()))
            if total['method'] == 'mixed':
                print('  models: ' + ',  '.join('%s %s' % (n, AE.METHOD_LABELS[p['method']])
                                                for n, p in total['parts'].items()))
            if not np.isnan(total['CL_max']):
                print('  CL_max = %.3f at alpha = %.2f deg (first main wing to stall)'
                      % (total['CL_max'], total['alpha_stall']))
            print('  %7s %8s %9s %8s' % ('alpha', 'CL', 'CD', 'L/D'))
            for i in range(alpha.size):
                print('  %7.2f %8.4f %9.5f %8.3f' % (alpha[i], total['CL'][i], total['CD'][i],
                                                     total['L_D'][i]))
            print()

    text = log.getvalue() + _warning_text(caught)
    if verbose:
        print(text, end='')
    used = sorted({r['method'] for r in results.values()})
    return dict(surfaces=results, aircraft=total, log=text,
                method=method or (used[0] if len(used) == 1 else 'mixed' if used else ac['solvers']['aero']))


# ------------------------------------------------------------------------------
# Rotors
# ------------------------------------------------------------------------------
def _rotor_speed(name, rot):
    '''Rotor speed W [rad/s] of the rotor group name; a speed of 0 rpm or less is refused.'''
    if not rot['rpm'] > 0:
        raise ValueError('rotor %s: the speed must be positive (it is %g rpm)' % (name, rot['rpm']))
    return rot['rpm'] * 2.0 * np.pi / 60.0


def run_rotor(aircraft, flight, settings=ROTOR, weight=None, verbose=False):
    '''
    Rotor performance of every included rotor group.

    Design mode (axial flow), per group:
    * lift rotors (role 'lift'): climb speed settings['climb']; with
      settings['trim'] and a weight result, the collective is trimmed so all
      lift rotors together carry the weight (W g / number of lift rotors
      each), otherwise rotor['theta'] is used
    * propellers (role 'propulsion'): flight speed FLIGHT['V'] at rotor['theta']
    * a collective sweep (settings['theta_sweep']) for the curves
    Simulator mode: group settings['simulate'] in edgewise flight with the
    settings['sim'] inputs (theta0 = None uses the design collective).
    Air density and speed of sound from ISA at flight['h'].

    Models: every group uses its design-mode model and simulator inflow from
    the design's solvers (model_of); settings['model'] or settings['sim']
    ['inflow'] force one on every group. Blade stations and azimuth steps
    come from the solvers' resolution (settings['n'] forces the stations).

    Returns
    -------
    dict: rotors = {name: dict(op=design results at the operating point,
                               sweep=dict(theta, T, P, FM, eta, CT_sigma),
                               role, axis ('up' for lift, 'forward' for
                               propulsion), count (rotors, mirror images
                               included), T_req, T_total, P_total, model)},
          sim = Simulation results or None, log (text)
    '''
    ac = upgrade(aircraft)
    T_place = GEO.transforms(ac)
    _, _, rho, mu_air, a_sound = AE.ISA(flight['h'])
    foils = {}
    rotors = {name: r for name, r in ac['rotors'].items() if r['include']}
    counts = {name: len(GEO.rotor_hubs(r, T_place[name])) for name, r in rotors.items()}
    n_lift = sum(counts[name] for name, r in rotors.items() if r['role'] == 'lift')
    res_n = ac['solvers']['resolution']
    n_blade = settings.get('n') or res_n['blade_n']
    results, sim = {}, None

    log = io.StringIO()
    with redirect_stdout(log), warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        for name, rot in rotors.items():
            count = counts[name]
            if count == 0:
                raise ValueError('rotor %s: needs at least one position' % name)
            W = _rotor_speed(name, rot)
            model = settings.get('model') or model_of(ac, 'rotor', rot)
            foil = _named_airfoil(ac, rot, 'rotor %s' % name, foils)
            blade = dict(n=n_blade, N=rot['N'], airfoil=foil,
                         c=rot['c'], twist=rot['twist'], tap=rot['tap'], R=rot['R'],
                         rcut=rot['rcut'])
            air = dict(rho=rho, a_sound=a_sound, mu_air=mu_air)
            lift = rot['role'] == 'lift'
            V = settings['climb'] if lift else flight['V']
            T_req = None
            print('[%s] %d x %s' % (name, count, 'lift rotor' if lift else 'propeller'))
            if lift and settings['trim'] and weight is not None:
                T_req = weight['W'] * G / n_lift
                print('  trimmed to carry the weight: %.2f kg x g / %d lift rotors = %.2f N each'
                      % (weight['W'], n_lift, T_req))
                op = BEM.DesignTrim(T_req, model, W, V=V, verbose=True, **air, **blade)
            else:
                op = BEM.Design(model, W, rot['theta'], V=V, verbose=True, **air, **blade)

            thetas = alpha_range(settings['theta_sweep'])
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                runs = [BEM.Design(model, W, th, V=V, **air, **blade) for th in thetas]
            sweep = {key: np.array([r[key] for r in runs])
                     for key in ('T', 'P', 'FM', 'eta', 'CT_sigma')}
            sweep['theta'] = thetas
            # blade section stall angle at the Reynolds number of 0.75 R (for the plots)
            a0, aL0, _, Cl_max = AE._section(foil, op['Re_75'])
            results[name] = dict(op=op, sweep=sweep, role=rot['role'],
                                 axis='up' if lift else 'forward', count=count,
                                 T_req=T_req, T_total=op['T'] * count, P_total=op['P'] * count,
                                 airfoil=foil['name'], alpha_stall=float(np.degrees(aL0 + Cl_max / a0)),
                                 model=model)
            if model in ('momentum', 'wip'):
                print('  NOTE: the momentum + profile power model has no blade stall, so the thrust of '
                      'the collective sweep keeps rising')
            print('  all %d: T = %.2f N   P = %.1f W\n' % (count, op['T'] * count, op['P'] * count))

        target = settings.get('simulate')
        if target is not None and target in results:
            rot, s = rotors[target], settings['sim']
            theta0 = s['theta0'] if s['theta0'] is not None else results[target]['op']['theta']
            print('[%s] simulator' % target)
            sim = BEM.Simulation(_rotor_speed(target, rot),
                                 (theta0, s['theta1s'], s['theta1c']),
                                 n=n_blade, N=rot['N'],
                                 airfoil=_named_airfoil(ac, rot, 'rotor %s' % target, foils),
                                 c=rot['c'], twist=rot['twist'], tap=rot['tap'], R=rot['R'],
                                 rcut=rot['rcut'], V=s['V'], alpha_s=s['alpha_s'],
                                 rho=rho, a_sound=a_sound,
                                 inflow=s.get('inflow') or model_of(ac, 'inflow', rot),
                                 gamma=s['gamma'], nu_beta=s['nu_beta'], n_psi=res_n['psi_steps'],
                                 verbose=True, mu_air=mu_air)
            sim['rotor'] = target
            print()

    text = log.getvalue() + _warning_text(caught)
    if verbose:
        print(text, end='')
    return dict(rotors=results, sim=sim, log=text)


# ------------------------------------------------------------------------------
# Rotor wake
# ------------------------------------------------------------------------------
def _wake_targets(ac, T):
    '''
    Sample points of the airframe parts a rotor wake can hit:
    [(name, points (P, 3), owner)] -- owner = (rotor group, index) for rotor
    disks (so a rotor is not checked against itself), else None.
    '''
    targets = []
    if ac['design'] == 'multicopter':
        plates, tubes, _ = GEO.frame_shapes(ac['frame'], T['body'])
        pts = [T['body']['t']] + [a + f * (b - a) for a, b in tubes for f in (0.25, 0.5, 0.75, 1.0)]
        targets.append(('frame', np.array(pts), None))
    else:
        targets.append(('fuselage (axis)', GEO.body_axis(ac['fuselage'], T['body'], 40), None))
    for name, s in ac['surfaces'].items():
        if not s['include']:
            continue
        pts = GEO.surface_points(s, T[name])
        if GEO.surface_pair(s, T[name]):
            targets.append(('%s (R)' % name, pts, None))
            targets.append(('%s (L)' % name, GEO.mirror(pts), None))
        else:
            targets.append((name, pts, None))
    for name, b in ac['bodies'].items():
        if not b['include']:
            continue
        pts = GEO.body_axis(b, T[name], 20)
        if GEO.body_pair(b, T[name]):
            targets.append(('%s (R)' % name, pts, None))
            targets.append(('%s (L)' % name, GEO.mirror(pts), None))
        else:
            targets.append((name, pts, None))
    rr, tt = np.meshgrid([0.3, 0.6, 0.9], np.linspace(0.0, 2.0 * np.pi, 12, endpoint=False))
    rr, tt = rr.ravel(), tt.ravel()
    for name, rot in ac['rotors'].items():
        if not rot['include']:
            continue
        for i, (hub, axis) in enumerate(GEO.rotor_hubs(rot, T[name])):
            B = GEO.hub_basis(axis)
            pts = hub + rot['R'] * (np.outer(rr * np.cos(tt), B[:, 0]) + np.outer(rr * np.sin(tt), B[:, 1]))
            targets.append(('%s #%d disk' % (name, i + 1), pts, (name, i)))
    return targets


def _wake_interactions(results, targets):
    '''
    The airframe parts inside the wake tubes of the rotors: results of run_wake ({group: dict(wake, copies (hub, basis),
    role)}), targets of _wake_targets -> its 'interactions'.
    '''
    inter = []
    for name, res in results.items():
        wake = res['wake']
        for i, copy_ in enumerate(res['copies']):
            hub, B = np.asarray(copy_['hub']), copy_['basis']
            for target, pts, owner in targets:
                if owner == (name, i):
                    continue
                q = (pts - hub) @ B               # aircraft frame -> this rotor's hub frame
                inside, age, _ = RW.InWake(wake, q)
                if not np.any(inside):
                    continue
                w = RW.TubeVelocity(wake, age[inside])
                inter.append(dict(source='%s #%d' % (name, i + 1), target=target,
                                  fraction=float(np.mean(inside)),
                                  depth=float(-np.mean(q[inside, 2])),
                                  age=float(np.mean(age[inside])) / (2.0 * np.pi),
                                  w=float(np.mean(w)),
                                  direction='down' if res['role'] == 'lift' else 'aft'))
    return inter


def run_wake(aircraft, flight, settings=WAKE, rotor=None, weight=None, verbose=False):
    '''
    Crude wake analysis of every included rotor group (RotorWake.py), at the
    design point of run_rotor (its thrust distribution gives the tip vortex
    strength). Lift rotors see the edgewise speed settings['V'] at the shaft
    angle settings['alpha_s'] on top of their design climb speed; propellers
    stay axial at their design flight speed.

    Every rotor has its own hub frame (Geometry.hub_basis): z along its
    thrust axis, x aft in the disk plane. Every group uses the wake model of
    the design's solvers (model_of; settings['model'] forces one on all).

    rotor : run_rotor results (computed here, with ROTOR, if None)

    Returns
    -------
    dict: rotors = {name: dict(wake=PrescribedWake, disk=DiskInflow, bvi=BVIMap,
                               op=design results, role, axis, V, alpha_s,
                               copies=[dict(hub, basis, filaments [m, aircraft
                                            frame], edges=(front, back) [m])])},
          interactions = [dict(source, target, fraction, depth [m], age [rev],
                               w [m/s], direction)],
          log (text)
    '''
    ac = upgrade(aircraft)
    T = GEO.transforms(ac)
    if rotor is None:
        rotor = run_rotor(ac, flight, ROTOR, weight=weight)
    _, _, rho, mu_air, _ = AE.ISA(flight['h'])
    nu = mu_air / rho
    results, inter = {}, []

    log = io.StringIO()
    with redirect_stdout(log), warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        for name, res in rotor['rotors'].items():
            if name not in ac['rotors']:
                continue
            rot, op = ac['rotors'][name], res['op']
            lift = rot['role'] == 'lift'
            W = _rotor_speed(name, rot)
            WR = W * rot['R']
            if lift:
                V, a_s = settings['V'], settings['alpha_s']
                mu = V * np.cos(np.deg2rad(a_s)) / WR
                lam_fs = op['lam_c'] - V * np.sin(np.deg2rad(a_s)) / WR
            else:
                V, a_s, mu, lam_fs = op['V'], -90.0, 0.0, op['lam_c']
            print('[%s] %s, %s' % (name, 'lift rotor' if lift else 'propeller',
                                   'edgewise V = %g m/s, shaft angle %g deg' % (V, a_s)
                                   if lift and V > 0 else 'axial flow, V = %g m/s' % op['V']))
            if op['CT'] <= 0:
                print('  no thrust at the design point, so no tip vortex wake\n')
                continue
            model = settings.get('model') or model_of(ac, 'wake', rot)
            try:
                wake = RW.PrescribedWake(op['CT'], op['sigma'], op['x'], op['dCT'], rot['N'],
                                         rot['R'], rot['c'] * rot['tap'], rot['twist'], W,
                                         mu=mu, lam_fs=lam_fs, turns=settings['turns'],
                                         dpsi=settings['dpsi'], rc0_c=settings['rc0_c'],
                                         nu=nu, a1=settings['a1'], verbose=True, model=model)
            except ValueError as err:
                if model != 'helix':
                    raise
                print('  %s; no wake for this group\n' % err)
                continue
            disk = RW.DiskInflow(wake, op['x'][op['x'] <= 0.98], verbose=True)
            bvi = RW.BVIMap(wake, verbose=True)
            print()

            # wake of every copy in the aircraft frame, for the drawing
            F = RW.Filaments(wake) * rot['R']
            age = np.arange(0.0, 400.0, 0.05)
            r, z, xc = RW.WakePath(wake, age)
            far = (np.abs(z) * rot['R'] > 3.0) | (xc * rot['R'] > 6.0)
            if np.any(far):
                cut = int(np.argmax(far)) + 1
                r, z, xc = r[:cut], z[:cut], xc[:cut]
            copies = []
            for hub, axis in GEO.rotor_hubs(rot, T[name]):
                B = GEO.hub_basis(axis)
                edges = tuple(hub + np.stack([(xc + sign * r) * rot['R'], 0 * r, z * rot['R']],
                                             axis=-1) @ B.T for sign in (-1.0, 1.0))
                copies.append(dict(hub=tuple(hub), basis=B, filaments=hub + F @ B.T, edges=edges))
            results[name] = dict(wake=wake, disk=disk, bvi=bvi, op=op, role=rot['role'],
                                 axis='up' if lift else 'forward', V=V, alpha_s=a_s, copies=copies,
                                 model=model)

        if settings.get('interactions', True) and results:
            print('[interactions] airframe parts inside a rotor wake tube '
                  '(share of their sample points)')
            inter = _wake_interactions(results, _wake_targets(ac, T))
            for item in inter:
                print('  %-9s -> %-16s %5.1f %%   %.3f m into the wake (%.1f rev old)   '
                      'induced velocity ~ %.1f m/s %s'
                      % (item['source'], item['target'], 100.0 * item['fraction'], item['depth'],
                         item['age'], item['w'], item['direction']))
            if not inter:
                print('  none')
            print()

    text = log.getvalue() + _warning_text(caught)
    if verbose:
        print(text, end='')
    return dict(rotors=results, interactions=inter, log=text)


# ------------------------------------------------------------------------------
# Stability: static and modes (Controls/AircraftStability.py)
# ------------------------------------------------------------------------------
def loading_cases(aircraft, weight):
    '''
    Mass [kg] and CG [m] of every loading case of the design: the point masses
    of a case are taken out or moved; everything else (structure, rotors, the
    other point masses) stays where the weight build-up placed it -- a case
    does not resize the structure.

    weight : run_weight results of the design
    Returns [dict(name, W [kg], CG (3,) [m], rows (the placed components of the
    case, as run_weight's rows), changes [text], missing [point masses the
    case names that the design does not have])].
    '''
    ac = upgrade(aircraft)
    names = {pm[0] for pm in ac['point_masses']}
    cases = {}
    for row in ac['loading_cases']:
        cases.setdefault(row['case'], []).append(row)
    out = []
    for case, rows in cases.items():
        placed = [(n, float(m), np.asarray(p, dtype=float)) for n, m, p in weight['rows']]
        changes, missing = [], []
        for row in rows:
            if row['item'] not in names:
                missing.append(row['item'])
                continue
            for i, (n, m, p) in enumerate(placed):
                if n != row['item']:
                    continue
                if not row['present']:
                    placed[i] = (n, 0.0, p)
                    changes.append('%s taken out' % n)
                elif row['x'] is not None:
                    placed[i] = (n, m, np.array([row['x'], p[1], p[2]]))
                    changes.append('%s at x = %g m' % (n, row['x']))
        W = sum(m for _, m, _ in placed)
        CG = sum(m * p for _, m, p in placed) / W
        out.append(dict(name=case, W=float(W), CG=CG, rows=placed, changes=changes, missing=missing))
    return out


def with_cg(aircraft, weight, x=None, mass=None):
    '''
    The run_weight results of the design with its CG moved along x to x [m] and its mass made mass [kg] (None:
    as they are), for the values to try of the Stability tab (phase 3 of Docs/Results_Redesign_Plan.md): every
    component keeps its place and the mass changes in proportion; the moments of inertia are worked out again
    about the new CG (Inertia.Inertia, as for a loading case). The CG keeps its y and z.
    '''
    if x is None and mass is None:
        return weight
    ac = upgrade(aircraft)
    CG = np.array(weight['CG'], dtype=float)
    if x is not None:
        CG[0] = float(x)
    W = float(weight['W'] if mass is None else mass)
    scale = W / weight['W']
    rows = [(n, float(m) * scale, np.asarray(p, dtype=float)) for n, m, p in weight['rows']]
    return dict(weight, W=W, CG=CG, rows=rows, inertia=INR.Inertia(ac, GEO.transforms(ac), dict(W=W, CG=CG, rows=rows)))


def _stability_aero(ac, surfaces, flight, aero):
    '''SurfaceAero results of the included surfaces at the flight condition (aero: run_aero results to reuse)'''
    out, foils = {}, {}
    for name in surfaces:
        s = ac['surfaces'][name]
        if aero is not None and name in aero.get('surfaces', {}):
            out[name] = aero['surfaces'][name]
            continue
        m = model_of(ac, 'aero', s)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            out[name] = AE.SurfaceAero(AE.Planform(**_aero_planform(s)), np.array([0.0, 4.0]), flight['V'],
                                       flight['h'], airfoil=_named_airfoil(ac, s, name, foils), method=m,
                                       **_aero_options(ac, m))
    return out


def _thrust_slope(ac, rho, a_sound, mu_air, notes):
    '''
    The function static_analysis calls after the trim: d T / d V [N s/m] of
    every propeller group from its BEM model, at the collective that gives
    the trim thrust (DesignTrim at fixed rpm), by central differences over
    +-2 % of the speed. A group that cannot reach the thrust keeps its power.
    '''
    def slope(T_each, V):
        out = {}
        for name, rot in ac['rotors'].items():
            if not (rot['include'] and rot['role'] == 'propulsion'):
                continue
            W = _rotor_speed(name, rot)
            model = model_of(ac, 'rotor', rot)
            blade = dict(n=ac['solvers']['resolution']['blade_n'], N=rot['N'],
                         airfoil=_named_airfoil(ac, rot, 'rotor %s' % name), c=rot['c'], twist=rot['twist'],
                         tap=rot['tap'], R=rot['R'], rcut=rot['rcut'])
            air = dict(rho=rho, a_sound=a_sound, mu_air=mu_air)
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    op = BEM.DesignTrim(T_each, model, W, V=V, **air, **blade)
                    dV = 0.02 * V
                    up = BEM.Design(model, W, op['theta'], V=V + dV, **air, **blade)['T']
                    down = BEM.Design(model, W, op['theta'], V=V - dV, **air, **blade)['T']
                out[name] = (up - down) / (2.0 * dV)
                notes.append('propeller %s: dT/dV = %.3f N s/m from %s at the trimmed collective %.2f deg '
                             '(%d rpm, T = %.2f N each)' % (name, out[name], BEM.DESIGN_MODELS[model],
                                                           op['theta'], rot['rpm'], T_each))
            except ValueError as err:
                out[name] = None
                notes.append('propeller %s: %s; its thrust is taken to keep its power (dT/dV = -T/V)'
                             % (name, err))
        return out
    return slope


def run_stability(aircraft, flight, settings=STABILITY, weight=None, aero=None, wake=None, verbose=False):
    '''
    Stability of a fixed-wing design at the flight speed and altitude, static
    and dynamic (Stages 1 and 2 of Docs/Stability_Plan.md; the model is
    described in Controls/AircraftStability.py):
    * the stability model from every included surface's own aerodynamics
      (the run_aero results when given, otherwise SurfaceAero at the flight
      condition with each surface's model), the bodies, the propellers and
      their slipstreams (the run_wake results when given)
    * trim in level flight at the weight and CG of run_weight: angle of
      attack, elevator and thrust; the thrust's change with speed from each
      propeller group's BEM model at the trimmed collective
    * every stability derivative with its breakdown by component, the
      neutral point, static margin and manoeuvre point, the Cm-alpha and the
      lateral curves
    * a CG sweep (settings cg_from, cg_to, cg_n) with the loading cases, and
      the trim over a speed range (V_from, V_to, V_n), see STABILITY
    * the dynamics (Stage 2): the longitudinal and lateral state matrices
      from the derivatives, mass and moments of inertia (run_weight's; a
      loading case gets its own), the modes with their names, numbers,
      Nelson's approximations and MIL-F-8785C levels (solvers fq_class and
      fq_category), the AE341 timescales (T3 with settings H, default the
      flight altitude), the standard time responses, and every mode's root
      along the CG and speed sweeps and at every loading case

    Returns
    -------
    dict: ok (False when the design has no main wing: note says why),
          static (AircraftStability.static_analysis at the design's CG),
          sweep (cg_sweep), speed (speed_sweep), cases (loading_cases),
          dynamics (AircraftStability.dynamic_analysis), tracks = dict(cg,
          speed, cases: {mode: complex roots}), model (the stability model),
          ref, groups ({component: group}), settings (with the ranges used),
          inertia (run_weight's), V, h, notes, log (text)
    '''
    ac = upgrade(aircraft)
    T = GEO.transforms(ac)
    settings = {**STABILITY, **(settings or {})}
    if weight is None:
        weight = run_weight(ac)
    V, h = float(flight['V']), float(flight['h'])
    _, _, rho, mu_air, a_sound = AE.ISA(h)
    notes = []
    log = io.StringIO()
    with redirect_stdout(log), warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        surfaces = [n for n, s in ac['surfaces'].items() if s['include']]
        if not any(ac['surfaces'][n]['role'] == 'wing' for n in surfaces):
            note = ('No main wing (a surface with the role "Main wing"): the static stability of Stage 1 is '
                    'for fixed-wing aircraft. Hover: run_hover (Stage 3); forward flight on the lift rotors: '
                    'run_forward (Stage 4).')
            print(note)
            return dict(ok=False, note=note, inertia=weight.get('inertia'), log=log.getvalue())
        surf = _stability_aero(ac, surfaces, flight, aero)
        model = STB.aircraft_model(ac, T, surf, rho, a_sound, ac['solvers']['downwash'],
                                   _drag_areas(ac, T, V, h), wake)
        notes += model['notes']
        W_N, CG = weight['W'] * G, np.asarray(weight['CG'], dtype=float)
        res = STB.static_analysis(model, CG, W_N, V, thrust_slope=_thrust_slope(ac, rho, a_sound, mu_air, notes))
        notes += res['notes']
        ref = model['ref']

        # CG sweep (by default it also reaches the design's CG and every loading case) and loading cases
        cases = loading_cases(ac, weight)
        h_all = [res['h_cg']] + [(c['CG'][0] - ref['x_mac']) / ref['c'] for c in cases]
        lo = settings['cg_from'] if settings['cg_from'] is not None else min(res['h_n'] - 0.40, min(h_all) - 0.05)
        hi = settings['cg_to'] if settings['cg_to'] is not None else max(res['h_n'] + 0.05, max(h_all) + 0.05)
        if not hi > lo:
            raise ValueError('Stability: the CG sweep must end aft of where it starts')
        x_list = ref['x_mac'] + np.linspace(lo, hi, max(int(settings['cg_n']), 3)) * ref['c']
        for c in cases:
            if c['missing']:
                notes.append('loading case "%s": no point mass called %s in the design'
                             % (c['name'], ', '.join(c['missing'])))
        sweep = STB.cg_sweep(model, CG, W_N, V, x_list, [dict(name=c['name'], cg=c['CG'], W=c['W'] * G)
                                                       for c in cases], keep=True)

        # speed sweep
        main = max(model['wings'], key=lambda w: w['S'])
        CL_max = float(surf[main['name']]['CL_max']) * main['S'] / ref['S']
        V_stall = float(np.sqrt(2.0 * W_N / (rho * ref['S'] * CL_max))) if CL_max > 0 else 0.5 * V
        V_from = settings['V_from'] if settings['V_from'] is not None else 1.2 * V_stall
        V_to = settings['V_to'] if settings['V_to'] is not None else max(1.6 * V, V_from + 5.0)
        if not V_to > V_from > 0:
            raise ValueError('Stability: the speed sweep needs 0 < start < end')
        speed = STB.speed_sweep(model, CG, W_N, np.linspace(V_from, V_to, max(int(settings['V_n']), 3)), keep=True)
        H = settings['H'] if settings['H'] is not None else h
        used = dict(settings, cg_from=float(lo), cg_to=float(hi), V_from=float(V_from), V_to=float(V_to),
                    V_stall=V_stall, CL_max=CL_max, H=float(H))

        # dynamics: the modes at the flight condition, along the sweeps and at every loading case
        I = weight['inertia']
        sol = ac['solvers']
        dyn = STB.dynamic_analysis(model, res, weight['W'], I, sol['fq_class'], sol['fq_category'], H)
        case_I = [INR.Inertia(ac, T, dict(W=c['W'], CG=c['CG'], rows=c['rows'])) for c in cases]
        n_cg, n_v = len(sweep['points']), len(speed['points'])
        tracks = dict(cg=STB.mode_tracks(model, sweep['points'], [weight['W']] * n_cg, [I] * n_cg),
                      speed=STB.mode_tracks(model, speed['points'], [weight['W']] * n_v, [I] * n_v),
                      cases=STB.mode_tracks(model, sweep['case_points'], [c['W'] for c in cases], case_I))
        _stability_report(model, res, sweep, cases, speed, used, weight, V, h, rho, notes)
        _dynamics_report(dyn, tracks, sweep, speed, cases, used)
        _notes_report(notes)

    text = log.getvalue() + _warning_text(caught)
    if verbose:
        print(text, end='')
    return dict(ok=True, static=res, sweep=sweep, speed=speed, cases=cases, dynamics=dyn, tracks=tracks,
                model=model, ref=model['ref'], groups=STB.component_groups(model), settings=used,
                inertia=weight.get('inertia'), V=V, h=h, notes=notes, log=text)


def _root_text(lam):
    '''an eigenvalue as text (the upper half-plane member of a pair: "-0.12 ± 2.3i")'''
    lam = complex(lam)
    if np.isnan(lam.real):
        return '-'
    return '%.4g ± %.4gi' % (lam.real, abs(lam.imag)) if abs(lam.imag) > 0 else '%.4g' % lam.real


def _dynamics_report(dyn, tracks, sweep, speed, cases, used):
    '''the dynamics part of the run_stability log (printed)'''
    sm = dyn['state']
    print('[modes] at the trim; flying qualities for %s, flight phase %s (MIL-F-8785C, Nelson Tables 4.10, '
          '5.4 to 5.6)' % (STB.CLASSES[dyn['fq_class']].split(':')[0], STB.CATEGORIES[dyn['fq_category']]))
    print('  moments of inertia in stability axes: Ix %.4g, Iy %.4g, Iz %.4g, Ixz %.4g kg m^2'
          % (sm['I']['Ix'], sm['I']['Iy'], sm['I']['Iz'], sm['I']['Ixz']))
    head = '  %-24s %-20s %7s %8s %8s %9s %6s  %-20s %s' % ('mode', 'eigenvalue [1/s]', 'zeta', 'wn [r/s]',
                                                          'period', 't1/2 | t2', 'N1/2', 'Nelson approx.', 'level')
    for title, part in (('longitudinal', 'long'), ('lateral-directional', 'lat')):
        print('  ' + title)
        print(head)
        for m in dyn[part]['modes']:
            t = ('%.3g s' % m['t_half']) if m['sigma'] < 0 else ('%.3g s *' % m['t_double'])
            approx = ', '.join(_root_text(r) for r in (m['approx'] or [])[:1]) or '-'
            print('  %-24s %-20s %7.3f %8.4g %8s %9s %6s  %-20s %s'
                  % (m['name'], _root_text(m['lam']), m['zeta'], m['omega_n'],
                     '%.3g s' % m['period'] if m['pair'] else '-', t,
                     '%.2f' % m['N_half'] if m['pair'] and m['sigma'] < 0 else '-', approx,
                     STB.level_text(m['rating']['level'])))
    print('  (* time to double: an unstable mode)')
    print('  ratings:')
    for m in dyn['long']['modes'] + dyn['lat']['modes']:
        print('    %-24s %-14s %s' % (m['name'], STB.level_text(m['rating']['level']), m['rating']['text']))
    a = dyn['approximations']['phugoid (Lanchester)']['roots'][0]
    print('  Lanchester phugoid (constant thrust, no compressibility): %s, omega_n = %.4g rad/s'
          % (_root_text(a), abs(a)))
    ts = dyn['timescales']
    print('\n[timescales] AE341: T1 = sqrt(Iyy / (q S c)) = %.3g s   T2 = V / g = %.3g s   T3 = H / V = %.3g s '
          '(H = %.0f m)' % (ts['T1'], ts['T2'], ts['T3'], ts['H']))
    for mt in dyn['mode_times']:
        print('  %-24s time constant 1/|sigma| %9.3g s %s   period %s'
              % (mt['name'], mt['tau'], '(growth)' if not mt['stable'] else '        ',
                 '%.3g s' % mt['period'] if np.isfinite(mt['period']) else '-'))

    def roots(track, k):
        return ',  '.join('%s %s' % (n, _root_text(r)) for n, r in STB.roots_at(track, k))

    for title, key, label, values in (('the CG sweep', 'cg', 'x [m]', sweep['x']),
                                      ('the speed sweep', 'speed', 'V [m/s]', speed['V'])):
        print('\n[modes along %s] the root of every mode (the upper member of a pair), fastest first' % title)
        for i, v in enumerate(values):
            print('  %s %-8.4g longitudinal: %s' % (label, v, roots(tracks[key]['long'], i)))
            print('  %s %-8s lateral:      %s' % (' ' * len(label), '', roots(tracks[key]['lat'], i)))
    if cases:
        print('\n[modes at the loading cases] (each with its own mass and moments of inertia)')
        for i, c in enumerate(cases):
            print('  %-20s longitudinal: %s' % (c['name'][:20], roots(tracks['cases']['long'], i)))
            print('  %-20s lateral:      %s' % ('', roots(tracks['cases']['lat'], i)))
    print()


def _stability_report(model, res, sweep, cases, speed, used, weight, V, h, rho, notes):
    '''the run_stability log (printed)'''
    ref, tr = model['ref'], res['trim']
    q = 0.5 * rho * V ** 2
    deg = np.degrees
    print('Static stability, fixed wing (Nelson Tables 3.3 and 3.4; the model: Controls/AircraftStability.py)')
    print('  flight V = %.2f m/s, h = %.0f m, rho = %.4f kg/m^3, q = %.2f Pa;  mass %.3f kg, CG = (%.4f, %.4f, '
          '%.4f) m' % (V, h, rho, q, weight['W'], *weight['CG']))
    print('  reference: main wing "%s", S = %.4f m^2, MAC = %.4f m (leading edge at x = %.4f m), b = %.4f m'
          % (ref['main'], ref['S'], ref['c'], ref['x_mac'], ref['b']))
    print('  downwash model: %s' % STB.DOWNWASH_MODELS[ref['downwash']])

    print('\n[surfaces]  (lift slope on its own area; each side of a pair on its own line)')
    print('  %-12s %-4s %8s %10s %9s %6s %10s %9s  %s' % ('surface', 'side', 'S [m2]', 'CLa [/rad]', 'a0 [deg]',
                                                         'eta', 'deps/dalpha', 'sidewash', 'control'))
    for k, p in enumerate(model['panels']):
        gain = [s for s in model['slipstream'] if s['panel'] == k]
        ctl = p['control']
        if p['group'] == 'wing' and 'aileron' in p['lateral']:
            a = p['lateral']['aileron']
            ctl_text = ('ailerons: chord %.2f, span %.2f to %.2f m, tau %.3f, limit %g deg'
                        % (a['cf'], a['y0'], a['y1'], a['tau'], a['d_max']))
        elif ctl:
            ctl_text = ('%s: chord %.2f, tau %.3f, K_b %.3f, limit %g deg'
                        % (ctl['kind'], ctl['cf'], ctl['tau'], ctl['Kb'], ctl['d_max']))
        else:
            ctl_text = '-'
        eta = '%.2f%s' % (p['eta'], '*' if p.get('eta_typed') is not None else '')
        print('  %-12s %-4s %8.4f %10.4f %9.3f %6s %10s %9s  %s'
              % (p['name'], p['side'] or '-', p['S'], p['a'], round(deg(p['alpha0']), 6) + 0.0, eta,
                 '%.4f' % sum(e['deda'] for e in p['eps']) if p['eps'] else '-',
                 '%.4f' % p['sidewash'] if p['sidewash'] else '-', ctl_text))
        for s in gain:
            print('  %16s in the slipstream of %s: %.0f %% of its area, w = %.2f m/s at the wake run'
                  % ('', s['source'], 100 * s['fraction'], s['w']))
    print('  (* eta typed in; otherwise 0.9 behind the main wing, 1.0 otherwise)')
    for w in model['wings']:
        lat = w['lateral']
        print('  %s lateral terms (own area and span): dihedral %.2f deg -> Cl_beta %.5f /rad, Cl_p %.4f, '
              'Cn_r (profile) %.5f, CY_p / CL %.4f' % (w['name'], deg(w['gamma']), lat['Cl_beta'], lat['Cl_p'],
                                                     lat['Cn_r'], lat['sweep_factor']))
        if 'aileron' in lat:
            print('  %s ailerons: Cl_da = %.4f /rad, K = %.3f (Cn_da = K CL Cl_da)'
                  % (w['name'], lat['aileron']['Cl_da'], lat['aileron']['K']))

    print('\n[bodies]')
    for b in model['bodies']:
        line = '  %-12s volume %.4f m^3, drag area %.5f m^2' % (b['name'], b['volume'], b['f'])
        if 'multhopp' in b:
            line += (';  Multhopp Cm0 = %.5f, Cm_alpha = %.4f /rad (k2 - k1 = %.3f, %d segments)'
                     % (b['Cm0'], b['Cm_alpha'], b['k2_k1'], len(b['multhopp']['rows'])))
        line += ';  Cn_beta = %.5f /rad (Raymer)' % b['Cn_beta']
        if b.get('Cl_beta'):
            line += ';  wing position Cl_beta = %.5f /rad (z_w = %.3f m)' % (b['Cl_beta'], b['z_w'])
        print(line)

    print('\n[propellers]')
    if not model['props']:
        print('  none (the thrust is taken to act at the CG along the flight path)')
    for pr in model['props']:
        print('  %-10s hub (%.3f, %.3f, %.3f) m, %s: d beta/d alpha = %.3f; SFF = %.0f; dT/dV = %s'
              % (pr['name'], *pr['r'], pr['where'], pr['upwash'], pr['SFF'],
                 '%.3f N s/m' % pr['dTdV'] if pr['dTdV'] is not None else 'power kept (-T/V)'))

    print('\n[trim] level flight, lift = weight, thrust = drag, no pitching moment')
    print('  alpha = %.3f deg   elevator = %s   thrust = %.2f N   CL = %.4f   CD = %.5f   L/D = %.2f'
          % (deg(tr['alpha']), '%.3f deg' % deg(tr['de']) if tr['elevator'] else 'none (no elevator)', tr['T'],
             tr['CL'], tr['CD'], tr['CL'] / tr['CD'] if tr['CD'] > 0 else np.nan))
    if not tr['elevator']:
        print('  pitching moment left over Cm = %.4f' % tr['Cm'])
        nat = res['natural']
        if nat:
            print('  without an elevator it trims at alpha = %.2f deg, CL = %.3f%s'
                  % (deg(nat['alpha']), nat['CL'], ', V = %.2f m/s' % nat['V'] if nat['V'] else ''))

    groups = ['wing', 'htail', 'vtail', 'other', 'body', 'power']
    used_groups = [g for g in groups if g in set(STB.component_groups(model).values())]
    print('\n[derivatives] stability axes, per rad (rates: p b/2V, q c/2V, r b/2V, alpha-dot c/2V); '
          'by component group')
    head = '  %-12s %10s' % ('', 'total') + ''.join(' %10s' % STB.GROUP_LABELS[g].split()[0][:10]
                                                     for g in used_groups)
    for title, names in (('longitudinal', STB.LONGITUDINAL), ('lateral-directional', STB.LATERAL)):
        print('  ' + title)
        print(head + '   meaning')
        for nm in names:
            d = res['derivatives'][nm]
            bg = STB.by_group(model, d['parts'])
            sign = STB.STABLE_SIGN.get(nm)
            flag = '' if sign is None or abs(d['total']) < 1e-9 or np.sign(d['total']) == sign else '  << sign!'
            print('  %-12s %10.4f' % (nm, d['total']) + ''.join(' %10.4f' % bg.get(g, 0.0) for g in used_groups)
                  + '   ' + STB.MEANING[nm] + flag)

    print('\n[neutral point] positions as fractions of the MAC from its leading edge (h)')
    print('  CG h = %.4f   neutral point h_n = %.4f (x = %.4f m)   static margin = %.2f %% MAC'
          % (res['h_cg'], res['h_n'], res['x_np'], 100 * res['SM']))
    print('  manoeuvre point h_m = h_n - Cm_q / (2 mu - CL_q) = %.4f (x = %.4f m), mu = %.1f   manoeuvre '
          'margin = %.2f %% MAC' % (res['h_m'], res['x_mp'], res['mu'], 100 * res['MM']))
    print('  d Cm_alpha / d h = %.4f (Nelson: CL_alpha = %.4f)' % (res['dCma_dh'],
                                                                  res['derivatives']['CL_alpha']['total']))

    print('\n[CG sweep] h from %.3f to %.3f (%d positions)' % (used['cg_from'], used['cg_to'], len(sweep['x'])))
    print('  %8s %8s %8s %9s %9s %10s %10s' % ('x [m]', 'h', 'SM [%]', 'de [deg]', 'a [deg]', 'Cm_alpha',
                                               'Cn_beta'))
    for i in range(len(sweep['x'])):
        print('  %8.4f %8.4f %8.2f %9.3f %9.3f %10.4f %10.5f'
              % (sweep['x'][i], sweep['h'][i], 100 * sweep['SM'][i], sweep['de'][i], sweep['alpha'][i],
                 sweep['Cm_alpha'][i], sweep['Cn_beta'][i]))
    if cases:
        print('\n[loading cases]')
        for c, r in zip(cases, sweep['cases']):
            print('  %-20s mass %.3f kg, CG x = %.4f m (h = %.4f): SM = %.2f %% MAC, elevator %.2f deg   (%s)'
                  % (c['name'], c['W'], c['CG'][0], r['h'], 100 * r['SM'], r['de'], '; '.join(c['changes']) or
                     'no change'))
    print('\n[speed sweep] trim from %.2f to %.2f m/s (stall about %.2f m/s at CL_max %.3f)'
          % (used['V_from'], used['V_to'], used['V_stall'], used['CL_max']))
    print('  %8s %9s %9s %8s %9s %9s' % ('V [m/s]', 'a [deg]', 'de [deg]', 'CL', 'T [N]', 'T V [W]'))
    for i in range(len(speed['V'])):
        print('  %8.2f %9.3f %9.3f %8.4f %9.2f %9.1f' % (speed['V'][i], speed['alpha'][i], speed['de'][i],
                                                          speed['CL'][i], speed['T'][i], speed['P'][i]))
    print()


def _notes_report(notes):
    if notes:
        print('NOTES')
        for n in notes:
            print('  ' + n)
        print()


# ------------------------------------------------------------------------------
# Stability in hover (Controls/HoverAnalysis)
# ------------------------------------------------------------------------------
def rotor_spins(aircraft):
    '''
    Which way every included lift rotor turns, mirror images included:
    {group: [+1 (counter-clockwise from above) or -1, ...]}, in the order of
    rotor_positions. A listed rotor turns as its group's spin says, its mirror
    image the other way; without an entry it is automatic
    (AircraftStability.spin_directions).
    '''
    ac = upgrade(aircraft)
    T = GEO.transforms(ac)
    hubs, typed, owner = [], [], []
    for name, rot in ac['rotors'].items():
        if not (rot['include'] and rot['role'] == 'lift'):
            continue
        for p, spin in zip(rot['positions'], rot['spin'] or [None] * len(rot['positions'])):
            pair = GEO.rotor_hubs(dict(rot, positions=[p]), T[name])
            for k, (hub, _) in enumerate(pair):
                hubs.append(hub)
                typed.append(None if spin is None else (spin if k == 0 else -spin))
                owner.append(name)
    out = {}
    if hubs:
        for name, s in zip(owner, STB.spin_directions(hubs, typed)[0]):
            out.setdefault(name, []).append(int(s))
    return out


def _lift_rotors(ac, T, rs, load=None):
    '''
    The lift rotors for the hover and forward-flight analyses: (rotors, groups), as
    HoverTrim.hover_trim wants them. rs: ROTOR settings (the Lock number and flap
    frequency of the groups without their own, the collective sweep); load:
    _hover_download results.
    '''
    spins, groups, rotors, foils, sim = rotor_spins(ac), {}, [], {}, rs['sim']
    for name, rot in ac['rotors'].items():
        if not (rot['include'] and rot['role'] == 'lift' and rot['positions']):
            continue
        blade = dict(n=ac['solvers']['resolution']['blade_n'], N=rot['N'],
                     airfoil=_named_airfoil(ac, rot, 'rotor %s' % name, foils), c=rot['c'], twist=rot['twist'],
                     tap=rot['tap'], R=rot['R'], rcut=rot['rcut'])
        groups[name] = STB.HoverRotor(
            name, _rotor_speed(name, rot), rot['theta'], rot['hover_control'], blade, model_of(ac, 'rotor', rot),
            model_of(ac, 'inflow', rot), gamma=rot['lock'] or sim['gamma'], nu_beta=rot['nu_beta'] or sim['nu_beta'],
            sweep=alpha_range(rs['theta_sweep']), rpm_max=rot['rpm_max'])
        for i, ((hub, axis), spin) in enumerate(zip(GEO.rotor_hubs(rot, T[name]), spins[name])):
            rotors.append(dict(name='%s #%d' % (name, i + 1), group=name, hub=hub, axis=axis, spin=spin,
                               download=(load or {}).get((name, i), [])))
    return rotors, groups


def _hover_download(ac, T, rotor, rho, mu_air, Cd, notes):
    '''
    The download of every lift rotor's hover wake on the wing-like surfaces:
    {(group, index): [(k, point)]}, k = drag / rotor thrust with
        drag = rho / 2 w^2 Cd S f n
    w: the wake velocity there (RotorWake.TubeVelocity, the group's wake model at
    V = 0), S f: the area of that side of the surface inside the wake (points
    about 0.05 R apart, each with the area around it), n: the cosine between
    the surface's normal and the thrust axis; point: the middle of that area [m].
    '''
    out, targets = {}, []
    step = 0.05 * min([r['R'] for r in ac['rotors'].values() if r['include'] and r['role'] == 'lift'] or [1.0])
    for s_name, s in ac['surfaces'].items():
        if s['include']:
            p = GEO.planform(s)
            n_span, n_chord = (int(np.clip(np.ceil(size / step), 12, 160))
                               for size in (np.max(np.diff(p['y'])), np.max(p['c'])))
            pts, area = INR.plate_cloud(s, n_span, n_chord)
            pts = T[s_name]['t'] + pts @ T[s_name]['R'].T
            normal = T[s_name]['R'] @ np.array([0.0, 0.0, 1.0])
            if GEO.surface_pair(s, T[s_name]):
                targets += [(s_name + ' (R)', pts, area, normal), (s_name + ' (L)', GEO.mirror(pts), area, GEO.mirror(normal))]
            else:
                targets.append((s_name, pts, area, normal))
    for name, res in rotor['rotors'].items():
        rot, op = ac['rotors'].get(name), res['op']
        if rot is None or rot['role'] != 'lift' or op['CT'] <= 0:
            continue
        w = WAKE
        wake = RW.PrescribedWake(op['CT'], op['sigma'], op['x'], op['dCT'], rot['N'], rot['R'],
                                 rot['c'] * rot['tap'], rot['twist'], _rotor_speed(name, rot), mu=0.0, lam_fs=op['lam_c'],
                                 turns=w['turns'], dpsi=w['dpsi'], rc0_c=w['rc0_c'], nu=mu_air / rho, a1=w['a1'],
                                 model=model_of(ac, 'wake', rot))
        for i, (hub, axis) in enumerate(GEO.rotor_hubs(rot, T[name])):
            B = GEO.hub_basis(axis)
            for target, pts, area, normal in targets:
                inside, age, _ = RW.InWake(wake, (pts - hub) @ B)
                if not np.any(inside):
                    continue
                S = area[inside]
                w2 = float(S @ RW.TubeVelocity(wake, age[inside]) ** 2 / np.sum(S))
                D = 0.5 * rho * w2 * Cd * float(np.sum(S)) * abs(float(normal @ axis))
                if D > 1e-9 * op['T']:
                    out.setdefault((name, i), []).append((D / op['T'], S @ pts[inside] / np.sum(S)))
                    notes.append('%s #%d blows on %s: %.3f m^2 of it at %.1f m/s, download %.1f %% of its thrust'
                                 % (name, i + 1, target, np.sum(S), np.sqrt(w2), 100 * D / op['T']))
    return out


def run_hover(aircraft, flight, settings=HOVER, rotor_settings=ROTOR, weight=None, rotor=None, verbose=False):
    '''
    Stability in hover of any design with lift rotors, at the flight altitude
    (Stage 3 of Docs/Stability_Plan.md; the model is described in
    Controls/AircraftStability.py): the trim of every rotor, the derivatives
    with their breakdown by effect, the modes with Padfield's approximations
    and ADS-33 levels, the commands and their authority, the stabiliser, the
    responses, and the modes against the CG, its height, the altitude and the
    climb speed. The propellers are stopped and the air is still.

    settings       : see HOVER
    rotor_settings : the Lock number and flap frequency of the simulator (for
                     the groups without their own) and the collective sweep
                     that gives the largest thrust
    rotor          : run_rotor results, for the download (computed if needed)

    Returns
    -------
    dict: ok (False: note says why), the entries of AircraftStability.
          hover_analysis, sweeps (hover_sweeps, or None), settings, inertia,
          h, notes, log (text)
    '''
    ac = upgrade(aircraft)
    T = GEO.transforms(ac)
    settings = {**HOVER, **(settings or {})}
    rs = {**ROTOR, **(rotor_settings or {})}
    if weight is None:
        weight = run_weight(ac)
    h = float(flight['h'])

    def air_at(height):
        _, _, rho, mu_air, a_sound = AE.ISA(height)
        return (rho, a_sound, mu_air)
    air = air_at(h)
    notes, log = [], io.StringIO()
    with redirect_stdout(log), warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        if not any(r['include'] and r['role'] == 'lift' and r['positions'] for r in ac['rotors'].values()):
            note = 'No lift rotors (a rotor group with the role "Lift rotor"): this design cannot hover.'
            print(note)
            return dict(ok=False, note=note, inertia=weight.get('inertia'), log=log.getvalue())
        load = {}
        if settings['download']:
            if not settings['Cd_down'] > 0:
                raise ValueError('Hover: the drag coefficient of the download must be positive')
            if rotor is None:
                rotor = run_rotor(ac, flight, dict(rs, simulate=None), weight=weight)
            load = _hover_download(ac, T, rotor, air[0], air[2], settings['Cd_down'], notes)
            if not load:
                notes.append('download: no surface lies in the wake of a lift rotor')
        rotors, groups = _lift_rotors(ac, T, rs, load)
        res = STB.hover_analysis(rotors, groups, weight['W'], weight['CG'], weight['inertia'], air, settings)
        if not res['ok']:
            note = 'The design cannot hover: %s.' % res['reason']
            print(note)
            return dict(res, note=note, inertia=weight.get('inertia'), log=log.getvalue() + _warning_text(caught))
        if abs(res['trim']['yaw_left']) > 1e-6 * weight['W'] * G:
            notes.append('the rotor torques do not cancel: %.3g N m of yaw is left over (taken out of the equations)'
                         % res['trim']['yaw_left'])
        for name, g in groups.items():
            if g.control == 'rpm' and g.rpm_max is None:
                notes.append('rotor %s: no highest rpm given, so its largest thrust is not known' % name)
        for r in res['trim']['rotors']:
            P, most = r['c']['Q'] * r['c']['W'], ac['rotors'][r['group']]['P_max']
            if most is not None and P > most * (1.0 + 1e-9):
                notes.append('%s needs %.0f W of shaft power in hover, more than the %.0f W its motor gives' % (r['name'], P, most))
        if res['fastest'] > 0.1:
            notes.append('the fastest mode is %.0f %% of the rotor speed: the blades and the inflow no longer follow '
                         'at once, so it is only a rough value' % (100 * res['fastest']))
        sweeps = None
        if settings['sweeps']:
            cases = []
            for c in loading_cases(ac, weight):
                if c['missing']:
                    notes.append('loading case "%s": no point mass called %s in the design'
                                 % (c['name'], ', '.join(c['missing'])))
                cases.append(dict(name=c['name'], mass=c['W'], cg=c['CG'],
                                  inertia=INR.Inertia(ac, T, dict(W=c['W'], CG=c['CG'], rows=c['rows']))))
            sweeps = STB.hover_sweeps(rotors, groups, weight['W'], weight['CG'], weight['inertia'], air, settings, res,
                                      h, air_at, cases)
        _hover_report(res, sweeps, groups, weight, h, air[0], settings)
        _notes_report(notes)
    text = log.getvalue() + _warning_text(caught)
    if verbose:
        print(text, end='')
    return dict(res, sweeps=sweeps, settings=settings, inertia=weight.get('inertia'), h=h, notes=notes, log=text)


def _hover_mode_lines(modes):
    '''the mode table of the hover log (printed)'''
    print('  %-22s %-20s %7s %9s %9s %11s  %-20s %s' % ('mode', 'eigenvalue [1/s]', 'zeta', 'wn [r/s]', 'period',
                                                       't1/2 | t2', 'Padfield approx.', 'level'))
    for m in modes:
        t = ('%.3g s' % m['t_half']) if m['sigma'] < 0 else (('%.3g s *' % m['t_double']) if m['sigma'] > 0 else '-')
        print('  %-22s %-20s %7.3f %9.4g %9s %11s  %-20s %s'
              % (m['name'], _root_text(m['lam']), m['zeta'], m['omega_n'], '%.3g s' % m['period'] if m['pair'] else '-',
                 t, _root_text(m['approx'][0]) if m['approx'] else '-', STB.level_text(m['rating']['level'])))


def _hover_report(res, sweeps, groups, weight, h, rho, settings):
    '''the run_hover log (printed)'''
    tr = res['trim']
    print('Stability in hover (Padfield, Helicopter Flight Dynamics; the model: Controls/AircraftStability.py)')
    print('  altitude %.0f m, rho = %.4f kg/m^3;  mass %.3f kg, CG = (%.4f, %.4f, %.4f) m' % (h, rho, weight['W'],
                                                                                          *weight['CG']))
    for name, g in groups.items():
        print('  rotor %s: trimmed with the %s; %s; Lock number %g, flap frequency %g; simulator inflow %s'
              % (name, STB.CONTROLS_HOVER[g.control].lower(), BEM.DESIGN_MODELS[g.model], g.gamma, g.nu_beta,
                 BEM.INFLOW_MODELS[g.inflow]))
    print('\n[trim] bank %.3f deg, pitch %.3f deg; total thrust / weight %.4f; largest thrust / weight %s'
          % (round(np.degrees(tr['phi']), 6) + 0.0, round(np.degrees(tr['theta']), 6) + 0.0, res['thrust_ratio'],
             '%.2f' % res['TW'] if np.isfinite(res['TW']) else 'not known'))
    print('  %-10s %4s %8s %8s %8s %9s %9s %7s %10s %8s %9s' % ('rotor', 'turn', 'x [m]', 'y [m]', 'z [m]', 'T [N]',
                                                              'Tmax [N]', 'used', 'coll [deg]', 'rpm', 'Q [N m]'))
    for r in tr['rotors']:
        known = np.isfinite(r['T_max'])
        print('  %-10s %4s %8.3f %8.3f %8.3f %9.2f %9s %7s %10.3f %8.0f %9.3f'
              % (r['name'], STB.SPIN_LABELS[r['spin']], *r['hub'], r['T'], '%.2f' % r['T_max'] if known else '-',
                 '%.0f %%' % (100 * r['T'] / r['T_max']) if known else '-', r['c']['theta'], r['c']['rpm'], r['c']['Q']))
    print('\n[rotor slopes] per rotor at the trim')
    print('  %-10s %10s %10s %10s %10s %10s %10s %10s %10s' % ('rotor', 'dT/dVz', 'dT/dcontr', 'dQ/dcontr', 'dT/dW',
                                                              'dQ/dW', 'dH/dU', 'dM/dU', 'dL/dU'))
    for r in tr['rotors']:
        c = r['c']
        print('  %-10s %10.4f %10.4f %10.5f %10.4f %10.5f %10.4f %10.4f %10.4f'
              % (r['name'], c['T_V'], c['T_c'], c['Q_c'], c['T_W'], c['Q_W'], c['H_U'], c['m_U'], c['l_U']))
    print('  (N, N m; per m/s, per deg or rpm of its control, per rad/s)')

    used = [k for k in STB.EFFECTS if any(abs(d['parts'][k]) > 1e-12 for d in res['derivatives'].values())]
    print('\n[derivatives] per unit of mass or inertia, by effect')
    print('  %-4s %11s' % ('', 'total') + ''.join(' %12s' % STB.EFFECTS[k].split()[0][:12] for k in used)
          + '   unit        meaning')
    for name, d in res['derivatives'].items():
        flag = '' if d['sign'] is None or abs(d['total']) < 1e-12 or np.sign(d['total']) == d['sign'] else '  << sign!'
        print('  %-4s %11.5f' % (name, d['total'] + 0.0) + ''.join(' %12.5f' % (d['parts'][k] + 0.0) for k in used)
              + '   %-11s %s%s' % (d['unit'], d['meaning'], flag))

    print('\n[modes] bare airframe; levels: ADS-33 as given by Padfield (piloted helicopters: a comparison for a '
          'small aircraft)')
    _hover_mode_lines(res['modes'])
    print('  (* time to double: an unstable mode)')
    print('  ratings:')
    for m in res['modes']:
        print('    %-22s %-14s %s' % (m['name'], STB.level_text(m['rating']['level']), m['rating']['text']))
    print('    %-22s %-14s %s' % ('climb', STB.level_text(res['climb']['level']), res['climb']['text']))

    print('\n[commands] the largest command of each axis alone, and its acceleration')
    for axis, unit in zip(STB.HOVER_AXES, STB.HOVER_AXIS_UNITS):
        a = res['authority'][axis]
        print('  %-6s %10.4g %-4s %10.4g %-8s %s' % (axis, a['max'], unit, a['accel'],
                                                    'm/s^2' if axis == 'lift' else 'rad/s^2', a['limited_by']))
    s = res['stabiliser']
    if s:
        g = s['gains']
        print('\n[stabiliser] %s' % STB.CONTROLLERS[s['controller']].lower())
        if s['controller'] == 'suggested':
            print('  targets: attitude %g rad/s with damping %g, yaw rate time constant %g s'
                  % (settings['wn'], settings['zeta'], settings['tau_yaw']))
        print('  roll:  %.4g N m/rad and %.4g N m s/rad;  pitch: %.4g N m/rad and %.4g N m s/rad;  yaw rate: %.4g N m s/rad'
              % (g['K_phi'], g['K_p'], g['K_theta'], g['K_q'], g['K_r']))
        print('  a rotor runs out at %.0f deg of bank error, %.0f deg of pitch error' % (s['saturates']['roll'],
                                                                                    s['saturates']['pitch']))
        if s['skipped']:
            print('  no feedback on %s: the rotors cannot command it alone' % ', '.join(s['skipped']))
        _hover_mode_lines(s['modes'])
    if sweeps:
        for key, label in STB.HOVER_SWEEPS.items():
            sw = sweeps[key]
            print('\n[modes against %s] the root of every mode (the upper member of a pair)' % label)
            for i, x in enumerate(sw['x']):
                print('  %10.4g  %s' % (x, ',  '.join('%s %s' % (n, _root_text(a[i])) for n, a in sw['tracks'].items()
                                                       if not np.isnan(a[i].real)) if sw['ok'][i] else sw['reason'][i]))
        cs = sweeps['cases']
        if cs['names']:
            print('\n[loading cases] each with its own mass and moments of inertia')
            for i, name in enumerate(cs['names']):
                print('  %-20s %.3f kg, CG x = %.4f m:  %s'
                      % (name[:20], cs['mass'][i], cs['x'][i],
                         ',  '.join('%s %s' % (n, _root_text(a[i])) for n, a in cs['tracks'].items()
                                    if not np.isnan(a[i].real)) if cs['ok'][i] else cs['reason'][i]))
    print()


# ------------------------------------------------------------------------------
# Stability in forward flight and transition (Controls/TransitionAnalysis)
# ------------------------------------------------------------------------------
_ROTOR_MAPS = {}                                  # the rotor maps made so far, for the next run


def _rotor_map(g, air):
    '''the RotorMap of a HoverRotor, kept for later runs (it holds hundreds of simulator points)'''
    key = repr((g.W, g.theta, g.control, sorted((k, repr(v)) for k, v in g.blade.items()), g.model, g.inflow, g.gamma,
                g.nu_beta, g.sweep.tolist(), g.rpm_max, air if g.tabulated else None))
    if key not in _ROTOR_MAPS:
        while len(_ROTOR_MAPS) >= 12:
            _ROTOR_MAPS.pop(next(iter(_ROTOR_MAPS)))
        _ROTOR_MAPS[key] = STB.RotorMap(g, air)
    return _ROTOR_MAPS[key]


def forward_vehicle(ac, T, flight, weight, rs, aero=None, wake=None, V_max=30.0, Cd_plate=2.0, notes=None):
    '''
    What flies in the forward-flight analysis (AircraftStability.Vehicle): the lift
    rotors, the airframe (the stability model of Stage 1 with the stall of every
    surface; only drag without a main wing) and the propellers.

    Returns dict(vehicle, model (or None), V_stall, CL_max, notes).
    '''
    notes = [] if notes is None else notes
    V, h = float(flight['V']), float(flight['h'])
    _, _, rho, mu_air, a_sound = AE.ISA(h)
    air = (rho, a_sound, mu_air)
    CG = np.asarray(weight['CG'], dtype=float)
    rotors, groups = _lift_rotors(ac, T, rs)
    for name, g in groups.items():
        if g.inflow not in STB.BATCH_INFLOW:
            notes.append('rotor %s: the %s inflow is for lightly loaded rotors; forward flight uses Drees instead'
                         % (name, BEM.INFLOW_MODELS[g.inflow]))
    lift = STB.LiftRotors(rotors, groups, CG, air, {n: _rotor_map(g, air) for n, g in groups.items()})
    surfaces = [n for n, s in ac['surfaces'].items() if s['include']]
    areas = _drag_areas(ac, T, V, h)
    model = V_stall = CL_max = None
    if any(ac['surfaces'][n]['role'] == 'wing' for n in surfaces):
        surf = _stability_aero(ac, surfaces, flight, aero)
        model = STB.aircraft_model(ac, T, surf, rho, a_sound, ac['solvers']['downwash'], areas, wake)
        notes += model['notes']
        ref, main = model['ref'], max(model['wings'], key=lambda w: w['S'])
        CL_max = float(surf[main['name']]['CL_max']) * main['S'] / ref['S']
        V_stall = float(np.sqrt(2.0 * weight['W'] * G / (rho * ref['S'] * CL_max)))
        frame = STB.WingedAirframe(model, CG, {n: float(surf[n]['CL_max']) for n in surfaces}, Cd_plate)
    else:
        items = []
        for name, f in areas.items():
            if name == 'frame':
                items.append((name, 'body', f, np.asarray(T['body']['t'], dtype=float)))
                continue
            b, Tb = (ac['fuselage'], T['body']) if name == 'fuselage' else (ac['bodies'][name], T[name])
            point = Tb['t'] + Tb['R'] @ GEO.body_wetted_centroid(b)[1]
            pair = name != 'fuselage' and GEO.body_pair(b, T[name])
            items += [(name, 'body', 0.5 * f, point), (name + ' (L)', 'body', 0.5 * f, GEO.mirror(point))] if pair else [
                (name, 'body', f, point)]
        if surfaces:
            for name, r in _stability_aero(ac, surfaces, flight, aero).items():
                s, R, t = ac['surfaces'][name], T[name]['R'], T[name]['t']
                pd = STB.planform_data(s)
                point = t + R @ np.array([r['x_ac'], pd['y_mac'], pd['z_mac']])
                f = 0.5 * float(r['S']) * float(r['CD0'])
                items.append((name, s['role'], f, point))
                if GEO.surface_pair(s, T[name]):
                    items.append((name + ' (L)', s['role'], f, GEO.mirror(point)))
            notes.append('no main wing: the surfaces (%s) give drag only' % ', '.join(surfaces))
        frame = STB.DragAirframe(items, CG, rho)
    props = _propellers(ac, T) if model is not None else []
    vehicle = STB.Vehicle(lift, frame, STB.PropellerMap(props, V_max, air) if props else None, weight['W'],
                          weight['inertia'], air)
    return dict(vehicle=vehicle, model=model, V_stall=V_stall, CL_max=CL_max, notes=notes)


def _propellers(ac, T):
    '''the included propulsion groups as the groups of a STB.PropellerMap'''
    props = []
    for name, rot in ac['rotors'].items():
        count = len(GEO.rotor_hubs(rot, T[name]))
        if rot['include'] and rot['role'] == 'propulsion' and count:
            props.append(dict(name=name, count=count, W=_rotor_speed(name, rot), model=model_of(ac, 'rotor', rot),
                              blade=dict(n=ac['solvers']['resolution']['blade_n'], N=rot['N'],
                                         airfoil=_named_airfoil(ac, rot, 'rotor %s' % name), c=rot['c'], twist=rot['twist'],
                                         tap=rot['tap'], R=rot['R'], rcut=rot['rcut'])))
    return props


def _forward_wakes(ac, T, vehicle, nu):
    '''the WakeModel of the lift rotors: the surfaces as area points, the wake model of every group'''
    clouds = {}
    if vehicle.airframe.winged:
        points = {}
        for name, s in ac['surfaces'].items():
            if s['include']:
                pts, area = INR.plate_cloud(s, 14, 4)     # (points per section and along the chord)
                points[name] = T[name]['t'] + pts @ T[name]['R'].T, area
        for k, p in enumerate(vehicle.airframe.model['panels']):
            pts, area = points[p['name']]
            if p['side'] == 'L':
                pts = GEO.mirror(pts)
            elif p['group'] == 'wing' and p.get('pair'):
                pts, area = np.concatenate([pts, GEO.mirror(pts)]), np.concatenate([area, area])
            clouds[k] = (pts, area)
    blades = {n: dict(model=model_of(ac, 'wake', ac['rotors'][n]), c_tip=ac['rotors'][n]['c'] * ac['rotors'][n]['tap'],
                      twist=ac['rotors'][n]['twist']) for n in vehicle.rotors.groups}
    return STB.WakeModel(vehicle.rotors, clouds, blades, nu, WAKE)


def forward_rules(fv, settings, V_max):
    '''(Rules, why the lift rotors stop where they do, hover trim) of a forward_vehicle for TRANSITION settings'''
    veh = fv['vehicle']
    if settings['attitude'] not in STB.ATTITUDE_RULES:
        raise ValueError('Transition: the attitude must be one of %s' % ', '.join(STB.ATTITUDE_RULES))
    hover = STB.trim_at(veh, STB.Rules(attitude='level'), 0.0)
    if not hover['ok']:
        return None, '', hover
    winged = veh.airframe.winged and veh.props is not None
    kw = dict(attitude=settings['attitude'] if winged else 'level', alpha=np.radians(settings['alpha']),
              control=settings['control'], theta_hover=hover['theta'])
    if winged:
        kw['alpha_max'] = veh.airframe.alpha_at(1.0 / STB.STOP_MARGIN ** 2)
    if settings['V_stop'] is not None and not settings['V_stop'] > 0:
        raise ValueError('Transition: the speed the lift rotors stop at must be positive')
    V_stop, why = STB.stop_speed(veh, STB.Rules(**kw), fv['V_stall'] or 0.0, 2.0 * V_max,
                                 settings['V_stop'] if winged else None)
    return STB.Rules(V_stop=V_stop, V_0=settings['V_0'], V_1=settings['V_1'], **kw), why, hover


def run_forward(aircraft, flight, settings=TRANSITION, hover=HOVER, rotor_settings=ROTOR, weight=None, aero=None, wake=None,
                verbose=False, progress=None):
    '''
    Forward flight of a multicopter and the transition of a lift + cruise design, at the
    flight altitude (Stage 4 of Docs/Stability_Plan.md; the model is described in
    Controls/AircraftStability.py): from hover to the highest speed of settings the trim
    (attitude, thrust of every rotor and propeller, surfaces, shaft power), the derivatives
    with their breakdown, the modes with their levels, the commands' authority and the stabiliser;
    sweeps of the CG, altitude, flight path and angle of attack at one speed; and the transition
    flown in time, there and back.

    settings       : see TRANSITION
    hover          : the stabiliser (controller, gains, targets), see HOVER
    rotor_settings : as run_hover
    aero, wake     : run_aero and run_wake results to reuse (the propellers' slipstreams come from
                     the wake results; without them there is no slipstream)
    progress       : a function called with a text now and then

    Returns
    -------
    dict: ok (False: note says why), points (one forward_point per speed), speeds, tracks, held
          (the modes along the speeds, without and with the stabiliser), V_stop, V_stop_why,
          V_stall, rules, mission-independent powers in the points' trims, sweeps (forward_sweeps,
          or None), flight (fly_transition, or None), here (the index of the flight speed),
          settings (merged), V_sweep, h, notes, log (text)
    '''
    ac = upgrade(aircraft)
    T = GEO.transforms(ac)
    tell = progress or (lambda text: None)
    settings = {**TRANSITION, **(settings or {})}
    hover = {**HOVER, **(hover or {})}
    rs = {**ROTOR, **(rotor_settings or {})}
    sol = ac['solvers']
    used = dict({k: hover[k] for k in ('controller', 'wn', 'zeta', 'tau_yaw') + STB.GAINS}, fq_class=sol['fq_class'],
                fq_category=sol['fq_category'], **settings)
    for key, choices in (('control', STB.CONTROL_RULES), ('gains', STB.GAIN_RULES)):
        if settings[key] not in choices:
            raise ValueError('Transition: %s must be one of %s' % (key, ', '.join(choices)))
    if weight is None:
        weight = run_weight(ac)
    V, h = float(flight['V']), float(flight['h'])

    def air_at(height):
        _, _, rho, mu_air, a_sound = AE.ISA(height)
        return (rho, a_sound, mu_air)
    air = air_at(h)
    notes, log = [], io.StringIO()
    with redirect_stdout(log), warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')

        def stopped(note):
            print(note)
            return dict(ok=False, note=note, notes=notes, log=log.getvalue() + _warning_text(caught))
        if not any(r['include'] and r['role'] == 'lift' and r['positions'] for r in ac['rotors'].values()):
            return stopped('No lift rotors (a rotor group with the role "Lift rotor"): this design flies on its wing '
                           'only, see the Wing-borne condition.')
        tell('hover')
        V_max = 1.25 * max(V, 1.0) if settings['V_to'] is None else float(settings['V_to'])
        fv = forward_vehicle(ac, T, flight, weight, rs, aero, wake, 2.0 * V_max, settings['Cd_plate'], notes)
        veh = fv['vehicle']
        rules, why, trim0 = forward_rules(fv, settings, V_max)
        if rules is None:
            return stopped('The design cannot hover: %s.' % trim0['reason'])
        V_stop = rules.V_stop
        if settings['V_to'] is None:
            if np.isfinite(V_stop):
                V_max = max(V_max, 1.25 * V_stop)
            if not (veh.airframe.winged and veh.props):
                V_max = min(V_max, 0.35 * float(np.min(veh.rotors.W0 * veh.rotors.R)))
        if not V_max > 0:
            raise ValueError('Transition: the highest speed must be positive')
        sim_V = settings['sim_V'] if settings['sim_V'] is not None else min(V, V_max)
        special = [v for v in (V, sim_V) if v <= V_max]
        if np.isfinite(V_stop) and V_stop <= V_max:
            special += [V_stop * (1.0 - 1e-6), V_stop]
        speeds = np.linspace(0.0, V_max, max(int(settings['V_n']), 4))
        speeds = [v for v in speeds if all(abs(v - q) > 0.15 * speeds[1] for q in special)] + special
        speeds = np.array(sorted(set([0.0] + speeds)))
        if veh.airframe.winged and veh.props is None:
            notes.append('no propellers: the design flies forward by tilting, its lift rotors never stop')
        wakes = _forward_wakes(ac, T, veh, air[2] / air[0]) if settings['wakes'] else None
        tell('speeds')
        points, gains = STB.forward_sweep(veh, rules, speeds, used, wakes)
        here = int(np.argmin(np.abs(speeds - V)))

        cases = []
        for c in loading_cases(ac, weight):
            if c['missing']:
                notes.append('loading case "%s": no point mass called %s in the design' % (c['name'], ', '.join(c['missing'])))
            cases.append(dict(name=c['name'], mass=c['W'], cg=c['CG'],
                              inertia=INR.Inertia(ac, T, dict(W=c['W'], CG=c['CG'], rows=c['rows']))))
        V_sweep = settings['sweep_V']
        if V_sweep is None:
            V_sweep = 0.7 * V_stop if np.isfinite(V_stop) else min(V, V_max)
        sweeps = None
        if settings['sweeps']:
            tell('sweeps at %.1f m/s' % V_sweep)
            sweeps = STB.forward_sweeps(veh, rules, V_sweep, used, h, air_at, cases,
                                        fv['model']['ref']['c'] if fv['model'] else None, wakes, gains)
        flown = None
        if settings['simulate']:
            tell('the transition in time')
            plan = points
            if wakes is not None:                 # (the flight leaves the wakes out, so its trims do too)
                plan = STB.forward_sweep(veh, rules, speeds[speeds <= sim_V + 3.0], used)[0]
                notes.append('flight in time: flown without the rotor wakes on the other parts')
            flown = STB.fly_transition(veh, rules, plan, dict(used, sim_V=sim_V), gains)
            if used['controller'] == 'off':
                notes.append('flight in time: the stabiliser is off in the settings, so its suggested gains were used there')
        notes += _forward_power_notes(ac, T, points, flown)
        for m in veh.rotors.maps.values():
            if m.marched:
                notes.append('rotor %s: %d of %d simulator points were deep in stall' % (m.hover.name, m.marched, m.nodes))
        res = dict(ok=True, points=points, speeds=speeds, here=here, tracks=STB.forward_tracks(points),
                   held=STB.forward_tracks(points, 'held'), V_stop=V_stop, V_stop_why=why, V_stall=fv['V_stall'], rules=rules,
                   winged=bool(veh.airframe.winged), pushed=veh.props is not None, sweeps=sweeps, flight=flown, V_sweep=float(V_sweep),
                   settings=used, h=h, V=V, mass=veh.mass, cg_x=float(veh.rotors.cg[0]), rotor_names=veh.rotors.names, d_max=veh.airframe.d_max,
                   has_surfaces=veh.airframe.has, notes=notes)
        _forward_report(res, weight, air[0])
        _notes_report(notes)
    text = log.getvalue() + _warning_text(caught)
    if verbose:
        print(text, end='')
    return dict(res, log=text)


def _forward_report(res, weight, rho):
    '''the run_forward log (printed)'''
    s, rules = res['settings'], res['rules']
    print('Forward flight and transition (the model: Controls/AircraftStability.py)')
    print('  altitude %.0f m, rho = %.4f kg/m^3;  mass %.3f kg, CG = (%.4f, %.4f, %.4f) m' % (res['h'], rho, weight['W'],
                                                                                          *weight['CG']))
    if res['winged'] and res['pushed']:
        print('  attitude: %s%s;  balance: %s' % (STB.ATTITUDE_RULES[rules.attitude].lower(),
                                                  ' of %g deg (reached at %.1f m/s)' % (np.degrees(rules.alpha), rules.V_ramp)
                                                  if rules.attitude == 'hold' else '', STB.CONTROL_RULES[rules.control].lower())
              + (' from %.1f to %.1f m/s' % (rules.V_0, rules.V_1) if rules.control == 'blend' else ''))
        print('  stall speed %.2f m/s;  lift rotors stop at %s' % (
            res['V_stall'], '%.2f m/s (%s)' % (res['V_stop'], res['V_stop_why']) if np.isfinite(res['V_stop']) else
            'no speed: ' + res['V_stop_why']))
    else:
        print('  the lift rotors carry the weight and push by tilting the aircraft')
    print('\n[trim] level flight at every speed; share: of the weight on the lift rotors; used: largest thrust / largest possible')
    print('  %7s  %-20s %7s %7s %6s %6s %9s %8s %8s %8s %9s %9s' % ('V [m/s]', 'flown', 'a [deg]', 'pitch', 'share', 'used',
                                                                  'prop [N]', 'ail', 'elev', 'rudder', 'lift [W]', 'prop [W]'))
    for p in res['points']:
        t = p['trim']
        if not p['ok']:
            print('  %7.2f  %s' % (p['V'], p['reason']))
            continue
        used = np.max(t['T'] / t['T_max']) if t['on'] and np.all(np.isfinite(t['T_max'])) else np.nan
        print('  %7.2f  %-20s %7.2f %7.2f %6.2f %6s %9.2f %8.2f %8.2f %8.2f %9.1f %9.1f%s'
              % (p['V'], STB.FLIGHT_MODES[t['mode']], round(np.degrees(t['alpha']), 6) + 0.0, round(np.degrees(t['theta']), 6) + 0.0,
                 t['share'], '%.0f %%' % (100 * used) if np.isfinite(used) else '-', t['T_prop'],
                 *(np.round(np.degrees(t['surf']), 6) + 0.0), t['P_lift'], t['P_prop'],
                 '   ' + '; '.join(t['over']) if t['over'] else ''))
    print('  (surfaces in deg; the power is shaft power)')
    wakes = [(p['V'], n) for p in res['points'] if p['ok'] for n in p['trim'].get('wakes', ())]
    if wakes:
        print('\n[wakes] of the lift rotors on the other parts')
        for V, n in wakes:
            print('  %6.2f m/s  %s' % (V, n))

    p = res['points'][res['here']]
    if p['ok']:
        used = [k for k in STB.FORWARD_PARTS if any(abs(d['parts'].get(k, 0.0)) > 1e-12 for d in p['derivatives'].values())]
        print('\n[derivatives] at %.2f m/s, per unit of mass or inertia, by part' % p['V'])
        print('  %-4s %11s' % ('', 'total') + ''.join(' %12s' % STB.FORWARD_PARTS[k][:12] for k in used) + '   unit        meaning')
        for name, d in p['derivatives'].items():
            flag = '' if d['sign'] is None or abs(d['total']) < 1e-12 or np.sign(d['total']) == d['sign'] else '  << sign!'
            print('  %-4s %11.5f' % (name, d['total'] + 0.0) + ''.join(' %12.5f' % (d['parts'].get(k, 0.0) + 0.0) for k in used)
                  + '   %-11s %s%s' % (d['unit'], d['meaning'], flag))
    print('\n[modes] against the speed (the upper member of a pair); names and levels: ADS-33 (hover names) while the lift '
          'rotors carry more than half\n  the weight, MIL-F-8785C (aeroplane names) after that')
    for title, key in (('without the stabiliser', 'modes'), ('with the stabiliser', 'held')):
        if key == 'held' and not any(p['ok'] and p['held'] for p in res['points']):
            continue
        print('  ' + title)
        for p in res['points']:
            if p['ok']:
                found = p['modes'] if key == 'modes' else p['held']['modes']
                print('  %7.2f  %s' % (p['V'], ',  '.join('%s %s%s' % (m['name'], _root_text(m['lam']), {
                    None: '', 1: ' [L1]', 2: ' [L2]', 3: ' [L3]', STB.WORSE: ' [<L3]'}[m['rating']['level']]) for m in found)))
    if s['controller'] != 'off':
        print('  stabiliser: %s; %s' % (STB.CONTROLLERS[s['controller']].lower(), STB.GAIN_RULES[s['gains']].lower()
                                         if s['controller'] == 'suggested' else 'the typed gains at every speed'))
    if res['sweeps']:
        for key, label in STB.FORWARD_SWEEPS.items():
            sw = res['sweeps'].get(key)
            if not sw:
                continue
            print('\n[modes against %s] at %.2f m/s' % (label, res['V_sweep']))
            for x, q in zip(sw['x'], sw['points']):
                print('  %10.4g  %s' % (x, ',  '.join('%s %s' % (m['name'], _root_text(m['lam'])) for m in q['modes'])
                                        if q['ok'] else q['reason']))
        cs = res['sweeps']['cases']
        for name, x, q in zip(cs['names'], cs['x'], cs['points']):
            print('  loading case %-16s CG x = %.4f m:  %s' % (name[:16], x, ',  '.join(
                '%s %s' % (m['name'], _root_text(m['lam'])) for m in q['modes']) if q['ok'] else q['reason']))
    f = res['flight']
    if f:
        print('\n[flight in time] hover, to %.1f m/s at %.2f m/s^2, %g s there, and back to hover' % (
            f['V_target'], s['sim_accel'], s['sim_hold']))
        if 't' in f and f['t'].size:
            print('  %.1f s, %.0f m; shaft energy: lift rotors %.1f Wh, propellers %.1f Wh' % (f['t'][-1], f['x'][-1], f['E_lift'],
                                                                                         f['E_prop']))
            for t, what in f['stops'][:8]:
                print('  lift rotors %s at %.1f s' % (what, t))
            for n in f['notes']:
                print('  ' + n)
        if not f['ok']:
            print('  NOT COMPLETED: ' + f['reason'])
    print()


# ------------------------------------------------------------------------------
# Mission
# ------------------------------------------------------------------------------
def mission_aircraft(aircraft, mission, weight, method=None, n=None, rotor_model=None):
    '''
    MissionPlanner inputs from the aircraft dict: mass, drag model (the
    aircraft_polar build-up for wing-borne flight, the zero-lift drag area
    for rotor-borne flight), every included lift and propulsion rotor group and
    ducted fan group (MP.Fan), efficiencies; and the battery. Forward flight is wing-borne when a
    surface with the role 'wing' is included, otherwise rotor-borne.
    The models are those of the design's solvers (model_of) unless method /
    rotor_model force one; n = blade stations (None: the solvers' resolution).
    '''
    ac = upgrade(aircraft)
    T = GEO.transforms(ac)
    n = n or ac['solvers']['resolution']['blade_n']
    foils = {}                                    # airfoils are built once for the whole mission
    groups = {'lift': [], 'propulsion': []}
    for name, rot in ac['rotors'].items():
        count = len(GEO.rotor_hubs(rot, T[name]))
        if rot['include'] and count:
            _rotor_speed(name, rot)                   # refuses 0 rpm with the group's name
            groups[rot['role']].append(MP.Rotor(
                rot['rpm'], count, n=n, name=name, model=rotor_model or model_of(ac, 'rotor', rot),
                N=rot['N'], airfoil=_named_airfoil(ac, rot, 'rotor %s' % name, foils),
                c=rot['c'], twist=rot['twist'], tap=rot['tap'], R=rot['R'], rcut=rot['rcut']))
    for name, fan in ac['fans'].items():           # ducted fans, rpm trimmed (Stage 2 of Docs/EDF_Integration_Plan.md)
        count = len(GEO.rotor_hubs(fan, T[name]))
        if fan['include'] and count:
            groups[fan['role']].append(MP.Fan(fan, count, name=name))
    winged = any(s['include'] and s['role'] == 'wing' for s in ac['surfaces'].values())
    alpha = np.arange(-8.0, 25.01, 0.25)

    def polar(V, h):
        return _polar(ac, T, V, h, method, alpha, foils)

    def parasite(V, h):
        # zero-lift drag area of the bodies, the ducts of the fans and every surface
        f = sum(_drag_areas(ac, T, V, h).values()) + sum(_duct_areas(ac, T, V, h).values())
        for name, s in ac['surfaces'].items():
            if s['include']:
                m = method or model_of(ac, 'aero', s)
                opts = dict(_aero_options(ac, m), **(dict(peak=False) if m in AE.NONLINEAR else {}))
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    r = AE.SurfaceAero(AE.Planform(**_aero_planform(s)), [0.0], V, h,
                                       airfoil=_named_airfoil(ac, s, name, foils), method=m, **opts)
                f += r['CD0'] * (r['S'] if GEO.surface_pair(s, T[name]) else 0.5 * r['S'])
        return f

    drag = MP.DragModel(polar if winged else None, parasite, f_extra=mission['f_extra'])
    m_batt = mission['battery_mass']
    if m_batt is None:
        found = [pm[1] for pm in ac['point_masses'] if pm[0].lower() == 'battery']
        if not found:
            raise ValueError('Mission: give a battery mass, or add a point mass called "battery"')
        m_batt = found[0]
    if not (0.0 <= mission['reserve'] < 1.0):
        raise ValueError('Mission: the reserve must be between 0 and 1')
    if not (0.0 < mission['eta_motor'] <= 1.0 and 0.0 < mission['eta_esc'] <= 1.0):
        raise ValueError('Mission: the efficiencies must be between 0 and 1')
    return (dict(mass=weight['W'], drag=drag, lift=groups['lift'], prop=groups['propulsion'],
                 wing=winged, eta=mission['eta_motor'] * mission['eta_esc'], P_aux=mission['P_aux']),
            dict(mass=m_batt, e_spec=mission['e_spec'], reserve=mission['reserve']))


def rated_power(ac, T, role):
    '''the largest shaft power of all included rotors of a role together [W]; None when a group has no P_max'''
    own = [(len(GEO.rotor_hubs(r, T[n])), r['P_max']) for n, r in ac['rotors'].items() if r['include'] and r['role'] == role]
    own = [(count, P) for count, P in own if count]
    return None if not own or any(P is None for _, P in own) else float(sum(count * P for count, P in own))


def _mission_power_notes(ac, T, segments):
    '''the segments that ask more than the motors' largest shaft power (P_max), as notes'''
    notes = []
    for role, key, label in (('lift', 'P_lift', 'lift rotors'), ('propulsion', 'P_prop', 'propellers')):
        top = rated_power(ac, T, role)
        over = [(i, s) for i, s in enumerate(segments, 1) if top is not None and s[key] > top * (1.0 + 1e-9)]
        if over:
            i, worst = max(over, key=lambda k: k[1][key])
            notes.append('the %s need up to %.0f W of shaft power (segment %d, %s), more than the %.0f W their motors give; '
                         'segments over it: %s' % (label, worst[key], i, worst['name'], top, ', '.join(str(k) for k, _ in over)))
    return notes


def _forward_power_notes(ac, T, points, flown):
    '''the speeds of run_forward and the flight in time that ask more than P_max, as notes'''
    notes = []
    for role, key, label in (('lift', 'P_lift', 'lift rotors'), ('propulsion', 'P_prop', 'propellers')):
        top = rated_power(ac, T, role)
        if top is None:
            continue
        over = [(p['trim'][key], p['V']) for p in points if p['ok'] and p['trim'][key] > top * (1.0 + 1e-9)]
        if over:
            notes.append('the %s need up to %.0f W of shaft power (at %.1f m/s), more than the %.0f W their motors give; speeds over it: %s m/s'
                         % ((label,) + max(over) + (top, ', '.join('%.1f' % v for _, v in over))))
        most = float(np.nanmax(flown[key])) if flown and np.size(flown.get(key, ())) else 0.0
        if most > top * (1.0 + 1e-9):
            notes.append('flight in time: the %s need up to %.0f W of shaft power, more than the %.0f W their motors give' % (label, most, top))
    return notes


def _transition_power(aircraft, weight, transition, model=None):
    '''
    The power of a transition segment from the trims of run_forward: a function (V_0, V_1, time, h)
    -> (lift rotors, propellers) [W, shaft], note, the time it takes [s]; the mean over the time, from
    trims at evenly spaced speeds with the acceleration included. Where the propellers cannot speed
    the aircraft up that fast (or its drag cannot slow it down that fast), it takes as long as
    it needs.
    '''
    ac = upgrade(aircraft)
    T = GEO.transforms(ac)
    settings = {**TRANSITION, **(transition or {})}
    kept = {}

    def power(V_0, V_1, dt, h):
        top = max(V_0, V_1, 1.0)
        key = (round(top, 6), round(h, 1))
        if key not in kept:
            fv = forward_vehicle(ac, T, dict(V=top, h=h), weight, ROTOR, V_max=1.5 * top, Cd_plate=settings['Cd_plate'])
            kept[key] = (fv['vehicle'],) + forward_rules(fv, settings, top)
        veh, rules, _, hover = kept[key]
        if rules is None:
            raise ValueError('the design cannot hover: %s' % hover['reason'])
        n, a = 9, (V_1 - V_0) / dt
        E, took, start = np.zeros(2), 0.0, hover
        for V in V_0 + (np.arange(n) + 0.5) / n * (V_1 - V_0):
            share, tr = 1.0, STB.trim_at(veh, rules, V, accel=a, start=start)
            if not tr['ok']:                      # the largest share of the acceleration that can be flown
                low, share, tr = 0.0, None, dict(ok=False, reason=tr['reason'])
                high = 1.0
                for _ in range(7):
                    mid = 0.5 * (low + high)
                    found = STB.trim_at(veh, rules, V, accel=mid * a, start=start)
                    if found['ok']:
                        low = share = mid
                        tr = found
                    else:
                        high = mid
            if not tr['ok'] or share is None:
                raise ValueError('at %.1f m/s: %s' % (V, tr['reason']))
            start = tr
            step = dt / n / share
            took += step
            E += np.array([tr['P_lift'], tr['P_prop']]) * step
        note = 'power from the transition trims'
        if np.isfinite(rules.V_stop) and top >= rules.V_stop:
            note += ', lift rotors stop at %.1f m/s' % rules.V_stop
        if took > 1.02 * dt:
            note += ', takes %.0f s instead of %.0f s (%s)' % (took, dt, 'the propellers cannot speed it up faster' if a > 0 else
                                                              'its drag cannot slow it down faster')
        return E[0] / took, E[1] / took, note, took
    return power


def run_mission(aircraft, mission=MISSION, weight=None, rotor_model=None, method=None,
                verbose=False, transition=TRANSITION):
    '''
    Battery-electric mission (MissionPlanner.FlyMission) of the aircraft at
    its run_weight mass. The lift rotors and propellers fly at their rpm with
    the collective trimmed to the thrust each segment needs (each group with
    its rotor model); ducted fans have their rpm trimmed. A design with fans cannot
    take its transition power from the trims (mission['transition'] = 'trim'). With a main wing the aircraft cruises on it, with the
    drag of the aircraft_polar build-up; without one it cruises on the lift
    rotors. The models are those of the design's solvers (the same as the
    other analyses); rotor_model or method force one on every group / surface.
    With mission['transition'] = 'trim' the transition segments take their power
    from the trims of run_forward, flown as the settings transition say.

    Returns the FlyMission results dict plus notes (segments that need more than the
    motors' largest shaft power, P_max) and log (text).
    '''
    if mission.get('transition', 'hover') not in TRANSITION_POWER:
        raise ValueError('Mission: the transition power must be one of %s' % ', '.join(TRANSITION_POWER))
    if weight is None:
        weight = run_weight(aircraft)
    log = io.StringIO()
    with redirect_stdout(log), warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        ac, battery = mission_aircraft(aircraft, mission, weight, method, rotor_model=rotor_model)
        if mission.get('transition', 'hover') == 'trim':
            if any(MP._is_fan(g) for g in ac['lift'] + ac['prop']):
                raise ValueError('Mission: the transition power from the trims of the forward flight does not include ducted '
                                 'fans yet; choose the transition at hover power')
            ac['transition_power'] = _transition_power(aircraft, weight, transition)
        for key, label in (('lift', 'lift rotors'), ('prop', 'propellers')):
            print('  %s: %s' % (label, ', '.join('"%s" %d x at %.0f rpm (%s)'
                                                  % (g['name'], g['count'], g['W'] * 30.0 / np.pi,
                                                     BEM.DESIGN_MODELS[g['model']])
                                                  for g in ac[key] if not MP._is_fan(g)) or 'none'))
        for key, label in (('lift', 'lift fans'), ('prop', 'propulsion fans')):
            fans = [g for g in ac[key] if MP._is_fan(g)]
            if fans:
                print('  %s: %s (rpm trimmed, at most %s)' % (label, ', '.join('"%s" %d x' % (g['name'], g['count']) for g in fans),
                                                              ', '.join('%.0f rpm' % g['fan']['rpm'] + (
                                                                  ' or %.0f W' % g['fan']['P_max'] if g['fan']['P_max'] else '')
                                                                  for g in fans)))
        res = MP.FlyMission(mission['segments'], ac, battery, h0=mission['h0'],
                            model=rotor_model or upgrade(aircraft)['solvers']['rotor'], verbose=True)
        design = upgrade(aircraft)
        # what lifts and what pushes, for the labels of the plots: 'lift rotors', 'lift fans', 'lift rotors and fans', ...
        res['labels'] = {}
        for key, rotor_name, fan_name in (('lift', 'lift rotors', 'lift fans'), ('prop', 'propeller', 'propulsion fans')):
            kinds = [fan_name if MP._is_fan(g) else rotor_name for g in ac[key]]
            res['labels'][key] = (rotor_name + ' and fans' if len(set(kinds)) > 1 else kinds[0]) if kinds else rotor_name
        res['notes'] = _mission_power_notes(design, GEO.transforms(design), res['segments'])
        for note in res['notes']:
            print('  NOTE: %s' % note)
        print()
    res['log'] = log.getvalue() + _warning_text(caught)
    if verbose:
        print(res['log'], end='')
    return res


# ------------------------------------------------------------------------------
# Performance and sizing (Design/AircraftSizing.py)
# ------------------------------------------------------------------------------
V_FASTEST = 180.0                                 # [m/s] the propeller maps of run_performance end here
_PROP_MAPS, _POLAR_KNOTS = {}, {}                 # propellers and polars worked out so far, for the next run


def _kept(store, key, make, most=12):
    if key not in store:
        while len(store) >= most:
            store.pop(next(iter(store)))
        store[key] = make()
    return store[key]


def _propulsion_fans(ac, T):
    '''the included propulsion fan groups of an upgraded aircraft, as EDF.FanMap wants them: [dict(name, count, fan)]'''
    return [dict(name=n, count=len(GEO.rotor_hubs(f, T[n])), fan=f) for n, f in ac['fans'].items()
            if f['include'] and f['role'] == 'propulsion' and f['positions']]


def propulsion_of(ac, T, fans=True):
    '''
    SZ.Propulsion of an upgraded aircraft: its propellers and (fans=True) its propulsion fans (EDF.FanMap) with their
    largest shaft power; both together share a thrust in proportion to their full thrust (SZ.CombinedMap). None: neither.
    '''
    groups = _propellers(ac, T)
    fans = _propulsion_fans(ac, T) if fans else []
    if not groups and not fans:
        return None
    _, _, rho, mu_air, a_sound = AE.ISA(0.0)
    maps, limits, key = [], {}, ''
    if groups:
        key = repr([(g['name'], g['count'], g['W'], g['model'], sorted((k, repr(v)) for k, v in g['blade'].items())) for g in groups])
        maps.append(_kept(_PROP_MAPS, key, lambda: STB.PropellerMap(groups, V_FASTEST, (rho, a_sound, mu_air))))
        limits.update({g['name']: ac['rotors'][g['name']]['P_max'] for g in groups})
    if fans:
        maps.append(EDF.FanMap(fans, rho, a_sound))
        limits.update({g['name']: g['fan']['P_max'] for g in fans})
        key += repr([(g['name'], g['count'], sorted(g['fan'].items(), key=lambda kv: kv[0])) for g in fans])
    pmap = maps[0] if len(maps) == 1 else SZ.CombinedMap(*maps)
    return _kept(_PROP_MAPS, repr((key, limits)), lambda: SZ.Propulsion(pmap, limits))


def performance_airplane(ac, T, mass, settings, f_extra=0.0, typed=None, shape=None, propulsion=None):
    '''
    SZ.Airplane of an upgraded aircraft with a main wing: the whole-aircraft polar, the
    propellers, the flaps of the PERFORMANCE settings. typed: dict(CD0, k, CL_max) that
    replace the polar's; shape: dict(AR, taper, sweep) of another main wing with the same area;
    propulsion: an SZ.Propulsion instead of the one of the design's propellers.
    '''
    wings = [n for n, s in ac['surfaces'].items() if s['include'] and s['role'] == 'wing']
    if not wings:
        raise ValueError('Performance: the design has no main wing')
    shape = {k: v for k, v in (shape or {}).items() if v is not None}
    if shape:
        ac = dict(ac, surfaces=dict(ac['surfaces'], **{n: SZ.reshape(ac['surfaces'][n], **shape) for n in wings}))
    alpha, foils = np.arange(-8.0, 25.01, 0.25), {}

    def polar(V, h):
        r = _polar(ac, T, V, h, None, alpha, foils)
        other = sum(p['CD0'] for p in r['parts'].values() if p['role'] != 'wing') * r['S_ref'] + sum(r['drag_areas'].values())
        return dict(alpha=alpha, CL=r['CL'], CD=r['CD'], S_ref=r['S_ref'], CL_max=r['CL_max'], f_other=other)
    main = max((SZ.wing_numbers(ac['surfaces'][n]) for n in wings), key=lambda w: w['S'])
    # (the fans too: the drag of their ducts is in the polar)
    key = repr([ac.get(k) for k in ('design', 'fuselage', 'frame', 'surfaces', 'bodies', 'fans', 'airfoils', 'solvers')])
    return SZ.Airplane(mass, polar, propulsion or propulsion_of(ac, T), f_extra,
                       flaps={'take-off': (settings['CL_to'], float(settings['dCD_to'] or 0.0)),
                              'landing': (settings['CL_ldg'], float(settings['dCD_ldg'] or 0.0))},
                       typed=typed, AR=main['AR'], knots=_kept(_POLAR_KNOTS, key, dict))


def _performance_settings(settings):
    s = {**PERFORMANCE, **(settings or {})}
    for key, name in (('mu_roll', 'rolling friction'), ('mu_brake', 'braking friction'), ('h_obst', 'obstacle height'),
                      ('t_rotate', 'rotation time'), ('t_free', 'free roll time'), ('h_runway', 'runway altitude')):
        if s[key] is None or s[key] < 0:
            raise ValueError('Performance: the %s must be 0 or more' % name)
    for key, name in (('CL_to', 'take-off CL_max'), ('CL_ldg', 'landing CL_max'), ('roc_service', 'climb rate at the service ceiling')):
        if s[key] is not None and not s[key] > 0:
            raise ValueError('Performance: the %s must be above 0' % name)
    if s['V_app'] is None or not s['V_app'] >= 1.1:
        raise ValueError('Performance: the approach speed must be at least 1.1 x the stall speed (the touch-down speed)')
    if s['gamma_app'] is None or not 0.0 < s['gamma_app'] < 45.0:
        raise ValueError('Performance: the approach angle must be between 0 and 45 deg')
    if s['method'] not in SZ.METHODS:
        raise ValueError('Performance: the ground run method must be one of %s' % ', '.join(SZ.METHODS))
    return s


def lift_thrust(ac, T, h, rotor_settings=None, fans=True):
    '''
    dict(T = largest hover thrust of all lift rotors and lift fans together at the altitude h [N], count, limited =
    the groups the motor power limits, reason) or None without either. Every rotor at its own largest
    thrust: over the collective sweep, or at its highest rpm, within its largest shaft power; every lift fan at
    full throttle at rest (its rpm, or P_max); fans=False: the lift rotors alone.
    '''
    lifting = {n: f for n, f in ac['fans'].items() if f['include'] and f['role'] == 'lift' and f['positions']} if fans else {}
    if not lifting and not any(r['include'] and r['role'] == 'lift' and r['positions'] for r in ac['rotors'].values()):
        return None
    _, _, rho, mu_air, a_sound = AE.ISA(h)
    if any(r['include'] and r['role'] == 'lift' and r['positions'] for r in ac['rotors'].values()):
        rotors, groups = _lift_rotors(ac, T, {**ROTOR, **(rotor_settings or {})})
        each = {n: SZ.hover_thrust(g, (rho, a_sound, mu_air), ac['rotors'][n]['P_max']) for n, g in groups.items()}
        counts = {n: sum(1 for r in rotors if r['group'] == n) for n in groups}
    else:
        each, counts = {}, {}
    for n, f in lifting.items():                  # a lift fan at full throttle at rest (Stage 2 of the EDF plan)
        top = EDF.full(f, 0.0, rho, a_sound)
        each[n], counts[n] = dict(T=top['T'], P=top['Ps'], limited=top['limited']), len(GEO.rotor_hubs(f, T[n]))
    unknown = [n for n, e in each.items() if not np.isfinite(e['T'])]
    return dict(T=float(sum(counts[n] * e['T'] for n, e in each.items())), count=int(sum(counts.values())),
                limited=[n for n, e in each.items() if e['limited']], each={n: float(e['T']) for n, e in each.items()},
                reason='rotor %s: neither a highest rpm nor a maximum power is given' % ', '.join(unknown) if unknown else '')


def _no_wing(ac, note, verbose):
    '''the result of an analysis that needs a main wing for a design without one, or None'''
    if any(x['include'] and x['role'] == 'wing' for x in ac['surfaces'].values()):
        return None
    note = 'No main wing (a surface with the role "Main wing"): %s' % note
    if verbose:
        print(note)
    return dict(ok=False, note=note, log=note + '\n')


def run_performance(aircraft, flight=FLIGHT, settings=PERFORMANCE, weight=None, mission=MISSION, rotor_settings=ROTOR, verbose=False):
    '''
    What a design with a main wing can do (Design/AircraftSizing.py): stall and maximum
    speed, best L/D, climb, ceilings, turns, take-off and landing, and the largest hover thrust of
    its lift rotors. The drag is the polar of aircraft_polar with the mission's extra drag area,
    the thrust that of the propellers at full power within their motors' largest power (P_max).

    Returns
    -------
    dict: ok (False: note says why), settings, h, mass [kg], S [m^2], WS [N/m^2], T_static [N],
          TW, CL_max {configuration}, parabola, rated [W] (or None), level (SZ.level_curve), climb
          (SZ.climb_curve, None without propellers), profile (SZ.climb_profile), turn
          (SZ.turn_curve), take_off, landing, hover (None, or dict(T, TW, count, limited, reason)),
          notes, log (text)
    '''
    ac = upgrade(aircraft)
    T = GEO.transforms(ac)
    s = _performance_settings(settings)
    missing = _no_wing(ac, 'the performance of a multicopter is in Hover, Forward flight and Mission.', verbose)
    if missing:
        return missing
    if weight is None:
        weight = run_weight(ac)
    h, notes, log = float(flight['h'] if s['h'] is None else s['h']), [], io.StringIO()
    with redirect_stdout(log), warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        plane = performance_airplane(ac, T, weight['W'], s, float(mission['f_extra'] or 0.0))
        pushed, out = plane.propulsion is not None, dict(ok=True, note='', settings=s, h=h, mass=plane.mass, S=plane.S, WS=plane.W / plane.S)
        out.update(T_static=plane.propulsion.static() if pushed else np.nan, rated=plane.propulsion.rated if pushed else None)
        fanned = any(f['include'] and f['role'] == 'propulsion' and f['positions'] for f in ac['fans'].values())
        propped = any(r['include'] and r['role'] == 'propulsion' and r['positions'] for r in ac['rotors'].values())
        out['pushers'] = 'both' if fanned and propped else 'fans' if fanned else 'propellers' if propped else None
        out['TW'] = out['T_static'] / plane.W
        out['CL_max'] = {c: plane.CL_max(h if c == 'clean' else float(s['h_runway']), c) for c in SZ.CONFIGS}
        level = out['level'] = SZ.level_curve(plane, h)
        out['parabola'] = dict(plane.parabola(level['V_LD'], h), V=level['V_LD'])
        flies = level['limits']['ok']
        out['climb'] = SZ.climb_curve(plane, h) if flies else None
        out['profile'] = SZ.climb_profile(plane, float(s['h_runway']), float(s['roc_service'])) if flies else None
        out['turn'] = SZ.turn_curve(plane, h) if flies else None
        out['take_off'], out['landing'] = SZ.take_off(plane, s), SZ.landing(plane, s)
        lift = lift_thrust(ac, T, float(s['h_runway']), rotor_settings)
        out['hover'] = dict(lift, TW=lift['T'] / plane.W) if lift else None
        if not pushed:
            notes.append('no propellers (a rotor group with the role "Propulsion") and no propulsion fans: only the stall speed, '
                         'the drag and the landing are found')
        elif not flies:
            notes.append(level['limits']['reason'])
        props = any(r['include'] and r['role'] == 'propulsion' and r['positions'] for r in ac['rotors'].values())
        if pushed and not plane.propulsion.any_limit and flies and level['limits']['V_max'] > 0:
            if props:
                notes.append('no maximum shaft power is given for the propellers: full power is the largest thrust over the collective, '
                             'up to %.0f W' % np.nanmax(level['P']))
            else:
                notes.append('no maximum shaft power is given for the fans: full power is that at their rpm, up to %.0f W'
                             % np.nanmax(level['P']))
        SZ.performance_report(out)
        _notes_report(notes)
    out.update(notes=notes, log=log.getvalue() + _warning_text(caught))
    if verbose:
        print(out['log'], end='')
    return out


def run_sizing(aircraft, sizing=SIZING, settings=PERFORMANCE, weight=None, mission=MISSION, rotor_settings=ROTOR, verbose=False,
               propulsion=None):
    '''
    The T/W (or P/W) against W/S chart of a design with a main wing (Design/AircraftSizing.py): the
    curve of every requirement of the SIZING settings, the lowest point that meets them all, and the
    chosen point. The mass stays that of the design and the design is not changed. propulsion: an
    SZ.Propulsion instead of the one of the design's propellers.

    Returns the dict of SZ.sizing_chart plus ok (False: note says why), at (the chosen point, else the
    suggested one), settings, mass, AR, notes, log (text).
    '''
    ac = upgrade(aircraft)
    T = GEO.transforms(ac)
    z, s = {**SIZING, **(sizing or {})}, _performance_settings(settings)
    for key, choices in (('to_kind', SZ.DISTANCES), ('ldg_kind', SZ.DISTANCES), ('drag_rule', SZ.DRAG_RULES), ('basis', SZ.BASES),
                         ('axis', SZ.AXES)):
        if z[key] not in choices:
            raise ValueError('Sizing: %s must be one of %s' % (key, ', '.join(choices)))
    missing = _no_wing(ac, 'the T/W against W/S chart needs one.', verbose)
    if missing:
        return missing
    if weight is None:
        weight = run_weight(ac)
    log = io.StringIO()
    with redirect_stdout(log), warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        plane = performance_airplane(ac, T, weight['W'], s, float(mission['f_extra'] or 0.0), {k: z[k] for k in ('CD0', 'k', 'CL_max')},
                                     {k: z[k] for k in ('AR', 'taper', 'sweep')}, propulsion)
        lift = lift_thrust(ac, T, float(s['h_runway']), rotor_settings) if z['TW_hover'] is not None else None
        out = SZ.sizing_chart(plane, s, z, lift)
        out.update(note='' if out['ok'] else out['reason'][:1].upper() + out['reason'][1:] + '.', settings=z, mass=plane.mass, AR=plane.AR,
                   at=out['chosen'] or out['suggested'])
        if plane.propulsion is None and out['keys']:
            out['warnings'].append('no propellers: the T/W is that at the condition of every requirement, and P/W needs a typed efficiency')
        typed = [name for key, name in (('AR', 'aspect ratio'), ('taper', 'taper'), ('sweep', 'sweep'), ('CD0', 'CD0'), ('k', 'k'),
                                        ('CL_max', 'CL_max')) if z[key] is not None]
        if typed and out['keys']:
            out['warnings'].append('the point of the design itself is its wing area and thrust with the typed ' + ', '.join(typed))
        SZ.sizing_report(out)
    out.update(notes=out['warnings'], log=log.getvalue() + _warning_text(caught))
    if verbose:
        print(out['log'], end='')
    return out


def requirements_of(perf, sizing=SIZING, aircraft=None, weight=None, mission=MISSION):
    '''
    SIZING settings whose requirements are what the design does now (run_performance results perf):
    the curves then pass through the point of the design. The take-off is that of the textbook formula,
    which the chart uses. Values are rounded to 4 digits, to the easier side.
    '''
    z = {**SIZING, **(sizing or {})}
    s, h = perf['settings'], perf['h']

    def digits(x, up):
        if x is None or not np.isfinite(x) or x <= 0:
            return None
        step = 10.0 ** (np.floor(np.log10(x)) - 3)
        return float('%.10g' % ((np.ceil(x / step - 1e-9) if up else np.floor(x / step + 1e-9)) * step))
    ac = upgrade(aircraft)
    plane = performance_airplane(ac, GEO.transforms(ac), perf['mass'], s, float(mission['f_extra'] or 0.0))
    out = dict(z, V_stall=digits(plane.stall_speed(float(s['h_runway']), 'landing'), True), h_cruise=h, h_max=h, h_roc=h, h_turn=h, V_roc=None)
    land = SZ.landing(plane, s, 'formula')
    out['s_ldg'] = digits(land['ground' if z['ldg_kind'] == 'ground' else 'total'], True) if land['ok'] else None
    run = SZ.take_off(plane, s, 'formula')
    out['s_to'] = digits(run['ground' if z['to_kind'] == 'ground' else 'total'], True) if run['ok'] else None
    for key in ('V_cruise', 'V_max', 'roc', 'ceiling', 'n_turn', 'V_turn'):
        out[key] = None
    if perf['level']['limits']['ok']:
        out['V_max'] = digits(perf['level']['limits']['V_max'], False)
        slow = SZ.speed_limits(plane, h, float(z['share_cruise']))
        if slow['ok']:
            out['V_cruise'] = digits(slow['V_max'], False)
            n = SZ.load_factor(plane, out['V_cruise'], h)['n']
            out['n_turn'] = digits(n, False) if n > 1.001 else None
        out['roc'] = digits(perf['climb']['rate_max'], False)
        out['ceiling'] = digits(perf['profile']['service'], False)
    if perf['hover'] and np.isfinite(perf['hover']['TW']):
        out['TW_hover'] = digits(perf['hover']['TW'], False)
    return out


# ------------------------------------------------------------------------------
# Resizing the design (Design/AircraftSizing.py, Resizing/)
# ------------------------------------------------------------------------------
def _propeller_wakes(ac, flight, rotor_settings, wake_settings):
    '''the wakes of the propellers alone (run_wake 'rotors'): their design point does not depend on the airframe'''
    props = {n: dict(r, include=r['include'] and r['role'] == 'propulsion') for n, r in ac['rotors'].items()}
    if not wake_settings.get('interactions', True) or not any(r['include'] for r in props.values()):
        return {}
    alone = dict(ac, rotors=props, surfaces={}, bodies={})
    rotor = run_rotor(alone, flight, dict(rotor_settings, trim=False, simulate=None), weight=dict(W=1.0, CG=np.zeros(3)))
    return run_wake(alone, flight, dict(wake_settings, interactions=False), rotor=rotor)['rotors']


class _MarginOf:
    '''
    The static margin of a design whose sizes and places differ from a base one, as run_stability
    finds it (at the flight condition, with the slipstream of the propellers): self(ac, weight, full) ->
    dict(SM, SM_design, SM_cases {loading case; empty when not full and not needed}, x_np [m], alpha, de [deg]). refresh(ac) works out the
    aerodynamics of the surfaces; a surface of the same shape in another size then keeps its coefficients
    (another Reynolds number is seen at the next refresh).
    '''

    def __init__(self, flight, at, propellers):
        self.V, self.h, self.flight, self.at, self.propellers = float(flight['V']), float(flight['h']), flight, at, propellers
        _, _, self.rho, _, self.a_sound = AE.ISA(self.h)
        self.base = {}

    def refresh(self, ac):
        names = [n for n, s in ac['surfaces'].items() if s['include']]
        aero = _stability_aero(ac, names, self.flight, None)
        self.base = {n: (float(ac['surfaces'][n]['c_root']), aero[n]) for n in names}

    def _sized(self, name, s):
        c_root, r = self.base[name]
        if s['c_root'] == c_root:
            return r
        both = GEO.surface_totals(s)
        return dict(r, S=both['S'], b=both['b'], AR=both['AR'], MAC=both['MAC'], x_ac=r['x_ac'] * s['c_root'] / c_root)

    def __call__(self, ac, weight, full=True):
        T = GEO.transforms(ac)
        surf = {n: self._sized(n, ac['surfaces'][n]) for n in self.base}
        wake = None
        if self.propellers:
            blown = {n: dict(res, copies=[dict(hub=tuple(hub), basis=GEO.hub_basis(axis))
                                          for hub, axis in GEO.rotor_hubs(ac['rotors'][n], T[n])]) for n, res in self.propellers.items()}
            surfaces = _wake_targets(dict(ac, rotors={}, bodies={}), T)
            wake = dict(rotors=blown, interactions=_wake_interactions(blown, surfaces))
        model = STB.aircraft_model(ac, T, surf, self.rho, self.a_sound, ac['solvers']['downwash'], _drag_areas(ac, T, self.V, self.h), wake)

        def static(W, CG):
            return STB.static_analysis(model, CG, W * G, self.V, curves=False, names=('Cm_alpha',))
        own = static(weight['W'], weight['CG'])
        cases = {c['name']: static(c['W'], c['CG'])['SM'] for c in loading_cases(ac, weight)} if full or self.at == 'cases' else {}
        return dict(SM=min([own['SM']] + (list(cases.values()) if self.at == 'cases' else [])), SM_design=own['SM'], SM_cases=cases,
                    x_np=own['x_np'], alpha=float(np.degrees(own['trim']['alpha'])), de=float(np.degrees(own['trim']['de'])),
                    elevator=own['trim']['elevator'])


def _hover_share(ac, weight, rotor_settings, h):
    '''hover of a resized design: dict(TW (all lift rotors at their largest thrust), share (of the most loaded one), ok), or None'''
    T = GEO.transforms(ac)
    lift = lift_thrust(ac, T, h, rotor_settings)
    if lift is None:
        return None
    hubs = [(n, hub) for n in ac['rotors'] if ac['rotors'][n]['include'] and ac['rotors'][n]['role'] == 'lift'
            for hub, _ in GEO.rotor_hubs(ac['rotors'][n], T[n])]
    thrust, ok = MF.HoverBalance([hub for _, hub in hubs], weight['CG'], weight['W'] * G)
    most = max(t / lift['each'][n] if lift['each'][n] > 0 else np.inf for t, (n, _) in zip(thrust, hubs))
    return dict(TW=lift['T'] / (weight['W'] * G), share=float(most), ok=ok)


SPARE_THRUST = 1.05               # propellers flown in the mission get this much more than it needs: at the very largest thrust the
                                  # collective has no way left


class _PowerNeeds:
    '''
    What the mission, the chart and the hover ask of the battery and the rotors of a design, compared with the rotors of
    the design ac (upgraded) it is made with. s: RESIZE settings;  TW_hover: hover thrust / weight asked for (or None)
    '''

    def __init__(self, ac, s, mission, rotor_settings, transition, h_hover, TW_hover):
        self.ac, self.s, self.mission, self.transition, self.TW_hover = ac, s, mission, transition, TW_hover
        T = GEO.transforms(ac)
        self.prop = propulsion_of(ac, T, fans=False)     # the propellers alone: the fans keep their size and rpm
        fans = _propulsion_fans(ac, T)
        self.fans = EDF.FanMap(fans, AE.ISA(0.0)[2], AE.ISA(0.0)[4]) if fans else None
        self.count = dict(propulsion=self.prop.map.count if self.prop else 0, lift=0)
        lift = lift_thrust(ac, T, h_hover, rotor_settings, fans=False)
        self.lift = lift['T'] if lift and np.isfinite(lift['T']) else None      # largest hover thrust of the lift rotors now [N]
        both = lift_thrust(ac, T, h_hover, rotor_settings)
        self.lift_fans = both['T'] - (lift['T'] if lift else 0.0) if both and np.isfinite(both['T']) else 0.0   # (of the lift fans)
        self.rotors, self.groups = _lift_rotors(ac, T, {**ROTOR, **(rotor_settings or {})})
        self.count['lift'] = len(self.rotors)
        _, _, rho, mu_air, a_sound = AE.ISA(h_hover)
        self.air = (rho, a_sound, mu_air)
        self.cut = 1.0                            # share of the stretched segments that can be had (a conflict)

    def scaled(self, f):
        '''the SZ.Propulsion of propellers changed by the factors f (SZ.Similar)'''
        limits = {n: None if P is None else P * f.P for n, P in self.prop.limits.items()}
        return SZ.Propulsion(SZ.ScaledMap(self.prop.map, f), limits)

    def with_fans(self, prop):
        '''the SZ.Propulsion prop (scaled propellers) with the propulsion fans as they are beside it (SZ.CombinedMap)'''
        if self.fans is None:
            return prop
        limits = dict(prop.limits, **{g['name']: g['fan']['P_max'] for g in self.fans.groups})
        return SZ.Propulsion(SZ.CombinedMap(prop.map, self.fans), limits)

    def fly(self, design, weight, segments):
        '''(run_mission results, factor on the thrust of the propellers it took: 1.0 when its own can fly it)'''
        k, first = 1.0, None
        for _ in range(10):
            d = design
            if k > 1.0:
                f, keep = SZ.Similar(*SZ.factors('radius', k)), dict(self.s, rotor_mass='keep')
                d = dict(design, rotors={n: SZ.resized(r, f, keep) if r['role'] == 'propulsion' else r for n, r in design['rotors'].items()})
            try:
                return run_mission(d, dict(self.mission, segments=segments), weight=weight, transition=self.transition), k
            except ValueError as err:
                first = first or err
                if not self.prop or not any(text in str(err) for text in ('cannot make', 'cannot sustain')):
                    break
                k *= 1.4
        raise first

    def _demands(self, res, chart, W, now):
        '''
        the thrust all propellers have to give: [dict(T, V, rho, what)], less what the propulsion fans give at full throttle
        there (the fans are not resized); now: the propellers' SZ.Propulsion, with which the chart was made
        '''
        out = []
        for seg in res['segments'] if res else ():
            if np.isfinite(seg['T_prop']) and seg['T_prop'] > 0:
                V = (seg['x1'] - seg['x0']) / (seg['t1'] - seg['t0']) if seg['kind'] == 'transition' else seg['V']
                out.append(dict(T=SPARE_THRUST * seg['T_prop'], V=float(V), rho=AE.ISA(0.5 * (seg['h0'] + seg['h1']))[2], top=MP.COLLECTIVES[1],
                                what='mission: %s' % seg['name']))
        at, own = (chart or {}).get('at'), (chart or {}).get('design')      # (own: at the wing loading of the design itself)
        if at and own['found']:
            need, z = own['needs'][own['by']], chart['settings']
            typed = at['value'] / need if z['TW' if z['axis'] == 'TW' else 'PW'] is not None and np.isfinite(need) and need > 0 else 1.0
            for key, c in own['found'].items():
                rho, TW, V = AE.ISA(float(c['h']))[2], float(c['TW'][0]), float(c['V'][0])
                if not np.isfinite(V):            # (a climb: at the speed that asks for the least static thrust)
                    V = float(c['V_TW_static'][0])
                    TW = float(c['TW_static'][0]) * now.full(V, rho)['T'] / now.static() if np.isfinite(V) else np.nan
                if np.isfinite(TW):
                    out.append(dict(T=TW * typed * W, V=V, rho=rho, top=None, what=SZ.REQUIREMENTS[key][0].lower()))
        if self.fans is not None:                 # the propellers give what the fans at full throttle do not
            for d in out:
                d['T'] = d['T'] - self.fans.full(d['V'], None, d['rho'])[0]
            out = [d for d in out if d['T'] > 0.0]
        return out

    def _lift_power(self, T_each, f):
        '''the largest shaft power [W] of a lift rotor changed by f at the thrust T_each [N]'''
        out = 0.0
        for g in self.groups.values():
            T = T_each / f.T
            if g.control == 'rpm':
                T_0, Q_0 = g.axial(g.theta, g.W, self.air, 0.0)
                P = Q_0 * g.W * (T / T_0) ** 1.5
            else:
                P = g.torque(min(T, g.thrust_limit(self.air) * (1.0 - 1e-6)), self.air)[0] * g.W
            out = max(out, P * f.P)
        return float(out)

    def assess(self, design, weight, chart, f_prop, f_lift, segments=None):
        '''
        design: with propellers and lift rotors changed by the factors f_prop, f_lift (SZ.Similar) from those of ac.
        Returns dict(mission (results), enlarged (its propellers were too weak for it), stretch, segments, E [Wh], battery (mass
        [kg], by), demands, k (thrust factor of the propellers of ac that gives them all, or None), critical (what sets it), motors
        {role: largest shaft power of one rotor [W]}, grows (the part of E that goes with the mass)).
        '''
        s, M = self.s, float(weight['W'])
        W, segs = M * G, segments or self.mission['segments']
        res, grown = self.fly(design, weight, segs)
        kind = s['battery'] if s['battery'] in SZ.STRETCHED else 'mission'
        stretch = 1.0
        if segments is None:
            if kind != 'mission':
                stretch = SZ.stretch_factor(res, kind, s[kind])
            stretch *= self.cut
        E = SZ.shares(res, kind)['E']
        E, now = E[0] + stretch * E[1], self.scaled(f_prop) if self.prop else None
        reserve, e_spec = self.mission['reserve'], self.mission['e_spec']
        t = SZ.shares(res, kind)['t']
        out = dict(mission=res, enlarged=grown > 1.0, stretch=stretch, segments=SZ.stretched(segs, kind, stretch) if stretch != 1.0 else segs, E=E,
                   grows=1.0 - self.mission['P_aux'] * (t[0] + stretch * t[1]) / 3600.0 / E,
                   battery=SZ.battery_mass(E, res['P_max'], e_spec, reserve, s['C_max']),
                   demands=self._demands(res, chart, W, now) if self.prop else [], motors={}, k=None, critical='')
        if self.prop and out['demands']:
            out['k'] = SZ.thrust_factor(self.prop, out['demands'], s['prop_by'])
            load = []
            for d in out['demands']:
                T = min(d['T'], now.full(d['V'], d['rho'])['T'] * (1.0 - 1e-6))
                load.append(now.needed(T, d['V'], d['rho']) / self.count['propulsion'] if T > 0 else 0.0)
            shares = [d['T'] / max(SZ.thrust_to(now, d['V'], d['rho'], d['top']), 1e-9) for d in out['demands']]
            out['critical'] = out['demands'][int(np.argmax(shares))]['what']
            out['used'] = float(max(shares))
            out['motors']['propulsion'] = float(np.nanmax(load + ([] if out['enlarged'] else [x['P_prop'] / self.count['propulsion'] for x in res['segments']])))
        if self.count['lift']:
            most = max([x['T_lift'] for x in res['segments'] if np.isfinite(x['T_lift'])] + [(self.TW_hover or 0.0) * W]) / self.count['lift']
            thrust, _ = MF.HoverBalance([r['hub'] for r in self.rotors], weight['CG'], W)
            power = self._lift_power(max(most, float(np.max(thrust))), f_lift)
            out['motors']['lift'] = max([power] + [x['P_lift'] / self.count['lift'] for x in res['segments']])
        return out


SETTLED = 9                       # passes after which the wing loading no longer follows the suggestion of the chart
HEAVIER = 3.0                     # x the present mass: up to here the largest range is looked for when the wanted one is too long


def _reach(sizer, power, WS, lo):
    '''
    (the largest part of the battery between lo and 1 with which a design closes at the present place without getting
    HEAVIER times as heavy, or None;  why none closes at lo: the solver's reason or the mass it gets, '' when one does)
    '''
    hi, why = 1.0, []

    def closes(x):
        power.part = x
        sizer._last = None
        p = sizer._try(sizer.here or 0.0, 1.0, WS, margin=False)
        if 'bad' in p:
            why[:] = [p['bad']]
        elif p['mass'] > HEAVIER * sizer.before['mass']:
            why[:] = ['the design closes at %.1f times its present mass, above the %g times looked at' % (p['mass'] / sizer.before['mass'], HEAVIER)]
        else:
            return True
        return False
    if not closes(lo):
        return None, why[0]
    for _ in range(12):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if closes(mid) else (lo, mid)
    return lo, ''


def _fan_resize_notes(design, mass):
    '''
    The ducted fans are not resized (Stage 2 of Docs/EDF_Integration_Plan.md): a note with the thrust of every role of
    fans at full throttle at rest at sea level and its thrust to weight at the mass M [kg] of the new design.
    '''
    ac = upgrade(design)
    T = GEO.transforms(ac)
    _, _, rho, _, a_sound = AE.ISA(0.0)
    notes = []
    for role, label in (('propulsion', 'propulsion fans'), ('lift', 'lift fans')):
        groups = [(n, f) for n, f in ac['fans'].items() if f['include'] and f['role'] == role and f['positions']]
        if groups:
            thrust = sum(len(GEO.rotor_hubs(f, T[n])) * EDF.full(f, 0.0, rho, a_sound)['T'] for n, f in groups)
            notes.append('the %s keep their size and rpm (they are not resized): %.1f N at rest at sea level, a thrust to '
                         'weight of %.2f for the new design' % (label, thrust, thrust / (mass * G)))
    return notes


def run_resize(aircraft, flight=FLIGHT, resize=RESIZE, sizing=SIZING, settings=PERFORMANCE, weight=None, mission=MISSION,
               rotor_settings=ROTOR, wake_settings=WAKE, verbose=False, progress=None, transition=TRANSITION):
    '''
    Resizes a design (Design/AircraftSizing.py, Resizing/). With a main wing: the wing area for the wing loading of the T/W
    against W/S chart (the chosen point, else the suggested one), the tails for their volume ratios, and the place of the
    wing, of a point mass, or of the wing with the lift rotors for the static margin. With and without one: the battery
    for the mission, a range or an endurance, the propellers for the chart and the mission, and the lift rotors for the
    hover thrust to weight ratio (SIZING TW_hover). The mass, the CG, the chart, the mission, the aerodynamics and the
    stability are those of run_weight, run_sizing, run_mission and run_stability, repeated until nothing changes. The
    given design is not changed.

    progress : None, or a function(text) called before every pass;  transition : for the transition power of the mission

    Returns
    -------
    dict: ok (every target met), applies (the new design may be used: ok, or conflict 'warn'), note, aircraft
          (the new design, None when there is none), before, after (points of Resizer: ac, mass, CG, geo, WS,
          SM, SM_design, SM_cases, x_np, alpha, de, chart (run_sizing at it), hover, power (_PowerNeeds.assess, or None)), reasons (of a
          conflict), share, WS (the wing loading used, None = wing area kept), WS_from ('chosen', 'suggested'), scan (the margins over the
          range), segments (of the mission the battery is made for, None when they are the given ones), sized (what was
          sized of 'battery', 'propulsion', 'lift'), passes, designs (worked out), settings, notes, log (text)
    '''
    ac = upgrade(aircraft)
    s, z = {**RESIZE, **(resize or {})}, {**SIZING, **(sizing or {})}
    mission = {**MISSION, **(mission or {})}
    SZ.check_resize(s)
    winged = any(x['include'] and x['role'] == 'wing' for x in ac['surfaces'].values())
    roles = {role: any(r['include'] and r['role'] == role and r['positions'] for r in ac['rotors'].values()) for role in ('propulsion', 'lift')}
    if not winged and not roles['lift']:
        return _no_wing(ac, 'resizing needs one, or lift rotors.', verbose)
    tell = progress or (lambda text: None)
    log, notes, reasons = io.StringIO(), [], []
    if weight is None:
        weight = run_weight(ac)
    h_hover = float((settings or {}).get('h_runway') or 0.0)
    if not winged:
        if any(s[k] is not None for k in SZ.TARGETS):
            notes.append('without a main wing only the battery, the payload and the lift rotors are sized')
        s = dict(s, SM=None, V_H=None, V_V=None, wing='keep', move='wing', fuselage='keep')

    # what follows the mass of the design
    power = SZ.Powertrain(ac, s)
    sized = []
    if s['battery'] != 'keep':
        if mission['battery_mass'] is not None:
            raise ValueError('Resizing: the mission has a typed battery mass; clear it, so that the point mass "battery" counts')
        if power.battery_name is None:
            if s['battery'] != 'mission':
                raise ValueError('Resizing: the design has no point mass called "battery"')
            notes.append('the design has no point mass called "battery": no battery is sized')
        else:
            sized.append('battery')
    if s['propulsion'] != 'none' and roles['propulsion'] and winged:
        sized.append('propulsion')
    if s['propulsion'] == 'both' and roles['lift']:
        if z['TW_hover'] is None:
            notes.append('no hover thrust to weight is asked for: the lift rotors stay as they are')
        else:
            sized.append('lift')
    needs = _PowerNeeds(ac, s, mission, rotor_settings, transition, h_hover, z['TW_hover']) if sized or s['payload'] is not None else None
    if 'lift' in sized and needs.lift is None:
        raise ValueError('Resizing: the largest thrust of the lift rotors is not known (give a highest rpm or a largest shaft power)')

    def weigh(design):
        w = run_weight(design)
        return w['W'], w['CG'], w

    def lowest(found, slack):
        '''
        the design's own wing loading needs at most (1 + slack) times the least thrust of the chart (which moves on a flat
        curve; not when the least lies at a limit, which can be met exactly)
        '''
        own, at = found['design'], found['at']
        return (own['by'] is not None and own['needs'][own['by']] <= (1.0 + slack) * at['needs'][at['by']]
                and max(own['WS'], at['WS']) < found['WS_limit'] * (1.0 - 1e-3))

    def chart(design, w, propulsion=None):
        if not SZ.active(z) or not winged:
            return {}
        return run_sizing(design, z if propulsion is None else dict(z, TW_hover=None), settings, weight=w, mission=mission,
                          rotor_settings=rotor_settings, propulsion=propulsion)

    def assess(design, w, found, f_prop=SZ.Similar(), f_lift=SZ.Similar(), by=needs, segments=None):
        '''_PowerNeeds.assess; None (with a note) when the mission cannot be flown for another reason than its propellers'''
        try:
            return by.assess(design, w, found, f_prop, f_lift, segments)
        except ValueError as err:
            if 'Resizing' in str(err) or s['battery'] in ('range', 'endurance'):
                raise
            text = 'the mission cannot be flown (%s)' % err
            if text not in notes:
                notes.append(text)
            return None

    def follow(a, M):
        '''the needs of an assessment at the mass M go into the powertrain; returns the largest relative error it had'''
        found = {}
        if 'battery' in sized:
            found['battery'] = a['battery'][0]
        if 'propulsion' in sized and a['k'] is not None:
            found['propulsion'] = a['k'] * fix
        if 'lift' in sized and z['TW_hover'] * G * M > needs.lift_fans:     # (the lift rotors give what the lift fans do not)
            found['lift'] = (z['TW_hover'] * G * M - needs.lift_fans) / needs.lift * fix
        error = 0.0
        for what, value in found.items():
            line = power.battery if what == 'battery' else power.k[what]
            if line is None:
                line, error = SZ.Line(M, value, a['grows'] if what == 'battery' else 1.0), np.inf
            else:
                error = max(error, abs(line(M) / value - 1.0))
                line.meet(M, value)
            if what == 'battery':
                power.battery = line
            else:
                power.k[what] = line
        power.rated = {role: P * (1.0 + s['motor_reserve']) / M for role, P in a['motors'].items()}
        return error

    with redirect_stdout(log), warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        tell('the design as it is')
        blow = {**ROTOR, **(rotor_settings or {})}, {**WAKE, **(wake_settings or {})}
        if winged:
            margin = _MarginOf(flight, s['margin_at'], _propeller_wakes(ac, flight, *blow))
            margin.refresh(ac)
        else:
            def margin(design, w, full=True):
                return dict(SM=np.nan, SM_design=np.nan, SM_cases={}, x_np=np.nan, alpha=np.nan, de=np.nan, elevator=False)
        shape = {k: z[k] for k in ('AR', 'taper', 'sweep')} if s['wing'] == 'chart' and winged else {}
        sizer = SZ.Resizer(ac, s, weigh, margin, shape, power if needs else None)
        before, now, WS, trail, res = sizer.before, None, None, None, None
        before['chart'] = chart(ac, before['weight'])
        if s['wing'] == 'chart' and winged:
            at = before['chart'].get('at')
            WS = float(z['WS']) if z['WS'] is not None else float(at['WS']) if at else None
            if WS is None:
                why = before['chart'].get('reason') or 'no requirement and no chosen W/S'
                notes.append('the chart has no point (%s): the wing keeps its area' % (why[:1].lower() + why[1:]))
        if any(x is not None for x in shape.values()):
            margin.refresh(SZ.build(ac, SZ.start_changes(), s, shape))
        fix = 1.0005                              # (a little more, for the rounding at the end)
        at = before['chart'].get('at')
        before['power'] = assess(ac, before['weight'], dict(before['chart'], design=at) if at and WS is not None else before['chart']) if needs else None
        if needs and before['power'] is None:         # (no mission to size for)
            sized = [x for x in sized if x == 'lift']
            before['power'] = None
        if sized:
            follow(before['power'] or dict(battery=(0.0, ''), k=None, motors={}, grows=1.0), before['mass'])
        loose = z['WS'] is None and WS is not None     # (the suggestion moves with the design)
        unsized, carried = [], None                # (why the last battery did not close; why none at all does)
        for passes in range(1, 16):
            tell('pass %d' % passes)
            res = sizer.solve(WS, res)
            now = res['point']
            if now is None and 'battery' in sized and before['power'] is not None:
                # nothing closes with this battery: the largest one that does
                kind = s['battery']
                E = SZ.shares(before['power']['mission'], kind)['E']
                short = E[0] / (E[0] + needs.cut * before['power']['stretch'] * E[1])
                most, stuck = _reach(sizer, power, WS, short)
                unsized = list(res['reasons'])
                power.part, sizer._last, res = 1.0, None, None
                if most is None:                  # (not even the battery for the segments that are not stretched)
                    what = 'typed mission' if kind == 'mission' else '%s of %g %s' % (kind, s[kind], 'km' if kind == 'range' else 'min')
                    carried = '%s (not even with the battery for the %s without %s)' % (
                        stuck, what, {'mission': 'its cruise and loiter', 'range': 'its cruise', 'endurance': 'its loiter'}[kind])
                    break
                needs.cut *= max(0.0, (most - short) / (1.0 - short))
                power.battery.value, power.battery.slope = most * power.battery.value, most * power.battery.slope
                continue
            if now is None:
                break
            # (the closest design of a conflict lies on a flat top, one that cannot carry its battery close to where nothing closes)
            done, loosely = True, (1.0 if res['ok'] else 3.0) * (1.0 if needs is None or needs.cut >= 1.0 else 10.0)
            f_prop, f_lift = power.factors('propulsion', now['mass']), power.factors('lift', now['mass'])
            pushed = needs.with_fans(needs.scaled(f_prop)) if 'propulsion' in sized else None
            if winged:
                SM = now['SM']
                if pushed is not None:
                    margin.propellers = _propeller_wakes(now['ac'], flight, *blow)
                margin.refresh(now['ac'])
                now.update(margin(now['ac'], now['weight'], False))
                done = abs(now['SM'] - SM) < 2e-5 * loosely ** 2
            now['chart'] = chart(now['ac'], now['weight'], pushed) if loose or needs else {}
            at = now['chart'].get('at')
            if loose and at:
                was, trail = trail, (WS, float(at['WS']))
                if abs(trail[1] / WS - 1.0) >= 1e-3 * loosely and not lowest(now['chart'], 2e-3):
                    # (where the suggestion meets the wing loading, with its slope over the last two passes)
                    slope = (trail[1] - was[1]) / (WS - was[0]) if was and abs(was[0] / WS - 1.0) > 1e-4 else 0.0
                    WS, done = float(WS + (trail[1] - WS) / (1.0 - min(max(slope, -4.0), 0.5))), False
                    if passes == SETTLED:
                        loose = False
                        notes.append('the lowest point of the chart keeps moving with the design: the wing loading is held at %.1f N/m^2' % WS)
            if sized and before['power'] is not None:
                a = assess(now['ac'], now['weight'], now['chart'], f_prop, f_lift)
                if a is None:
                    break
                done = follow(a, now['mass']) < 1e-3 * loosely and done
            if done and res['width'] < 0.01:
                break
        else:
            notes.append('still changing a little after %d passes' % passes)
        after, design, segments, last = None, None, None, None
        reasons = list(res['reasons']) if res else [carried] if carried else unsized
        if res and not res['ok']:
            reasons = sizer.explain(res, WS)
        if now is not None:
            design = SZ.tidy(now['ac'], ac)
            w = run_weight(design)
            final = _PowerNeeds(design, s, mission, rotor_settings, transition, h_hover, z['TW_hover']) if needs else None
            found = chart(design, w)
            if final and before['power'] is not None:
                segments = a['segments'] if 'battery' in sized and a else None
                last = assess(design, w, found, by=final, segments=segments or mission['segments'])
                if last and 'battery' in sized:   # (the battery of this very design)
                    exact = float(np.ceil(1000.0 * last['battery'][0] - 1e-6) / 1000.0)
                    design['point_masses'] = [(n, exact if n == power.battery_name else m, p, u) for n, m, p, u in design['point_masses']]
                    w = run_weight(design)
                    last, found = assess(design, w, found, by=final, segments=segments or mission['segments']), chart(design, w)
                if last and s['motors']:
                    for n, r in design['rotors'].items():
                        if r['include'] and r['role'] in last['motors'] and r['positions']:
                            r['P_max'] = float(np.ceil(last['motors'][r['role']] * (1.0 + s['motor_reserve'])))
                    found = chart(design, w)
            if winged:
                margin.propellers = _propeller_wakes(design, flight, *blow) if 'propulsion' in sized else margin.propellers
                margin.refresh(design)
            after = sizer.point_of(design, now['m'])
            at = (found or {}).get('at')
            if at and z['WS'] is None and WS is not None and abs(at['WS'] / after['WS'] - 1.0) > 0.02 and not lowest(found, 0.01):
                notes.append('the chart of the finished design has its lowest point at W/S = %.0f N/m^2, this design has %.0f%s' % (
                    at['WS'], after['WS'], ' (the largest power of its motors changes the curves)' if s['motors'] else ''))
            after['chart'], after['power'] = found, last
            for p in (before, after):
                p['hover'] = _hover_share(p['ac'], p['weight'], rotor_settings, h_hover)
            for role in dict.fromkeys(power.short):
                if role == 'lift':
                    reasons.append('the lift rotors reach %s at a radius of %.3f m: the hover thrust to weight is %.2f instead of %g' % (
                        power.touch, max(r['R'] for r in design['rotors'].values() if r['role'] == 'lift' and r['include']), after['hover']['TW'], z['TW_hover']))
                else:
                    reasons.append('the propellers reach the typed largest radius and are too weak (%s)' % (last or {}).get('critical', ''))
        if needs and needs.cut < 1.0 and carried is None:
            flown, kind = last['mission'] if last else None, s['battery']
            most = ('%.0f %% of its cruise and loiter' % (100.0 * needs.cut) if kind == 'mission' or flown is None else
                    'about %.3g km' % flown['dist'] if kind == 'range' else 'about %.3g min' % (flown['t_total'] / 60.0))
            what = 'typed mission' if kind == 'mission' else '%s of %g %s' % (kind, s[kind], 'km' if kind == 'range' else 'min')
            reasons.insert(0, 'the battery for the %s cannot be carried: up to %g times its present mass the design closes for %s' % (what, HEAVIER, most))
        good = bool(res and res['ok']) and not reasons
        stop = not good and s['conflict'] == 'stop'
        given = mission['segments']
        out = dict(ok=good, applies=(good or s['conflict'] == 'warn') and design is not None, before=before,
                   after=None if stop else after, aircraft=None if stop else design, reasons=reasons, share=res['share'] if res else 1.0, WS=WS,
                   scan=[dict(place=sizer.place(p), SM=p['SM'], mass=p['mass'], V_H=(p['geo']['tails']['V_H'] or {}).get('V'),
                              V_V=(p['geo']['tails']['V_V'] or {}).get('V')) for p in (res['scan'] if res else [])],
                   passes=passes, designs=sizer.count, settings=s, targets=SZ.wanted(s), sized=sized, TW_hover=z['TW_hover'],
                   segments=segments if segments is not None and segments != given and not stop else None, reserve=mission['reserve'],
                   WS_from='' if WS is None else 'chosen' if z['WS'] is not None else 'suggested')
        out['note'] = '' if good else ('The targets exclude each other: ' if design is not None else 'No design: ') + '; '.join(reasons)
        if after is not None:
            notes += SZ.resize_notes(out)
            notes += _fan_resize_notes(design or ac, after['mass'])
            for role, what in (('propulsion', 'propellers'), ('lift', 'lift rotors')):
                if role in sized and power.k[role] is None and (needs.fans if role == 'propulsion' else needs.lift_fans):
                    notes.append('the %s fans alone give the thrust asked for: the %s stay as they are' % (
                        'propulsion' if role == 'propulsion' else 'lift', what))
        out['notes'] = notes
        SZ.resize_report(out)
    out['log'] = log.getvalue() + _warning_text(caught)
    if verbose:
        print(out['log'], end='')
    return out


# ------------------------------------------------------------------------------
# Multicopter frame
# ------------------------------------------------------------------------------
def run_frame(aircraft, weight=None, rotor=None, flight=FLIGHT, verbose=False):
    '''
    Multicopter engineering (MulticopterFrame.py).

    For any design with lift rotors: the hover thrust of every lift rotor
    from force and moment balance about the CG, and the thrust margin (the
    maximum thrust of a rotor is the highest value of its collective sweep).
    For a multicopter design also the frame: mass breakdown, drag area, and
    per arm the bending stress with its margin of safety, the tip deflection
    and the first bending frequency against the rotor speed. A lift rotor
    belongs to the arm whose tip is nearest (within half an arm length).

    weight, rotor : run_weight and run_rotor results (computed if None)

    Returns
    -------
    dict: design,
          balance = None or dict(rotors=[dict(name, group, pos, T_hover,
                    T_max [N], throttle = T_hover / T_max, arm)], ok, TW
                    (total maximum thrust / weight), W [N], CG),
          frame = None or dict(arms=[MulticopterFrame.ArmChecks results],
                  rows (mass breakdown), mass [kg], drag_area [m^2],
                  drag_parts, tips (n, 3) [m, aircraft frame], unassigned
                  (lift rotors not at an arm tip), section=(A, I, Z)),
          log (text)
    '''
    ac = upgrade(aircraft)
    T = GEO.transforms(ac)
    if weight is None:
        weight = run_weight(ac)
    if rotor is None:
        rotor = run_rotor(ac, flight, ROTOR, weight=weight)
    W, CG = weight['W'] * G, np.asarray(weight['CG'])

    rotors = []
    for name, rot in ac['rotors'].items():
        if rot['include'] and rot['role'] == 'lift' and name in rotor['rotors']:
            T_max = float(np.nanmax(rotor['rotors'][name]['sweep']['T']))
            for i, (hub, _) in enumerate(GEO.rotor_hubs(rot, T[name])):
                rotors.append(dict(name='%s #%d' % (name, i + 1), group=name, pos=hub, T_max=T_max,
                                   mass=rot['mass'], rpm=rot['rpm'], blades=rot['N'], arm=None))
    balance, frame = None, None
    log = io.StringIO()
    with redirect_stdout(log), warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        if rotors:
            thrust, ok = MF.HoverBalance([r['pos'] for r in rotors], CG, W)
            for r, t in zip(rotors, thrust):
                r['T_hover'], r['throttle'] = float(t), float(t / r['T_max']) if r['T_max'] > 0 else np.inf
            balance = dict(rotors=rotors, ok=ok, TW=sum(r['T_max'] for r in rotors) / W, W=W, CG=CG)
            print('[hover balance] %d lift rotors carry %.2f N about the CG (%.4f, %.4f, %.4f) m'
                  % ((len(rotors), W) + tuple(np.round(CG, 9) + 0.0)))     # (no "-0.0000")
            print('  %-10s %9s %9s %9s %10s %10s %9s' % ('rotor', 'x [m]', 'y [m]', 'z [m]',
                                                         'hover [N]', 'max [N]', 'hover/max'))
            for r in rotors:
                print('  %-10s %9.4f %9.4f %9.4f %10.2f %10.2f %8.0f %%'
                      % (r['name'], r['pos'][0], r['pos'][1], r['pos'][2], r['T_hover'], r['T_max'],
                         100.0 * r['throttle']))
            print('  thrust to weight (all rotors at maximum): %.2f' % balance['TW'])
            if not ok:
                print('  NOT BALANCED: the CG lies outside the lift rotors, or they are in one line')
            print()
        else:
            print('[hover balance] no lift rotors\n')

        if ac['design'] == 'multicopter':
            # the frame with the numbers of its materials (arm density, modulus, strength)
            fr, made_of = material_values(ac, ac['frame'], 'frame', 'frame')
            lay = MF.Layout(fr)
            tips = GEO.frame_tips(fr, T['body'])
            for r in rotors:
                d = np.linalg.norm(tips - r['pos'], axis=1)
                j = int(np.argmin(d))
                if d[j] < 0.5 * lay['arms'][j]['length']:
                    r['arm'] = j
            per_tip = 2 if fr.get('coaxial', False) else 1
            loads = []
            for j in range(len(lay['arms'])):
                mine = [r for r in rotors if r['arm'] == j]
                loads.append(dict(T_hover=sum(r['T_hover'] for r in mine),
                                  T_max=sum(r['T_max'] for r in mine),
                                  m_tip=sum(r['mass'] for r in mine) + fr['mount_mass'] * per_tip,
                                  rpm=mine[0]['rpm'] if mine else None,
                                  blades=mine[0]['blades'] if mine else None))
            arms = MF.ArmChecks(fr, loads)
            mass, _, rows = MF.Weight(fr, verbose=True)
            f, f_parts = MF.DragArea(fr)
            frame = dict(arms=arms, rows=rows, mass=mass, drag_area=f, drag_parts=f_parts, tips=tips,
                         unassigned=[r['name'] for r in rotors if r['arm'] is None],
                         section=MF.TubeSection(fr['arm_section'], fr['arm_d'], fr['arm_t']),
                         sigma_allow=fr['sigma_arm'], safety=fr['safety'], band=fr['resonance'],
                         arm_material=made_of['arms'], E_arm=fr['E_arm'])
            print('  drag area in forward flight: %.4f m^2 (arms %.4f, hub %.4f)\n'
                  % (f, f_parts['arms'], f_parts['hub']))
            print('[frame arms] cantilever from the plate edge, ultimate = %.2f x maximum thrust, '
                  'allowable %.0f MPa' % (fr['safety'], fr['sigma_arm'] / 1e6))
            print('  arm material: %s (E = %.1f GPa)' % (made_of['arms'], fr['E_arm'] / 1e9))
            print('  %-4s %7s %7s %9s %9s %9s %7s %9s %8s %8s %8s  %s'
                  % ('arm', 'angle', 'free', 'T_hover', 'T_max', 'sigma_u', 'MS', 'defl_max',
                     'f1 [Hz]', '1/rev', 'bl.pass', ''))
            for j, c in enumerate(arms, 1):
                flag = 'RESONANCE' if c['resonance'] else ''
                if c['MS'] < 0:
                    flag = ('OVERSTRESSED  ' + flag).strip()
                if c['T_max'] == 0:
                    flag = ('no rotor  ' + flag).strip()
                print('  %-4d %6.1f° %6.3fm %8.1fN %8.1fN %6.1fMPa %+7.2f %7.2fmm %8.1f %8.1f %8.1f  %s'
                      % (j, c['angle'], c['free'], c['T_hover'], c['T_max'], c['sigma_ult'] / 1e6,
                         min(c['MS'], 999.0), c['defl_max'] * 1e3, c['f1'], c['f_rev'], c['f_bpf'], flag))
            if frame['unassigned']:
                print('  not at an arm tip (no arm carries them): ' + ', '.join(frame['unassigned']))
            print()

    text = log.getvalue() + _warning_text(caught)
    if verbose:
        print(text, end='')
    return dict(design=ac['design'], balance=balance, frame=frame, log=text)


# ------------------------------------------------------------------------------
# Ducted fans (Propulsion/EDF.py; Stage 1 of Docs/EDF_Integration_Plan.md)
# ------------------------------------------------------------------------------
FAN_NOTE = ('the mission and the performance use the fans (rpm trimmed, the drag of the ducts added); the stability, '
            'the hover and the forward-flight analyses do not use them yet')


def run_fans(aircraft, flight=FLIGHT, settings=FANS, rotor_settings=ROTOR, verbose=False, mission=MISSION):
    '''
    Every included ducted fan group at the flight condition and over the flight
    speed (EDF.point, EDF.sweep). The flow is along the fan's axis: a
    propulsion fan flies at flight['V'], a lift fan at the climb speed
    rotor_settings['climb'] (as the rotor groups do); both at their own rpm, in
    the air of the standard atmosphere at flight['h']. The curves of the
    Ducted fans tab (EDF.curves, with the settings powers, thrusts, V_max,
    P_point and eta of FANS; eta None: the motor and ESC efficiencies of
    mission) are added to every group as curves.

    Returns
    -------
    dict: fans = {name: dict(role, count, V [m/s], point (EDF.point at V: T, Ps,
                  Ve, phi, psi, eta_f, delta, b1, b2, a2, ... per fan), blade
                  (EDF.blade_of), size (EDF.size), sweep (EDF.sweep), lines
                  (EDF.lines at the j of rest, of V and of zero thrust),
                  T_total [N], P_total [W] (all fans of the group), full (EDF.full at V: full
                  throttle, the typed rpm or less where P_max limits it), f_duct (drag area of
                  one duct at V [m^2], EDF.duct_area), D_duct (drag of all its ducts at V [N]),
                  curves (EDF.curves))},
          rho [kg/m^3], a [m/s], h [m], eta (motor x ESC), notes (texts), log
    '''
    ac = upgrade(aircraft)
    settings = {**FANS, **(settings or {})}
    if int(settings['points']) < 3:
        raise ValueError('Ducted fans: the curves need at least 3 points')
    eta = settings['eta']
    if eta is None:
        mission = {**MISSION, **(mission or {})}
        eta = mission['eta_motor'] * mission['eta_esc']
    if not 0.0 < eta <= 1.0:
        raise ValueError('Ducted fans: the motor x ESC efficiency must be above 0 and at most 1')
    for key, label in (('powers', 'battery powers'), ('thrusts', 'thrusts')):
        if settings[key] is not None and (not len(settings[key]) or min(settings[key]) <= 0.0):
            raise ValueError('Ducted fans: the %s must be positive (or none given)' % label)
    for key, label in (('V_max', 'last speed of the curves'), ('P_point', 'battery power of the fan line')):
        if settings[key] is not None and not settings[key] > 0.0:
            raise ValueError('Ducted fans: the %s must be positive (or none given)' % label)
    T = GEO.transforms(ac)
    _, _, rho, mu, a = AE.ISA(flight['h'])
    out = {}
    log = io.StringIO()
    with redirect_stdout(log), warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        groups = {n: f for n, f in ac['fans'].items() if f['include']}
        if not groups:
            print('[ducted fans] none included')
        for name, fan in groups.items():
            count = len(GEO.rotor_hubs(fan, T[name]))
            V = float(flight['V'] if fan['role'] == 'propulsion' else rotor_settings.get('climb', 0.0))
            p = EDF.point(fan, V, rho, a)
            sw = EDF.sweep(fan, rho, a, n=int(settings['points']))
            U = p['U']
            lines = EDF.lines(fan, [0.0, V / U, sw['V_zero'] / U])
            f_duct = EDF.duct_area(fan, V, rho, mu, a)
            out[name] = dict(role=fan['role'], count=count, V=V, point=p, blade=EDF.blade_of(fan), size=EDF.size(fan),
                             sweep=sw, lines=lines, T_total=count * p['T'], P_total=count * p['Ps'],
                             full=EDF.full(fan, V, rho, a), f_duct=f_duct, D_duct=count * 0.5 * rho * V ** 2 * f_duct,
                             curves=EDF.curves(fan, V, rho, mu, a, eta, powers=settings['powers'],
                                               thrusts=settings['thrusts'], V_max=settings['V_max'],
                                               P_point=settings['P_point'], n=int(settings['points'])))
            print('[%s] %d x %s, D = %.0f mm, hub %.2f, eps %.3f, K %.3f, %.0f rpm, blade beta2 %.1f deg, eta_f %.3f'
                  % (name, count, FAN_ROLES[fan['role']].lower(), 1e3 * fan['D'], fan['hub'], fan['eps'], fan['K'],
                     fan['rpm'], p['beta2'], p['eta_f']))
            print('  at V = %.2f m/s (%s), rho = %.4f kg/m^3: phi %.4f  psi %.4f  T %.2f N  Ps %.1f W  Ve %.2f m/s  '
                  'mdot %.4f kg/s' % (V, 'flight speed' if fan['role'] == 'propulsion' else 'climb speed', rho,
                                      p['phi'], p['psi'], p['T'], p['Ps'], p['Ve'], p['mdot']))
            print('  duct share %s  T V / Ps %.3f  angles b1 %.1f  b2 %.1f  a2 %.1f deg  tip Mach %.3f'
                  % ('%.3f' % p['delta'] if np.isfinite(p['delta']) else '-', p['eta'], p['b1'], p['b2'], p['a2'],
                     p['M_tip']))
            print('  group: %.2f N for %.1f W;  thrust falls to zero at %.1f m/s' % (out[name]['T_total'],
                                                                                    out[name]['P_total'], sw['V_zero']))
            top = out[name]['full']
            if top['limited']:
                print('  full throttle: %.0f rpm, where the shaft power reaches P_max = %.0f W: %.2f N per fan'
                      % (top['rpm'], fan['P_max'], top['T']))
            print('  duct drag area %.3e m^2 per fan (%s): %.3f N for the group at this speed'
                  % (f_duct, 'typed' if fan['f_duct'] is not None else 'smooth nacelle', out[name]['D_duct']))
            if p['T'] <= 0.0:
                print('  NO THRUST at this speed: the jet is not faster than the flight')
            if p['M_tip'] > 0.7:
                print('  tip Mach number above 0.7: compressibility, which the model leaves out, matters')
        if groups:
            print('\nNote: ' + FAN_NOTE)
    text = log.getvalue() + _warning_text(caught)
    if verbose:
        print(text, end='')
    return dict(fans=out, rho=float(rho), a=float(a), h=float(flight['h']), eta=float(eta), notes=[FAN_NOTE] if out else [],
                log=text)


# ------------------------------------------------------------------------------
# Everything
# ------------------------------------------------------------------------------
def run_all(aircraft=AIRCRAFT, flight=FLIGHT, method=None,
            rotor=ROTOR, wake=WAKE, mission=MISSION, stability=STABILITY, hover=HOVER, verbose=True,
            transition=None, performance=None, sizing=None, resize=None, fans=FANS):
    '''
    Every connected analysis on one aircraft definition, with the models of
    its solvers (method / rotor['model'] force one, see run_aero, run_rotor).
    transition: TRANSITION settings; None leaves run_forward out (it takes a while).
    performance, sizing: PERFORMANCE and SIZING settings; None leaves run_performance, run_sizing out.
    Requirements no wing can meet give sizing = dict(ok=False, note), the other results stay.
    A mission that cannot be flown (a ValueError of run_mission, e.g. a wing and no propeller)
    gives mission = None and the line "NO MISSION:", the other results stay.
    fans: FANS settings of run_fans.
    resize: RESIZE settings; None leaves run_resize out (all results are those of the design as given).
    '''
    out = {}
    if verbose:
        print('=' * 30 + ' WEIGHT & CG ' + '=' * 30)
    out['weight'] = run_weight(aircraft, verbose=verbose)
    if verbose:
        print('\n' + '=' * 30 + ' AERODYNAMICS ' + '=' * 29)
    out['aero'] = run_aero(aircraft, flight, method=method, verbose=verbose)
    if verbose:
        print('\n' + '=' * 30 + ' ROTORS ' + '=' * 35)
    out['rotor'] = run_rotor(aircraft, flight, rotor, weight=out['weight'], verbose=verbose)
    if verbose:
        print('\n' + '=' * 30 + ' ROTOR WAKE ' + '=' * 31)
    out['wake'] = run_wake(aircraft, flight, wake, rotor=out['rotor'], verbose=verbose)
    if verbose:
        print('\n' + '=' * 30 + ' STABILITY ' + '=' * 32)
    out['stability'] = run_stability(aircraft, flight, stability, weight=out['weight'], aero=out['aero'],
                                     wake=out['wake'], verbose=verbose)
    if verbose:
        print('\n' + '=' * 30 + ' HOVER STABILITY ' + '=' * 26)
    out['hover'] = run_hover(aircraft, flight, hover, rotor, weight=out['weight'], rotor=out['rotor'], verbose=verbose)
    if transition is not None:
        if verbose:
            print('\n' + '=' * 30 + ' FORWARD FLIGHT AND TRANSITION ' + '=' * 12)
        out['forward'] = run_forward(aircraft, flight, transition, hover, rotor, weight=out['weight'], aero=out['aero'],
                                     wake=out['wake'], verbose=verbose)
    if verbose:
        print('\n' + '=' * 30 + ' MULTICOPTER ' + '=' * 30)
    out['frame'] = run_frame(aircraft, out['weight'], out['rotor'], flight, verbose=verbose)
    if verbose:
        print('\n' + '=' * 30 + ' DUCTED FANS ' + '=' * 30)
    out['fans'] = run_fans(aircraft, flight, fans, rotor, verbose=verbose, mission=mission)
    if verbose:
        print('\n' + '=' * 30 + ' MISSION ' + '=' * 34)
    try:
        out['mission'] = run_mission(aircraft, mission, weight=out['weight'],
                                     rotor_model=rotor.get('model'), method=method, verbose=verbose,
                                     transition=transition or TRANSITION)
    except ValueError as err:                     # e.g. wing-borne flight without a propeller (fans only)
        out['mission'] = None
        if verbose:
            print('NO MISSION: %s' % err)
    if performance is not None:
        if verbose:
            print('\n' + '=' * 30 + ' PERFORMANCE ' + '=' * 30)
        out['performance'] = run_performance(aircraft, flight, performance, weight=out['weight'], mission=mission,
                                             rotor_settings=rotor, verbose=verbose)
    if sizing is not None:
        if verbose:
            print('\n' + '=' * 30 + ' %s AGAINST W/S ' % SZ.AXES.get(sizing.get('axis'), 'T/W') + '=' * 26)
        try:
            out['sizing'] = run_sizing(aircraft, sizing, performance or PERFORMANCE, weight=out['weight'], mission=mission,
                                       rotor_settings=rotor, verbose=verbose)
        except ValueError as err:
            out['sizing'] = dict(ok=False, note=str(err), log=str(err) + '\n')
            if verbose:
                print('NO CHART: %s' % err)
    if resize is not None:
        if verbose:
            print('\n' + '=' * 30 + ' RESIZED DESIGN ' + '=' * 27)
        try:
            out['resize'] = run_resize(aircraft, flight, resize, sizing or SIZING, performance or PERFORMANCE, weight=out['weight'],
                                       mission=mission, rotor_settings=rotor, wake_settings=wake, verbose=verbose,
                                       transition=transition or TRANSITION)
        except ValueError as err:
            out['resize'] = dict(ok=False, note=str(err), log=str(err) + '\n')
            if verbose:
                print('NOT RESIZED: %s' % err)
    return out


# ------------------------------------------------------------------------------
# Export of the results to CSV
# ------------------------------------------------------------------------------
def _scalar(v):
    '''v as a plain number / text for a CSV cell, or None when it is not a scalar'''
    if isinstance(v, (bool, np.bool_)):
        return int(v)
    if isinstance(v, (int, np.integer)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        return '' if not np.isfinite(v) else '%.10g' % v
    if isinstance(v, str):
        return v
    return None


def _file_name(text):
    out = ''.join(ch if ch.isalnum() or ch in '-_' else '_' for ch in str(text)).strip('_')
    return out or 'item'


def _columns(**cols):
    '''{header: 1-D array} -> (header list, rows); shorter columns are padded'''
    cols = {k: np.atleast_1d(np.asarray(v)) for k, v in cols.items() if v is not None}
    n = max((c.size for c in cols.values()), default=0)
    rows = [[_scalar(c[i].item()) if i < c.size else '' for c in cols.values()] for i in range(n)]
    return list(cols), rows


def _vector3(v):
    '''v as 3 floats when it is a vector of 3 numbers (a position), else None'''
    if isinstance(v, (tuple, list, np.ndarray)) and len(v) == 3:
        try:
            return [float(x) for x in v]
        except (TypeError, ValueError):
            return None
    return None


def _records(items):
    '''[dict] -> (header, rows) with every scalar entry (vectors split into _x, _y, _z)'''
    header, rows = [], []
    flat = []
    for item in items:
        f = {}
        for k, v in item.items():
            s = _scalar(v)
            vec = None if s is not None else _vector3(v)
            if s is not None:
                f[k] = s
            elif vec is not None:
                for axis, x in zip('xyz', vec):
                    f['%s_%s' % (k, axis)] = _scalar(x)
        flat.append(f)
        header += [k for k in f if k not in header]
    rows = [[f.get(k, '') for k in header] for f in flat]
    return header, rows


def _summary(section, item, d, out):
    '''every scalar of the dict d as (section, item, key, value) rows'''
    for k, v in d.items():
        s = _scalar(v)
        if s is not None:
            out.append([section, item, k, s])
        elif k in ('CG', 'cg', 'th') and _vector3(v) is not None:
            for axis, x in zip(('x', 'y', 'z') if k != 'th' else ('0', '1s', '1c'), _vector3(v)):
                out.append([section, item, '%s_%s' % (k, axis), _scalar(x)])


def _track_columns(points, tracks, held):
    '''the CSV columns of the modes along a sweep of forward points'''
    cols = {'ok': [p['ok'] for p in points], 'reason': [p['reason'] for p in points]}
    for k in ('Xu', 'Zw', 'Mu', 'Mw', 'Mq', 'Yv', 'Lv', 'Nv', 'Lp', 'Nr'):
        cols[k] = [p['derivatives'][k]['total'] if p['ok'] else np.nan for p in points]
    for extra, found in (('', tracks), (', stabilised', held)):
        for n, a in found.items():
            cols['%s%s real' % (n, extra)], cols['%s%s imag' % (n, extra)] = a.real, np.abs(a.imag)
    return cols


def _forward_csv(fw, write, summary):
    '''the tables of run_forward (export_csv)'''
    names = fw['rotor_names']
    _summary('forward', 'transition', dict(V_stall=fw['V_stall'], V_stop=fw['V_stop'], why=fw['V_stop_why'], V_sweep=fw['V_sweep'],
                                           **(dict(attitude=fw['rules'].attitude, alpha_deg=np.degrees(fw['rules'].alpha),
                                                   balance=fw['rules'].control) if fw['winged'] and fw['pushed'] else
                                              dict(attitude='tilting')), wakes=fw['settings']['wakes'],
                                           stabiliser=fw['settings']['controller'], gains=fw['settings']['gains']), summary)
    rows = []
    for p in fw['points']:
        t = p['trim']
        row = {'V [m/s]': p['V'], 'ok': p['ok'], 'reason': p['reason'], 'flown': STB.FLIGHT_MODES[t['mode']]}
        if p['ok']:
            row.update({'alpha [deg]': np.degrees(t['alpha']), 'pitch [deg]': np.degrees(t['theta']), 'bank [deg]': np.degrees(t['phi']),
                        'weight on the lift rotors': t['share'], 'wing CL / CL_max': t['stall'], 'propeller thrust [N]': t['T_prop'],
                        'largest propeller thrust [N]': t['T_prop_max']})
            row.update({'%s [deg]' % n: np.degrees(d) for n, d in zip(('ailerons', 'elevator', 'rudder'), t['surf'])})
            for i, n in enumerate(names):
                row['T %s [N]' % n], row['T max %s [N]' % n] = float(t['T'][i]), float(t['T_max'][i])
                row['control %s [deg or rpm]' % n] = float(t['c'][i]) if t['on'] else np.nan
            row.update({'lift rotor power [W]': t['P_lift'], 'propeller power [W]': t['P_prop'], 'passed limits': '; '.join(t['over'])})
        rows.append(row)
    write('transition_trim', *_records(rows))
    write('transition_sweep_speed', *_columns(**{'V [m/s]': fw['speeds'], **_track_columns(fw['points'], fw['tracks'], fw['held'])}))
    rows, parts = [], []
    for p in fw['points']:
        if not p['ok']:
            continue
        for case, modes in (('bare airframe', p['modes']), ('stabilised', p['held']['modes'] if p['held'] else [])):
            for m in modes:
                rows.append({'V [m/s]': p['V'], 'case': case, 'mode': m['name'], 'real': m['lam'].real, 'imag': abs(m['lam'].imag),
                             'zeta': m['zeta'], 'omega_n': m['omega_n'], 'period_s': m['period'], 't_half_s': m['t_half'],
                             't_double_s': m['t_double'], 'level': STB.level_text(m['rating']['level']), 'criterion': m['rating']['text']})
        for n, d in p['derivatives'].items():
            parts.append([_scalar(p['V']), n, d['unit'], _scalar(d['total'])] + [_scalar(d['parts'].get(k, 0.0)) for k in STB.FORWARD_PARTS]
                         + [d['meaning']])
    write('transition_modes', *_records(rows))
    write('transition_derivatives', ['V [m/s]', 'derivative', 'unit', 'total'] + list(STB.FORWARD_PARTS.values()) + ['meaning'], parts)
    p = fw['points'][fw['here']]
    if p['ok']:
        write('transition_matrices', ['d/dt of (at %.4g m/s)' % p['V']] + ['A: %s' % s for s in STB.HOVER_STATES]
              + ['B: %s command [per %s]' % c for c in zip(STB.COMMANDS, STB.COMMAND_UNITS)],
              [[s] + [_scalar(float(v)) for M in (p['A'], p['B']) for v in M[i]] for i, s in enumerate(STB.HOVER_STATES)])
    for key, label in STB.FORWARD_SWEEPS.items():
        sw = (fw['sweeps'] or {}).get(key)
        if sw:
            write('transition_sweep_%s' % key, *_columns(**{label: sw['x'], **_track_columns(sw['points'], sw['tracks'], sw['held'])}))
    if fw['sweeps'] and fw['sweeps']['cases']['names']:
        cs = fw['sweeps']['cases']
        write('transition_loading_cases', *_columns(**{'case': cs['names'], 'cg_x [m]': cs['x'],
                                                       **_track_columns(cs['points'], cs['tracks'], {})}))
    f = fw['flight']
    if f and 't' in f:
        cols = {'t [s]': f['t'], 'phase': f['phase'], 'V [m/s]': f['V'], 'distance [m]': f['x'], 'height change [m]': f['h'],
                'pitch [deg]': f['theta'], 'alpha [deg]': f['alpha'], 'path angle [deg]': f['gamma'], 'pitch rate [deg/s]': f['q'],
                'propeller thrust [N]': f['T_prop'], 'lift rotor power [W]': f['P_lift'], 'propeller power [W]': f['P_prop']}
        if f['t'].size:
            cols.update({'T %s [N]' % n: f['T'][:, i] for i, n in enumerate(names)})
            cols.update({'%s [deg]' % n: f['surf'][:, i] for i, n in enumerate(('ailerons', 'elevator', 'rudder'))})
        write('transition_flight', *_columns(**cols))
        _summary('forward', 'flight in time', dict(completed=f['ok'], reason=f['reason'], V_target=f['V_target'],
                                                   E_lift_Wh=f['E_lift'], E_prop_Wh=f['E_prop'],
                                                   largest_height_error_m=f.get('h_worst', np.nan)), summary)


def _performance_csv(pf, write, summary):
    '''the tables of run_performance (export_csv)'''
    write('performance', ['group', 'result', 'value', 'remark'], [list(r) for r in SZ.performance_table(pf)])
    _summary('performance', 'design', {k: v for k, v in pf.items() if k not in ('ok', 'note', 'log')}, summary)
    lv, cl, pr, tn = pf['level'], pf['climb'], pf['profile'], pf['turn']
    _summary('performance', 'level flight', dict(lv['limits'], V_best_LD=lv['V_LD'], best_LD=lv['LD'], V_least_power=lv['V_P'],
                                                 least_power_W=lv['P_min']), summary)
    write('performance_level', *_columns(**{'V [m/s]': lv['V'], 'CL': lv['CL'], 'drag [N]': lv['D'], 'L/D': lv['L_D'],
                                            'thrust at full power [N]': lv['T'], 'shaft power needed [W]': lv['P_need'],
                                            'shaft power at full power [W]': lv['P']}))
    if cl:
        _summary('performance', 'climb', dict(V_Y=cl['V_Y'], rate_max=cl['rate_max'], V_X=cl['V_X'], gamma_max_deg=np.degrees(cl['gamma_max']),
                                              service_ceiling_m=pr['service'], absolute_ceiling_m=pr['absolute']), summary)
        write('performance_climb', *_columns(**{'V [m/s]': cl['V'], 'rate of climb [m/s]': cl['rate'], 'climb angle [deg]': np.degrees(cl['gamma'])}))
        write('performance_altitude', *_columns(**{'altitude [m]': pr['h'], 'best rate of climb [m/s]': pr['rate'], 'at V [m/s]': pr['V_Y'],
                                                   'time to climb [s]': pr['t']}))
    if tn and tn['ok']:
        write('performance_turn', *_columns(**{'V [m/s]': tn['V'], 'load factor': tn['n'], 'load factor at the stall': tn['n_stall'],
                                               'radius [m]': tn['radius'], 'turn rate [deg/s]': tn['rate'], 'limited by': tn['by']}))
    for key in ('take_off', 'landing'):
        _summary('performance', key, pf[key], summary)
        r = pf[key]
        if r.get('V') is not None:
            write('performance_%s_run' % key, *_columns(**{'V [m/s]': r['V'], 'distance from standstill [m]': r['s'], 'time [s]': r['t']}))
    if pf['hover']:
        _summary('performance', 'hover', pf['hover'], summary)


def _sizing_csv(sz, write, summary):
    '''the tables of run_sizing (export_csv)'''
    cols = {'W/S [N/m^2]': sz['WS'], 'lowest that meets all': sz['envelope']}
    for key, c in sz['curves'].items():
        for what, label in (('TW', 'T/W at the condition'), ('TW_static', 'T/W static'), ('PW', 'P/W [W/N]')):
            cols['%s: %s' % (SZ.REQUIREMENTS[key][0], label)] = c[what]
    write('sizing_chart', *_columns(**cols))
    write('sizing_requirements', ['requirement', 'asked', 'needs', 'at the point', 'met', 'met by this design'],
          [list(r) for r in SZ.requirement_table(sz)])
    write('sizing_points', ['value', 'this design', 'suggested', 'chosen'], [list(r) for r in SZ.point_table(sz)])
    _summary('sizing', 'settings', sz['settings'], summary)
    _summary('sizing', 'largest W/S', sz['limits'], summary)
    for name in ('design', 'suggested', 'chosen'):
        if sz[name]:                              # (needs: the lowest T/W and P/W that meet every requirement there)
            p = sz[name]
            _summary('sizing', name, dict(WS=p['WS'], S=p['S'], span=p['span'], value=p['value'], lowest_TW=p['TW'], lowest_PW=p['PW'],
                                          set_by=p['by']), summary)


def _resize_csv(rs, write, summary):
    '''the tables of run_resize (export_csv)'''
    write('resize_before_after', ['value', 'before', 'after', 'wanted'], [list(r) for r in SZ.resize_table(rs)])
    if rs['scan']:
        write('resize_margin', *_columns(**{'place [m]': np.array([p['place'] for p in rs['scan']]),
                                            'static margin [fraction of the MAC]': np.array([p['SM'] for p in rs['scan']]),
                                            'mass [kg]': np.array([p['mass'] for p in rs['scan']])}))
    flown = ((rs['after'] or {}).get('power') or {}).get('mission')
    if flown:
        write('resize_mission', *_records([{k: v for k, v in s.items() if k != 'points'} for s in flown['segments']]))
    _summary('resize', 'settings', rs['settings'], summary)
    _summary('resize', 'result', dict(ok=rs['ok'], applies=rs['applies'], share=rs['share'], WS=rs['WS'], WS_from=rs['WS_from'],
                                      passes=rs['passes'], designs=rs['designs'], note=rs['note']), summary)
    for name in ('before', 'after'):
        p = rs[name]
        if p:
            tails = {k: t['V'] for k, t in p['geo']['tails'].items() if t}
            rotors = {'%s_%s' % (n, key): r[key] for n, r in p['ac']['rotors'].items() if r['include'] for key in ('R', 'rpm', 'mass', 'P_max')}
            _summary('resize', '%s: rotors' % name, rotors, summary)
            if p.get('power'):
                m = p['power']['mission']
                _summary('resize', '%s: mission' % name, dict(battery_kg=m['battery']['mass'], E_used_Wh=m['E_used'], soc_end=m['soc_end'], C_max=m['C_max'],
                                                              range_km=m['dist'], time_s=m['t_total'], motor_W_propulsion=p['power']['motors'].get('propulsion'),
                                                              motor_W_lift=p['power']['motors'].get('lift')), summary)
            _summary('resize', name, dict(mass=p['mass'], CG_x=float(p['CG'][0]), WS=p['WS'], S=p['geo']['S'], b=p['geo']['b'], MAC=p['geo']['c'],
                                          SM=p['SM_design'], x_np=p['x_np'], **tails), summary)


def export_csv(results, folder, stamp=True):
    '''
    Write every result table to CSV files, one per table, plus summary.csv
    (every single value: section, item, key, value).

    results : {'weight': run_weight, 'aero': run_aero, 'rotor': run_rotor,
               'wake': run_wake, 'frame': run_frame, 'mission': run_mission,
               'stability': run_stability, 'hover': run_hover, 'forward': run_forward,
               'performance': run_performance, 'sizing': run_sizing,
               'resize': run_resize, 'fans': run_fans}
              results (any may be missing or None), e.g. the run_all output
    folder  : where to write; with stamp a new sub-folder
              ADAPTS_results_<date>_<time> is made in it
    Returns (the folder written, [file names]).
    '''
    import csv
    import datetime
    if stamp:
        folder = os.path.join(folder, datetime.datetime.now().strftime('ADAPTS_results_%Y-%m-%d_%H%M%S'))
    os.makedirs(folder, exist_ok=True)
    written, summary = [], []

    def write(name, header, rows):
        if not rows:
            return
        path = os.path.join(folder, _file_name(name) + '.csv')
        with open(path, 'w', newline='', encoding='utf-8-sig') as fh:
            w = csv.writer(fh)
            w.writerow(header)
            w.writerows(rows)
        written.append(os.path.basename(path))

    wt = results.get('weight')
    if wt:
        _summary('weight', 'aircraft', dict(W=wt['W'], CG=wt['CG']), summary)
        write('weight_components', ['component', 'mass [kg]', 'x [m]', 'y [m]', 'z [m]'],
              [[n, _scalar(float(m))] + [_scalar(float(v)) for v in p] for n, m, p in wt['rows']])
        write('weight_materials', *_records(wt['materials']['rows']))
        write('weight_material_totals', ['material', 'mass [kg]'],
              [[k, _scalar(float(v))] for k, v in wt['materials']['totals'].items()])
        for name, model in (wt.get('models') or {}).items():
            summary.append(['weight', name, 'model', model])
        if wt.get('fraction'):
            _summary('weight', 'empty-weight fraction', wt['fraction'], summary)
        I = wt.get('inertia')
        if I:
            _summary('weight', 'moments of inertia [kg m^2]', {k: I[k] for k in INR.KEYS}, summary)
            write('weight_inertia', *_records(I['parts']))

    ae = results.get('aero')
    if ae:
        for name, r in ae['surfaces'].items():
            _summary('aero', name, r, summary)
            write('aero_%s' % name, *_columns(**{'alpha [deg]': r['alpha'], 'CL': r['CL'], 'CDi': r['CDi'],
                                               'CDp': r['CDp'], 'CD': r['CD'], 'L/D': r['L_D'],
                                               'L [N]': r['L'], 'D [N]': r['D']}))
            cols = {'y [m]': r['y'], 'c [m]': r['c']}
            cols.update({'cl at %g deg' % a: r['cl'][i] for i, a in enumerate(r['alpha'])})
            write('aero_%s_spanwise' % name, *_columns(**cols))
        A = ae.get('aircraft')
        if A:
            _summary('aero', 'aircraft', A, summary)
            cols = {'alpha [deg]': A['alpha'], 'CL': A['CL'], 'CD': A['CD'], 'L/D': A['L_D']}
            for n, p in A['parts'].items():
                cols['CL %s' % n], cols['CD %s' % n] = p['CL'], p['CD']
            write('aero_aircraft', *_columns(**cols))

    ro = results.get('rotor')
    if ro:
        for name, g in ro['rotors'].items():
            op = g['op']
            _summary('rotor', name, {k: v for k, v in g.items() if k != 'op'}, summary)
            _summary('rotor', name, op, summary)
            write('rotor_%s_sweep' % name, *_columns(**{'theta [deg]': g['sweep']['theta'],
                                                      'T [N]': g['sweep']['T'], 'P [W]': g['sweep']['P'],
                                                      'FM': g['sweep']['FM'], 'eta': g['sweep']['eta'],
                                                      'CT/sigma': g['sweep']['CT_sigma']}))
            write('rotor_%s_radial' % name, *_columns(**{'r [m]': op['r'], 'x': op['x'], 'lam': op['lam_r'],
                                                       'alpha [deg]': op['alpha_r'], 'phi [deg]': op['phi_r'],
                                                       'Cl': op['Cl_r'], 'Cd': op['Cd_r'], 'dCT/dx': op['dCT'],
                                                       'dCQ/dx': op['dCQ'], 'F': op['F'], 'Re': op['Re_r']}))
        s = ro.get('sim')
        if s:
            _summary('simulator', s.get('rotor', ''), s, summary)
            write('simulator_flapping', *_columns(**{'psi [deg]': s['psi'], 'beta [deg]': s['beta']}))
            for key, label in (('alpha_map', 'angle_of_attack'), ('lam_i_map', 'induced_inflow')):
                if key in s:
                    write('simulator_%s' % label, ['psi [deg] \\ x'] + ['%.4f' % v for v in s['x']],
                          [[_scalar(float(p))] + [_scalar(float(v)) for v in row]
                           for p, row in zip(s['psi'], s[key])])

    wk = results.get('wake')
    if wk:
        for name, g in wk['rotors'].items():
            w = g['wake']
            _summary('wake', name, dict(w, model=g.get('model', 'landgrebe')), summary)
            _summary('wake', name, {'disk_' + k: v for k, v in g['disk'].items()}, summary)
            write('wake_%s_path' % name, *_columns(**{'age [rad]': w['age'], 'r/R': w['r'], 'z/R': w['z'],
                                                    'xc/R': w['xc'], 'core/R': w['rc']}))
            b = g['bvi']
            write('wake_%s_bvi' % name, *_columns(**{'psi [deg]': b['psi'], 'r/R': b['r'], 'miss [m]': b['miss'],
                                                   'miss [tip chords]': b['miss_c'], 'angle [deg]': b['angle'],
                                                   'age [deg]': b['age'], 'blade': b['blade'],
                                                   'strong': b['strong']}))
        write('wake_interactions', *_records(wk['interactions']))

    fa = results.get('fans')
    if fa:
        for name, g in fa['fans'].items():
            _summary('fans', name, {k: v for k, v in g.items() if k not in ('point', 'blade', 'size', 'sweep', 'lines', 'full',
                                                                              'curves')}, summary)
            _summary('fans', name, dict(T_full=g['full']['T'], P_full=g['full']['Ps'], rpm_full=g['full']['rpm'],
                                        full_limited=g['full']['limited']), summary)
            _summary('fans', name, g['point'], summary)
            _summary('fans', name, dict(beta2_blade=g['blade']['beta2'], eta_f_blade=g['blade']['eta_f'],
                                        V_zero=g['sweep']['V_zero']), summary)
            s = g['sweep']
            write('fans_%s_speed' % name, *_columns(**{'V [m/s]': s['V'], 'T [N]': s['T'], 'Ps [W]': s['Ps'],
                                                       'T V/Ps': s['eta'], 'duct share': s['delta'], 'phi': s['phi'],
                                                       'psi': s['psi'], 'Ve [m/s]': s['Ve'], 'mdot [kg/s]': s['mdot']}))

    fr = results.get('frame')
    if fr:
        if fr.get('balance'):
            write('hover_balance', *_records(fr['balance']['rotors']))
            _summary('hover balance', 'aircraft', fr['balance'], summary)
        if fr.get('frame'):
            write('frame_arms', *_records(fr['frame']['arms']))
            write('frame_mass', ['part', 'mass [kg]'], [[n, _scalar(float(m))] for n, m, _ in fr['frame']['rows']])
            _summary('frame', 'frame', fr['frame'], summary)

    st = results.get('stability')
    if st and st.get('ok'):
        res, tr = st['static'], st['static']['trim']
        _summary('stability', 'trim', dict(alpha_deg=np.degrees(tr['alpha']), elevator_deg=np.degrees(tr['de']),
                                           thrust_N=tr['T'], CL=tr['CL'], CD=tr['CD'], Cm_left=tr['Cm']), summary)
        _summary('stability', 'neutral point', {k: res[k] for k in ('h_cg', 'h_n', 'h_m', 'SM', 'MM', 'x_np', 'x_mp',
                                                                    'mu')}, summary)
        _summary('stability', 'reference', {k: v for k, v in st['ref'].items() if k != 'main'}, summary)
        groups = ['wing', 'htail', 'vtail', 'other', 'body', 'power']
        rows = []
        for nm in STB.LONGITUDINAL + STB.LATERAL:
            d = res['derivatives'][nm]
            bg = STB.by_group(st['model'], d['parts'])
            rows.append([nm, _scalar(d['total'])] + [_scalar(bg.get(g, 0.0)) for g in groups] + [STB.MEANING[nm]])
        write('stability_derivatives', ['derivative [per rad]', 'total'] + [STB.GROUP_LABELS[g] for g in groups]
              + ['meaning'], rows)
        comps = sorted({k for nm in res['derivatives'] for k in res['derivatives'][nm]['parts']})
        write('stability_derivatives_by_component', ['derivative [per rad]'] + comps,
              [[nm] + [_scalar(res['derivatives'][nm]['parts'].get(k, 0.0)) for k in comps]
               for nm in STB.LONGITUDINAL + STB.LATERAL])
        sw = st['sweep']
        write('stability_cg_sweep', *_columns(**{'x [m]': sw['x'], 'h': sw['h'], 'static margin': sw['SM'],
                                               'manoeuvre margin': sw['MM'], 'elevator [deg]': sw['de'],
                                               'alpha [deg]': sw['alpha'],
                                               **{k: sw[k] for k in STB.SWEEP_KEYS}}))
        write('stability_loading_cases', *_records([dict(case=c['name'], mass_kg=c['W'] / G, cg=c['cg'], h=c['h'],
                                                         SM=c['SM'], MM=c['MM'], elevator_deg=c['de'],
                                                         alpha_deg=c['alpha']) for c in sw['cases']]))
        sp = st['speed']
        write('stability_speed_sweep', *_columns(**{'V [m/s]': sp['V'], 'alpha [deg]': sp['alpha'],
                                                  'elevator [deg]': sp['de'], 'CL': sp['CL'], 'CD': sp['CD'],
                                                  'thrust [N]': sp['T'], 'T V [W]': sp['P']}))
        cv = res['curves']
        write('stability_cm_alpha', *_columns(**{'alpha [deg]': cv['alpha'],
                                               **{'Cm at de %g deg' % d: cv['Cm'][d] for d in cv['de']},
                                               **{'CL at de %g deg' % d: cv['CL'][d] for d in cv['de']}}))
        write('stability_lateral_beta', *_columns(**{'beta [deg]': cv['beta'],
                                                   **{'%s at dr %g deg' % (c, d): cv[c][d]
                                                      for c in ('CY', 'Cl', 'Cn') for d in cv['dr']}}))
        dyn = st.get('dynamics')
        if dyn:
            rows = []
            for fam, part in (('longitudinal', 'long'), ('lateral', 'lat')):
                for m in dyn[part]['modes']:
                    ap = (m['approx'] or [complex('nan')])[0]
                    rows.append(dict(family=fam, mode=m['name'], real=m['lam'].real, imag=abs(m['lam'].imag),
                                     zeta=m['zeta'], omega_n=m['omega_n'], period_s=m['period'],
                                     t_half_s=m['t_half'], t_double_s=m['t_double'], N_half=m['N_half'],
                                     approx_real=ap.real, approx_imag=abs(ap.imag),
                                     level=STB.level_text(m['rating']['level']), criterion=m['rating']['text']))
            write('stability_modes', *_records(rows))
            ts = dyn['timescales']
            _summary('stability', 'timescales [s]', dict(T1=ts['T1'], T2=ts['T2'], T3=ts['T3'], H_m=ts['H']), summary)
            _summary('stability', 'flying qualities', {'class': dyn['fq_class'], 'category': dyn['fq_category']},
                     summary)
            for fam, part, states, controls in (('longitudinal', 'long', STB.LONG_STATES, STB.LONG_CONTROLS),
                                                ('lateral', 'lat', STB.LAT_STATES, STB.LAT_CONTROLS)):
                A, B = dyn[part]['A'], dyn[part]['B']
                write('stability_matrices_%s' % fam, ['d/dt of'] + ['A: %s' % s for s in states]
                      + ['B: %s' % c for c in controls],
                      [[s] + [_scalar(float(v)) for v in A[i]] + [_scalar(float(v)) for v in B[i]]
                       for i, s in enumerate(states)])
                cols = {}
                for title, r in dyn['responses'][part].items():
                    cols.setdefault('t [s]', r['t'])
                    labels = STB.LONG_OUTPUTS if part == 'long' else STB.LAT_OUTPUTS
                    for j, lab in enumerate(labels):
                        cols['%s: %s' % (title, lab)] = r['y'][:, j]
                write('stability_responses_%s' % fam, *_columns(**cols))
            tracks = st['tracks']
            for key, label, values in (('cg', 'CG x [m]', sw['x']), ('speed', 'V [m/s]', sp['V'])):
                cols = {label: values}
                for part in ('long', 'lat'):
                    for name, arr in tracks[key][part].items():
                        cols['%s real' % name], cols['%s imag' % name] = arr.real, np.abs(arr.imag)
                write('stability_modes_%s_sweep' % key, *_columns(**cols))
            rows = []
            for i, c in enumerate(st.get('cases') or []):
                row = {'case': c['name']}
                for part in ('long', 'lat'):
                    for name, arr in tracks['cases'][part].items():
                        row['%s real' % name], row['%s imag' % name] = arr[i].real, abs(arr[i].imag)
                rows.append(row)
            if rows:
                write('stability_modes_loading_cases', *_records(rows))

    hv = results.get('hover')
    if hv and hv.get('ok'):
        tr = hv['trim']
        write('hover_rotors', *_records([dict(rotor=r['name'], turn=STB.SPIN_LABELS[r['spin']], hub=r['hub'],
                                              T_N=r['T'], T_max_N=r['T_max'], collective_deg=r['c']['theta'],
                                              rpm=r['c']['rpm'], Q_Nm=r['c']['Q'],
                                              **{'d%s/d%s' % tuple(k.split('_')): r['c'][k] for k in STB.SLOPES})
                                         for r in tr['rotors']]))
        _summary('hover', 'trim', dict(bank_deg=np.degrees(tr['phi']), pitch_deg=np.degrees(tr['theta']),
                                       yaw_left_Nm=tr['yaw_left'], thrust_to_weight=hv['thrust_ratio'],
                                       largest_thrust_to_weight=hv['TW'], climb_after_1_5_s=hv['climb']['rate'],
                                       climb_level=STB.level_text(hv['climb']['level'])), summary)
        write('hover_derivatives', ['derivative', 'unit', 'total'] + list(STB.EFFECTS.values()) + ['meaning'],
              [[n, d['unit'], _scalar(d['total'])] + [_scalar(d['parts'][k]) for k in STB.EFFECTS] + [d['meaning']]
               for n, d in hv['derivatives'].items()])
        rows = []
        for case, modes in (('bare airframe', hv['modes']),
                            ('stabilised', hv['stabiliser']['modes'] if hv['stabiliser'] else [])):
            for m in modes:
                ap = (m['approx'] or [complex('nan')])[0]
                rows.append(dict(case=case, mode=m['name'], real=m['lam'].real, imag=abs(m['lam'].imag), zeta=m['zeta'],
                                 omega_n=m['omega_n'], period_s=m['period'], t_half_s=m['t_half'],
                                 t_double_s=m['t_double'], approx_real=ap.real, approx_imag=abs(ap.imag),
                                 level=STB.level_text(m['rating']['level']), criterion=m['rating']['text']))
        write('hover_modes', *_records(rows))
        write('hover_matrices', ['d/dt of'] + ['A: %s' % s for s in STB.HOVER_STATES]
              + ['B: %s' % r['name'] for r in tr['rotors']] + ['B: %s command' % a for a in STB.HOVER_AXES],
              [[s] + [_scalar(float(v)) for M in (hv['A'], hv['B'], hv['mixer']['B']) for v in M[i]]
               for i, s in enumerate(STB.HOVER_STATES)])
        write('hover_commands', *_records([dict(command=a, unit=u, largest=hv['authority'][a]['max'],
                                                acceleration=hv['authority'][a]['accel'],
                                                limited_by=hv['authority'][a]['limited_by'])
                                           for a, u in zip(STB.HOVER_AXES, STB.HOVER_AXIS_UNITS)]))
        if hv['stabiliser']:
            _summary('hover', 'stabiliser', dict(hv['stabiliser']['gains'], controller=hv['stabiliser']['controller']),
                     summary)
        for fam, part in (('longitudinal', 'long'), ('lateral', 'lat')):
            cols = {}
            for title, r in hv['responses'][part].items():
                cols.setdefault('t [s]', r['t'])
                for j, (lab, _, _) in enumerate(STB.HOVER_OUTPUTS[part]):
                    cols['%s: %s' % (title, lab)] = r['y'][:, j]
                    if r['closed'] is not None:
                        cols['%s: %s, stabilised' % (title, lab)] = r['closed'][:, j]
            write('hover_responses_%s' % fam, *_columns(**cols))
        for key, label in (STB.HOVER_SWEEPS.items() if hv.get('sweeps') else ()):
            sw = hv['sweeps'][key]
            cols = {label: sw['x']}
            for i, r in enumerate(tr['rotors']):
                cols['T %s [N]' % r['name']] = sw['T'][:, i]
            for k in STB.HOVER_SWEEP_DERIVATIVES:
                cols[k] = sw[k]
            for extra, tracks in (('', sw['tracks']), (', stabilised', sw['closed'] or {})):
                for n, a in tracks.items():
                    cols['%s%s real' % (n, extra)], cols['%s%s imag' % (n, extra)] = a.real, np.abs(a.imag)
            write('hover_sweep_%s' % key, *_columns(**cols))
        if hv.get('sweeps') and hv['sweeps']['cases']['names']:
            cs = hv['sweeps']['cases']
            write('hover_loading_cases', *_records(
                [dict({'case': n, 'mass_kg': cs['mass'][i], 'cg_x': cs['x'][i], 'can hover': cs['ok'][i],
                       'reason': cs['reason'][i]},
                      **{'%s %s' % (m, p): f(a[i]) for m, a in cs['tracks'].items()
                         for p, f in (('real', np.real), ('imag', lambda z: abs(np.imag(z))))})
                 for i, n in enumerate(cs['names'])]))

    fw = results.get('forward')
    if fw and fw.get('ok'):
        _forward_csv(fw, write, summary)

    mi = results.get('mission')
    if mi:
        _summary('mission', 'mission', mi, summary)
        write('mission_segments', *_records([{k: v for k, v in s.items() if k != 'points'} for s in mi['segments']]))
        write('mission_operating_points', *_records([dict(segment=i, segment_name=s['name'], **p)
                                                     for i, s in enumerate(mi['segments'], 1) for p in s.get('points', ())]))
        c = mi.get('curve')
        if c:
            _summary('mission', 'power curve', c, summary)
            write('mission_power_curve', *_columns(**{k: v for k, v in c.items()
                                                      if np.ndim(v) == 1 and np.size(v) > 1}))

    if (results.get('performance') or {}).get('ok'):
        _performance_csv(results['performance'], write, summary)
    if (results.get('sizing') or {}).get('settings'):
        _sizing_csv(results['sizing'], write, summary)
    if (results.get('resize') or {}).get('settings'):
        _resize_csv(results['resize'], write, summary)

    write('summary', ['section', 'item', 'key', 'value'], summary)
    return folder, written


# ------------------------------------------------------------------------------
# Parameter sheets: a design file as a CSV table (Design/ParameterSheet.py,
# Docs/Parameter_Sheet_Plan.md)
# ------------------------------------------------------------------------------
def read_sheet(path, notes=None):
    '''
    A design file from a parameter sheet (CSV): the aircraft dict, upgraded, plus 'analysis' with every
    setting of Flight & analysis, Mission and the Design mode. notes: a list the notes of the reading are
    added to (a material taken from the library, ...). A sheet that cannot be used raises
    ParameterSheet.SheetError (a ValueError) whose text lists every problem with its line. A sheet with a
    spec part is worked out from it (Design/Sheet/Estimate.py): the design file then also holds 'spec' and
    'estimated', and ParameterSheet.estimates(data) lists what was worked out and how.
        data = Main.read_sheet('Library/sheets/Talon_Pro_VTOL.csv')
        Main.run_weight(data)
    '''
    import ParameterSheet as PS
    data, found = PS.read(path)
    if notes is not None:
        notes.extend(found)
    return data


def write_sheet(design, path, comments=()):
    '''
    Write a design as a parameter sheet (CSV): design is a design file (an aircraft dict, with or without
    'analysis', as Save inputs writes it or read_sheet returns it). Every value is written, so read_sheet
    gives the same design back. comments: lines written at the top of the sheet as comment rows.
    '''
    import ParameterSheet as PS
    data = upgrade({k: v for k, v in design.items() if k != 'analysis'})
    if design.get('analysis'):
        data['analysis'] = design['analysis']
    PS.write(data, path, comments)


def read_design(path, notes=None):
    '''a design file (.json) or a parameter sheet (.csv), by the extension of the path'''
    if os.path.splitext(path)[1].lower() == '.csv':
        return read_sheet(path, notes)
    with open(path, encoding='utf-8') as f:
        return json.load(f)


def _typed_settings(pairs, *groups):
    '''
    KEY=VALUE texts -> a dict for each of the groups (settings dicts, for example SIZING): the values of its keys;
    ValueError for an unknown key or a value that is no number
    '''
    out = [{} for _ in groups]

    def target_of(key):
        return next(g[key] for g in groups if key in g)
    for pair in pairs:
        key, _, text = pair.partition('=')
        target = next((o for o, g in zip(out, groups) if key in g), None)
        if target is None or not text:
            raise ValueError('"%s": write KEY=VALUE with one of the keys %s' % (pair, ', '.join(k for g in groups for k in g)))
        words = {'to_kind': SZ.DISTANCES, 'ldg_kind': SZ.DISTANCES, 'drag_rule': SZ.DRAG_RULES, 'basis': SZ.BASES, 'axis': SZ.AXES,
                 'method': SZ.METHODS, **SZ.RESIZE_CHOICES}.get(key)
        if words is not None:
            if text not in words:
                raise ValueError('%s must be one of %s' % (key, ', '.join(words)))
            target[key] = text
        else:
            target[key] = text if key == 'mass' else bool(float(text)) if isinstance(target_of(key), bool) else float(text)
    return out


def _save_resized(resized, path):
    '''the design of run_resize as a design file, when it may be used'''
    if not resized.get('applies'):
        print('\nNot saved: %s' % (resized.get('note') or 'there is no resized design'))
        return
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(resized['aircraft'], f, indent=1)
    print('\nResized design saved in %s%s' % (path, '' if resized['ok'] else ' (NOT every target is met)'))
    if resized['segments']:
        print('(the file holds the design only; its battery is made for the stretched mission of the table resize_mission)')


def main(argv=None):
    parser = argparse.ArgumentParser(description='ADAPTS design code')
    parser.add_argument('--cli', action='store_true',
                        help='run the analyses in the console instead of opening the GUI')
    parser.add_argument('--template', choices=sorted(TEMPLATES), default='lift_cruise',
                        help='design to run with --cli (default: %(default)s)')
    parser.add_argument('--method', choices=sorted(AE.METHOD_LABELS), default=None,
                        help='global default aerodynamics model (default: the design\'s, %s)'
                             % SOLVERS['aero'])
    parser.add_argument('--rotor-model', choices=sorted(BEM.DESIGN_MODELS), default=None,
                        help='global default rotor design-mode model (default: %s)' % SOLVERS['rotor'])
    parser.add_argument('--inflow', choices=sorted(BEM.INFLOW_MODELS), default=None,
                        help='global default simulator inflow model (default: %s)' % SOLVERS['inflow'])
    parser.add_argument('--wake-model', choices=sorted(RW.WAKE_MODELS), default=None,
                        help='global default rotor wake model (default: %s)' % SOLVERS['wake'])
    parser.add_argument('--weight-model', choices=sorted(WEIGHT_MODELS), default=None,
                        help='global default weight model (default: %s)' % SOLVERS['weight'])
    parser.add_argument('--downwash', choices=sorted(STB.DOWNWASH_MODELS), default=None,
                        help='downwash at the horizontal tails (default: %s)' % SOLVERS['downwash'])
    parser.add_argument('--fq-class', choices=list(STB.CLASSES), default=None,
                        help='MIL-F-8785C aircraft class the modes are rated for (default: %s)' % SOLVERS['fq_class'])
    parser.add_argument('--fq-category', choices=list(STB.CATEGORIES), default=None,
                        help='MIL-F-8785C flight phase category (default: %s)' % SOLVERS['fq_category'])
    parser.add_argument('--import', dest='import_file', metavar='FILE', default=None,
                        help='a design file (.json) or a parameter sheet (.csv): opens it in the GUI; with --cli it is run '
                             'instead of --template, with its own settings (the flags below still change them)')
    parser.add_argument('--convert', nargs=2, metavar=('IN', 'OUT'), default=None,
                        help='write the design file or parameter sheet IN as OUT (.json or .csv, by the extension), then stop')
    parser.add_argument('--stabiliser', choices=('off', 'suggested'), default=None,
                        help='attitude stabiliser of the hover analysis (default: %s, or that of --import)' % HOVER['controller'])
    parser.add_argument('--download', action='store_true',
                        help='hover analysis: include the lift rotor wakes pushing down on the surfaces')
    parser.add_argument('--forward', action='store_true',
                        help='with --cli: also the forward flight / transition analysis (takes longer)')
    parser.add_argument('--attitude', choices=list(STB.ATTITUDE_RULES), default=None,
                        help='what sets the pitch attitude in the transition (default: %s, or that of --import)'
                             % TRANSITION['attitude'])
    parser.add_argument('--balance', choices=list(STB.CONTROL_RULES), default=None,
                        help='who balances the aircraft in the transition (default: %s, or that of --import)'
                             % TRANSITION['control'])
    parser.add_argument('--rotor-wakes', action='store_true',
                        help='forward flight: the lift rotor wakes act on the other rotors and the surfaces')
    parser.add_argument('--transition-power', choices=list(TRANSITION_POWER), default=None,
                        help='power of the transition segments of the mission (default: %s, or that of --import)'
                             % MISSION['transition'])
    parser.add_argument('--performance', action='store_true',
                        help='with --cli: also the performance of a design with a main wing (speeds, climb, turns, runway)')
    parser.add_argument('--preset', choices=list(SZ.PRESETS), default=None,
                        help='runway and safety values of --performance and --require (default: those of a paved runway)')
    parser.add_argument('--require', nargs='+', metavar='KEY=VALUE', default=None,
                        help='with --cli: the T/W against W/S chart of these requirements, e.g. V_cruise=25 s_to=150 roc=3 '
                             '(also takes the other keys of Main.SIZING and Main.PERFORMANCE)')
    parser.add_argument('--resize', nargs='*', metavar='KEY=VALUE', default=None,
                        help='with --cli: resize the wing and the propellers (for the chart of --require), the tails, the static '
                             'margin, the battery (for the mission, a range or an endurance) and the lift rotors, e.g. '
                             'SM=0.1 V_H=0.4 move=both battery=range range=50 (the keys of Main.RESIZE)')
    parser.add_argument('--save-design', metavar='FILE', default=None,
                        help='with --resize: write the resized design to a JSON file the GUI can load')
    parser.add_argument('--empty-fraction', type=float, default=None, metavar='F',
                        help='size the structure with this empty-weight fraction (0 < F < 1)')
    parser.add_argument('--csv', metavar='FOLDER', default=None,
                        help='with --cli: also write every result table to CSV files in a new '
                             'sub-folder of FOLDER')
    parser.add_argument('--legacy-gui', action='store_true',
                        help='open the first GUI, single column (Legacy/GUI_Old.py)')
    parser.add_argument('--legacy-gui-v2', action='store_true',
                        help='open the second GUI, fixed layout (Legacy/v2_snapshot)')
    args = parser.parse_args(argv)
    # the GUI and the parameter sheets do "import Main"; register this running script under that
    # name so it is not loaded a second time
    sys.modules.setdefault('Main', sys.modules[__name__])

    here = os.path.dirname(os.path.abspath(__file__))
    if args.convert:
        _convert(*args.convert)
        return
    if args.legacy_gui or args.legacy_gui_v2:
        # the old GUIs run on their own frozen copy of the code, in their own process
        script = (os.path.join(here, 'Legacy', 'v2_snapshot', 'Main.py') if args.legacy_gui_v2
                  else os.path.join(here, 'Legacy', 'GUI_Old.py'))
        sys.exit(subprocess.call([sys.executable, script]))
    if args.cli:
        # the reports have Greek letters; the character set Windows uses for a file or another program has none
        if isinstance(sys.stdout, io.TextIOWrapper):
            sys.stdout.reconfigure(encoding='utf-8')
        an = {}
        if args.import_file:
            notes = []
            try:
                data = read_design(args.import_file, notes)
            except (OSError, ValueError, KeyError, TypeError) as err:
                print('Cannot read %s:\n%s' % (args.import_file, err))
                sys.exit(1)
            for note in notes:
                print('NOTE: %s' % note)
            if data.get('estimated'):                 # (a sheet with a spec part: what was worked out, and how)
                import ParameterSheet as PS
                for line in PS.estimates(data):
                    print('ESTIMATE: %s' % line)
                print()
            an = data.get('analysis') or {}
            ac = {k: v for k, v in data.items() if k != 'analysis'}
        else:
            ac = template(args.template)
        # the flags set the design's global defaults (components keep their own choices)
        for solver, value in (('aero', args.method), ('rotor', args.rotor_model), ('inflow', args.inflow),
                              ('wake', args.wake_model), ('weight', args.weight_model),
                              ('downwash', args.downwash), ('fq_class', args.fq_class),
                              ('fq_category', args.fq_category)):
            if value is not None:
                ac['solvers'][solver] = value
        if args.empty_fraction is not None:
            ac['solvers'].update(fraction=True, empty_fraction=args.empty_fraction)
        ac = upgrade(ac)                          # checks the values
        perf, size = dict(PERFORMANCE, **(an.get('performance') or {})), dict(SIZING, **(an.get('sizing') or {}))
        if args.preset:
            chosen = SZ.preset(args.preset, any(r['include'] and r['role'] == 'lift' for r in ac['rotors'].values()))
            perf.update(chosen[0])
            size.update(chosen[1])
        try:
            typed = _typed_settings(args.require or [], SIZING, PERFORMANCE)
        except ValueError as err:
            parser.error('--require: %s' % err)
        size.update(typed[0])
        perf.update(typed[1])
        try:
            resize = dict(RESIZE, **(an.get('resize') or {}))
            resize.update(_typed_settings(args.resize or [], RESIZE)[0])
            SZ.check_resize(resize)
        except ValueError as err:
            parser.error('--resize: %s' % err)
        if args.save_design and args.resize is None:
            parser.error('--save-design needs --resize')
        # the settings of the file (--import) or the defaults, then the flags that were given
        transition = dict(TRANSITION, **(an.get('forward') or {}))
        hover = dict(HOVER, **(an.get('hover') or {}))
        mission = (dict(MISSION, **an['mission']) if an.get('mission') else
                   dict(MISSION, segments=template_mission(args.template)))
        for target, key, value in ((transition, 'attitude', args.attitude), (transition, 'control', args.balance),
                                   (hover, 'controller', args.stabiliser), (mission, 'transition', args.transition_power)):
            if value is not None:
                target[key] = value
        transition['wakes'] = transition['wakes'] or args.rotor_wakes
        hover['download'] = hover['download'] or args.download
        out = run_all(ac, an.get('flight') or FLIGHT, rotor=an.get('rotor') or ROTOR, wake=an.get('wake') or WAKE,
                      mission=mission, stability=dict(STABILITY, **(an.get('stability') or {})), hover=hover, verbose=True,
                      transition=transition if args.forward else None, performance=perf if args.performance or args.require else None,
                      sizing=size if args.require else None, resize=resize if args.resize is not None else None)
        if args.save_design:
            _save_resized(out['resize'], args.save_design)
        if args.csv:
            folder, files = export_csv(out, args.csv)
            print('\nCSV export: %d files in %s' % (len(files), folder))
    elif args.csv:
        parser.error('--csv needs --cli (in the GUI use the Export results button)')
    else:
        import GUI_AIHELPHELPME as gui
        gui.main(open_file=args.import_file)


def _convert(source, target):
    '''--convert: a design file or parameter sheet written as the other (or the same) kind'''
    if isinstance(sys.stdout, io.TextIOWrapper):
        sys.stdout.reconfigure(encoding='utf-8')
    kind = os.path.splitext(target)[1].lower()
    if kind not in ('.csv', '.json'):
        print('--convert: OUT must end in .csv (a parameter sheet) or .json (a design file)')
        sys.exit(2)
    notes = []
    try:
        data = read_design(source, notes)
        if kind == '.csv':
            write_sheet(data, target)
        else:
            text = json.dumps(data, indent=1)
            with open(target, 'w', encoding='utf-8') as f:
                f.write(text)
    except (OSError, ValueError, KeyError, TypeError) as err:
        print('Cannot convert %s:\n%s' % (source, err))
        sys.exit(1)
    for note in notes:
        print('NOTE: %s' % note)
    print('Written %s' % target)


if __name__ == '__main__':
    main()

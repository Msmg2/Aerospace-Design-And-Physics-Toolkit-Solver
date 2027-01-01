'''
The Design Parameters inputs of the Analyse mode (A -> B) of the ADAPTS GUI
(the main window, the previews and the result tabs are in GUI_AIHELPHELPME.py).
The Design mode (B -> A, GUI_Inverse.py) has its own inputs and uses the input
widgets of this file.

DesignPanel holds the aircraft definition as a dict in the Main.AIRCRAFT
format (self.aircraft) and edits it in place. Its sub-tabs:
    Components         Add drop-down on top; below it the list of components
                       (left) and the parameters of the selected one (right).
                       Components are added, duplicated, renamed, deleted and
                       reordered here. A wing-like surface also has its
                       control surface (ailerons, elevator or rudder, by its
                       role) and its dynamic pressure ratio eta
    Point masses       the point mass table, the moments of inertia typed in
                       (blank = computed) and the loading cases of the CG
                       sweep (LoadingCaseEditor)
    Materials          the material library and the materials of this design
    Airfoils           the airfoil library and the airfoils of this design
                       (simple parameters, or polars loaded from files or made
                       with NeuralFoil, GUI_NeuralFoil.py)
    Mission            battery and powertrain, ordered segment list
    Flight & analysis  flight condition, rotor design mode (trim, sweep),
                       simulator and wake settings, the stability sweeps,
                       the stability in hover (stabiliser, download, sweeps),
                       forward flight and transition (how it is flown, sweeps,
                       the flight in time), and the runway, flaps and climb
                       of Results -> Performance
    Solvers            the models of every analysis (SolversPanel): scope
                       mode, global defaults (with the tail downwash),
                       empty-weight fraction, the choices of each component,
                       numerical resolution

Every change is recorded for undo / redo (DesignPanel.undo, redo): the
aircraft dict (with the inertia and the loading cases) and the raw text of
the Flight & analysis and Mission inputs, taken half a second after the last
edit.

Adding a component opens a setup dialog (AddDialog): name, role, Symmetric
(ticked) and whether it is placed in the aircraft frame or relative to a
parent. Everything can be changed afterwards in its parameters.

Materials and airfoils are first put into the design's own lists (from the
library, typed in, or from polar files) and then given to the components: a
drop-down per part of a structure (MaterialGroup) and a drop-down per surface
and rotor group (AirfoilGroup). "Own density" / "Own parameters" keep the
numbers typed for that part instead.

To add an input: add a line to the matching *_FIELDS list below and the
default value to Main (AIRCRAFT / new_component / FRAME / FLIGHT / ROTOR /
WAKE / MISSION); the key must be the keyword argument name. A field type can
be float, int, optional_float (blank = None), bool (check box), a tuple of
choices or a {key: label} dict (drop-down list). Add the explanation of its
label to GUI_Help.HELP: every input has a small ⓘ next to it that shows it
(hover to read, click to keep it open).
'''
import os
import copy
import tkinter as tk
from tkinter import ttk, messagebox, simpledialog, filedialog
from tkinter import font as tkfont

import Main
import Aerodynamics as AE
import Material_Properties as MAT
import AirfoilLibrary as AFL
import GUI_Help as HELP
from GUI_Performance import RUNWAY_FIELDS
from Aerodynamics import METHOD_LABELS
from BEM import DESIGN_MODELS, INFLOW_MODELS
from RotorWake import WAKE_MODELS
from MissionPlanner import SEGMENT_TYPES, FIELD_LABELS
from MulticopterFrame import LAYOUTS, SECTIONS


def optional_float(text):
    '''float, or None for a blank entry'''
    return None if text.strip() == '' else float(text)


# (key, label, type) -- key is the keyword argument of the analysis function
PLACEMENT_FIELDS = [
    ('x',  'x [m]',            float),
    ('y',  'y [m]',            float),
    ('z',  'z [m]',            float),
    ('rx', 'X rotation [deg]', float),
    ('ry', 'Y rotation [deg]', float),
    ('rz', 'Z rotation [deg]', float),
]
ROTATION_FIELDS = PLACEMENT_FIELDS[3:]

FUSELAGE_GEOMETRY = [
    ('L',      'Length L [m]',               float),
    ('D',      'Max diameter D [m]',         float),
    ('Ln',     'Nose length Ln [m]',         float),
    ('Lt',     'Tail cone length Lt [m]',    float),
    ('lmb_t',  'Tail end dia. / D',          float),
    ('nose',   'Nose shape',                 ('parabolic', 'conical')),
]
# (the densities of the parts are in the materials card, see MaterialGroup)
FUSELAGE_FRAMES = [
    ('N',      'Frames N',                   int),
    ('t_fr',   'Frame thickness [m]',        float),
    ('h_fr',   'Frame depth [m]',            float),
]
FUSELAGE_SKIN = [
    ('t',      'Skin thickness [m]',         float),
    ('n_long', 'Longerons',                  int),
    ('A_l',    'Longeron area [m²]',         float),
]

# wing-like surface: the first section of one side
SURFACE_PLANFORM = [
    ('span',     'Span, one side [m]',       float),
    ('c_root',   'Root chord [m]',           float),
    ('c_tip',    'Tip chord [m]',            float),
    ('N',        'Ribs',                     int),
    ('sweep',    'LE sweep [deg]',           float),
    ('dihedral', 'Dihedral [deg]',           float),
    ('twist',    'Tip twist [deg]',          float),
]
# (key, heading, width in characters, type) of the added-section table
SECTION_COLUMNS = (('span', 'Span [m]', 9, float), ('c_tip', 'Tip chord [m]', 12, float),
                   ('sweep', 'LE sweep [deg]', 13, float), ('dihedral', 'Dihedral [deg]', 13, float),
                   ('twist', 'Tip twist [deg]', 13, float), ('N', 'Ribs', 6, int))

# structure of the wing-like surfaces (default, or a surface's own)
STRUCTURE_FIELDS = [
    ('t',        'Skin thickness [m]',       float),
    ('Pc',       'Perimeter / chord',        float),
    ('t_rib',    'Rib thickness [m]',        float),
    ('t_strut',  'Strut side [m]',           float),
    ('Ac',       'Beam area / chord²',       float),
]

AIRFOIL_FIELDS = [
    ('a0',       'Lift slope a0 [1/rad]',    float),
    ('alpha_L0', 'Zero-lift angle [deg]',    float),
    ('Cm0',      'Cm0 (quarter chord)',      float),
    ('Cl_max',   'Cl_max',                   float),
    ('tc',       'Thickness t/c',            float),
    ('x_tc',     'Max thickness at x/c',     float),
]
# every parameter of a simple airfoil of the design (Airfoils tab): it can be
# used by surfaces (which ignore Cd0 .. Cd2) and by rotors
SIMPLE_AIRFOIL_FIELDS = AIRFOIL_FIELDS + [
    ('Cd0',      'Cd0 (rotors)',             float),
    ('Cd1',      'Cd1 [1/rad] (rotors)',     float),
    ('Cd2',      'Cd2 [1/rad²] (rotors)',    float),
    ('note',     'Note',                     str),
]
TABLE_AIRFOIL_FIELDS = [
    ('tc',       'Thickness t/c',            float),
    ('x_tc',     'Max thickness at x/c',     float),
    ('note',     'Note',                     str),
]

# stability inputs of a wing-like surface: its control surface (the role sets
# the kind, Main.CONTROL_LABELS) and its dynamic pressure ratio
CONTROL_FIELDS = [
    ('cf',    'Control chord / surface chord',     float),
    ('span0', 'Starts at (fraction of the span)',  float),
    ('span1', 'Ends at (fraction of the span)',    float),
    ('d_max', 'Largest deflection, each way [deg]', float),
]
ETA_FIELDS = [
    ('eta', 'Dynamic pressure ratio η (blank = automatic)', optional_float),
]

# Point masses tab: moments of inertia typed in (blank = computed)
INERTIA_FIELDS = [
    ('Ixx', 'Ixx, roll [kg m²]',    optional_float),
    ('Iyy', 'Iyy, pitch [kg m²]',   optional_float),
    ('Izz', 'Izz, yaw [kg m²]',     optional_float),
    ('Ixz', 'Ixz, product [kg m²]', optional_float),
]

ROTOR_FIELDS = [
    ('R',     'Radius R [m]',               float),
    ('rcut',  'Root cutout [m]',            float),
    ('N',     'Blades N',                   int),
    ('c',     'Chord at root cutout [m]',   float),
    ('tap',   'Taper c_tip/c_root',         float),
    ('twist', 'Twist root to tip [deg]',    float),
    ('rpm',   'Speed [rpm]',                float),
    ('theta', 'Collective at root [deg]',   float),
    ('mass',  'Mass each, with motor [kg]', float),
    ('P_max', 'Maximum shaft power each [W] (blank = no limit)', optional_float),
]

# a ducted fan group (Main.FAN, Propulsion/EDF.py); its positions and thrust axis have their own cards
FAN_FIELDS = [
    ('D',    'Tip diameter D [m]',             float),
    ('hub',  'Hub-to-tip ratio',               float),
    ('eps',  'Exit area / fan area ε',         float),
    ('L',    'Duct length [m]',                float),
    ('K',    'Duct loss K',                    float),
    ('rpm',  'Fan speed [rpm]',                float),
    ('phi',  'Flow coefficient φ at rest',     float),
    ('psi',  'Loading coefficient ψ at rest',  float),
    ('mass', 'Mass of one fan unit [kg]',      float),
    ('P_max', 'Maximum shaft power of one fan [W] (blank = no limit)', optional_float),
    ('f_duct', 'Duct drag area of one fan [m²] (blank = estimated)', optional_float),
]

# a lift rotor group in hover (Main.HOVER_ROTOR; the turning directions have their own entry)
HOVER_ROTOR_FIELDS = [
    ('hover_control', 'Trimmed and controlled with',                Main.STB.CONTROLS_HOVER),
    ('rpm_max',       'Highest speed [rpm] (blank = not known)',    optional_float),
    ('lock',          'Lock number γ (blank = simulator)',          optional_float),
    ('nu_beta',       'Flap frequency ν_β (blank = simulator)',     optional_float),
]

ROTOR_AIRFOIL_FIELDS = [
    ('a0',       'Lift slope a0 [1/rad]',  float),
    ('alpha_L0', 'Zero-lift angle [deg]',  float),
    ('Cl_max',   'Cl_max',                 float),
    ('Cd0',      'Cd0',                    float),
    ('Cd1',      'Cd1 [1/rad]',            float),
    ('Cd2',      'Cd2 [1/rad²]',           float),
]

# multicopter frame (MulticopterFrame.py)
FRAME_LAYOUT = [
    ('layout',     'Layout',                         LAYOUTS),
    ('n_arms',     'Evenly spaced: arms',            int),
    ('angle0',     'First arm, from the nose [deg]', float),
    ('arm_length', 'Arm length, hub to motor [m]',   float),
    ('h_length',   'H-frame: rail length [m]',       float),
    ('h_width',    'H-frame: rail spacing [m]',      float),
    ('coaxial',    'Coaxial: two rotors per arm',    bool),
    ('rotor_dz',   'Rotor plane above the arm [m]',  float),
]
ARM_COLUMNS = (('angle', 'Angle from the nose [deg]', 22, float), ('length', 'Length [m]', 11, float))
FRAME_ARMS = [
    ('arm_section', 'Section',                       SECTIONS),
    ('arm_d',       'Outer diameter / side [m]',     float),
    ('arm_t',       'Wall thickness [m]',            float),
]
FRAME_HUB = [
    ('hub_d',        'Plate diameter (H: length) [m]', float),
    ('plate_t',      'Plate thickness [m]',            float),
    ('stack_h',      'Plate spacing [m]',              float),
    ('n_standoff',   'Standoffs',                      int),
    ('standoff_d',   'Standoff diameter [m]',          float),
]
FRAME_CHECKS = [
    ('mount_mass', 'Motor mount mass, each [kg]',     float),
    ('safety',     'Safety factor (ultimate)',        float),
    ('resonance',  'Resonance band (0.15 = ±15 %)',   float),
]

# Flight & analysis settings
FLIGHT_FIELDS = [
    ('V',  'Flight speed V [m/s]', float),
    ('h',  'Altitude h [m]',       float),
    ('a0', 'α sweep from [deg]',   float),
    ('a1', 'α sweep to [deg]',     float),
    ('da', 'α step [deg]',         float),
]
ROTOR_DESIGN_FIELDS = [
    ('trim',  'Trim lift rotors to the weight', bool),
    ('climb', 'Lift rotor climb speed [m/s]',   float),
    ('t0',    'Collective sweep from [deg]',    float),
    ('t1',    'Collective sweep to [deg]',      float),
    ('dt',    'Collective step [deg]',          float),
]


def sim_fields():
    return [
        ('simulate', 'Simulate rotor', tuple(Main.AIRCRAFT.get('rotors', {})) + ('off',)),
        ('V',        'Speed V [m/s]',              float),
        ('alpha_s',  'Shaft α [deg]',              float),
        ('theta0',   'θ0 [deg] (blank = design)',  optional_float),
        ('theta1s',  'θ1s [deg]',                  float),
        ('theta1c',  'θ1c [deg]',                  float),
        ('gamma',    'Lock number γ',              float),
        ('nu_beta',  'Flap frequency ν_β',         float),
    ]


# Solvers tab
SOLVER_GLOBAL_FIELDS = [
    ('aero',          'Aerodynamics',                                METHOD_LABELS),
    ('weight',        'Weight',                                      Main.WEIGHT_MODELS),
    ('rotor',         'Rotors, design mode',                         DESIGN_MODELS),
    ('inflow',        'Rotor simulator inflow',                      INFLOW_MODELS),
    ('wake',          'Rotor wake',                                  WAKE_MODELS),
    ('downwash',      'Tail downwash (aircraft build-up, stability)', Main.SOLVER_CHOICES['downwash']),
    ('fq_class',      'Flying qualities: aircraft class (MIL-F-8785C)', Main.SOLVER_CHOICES['fq_class']),
    ('fq_category',   'Flying qualities: flight phase category',      Main.SOLVER_CHOICES['fq_category']),
    ('overlay',       'Overlay every aerodynamics method in the plots', bool),
    ('areal_surface', 'Areal density, surfaces [kg/m² of planform]', float),
    ('areal_body',    'Areal density, bodies [kg/m² of wetted area]', float),
]
FRACTION_FIELDS = [
    ('fraction',       'Size the structure with the empty-weight fraction', bool),
    ('empty_fraction', 'Empty-weight fraction (empty / take-off mass)',     float),
]
RESOLUTION_FIELDS = [
    ('span_n',    'Lifting line, semi-empirical: spanwise stations',  int),
    ('vlm_span',  'Vortex lattice: spanwise panels per side',         int),
    ('vlm_chord', 'Vortex lattice: chordwise panels',                 int),
    ('nll_n',     'Nonlinear lifting line: spanwise stations',        int),
    ('nll_iter',  'Nonlinear lifting line: Newton iterations per α',  int),
    ('blade_n',   'Rotor blades: radial stations',                    int),
    ('psi_steps', 'Rotor simulator: azimuth steps per revolution',    int),
]


MISSION_FIELDS = [
    ('battery_mass', 'Battery mass [kg] (blank = point mass "battery")', optional_float),
    ('e_spec',       'Pack specific energy [Wh/kg]',                     float),
    ('reserve',      'Reserve at landing (0 to 1)',                      float),
    ('eta_motor',    'Motor efficiency',                                 float),
    ('eta_esc',      'ESC efficiency',                                   float),
    ('P_aux',        'Avionics + payload power [W]',                     float),
    ('f_extra',      'Extra drag area (stopped rotors, gear) [m²]',      float),
    ('h0',           'Start altitude [m]',                               float),
    ('transition',   'Power in the transitions',                         Main.TRANSITION_POWER),
]

WAKE_FIELDS = [
    ('V',            'Lift rotors: edgewise V [m/s]', float),
    ('alpha_s',      'Lift rotors: shaft α [deg]',    float),
    ('turns',        'Wake length [turns]',           float),
    ('dpsi',         'Wake age step [deg]',           float),
    ('rc0_c',        'Initial core / tip chord',      float),
    ('a1',           'Core growth a1',                float),
    ('interactions', 'Airframe interactions',         bool),
]

STABILITY_FIELDS = [
    ('cg_from', 'CG sweep from [fraction of MAC]', optional_float),
    ('cg_to',   'CG sweep to [fraction of MAC]',   optional_float),
    ('cg_n',    'CG positions in the sweep',       int),
    ('V_from',  'Speed sweep from [m/s]',          optional_float),
    ('V_to',    'Speed sweep to [m/s]',            optional_float),
    ('V_n',     'Speeds in the sweep',             int),
    ('H',       'T3 altitude H [m] (blank = flight altitude)', optional_float),
]

# stability in hover (Main.HOVER)
HOVER_FIELDS = [
    ('controller', 'Stabiliser',                                 Main.STB.CONTROLLERS),
    ('wn',         'Suggested gains: attitude frequency [rad/s]', float),
    ('zeta',       'Suggested gains: attitude damping ζ',         float),
    ('tau_yaw',    'Suggested gains: yaw time constant [s]',      float),
    ('K_phi',      'Typed gain: roll, per bank angle [N m/rad]',  optional_float),
    ('K_p',        'Typed gain: roll rate [N m s/rad]',           optional_float),
    ('K_theta',    'Typed gain: pitch, per pitch angle [N m/rad]', optional_float),
    ('K_q',        'Typed gain: pitch rate [N m s/rad]',          optional_float),
    ('K_r',        'Typed gain: yaw rate [N m s/rad]',            optional_float),
    ('download',   'Download of the wakes on the surfaces',       bool),
    ('Cd_down',    'Download: drag coefficient',                  float),
    ('sweeps',     'Run the sweeps',                              bool),
    ('cg_from',    'Sweep: CG x from [m]',                        optional_float),
    ('cg_to',      'Sweep: CG x to [m]',                          optional_float),
    ('cg_n',       'Sweep: CG x positions',                       int),
    ('z_from',     'Sweep: CG z from [m]',                        optional_float),
    ('z_to',       'Sweep: CG z to [m]',                          optional_float),
    ('z_n',        'Sweep: CG z positions',                       int),
    ('h_to',       'Sweep: altitude up to [m]',                   optional_float),
    ('h_n',        'Sweep: altitudes',                            int),
    ('climb_to',   'Sweep: climb speed up to [m/s]',              optional_float),
    ('climb_n',    'Sweep: climb speeds',                         int),
]

# forward flight and transition (Main.TRANSITION)
FORWARD_FIELDS = [
    ('attitude',   'Pitch attitude in the transition',            Main.STB.ATTITUDE_RULES),
    ('alpha',      'Angle of attack held [deg]',                  float),
    ('control',    'Balanced by',                                 Main.STB.CONTROL_RULES),
    ('V_stop',     'Lift rotors stop at [m/s] (blank = auto)',    optional_float),
    ('V_0',        'Blending starts at [m/s] (blank = auto)',     optional_float),
    ('V_1',        'Blending ends at [m/s] (blank = auto)',       optional_float),
    ('gains',      'Suggested stabiliser gains',                  Main.STB.GAIN_RULES),
    ('wakes',      'Rotor wakes on the other parts',              bool),
    ('Cd_plate',   'Drag coefficient of a stalled surface',       float),
    ('V_to',       'Highest speed [m/s] (blank = auto)',          optional_float),
    ('V_n',        'Number of speeds',                            int),
    ('sweeps',     'Run the forward-flight sweeps',               bool),
    ('sweep_V',    'Sweeps at the speed [m/s] (blank = auto)',    optional_float),
    ('cg_from',    'Forward sweep: CG x from [m]',                optional_float),
    ('cg_to',      'Forward sweep: CG x to [m]',                  optional_float),
    ('cg_n',       'Forward sweep: CG x positions',               int),
    ('h_to',       'Forward sweep: altitude up to [m]',           optional_float),
    ('h_n',        'Forward sweep: altitudes',                    int),
    ('gamma_from', 'Forward sweep: flight path from [deg]',       optional_float),
    ('gamma_to',   'Forward sweep: flight path to [deg]',         optional_float),
    ('gamma_n',    'Forward sweep: flight paths',                 int),
    ('alpha_n',    'Forward sweep: angles of attack held',        int),
    ('simulate',   'Fly the transition in time',                  bool),
    ('sim_V',      'In time: up to [m/s] (blank = flight speed)', optional_float),
    ('sim_accel',  'In time: acceleration [m/s²]',                float),
    ('sim_hold',   'In time: time at that speed [s]',             float),
]

# name suggested for a new component of each role
NEW_NAMES = dict(wing='wing', htail='h-tail', vtail='fin', other='surface',
                 lift='lift', propulsion='prop', bodies='boom')
FAN_NAMES = dict(lift='lift fan', propulsion='fan')          # (the roles have the names of the rotor roles)
ABSOLUTE = 'Aircraft frame (absolute)'
OWN_DENSITY = 'Own density'
OWN_AIRFOIL = 'Own parameters'
PART_LABELS = {'skin': 'Skin', 'ribs': 'Ribs', 'struts': 'Struts', 'beam': 'Beam', 'frames': 'Frames',
               'longerons': 'Longerons', 'arms': 'Arms', 'hub plates': 'Hub plates',
               'standoffs': 'Standoffs'}
POLAR_FILES = [('Polar files', '*.txt *.csv *.dat *.pol *.plr'), ('All files', '*.*')]


def fmt_positions(positions):
    return '; '.join(', '.join(fmt(float(v)) for v in p) for p in positions)


def fan_summary(fan, name):
    '''The calculated line under the Fan and duct card: areas, speed, blade, and one fan at rest at sea level.'''
    if fan is None:
        return ''
    try:
        f = {k: float(fan[k]) for k in Main.EDF.KEYS}
        Main.EDF.check(f, name)
        f.update(P_max=fan.get('P_max'), f_duct=fan.get('f_duct'))
        Main.EDF.check(f, name)
        s, p = Main.EDF.size(f), Main.EDF.full(f, 0.0, 1.225, 340.29)
        duct = Main.EDF.duct_area(f, 20.0, 1.225, 1.789e-5, 340.29)
    except (ValueError, KeyError, TypeError, ZeroDivisionError) as err:
        return 'Calculated: (%s)' % err
    return ('Calculated:  A = %.1f cm²   Ae = %.1f cm²   r_m = %.1f mm   U = %.1f m/s   tip Mach %.2f\n'
            'blade β2 = %.1f°   η_f = %.3f   each fan at full throttle at rest, sea level: T = %.1f N for %.0f W (FM_e %.2f)%s\n'
            'duct drag area %.2f cm² per fan (%s, at 20 m/s and sea level)'
            % (1e4 * s['A'], 1e4 * s['Ae'], 1e3 * s['r_m'], p['U'], p['M_tip'], p['beta2'], p['eta_f'],
               p['T'], p['Ps'], p['FMe'], ', %.0f rpm by P_max' % p['rpm'] if p['limited'] else '',
               1e4 * duct, 'typed' if f['f_duct'] is not None else 'estimated'))


def parse_positions(text, where):
    '''"x, y, z; x, y, z" -> [(x, y, z), ...]'''
    try:
        points = [tuple(float(v) for v in item.split(','))
                  for item in text.split(';') if item.strip()]
    except ValueError:
        points = None
    if not points or any(len(p) != 3 for p in points):
        raise ValueError('%s: write the positions as "x, y, z; x, y, z; ..."' % where)
    return points


def fmt_spins(spin):
    '''the turning directions of a rotor group as text ("auto", or one entry per listed position)'''
    if not spin:
        return 'auto'
    return ', '.join('auto' if s is None else Main.STB.SPIN_LABELS[s] for s in spin)


def parse_spins(text, where):
    '''"auto", or "CCW, CW, auto, ..." -> None or [+1, -1, None, ...]'''
    names = {'ccw': 1, 'cw': -1, 'auto': None, '': None}
    items = [t.strip().lower() for t in text.replace(';', ',').split(',')]
    if any(t not in names for t in items):
        raise ValueError('%s: write "auto", or CCW, CW or auto for every listed position' % where)
    out = [names[t] for t in items]
    return out if any(s is not None for s in out) else None


def fmt(value):
    if value is None:
        return ''
    return str(value) if isinstance(value, int) else '%.10g' % value


def parse(text, typ, where):
    try:
        return typ(text.strip())
    except ValueError:
        kind = 'whole number' if typ is int else 'number'
        raise ValueError('%s: "%s" is not a valid %s' % (where, text.strip(), kind))


# ------------------------------------------------------------------------------
# Input widgets
# ------------------------------------------------------------------------------
class FieldGroup(ttk.LabelFrame):
    '''
    A titled card of labelled inputs; values() parses them. The fields can be
    laid out in several label/input column groups (columns): each field takes
    three grid columns, label, input and its ⓘ (the explanation from
    GUI_Help.HELP, or helps[key]). on_change is called whenever any input of
    the card changes.
    '''

    def __init__(self, parent, title, specs, defaults, optional=False, columns=1,
                 on_change=None, width=10, helps=None):
        super().__init__(parent, text=title, padding=8)
        self.title = title
        self.specs = specs
        self.defaults = defaults
        self.optional = optional
        self.vars = {}
        self.widgets = {}
        helps = helps or {}
        row = 0
        self.include = tk.BooleanVar(value=defaults.get('include', True))
        if optional:
            ttk.Checkbutton(self, text='Include in the analyses', variable=self.include).grid(
                row=row, column=0, columnspan=2, sticky='w', pady=(0, 4))
            self._info(HELP.info(self, 'Include in the analyses'), row, 2, pady=(0, 4))
            row += 1
        per_col = max(1, -(-len(specs) // columns))
        for i, (key, label, typ) in enumerate(specs):
            r, c = row + i % per_col, 3 * (i // per_col)
            left = 0 if c == 0 else 18
            if typ is bool:
                var = tk.BooleanVar(value=bool(defaults[key]))
                widget = ttk.Checkbutton(self, text=label, variable=var)
                widget.grid(row=r, column=c, columnspan=2, sticky='w', padx=(left, 0), pady=2)
            else:
                ttk.Label(self, text=label).grid(row=r, column=c, sticky='w', padx=(left, 8), pady=2)
                var = tk.StringVar(value=self._show(typ, defaults[key]))
                if isinstance(typ, (dict, tuple, list)):
                    choices = [str(v) for v in (typ.values() if isinstance(typ, dict) else typ)]
                    widget = ttk.Combobox(self, textvariable=var, values=choices, state='readonly',
                                          width=min(24, max(width, max(len(v) for v in choices) + 1)))
                else:
                    widget = ttk.Entry(self, textvariable=var, width=max(width, 26) if typ is str else width)
                widget.grid(row=r, column=c + 1, sticky='ew', pady=2)
            self._info(HELP.info(self, label, helps.get(key)), r, c + 2)
            self.vars[key] = var
            self.widgets[key] = widget
            if on_change is not None:
                var.trace_add('write', lambda *_: on_change())
        if on_change is not None:
            self.include.trace_add('write', lambda *_: on_change())
        for c in range(columns):
            self.columnconfigure(3 * c + 1, weight=1)
        self.next_row = row + per_col              # for extra widgets below

    @staticmethod
    def _info(button, row, column, pady=2):
        '''Put an ⓘ (or nothing, for None) in the grid.'''
        if button is not None:
            button.grid(row=row, column=column, sticky='w', padx=(3, 0), pady=pady)

    @staticmethod
    def _show(typ, value):
        if isinstance(typ, dict):
            return typ.get(value, str(value))
        if isinstance(typ, (tuple, list)):
            return str(value)
        if typ is str:
            return '' if value is None else str(value)
        return fmt(value)

    def values(self):
        out = {}
        for key, label, typ in self.specs:
            v = self.vars[key].get()
            if typ is bool:
                out[key] = bool(v)
            elif isinstance(typ, dict):
                out[key] = {lab: k for k, lab in typ.items()}.get(v, v)
            elif isinstance(typ, (tuple, list)):
                out[key] = v
            else:
                out[key] = parse(v, typ, '%s -> %s' % (self.title, label))
        return out

    def set(self, values):
        '''Fill the inputs from a dict like the one values() returns.'''
        self.include.set(values.get('include', True))
        for key, _, typ in self.specs:
            if key in values:
                self.vars[key].set(bool(values[key]) if typ is bool else self._show(typ, values[key]))

    def reset(self):
        self.set(self.defaults)


class BoundGroup(FieldGroup):
    '''
    A FieldGroup tied to a dict of the aircraft definition: every valid change
    is written into the dict at once. While an entry cannot be read (half
    typed), the dict keeps its last valid values and error holds the message.
    changed(group) is called after every change.
    '''

    def __init__(self, parent, title, specs, data, changed, label=None, **kw):
        self.data = data
        self.error = None
        self._notify = changed
        super().__init__(parent, title, specs, data, on_change=self._changed, **kw)
        if label:
            self.title = label                    # used in the error messages

    def _changed(self):
        try:
            values = self.values()
        except ValueError as err:
            self.error = str(err)
        else:
            self.error = None
            self.data.update(values)
            if self.optional:
                self.data['include'] = bool(self.include.get())
        self._notify(self)


class MaterialGroup(ttk.LabelFrame):
    '''
    Material of every part of a structure block (kind 'structure', 'body' or
    'frame', see Main.MATERIAL_PARTS): per part a drop-down with the
    materials of the design and the density -- typed in for "Own density",
    shown (greyed) for a material. The frame card also has the modulus and
    the allowable stress of the arms, which come from the arm material when
    it has one. Valid changes are written into the block at once; error
    holds the message while something cannot be used. changed(self) is
    called after every change.
    '''

    EXTRA = (('E_arm', 'Arm modulus E [Pa]', 'E'), ('sigma_arm', 'Arm allowable stress [Pa]', 'sigma'))

    def __init__(self, parent, title, kind, block, materials, changed, label=None):
        super().__init__(parent, text=title, padding=8)
        self.kind, self.block, self.materials = kind, block, materials
        self.title = label or title
        self._material_error, self._parse_error = None, None
        self._notify = changed
        self._busy = True
        self.rows = {}                            # density key -> (material key, part, material var, density var, entry)
        self.extra = {}                           # key -> (var, entry, material key)
        names = [OWN_DENSITY] + list(materials)
        for c, head in enumerate(('Part', 'Material', 'Density [kg/m³]')):
            ttk.Label(self, text=head, foreground='gray').grid(row=0, column=c, sticky='w', padx=(0, 8))
        r = 0
        for r, (rho_key, (mat_key, part)) in enumerate(Main.MATERIAL_PARTS[kind].items(), 1):
            ttk.Label(self, text=PART_LABELS[part]).grid(row=r, column=0, sticky='w', padx=(0, 8), pady=2)
            mat = tk.StringVar(value=block.get(mat_key) or OWN_DENSITY)
            box = ttk.Combobox(self, textvariable=mat, values=names, state='readonly', width=22)
            box.grid(row=r, column=1, sticky='ew', padx=(0, 8), pady=2)
            box.bind('<<ComboboxSelected>>', lambda e, k=rho_key: self._chosen(k))
            rho = tk.StringVar()
            entry = ttk.Entry(self, textvariable=rho, width=10)
            entry.grid(row=r, column=2, sticky='ew', pady=2)
            rho.trace_add('write', lambda *_: self._typed())
            FieldGroup._info(HELP.info(self, PART_LABELS[part], HELP.PART_HELP[part]), r, 3)
            self.rows[rho_key] = (mat_key, part, mat, rho, entry)
        if kind == 'frame':
            for r, (key, text, prop) in enumerate(self.EXTRA, r + 1):
                ttk.Label(self, text=text).grid(row=r, column=0, columnspan=2, sticky='w', pady=2)
                var = tk.StringVar()
                entry = ttk.Entry(self, textvariable=var, width=10)
                entry.grid(row=r, column=2, sticky='ew', pady=2)
                var.trace_add('write', lambda *_: self._typed())
                FieldGroup._info(HELP.info(self, text), r, 3)
                self.extra[key] = (var, entry, prop)
        ttk.Label(self, foreground='gray', justify='left', wraplength=330,
                  text='The list holds the materials of this design (Materials tab). '
                       '"Own density" uses the number typed here.').grid(
            row=r + 1, column=0, columnspan=4, sticky='w', pady=(6, 0))
        self.next_row = r + 2
        self._show()
        self._busy = False

    @property
    def error(self):
        return self._material_error or self._parse_error

    def _material(self, rho_key):
        '''(name, material or None) of a part; name is None for its own density'''
        name = self.block.get(self.rows[rho_key][0])
        return (name, self.materials.get(name)) if name else (None, None)

    def _show(self):
        '''Fill the density (and arm) boxes and grey the ones a material sets.'''
        busy, self._busy = self._busy, True
        problems = []
        for rho_key, (mat_key, part, mat, rho, entry) in self.rows.items():
            name, m = self._material(rho_key)
            entry.state(['!disabled'])
            if name is None:
                rho.set(fmt(self.block[rho_key]))
            else:
                rho.set(fmt(m['rho']) if m else '?')
                entry.state(['disabled'])
                if m is None:
                    problems.append('%s -> %s: the material "%s" is not in this design'
                                    % (self.title, PART_LABELS[part], name))
        name, m = self._material('rho_arm') if self.extra else (None, None)
        for key, (var, entry, prop) in self.extra.items():
            entry.state(['!disabled'])
            if name is None:
                var.set(fmt(self.block[key]))
            else:
                var.set(fmt(m[prop]) if m and m.get(prop) else '?')
                entry.state(['disabled'])
                if m and not m.get(prop):
                    problems.append('%s: the arm material "%s" has no %s (give it one in the '
                                    'Materials tab)' % (self.title, name,
                                                        'modulus' if prop == 'E' else 'strength'))
        self._material_error = problems[0] if problems else None
        self._busy = busy

    def _chosen(self, rho_key):
        '''A material was picked for a part.'''
        mat_key, part, mat, rho, entry = self.rows[rho_key]
        _, old = self._material(rho_key)
        picked = mat.get()
        if picked == OWN_DENSITY:
            if old:                               # start from the numbers of the material it had
                self.block[rho_key] = old['rho']
                if rho_key == 'rho_arm':
                    for key, (_, _, prop) in self.extra.items():
                        if old.get(prop):
                            self.block[key] = old[prop]
            self.block[mat_key] = None
        else:
            self.block[mat_key] = picked
        self._show()
        self._notify(self)

    def _typed(self):
        '''A density (or arm value) was typed.'''
        if self._busy:
            return
        problem = None
        for rho_key, (mat_key, part, mat, rho, entry) in self.rows.items():
            if self._material(rho_key)[0] is None:
                try:
                    self.block[rho_key] = parse(rho.get(), float, '%s -> %s density' % (self.title, PART_LABELS[part]))
                except ValueError as err:
                    problem = problem or str(err)
        if self.extra and self._material('rho_arm')[0] is None:
            for key, (var, entry, prop) in self.extra.items():
                try:
                    self.block[key] = parse(var.get(), float, '%s -> arm %s' % (
                        self.title, 'modulus' if prop == 'E' else 'allowable stress'))
                except ValueError as err:
                    problem = problem or str(err)
        self._parse_error = problem
        self._notify(self)


class AirfoilGroup(ttk.LabelFrame):
    '''
    Airfoil of a surface or rotor group: a drop-down with the airfoils of the
    design. "Own parameters" shows the component's own simple parameters to
    edit; a named airfoil shows what it is (it is edited in the Airfoils
    tab). changed(self) is called after every change, rebuild() when the
    card has to be drawn again (another airfoil was picked).
    '''

    def __init__(self, parent, comp, airfoils, fields, changed, rebuild, label):
        super().__init__(parent, text='Airfoil', padding=8)
        self.comp, self.airfoils = comp, airfoils
        self.title, self.error = label, None
        self._notify, self._rebuild = changed, rebuild
        ttk.Label(self, text='Airfoil').grid(row=0, column=0, sticky='w', padx=(0, 8), pady=2)
        name = comp.get('airfoil_name')
        self.choice = tk.StringVar(value=name or OWN_AIRFOIL)
        box = ttk.Combobox(self, textvariable=self.choice, values=[OWN_AIRFOIL] + list(airfoils),
                           state='readonly', width=26)
        box.grid(row=0, column=1, sticky='w', pady=2)
        box.bind('<<ComboboxSelected>>', lambda e: self._chosen())
        FieldGroup._info(HELP.info(self, 'Airfoil'), 0, 2)
        self.inner = None
        if not name:
            self.inner = BoundGroup(self, 'Own parameters', fields, comp['airfoil'], self._inner_changed,
                                    columns=2, width=8, label=label)
            self.inner.grid(row=1, column=0, columnspan=3, sticky='ew', pady=(6, 0))
        elif name in airfoils:
            d = airfoils[name]
            text = '%s:  %s' % (AFL.KINDS[d.get('kind', 'simple')], AFL.summary(d))
            if d.get('note'):
                text += '\n' + d['note']
            ttk.Label(self, text=text, justify='left', wraplength=380).grid(
                row=1, column=0, columnspan=3, sticky='w', pady=(6, 0))
            ttk.Label(self, text='It is edited in the Airfoils tab; every component that uses it '
                                 'follows.', foreground='gray', justify='left', wraplength=380).grid(
                row=2, column=0, columnspan=3, sticky='w', pady=(4, 0))
        else:
            self.error = '%s: the airfoil "%s" is not in this design' % (label, name)
            ttk.Label(self, text='"%s" is not in the airfoils of this design.\nChoose another one, '
                                 'or add it in the Airfoils tab.' % name, foreground='crimson',
                      justify='left').grid(row=1, column=0, columnspan=3, sticky='w', pady=(6, 0))

    def _inner_changed(self, group):
        self.error = group.error
        self._notify(self)

    def _chosen(self):
        picked = self.choice.get()
        old = self.airfoils.get(self.comp.get('airfoil_name'))
        if picked == OWN_AIRFOIL:
            if old is not None:                   # start from the numbers of the airfoil it had
                self.comp['airfoil'].update(own_airfoil_values(old, self.comp['airfoil']))
            self.comp['airfoil_name'] = None
        else:
            self.comp['airfoil_name'] = picked
        self._rebuild()                           # draws the card again (this one is destroyed)


def own_airfoil_values(definition, own):
    '''
    Values for a component's own simple parameters (the keys of own) taken
    from an airfoil definition: its parameters if it is a simple one, the
    straight line fitted to its polars otherwise.
    '''
    try:
        values = dict(AFL.properties(definition), tc=definition.get('tc', 0.12),
                      x_tc=definition.get('x_tc', 0.3))
    except (ValueError, KeyError, TypeError):
        return {}
    if definition.get('kind', 'simple') == 'simple':
        values.update({k: definition[k] for k in ('Cd0', 'Cd1', 'Cd2') if k in definition})
    return {k: float('%.6g' % v) for k, v in values.items() if k in own}


class PointMassEditor(ttk.LabelFrame):
    '''Editable list of point masses (name, mass, position, useful load).'''

    COLUMNS = ('name', 'mass', 'x', 'y', 'z', 'useful')
    HEADINGS = ('Name', 'Mass [kg]', 'x [m]', 'y [m]', 'z [m]', 'Useful load')
    YES, NO = 'yes', ''

    def __init__(self, parent, defaults, on_change=None, height=14):
        super().__init__(parent, text='Point masses (aircraft frame: x aft from the nose tip, '
                                      'y right, z up)', padding=8)
        self.defaults = defaults
        self.on_change = on_change or (lambda: None)
        self.tree = ttk.Treeview(self, columns=self.COLUMNS, show='headings',
                                 height=height, selectmode='browse')
        font = tkfont.nametofont('TkDefaultFont')
        ttk.Style(self).configure('Treeview', rowheight=font.metrics('linespace') + 6)
        for col, head, chars in zip(self.COLUMNS, self.HEADINGS, (18, 10, 9, 9, 9, 11)):
            self.tree.heading(col, text=head)
            self.tree.column(col, width=font.measure('0' * chars),
                             anchor='w' if col == 'name' else 'center' if col == 'useful' else 'e')
        n = len(self.COLUMNS)
        self.tree.grid(row=0, column=0, columnspan=n, sticky='nsew')
        bar = ttk.Scrollbar(self, orient='vertical', command=self.tree.yview)
        self.tree.configure(yscrollcommand=bar.set)
        bar.grid(row=0, column=n, sticky='ns')
        self.tree.bind('<<TreeviewSelect>>', self._on_select)

        self.vars = {}
        for i, col in enumerate(self.COLUMNS[:-1]):
            HELP.labelled(self, self.HEADINGS[i], HELP.POINT_MASS_HELP[col]).grid(
                row=1, column=i, sticky='w', pady=(8, 0))
            var = tk.StringVar()
            ttk.Entry(self, textvariable=var, width=18 if col == 'name' else 9).grid(
                row=2, column=i, sticky='ew', padx=1)
            self.vars[col] = var
        self.useful = tk.BooleanVar(value=False)
        cell = ttk.Frame(self)
        cell.grid(row=2, column=n - 1, sticky='w', padx=(6, 0))
        ttk.Checkbutton(cell, text='Useful load', variable=self.useful).pack(side='left')
        HELP.info(cell, 'Useful load', HELP.POINT_MASS_HELP['useful']).pack(side='left', padx=(2, 0))

        buttons = ttk.Frame(self)
        buttons.grid(row=3, column=0, columnspan=n, sticky='w', pady=(6, 0))
        ttk.Button(buttons, text='Add', command=self.add).pack(side='left')
        ttk.Button(buttons, text='Update selected', command=self.update_selected).pack(side='left', padx=4)
        ttk.Button(buttons, text='Remove selected', command=self.remove).pack(side='left')
        ttk.Label(self, text='Select a row to copy it into the boxes, edit, then Update. Useful load '
                             '(battery, payload) is what the empty-weight fraction model sizes the '
                             'aircraft for (Solvers tab).',
                  foreground='gray', wraplength=560, justify='left').grid(
            row=4, column=0, columnspan=n, sticky='w', pady=(4, 0))
        self.reset()

    def reset(self):
        self.load(self.defaults)

    def load(self, rows):
        '''Replace the table with rows of (name, mass, (x, y, z), useful) (or the older 3-tuples).'''
        self.tree.delete(*self.tree.get_children())
        for row in rows:
            name, m, (x, y, z) = row[:3]
            useful = row[3] if len(row) > 3 else str(name).lower() in Main.USEFUL_NAMES
            self.tree.insert('', 'end', values=(name, m, x, y, z, self.YES if useful else self.NO))
        self.on_change()

    def _on_select(self, _event=None):
        sel = self.tree.selection()
        if sel:
            values = self.tree.item(sel[0], 'values')
            for col, val in zip(self.COLUMNS[:-1], values):
                self.vars[col].set(val)
            self.useful.set(len(values) > 5 and values[5] == self.YES)

    def _read_entries(self, skip=None):
        name = self.vars['name'].get().strip()
        if not name:
            raise ValueError('Point mass needs a name')
        for item in self.tree.get_children():
            if item != skip and str(self.tree.item(item, 'values')[0]) == name:
                raise ValueError('Point mass "%s" already exists' % name)
        try:
            nums = [float(self.vars[col].get()) for col in self.COLUMNS[1:-1]]
        except ValueError:
            raise ValueError('Point mass "%s": mass, x, y, z must be numbers' % name)
        if nums[0] < 0:
            raise ValueError('Point mass "%s": mass must be >= 0' % name)
        return [name] + nums + [self.YES if self.useful.get() else self.NO]

    def add(self):
        try:
            self.tree.insert('', 'end', values=self._read_entries())
        except ValueError as err:
            messagebox.showerror('Point masses', str(err))
            return
        self.on_change()

    def update_selected(self):
        sel = self.tree.selection()
        if not sel:
            messagebox.showinfo('Point masses', 'Select a point mass in the list first')
            return
        try:
            self.tree.item(sel[0], values=self._read_entries(skip=sel[0]))
        except ValueError as err:
            messagebox.showerror('Point masses', str(err))
            return
        self.on_change()

    def remove(self):
        for item in self.tree.selection():
            self.tree.delete(item)
        self.on_change()

    def items(self):
        '''list of (name, mass, (x, y, z), useful), the Main.AIRCRAFT format'''
        out = []
        for item in self.tree.get_children():
            values = list(self.tree.item(item, 'values')) + [self.NO]
            name, m, x, y, z, useful = values[:6]
            out.append((str(name), float(m), (float(x), float(y), float(z)), useful == self.YES))
        return out


class LoadingCaseEditor(ttk.LabelFrame):
    '''
    The loading cases of the CG sweep (Results -> Stability): rows of (case,
    point mass, present, moved to x), the Main.AIRCRAFT['loading_cases']
    format. names() gives the point masses of the design (for the drop-down).
    '''

    COLUMNS = ('case', 'item', 'present', 'x')
    HEADINGS = ('Case', 'Point mass', 'Present', 'Moved to x [m]')
    YES, NO = 'yes', 'no'

    def __init__(self, parent, rows, names, on_change=None, height=5):
        super().__init__(parent, text='Loading cases (the CG sweep in Results → Stability)', padding=8)
        self.names = names
        self.on_change = on_change or (lambda: None)
        self.tree = ttk.Treeview(self, columns=self.COLUMNS, show='headings', height=height, selectmode='browse')
        font = tkfont.nametofont('TkDefaultFont')
        for col, head, chars in zip(self.COLUMNS, self.HEADINGS, (20, 14, 8, 14)):
            self.tree.heading(col, text=head)
            self.tree.column(col, width=font.measure('0' * chars), anchor='w' if col in ('case', 'item') else 'center')
        n = len(self.COLUMNS)
        self.tree.grid(row=0, column=0, columnspan=n, sticky='nsew')
        bar = ttk.Scrollbar(self, orient='vertical', command=self.tree.yview)
        self.tree.configure(yscrollcommand=bar.set)
        bar.grid(row=0, column=n, sticky='ns')
        self.tree.bind('<<TreeviewSelect>>', self._on_select)

        self.case, self.item, self.x = tk.StringVar(), tk.StringVar(), tk.StringVar()
        self.present = tk.BooleanVar(value=True)
        for i, col in enumerate(self.COLUMNS):
            HELP.labelled(self, self.HEADINGS[i], HELP.LOADING_CASE_HELP[col]).grid(row=1, column=i, sticky='w',
                                                                                   pady=(8, 0))
        ttk.Entry(self, textvariable=self.case, width=20).grid(row=2, column=0, sticky='ew', padx=1)
        self.item_box = ttk.Combobox(self, textvariable=self.item, state='readonly', width=13)
        self.item_box.grid(row=2, column=1, sticky='ew', padx=1)
        ttk.Checkbutton(self, text='Present', variable=self.present).grid(row=2, column=2, sticky='w', padx=(6, 0))
        ttk.Entry(self, textvariable=self.x, width=12).grid(row=2, column=3, sticky='ew', padx=1)

        buttons = ttk.Frame(self)
        buttons.grid(row=3, column=0, columnspan=n, sticky='w', pady=(6, 0))
        ttk.Button(buttons, text='Add', command=self.add).pack(side='left')
        ttk.Button(buttons, text='Update selected', command=self.update_selected).pack(side='left', padx=4)
        ttk.Button(buttons, text='Remove selected', command=self.remove).pack(side='left')
        ttk.Label(self, text='Each row changes one point mass in a case: untick Present to take it out, or give '
                             'the x it moves to (blank = where it is). Rows with the same case name belong '
                             'together. Every case is a marked point on the CG sweep plots; the structure is '
                             'not resized for a case.',
                  foreground='gray', wraplength=520, justify='left').grid(
            row=4, column=0, columnspan=n, sticky='w', pady=(4, 0))
        self.load(rows)

    def refresh_names(self):
        '''The point masses changed: offer the present names in the drop-down.'''
        names = list(self.names())
        self.item_box.configure(values=names)
        if self.item.get() not in names:
            self.item.set(names[0] if names else '')

    def load(self, rows):
        '''Replace the table with rows of dict(case, item, present, x).'''
        self.tree.delete(*self.tree.get_children())
        for r in rows:
            self.tree.insert('', 'end', values=(r['case'], r['item'], self.YES if r['present'] else self.NO,
                                                fmt(r['x'])))
        self.refresh_names()
        self.on_change()

    def _on_select(self, _event=None):
        sel = self.tree.selection()
        if sel:
            case, item, present, x = self.tree.item(sel[0], 'values')
            self.case.set(case)
            self.item.set(item)
            self.present.set(present == self.YES)
            self.x.set(x)

    def _read_entries(self):
        case, item = self.case.get().strip(), self.item.get().strip()
        if not case:
            raise ValueError('Loading case: give the case a name')
        if not item:
            raise ValueError('Loading case: pick a point mass (add point masses first)')
        try:
            x = optional_float(self.x.get())
        except ValueError:
            raise ValueError('Loading case "%s": x must be a number, or blank' % case)
        if self.present.get() and x is None:
            raise ValueError('Loading case "%s": untick Present to take %s out, or give the x it moves to'
                             % (case, item))
        return (case, item, self.YES if self.present.get() else self.NO, fmt(x))

    def add(self):
        try:
            self.tree.insert('', 'end', values=self._read_entries())
        except ValueError as err:
            messagebox.showerror('Loading cases', str(err))
            return
        self.on_change()

    def update_selected(self):
        sel = self.tree.selection()
        if not sel:
            messagebox.showinfo('Loading cases', 'Select a row first')
            return
        try:
            self.tree.item(sel[0], values=self._read_entries())
        except ValueError as err:
            messagebox.showerror('Loading cases', str(err))
            return
        self.on_change()

    def remove(self):
        for item in self.tree.selection():
            self.tree.delete(item)
        self.on_change()

    def rows(self):
        '''the table as [dict(case, item, present, x)]'''
        out = []
        for row in self.tree.get_children():
            case, item, present, x = self.tree.item(row, 'values')
            out.append(dict(case=str(case), item=str(item), present=present == self.YES,
                            x=optional_float(str(x))))
        return out


class TableEditor(ttk.LabelFrame):
    '''
    Small editable table of numbers (added wing sections, custom frame arms).
    columns = ((key, heading, width in characters, type), ...); the rows are
    dicts. on_change(rows) is called after every edit. helps = {key:
    explanation} puts an ⓘ next to the heading above each entry.
    '''

    def __init__(self, parent, title, columns, rows, on_change, height=3, note=None, helps=None):
        super().__init__(parent, text=title, padding=8)
        self.columns = columns
        self.on_change = on_change
        n = len(columns)
        self.tree = ttk.Treeview(self, columns=[c[0] for c in columns], show='headings',
                                 height=height, selectmode='browse')
        font = tkfont.nametofont('TkDefaultFont')
        for key, head, chars, _ in columns:
            self.tree.heading(key, text=head)
            self.tree.column(key, width=font.measure('0' * chars), anchor='e')
        self.tree.grid(row=0, column=0, columnspan=n, sticky='nsew')
        self.tree.bind('<<TreeviewSelect>>', self._on_select)
        self.vars = {}
        for i, (key, head, chars, _) in enumerate(columns):
            if helps:
                HELP.labelled(self, head, helps.get(key)).grid(row=1, column=i, sticky='w', pady=(6, 0))
            var = tk.StringVar()
            ttk.Entry(self, textvariable=var, width=chars).grid(row=2, column=i, sticky='ew',
                                                                padx=1, pady=(2, 0))
            self.vars[key] = var
        buttons = ttk.Frame(self)
        buttons.grid(row=3, column=0, columnspan=n, sticky='w', pady=(6, 0))
        for text, command in (('Add', self.add), ('Update selected', self.update_selected),
                              ('Remove selected', self.remove), ('▲', lambda: self.move(-1)),
                              ('▼', lambda: self.move(1))):
            ttk.Button(buttons, text=text, command=command,
                       width=3 if len(text) == 1 else None).pack(side='left', padx=(0, 4))
        if note:
            ttk.Label(self, text=note, foreground='gray', justify='left', wraplength=520).grid(
                row=4, column=0, columnspan=n, sticky='w', pady=(6, 0))
        for row in rows:
            self.tree.insert('', 'end', values=[fmt(row[key]) for key, _, _, _ in columns])

    def _on_select(self, _event=None):
        sel = self.tree.selection()
        if sel:
            for (key, _, _, _), val in zip(self.columns, self.tree.item(sel[0], 'values')):
                self.vars[key].set(val)

    def _entries(self):
        return {key: parse(self.vars[key].get(), typ, '%s -> %s' % (self.cget('text'), head))
                for key, head, _, typ in self.columns}

    def _edit(self, action):
        try:
            row = self._entries()
        except ValueError as err:
            messagebox.showerror('Table', str(err))
            return
        action([fmt(row[key]) for key, _, _, _ in self.columns])
        self.on_change(self.rows())

    def add(self):
        self._edit(lambda values: self.tree.insert('', 'end', values=values))

    def update_selected(self):
        sel = self.tree.selection()
        if not sel:
            messagebox.showinfo('Table', 'Select a row first')
            return
        self._edit(lambda values: self.tree.item(sel[0], values=values))

    def remove(self):
        for item in self.tree.selection():
            self.tree.delete(item)
        self.on_change(self.rows())

    def move(self, step):
        sel = self.tree.selection()
        if sel:
            index = self.tree.index(sel[0]) + step
            if 0 <= index < len(self.tree.get_children()):
                self.tree.move(sel[0], '', index)
                self.on_change(self.rows())

    def rows(self):
        out = []
        for item in self.tree.get_children():
            values = self.tree.item(item, 'values')
            out.append({key: typ(float(v)) if typ is int else typ(v)
                        for (key, _, _, typ), v in zip(self.columns, values)})
        return out


class ScrollableFrame(ttk.Frame):
    '''Scrollable container (both directions); put widgets in self.inner.'''

    def __init__(self, parent, padding=10):
        super().__init__(parent)
        self.canvas = tk.Canvas(self, highlightthickness=0, borderwidth=0)
        ybar = ttk.Scrollbar(self, orient='vertical', command=self.canvas.yview)
        xbar = ttk.Scrollbar(self, orient='horizontal', command=self.canvas.xview)
        self.canvas.configure(yscrollcommand=ybar.set, xscrollcommand=xbar.set)
        self.inner = ttk.Frame(self.canvas, padding=padding)
        self.padding = padding
        self.on_width = []                        # callbacks(available width)
        self._fit_job = None
        self._window = self.canvas.create_window((0, 0), window=self.inner, anchor='nw')
        self.inner.bind('<Configure>', lambda e: self.canvas.configure(
            scrollregion=self.canvas.bbox('all')))
        self.canvas.bind('<Configure>', self._on_canvas)
        self.canvas.grid(row=0, column=0, sticky='nsew')
        ybar.grid(row=0, column=1, sticky='ns')
        xbar.grid(row=1, column=0, sticky='ew')
        self.rowconfigure(0, weight=1)
        self.columnconfigure(0, weight=1)
        self.bind_all('<MouseWheel>', self._on_wheel, add='+')

    def _on_canvas(self, event):
        for callback in self.on_width:
            callback(event.width - 2 * self.padding)
        self.fit()

    def fit(self):
        '''
        Make the content as wide as the visible area (wider only if it must
        be). Call it after the content changed; the work is done once the
        layout has settled, because the width the content needs is only
        known then.
        '''
        if self._fit_job is None:
            self._fit_job = self.after_idle(self._fit)

    def _fit(self):
        self._fit_job = None
        self.inner.update_idletasks()
        self.canvas.itemconfigure(self._window, width=max(self.canvas.winfo_width(),
                                                          self.inner.winfo_reqwidth()))

    def to_top(self):
        '''Scroll back to the top left corner.'''
        self.canvas.xview_moveto(0.0)
        self.canvas.yview_moveto(0.0)

    def _on_wheel(self, event):
        # scroll only while the pointer is over this panel
        widget = self.winfo_containing(event.x_root, event.y_root)
        if widget is not None and str(widget).startswith(str(self.canvas)):
            if self.inner.winfo_reqheight() > self.canvas.winfo_height():
                self.canvas.yview_scroll(int(-event.delta / 120), 'units')


class CardFlow(ttk.Frame):
    '''
    Lays its cards out like words in a paragraph: left to right at their own
    width, wrapping to a new row when the next card does not fit the
    available width. Create the cards with this frame as parent and add()
    them in reading order; reflow(width) is called when the panel resizes.
    (Internally a fine grid of Q-pixel columns, each card spanning as many as
    its width needs.)
    '''

    GAP = 12
    Q = 8

    def __init__(self, parent):
        super().__init__(parent)
        self.cards = []
        self.width = 600                          # last available width
        self._layout = None
        self._ncols = 0

    def add(self, card):
        self.cards.append(card)
        return card

    def clear(self):
        '''Remove every card (for a panel that is rebuilt).'''
        for card in self.cards:
            card.destroy()
        self.cards, self._layout = [], None

    def reflow(self, width=None):
        if width is not None:
            self.width = width
        if not self.cards:
            return
        if any(c.winfo_reqwidth() <= 1 for c in self.cards):
            self.update_idletasks()
        # (read the width only now: a resize handled during update_idletasks
        # has set a newer one, which this call must not undo)
        width = self.width
        places, row, x = [], 0, 0
        for card in self.cards:
            span = -(-(card.winfo_reqwidth() + self.GAP) // self.Q)
            if x > 0 and (x + span) * self.Q > width:
                row, x = row + 1, 0
            places.append((row, x, span))
            x += span
        if places == self._layout:
            return
        self._layout = places
        for card, (r, c, span) in zip(self.cards, places):
            card.grid(row=r, column=c, columnspan=span, sticky='nsew',
                      padx=(0, self.GAP), pady=(0, self.GAP))
        ncols = max(c + span for _, c, span in places)
        for c in range(max(ncols, self._ncols)):
            self.columnconfigure(c, weight=0, minsize=self.Q if c < ncols else 0)
        self._ncols = ncols


def page(notebook, title, intro=None):
    '''A scrollable sub-tab whose cards flow to fill the width; returns its CardFlow.'''
    frame = ScrollableFrame(notebook)
    notebook.add(frame, text='  %s  ' % title)
    if intro:
        label = ttk.Label(frame.inner, text=intro, foreground='gray', justify='left')
        label.grid(row=0, column=0, sticky='w', pady=(0, 8))
        frame.on_width.append(lambda width: label.configure(wraplength=max(240, width)))
    flow = CardFlow(frame.inner)
    flow.grid(row=1, column=0, sticky='nw')
    frame.on_width.append(flow.reflow)
    flow.scroll = frame                           # (the tab itself, for notebook.select)
    return flow


def analysis_groups(an):
    '''Flight & analysis settings (the analysis() format) -> values of each card'''
    fl, r = an['flight'], an['rotor']
    return dict(
        flight=dict(V=fl['V'], h=fl['h'], a0=fl['alpha'][0], a1=fl['alpha'][1], da=fl['alpha'][2]),
        design=dict(trim=r['trim'], climb=r['climb'], t0=r['theta_sweep'][0],
                    t1=r['theta_sweep'][1], dt=r['theta_sweep'][2]),
        sim=dict(r['sim'], simulate=r['simulate'] if r['simulate'] is not None else 'off'),
        performance={**Main.PERFORMANCE, **(an.get('performance') or {})},     # (files from before Stage 5a)
        sizing={**Main.SIZING, **(an.get('sizing') or {})},
        resize={**Main.RESIZE, **(an.get('resize') or {})},                    # (and before Stage 5b)
        wake=dict(an['wake']),
        stability={**Main.STABILITY, **(an.get('stability') or {})},   # (files from before the stability module)
        hover={**Main.HOVER, **(an.get('hover') or {})},               # (files from before its Stage 3)
        forward={**Main.TRANSITION, **(an.get('forward') or {})})      # (and before its Stage 4)


def solvers_from_analysis(an):
    '''
    The solver choices of a file saved before the Solvers tab (they were in
    its Flight & analysis settings): {solver: model} for Main.upgrade.
    '''
    out = {}
    r = an.get('rotor') or {}
    for key, value, choices in (('aero', an.get('method'), METHOD_LABELS),
                                ('rotor', r.get('model'), DESIGN_MODELS),
                                ('inflow', (r.get('sim') or {}).get('inflow'), INFLOW_MODELS)):
        if value in choices:
            out[key] = value
    if 'overlay' in an:
        out['overlay'] = bool(an['overlay'])
    return out


DEFAULT_ANALYSIS = dict(flight=Main.FLIGHT, rotor=Main.ROTOR, wake=Main.WAKE, mission=Main.MISSION,
                        stability=Main.STABILITY, hover=Main.HOVER, forward=Main.TRANSITION,
                        performance=Main.PERFORMANCE, sizing=Main.SIZING, resize=Main.RESIZE)


class SegmentEditor(ttk.LabelFrame):
    '''Editable, ordered list of mission segments (MissionPlanner.SEGMENT_TYPES).'''

    COLUMNS = (('name', 'Name', 16), ('kind', 'Type', 19), ('h', 'End alt. [m]', 10),
               ('V', 'Speed [m/s]', 10), ('rate', 'Rate [m/s]', 9), ('time', 'Time [s]', 8),
               ('dist', 'Distance [km]', 11))
    NUMBERS = ('h', 'V', 'rate', 'time', 'dist')

    def __init__(self, parent, defaults, on_change=None, height=12):
        super().__init__(parent, text='Mission segments (flown top to bottom)', padding=8)
        self.defaults = defaults
        self.on_change = on_change or (lambda: None)
        self.kinds = {label: kind for kind, (label, _, _) in SEGMENT_TYPES.items()}
        cols = ('n',) + tuple(c for c, _, _ in self.COLUMNS)
        self.tree = ttk.Treeview(self, columns=cols, show='headings', height=height,
                                 selectmode='browse')
        font = tkfont.nametofont('TkDefaultFont')
        self.tree.heading('n', text='#')
        self.tree.column('n', width=font.measure('000'), anchor='e')
        for col, head, chars in self.COLUMNS:
            self.tree.heading(col, text=head)
            self.tree.column(col, width=font.measure('0' * chars),
                             anchor='w' if col in ('name', 'kind') else 'e')
        self.tree.grid(row=0, column=0, columnspan=len(self.COLUMNS), sticky='nsew')
        bar = ttk.Scrollbar(self, orient='vertical', command=self.tree.yview)
        self.tree.configure(yscrollcommand=bar.set)
        bar.grid(row=0, column=len(self.COLUMNS), sticky='ns')
        self.tree.bind('<<TreeviewSelect>>', self._on_select)

        self.vars = {}
        for i, (col, head, chars) in enumerate(self.COLUMNS):
            HELP.labelled(self, head, HELP.SEGMENT_HELP[col]).grid(row=1, column=i, sticky='w', pady=(8, 0))
            var = tk.StringVar()
            if col == 'kind':
                widget = ttk.Combobox(self, textvariable=var, values=list(self.kinds),
                                      state='readonly', width=chars)
                var.set(next(iter(self.kinds)))
            else:
                widget = ttk.Entry(self, textvariable=var, width=chars)
            widget.grid(row=2, column=i, sticky='ew', padx=1)
            self.vars[col] = var

        buttons = ttk.Frame(self)
        buttons.grid(row=3, column=0, columnspan=len(self.COLUMNS), sticky='w', pady=(6, 0))
        for text, command in (('Add at end', self.add), ('Insert above selected', self.insert),
                              ('Update selected', self.update_selected),
                              ('Remove selected', self.remove), ('▲', lambda: self.move(-1)),
                              ('▼', lambda: self.move(1)), ('Default mission', self.reset)):
            ttk.Button(buttons, text=text, command=command,
                       width=3 if len(text) == 1 else None).pack(side='left', padx=(0, 4))
        needs = []
        for kind, (label, need, opt) in SEGMENT_TYPES.items():
            text = ', '.join(FIELD_LABELS[k] for k in need)
            if opt:
                text += (' + ' if text else '') + '[%s]' % ' / '.join(FIELD_LABELS[k] for k in opt)
            needs.append('%s: %s' % (label, text))
        ttk.Label(self, foreground='gray', justify='left', wraplength=900,
                  text='Leave unused cells blank. Fields used:  ' + '   ·   '.join(needs) +
                       '.  Cruise / loiter without a speed fly at the best range / endurance '
                       'speed; a transition to 0 m/s is the back-transition. Without a main '
                       'wing the forward segments are flown on the lift rotors.').grid(
            row=4, column=0, columnspan=len(self.COLUMNS), sticky='w', pady=(6, 0))
        self.reset()

    def _show(self, seg, n):
        label = SEGMENT_TYPES.get(seg['kind'], (seg['kind'],))[0]
        return (n, seg.get('name') or '', label) + tuple(
            '' if seg.get(k) is None else fmt(float(seg[k])) for k in self.NUMBERS)

    def _renumber(self):
        for n, item in enumerate(self.tree.get_children(), 1):
            self.tree.set(item, 'n', n)

    def rows(self, segments):
        '''The table rows of a list of segments (raises KeyError / ValueError for a segment that cannot be shown).'''
        return [self._show(seg, n) for n, seg in enumerate(segments, 1)]

    def load(self, segments):
        rows = self.rows(segments)                # before the table is cleared
        self.tree.delete(*self.tree.get_children())
        for values in rows:
            self.tree.insert('', 'end', values=values)
        self.on_change()

    def reset(self):
        self.load(self.defaults)

    def _on_select(self, _event=None):
        sel = self.tree.selection()
        if sel:
            values = self.tree.item(sel[0], 'values')
            for (col, _, _), val in zip(self.COLUMNS, values[1:]):
                self.vars[col].set(val)

    def _parse(self, values, where):
        seg = dict(name=str(values['name']).strip(), kind=self.kinds.get(values['kind'], values['kind']))
        for k in self.NUMBERS:
            text = str(values[k]).strip()
            try:
                seg[k] = None if text == '' else float(text)
            except ValueError:
                raise ValueError('%s: %s "%s" is not a number' % (where, FIELD_LABELS[k], text))
        return seg

    def _entry_segment(self):
        return self._parse({c: self.vars[c].get() for c, _, _ in self.COLUMNS}, 'Mission segment')

    def _edit(self, action):
        try:
            seg = self._entry_segment()
        except ValueError as err:
            messagebox.showerror('Mission segments', str(err))
            return
        action(self._show(seg, 0))
        self._renumber()
        self.on_change()

    def add(self):
        self._edit(lambda values: self.tree.insert('', 'end', values=values))

    def insert(self):
        sel = self.tree.selection()
        index = self.tree.index(sel[0]) if sel else 'end'
        self._edit(lambda values: self.tree.insert('', index, values=values))

    def update_selected(self):
        sel = self.tree.selection()
        if not sel:
            messagebox.showinfo('Mission segments', 'Select a segment in the list first')
            return
        self._edit(lambda values: self.tree.item(sel[0], values=values))

    def remove(self):
        for item in self.tree.selection():
            self.tree.delete(item)
        self._renumber()
        self.on_change()

    def move(self, step):
        sel = self.tree.selection()
        if sel:
            index = self.tree.index(sel[0]) + step
            if 0 <= index < len(self.tree.get_children()):
                self.tree.move(sel[0], '', index)
                self._renumber()
                self.on_change()

    def segments(self):
        out = []
        for n, item in enumerate(self.tree.get_children(), 1):
            values = dict(zip(('n',) + tuple(c for c, _, _ in self.COLUMNS),
                              self.tree.item(item, 'values')))
            out.append(self._parse(values, 'Mission segment %d' % n))
        return out


# ------------------------------------------------------------------------------
# Materials and airfoils of the design
# ------------------------------------------------------------------------------
def list_table(parent, columns, height=8):
    '''
    A list with headings and a vertical scrollbar: columns = ((key, heading,
    width in characters, anchor), ...); the first column takes the spare
    width. Returns (frame to place, Treeview).
    '''
    frame = ttk.Frame(parent)
    frame.columnconfigure(0, weight=1)
    frame.rowconfigure(0, weight=1)
    tree = ttk.Treeview(frame, columns=[c[0] for c in columns], show='headings', height=height,
                        selectmode='browse')
    font = tkfont.nametofont('TkDefaultFont')
    for i, (key, head, chars, anchor) in enumerate(columns):
        tree.heading(key, text=head)
        tree.column(key, width=font.measure('0' * chars), anchor=anchor, stretch=(i == 0))
    bar = ttk.Scrollbar(frame, orient='vertical', command=tree.yview)
    tree.configure(yscrollcommand=bar.set)
    tree.grid(row=0, column=0, sticky='nsew')
    bar.grid(row=0, column=1, sticky='ns')
    return frame, tree


def fill(tree, rows, keep=None):
    '''Replace the rows of a list_table: rows = [(name, values)]; the row called keep stays selected.'''
    tree.delete(*tree.get_children())
    for name, values in rows:
        tree.insert('', 'end', iid=name, values=values)
    if keep is not None and tree.exists(keep):
        tree.selection_set(keep)
        tree.see(keep)


def picked(tree):
    '''Name of the selected row of a list_table (None when nothing is selected).'''
    sel = tree.selection()
    return sel[0] if sel else None


def scaled(value, factor):
    '''a property for a table cell: value / factor, or blank when it is not given'''
    return '' if value is None else '%g' % (value / factor)


class MaterialsPanel(ttk.Frame):
    '''
    Materials sub-tab. Left: the library (the built-in materials and the
    personal ones saved from here). Right: the materials of this design; the
    parts of the components are made of these (drop-downs in Components).
    Removing or renaming a material of the design keeps the parts that use
    it consistent.
    '''

    LIB = (('name', 'Material', 17, 'w'), ('kind', 'Kind', 10, 'w'), ('rho', 'ρ [kg/m³]', 9, 'e'),
           ('E', 'E [GPa]', 7, 'e'), ('sigma', 'Strength [MPa]', 14, 'e'), ('source', 'From', 8, 'w'))
    MINE = (('name', 'Material', 19, 'w'), ('rho', 'ρ [kg/m³]', 9, 'e'), ('E', 'E [GPa]', 7, 'e'),
            ('sigma', 'Strength [MPa]', 14, 'e'), ('used', 'Parts', 6, 'e'))
    ENTRIES = (('name', 'Name', 20), ('rho', 'Density [kg/m³]', 12), ('E', 'E [GPa]', 8),
               ('sigma', 'Strength [MPa]', 12), ('note', 'Note', 22))

    def __init__(self, parent, owner):
        super().__init__(parent, padding=8)
        self.owner = owner
        self.columnconfigure(0, weight=1, uniform='half')
        self.columnconfigure(1, weight=1, uniform='half')
        self.rowconfigure(1, weight=1)
        ttk.Label(self, foreground='gray', justify='left', wraplength=1000,
                  text='Put the materials this design is made of into the list on the right, then '
                       'give them to the parts in Components (structure, fuselage, bodies, frame). '
                       'The library values are typical handbook numbers: replace them with the '
                       'data of your supplier.').grid(row=0, column=0, columnspan=2, sticky='w',
                                                      pady=(0, 6))

        lib = ttk.LabelFrame(self, text='Library', padding=8)
        lib.grid(row=1, column=0, sticky='nsew', padx=(0, 6))
        lib.columnconfigure(0, weight=1)
        lib.rowconfigure(0, weight=1)
        frame, self.lib_tree = list_table(lib, self.LIB, height=8)
        frame.grid(row=0, column=0, sticky='nsew')
        self.lib_tree.bind('<<TreeviewSelect>>', lambda e: self._lib_selected())
        self.lib_tree.bind('<Double-1>', lambda e: self.add_from_library())
        self.lib_note = tk.StringVar()
        ttk.Label(lib, textvariable=self.lib_note, foreground='gray', justify='left',
                  wraplength=520).grid(row=1, column=0, sticky='w', pady=(4, 0))
        buttons = ttk.Frame(lib)
        buttons.grid(row=2, column=0, sticky='w', pady=(6, 0))
        ttk.Button(buttons, text='Add to this design  →', command=self.add_from_library).pack(side='left')
        ttk.Button(buttons, text='Delete from my library',
                   command=self.delete_from_library).pack(side='left', padx=6)

        mine = ttk.LabelFrame(self, text='Materials of this design', padding=8)
        mine.grid(row=1, column=1, sticky='nsew')
        mine.columnconfigure(0, weight=1)
        mine.rowconfigure(0, weight=1)
        frame, self.tree = list_table(mine, self.MINE, height=5)
        frame.grid(row=0, column=0, sticky='nsew')
        self.tree.bind('<<TreeviewSelect>>', lambda e: self._selected())
        row = ttk.Frame(mine)
        row.grid(row=1, column=0, sticky='ew', pady=(8, 0))
        self.vars = {}
        for i, (key, label, chars) in enumerate(self.ENTRIES):
            HELP.labelled(row, label, HELP.MATERIAL_HELP[key]).grid(row=0, column=i, sticky='w')
            var = tk.StringVar()
            ttk.Entry(row, textvariable=var, width=chars).grid(row=1, column=i, sticky='ew', padx=(0, 3))
            self.vars[key] = var
        row.columnconfigure(len(self.ENTRIES) - 1, weight=1)
        buttons = ttk.Frame(mine)
        buttons.grid(row=2, column=0, sticky='w', pady=(6, 0))
        for text, command in (('Add as new', self.add_new), ('Update selected', self.update_selected),
                              ('Remove', self.remove), ('Save to my library', self.save_to_library)):
            ttk.Button(buttons, text=text, command=command).pack(side='left', padx=(0, 4))
        self.used = tk.StringVar()
        ttk.Label(mine, textvariable=self.used, foreground='gray', justify='left',
                  wraplength=520).grid(row=3, column=0, sticky='w', pady=(6, 0))
        self.refresh()

    # --- lists ---------------------------------------------------------------
    def materials(self):
        return self.owner.aircraft['materials']

    def refresh(self, keep=None):
        '''Fill both lists again (after the design or the library changed); keep: the row to select.'''
        fill(self.lib_tree, [(name, (name, MAT.KINDS.get(m['kind'], m['kind']), '%g' % m['rho'],
                                     scaled(m['E'], 1e9), scaled(m['sigma'], 1e6), m['source']))
                             for name, m in MAT.library().items()], picked(self.lib_tree))
        use = Main.material_use(self.owner.aircraft)
        fill(self.tree, [(name, (name, '%g' % m['rho'], scaled(m['E'], 1e9), scaled(m['sigma'], 1e6),
                                 len(use.get(name, [])) or ''))
                         for name, m in self.materials().items()],
             keep if keep is not None else picked(self.tree))
        self._selected()

    def _lib_selected(self):
        name = picked(self.lib_tree)
        m = MAT.library().get(name) if name else None
        self.lib_note.set('%s: %s' % (name, m['note']) if m and m['note'] else '')

    def _selected(self):
        '''Copy the selected material of the design into the boxes and list where it is used.'''
        name = picked(self.tree)
        if name is None or name not in self.materials():
            self.used.set('Select a material to edit it; "Add as new" adds what is typed in the boxes.')
            return
        m = self.materials()[name]
        for key, value in (('name', name), ('rho', '%g' % m['rho']), ('E', scaled(m['E'], 1e9)),
                           ('sigma', scaled(m['sigma'], 1e6)), ('note', m['note'])):
            self.vars[key].set(value)
        use = Main.material_use(self.owner.aircraft).get(name, [])
        self.used.set('Used by: ' + ', '.join(use) if use else 'Not used by any part yet.')

    def select(self, name):
        self.tree.selection_set(name)
        self._selected()

    def _typed(self, kind='other'):
        '''(name, material of that kind) from the boxes; raises ValueError when they cannot be read'''
        name = self.vars['name'].get().strip()
        if not name:
            raise ValueError('The material needs a name')
        numbers = {}
        for key, label, factor in (('rho', 'density', 1.0), ('E', 'modulus', 1e9), ('sigma', 'strength', 1e6)):
            text = self.vars[key].get().strip()
            try:
                numbers[key] = None if text == '' else float(text) * factor
            except ValueError:
                raise ValueError('Material "%s": the %s "%s" is not a number' % (name, label, text))
        if numbers['rho'] is None:
            raise ValueError('Material "%s" needs a density' % name)
        return name, MAT.Material(numbers['rho'], numbers['E'], numbers['sigma'], kind,
                                  self.vars['note'].get().strip())

    def _changed(self, keep=None):
        self.refresh(keep)
        self.owner.libraries_changed(source=self)

    # --- actions -------------------------------------------------------------
    def add_from_library(self):
        name = picked(self.lib_tree)
        if name is None:
            messagebox.showinfo('Materials', 'Select a material in the library first')
            return
        if name in self.materials():
            messagebox.showinfo('Materials', '"%s" is already in this design' % name)
            return
        m = MAT.library()[name]
        self.materials()[name] = MAT.Material(m['rho'], m['E'], m['sigma'], m['kind'], m['note'])
        self._changed(name)

    def add_new(self):
        try:
            name, m = self._typed()
            if name in self.materials():
                raise ValueError('"%s" is already in this design (use Update selected to change it)' % name)
        except ValueError as err:
            messagebox.showerror('Materials', str(err))
            return
        self.materials()[name] = m
        self._changed(name)

    def update_selected(self):
        old = picked(self.tree)
        if old is None:
            messagebox.showinfo('Materials', 'Select a material of this design first')
            return
        try:
            name, m = self._typed(self.materials()[old].get('kind', 'other'))
            if name != old and name in self.materials():
                raise ValueError('The name "%s" is already used' % name)
        except ValueError as err:
            messagebox.showerror('Materials', str(err))
            return
        ac = self.owner.aircraft
        ac['materials'] = {name if key == old else key: (m if key == old else value)
                           for key, value in ac['materials'].items()}
        if name != old:                           # the parts made of it follow the new name
            for _, kind, block in Main.material_blocks(ac):
                for mat_key, _ in Main.MATERIAL_PARTS[kind].values():
                    if block.get(mat_key) == old:
                        block[mat_key] = name
        self._changed(name)

    def remove(self):
        name = picked(self.tree)
        if name is None:
            messagebox.showinfo('Materials', 'Select a material of this design first')
            return
        ac = self.owner.aircraft
        use = Main.material_use(ac).get(name, [])
        if use and not messagebox.askyesno(
                'Remove material', '"%s" is used by %d part%s:\n%s\n\nThey keep its density as their '
                'own number. Remove it?' % (name, len(use), '' if len(use) == 1 else 's', ', '.join(use))):
            return
        m = ac['materials'][name]
        for _, kind, block in Main.material_blocks(ac):
            for rho_key, (mat_key, _) in Main.MATERIAL_PARTS[kind].items():
                if block.get(mat_key) == name:
                    block[mat_key] = None
                    block[rho_key] = m['rho']
                    if rho_key == 'rho_arm':
                        block['E_arm'] = m['E'] or block['E_arm']
                        block['sigma_arm'] = m['sigma'] or block['sigma_arm']
        del ac['materials'][name]
        self._changed()

    def save_to_library(self):
        name = picked(self.tree)
        if name is None:
            messagebox.showinfo('Materials', 'Select a material of this design first')
            return
        try:
            MAT.save_user(name, self.materials()[name])
        except (OSError, ValueError) as err:
            messagebox.showerror('Materials', str(err))
            return
        self.refresh()
        self.owner.note('Saved "%s" to %s' % (name, MAT.USER_FILE))

    def delete_from_library(self):
        name = picked(self.lib_tree)
        if name is None or MAT.library()[name]['source'] != 'personal':
            messagebox.showinfo('Materials', 'Select one of your own materials in the library '
                                             '(From: personal). The built-in ones cannot be deleted.')
            return
        if messagebox.askyesno('Delete', 'Delete "%s" from your library?\n(Designs that use it keep '
                                         'their own copy.)' % name):
            try:
                MAT.delete_user(name)
            except (OSError, ValueError) as err:
                messagebox.showerror('Materials', str(err))
            self.refresh()


class AirfoilsPanel(ttk.Frame):
    '''
    Airfoils sub-tab. Left: the library (built-in simple airfoils and the
    personal ones saved from here). Right: the airfoils of this design and
    the details of the selected one -- the parameters of a simple airfoil,
    or the polars of a tabulated one (loaded from XFOIL / XFLR5 / CSV files,
    one per Reynolds number, or made with NeuralFoil from the shape of the
    section, GUI_NeuralFoil.py). Surfaces and rotor groups pick from this list
    (drop-down in Components). The selected airfoil is plotted in the
    preview panel while this tab is open.
    '''

    LIB = (('name', 'Airfoil', 18, 'w'), ('kind', 'Kind', 11, 'w'), ('what', 'Data', 34, 'w'),
           ('source', 'From', 8, 'w'))
    MINE = (('name', 'Airfoil', 15, 'w'), ('kind', 'Kind', 11, 'w'), ('what', 'Data', 42, 'w'),
            ('used', 'Used by', 14, 'w'))
    POLARS = (('Re', 'Reynolds number', 14, 'e'), ('n', 'Points', 7, 'e'), ('alpha', 'α range [deg]', 13, 'e'),
              ('cl', 'Cl_max', 7, 'e'), ('stall', 'Stall', 14, 'w'))

    def __init__(self, parent, owner):
        super().__init__(parent, padding=8)
        self.owner = owner
        self.columnconfigure(0, weight=2, uniform='half')
        self.columnconfigure(1, weight=3, uniform='half')
        self.rowconfigure(1, weight=1)
        ttk.Label(self, foreground='gray', justify='left', wraplength=1000,
                  text='Put the airfoils this design uses into the list on the right, then pick them '
                       'for the surfaces and rotor groups in Components. "Load polar files..." reads '
                       'XFOIL / XFLR5 / CSV polars, one file per Reynolds number; make them for the '
                       'Reynolds numbers shown in the Aerodynamics and Rotors results. "Generate with '
                       'NeuralFoil..." makes the polars from the shape of the section.').grid(
            row=0, column=0, columnspan=2, sticky='w', pady=(0, 6))

        lib = ttk.LabelFrame(self, text='Library', padding=8)
        lib.grid(row=1, column=0, sticky='nsew', padx=(0, 6))
        lib.columnconfigure(0, weight=1)
        lib.rowconfigure(0, weight=1)
        frame, self.lib_tree = list_table(lib, self.LIB[:2] + self.LIB[3:], height=8)
        frame.grid(row=0, column=0, sticky='nsew')
        self.lib_tree.bind('<<TreeviewSelect>>', lambda e: self._lib_selected())
        self.lib_tree.bind('<Double-1>', lambda e: self.add_from_library())
        self.lib_note = tk.StringVar()
        ttk.Label(lib, textvariable=self.lib_note, foreground='gray', justify='left',
                  wraplength=400).grid(row=1, column=0, sticky='w', pady=(4, 0))
        buttons = ttk.Frame(lib)
        buttons.grid(row=2, column=0, sticky='w', pady=(6, 0))
        ttk.Button(buttons, text='Add to this design  →', command=self.add_from_library).pack(side='left')
        ttk.Button(buttons, text='Delete from my library',
                   command=self.delete_from_library).pack(side='left', padx=6)

        mine = ttk.LabelFrame(self, text='Airfoils of this design', padding=8)
        mine.grid(row=1, column=1, sticky='nsew')
        mine.columnconfigure(0, weight=1)
        mine.rowconfigure(0, weight=1)
        frame, self.tree = list_table(mine, self.MINE, height=4)
        frame.grid(row=0, column=0, sticky='nsew')
        self.tree.bind('<<TreeviewSelect>>', lambda e: self._selected())
        buttons = ttk.Frame(mine)
        buttons.grid(row=1, column=0, sticky='w', pady=(6, 0))
        for i, (text, command) in enumerate((
                ('New simple...', self._new_clicked), ('Load polar files...', self._load_clicked),
                ('Generate with NeuralFoil...', self._neural_clicked),
                ('Rename...', self._rename_clicked), ('Remove', self.remove),
                ('Save to my library', self.save_to_library))):
            ttk.Button(buttons, text=text, command=command).grid(row=i // 3, column=i % 3, sticky='ew',
                                                                 padx=(0, 4), pady=(0, 4))
        self.details = ttk.Frame(mine)
        self.details.grid(row=2, column=0, sticky='ew', pady=(8, 0))
        self.details.columnconfigure(0, weight=1)
        self.group, self.polar_tree = None, None
        self.refresh()

    # --- lists ---------------------------------------------------------------
    def airfoils(self):
        return self.owner.aircraft['airfoils']

    def refresh(self, keep=None):
        '''Fill both lists again (after the design or the library changed).'''
        fill(self.lib_tree, [(name, (name, AFL.KINDS[d['kind']], d['source']))
                             for name, d in AFL.library().items()], picked(self.lib_tree))
        use = Main.airfoil_use(self.owner.aircraft)
        rows = []
        for name, d in self.airfoils().items():
            try:
                what = AFL.summary(d)
            except (ValueError, KeyError, TypeError, IndexError):
                what = '(cannot be read)'
            rows.append((name, (name, AFL.KINDS.get(d.get('kind', 'simple'), '?'), what,
                                ', '.join(use.get(name, [])))))
        fill(self.tree, rows, keep if keep is not None else picked(self.tree))
        self._selected()

    def _lib_selected(self):
        name = picked(self.lib_tree)
        d = AFL.library().get(name) if name else None
        self.lib_note.set('%s: %s%s' % (name, AFL.summary(d), '\n' + d['note'] if d.get('note') else '')
                          if d else '')

    def selected(self):
        '''Name of the selected airfoil of the design (None when there is none).'''
        name = picked(self.tree)
        return name if name in self.airfoils() else None

    def select(self, name):
        self.tree.selection_set(name)
        self._selected()

    def _selected(self):
        '''Show the details of the selected airfoil of the design, and plot it.'''
        for child in self.details.winfo_children():
            child.destroy()
        self.group, self.polar_tree = None, None
        name = self.selected()
        if name is None:
            ttk.Label(self.details, foreground='gray', justify='left',
                      text='Select an airfoil to see and edit it.').grid(row=0, column=0, sticky='w')
        else:
            d = self.airfoils()[name]
            if d.get('kind', 'simple') == 'table':
                self._table_details(name, d)
            else:
                self.group = BoundGroup(self.details, 'Parameters of %s' % name, SIMPLE_AIRFOIL_FIELDS,
                                        d, lambda g: self._edited(), columns=2, width=11,
                                        label='airfoil %s' % name)
                self.group.grid(row=0, column=0, sticky='ew')
        self.owner.show_airfoil(name)

    def _table_details(self, name, d):
        box = ttk.LabelFrame(self.details, text='Polars of %s' % name, padding=8)
        box.grid(row=0, column=0, sticky='ew')
        box.columnconfigure(0, weight=1)
        frame, self.polar_tree = list_table(box, self.POLARS, height=3)
        frame.grid(row=0, column=0, sticky='ew')
        rows = []
        try:
            built = AFL.build(d, name)
            for i, p in enumerate(built['polars']):
                rows.append((str(i), ('%.4g' % p['Re'], p['alpha'].size,
                                      '%g to %g' % tuple(np_round(p['alpha'][[0, -1]])),
                                      '%.3f' % p['fit']['Cl_max'],
                                      'in the data' if p['fit']['stalled'] else 'not reached')))
        except (ValueError, KeyError, TypeError) as err:
            ttk.Label(box, text=str(err), foreground='crimson', justify='left', wraplength=560).grid(
                row=3, column=0, sticky='w')
        fill(self.polar_tree, rows)
        buttons = ttk.Frame(box)
        buttons.grid(row=1, column=0, sticky='w', pady=(6, 0))
        ttk.Button(buttons, text='Add polar files...', command=lambda: self._load_clicked(name)).pack(side='left')
        ttk.Button(buttons, text='Remove polar', command=self.remove_polar).pack(side='left', padx=6)
        if d.get('neuralfoil'):
            ttk.Button(buttons, text='NeuralFoil settings...',
                       command=lambda: self._neural_clicked(name)).pack(side='left')
        self.group = BoundGroup(self.details, 'Section of %s' % name, TABLE_AIRFOIL_FIELDS, d,
                                lambda g: self._edited(), columns=2, width=11, label='airfoil %s' % name)
        self.group.grid(row=1, column=0, sticky='ew', pady=(6, 0))

    def _edited(self):
        '''A parameter of the selected airfoil was typed.'''
        name = self.selected()
        if name is not None:
            try:
                self.tree.set(name, 'what', AFL.summary(self.airfoils()[name]))
            except (ValueError, KeyError, TypeError):
                pass
        self.owner.libraries_changed(error=self.group.error if self.group is not None else None,
                                     source=self)
        self.owner.show_airfoil(name)

    def _unique(self, base):
        name, n = base or 'airfoil', 1
        while name in self.airfoils():
            n += 1
            name = '%s %d' % (base, n)
        return name

    def _changed(self, keep=None):
        self.refresh(keep)
        self.owner.libraries_changed(source=self)

    # --- actions -------------------------------------------------------------
    def add_from_library(self):
        name = picked(self.lib_tree)
        if name is None:
            messagebox.showinfo('Airfoils', 'Select an airfoil in the library first')
            return
        if name in self.airfoils():
            messagebox.showinfo('Airfoils', '"%s" is already in this design' % name)
            return
        d = AFL.library()[name]
        self.airfoils()[name] = AFL.normalise({k: v for k, v in d.items() if k != 'source'})
        self._changed(name)

    def add(self, name, definition):
        '''Add an airfoil definition to the design under a free name; returns the name used.'''
        name = self._unique(name.strip() or 'airfoil')
        self.airfoils()[name] = AFL.normalise(definition)
        self._changed(name)
        return name

    def _new_clicked(self):
        name = simpledialog.askstring('New airfoil', 'Name of the new airfoil (simple parameters):',
                                      initialvalue=self._unique('airfoil'), parent=self)
        if name and name.strip():
            if name.strip() in self.airfoils():
                messagebox.showerror('Airfoils', 'The name "%s" is already used' % name.strip())
                return
            self.add(name, AFL.Simple())

    def read_files(self, paths, ask=None):
        '''
        Polars of the files [dict(Re, alpha, Cl, Cd, Cm, name)]; a file that
        does not state its Reynolds number is asked for with ask(path) (None
        = cancel, the default asks in a dialog). Returns None when cancelled;
        raises ValueError for a file that cannot be read.
        '''
        if ask is None:
            def ask(path):
                return simpledialog.askfloat(
                    'Reynolds number', '%s\ndoes not state its Reynolds number.\n\nReynolds number '
                    'of this polar:' % os.path.basename(path), minvalue=1.0, parent=self)
        polars = []
        for path in paths:
            try:
                polars += AE.LoadPolar(path)
            except ValueError as err:
                if 'Reynolds number' not in str(err):
                    raise
                re_ = ask(path)
                if re_ is None:
                    return None
                polars += AE.LoadPolar(path, re_)
            except OSError as err:
                raise ValueError(str(err))
        return polars

    def load_files(self, paths, into=None, name=None, ask=None):
        '''
        Make a tabulated airfoil from polar files, or with into = the name of
        a tabulated airfoil of the design, add the polars to it. Returns the
        name of the airfoil (None when cancelled); raises ValueError when the
        files cannot be used.
        '''
        polars = self.read_files(paths, ask)
        if polars is None:
            return None
        source = 'from ' + ', '.join(os.path.basename(p) for p in paths)
        if into is None:
            found = next((p['name'] for p in polars if p.get('name')), '')
            base = name or found or os.path.splitext(os.path.basename(paths[0]))[0]
            return self.add(base, AFL.Table(polars, note=source))
        old = self.airfoils()[into]
        note = (old.get('note', '') + '; ' + source).strip('; ')
        self.airfoils()[into] = AFL.Table(list(old['polars']) + polars, old['tc'], old['x_tc'], note)
        self._changed(into)
        return into

    def _load_clicked(self, into=None):
        paths = filedialog.askopenfilenames(title='Polar files (one per Reynolds number)',
                                            filetypes=POLAR_FILES, parent=self)
        if not paths:
            return
        try:
            self.load_files(list(paths), into)
        except ValueError as err:
            messagebox.showerror('Polar files', str(err))

    def neural_dialog(self, again=None):
        '''
        The dialog that makes polars with NeuralFoil; again = the name of an airfoil it made
        before, to start from what that one was made from.
        '''
        from GUI_NeuralFoil import NeuralFoilDialog       # (it imports this file)
        if again is not None:
            d = self.airfoils()[again]
            return NeuralFoilDialog(self, again, [p['Re'] for p in d['polars']], d['neuralfoil'], fixed_name=True)
        try:
            flight = self.owner.flight.values()
            reynolds = Main.airfoil_reynolds(self.owner.aircraft, flight)
        except (ValueError, KeyError, TypeError, ZeroDivisionError):
            reynolds = {}                         # an input is half typed: nothing is suggested
        return NeuralFoilDialog(self, 'NACA 2412', reynolds)

    def use_neural(self, result, again=None):
        '''Put the result of the dialog into the design; returns the name of the airfoil.'''
        if again is None:
            return self.add(result['name'], result['definition'])
        self.airfoils()[again] = result['definition']
        self._changed(again)
        return again

    def _neural_clicked(self, again=None):
        dialog = self.neural_dialog(again)
        self.wait_window(dialog)
        if dialog.result is None:
            return
        name = self.use_neural(dialog.result, again)
        if dialog.result['notes']:
            messagebox.showinfo('NeuralFoil', '%s:\n\n%s' % (name, '\n'.join(dialog.result['notes'])), parent=self)

    def remove_polar(self):
        name = self.selected()
        index = picked(self.polar_tree) if self.polar_tree is not None else None
        if name is None or index is None:
            messagebox.showinfo('Airfoils', 'Select a polar in the list first')
            return
        d = self.airfoils()[name]
        polars = sorted(d['polars'], key=lambda p: p['Re'])
        if len(polars) < 2:
            messagebox.showinfo('Airfoils', 'An airfoil needs at least one polar; remove the airfoil instead')
            return
        del polars[int(index)]
        self.airfoils()[name] = AFL.Table(polars, d['tc'], d['x_tc'], d.get('note', ''), d.get('neuralfoil'))
        self._changed(name)

    def rename(self, new):
        '''Rename the selected airfoil; the components that use it follow.'''
        old = self.selected()
        new = new.strip()
        if old is None or new == old:
            return
        if not new or new in self.airfoils():
            raise ValueError('The name "%s" is empty or already used' % new)
        ac = self.owner.aircraft
        ac['airfoils'] = {new if key == old else key: value for key, value in ac['airfoils'].items()}
        for group in ('surfaces', 'rotors'):
            for comp in ac[group].values():
                if comp.get('airfoil_name') == old:
                    comp['airfoil_name'] = new
        self._changed(new)

    def _rename_clicked(self):
        old = self.selected()
        if old is None:
            messagebox.showinfo('Airfoils', 'Select an airfoil of this design first')
            return
        new = simpledialog.askstring('Rename', 'New name for "%s":' % old, initialvalue=old, parent=self)
        if new is not None:
            try:
                self.rename(new)
            except ValueError as err:
                messagebox.showerror('Rename', str(err))

    def remove(self):
        name = self.selected()
        if name is None:
            messagebox.showinfo('Airfoils', 'Select an airfoil of this design first')
            return
        ac = self.owner.aircraft
        use = Main.airfoil_use(ac).get(name, [])
        if use and not messagebox.askyesno(
                'Remove airfoil', '"%s" is used by: %s.\n\nThey go back to their own parameters, set '
                'to match it as well as simple parameters can. Remove it?' % (name, ', '.join(use))):
            return
        d = ac['airfoils'][name]
        for group in ('surfaces', 'rotors'):
            for comp in ac[group].values():
                if comp.get('airfoil_name') == name:
                    comp['airfoil'].update(own_airfoil_values(d, comp['airfoil']))
                    comp['airfoil_name'] = None
        del ac['airfoils'][name]
        self._changed()

    def save_to_library(self):
        name = self.selected()
        if name is None:
            messagebox.showinfo('Airfoils', 'Select an airfoil of this design first')
            return
        try:
            AFL.save_user(name, self.airfoils()[name])
        except (OSError, ValueError, KeyError, TypeError) as err:
            messagebox.showerror('Airfoils', str(err))
            return
        self.refresh()
        self.owner.note('Saved "%s" to %s' % (name, AFL.USER_DIR))

    def delete_from_library(self):
        name = picked(self.lib_tree)
        if name is None or AFL.library()[name]['source'] != 'personal':
            messagebox.showinfo('Airfoils', 'Select one of your own airfoils in the library '
                                            '(From: personal). The built-in ones cannot be deleted.')
            return
        if messagebox.askyesno('Delete', 'Delete "%s" from your library?\n(Designs that use it keep '
                                         'their own copy.)' % name):
            try:
                AFL.delete_user(name)
            except (OSError, ValueError) as err:
                messagebox.showerror('Airfoils', str(err))
            self.refresh()


def np_round(values):
    '''two angles [rad] as degrees rounded for display'''
    return tuple(round(float(v) * 57.29577951308232, 2) for v in values)


# ------------------------------------------------------------------------------
# Adding a component
# ------------------------------------------------------------------------------
class AddDialog(tk.Toplevel):
    '''
    Setup dialog for a new component: name, role, Symmetric (ticked), and
    whether it is placed in the aircraft frame or relative to a parent.
    After it closes, result is None (cancelled) or dict(name, role,
    symmetric, parent).
    '''

    def __init__(self, parent, group, taken, parents):
        super().__init__(parent)
        self.title('Add: %s' % Main.COMPONENT_TYPES[group].lower())
        self.transient(parent.winfo_toplevel())
        self.resizable(False, False)
        self.result = None
        self.group, self.taken, self.parents = group, set(taken), parents
        roles = {'surfaces': Main.SURFACE_ROLES, 'rotors': Main.ROTOR_ROLES, 'fans': Main.FAN_ROLES}.get(group)
        self.roles = roles
        body = ttk.Frame(self, padding=14)
        body.pack(fill='both', expand=True)

        self.role = tk.StringVar(value=next(iter(roles.values())) if roles else '')
        self.name = tk.StringVar(value=self._suggest())
        self._suggested = self.name.get()
        ttk.Label(body, text='Name').grid(row=0, column=0, sticky='w', pady=3)
        entry = ttk.Entry(body, textvariable=self.name, width=26)
        entry.grid(row=0, column=1, sticky='ew', pady=3)
        FieldGroup._info(HELP.info(body, 'Name'), 0, 2)
        if roles:
            ttk.Label(body, text='Role').grid(row=1, column=0, sticky='w', pady=3)
            box = ttk.Combobox(body, textvariable=self.role, values=list(roles.values()),
                               state='readonly', width=24)
            box.grid(row=1, column=1, sticky='ew', pady=3)
            box.bind('<<ComboboxSelected>>', self._role_changed)
            FieldGroup._info(HELP.info(body, 'Role', HELP.ROLE_HELP[group]), 1, 2)
        self.symmetric = tk.BooleanVar(value=True)
        symmetric = 'Symmetric (mirror image about the centre plane)'
        ttk.Checkbutton(body, text=symmetric,
                        variable=self.symmetric).grid(row=2, column=0, columnspan=2, sticky='w', pady=3)
        FieldGroup._info(HELP.info(body, symmetric), 2, 2)

        ttk.Label(body, text='Position').grid(row=3, column=0, sticky='nw', pady=(8, 3))
        FieldGroup._info(HELP.info(body, 'Position'), 3, 2, pady=(8, 3))
        place = ttk.Frame(body)
        place.grid(row=3, column=1, sticky='w', pady=(8, 3))
        self.mode = tk.StringVar(value='absolute')
        ttk.Radiobutton(place, text='Absolute, in the aircraft frame', variable=self.mode,
                        value='absolute').grid(row=0, column=0, columnspan=2, sticky='w')
        ttk.Radiobutton(place, text='Relative to', variable=self.mode,
                        value='parent').grid(row=1, column=0, sticky='w')
        self.parent_label = tk.StringVar(value=next(iter(parents.values())) if parents else '')
        self.parent_box = ttk.Combobox(place, textvariable=self.parent_label, values=list(parents.values()),
                                       state='readonly', width=20)
        self.parent_box.grid(row=1, column=1, sticky='w', padx=(6, 0))
        self.parent_box.bind('<<ComboboxSelected>>', lambda e: self.mode.set('parent'))
        ttk.Label(body, foreground='gray', justify='left', wraplength=380,
                  text='Everything here can be changed later in the component\'s parameters. '
                       'A component on a parent moves and turns with it.').grid(
            row=4, column=0, columnspan=3, sticky='w', pady=(8, 0))

        buttons = ttk.Frame(body)
        buttons.grid(row=5, column=0, columnspan=3, sticky='e', pady=(12, 0))
        ttk.Button(buttons, text='Add', command=self._ok).pack(side='left', padx=(0, 6))
        ttk.Button(buttons, text='Cancel', command=self.destroy).pack(side='left')
        self.bind('<Return>', lambda e: self._ok())
        self.bind('<Escape>', lambda e: self.destroy())
        entry.focus_set()
        entry.selection_range(0, 'end')
        self.update_idletasks()
        top = parent.winfo_toplevel()
        self.geometry('+%d+%d' % (top.winfo_rootx() + 120, top.winfo_rooty() + 140))
        self.grab_set()

    def _role_key(self):
        if not self.roles:
            return None
        return {label: key for key, label in self.roles.items()}[self.role.get()]

    def _suggest(self):
        base = (FAN_NAMES if self.group == 'fans' else NEW_NAMES)[self._role_key() or self.group]
        name, n = base, 1
        while name in self.taken:
            n += 1
            name = '%s %d' % (base, n)
        return name

    def _role_changed(self, _event=None):
        if self.name.get() == self._suggested:    # the user has not typed a name
            self._suggested = self._suggest()
            self.name.set(self._suggested)

    def _ok(self):
        name = self.name.get().strip()
        if not name:
            messagebox.showerror('Add component', 'The component needs a name', parent=self)
            return
        if name in self.taken:
            messagebox.showerror('Add component', 'The name "%s" is already used' % name, parent=self)
            return
        parent = None
        if self.mode.get() == 'parent' and self.parents:
            parent = {label: key for key, label in self.parents.items()}[self.parent_label.get()]
        self.result = dict(name=name, role=self._role_key(), symmetric=bool(self.symmetric.get()),
                           parent=parent)
        self.destroy()


# ------------------------------------------------------------------------------
# The Design Parameters panel
# ------------------------------------------------------------------------------
class SolversPanel:
    '''
    The Solvers sub-tab: which model every analysis uses (Main.SOLVERS and
    Main.model_of). Its cards edit owner.aircraft['solvers'] and the
    components' own choices (aero_model, weight_model, areal_density,
    rotor_model, inflow_model, wake_model) in place:
        Scope                 global default with per-component override /
                              global only / per component only
        Global defaults       one model per solver, the plot overlay and the
                              default areal densities
        Empty-weight fraction on / off and the fraction, with the useful load
        Per component         a table for the airframe (aerodynamics, weight,
                              areal density) and one for the rotor groups
                              (design mode, simulator inflow, wake)
        Advanced              numerical resolution
    refresh() draws the cards again from the aircraft (after a new design,
    an undo, or a change of the component list).
    '''

    GLOBAL = 'Global default'
    INTRO = ('The models the analyses use (Calculate, the mission and the CSV export). Choose the '
             'scope, the global defaults and, in the tables, a model for single components.')

    def __init__(self, flow, owner):
        self.flow, self.owner = flow, owner
        self.tab = flow.scroll
        self.groups, self.entry_errors = [], {}
        # short labels for the tables: the text before the bracket
        self.short = {s: {k: v.split(' (')[0] for k, v in c.items()} for s, c in Main.SOLVER_CHOICES.items()}
        self.refresh()

    # --- building ------------------------------------------------------------
    def refresh(self):
        '''Draw every card again from owner.aircraft.'''
        self.flow.clear()
        self.groups, self.entry_errors, self.cells = [], {}, []    # cells: (kind, widget, solver)
        sol = self.owner.aircraft['solvers']
        flow = self.flow

        card = flow.add(ttk.LabelFrame(flow, text='Scope', padding=8))
        self.scope = tk.StringVar(value=sol['scope'])
        notes = {'override': 'the global default; a component may choose its own model in the tables',
                 'global': 'the global default for every component (the tables are kept but not used)',
                 'component': 'every component its own model (the global defaults are not used)'}
        for key, label in Main.SCOPES.items():
            line = ttk.Frame(card)
            line.pack(anchor='w')
            ttk.Radiobutton(line, text=label, value=key, variable=self.scope,
                            command=self._scope_changed).pack(side='left')
            HELP.info(line, label, HELP.SCOPE_HELP[key]).pack(side='left', padx=(3, 0))
            ttk.Label(card, text='   ' + notes[key], foreground='gray').pack(anchor='w', pady=(0, 3))

        self.global_card = BoundGroup(flow, 'Global defaults', SOLVER_GLOBAL_FIELDS, sol, self._changed)
        flow.add(self.global_card)
        self.fraction_card = BoundGroup(flow, 'Empty-weight fraction', FRACTION_FIELDS, sol, self._changed)
        self.useful = tk.StringVar()
        ttk.Label(self.fraction_card, textvariable=self.useful, foreground='gray', justify='left',
                  wraplength=380).grid(row=self.fraction_card.next_row, column=0, columnspan=3,
                                       sticky='w', pady=(6, 0))
        flow.add(self.fraction_card)
        self.groups += [self.global_card, self.fraction_card]

        self._component_table('Per component: airframe', self._airframe_rows(), ('aero', 'weight'), True)
        self._component_table('Per component: rotor groups',
                              [(n, r, 'rotors', Main.ROTOR_ROLES[r['role']]) for n, r in
                               self.owner.aircraft['rotors'].items()], ('rotor', 'inflow', 'wake'), False)

        adv = BoundGroup(flow, 'Advanced: numerical resolution', RESOLUTION_FIELDS, sol['resolution'],
                         self._changed)
        ttk.Button(adv, text='Restore the defaults', command=self._default_resolution).grid(
            row=adv.next_row, column=0, sticky='w', pady=(6, 0))
        ttk.Label(adv, text='More stations and panels: more accurate, slower.', foreground='gray').grid(
            row=adv.next_row + 1, column=0, columnspan=3, sticky='w', pady=(4, 0))
        flow.add(adv)
        self.groups.append(adv)
        self._show_scope()
        self._update_useful()
        flow.reflow()
        self.tab.fit()

    def _airframe_rows(self):
        ac = self.owner.aircraft
        rows = []
        if ac['design'] != 'multicopter':
            rows.append(('fuselage', ac['fuselage'], 'fuselage', 'Fuselage'))
        rows += [(n, s, 'surfaces', Main.SURFACE_ROLES[s['role']]) for n, s in ac['surfaces'].items()]
        rows += [(n, b, 'bodies', 'Body of revolution') for n, b in ac['bodies'].items()]
        return rows

    def _component_table(self, title, rows, solvers, areal):
        card = self.flow.add(ttk.LabelFrame(self.flow, text=title, padding=8))
        heads = ['Component'] + [Main.SOLVER_LABELS[s] for s in solvers]
        heads += ['Areal density [kg/m²]'] if areal else []
        keys = [None] + list(solvers) + (['areal'] if areal else [])
        for j, (head, key) in enumerate(zip(heads, keys)):
            HELP.labelled(card, head, HELP.SOLVER_COLUMN_HELP.get(key), font=('Segoe UI', 9, 'bold')).grid(
                row=0, column=j, sticky='w', padx=(0, 6), pady=(0, 4))
        for i, (name, comp, group, kind) in enumerate(rows, 1):
            text = name if comp.get('include', True) else '%s (off)' % name
            ttk.Label(card, text=text, foreground='' if comp.get('include', True) else 'gray').grid(
                row=i, column=0, sticky='w', padx=(0, 6), pady=1)
            for j, solver in enumerate(solvers, 1):
                if solver not in Main.GROUP_SOLVERS[group]:
                    ttk.Label(card, text='—', foreground='gray').grid(row=i, column=j, sticky='w')
                    continue
                key = Main.SOLVER_KEYS[solver]
                labels = self.short[solver]
                var = tk.StringVar(value=labels[comp[key]] if comp.get(key) else self.GLOBAL)
                box = ttk.Combobox(card, textvariable=var, state='readonly',
                                   width=max(len(v) for v in labels.values()) + 1)
                box.grid(row=i, column=j, sticky='ew', padx=(0, 6), pady=1)
                box.bind('<<ComboboxSelected>>',
                         lambda e, c=comp, k=key, s=solver, v=var: self._picked(c, k, s, v))
                self.cells.append(('box', box, solver))
            if areal:
                kind_key = 'body' if group in ('fuselage', 'bodies') else 'surface'
                var = tk.StringVar(value=fmt(comp.get('areal_density')))
                entry = ttk.Entry(card, textvariable=var, width=9)
                entry.grid(row=i, column=len(solvers) + 1, sticky='w', pady=1)
                var.trace_add('write', lambda *_, c=comp, v=var, n=name: self._areal(c, v, n))
                self.cells.append(('entry', entry, kind_key))
        if not rows:
            ttk.Label(card, text='(none in this design)', foreground='gray').grid(
                row=1, column=0, columnspan=len(heads), sticky='w')
        note = ('Blank areal density = the global default. The multicopter frame always uses its build-up.'
                if areal else 'The simulator runs the group chosen in Flight & analysis, with its inflow model.')
        ttk.Label(card, text=note, foreground='gray').grid(row=len(rows) + 2, column=0,
                                                           columnspan=len(heads), sticky='w', pady=(6, 0))

    # --- edits -----------------------------------------------------------------
    def _show_scope(self):
        '''Grey out what the scope does not use; the tables offer "Global default" only in override mode.'''
        scope = self.scope.get()
        for kind, widget, solver in self.cells:
            if kind == 'box':
                labels = list(self.short[solver].values())
                widget.configure(values=labels if scope == 'component' else [self.GLOBAL] + labels,
                                 state='disabled' if scope == 'global' else 'readonly')
            else:
                widget.configure(state='disabled' if scope == 'global' else 'normal')
        for key in ('aero', 'weight', 'rotor', 'inflow', 'wake', 'areal_surface', 'areal_body'):
            self.global_card.widgets[key].configure(
                state='disabled' if scope == 'component' else ('readonly' if key in Main.SOLVER_CHOICES
                                                               else 'normal'))

    def _scope_changed(self):
        sol = self.owner.aircraft['solvers']
        sol['scope'] = self.scope.get()
        if sol['scope'] == 'component':
            # every component now needs its own choice: start from the global defaults
            ac = self.owner.aircraft
            comps = [('fuselage', ac['fuselage'])] + [(g, c) for g in ('surfaces', 'bodies', 'rotors')
                                                      for c in ac[g].values()]
            for group, comp in comps:
                for solver in Main.GROUP_SOLVERS[group]:
                    comp[Main.SOLVER_KEYS[solver]] = comp.get(Main.SOLVER_KEYS[solver]) or sol[solver]
                if 'weight' in Main.GROUP_SOLVERS[group] and comp.get('areal_density') is None:
                    comp['areal_density'] = sol['areal_body' if group in ('fuselage', 'bodies')
                                                else 'areal_surface']
        self.tab.after_idle(self.refresh)
        self._changed()

    def _picked(self, comp, key, solver, var):
        label = var.get()
        comp[key] = None if label == self.GLOBAL else {v: k for k, v in self.short[solver].items()}[label]
        self._changed()

    def _areal(self, comp, var, name):
        text = var.get().strip()
        try:
            value = None if not text else float(text)
            if value is not None and value <= 0:
                raise ValueError
        except ValueError:
            self.entry_errors[name] = 'Solvers -> %s: the areal density must be a positive number ' \
                                      '(or blank for the global default)' % name
        else:
            self.entry_errors.pop(name, None)
            comp['areal_density'] = value
        self._changed()

    def _default_resolution(self):
        self.owner.aircraft['solvers']['resolution'] = dict(Main.RESOLUTION)
        self.tab.after_idle(self.refresh)
        self._changed()

    def _update_useful(self):
        sol = self.owner.aircraft['solvers']
        useful = [(pm[0], pm[1]) for pm in self.owner.aircraft['point_masses'] if len(pm) > 3 and pm[3]]
        total = sum(m for _, m in useful)
        text = 'Useful load (Point masses tab, "Useful load" ticked): %s' % (
            '%.3f kg (%s)' % (total, ', '.join(n for n, _ in useful)) if useful else 'none ticked')
        f = sol.get('empty_fraction')
        if useful and isinstance(f, float) and 0 < f < 1:
            text += '\nTake-off mass = %.3f / (1 - %g) = %.3f kg. Rotors and the other point masses stay as ' \
                    'entered; the structure gets the rest.' % (total, f, total / (1 - f))
        self.useful.set(text)

    def _changed(self, group=None):
        error = next((g.error for g in self.groups if g.error), None) or \
            next(iter(self.entry_errors.values()), None)
        if error is None:
            try:
                Main._solvers(self.owner.aircraft['solvers'])
            except (ValueError, TypeError) as err:
                error = str(err)
        if group is self.global_card or group is None:
            self._show_scope()
        self._update_useful()
        self.owner.libraries_changed(error, source=self)


class DesignPanel(ttk.Frame):
    '''
    Every input. The aircraft definition lives in self.aircraft (the
    Main.AIRCRAFT format) and is edited in place by the Components tab;
    read() returns a copy of it, analysis() the Flight & analysis settings.

    on_change()  : called after every edit (the main window refreshes the
                   previews and flags the results as out of date)
    on_select()  : called when another component is selected
    on_view()    : called when what the preview should show changes (view():
                   the geometry, or the airfoil selected in the Airfoils tab)
    on_note(text): a short message for the status line
    '''

    GROUPS = ('surfaces', 'bodies', 'rotors', 'fans')

    HISTORY = 100                                 # undo steps kept
    HISTORY_DELAY = 500                           # ms after the last edit before it is recorded

    def __init__(self, parent, on_change=None, on_select=None, on_view=None, on_note=None,
                 on_history=None):
        super().__init__(parent)
        self._outer_change = on_change or (lambda: None)
        self.on_history = on_history or (lambda: None)
        self._undo, self._redo = [], []           # recorded states (state()), oldest first
        self._history_job = None
        self._restoring = False
        self.on_select = on_select or (lambda: None)
        self.on_view = on_view or (lambda: None)
        self.note = on_note or (lambda text: None)
        self.aircraft = Main.template('lift_cruise')
        self.selected = ('body', None)
        self.errors = {}                          # of the cards of the selected component
        self.library_errors = {}                  # of the Materials and Airfoils tabs
        self._derived = None
        self._stale = False                       # the component cards need to be drawn again
        ch = dict(on_change=self.on_change)
        self.notebook = ttk.Notebook(self)
        self.notebook.pack(fill='both', expand=True)

        self._build_components_tab()

        # point masses, the moments of inertia typed in, the loading cases
        tab = page(self.notebook, 'Point masses')
        self.point_masses = tab.add(PointMassEditor(tab, self.aircraft['point_masses'],
                                                    on_change=self._masses_changed, height=8))
        self.inertia_card = tab.add(BoundGroup(tab, 'Moments of inertia (blank = computed)', INERTIA_FIELDS,
                                               self.aircraft['inertia'], self._inertia_changed, columns=2,
                                               width=9, label='Moments of inertia'))
        self._note(self.inertia_card, 'Computed from the weight build-up (every part spread over its shape); '
                                      'see Results → Weight & CG. A typed value replaces the computed one. Body '
                                      'axes: x forward, y right, z down; Ixz = Σ m x z.')
        self.cases_editor = tab.add(LoadingCaseEditor(
            tab, self.aircraft['loading_cases'], lambda: [pm[0] for pm in self.aircraft['point_masses']],
            on_change=self._cases_changed))
        self.flows = [tab]

        # materials and airfoils of the design
        self.materials_panel = MaterialsPanel(self.notebook, self)
        self.notebook.add(self.materials_panel, text='  Materials  ')
        self.airfoils_panel = AirfoilsPanel(self.notebook, self)
        self.notebook.add(self.airfoils_panel, text='  Airfoils  ')
        self.notebook.bind('<<NotebookTabChanged>>', lambda e: self._tab_changed())

        # mission
        tab = page(self.notebook, 'Mission',
                   'Battery-electric mission, flown at the Weight & CG mass. Lift rotors and '
                   'propellers keep their rpm; the collective is trimmed in every segment. '
                   'Ducted fans have their rpm trimmed instead.')
        mission = {k: v for k, v in Main.MISSION.items() if k != 'segments'}
        self.mission = tab.add(FieldGroup(tab, 'Battery and powertrain', MISSION_FIELDS, mission, **ch))
        self.segments = tab.add(SegmentEditor(tab, Main.MISSION['segments'], on_change=self.on_change))
        self.flows.append(tab)

        # flight and analysis settings
        tab = page(self.notebook, 'Flight & analysis',
                   'Flight condition and the settings of each analysis (used by Calculate).')
        values = analysis_groups(DEFAULT_ANALYSIS)
        self.flight = tab.add(FieldGroup(tab, 'Flight condition', FLIGHT_FIELDS, values['flight'], **ch))
        self.design = tab.add(FieldGroup(tab, 'Rotors: design mode (axial flow)', ROTOR_DESIGN_FIELDS,
                                         values['design'], **ch))
        self.wake = tab.add(FieldGroup(tab, 'Rotor wake (crude prescribed wake)', WAKE_FIELDS,
                                       values['wake'], **ch))
        self.sim = tab.add(FieldGroup(tab, 'Rotors: simulator (edgewise flight)', sim_fields(),
                                      values['sim'], columns=2, width=8, **ch))
        self.stability = tab.add(FieldGroup(tab, 'Stability (fixed wing: static and modes)', STABILITY_FIELDS,
                                            values['stability'], width=8, **ch))
        self._note(self.stability, 'Trimmed at the flight speed and altitude above. Blank = automatic: '
                                   'the CG sweep from 0.4 MAC ahead of the neutral point to past the '
                                   'CG and every loading case, the speeds from 1.2 x stall to 1.6 V. '
                                   'Loading cases: Point masses tab. Flying-qualities class and flight '
                                   'phase: Solvers tab.', columns=1)
        self.hover = tab.add(FieldGroup(tab, 'Stability in hover (designs with lift rotors)', HOVER_FIELDS,
                                        values['hover'], columns=2, width=8, **ch))
        self._note(self.hover, 'At the flight altitude, propellers stopped, still air. Blank typed gain = 0. Blank '
                               'sweep ends = automatic: the CG as far as the rotors can balance it, its height '
                               'around the rotor plane, up to 3000 m or 1000 m above the flight altitude, climbing '
                               'at up to 5 m/s. The turning directions and the blade flapping are inputs of each '
                               'lift rotor group.')
        self.forward = tab.add(FieldGroup(tab, 'Forward flight and transition (designs with lift rotors)', FORWARD_FIELDS,
                                          values['forward'], columns=2, width=8, **ch))
        self._note(self.forward, 'Not part of Calculate: it has its own Run button in Results → Stability → Transition / '
                                 'forward flight. The first three choices matter for a design with a wing and propellers; a '
                                 'multicopter tilts to fly forward. Automatic: the lift rotors stop at 1.2 x the stall speed, '
                                 'or later when the wing cannot carry the weight yet. The stabiliser is that of Stability in '
                                 'hover.')
        self.performance = tab.add(FieldGroup(tab, 'Performance: runway, flaps and climb (designs with a wing)', RUNWAY_FIELDS,
                                              values['performance'], columns=2, width=8, **ch))
        tab.add(ttk.Label(tab, foreground='gray', justify='left', wraplength=360,
                          text='The lift rotors use the climb speed of the design mode, the '
                               'propellers the flight speed V. The wake uses each rotor group at '
                               'its design point; propellers stay axial. The models of every '
                               'analysis are chosen in the Solvers tab.'))
        self.flows.append(tab)

        # solvers
        tab = page(self.notebook, 'Solvers', SolversPanel.INTRO)
        self.solvers = SolversPanel(tab, self)
        self.flows.append(tab)
        for flow in self.flows:                   # first layout; refined on resize
            flow.reflow(900)
        self._refresh_list()
        self._build_editor()
        self._undo = [self.state()]               # the starting point of undo

    # --- undo / redo -----------------------------------------------------------
    def on_change(self):
        '''Every edit comes through here: tell the main window, record it for undo a moment later.'''
        self._outer_change()
        if self._restoring or not self._undo:
            return
        if self._history_job is not None:
            self.after_cancel(self._history_job)
        self._history_job = self.after(self.HISTORY_DELAY, self.record)

    # the groups of the analysis settings, in the order of _analysis_cards (Apply of the values to try writes there)
    ANALYSIS_GROUPS = ('flight', 'rotor', 'sim', 'wake', 'mission', 'stability', 'hover', 'forward', 'performance')

    def _analysis_cards(self):
        return (self.flight, self.design, self.sim, self.wake, self.mission, self.stability, self.hover,
                self.forward, self.performance)

    def state(self):
        '''What undo restores: the aircraft dict and the raw text of the other inputs.'''
        return dict(aircraft=copy.deepcopy(self.aircraft),
                    fields=[{k: v.get() for k, v in g.vars.items()} for g in self._analysis_cards()],
                    segments=copy.deepcopy(self.segments.segments()))

    def record(self):
        '''Add the present state to the undo list (if it differs from the last one).'''
        if self._history_job is not None:
            self.after_cancel(self._history_job)
            self._history_job = None
        if self._restoring:
            return
        s = self.state()
        if self._undo and s == self._undo[-1]:
            return
        self._undo.append(s)
        del self._undo[:-self.HISTORY - 1]
        self._redo = []
        self.on_history()

    def can_undo(self):
        return len(self._undo) > 1 or self._history_job is not None

    def can_redo(self):
        return bool(self._redo)

    def undo(self):
        '''Go back one recorded step (an edit not yet recorded is recorded first). True if it did.'''
        if self._history_job is not None:
            self.record()
        if len(self._undo) < 2:
            return False
        self._redo.append(self._undo.pop())
        self.restore(self._undo[-1])
        return True

    def redo(self):
        if not self._redo:
            return False
        self._undo.append(self._redo.pop())
        self.restore(self._undo[-1])
        return True

    def restore(self, state):
        '''Put every input back as it was in a recorded state (keeps the selected component if it exists).'''
        self._restoring = True
        try:
            group, name = self.selected
            self.aircraft = copy.deepcopy(state['aircraft'])
            self.errors, self.library_errors = {}, {}
            self.point_masses.load(self.aircraft['point_masses'])
            self._refresh_mass_cards()
            for card, values in zip(self._analysis_cards(), state['fields']):
                for key, value in values.items():
                    card.vars[key].set(value)
            self.segments.load(state['segments'])
            self._update_rotor_choices()
            self.materials_panel.refresh()
            self.airfoils_panel.refresh()
            self.solvers.refresh()
            exists = group in ('body', 'structure') or name in self.aircraft.get(group, {})
            self.selected = (group, name) if exists else ('body', None)
            self._refresh_list()
            self._build_editor()
        finally:
            self._restoring = False
        self._outer_change()
        self.on_history()

    # --- Components tab: Add row, list, parameters -----------------------------
    def _build_components_tab(self):
        tab = ttk.Frame(self.notebook, padding=(8, 8, 4, 4))
        self.notebook.add(tab, text='  Components  ')
        tab.columnconfigure(0, weight=1)
        tab.rowconfigure(1, weight=1)

        bar = ttk.Frame(tab)
        bar.grid(row=0, column=0, sticky='ew', pady=(0, 6))
        ttk.Label(bar, text='Add component').pack(side='left')
        self.new_type = tk.StringVar(value=Main.COMPONENT_TYPES['surfaces'])
        ttk.Combobox(bar, textvariable=self.new_type, values=list(Main.COMPONENT_TYPES.values()),
                     state='readonly', width=18).pack(side='left', padx=(6, 0))
        HELP.info(bar, 'Add component').pack(side='left', padx=(3, 4))
        ttk.Button(bar, text='Add...', command=self._add_clicked).pack(side='left')
        ttk.Separator(bar, orient='vertical').pack(side='left', fill='y', padx=10)
        for text, command in (('Duplicate', self.duplicate), ('Rename...', self._rename_clicked),
                              ('Delete', self._delete_clicked), ('▲', lambda: self.move(-1)),
                              ('▼', lambda: self.move(1))):
            ttk.Button(bar, text=text, command=command,
                       width=3 if len(text) == 1 else None).pack(side='left', padx=(0, 4))

        pane = ttk.PanedWindow(tab, orient='horizontal')
        pane.grid(row=1, column=0, sticky='nsew')
        left = ttk.Frame(pane)
        left.columnconfigure(0, weight=1)
        left.rowconfigure(0, weight=1)
        font = tkfont.nametofont('TkDefaultFont')
        self.tree = ttk.Treeview(left, columns=('name', 'what'), show='headings', selectmode='browse')
        self.tree.heading('name', text='Component')
        self.tree.heading('what', text='Type')
        self.tree.column('name', width=font.measure('0' * 14), anchor='w')
        self.tree.column('what', width=font.measure('0' * 27), anchor='w')
        self.tree.tag_configure('off', foreground='gray')
        bar_y = ttk.Scrollbar(left, orient='vertical', command=self.tree.yview)
        self.tree.configure(yscrollcommand=bar_y.set)
        self.tree.grid(row=0, column=0, sticky='nsew')
        bar_y.grid(row=0, column=1, sticky='ns')
        self.tree.bind('<<TreeviewSelect>>', self._tree_selected)

        self.scroll = right = ScrollableFrame(pane, padding=8)
        self.flow = CardFlow(right.inner)
        self.flow.grid(row=0, column=0, sticky='nw')
        right.on_width.append(self.flow.reflow)
        pane.add(left, weight=0)
        pane.add(right, weight=1)

    @staticmethod
    def _iid(key):
        group, name = key
        return group if name is None else '%s:%s' % (group, name)

    def _keys(self):
        '''every list entry, in order: main body, surfaces, bodies, rotors, fans, default structure'''
        keys = [('body', None)]
        for group in self.GROUPS:
            keys += [(group, name) for name in self.aircraft[group]]
        return keys + [('structure', None)]

    def _counts(self):
        '''{name: how many the design really has, mirror images included} ({} while an input is wrong)'''
        try:
            return Main.component_counts(self.aircraft)
        except (ValueError, KeyError, ZeroDivisionError):
            return {}

    def _describe(self, key, counts):
        group, name = key
        ac = self.aircraft
        if group == 'body':
            multi = ac['design'] == 'multicopter'
            return ('frame' if multi else 'fuselage',
                    'Main body: multicopter frame' if multi else 'Main body: fuselage', True)
        if group == 'structure':
            return 'default structure', 'Structure of the surfaces', True
        comp = ac[group][name]
        n = counts.get(name, 1)
        if group == 'surfaces':
            what = Main.SURFACE_ROLES.get(comp['role'], comp['role'])
            if comp.get('sections'):
                what += ', %d sections' % (1 + len(comp['sections']))
            what += ' (pair)' if n == 2 else ''
        elif group == 'rotors':
            what = '%s × %d' % ('Lift rotor' if comp['role'] == 'lift' else 'Propeller', n)
        elif group == 'fans':
            what = '%s × %d' % (Main.FAN_ROLES.get(comp['role'], comp['role']), n)
        else:
            what = 'Body of revolution' + (' (pair)' if n == 2 else '')
        if comp.get('parent'):
            what += ', on %s' % ('body' if comp['parent'] == 'body' else comp['parent'])
        return name, what, bool(comp.get('include', True))

    def _refresh_list(self):
        '''Rebuild the component list, keeping the selection.'''
        self.tree.delete(*self.tree.get_children())
        keys = self._keys()
        if self.selected not in keys:
            self.selected = ('body', None)
        counts = self._counts()
        for key in keys:
            name, what, on = self._describe(key, counts)
            self.tree.insert('', 'end', iid=self._iid(key), values=(name, what),
                             tags=() if on else ('off',))
        self._selecting = True
        self.tree.selection_set(self._iid(self.selected))
        self.tree.see(self._iid(self.selected))
        self._selecting = False
        self._update_rotor_choices()

    def _refresh_labels(self):
        counts = self._counts()
        for key in self._keys():
            name, what, on = self._describe(key, counts)
            self.tree.item(self._iid(key), values=(name, what), tags=() if on else ('off',))

    def _tree_selected(self, _event=None):
        if getattr(self, '_selecting', False):
            return
        sel = self.tree.selection()
        if not sel:
            return
        key = next(k for k in self._keys() if self._iid(k) == sel[0])
        if key != self.selected:
            self.selected = key
            self._build_editor()
            self.scroll.to_top()
            self.on_select()

    def select(self, group, name=None):
        '''Select a list entry: ('body', None), ('structure', None) or (group, name).'''
        self.selected = (group, name)
        self._refresh_list()
        self._build_editor()
        self.scroll.to_top()
        self.on_select()

    def selected_name(self):
        '''Name of the selected component as the drawings know it (None for the structure entry).'''
        group, name = self.selected
        if group == 'body':
            return 'frame' if self.aircraft['design'] == 'multicopter' else 'fuselage'
        return name

    # --- parameters of the selected component ----------------------------------
    def _group(self, title, specs, data, **kw):
        return self._card(self.flow.add(BoundGroup(self.flow, title, specs, data, self._edited, **kw)))

    def _card(self, group):
        '''Remember a card of the editor so that a problem it starts with is reported.'''
        self._groups.append(group)
        return group

    def _materials(self, parent, title, kind, block, label):
        '''The materials card of a structure block (parent: the card flow, or a frame to put it in).'''
        return self._card(MaterialGroup(parent, title, kind, block, self.aircraft['materials'],
                                        self._edited, label))

    def _note(self, card, text, columns=2):
        ttk.Label(card, text=text, foreground='gray', justify='left', wraplength=360).grid(
            row=card.next_row + 5, column=0, columnspan=3 * columns, sticky='w', pady=(6, 0))

    def _build_editor(self):
        '''Show the parameters of the selected component.'''
        self.flow.clear()
        self.errors = {}
        self._groups = []
        self._derived = None
        self._stale = False
        self._built_role = None
        group, name = self.selected
        ac = self.aircraft
        if group == 'body':
            if ac['design'] == 'multicopter':
                self._frame_cards(ac['frame'])
            else:
                self._body_cards('fuselage', ac['fuselage'], main=True)
        elif group == 'structure':
            card = self._group('Default structure of the wing-like surfaces', STRUCTURE_FIELDS,
                               ac['structure'], columns=2, width=8, label='Default structure')
            self._note(card, 'Used by every surface that does not have its own structure.')
            self.flow.add(self._materials(self.flow, 'Materials of the default structure', 'structure',
                                          ac['structure'], 'Default structure'))
        elif group == 'surfaces':
            self._surface_cards(name, ac['surfaces'][name])
        elif group == 'bodies':
            self._body_cards(name, ac['bodies'][name])
        elif group == 'rotors':
            self._rotor_cards(name, ac['rotors'][name])
        elif group == 'fans':
            self._fan_cards(name, ac['fans'][name])
        for card in self._groups:                 # e.g. a material that is no longer in the design
            if card.error:
                self.errors[id(card)] = card.error
        self.flow.reflow()
        self.scroll.fit()
        self._update_derived()

    def _general_card(self, group, name, comp, roles=None):
        specs = [('symmetric', 'Symmetric (mirror image about the centre plane)', bool)]
        if roles:
            specs.append(('role', 'Role', roles))
        card = self._group('%s: %s' % (Main.COMPONENT_TYPES[group], name), specs, comp,
                           optional=True, label=name, helps=dict(role=HELP.ROLE_HELP.get(group)))
        choices = self._parent_choices(name)
        var = tk.StringVar(value=choices.get(comp.get('parent') or None, ABSOLUTE))
        ttk.Label(card, text='Position relative to').grid(row=card.next_row, column=0, sticky='w',
                                                          padx=(0, 8), pady=2)
        box = ttk.Combobox(card, textvariable=var, values=list(choices.values()), state='readonly',
                           width=24)
        box.grid(row=card.next_row, column=1, sticky='ew', pady=2)
        card._info(HELP.info(card, 'Position relative to'), card.next_row, 2)
        keys = {label: key for key, label in choices.items()}
        box.bind('<<ComboboxSelected>>', lambda e: self.set_parent(group, name, keys[var.get()]))
        return card

    def _parent_choices(self, name=None):
        '''{parent key: label} of the components a component may be placed on'''
        ac = self.aircraft
        below = set()                             # name and everything attached to it
        if name is not None:
            below, grew = {name}, True
            while grew:
                grew = False
                for group in self.GROUPS:
                    for other, comp in ac[group].items():
                        if comp.get('parent') in below and other not in below:
                            below.add(other)
                            grew = True
        body = 'frame' if ac['design'] == 'multicopter' else 'fuselage'
        choices = {None: ABSOLUTE, 'body': 'Main body (%s)' % body}
        for group in ('surfaces', 'bodies'):
            for other in ac[group]:
                if other not in below:
                    choices[other] = other
        return choices

    def _surface_cards(self, name, s):
        self._general_card('surfaces', name, s, Main.SURFACE_ROLES)
        card = self._group('Position of the root leading edge, rotation', PLACEMENT_FIELDS, s,
                           columns=2, width=8, label='%s position' % name)
        self._note(card, 'X rotation 90° stands the surface up (a fin); Y rotation is its '
                         'incidence, nose up.')
        card = self._group('Planform, first section (one side)', SURFACE_PLANFORM, s, columns=2,
                           width=8, label='%s planform' % name)
        self._derived = tk.StringVar()
        ttk.Label(card, textvariable=self._derived, justify='left').grid(
            row=card.next_row + 5, column=0, columnspan=6, sticky='w', pady=(6, 0))
        self.flow.add(TableEditor(
            self.flow, 'Added sections, root to tip', SECTION_COLUMNS, s['sections'],
            lambda rows: self._rows_changed(s, 'sections', rows), helps=HELP.SECTION_HELP,
            note='Each added section starts at the tip chord of the one before it. Span is for '
                 'one side and measured in plan view: dihedral raises the tip by span × '
                 'tan(dihedral). The twist is at the section tip, relative to the root.'))

        box = ttk.LabelFrame(self.flow, text='Structure', padding=8)
        own = tk.BooleanVar(value=s.get('structure') is not None)
        own_text = 'Own structure (otherwise the default structure is used)'
        line = ttk.Frame(box)
        line.grid(row=0, column=0, sticky='w')
        ttk.Checkbutton(line, text=own_text, variable=own,
                        command=lambda: self._toggle_structure(s, own.get())).pack(side='left')
        HELP.info(line, own_text).pack(side='left', padx=(3, 0))
        if s.get('structure') is not None:
            inner = self._card(BoundGroup(box, 'Structure of %s' % name, STRUCTURE_FIELDS, s['structure'],
                                          self._edited, columns=2, width=8, label='%s structure' % name))
            inner.grid(row=1, column=0, sticky='ew', pady=(6, 0))
            self._materials(box, 'Materials of %s' % name, 'structure', s['structure'],
                            '%s structure' % name).grid(row=2, column=0, sticky='ew', pady=(6, 0))
        self.flow.add(box)
        self.flow.add(self._card(AirfoilGroup(self.flow, s, self.aircraft['airfoils'], AIRFOIL_FIELDS,
                                              self._edited, self._airfoil_picked, '%s airfoil' % name)))
        self._stability_card(name, s)

    def _stability_card(self, name, s):
        '''The surface's control surface (the role sets its kind) and its dynamic pressure ratio.'''
        role = s['role']
        self._built_role = role
        kind = Main.CONTROL_LABELS.get(role)
        box = ttk.LabelFrame(self.flow, text='Stability: %s' % ('ailerons' if role == 'wing' else
                                                                'control surface and dynamic pressure'),
                             padding=8)
        row = 0
        if kind:
            text = {'Ailerons': 'Has ailerons', 'Elevator': 'Has an elevator', 'Rudder': 'Has a rudder'}[kind]
            on = tk.BooleanVar(value=s.get('control') is not None)
            line = ttk.Frame(box)
            line.grid(row=row, column=0, sticky='w')
            ttk.Checkbutton(line, text=text, variable=on,
                            command=lambda: self._toggle_control(s, on.get())).pack(side='left')
            HELP.info(line, text).pack(side='left', padx=(3, 0))
            row += 1
            if s.get('control') is not None:
                inner = self._card(BoundGroup(box, kind, CONTROL_FIELDS, s['control'], self._edited, width=8,
                                              label='%s %s' % (name, kind.lower())))
                inner.grid(row=row, column=0, sticky='ew', pady=(6, 0))
                row += 1
        else:
            ttk.Label(box, text='An "Other surface" carries no control surface: the role sets its kind '
                                '(main wing: ailerons, horizontal tail: elevator, vertical tail: rudder).',
                      foreground='gray', wraplength=360, justify='left').grid(row=row, column=0, sticky='w')
            row += 1
        if role != 'wing':
            eta = self._card(BoundGroup(box, 'Dynamic pressure', ETA_FIELDS, s, self._edited, width=8,
                                        label='%s dynamic pressure' % name))
            eta.grid(row=row, column=0, sticky='ew', pady=(6, 0))
            ttk.Label(box, text='Blank: 0.9 behind the main wing, 1.0 ahead of it. A propeller slipstream '
                                '(Rotor Wake) raises it further in Results → Stability.',
                      foreground='gray', wraplength=360, justify='left').grid(row=row + 1, column=0, sticky='w',
                                                                              pady=(4, 0))
        self.flow.add(box)

    def _toggle_control(self, s, on):
        s['control'] = (Main.control_for(s['role']) or dict(Main.CONTROLS['htail'])) if on else None
        self._build_editor()
        self.on_change()

    def _body_cards(self, name, b, main=False):
        if not main:
            self._general_card('bodies', name, b)
        self._group('Position of the nose tip, rotation', PLACEMENT_FIELDS, b, columns=2, width=8,
                    label='%s position' % name)
        for title, specs in (('Geometry', FUSELAGE_GEOMETRY), ('Frames', FUSELAGE_FRAMES),
                             ('Skin and longerons', FUSELAGE_SKIN)):
            self._group(title, specs, b, label='%s %s' % (name, title.lower()))
        self.flow.add(self._materials(self.flow, 'Materials', 'body', b, name))

    def _rotor_cards(self, name, rot):
        self._general_card('rotors', name, rot, Main.ROTOR_ROLES)
        card = self._group('Thrust axis', ROTATION_FIELDS, rot, width=8, label='rotor %s axis' % name)
        self._note(card, '0, 0, 0 = thrust up (lift rotor). Y rotation -90° = thrust forward '
                         '(propeller).', columns=1)

        box = ttk.LabelFrame(self.flow, text='Hub positions', padding=8)
        HELP.labelled(box, 'x, y, z; x, y, z; ...  [m]', HELP.HELP['Hub positions'], title='Hub positions').grid(
            row=0, column=0, columnspan=2, sticky='w')
        var = tk.StringVar(value=fmt_positions(rot['positions']))
        ttk.Entry(box, textvariable=var, width=46).grid(row=1, column=0, columnspan=2, sticky='ew', pady=2)
        var.trace_add('write', lambda *_: self._positions_changed(name, rot, var.get()))
        ttk.Label(box, foreground='gray', justify='left', wraplength=360,
                  text='With Symmetric ticked, list one side only: every rotor off the centre '
                       'plane gets a mirror image.').grid(row=2, column=0, columnspan=2, sticky='w')
        button = ttk.Button(box, text='Place at the frame arm tips',
                            command=lambda: self.place_at_arm_tips(name))
        button.grid(row=3, column=0, sticky='w', pady=(6, 0))
        if self.aircraft['design'] != 'multicopter':
            button.state(['disabled'])
            ttk.Label(box, text='(Quadcopter design type only)', foreground='gray').grid(
                row=3, column=1, sticky='w', padx=(8, 0), pady=(6, 0))
        self.flow.add(box)
        self._group('Rotor', ROTOR_FIELDS, rot, columns=2, width=8, label='rotor %s' % name)
        self._built_role = rot['role']
        if rot['role'] == 'lift':
            self._hover_card(name, rot)
        card = self.flow.add(self._card(AirfoilGroup(
            self.flow, rot, self.aircraft['airfoils'], ROTOR_AIRFOIL_FIELDS, self._edited,
            self._airfoil_picked, 'rotor %s airfoil' % name)))
        card.configure(text='Blade airfoil')

    def _fan_cards(self, name, fan):
        '''A ducted fan group (Propulsion/EDF.py): placed like a rotor group, its fan and duct, its mass.'''
        self._general_card('fans', name, fan, Main.FAN_ROLES)
        card = self._group('Thrust axis', ROTATION_FIELDS, fan, width=8, label='fan %s axis' % name)
        self._note(card, '0, 0, 0 = thrust up (lift fan). Y rotation -90° = thrust forward '
                         '(propulsion fan).', columns=1)

        box = ttk.LabelFrame(self.flow, text='Fan positions', padding=8)
        HELP.labelled(box, 'x, y, z; x, y, z; ...  [m]', HELP.HELP['Fan positions'], title='Fan positions').grid(
            row=0, column=0, sticky='w')
        var = tk.StringVar(value=fmt_positions(fan['positions']))
        ttk.Entry(box, textvariable=var, width=46).grid(row=1, column=0, sticky='ew', pady=2)
        var.trace_add('write', lambda *_: self._positions_changed(name, fan, var.get(), 'fan'))
        ttk.Label(box, foreground='gray', justify='left', wraplength=360,
                  text='The middle of each duct. With Symmetric ticked, list one side only: every fan off '
                       'the centre plane gets a mirror image.').grid(row=2, column=0, sticky='w')
        self.flow.add(box)

        card = self._group('Fan and duct', FAN_FIELDS, fan, columns=2, width=8, label='fan %s' % name)
        self._derived = tk.StringVar()
        ttk.Label(card, textvariable=self._derived, justify='left').grid(
            row=card.next_row + 5, column=0, columnspan=6, sticky='w', pady=(6, 0))
        ttk.Label(card, foreground='gray', justify='left', wraplength=420,
                  text='φ and ψ describe the fan at rest at this speed, at the rms radius; they fix its blade. '
                       'At other speeds and rpm the fan follows its fan line (Results → Ducted fans). The fan speed '
                       'is full throttle: the mission trims the rpm below it.').grid(
            row=card.next_row + 6, column=0, columnspan=6, sticky='w', pady=(6, 0))

    def _hover_card(self, name, rot):
        '''What Results -> Stability -> Hover needs of a lift rotor group.'''
        card = self._group('Hover: control, blade flapping, turning', HOVER_ROTOR_FIELDS, rot, width=10,
                           label='rotor %s hover' % name)
        label = 'Turning direction of each listed position'
        ttk.Label(card, text=label).grid(row=card.next_row, column=0, sticky='w', padx=(0, 8), pady=2)
        var = tk.StringVar(value=fmt_spins(rot.get('spin')))
        ttk.Entry(card, textvariable=var, width=26).grid(row=card.next_row, column=1, sticky='ew', pady=2)
        card._info(HELP.info(card, label), card.next_row, 2)
        self._spins = (name, tk.StringVar())
        ttk.Label(card, textvariable=self._spins[1], justify='left', wraplength=360).grid(
            row=card.next_row + 1, column=0, columnspan=3, sticky='w', pady=(4, 0))
        var.trace_add('write', lambda *_: self._spins_changed(name, rot, var.get()))

    def _spins_changed(self, name, rot, text):
        try:
            rot['spin'] = parse_spins(text, 'rotor %s -> turning direction' % name)
            self.errors.pop('spin', None)
        except ValueError as err:
            self.errors['spin'] = str(err)
        self._update_derived()
        self.on_change()

    def _show_spins(self):
        '''The direction every rotor of the selected group really has, under its entry.'''
        spins = getattr(self, '_spins', None)
        if spins is None or self.selected != ('rotors', spins[0]):
            return
        try:
            used = Main.rotor_spins(self.aircraft).get(spins[0], [])
        except (ValueError, KeyError, TypeError):
            spins[1].set('Turning: (fix the inputs)')
            return
        spins[1].set('Turning, mirror images included: ' + (', '.join(
            '#%d %s' % (i + 1, Main.STB.SPIN_LABELS[s]) for i, s in enumerate(used)) or 'not included'))

    def _frame_cards(self, fr):
        self._group('Position of the hub centre, rotation', PLACEMENT_FIELDS, fr, columns=2, width=8,
                    label='frame position')
        card = self._group('Layout', FRAME_LAYOUT, fr, columns=2, width=8, label='frame layout')
        self._note(card, 'Quad-X: 4 arms, first at 45°. Quad-plus: first at 0°. Each layout uses '
                         'only its own lines.')
        self.flow.add(TableEditor(
            self.flow, 'Custom arm table', ARM_COLUMNS,
            [dict(angle=a, length=L) for a, L in fr['arms']],
            lambda rows: self._rows_changed(fr, 'arms', [(r['angle'], r['length']) for r in rows]),
            helps=HELP.ARM_HELP,
            height=4, note='Used when the layout is "Custom arm table". Angles are measured from '
                           'the nose, clockwise seen from above.'))
        self._group('Arms', FRAME_ARMS, fr, width=10, label='frame arms')
        self._group('Hub', FRAME_HUB, fr, columns=2, width=8, label='frame hub')
        self.flow.add(self._materials(self.flow, 'Materials', 'frame', fr, 'frame'))
        self._group('Motor mounts and checks', FRAME_CHECKS, fr, label='frame checks')

    # --- edits -------------------------------------------------------------------
    def _edited(self, group):
        if group.error:
            self.errors[id(group)] = group.error
        else:
            self.errors.pop(id(group), None)
        self._update_derived()
        self._refresh_labels()
        self._role_changed()
        self.on_change()

    def _role_changed(self):
        '''
        A surface got another role: its control surface changes kind (to the
        new role's default). A rotor group: its hover card comes or goes.
        '''
        role = getattr(self, '_built_role', None)
        if role is not None and self.selected[0] == 'rotors':
            rot = self.aircraft['rotors'].get(self.selected[1])
            if rot is not None and rot['role'] != role:
                self._built_role = rot['role']
                self.after_idle(self._build_editor)
            return
        if role is None or self.selected[0] != 'surfaces':
            return
        s = self.aircraft['surfaces'].get(self.selected[1])
        if s is None or s['role'] == role:
            return
        self._built_role = s['role']
        if s.get('control') is not None:
            s['control'] = Main.control_for(s['role'])
        self.after_idle(self._build_editor)

    def _update_derived(self):
        '''
        Calculated totals under the planform of the selected surface; the directions of a rotor group;
        the areas, blade and static thrust of a fan group.
        '''
        self._show_spins()
        if self._derived is not None and self.selected[0] == 'fans':
            self._derived.set(fan_summary(self.aircraft['fans'].get(self.selected[1]), self.selected[1]))
            return
        if self._derived is None or self.selected[0] != 'surfaces':
            return
        try:
            t = Main.surface_summary(self.aircraft, self.selected[1])
        except (ValueError, KeyError, ZeroDivisionError):
            self._derived.set('Calculated: (fix the inputs)')
            return
        self._derived.set('Calculated, %s:  S = %.4g m²   b = %.4g m   AR = %.3g\n'
                          'taper = %.3g   MAC = %.4g m'
                          % ('both sides' if t['pair'] else 'single panel',
                             t['S'], t['b'], t['AR'], t['taper'], t['MAC']))

    def _rows_changed(self, data, key, rows):
        data[key] = rows
        self._update_derived()
        self._refresh_labels()
        self.on_change()

    def _positions_changed(self, name, rot, text, what='rotor'):
        try:
            rot['positions'] = parse_positions(text, '%s %s -> positions' % (what, name))
            self.errors.pop('positions', None)
        except ValueError as err:
            self.errors['positions'] = str(err)
        self._show_spins()
        self._refresh_labels()
        self.on_change()

    def _toggle_structure(self, s, own):
        s['structure'] = copy.deepcopy(s.get('structure') or self.aircraft['structure']) if own else None
        self._build_editor()
        self.on_change()

    def _masses_changed(self):
        if hasattr(self, 'point_masses'):         # not while the table is being built
            self.aircraft['point_masses'] = self.point_masses.items()
        if hasattr(self, 'cases_editor'):
            self.cases_editor.refresh_names()
        self.on_change()

    def _inertia_changed(self, group):
        '''The moments of inertia typed in changed (blank = computed).'''
        error = group.error
        if error is None:
            try:
                Main.INR.check_override(self.aircraft['inertia'])
            except ValueError as err:
                error = str(err)
        if error:
            self.library_errors['inertia'] = error
        else:
            self.library_errors.pop('inertia', None)
        self.on_change()

    def _cases_changed(self):
        if hasattr(self, 'cases_editor'):         # not while the table is being built
            self.aircraft['loading_cases'] = self.cases_editor.rows()
        self.on_change()

    def _refresh_mass_cards(self):
        '''A new or restored aircraft dict: bind the inertia card to it and reload the loading cases.'''
        self.inertia_card.data = self.aircraft.setdefault('inertia', dict(Main.INERTIA))
        self.inertia_card.set(self.aircraft['inertia'])
        self.library_errors.pop('inertia', None)
        self.cases_editor.load(self.aircraft.setdefault('loading_cases', []))

    # --- materials and airfoils of the design ------------------------------------
    def _airfoil_picked(self):
        '''A surface or rotor group was given another airfoil: draw its cards again.'''
        self._build_editor()
        self.on_change()

    def libraries_changed(self, error=None, source=None):
        '''
        The materials or the airfoils of the design changed (called by their
        tabs). The component cards are drawn again the next time they are
        shown; error (a message or None) is what read() reports while an
        entry of that tab cannot be used.
        '''
        key = type(source).__name__
        if error:
            self.library_errors[key] = error
        else:
            self.library_errors.pop(key, None)
        self._stale = True
        self._refresh_labels()
        self.on_change()

    def show_airfoil(self, name):
        '''(called by the Airfoils tab) the airfoil the preview should plot'''
        self._airfoil = name
        if self.view()[0] == 'airfoil':
            self.on_view()

    def view(self):
        '''
        What the preview should show: ('airfoil', name or None) while the
        Airfoils tab is open, otherwise ('geometry', None).
        '''
        panel = getattr(self, 'airfoils_panel', None)
        if panel is not None and self.notebook.select() == str(panel):
            return 'airfoil', getattr(self, '_airfoil', None)
        return 'geometry', None

    def _tab_changed(self):
        '''Another sub-tab was opened: bring it up to date.'''
        current = self.notebook.select()
        if current == str(self.materials_panel):
            self.materials_panel.refresh()
        elif current == str(self.airfoils_panel):
            self.airfoils_panel.refresh()
        elif hasattr(self, 'solvers') and current == str(self.solvers.tab):
            self.solvers.refresh()                # the components may have changed
        elif self._stale and self.notebook.index(current) == 0:
            self._build_editor()
        self.on_view()

    def set_parent(self, group, name, parent):
        '''Place a component on another parent (None = aircraft frame), keeping it where it is.'''
        comp = self.aircraft[group][name]
        if parent == (comp.get('parent') or None):
            return
        try:
            xyz, ang = Main.reparent(self.aircraft, name, parent)
            if group in Main.POSITION_GROUPS:
                comp['positions'] = Main.reparent_positions(self.aircraft, name, parent)
            else:
                comp.update(x=xyz[0], y=xyz[1], z=xyz[2])
            comp.update(rx=ang[0], ry=ang[1], rz=ang[2], parent=parent)
        except ValueError as err:
            messagebox.showerror('Parent', str(err))
        self._refresh_labels()
        self._build_editor()
        self.on_change()

    def place_at_arm_tips(self, name):
        '''Put a rotor group on the arm tips of the multicopter frame; it then follows the frame.'''
        rot = self.aircraft['rotors'][name]
        try:
            positions = Main.frame_rotor_positions(self.aircraft)
        except ValueError as err:
            messagebox.showerror('Frame', str(err))
            return
        rot.update(parent='body', symmetric=False, positions=positions, rx=0.0, ry=0.0, rz=0.0)
        self._refresh_labels()
        self._build_editor()
        self.on_change()

    # --- list operations ---------------------------------------------------------
    def _taken(self):
        '''names a new component may not use'''
        names = {'body', 'fuselage', 'frame', 'structure'} | {m[0] for m in self.aircraft['point_masses']}
        for group in self.GROUPS:
            names |= set(self.aircraft[group])
        return names

    def _unique(self, base):
        name, n = base, 1
        while name in self._taken():
            n += 1
            name = '%s %d' % (base, n)
        return name

    def _add_clicked(self):
        group = {label: key for key, label in Main.COMPONENT_TYPES.items()}[self.new_type.get()]
        dialog = AddDialog(self, group, self._taken(), {k: v for k, v in self._parent_choices().items()
                                                        if k is not None})
        self.wait_window(dialog)
        if dialog.result:
            self.add_component(group, **dialog.result)

    def add_component(self, group, name, role=None, symmetric=True, parent=None):
        '''Add a component with the defaults of its role and select it.'''
        if not name or name in self._taken():
            raise ValueError('The name "%s" is empty or already used' % name)
        comp = Main.new_component(group, role)
        comp.update(symmetric=bool(symmetric), parent=parent)
        if parent:                                # start at the parent's origin
            if group in Main.POSITION_GROUPS:
                comp['positions'] = [(0.0, 0.0, 0.1)]
            else:
                comp.update(x=0.0, y=0.0, z=0.0)
        self.aircraft[group][name] = comp
        self.select(group, name)
        self.on_change()

    def duplicate(self):
        group, name = self.selected
        if group not in self.GROUPS:
            messagebox.showinfo('Duplicate', 'Select a surface, a body, a rotor group or a fan group first')
            return
        new = self._unique('%s copy' % name)
        self.aircraft[group][new] = copy.deepcopy(self.aircraft[group][name])
        self.select(group, new)
        self.on_change()

    def _rename_clicked(self):
        group, name = self.selected
        if group not in self.GROUPS:
            messagebox.showinfo('Rename', 'The main body and the default structure keep their names')
            return
        new = simpledialog.askstring('Rename', 'New name for "%s":' % name, initialvalue=name, parent=self)
        if new is not None:
            try:
                self.rename(new.strip())
            except ValueError as err:
                messagebox.showerror('Rename', str(err))

    def rename(self, new):
        '''Rename the selected component; components placed on it follow.'''
        group, name = self.selected
        if new == name:
            return
        if not new or new in self._taken():
            raise ValueError('The name "%s" is empty or already used' % new)
        ac = self.aircraft
        ac[group] = {new if key == name else key: comp for key, comp in ac[group].items()}
        for g in self.GROUPS:
            for comp in ac[g].values():
                if comp.get('parent') == name:
                    comp['parent'] = new
        if group == 'rotors' and self.sim.vars['simulate'].get() == name:
            self._update_rotor_choices()
            self.sim.vars['simulate'].set(new)
        self.select(group, new)
        self.on_change()

    def _delete_clicked(self):
        group, name = self.selected
        if group not in self.GROUPS:
            messagebox.showinfo('Delete', 'The main body and the default structure cannot be deleted.\n'
                                          'The design type at the top chooses the main body.')
            return
        if messagebox.askyesno('Delete', 'Delete "%s"?' % name, parent=self):
            self.delete()

    def delete(self):
        '''Delete the selected component; components placed on it stay where they are.'''
        group, name = self.selected
        if group not in self.GROUPS:
            return
        for g in self.GROUPS:
            for child, comp in self.aircraft[g].items():
                if comp.get('parent') == name:
                    xyz, ang = Main.reparent(self.aircraft, child, None)
                    if g in Main.POSITION_GROUPS:
                        comp['positions'] = Main.reparent_positions(self.aircraft, child, None)
                    else:
                        comp.update(x=xyz[0], y=xyz[1], z=xyz[2])
                    comp.update(rx=ang[0], ry=ang[1], rz=ang[2], parent=None)
        del self.aircraft[group][name]
        self.select('body')
        self.on_change()

    def move(self, step):
        '''Move the selected component up or down within its group.'''
        group, name = self.selected
        if group not in self.GROUPS:
            return
        names = list(self.aircraft[group])
        i = names.index(name)
        j = i + step
        if 0 <= j < len(names):
            names[i], names[j] = names[j], names[i]
            self.aircraft[group] = {n: self.aircraft[group][n] for n in names}
            self._refresh_list()
            self.on_change()

    def set_design(self, design):
        '''Choose the main body: 'fixed_wing' (fuselage) or 'multicopter' (frame).'''
        if design != self.aircraft['design']:
            self.aircraft['design'] = design
            self._refresh_list()
            self._build_editor()
            self.on_change()

    def _update_rotor_choices(self):
        '''The simulator's rotor list follows the rotor groups.'''
        if not hasattr(self, 'sim'):
            return
        names = list(self.aircraft['rotors'])
        self.sim.widgets['simulate'].configure(values=names + ['off'])
        if self.sim.vars['simulate'].get() not in names + ['off']:
            lift = [n for n in names if self.aircraft['rotors'][n]['role'] == 'lift']
            self.sim.vars['simulate'].set(lift[0] if lift else 'off')

    # --- the whole design ----------------------------------------------------------
    def read(self):
        '''A copy of the aircraft definition (raises ValueError while an input cannot be read).'''
        for errors in (self.errors, self.library_errors):
            if errors:
                raise ValueError(next(iter(errors.values())))
        return copy.deepcopy(self.aircraft)

    def analysis(self):
        '''
        Flight & analysis settings: dict(flight, rotor, wake, mission,
        stability, hover, forward, performance). (The models are in the aircraft dict: aircraft['solvers']
        and the components' own choices, see the Solvers tab.)
        '''
        f, d, s, w = (g.values() for g in (self.flight, self.design, self.sim, self.wake))
        if w['turns'] <= 0 or w['dpsi'] <= 0 or w['rc0_c'] <= 0 or w['a1'] < 0:
            raise ValueError('Rotor wake: need wake length, age step and initial core > 0, a1 >= 0')
        target = s.pop('simulate')
        rotor = dict(trim=d['trim'], climb=d['climb'], theta_sweep=(d['t0'], d['t1'], d['dt']),
                     simulate=None if target == 'off' else target, sim=s)
        mission = dict(self.mission.values(), segments=self.segments.segments())
        stability = self.stability.values()
        if not (3 <= stability['cg_n'] <= 200 and 3 <= stability['V_n'] <= 200):
            raise ValueError('Stability: the CG and speed sweeps need 3 to 200 points each')
        hover = self.hover.values()
        if not all(3 <= hover[k] <= 100 for k in ('cg_n', 'z_n', 'h_n', 'climb_n')):
            raise ValueError('Stability in hover: the sweeps need 3 to 100 points each')
        forward = self.forward.values()
        if not all(3 <= forward[k] <= 60 for k in ('V_n', 'cg_n', 'h_n', 'gamma_n', 'alpha_n')):
            raise ValueError('Forward flight and transition: the sweeps need 3 to 60 points each')
        if not (forward['sim_accel'] > 0 and forward['sim_hold'] >= 0):
            raise ValueError('Forward flight and transition: the acceleration must be positive, the time not negative')
        return dict(flight=dict(V=f['V'], h=f['h'], alpha=(f['a0'], f['a1'], f['da'])),
                    rotor=rotor, wake=w, mission=mission, stability=stability, hover=hover,
                    forward=forward, performance=self.performance.values())

    def set_analysis(self, an):
        values = analysis_groups(an)
        for key, group in (('flight', self.flight), ('design', self.design),
                           ('sim', self.sim), ('wake', self.wake), ('stability', self.stability),
                           ('hover', self.hover), ('forward', self.forward), ('performance', self.performance)):
            group.set(values[key])
        if 'mission' in an:                       # files from before the mission planner
            self.mission.set({**{k: v for k, v in Main.MISSION.items() if k == 'transition'}, **an['mission']})
            self.segments.load(an['mission']['segments'])
        self._update_rotor_choices()

    def set_aircraft(self, aircraft):
        '''
        Replace the whole aircraft definition (any format Main.upgrade
        accepts). A definition whose components cannot be placed (parents in
        a loop, a missing parent) raises ValueError and changes nothing.
        '''
        aircraft = Main.upgrade(aircraft)
        Main.placements(aircraft)
        # (upgrade shares the polar tables with what it was given: take our own copy)
        aircraft['airfoils'] = copy.deepcopy(aircraft['airfoils'])
        self.aircraft = aircraft
        self.selected = ('body', None)
        self.library_errors = {}
        self.point_masses.load(self.aircraft['point_masses'])
        self._refresh_mass_cards()
        self.materials_panel.refresh()
        self.airfoils_panel.refresh()
        self.solvers.refresh()
        self._refresh_list()
        self._build_editor()
        self.scroll.to_top()
        self.on_change()

    def reset(self):
        self.set_aircraft(Main.template('lift_cruise'))
        self.set_analysis(DEFAULT_ANALYSIS)

    def load(self, data):
        '''
        Fill every input from a saved design: the aircraft dict, plus
        'analysis' if present (files of the first GUI have none: the
        analysis settings then stay as they are). A file from before the
        Solvers tab had its models in 'analysis'; they become the design's
        global defaults. The requirements and targets a file of the Design mode
        has too are not used here. A file that cannot be used raises an error before
        anything is changed.
        '''
        if not isinstance(data, dict):
            raise ValueError('This is not an ADAPTS design file')
        data = dict(data)
        analysis = data.pop('analysis', None)
        if analysis:                              # complete enough to fill the cards?
            analysis_groups(analysis)
            if 'mission' in analysis:
                self.segments.rows(analysis['mission']['segments'])
            if 'solvers' not in data:
                data['solvers'] = solvers_from_analysis(analysis)
        self.set_aircraft(data)
        if analysis:
            self.set_analysis(analysis)

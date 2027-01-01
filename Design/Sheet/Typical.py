'''
Typical values the spec part of a parameter sheet falls back on (Docs/Parameter_Sheet_Plan.md, Stage 2).
They were fitted to the small electric UAVs the plan was made for (the X-UAV Talon Pro with the RC Hyderabad
VTOL kit, 2026-12-29); every value taken from here is listed as an estimate after the import.

Masses [kg]
    motor_mass(D, H)      stator diameter D and height H [mm]: 6.5 g + 0.0072 g x D^2 x H
                          (2207: 31 g, 2807: 46 g, 4008: 99 g, 5010: 187 g); a height above 20 mm is the can of
                          an airplane outrunner: 2.9 g/cm^3 x pi/4 D^2 H (3536: 100 g, 2826: 46 g)
    prop_mass(d, blades)  0.5 g per inch of diameter per blade
    MOUNT                 15 g: the motor mount at a boom end, each lift rotor
    esc_mass(motor)       8 g + 0.3 x the motor mass: ESC and its wiring, each motor
    SERVO                 12 g a servo with its lead; SERVOS servos (2 ailerons, 2 tail)
    AVIONICS              150 g: flight controller, GPS, receiver
    battery_mass(cells, mAh)  cells x 3.7 V x capacity / PACK_WH_KG
Areal densities [kg/m^2]: AREAL by material (surfaces of the planform, bodies of the wetted area); tail surfaces
    TAIL_SHARE x the surface value; carbon booms BOOM_AREAL
Shapes
    ASPECT_RATIO 7.5, TAPER 0.65, INCIDENCE 2 deg, DIHEDRAL 2 deg of the wing; WING_X 0.34 of the fuselage length
    (root leading edge), a high wing
    FINENESS 6.4 (fuselage length / diameter), NOSE 0.19 and TAIL_CONE 0.5 of the length, TAIL_END 0.3
    V_H 0.45, V_V 0.035 (tail volume coefficients); tail panels: TAIL_SHAPES
    a blade: chord 0.16 R at a root cutout of 0.14 R, taper 0.5
    booms: diameter 12 mm; lateral place 0.3 of the half span, at least R + fuselage radius + 4 cm
Others
    STALL_MARGIN 1.6 (cruise speed / stall speed), CL_MAX 1.2 when the polar has none, SM 0.10
    KV_LOAD 0.85 (rpm under load / KV x pack voltage), CELL_V 3.7 V
'''
import math

MOUNT = 0.015
SERVO = 0.012
SERVOS = 4
AVIONICS = 0.150
PACK_WH_KG = 148.0
CELL_V = 3.7
KV_LOAD = 0.85

AREAL = {'epo_foam': (0.70, 0.80), 'epp_foam': (0.70, 0.80), 'balsa': (0.55, 0.70), 'composite': (1.10, 1.20)}
TAIL_SHARE = 0.65
BOOM_AREAL = 1.5
BOOM_D = 0.012

ASPECT_RATIO = 7.5
TAPER = 0.65
INCIDENCE = 2.0
DIHEDRAL = 2.0
WING_X = 0.34
WING_RIBS = 8
FINENESS = 6.4
NOSE = 0.19
TAIL_CONE = 0.5
TAIL_END = 0.3
V_H = 0.45
V_V = 0.035
# tail panels: (aspect ratio, taper, leading edge sweep [deg]); the aspect ratio of a fin is height^2 / area
TAIL_SHAPES = {'htail': (4.0, 0.6, 10.0), 'vtail': (1.5, 0.6, 30.0), 'v': (3.5, 0.6, 25.0)}
BLADE_CHORD = 0.16
BLADE_CUTOUT = 0.14
BLADE_TAPER = 0.5
SMALL_PROP = dict(a0=5.5, alpha_L0=-4.0, Cm0=-0.08, Cl_max=1.1, tc=0.08, x_tc=0.30, Cd0=0.03, Cd1=0.0, Cd2=1.0,
                  note='low-Reynolds-number propeller section (Typical.py of the parameter sheets)')
SMALL_PROP_NAME = 'Small prop'
WING_AIRFOIL = 'Clark Y'
TAIL_AIRFOIL = 'NACA 0009'
STALL_MARGIN = 1.6
CL_MAX = 1.2
SM = 0.10
CRUISE_ALTITUDE = 120.0
LEG_KM = 10.0
LOITER_S = 300.0


CAN_HEIGHT = 20.0       # a size with a height above this [mm] is the can (outer) size of an outrunner
CAN_DENSITY = 2.9e-6    # kg per mm^3 of the can of an outrunner


def motor_mass(D, H):
    '''mass of a motor [kg] from the two numbers of its size [mm]: a stator (2807: 28 mm across, 7 mm high), or, when
    the height is above 20 mm, the can of an airplane outrunner (3536: 35 mm across, 36 mm long)'''
    if H > CAN_HEIGHT:
        return CAN_DENSITY * math.pi / 4 * D * D * H
    return 0.0065 + 7.2e-6 * D * D * H


def prop_mass(diameter, blades):
    '''mass of a propeller [kg] from its diameter [m] and blades'''
    return 0.0005 * (diameter / 0.0254) * blades


def esc_mass(motor):
    '''ESC with its wiring, for one motor of the mass given'''
    return 0.008 + 0.3 * motor


def battery_mass(cells, mah):
    '''(mass [kg], energy [Wh]) of a LiPo pack'''
    wh = cells * CELL_V * mah / 1000.0
    return wh / PACK_WH_KG, wh


def rpm_max(kv, cells):
    '''highest rotor speed under load [rpm]'''
    return kv * cells * CELL_V * KV_LOAD


def round_to(x, digits=4):
    '''x to so many significant digits (estimates are written short)'''
    if x == 0 or not math.isfinite(x):
        return float(x)
    return float('%.*g' % (digits, x))

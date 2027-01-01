'''
ADAPTS aerodynamics: START HERE.

This file is the guide to the Aerodynamics folder. It holds no calculation
code. Every function sits in a small file in one of the subfolders and is
imported here, or in BEM.py and RotorWake.py, under its old name, so
    import Aerodynamics as AE;   AE.WingAero(...),  AE.Airfoil(...)
    import BEM;                  BEM.Design(...),   BEM.Simulation(...)
    import RotorWake as RW;      RW.PrescribedWake(...)
work exactly as before the split. The four old files are kept unchanged in
Main/Legacy/aero_before_split.

Contents
    1. Folder map, in reading order
    2. Common: units, atmosphere
    3. Airfoil data
    4. Wing-like bodies               (the notes of the old Aerodynamics.py)
    5. Rotors and propellers, BEM     (the notes of the old BEM.py)
    6. Rotor wake                     (the notes of the old RotorWake.py)
    7. Momentum theory
    8. Adding a model

==============================================================================
1. Folder map, in reading order
==============================================================================
Entry files (import these):
  Aerodynamics.py          this guide; the airfoil and wing functions (AE.xxx)
  BEM.py                   the rotor functions (BEM.xxx)
  RotorWake.py             the rotor wake functions (RW.xxx)
  MomentumCode.py          momentum theory (actuator disk); a short file of
                           its own, not split

Common/                    shared helpers                       section 2
  Atmosphere.py            ISA
  Numerics.py              _trapz (trapezoid rule for every NumPy version)
Airfoil/                   section data, wings and rotors       section 3
  AirfoilModels.py         Airfoil, AirfoilTable, _polar_fit
  PolarFiles.py            LoadPolar, LoadPolars (XFOIL, XFLR5, CSV)
  AirfoilShapes.py         outlines: NacaShape, ReadShape (.dat files),
                           LibraryShape (the shape database), thickness, camber
  ShapeFit.py              an outline as the 18 numbers the network takes
  NeuralNetwork.py         NeuralFoil: Cl, Cd, Cm of an outline
  NeuralPolars.py          NeuralPolars (an outline -> polars), SuggestReynolds
  Data/                    the weights of NeuralFoil and the shape database
  SectionLookup.py       SectionCoefficients, SectionDrag, LiftSlope,
                           _section, CD_FLAT, Reynolds blending, post-stall,
                           ExtensionNote
Wing/                      wing-like bodies                     section 4
  Planform.py              Planform, Trapezoid
  ParasiteDrag.py          ParasiteDrag, BodyDrag
  LiftingLine.py           LiftingLine              method 'lifting_line'
  SemiEmpirical.py         SemiEmpirical            method 'semi_empirical'
  VortexLattice.py         VortexLattice            method 'vlm'
  NonlinearLiftingLine.py  nonlinear lifting line   method 'nonlinear_ll'
  WingAero.py              WingAero, SurfaceAero, and the method lists
                           METHODS, PLANFORM_METHODS, METHOD_LABELS, NONLINEAR
Rotor/                     blade element (momentum) theory      section 5
  BladeElements.py         blade geometry, blade element loads, tip loss
  DesignResults.py         results dict and printout of the design mode
  UniformInflow.py         UniformInflow            model 'uniform'
  BEMT.py                  NonUniformInflow         models 'bemt', 'bemt_tip'
  MomentumProfile.py       MomentumProfile, KAPPA   model 'momentum'
  WorkInProgress.py        WorkInProgress           model 'wip' (your slot)
  ModelNames.py            DESIGN_MODELS
  DesignMode.py            Design, DesignTrim
  InflowModels.py          INFLOW_MODELS, ManglerSquire, ManglerSquireLoadType,
                           PittPeters
  Simulation.py            Simulation (simulator mode, edgewise flight)
  SimulationBatch.py       SimulationBatch: the same rotor at many operating points at
                           once, for the forward-flight stability (Controls/)
  Gyroscopic.py            GyroscopicMoment
Wake/                      prescribed tip vortex wake           section 6
  TipVortex.py             TipVortexStrength, CoreRadius
  HoverFits.py             LandgrebeHover, KocurekTanglerHover
  PrescribedWake.py        PrescribedWake, Filaments, WAKE_MODELS
  InducedVelocity.py       BiotSavart, WakeVelocity, DiskInflow
  BVI.py                   BVIMap
  WakeTube.py              WakePath, InWake, TubeVelocity

Every function was moved word for word from the old single files; only the
file it sits in changed (the bug fixes since are listed in
Docs/Bug_Tracker.md). Each file starts with a short note on what it holds,
and the section banners of the old files (with their notes, such as
"WHAT IS THE SOURCE OF THIS") came along with the code.
Names with a leading _ are internal helpers. The entry files import them too,
so code that used them (AE._section, BEM._blade, ...) still works.

How the imports work: Main.py and Validation.py put this folder on sys.path,
so the subfolders are packages and the files import each other by folder,
e.g. "from Wing.Planform import Trapezoid". Run the entry files (python
BEM.py prints an example), not the files in the subfolders. Do not give a
file in another ADAPTS folder the name Common, Airfoil, Wing, Rotor or
Wake: it would hide the subfolder of the same name.

==============================================================================
2. Common: units, atmosphere
==============================================================================
All units are SI, except angles, which are given in degrees at the interface
(radians are used internally). The wake results are in units of the rotor
radius R (section 6). ISA (Common/Atmosphere.py) gives T, p, rho, mu and a
at the altitude h, 0 to 20000 m.

==============================================================================
3. Airfoil data
==============================================================================
An airfoil is a plain dict, made by
    Airfoil(...)       simple parameters: linear lift curve up to Cl_max,
                       drag polynomial Cd0 + Cd1 alpha + Cd2 alpha^2
    AirfoilTable(...)  tabulated polars at one or more Reynolds numbers
    LoadPolars(paths)  an AirfoilTable read from polar files
    NeuralPolars(xy, Re)  polars for AirfoilTable(polars=...) made from the
                       outline of the section (NacaShape, ReadShape,
                       LibraryShape) with the neural network NeuralFoil, which
                       was trained on XFOIL results. It is incompressible, and
                       it is only run to make the table: the solvers read the
                       table, as they read one from files
The wing and rotor code read it only through Airfoil/SectionLookup.py:
    SectionCoefficients(airfoil, alpha, Re)  Cl, Cd, Cm at any angle (a rotor
                                             blade in reverse flow sees up to
                                             180 deg)
    SectionDrag(airfoil, cl, Re)             profile drag at a lift coefficient
    LiftSlope, _section                      the linear properties (for a
                                             table: the line fitted to each
                                             polar)
A tabulated airfoil is interpolated in log(Re) between its polars. Past an
end of the table where the polar has no stall, the attached flow is
continued first (along the fitted lift line, up to an estimated stall;
the solvers say so in their log, ExtensionNote); past the stall it is
continued with the Viterna-Corrigan flat plate model (_beyond, marked
NEEDS VALIDATION). The full rules are in the docstring of AirfoilTable
(Airfoil/AirfoilModels.py).

==============================================================================
4. Wing-like bodies                       (Wing/; the old Aerodynamics.py notes)
==============================================================================
We will estimate the aerodynamics of wing like bodies here. Fuselage
aerodynamics will be added to this same module later.
All units are SI, except angles, which are given in degrees at the interface
(radians are used internally). Lift slopes are per radian.

Terminology for wing-like bodies (WingAero and the three methods):
S        = Wing area, both sides (reference area, projected planform)
b        = Wingspan, tip to tip (projected)
lmb      = Taper Ratio c_tip / c_root (linear taper)
AR       = Aspect Ratio = b^2 / S
sweep    = leading edge sweep [deg]. 0 gives the same planform as Wing() in
           WeightEstimate (straight leading edge)
dihedral = dihedral angle [deg]
twist    = tip twist relative to the root [deg], linear along the span
           (negative = washout)
alpha    = angle of attack of the root chord [deg]
V        = flight speed [m/s]
h        = altitude [m] (International Standard Atmosphere, see ISA)
airfoil  = section data from Airfoil() (simple parameters) or AirfoilTable()
           (tabulated polars, e.g. read from XFOIL / XFLR5 files with
           LoadPolars)

Coordinate frame (same as Wing in WeightEstimate): origin at the leading edge
of the root chord
-> Positive x is in chord direction (aft)
-> Positive y is along span (right)
-> Positive z is up

Methods (choose with method= in WingAero):
'lifting_line'   Prandtl lifting line (Glauert series). Straight wings with
                 taper and twist; sweep and dihedral are ignored.
'semi_empirical' DATCOM / Helmbold lift slope, Nita-Scholz span efficiency,
                 Schrenk lift distribution. Handles sweep, quick.
'vlm'            Vortex lattice (horseshoe vortices). Handles taper, twist,
                 sweep and dihedral.
'nonlinear_ll'   Nonlinear lifting line: the lifting line with the section
                 lift curve of the airfoil, solved at every angle of attack,
                 so sections stall (straight wings, like 'lifting_line').
The first three are linear in alpha (no stall model): CL_max is estimated
with the critical section method, the wing stalls when the local cl first
reaches the airfoil Cl_max somewhere along the span. The nonlinear lifting
line gives the lift curve through the stall and CL_max is its highest point.

Parasite drag (all methods): skin friction x form factor x wetted area
(Raymer build-up), see ParasiteDrag. A wing with a tabulated airfoil takes its
profile drag from the polars instead, strip by strip at the local cl and
Reynolds number (SectionDrag), so it changes with the angle of attack.

Compressibility: Prandtl-Glauert (lifting line, semi-empirical) and the
Goethert rule (vlm). Linear theory, only valid well below M = 0.7.

Every linear method returns the same "linear solution" dict; it is described
at the top of each file in Wing/.

==============================================================================
5. Rotors and propellers, BEM                 (Rotor/, entry file BEM.py; the
                                               old BEM.py notes)
==============================================================================
Blade element (momentum) theory for rotors and propellers.

Plan (from the original notes):
In BEM code I want 2 modes
1) Uniform Inflow
2) Momentum theory with tip loss
For design purposes the 1st one is enough, for detailed simulation the second.
We would also need a coordinate transformation. Keep in mind we have torque,
we need the gyroscopic moment, which allows us to work out angular
acceleration. Cyclic pitches are added too.
Two sets of outputs: Design mode and Simulator mode (simulator mode is only
for the advanced code).
    UniformInflow()    -> CT, CL, CM, CX, CY, CQ
    NonUniformInflow() -> CT, CL, CM, CX, CY, CQ
    Simulation()       -> C, lambda, beta
Cl, Cd, Cm of the airfoil will be arrays in alpha and Re, so really precise
data can be imported: either simple parameters (Aerodynamics.Airfoil) or
tabulated polars (Aerodynamics.AirfoilTable, e.g. from XFOIL files), looked
up at the angle of attack and Reynolds number of every blade station.
"BEM requires us to input the inflow": momentum theory (MomentumCode.py)
provides it -- one uniform value for UniformInflow, one per annulus (BEMT)
for NonUniformInflow, Glauert or Drees for the Simulation.

What is implemented
-------------------
Design mode (axial flow: hover, climb, propeller in forward flight)
    UniformInflow     blade element theory + one uniform momentum inflow
    NonUniformInflow  blade element momentum theory per annulus,
                      param = 1 momentum, 2 momentum + Prandtl tip loss
    MomentumProfile   momentum theory + profile power (closed form, no stall)
    WorkInProgress    the slot for your own model (runs MomentumProfile for now)
    Design            any of the above by model name (DESIGN_MODELS)
    DesignTrim        collective that gives a required thrust
Simulator mode (edgewise forward flight, first version)
    Simulation        cyclic pitch, blade flapping (time marched until
                      periodic), mean hub forces and moments; inflow over the
                      disk (INFLOW_MODELS): uniform (Glauert), Drees,
                      Pitt-Peters (static, with the hub moments) or
                      Mangler-Squire (ManglerSquire, PittPeters below)
    GyroscopicMoment  moment of the spinning rotor on a rotating airframe
Not yet: angular acceleration / full rotor dynamics, unsteady loads (N/rev
vibration), compressibility on the blades, swirl in the wake.

Terminology (SI units, angles in degrees at the interface):
W       = rotor speed [rad/s] (Omega)
theta   = collective pitch at the root cutout [deg]; in the simulator
          th = (theta0, theta1s, theta1c) adds cyclic pitch:
          theta(psi, r) = theta0 + theta1s sin(psi) + theta1c cos(psi)
                          + twist (r - rcut) / (R - rcut)
n       = number of radial stations (from rcut to R);  N = number of blades
airfoil = section data, Aerodynamics.Airfoil(...)
c       = chord at the root cutout [m];  tap = taper ratio c_tip / c_root
twist   = total linear twist from root cutout to tip [deg] (negative = washout)
R       = rotor radius [m];  rcut = root cutout radius [m]
V       = flight speed [m/s]: along the shaft in design mode (climb speed of
          a lift rotor, flight speed of a propeller), along the flight path
          in the simulator
rho, a_sound = air density [kg/m^3] and speed of sound [m/s] (Aerodynamics.ISA)

Coefficients use the disk area A = pi R^2 and the tip speed W R:
CT = T / (rho A (W R)^2),   CQ = CP = Q / (rho A (W R)^2 R)
CX, CY = in-plane hub forces (like CT), CL, CM = hub roll and pitch
moments (like CQ). In axial flow they are zero by symmetry.
Propeller coefficients are also returned: J = V / (n D),
kT = T / (rho n^2 D^4), kQ = Q / (rho n^2 D^5), kP = P / (rho n^3 D^5).

Shaft (hub) frame: z along the shaft (thrust direction), x aft
(downstream, azimuth psi = 0), y to the right. Blades turn counter-clockwise
seen from above, so the advancing side is psi = 90 deg (right).
Roll moment positive right side down, pitch moment positive nose up.

==============================================================================
6. Rotor wake                    (Wake/, entry file RotorWake.py; the old
                                  RotorWake.py notes)
==============================================================================
Crude rotor wake analysis (prescribed tip vortex wake).

The rotor wake is reduced to one rolled-up tip vortex per blade. Its path is
prescribed (not solved), its strength comes from the blade loading of the
BEM design point, and its velocity field comes from the Biot-Savart law.
That is enough to see where the wake goes, how close the vortices pass to
the blades, and what the wake hits on the airframe.

What is implemented
-------------------
TipVortexStrength  tip vortex circulation = peak bound circulation of the
                   blade, from the BEM thrust distribution (Kutta-Joukowski)
CoreRadius         viscous core growth with wake age (Squire / Lamb-Oseen
                   with an eddy viscosity factor, Bhagwat & Leishman)
LandgrebeHover     Landgrebe's prescribed hover tip vortex: radial
                   contraction and axial descent against wake age
KocurekTanglerHover
                   Kocurek and Tangler's hover fit (same form, other
                   constants, with the blade number in it)
PrescribedWake     the tip vortex path in hover, climb and edgewise flight,
                   by one of three models (WAKE_MODELS): Landgrebe or
                   Kocurek-Tangler, scaled by the momentum induced inflow
                   lam_i / lam_h and convected by the freestream (descent
                   -lam_fs per radian, aft drift mu per radian), or the
                   momentum helix (the vortex on the edge of the ideal
                   slipstream of momentum theory, no fit)
Filaments          the tip vortex polylines of every blade at one instant
BiotSavart         induced velocity of straight vortex segments (Vatistas
                   n = 2 core, so it stays finite near a vortex)
DiskInflow         wake induced inflow over the rotor disk (to compare with
                   the BEM / momentum inflow)
BVIMap             blade-vortex crossings over one revolution: where a blade
                   passes over an older tip vortex, the miss distance and the
                   crossing angle (parallel + close = strong BVI noise)
InWake, TubeVelocity
                   is a point inside the wake tube, and the (momentum
                   theory) induced velocity there; used for airframe
                   interactions

Why it is crude
---------------
* the path is prescribed (Landgrebe fit for hover, simply scaled for climb
  and forward flight); no free-wake distortion, no wake roll-up of the inner
  blade vortex sheet, no root vortex, no bound vortex
* one tip vortex strength for the whole revolution (axial design point
  loading, also used in edgewise flight), no blade flapping (the tip path
  plane is the shaft plane), no ground effect
* only the tip vortex induces the disk inflow, with the peak bound
  circulation: when the loading peaks well inboard (strongly twisted
  propellers) the missing inboard vortex sheet makes it over-predict the
  inflow; DiskInflow reports the ratio to momentum theory as a check
* the far wake is truncated after a number of turns (Biot-Savart) or followed
  analytically (wake tube checks)

Units and frames
----------------
Hub frame as in BEM.py: z along the shaft (thrust), x aft (psi = 0), y right;
blades turn counter-clockwise seen from above (psi from +x towards +y).
Lengths in the wake results are in R (x/R, z/R) unless the name says [m].
Wake age zeta = psi_w [rad] is the rotor angle turned since the vortex left
the blade tip (time = zeta / W). Circulation Gamma_hat = Gamma / (W R^2),
velocities in units of the tip speed W R (lam = v / (W R), positive down).

==============================================================================
7. Momentum theory                                          (MomentumCode.py)
==============================================================================
MomentumCode.py (not split, it is short) is the actuator disk theory that
gives the rotor code its inflow: HoverInflow, AxialInflow (hover, climb,
descent with the vortex ring fit), ForwardInflow (Glauert), MomentumPower,
FigureOfMerit, IdealHoverPower and FroudeEfficiency. Its terminology (CT, CP,
lam, lam_c, lam_i, mu, kappa, sigma) is at the top of that file.

==============================================================================
8. Adding a model
==============================================================================
Main.py and the GUI read their model choices from the lists named below, so
a model added to its list shows up there.
Wing method         write it in a new file in Wing/ (same inputs and the
                    same "linear solution" dict as LiftingLine.py), add it to
                    PLANFORM_METHODS and METHOD_LABELS (and METHODS for the
                    single-trapezoid call) in Wing/WingAero.py, and import it
                    in this file.
Rotor design model  write it in Rotor/WorkInProgress.py (the slot, model key
                    'wip'), or in a new file in Rotor/: then add its key to
                    DESIGN_MODELS (Rotor/ModelNames.py) and a branch to Design
                    (Rotor/DesignMode.py), and import it in BEM.py.
Simulator inflow    add it to Rotor/InflowModels.py and to INFLOW_MODELS
                    there, and its case to induced() and skew() inside
                    Simulation (Rotor/Simulation.py).
Wake model          add its key to WAKE_MODELS and its path to _path, both in
                    Wake/PrescribedWake.py.
'''
import numpy as np

# Common/
from Common.Atmosphere import ISA
from Common.Numerics import _trapz

# Airfoil/
from Airfoil.AirfoilModels import Airfoil, _extensions, _polar_fit, AirfoilTable
from Airfoil.PolarFiles import (_NUMBER, _COLUMNS, _UNIT, _split, _header_key, _reynolds_from_name,
                                LoadPolar, LoadPolars)
from Airfoil.AirfoilShapes import (NacaShape, ReadShape, ShapeNames, LibraryShape, NormaliseShape,
                                   ShapeProperties)
from Airfoil.ShapeFit import KulfanFit, KulfanShape, FitError
from Airfoil.NeuralNetwork import NeuralFoil
from Airfoil.NeuralPolars import CONF_MIN, NeuralPolars, SuggestReynolds, _first_stall
from Airfoil.SectionLookup import (CD_FLAT, _re_weights, _re_blend, _table_fit, _beyond, _polar_eval,
                                   ExtensionNote, _section, LiftSlope, SectionDrag, SectionCoefficients)

# Wing/
from Wing.Planform import Planform, Trapezoid, _section_tan_d
from Wing.ParasiteDrag import ParasiteDrag, BodyDrag
from Wing.LiftingLine import _lifting_line, LiftingLine
from Wing.SemiEmpirical import _semi_empirical, SemiEmpirical
from Wing.VortexLattice import _segment, _with_breaks, _vortex_lattice, VortexLattice
from Wing.NonlinearLiftingLine import _nonlinear_lifting_line, _curve_peak
from Wing.WingAero import (METHODS, PLANFORM_METHODS, METHOD_LABELS, NONLINEAR,
                           _span_mean, WingAero, SurfaceAero)


if __name__ == '__main__':
    # Example: the WeightEstimate wing (S = 3 m^2, b = 5 m, lmb = 0.5) at
    # 20 m/s, 500 m, slightly cambered airfoil, with every method
    foil = Airfoil(alpha_L0=-2.0, Cm0=-0.05, Cl_max=1.4)
    for m in METHODS:
        WingAero(S=3.0, b=5.0, lmb=0.5, alpha=np.arange(-4.0, 14.0, 2.0),
                 V=20.0, h=500.0, airfoil=foil, method=m, verbose=True)
        print()

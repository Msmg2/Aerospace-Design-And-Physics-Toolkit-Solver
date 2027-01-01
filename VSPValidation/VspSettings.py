'''
Settings of the validation against OpenVSP: where OpenVSP is, how its flow
solver VSPAERO is run, and the limits a comparison is judged by.

Overview in VSPValidation.py.
'''
import os

HERE = os.path.dirname(os.path.abspath(__file__))
MAIN = os.path.dirname(HERE)
RESULTS = os.path.join(HERE, 'results')                    # the stored results (JSON), one file per stage
TEX = os.path.join(os.path.dirname(MAIN), 'Documentation', 'tex')

# the folder of OpenVSP; the environment variable ADAPTS_OPENVSP replaces it.
# Not 3.51: its Parasite Drag tool was rewritten in 3.55.
OPENVSP = os.environ.get('ADAPTS_OPENVSP',
                         os.path.join(os.path.expanduser('~'), 'Desktop', 'OpenVSP-3.57.1-win64'))

# When a result of VSPAERO counts. ADAPTS plays no part in these two rules.
# Lift: its coefficients depend on the size of the model, which they should not. Every
# case is scaled to two spans and its lift counts only when the two agree (SETTLED).
# Too small a model is wrong by some per cent; from a span of about 60 the lift repeats to
# 0.001 %, so the limit is tight: at 0.1 %, two wrong sizes can agree by chance. The
# lift is the one from the wake, which stays steady where the next rule fails.
# Loads: the force on the strip at the tip is sometimes far too large (up to 45 %).
# VSPAERO's lift from the surface is then above its lift from the wake; otherwise it is
# equal or a little below, by the same amount at every size: up to 0.1 % without camber,
# 0.2 % on a short wing with a NACA 42xx section. The loads along the span, the aerodynamic centre and the
# moment are taken only from a run within CLEAN that has the settled lift (SAME). More
# spans are tried until both rules are met.
SPANS = (60.0, 90.0)                                       # tip to tip, in model units
MORE_SPANS = (40.0, 28.0, 130.0, 75.0, 110.0)
SETTLED = 1e-4                                             # relative, lift slope and lift at zero angle
SAME = 1e-3                                                # the same, for the run whose loads are taken
CLEAN = (-2.5e-3, 2e-4)                                    # lift slope from the surface over that from the wake, less 1

# Stage 3: when a stability run counts (AircraftRun.clean, StabilityStage.settle).
# The runs fall into two groups. With the fault at the tip strip the lift of the surface is
# above that of the wake by 0.8 % or more, and the roll damping is 7 to 8 % too large;
# without it the surface lies between 1.3 % below and 0.64 % above, and the derivatives
# repeat from size to size. CLEAN_STABILITY lies between the groups (for alpha and for the
# pitch rate). A derivative that has to be zero by symmetry has to be small. Then two model
# sizes have to give the same derivatives (a part of the largest one of its kind: lift,
# pitch, side force, roll, yaw); of several such pairs the closest is taken. The lift and
# the side force with sideslip are those of the wake, which the fault does not reach.
STABILITY_SPANS = (125.0, 150.0)
MORE_STABILITY_SPANS = (200.0, 100.0, 80.0)
CLEAN_STABILITY = (-1.5e-2, 7e-3)
ZERO = 1e-2
REPEATS = 3e-2
# By symmetry the induced drag cannot change with sideslip. In some runs it does: a strip of the
# wing has a false chordwise force, which moves the yaw with sideslip as well, by about half as much: up
# to 0.005 (of 0.018) was seen. There is no gap between good and bad runs; DRAG_BETA allows about 3 % of the
# yaw. The fault stays at the same angle of attack for every size, so the case is then run at angles
# around its own (AngleSweep.py): (change of the angle [deg], model span), one set after the other. Of
# these runs at least ANGLES_WANTED have to be clean, with some on both sides.
DRAG_BETA = 1e-3
ANGLE_RUNS = ((-1.0, 125.0), (-0.5, 150.0), (0.0, 125.0), (0.0, 150.0), (0.5, 125.0), (1.0, 150.0))
MORE_ANGLE_RUNS = (((-1.25, 150.0), (-0.75, 125.0), (-0.25, 150.0), (0.25, 125.0), (0.75, 150.0), (1.25, 125.0)),
                   ((-1.0, 200.0), (-0.5, 200.0), (0.0, 200.0), (0.5, 200.0), (1.0, 200.0)))
ANGLES_WANTED = 4
# Stage 4 (20 chordwise panels): the first two sizes and the others, for surfaces without
# and with camber. On cambered wings the fault at the tip strip is there at the large sizes.
CONTROL_SPANS = (125.0, 150.0, 60.0, 40.0, 50.0, 100.0)
CONTROL_SPANS_CAMBER = (60.0, 40.0, 50.0, 80.0, 100.0, 125.0)
# The induced drag from the surface has to be that from the wake, within 20 % and 0.0005: on
# some meshes a strip has a false chordwise force, which the lift does not show. The yaw of the ailerons is
# made of such forces.
CLEAN_DRAG = (0.2, 5e-4)
# Ailerons have no force in the wake to compare with. A lift slope of the surface further below that of the wake
# than this goes with a roll 13 to 20 % too small (seen with 16 panels).
CLEAN_AILERONS = -6e-3
CONTROL_REPEATS = 2e-2                                     # Stage 4: how well two sizes have to agree (relative); each control's own lift has to be within CLEAN_STABILITY
LOAD_SPANS = (100.0, 150.0, 60.0, 200.0, 125.0, 80.0)       # for the loads of every surface: tried in turn until one is clean

# Stage 6, propellers and rotors in VSPAERO's steady mode, where the air turns and the blades stand still (RotorRun.py).
# A wake node is 18 deg of turn whatever is asked for, so their number is the length of the wake: NODES[1] are
# 6.4 turns; twice as many change the thrust by 0.4 %. Many strips and a long wake at once take 3 GB of memory, so their
# effects are found one by one: with STRIPS[0] and NODES[0] at the two sizes, which have to give the same thrust within
# ROTOR_SETTLED; with STRIPS[1], extended to infinitely many strips (the error falls as 1 / strips); and with NODES[1].
# The last wake iteration has to change the thrust by less than ROTOR_STILL. The chord takes 8 panels or more, a multiple of 4: OpenVSP makes no others on a blade.
ROTOR_SPANS = (60.0, 90.0)                                 # diameter in model units
ROTOR_STRIPS = (12, 24)
ROTOR_PANELS = 8
ROTOR_NODES = (64, 128)
ROTOR_ITERATIONS = {'propeller': 10, 'rotor': 20, 'measured': 20}
ROTOR_SETTLED = 5e-3
ROTOR_STILL = 5e-3
ROTOR_TIMEOUT = 1500                                       # [s] per run

# Stage 2: when a measured area, CG, mass or moment of inertia counts (two meshes, DragMassStage.py)
MEASURED = 2e-3

CONVERGENCE = 0.01                                         # GMRES and nonlinear factors (OpenVSP's default is 1)
ALPHAS = (-2.0, 2.0)                                       # [deg] the two angles of every run, from the zero-lift angle of the airfoil
THREADS = 1                                                # per VSPAERO run
# The computer has to stay usable (VspGuard.py): not more than WORKERS runs at a time, of low priority, and a run starts
# only when FREE_MEMORY stays free for other programs and all runs together ask for less than MEMORY_BUDGET.
WORKERS = max(1, min(4, (os.cpu_count() or 4) - 2))
FREE_MEMORY = 4.0                                          # [GB]
MEMORY_BUDGET = 5.0                                        # [GB]
MEMORY = 0.5                                               # [GB] a run asks for, unless it says otherwise (RotorRun.memory)
PATIENCE = 600                                             # [s] to wait for free memory before giving up
TIMEOUT = 400                                              # [s] per run

LIMIT = 0.01                                               # 1 %: above it a comparison of the same method fails
SHAPE = 0.005                                              # largest error of the wing OpenVSP built, part of the root chord

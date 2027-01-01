'''
Explanations of the inputs of the ADAPTS GUI, and the small ⓘ buttons
that show them.

InfoButton(parent, title, text)   a small ⓘ next to an input. Hover over it to
                                  read the explanation; click it to keep the
                                  explanation open (a click anywhere else,
                                  scrolling, another tab or Esc closes it).
info(parent, label, text=None)    an InfoButton with the explanation HELP[label]
                                  (or text); None when there is none
labelled(parent, label, ...)      a frame with the label and its ⓘ side by side
                                  (for the headings above table entries)
HELP                              {input label exactly as the GUI shows it:
                                   explanation}
ROLE_HELP, SCOPE_HELP, PART_HELP, SECTION_HELP, ARM_HELP, POINT_MASS_HELP,
LOADING_CASE_HELP, SEGMENT_HELP, MATERIAL_HELP, SOLVER_COLUMN_HELP
                                  explanations of inputs whose label alone
                                  does not say which one is meant
missing(*specs)                   the labels of field lists that have no
                                  explanation (for a check after adding inputs)

To explain a new input of a *_FIELDS list in GUI_Design.py, GUI_Performance.py, GUI_Sizing.py or GUI_Resize.py, add its label to
HELP; FieldGroup puts the ⓘ next to it.
'''
import tkinter as tk
from tkinter import ttk
from tkinter import font as tkfont

ICON = 'ⓘ'
COLOUR, HOVER = '#1a6fc4', '#0a3f7a'           # the ⓘ, and while the pointer is on it
TIP_BG, TIP_EDGE = '#fffdf0', '#b9a65e'        # the explanation window
DELAY = 300                                    # ms of hovering before the explanation opens


# ------------------------------------------------------------------------------
# Explanations
# ------------------------------------------------------------------------------
_SPEC_SUFFIX = ('\n\nChoose a material of this design (Materials tab) to use its density, or '
                '"Own density" and type the density [kg/m³] in the box.')

HELP = {
    # --- toolbar and component list --------------------------------------------
    'Design type':
        'Chooses the main body of the aircraft.\n\n'
        '• Fixed Wing: a fuselage (a body of revolution) is the main body.\n'
        '• Quadcopter / multicopter: a multicopter frame (hub plates and arms) is the main '
        'body instead, and rotor groups can be placed at its arm tips.\n\n'
        'The surfaces, bodies and rotor groups are kept either way.',
    'Add component':
        'Type of component the Add... button creates.\n\n'
        '• Wing-like surface: main wing, horizontal or vertical tail, or any other lifting '
        'surface. One side is described; Symmetric adds the other.\n'
        '• Rotor group: one or more identical lift rotors or propellers.\n'
        '• Body of revolution: a boom, pod or nacelle, built like the fuselage.\n'
        '• Ducted fan group: one or more identical electric ducted fans (EDFs), for lift or '
        'propulsion. The weight, the drawings, the aerodynamics (duct drag), the mission, the performance '
        'and Results → Ducted fans use them; the stability, hover and forward-flight analyses not yet.',

    # --- general card of a component -------------------------------------------
    'Include in the analyses':
        'Untick to leave this component out of every analysis (weight, aerodynamics, rotors, '
        'wake, mission) without deleting it. It stays in the list, greyed out, and can be '
        'switched back on at any time.',
    'Symmetric (mirror image about the centre plane)':
        'Adds a mirror image of the component on the other side of the centre plane '
        '(y → −y), so a pair is built from one side.\n\n'
        'Describe the right-hand side (positive y). A component that lies on the centre '
        'plane, such as a fin at y = 0, is not doubled. The mirror image counts in the weight, '
        'the aerodynamics and the number of rotors.',
    'Position relative to':
        'The axes the position and rotation numbers are given in.\n\n'
        '• Aircraft frame (absolute): origin at the nose tip, x aft, y right, z up.\n'
        '• Main body or another component: this component is attached to it. Its position is '
        'measured in the parent\'s axes and it moves and turns with the parent.\n\n'
        'Changing the parent keeps the component where it is; the numbers are converted.',

    # --- position and rotation --------------------------------------------------
    'x [m]':
        'Position of the component\'s reference point along x: aft, measured from the nose '
        'tip of the aircraft.\n\n'
        'Reference point: the root leading edge of a wing-like surface, the nose tip of a '
        'body, the hub centre of the multicopter frame. For a component placed on a parent, '
        'x is measured in the parent\'s axes.',
    'y [m]':
        'Position along y: to the right, seen from behind.\n\n'
        'For a symmetric component give the right-hand side (y ≥ 0); the mirror image is '
        'placed at −y.',
    'z [m]':
        'Position along z: up. For example, a high wing sits at positive z, a low wing at '
        'negative z relative to the fuselage axis.',
    'X rotation [deg]':
        'Rotation about the x axis (roll).\n\n'
        '90° stands a wing-like surface upright: this is how a vertical fin is made. For a '
        'rotor group it tilts the thrust axis sideways.',
    'Y rotation [deg]':
        'Rotation about the y axis (pitch), positive nose up.\n\n'
        'For a wing-like surface this is the incidence: the angle between the root chord and '
        'the aircraft x axis. For a rotor group, −90° turns the thrust from up to forward '
        '(a propeller).',
    'Z rotation [deg]':
        'Rotation about the z axis (yaw): turns the component in plan view, as for toe-in. '
        'Seldom needed for a surface. For a tilted rotor group it turns the thrust to the '
        'left or right.',

    # --- wing-like surface: planform ---------------------------------------------
    'Span, one side [m]':
        'Span of the first section of one side, measured in plan view from the root to the '
        'section tip (dihedral does not change it).\n\n'
        'A symmetric wing spans twice this, plus any added sections.',
    'Root chord [m]':
        'Chord (leading edge to trailing edge) at the root of the surface, where it is '
        'attached: the position given in its Position card.',
    'Tip chord [m]':
        'Chord at the tip of the first section. Taper ratio = tip chord / root chord. The '
        'next added section starts with this chord.',
    'Ribs':
        'Number of ribs in the first section, evenly spaced, both end ribs included.\n\n'
        'Each rib is a plate shaped like the airfoil (area ≈ 0.08 × chord²) with the rib '
        'thickness of the structure; the ribs add to the structure weight.',
    'LE sweep [deg]':
        'Sweep angle of the leading edge, positive backwards (tip further aft than the '
        'root).\n\n'
        'The lifting line methods ignore sweep; the vortex lattice and semi-empirical '
        'methods use it.',
    'Dihedral [deg]':
        'Angle of the surface seen from the front, positive tip up. The tip rises by '
        'span × tan(dihedral). Dihedral adds roll stability.\n\n'
        'The vortex lattice and semi-empirical methods use it (it lowers the lift slope a '
        'little); the lifting line methods ignore it.',
    'Tip twist [deg]':
        'Twist of the tip chord relative to the root chord, varying linearly between them. '
        'Positive is leading edge up.\n\n'
        'Negative twist (washout, typically −1° to −4°) lowers the angle at the tip, so the '
        'tip stalls after the root and the lift distribution gets closer to elliptic.',

    # --- wing-like surface: structure --------------------------------------------
    'Own structure (otherwise the default structure is used)':
        'Tick to give this surface its own skin, rib, strut and beam sizes and materials.\n\n'
        'Unticked, it uses the "default structure" entry of the component list, which every '
        'surface without its own structure shares.',
    'Skin thickness [m]':
        'Thickness of the outer skin (for example 0.001 = 1 mm).\n\n'
        'Skin mass = skin area × thickness × skin density. A wing-like surface wraps its '
        'airfoil perimeter (perimeter / chord × chord) along the span; a body is covered '
        'over its whole surface of revolution.',
    'Perimeter / chord':
        'Length of the airfoil outline (all the way round) divided by the chord. The skin '
        'wraps this length at every section: skin area = perimeter / chord × planform '
        'area.\n\n'
        'About 2.0 for a very thin airfoil, 2.05 to 2.1 for a 10 to 15 % thick one.',
    'Rib thickness [m]':
        'Thickness of each rib plate. Rib mass = rib area (≈ 0.08 × chord²) × thickness × '
        'rib density, for every rib.',
    'Strut side [m]':
        'Side of the spanwise strut: a solid square bar that runs the full span at '
        'mid-chord.\n\n'
        'Strut mass = side² × span × strut density (0.005 = a 5 × 5 mm bar).',
    'Beam area / chord²':
        'Material cross-section area of the main spar (support beam) divided by the local '
        'chord squared. The beam runs the full span at 35 % of the chord, and its area '
        'follows the chord².\n\n'
        'Example: 0.001 with a 0.3 m chord gives 90 mm² of material (a tube or an I-section, '
        'not a solid beam).',

    # --- airfoil ---------------------------------------------------------------------
    'Airfoil':
        'Airfoil section of this surface or rotor blade.\n\n'
        '• An airfoil of this design: added and edited in the Airfoils tab. Every component '
        'that uses it follows a change there.\n'
        '• Own parameters: simple parameters typed here, for this component only.',
    'Lift slope a0 [1/rad]':
        'Lift curve slope dCl/dα of the 2-D section, per radian.\n\n'
        'Thin airfoil theory gives 2π ≈ 6.28; real sections have 5.7 to 6.3 (5.73 = 0.1 per '
        'degree). Lower at low Reynolds numbers.',
    'Zero-lift angle [deg]':
        'Angle of attack at which the section gives no lift.\n\n'
        '0 for a symmetric airfoil, negative for a cambered one (about −1° for every 1 % of '
        'camber; −2° to −4° is typical).',
    'Cm0 (quarter chord)':
        'Pitching moment coefficient of the section about its quarter chord, nearly '
        'constant with angle of attack.\n\n'
        '0 for a symmetric airfoil, negative (nose down) for positive camber: −0.03 to '
        '−0.1 is typical. Used for the pitching moment of the surfaces.',
    'Cl_max':
        'Maximum lift coefficient of the 2-D section: where it stalls.\n\n'
        'Used to flag stall, and as the lift limit of the nonlinear lifting line and of the '
        'rotor blade sections. 1.2 to 1.6 is typical at small-aircraft Reynolds numbers.',
    'Thickness t/c':
        'Maximum thickness of the airfoil divided by its chord (0.12 = 12 %).\n\n'
        'Used for the parasite drag: the form factor (thicker = more pressure drag) and the '
        'wetted area.',
    'Max thickness at x/c':
        'Where the maximum thickness is, as a fraction of the chord from the leading edge '
        '(0.3 = 30 %). Used in the form factor of the parasite drag: '
        'FF = 1 + 0.6 / (x/c) · t/c + 100 (t/c)⁴.',
    'Cd0 (rotors)':
        'Section drag coefficient at zero angle of attack, in the drag polynomial '
        'Cd = Cd0 + Cd1·α + Cd2·α² (α in radians). Typically 0.008 to 0.012.\n\n'
        'Only rotor blades use Cd0, Cd1 and Cd2. Wing-like surfaces get their drag from the '
        'parasite drag build-up (skin friction × form factor).',
    'Cd1 [1/rad] (rotors)':
        'Linear term of the section drag polynomial Cd = Cd0 + Cd1·α + Cd2·α² (α in '
        'radians). It moves the minimum drag away from α = 0 (cambered sections); often '
        '0.\n\nRotor blades only.',
    'Cd2 [1/rad²] (rotors)':
        'Quadratic term of the section drag polynomial Cd = Cd0 + Cd1·α + Cd2·α² (α in '
        'radians): how quickly the profile drag grows with angle of attack. Typically 0.3 '
        'to 1.0.\n\nRotor blades only.',
    'Cd0':
        'Section drag coefficient of the blade at zero angle of attack, in the drag '
        'polynomial Cd = Cd0 + Cd1·α + Cd2·α² (α in radians). Typically 0.008 to 0.012. '
        'Sets most of the profile power.',
    'Cd1 [1/rad]':
        'Linear term of the blade section drag polynomial Cd = Cd0 + Cd1·α + Cd2·α² (α in '
        'radians). Moves the minimum drag away from α = 0; often 0.',
    'Cd2 [1/rad²]':
        'Quadratic term of the blade section drag polynomial Cd = Cd0 + Cd1·α + Cd2·α² (α in '
        'radians): how quickly the profile drag grows with angle of attack. Typically 0.3 to '
        '1.0.',
    'Note':
        'Free text kept with the airfoil (source, Reynolds number, ...). Not used in any '
        'calculation.',

    # --- polars made with NeuralFoil -----------------------------------------------------
    'NACA code':
        'A four-digit (2412) or five-digit (23012, with reflex 23112) NACA section. Its shape is '
        'calculated from the code.\n\n'
        '2412: 2 % camber at 40 % of the chord, 12 % thick. 23012: camber for a design lift '
        'coefficient of 0.3 with its highest point at 15 % of the chord, 12 % thick.',
    'Coordinate file':
        'A text file with the outline of the section, one "x y" pair per line, as downloaded from '
        'airfoiltools or the UIUC site (.dat).\n\n'
        'Both usual orders are read: once around from the trailing edge (Selig), or the upper and '
        'then the lower surface from the nose (Lednicer). The chord may have any length. The '
        'coordinates are stored in the design.',
    'Shape database':
        'About 2,200 airfoils that come with ADAPTS (from AeroSandbox; most of them are from the '
        'UIUC Airfoil Coordinates Database).\n\n'
        'Type a part of the name or of the title to search, then select a line.',
    'Reynolds numbers':
        'One polar is made for each. Write them as 200000, 2e5 or 200k, separated by commas.\n\n'
        'The solvers interpolate between the polars and use the nearest one outside them, so the '
        'list should cover what the sections of the design see: V × chord / ν for a surface, blade '
        'speed × chord / ν for a rotor.',
    'First angle [deg]':
        'Lowest angle of attack of the polars. The table can start later: where NeuralFoil is not '
        'confident enough, or beyond the negative stall. −15° suits most sections.',
    'Last angle [deg]':
        'Highest angle of attack of the polars. The table can end earlier: where NeuralFoil is not '
        'confident enough, or where the lift past the stall is back at its highest value. Beyond '
        'the table the solvers use their post-stall model. 20° suits most sections.',
    'Angle step [deg]':
        'Distance between the angles of attack of the polars. 0.5° is fine enough for the stall '
        'to show.',
    'Lowest confidence':
        'NeuralFoil says for every point how confident it is, from 0 to 1. Both ends of a polar '
        'are cut back to the first point that reaches this value. A lower value in between is '
        'kept, and you are told.\n\n'
        'Low values are usual around the stall of thin sections and for odd shapes.',
    'Ncrit':
        'How much a disturbance in the boundary layer grows before the flow turns turbulent '
        '(as in XFOIL).\n\n'
        '9: average wind tunnel, the usual choice. 11 to 14: sailplane in calm air. 4 to 8: '
        'disturbed air, such as behind a propeller or in a turbulent tunnel.',
    'Trip, upper surface at x/c':
        'Where the flow on the upper surface turns turbulent at the latest, as a fraction of the '
        'chord from the nose: a trip strip, a joint or a rough surface. 1 = nothing forces it.',
    'Trip, lower surface at x/c':
        'Where the flow on the lower surface turns turbulent at the latest, as a fraction of the '
        'chord from the nose: a trip strip, a joint or a rough surface. 1 = nothing forces it.',

    # --- body of revolution (fuselage, booms, pods) ------------------------------------
    'Length L [m]':
        'Overall length of the body, from the nose tip to the tail end.\n\n'
        'Shape: a nose (length Ln) that grows to the diameter D, a cylinder, and a tail cone '
        '(length Lt) that shrinks to the tail end diameter. Ln + Lt must not exceed L.',
    'Max diameter D [m]':
        'Diameter of the cylindrical middle part: the widest part of the body. Sets the '
        'wetted area, the skin and frame mass and the drag.',
    'Nose length Ln [m]':
        'Length of the nose, from the tip to where the body reaches its full diameter D. '
        'Must be larger than 0; its shape is set by Nose shape.',
    'Tail cone length Lt [m]':
        'Length of the tapering tail cone at the back, which ends at the tail end diameter. '
        '0 = no tail cone (the cylinder ends bluntly).',
    'Tail end dia. / D':
        'Diameter at the very end of the tail cone, as a fraction of D. 0 = a pointed tail, '
        '1 = no taper. 0.1 to 0.3 is typical where a tail boom or a pusher motor sits.',
    'Nose shape':
        'Profile of the nose.\n\n'
        '• parabolic: rounded, like most streamlined fuselages.\n'
        '• conical: a straight-sided cone.',
    'Frames N':
        'Number of ring frames (bulkheads) spaced along the body. They hold the shape of the '
        'skin and carry loads into it.',
    'Frame thickness [m]':
        'Thickness of each frame measured along the body axis: the width of the ring.',
    'Frame depth [m]':
        'Radial depth of each frame ring, from the skin inwards. A depth equal to or larger '
        'than the local radius makes the frame a full, solid bulkhead (a disc).',
    'Longerons':
        'Number of longerons: identical stringers that run the length of the body, evenly '
        'spaced around it (a single one sits on top). 0 = none.',
    'Longeron area [m²]':
        'Material cross-section area of one longeron (a 6 × 6 mm square bar = 3.6e-5 m²). '
        'Longeron mass = area × length × density.',

    # --- rotor group -----------------------------------------------------------------------
    'Hub positions':
        'Where the rotor hubs are (where the thrust acts), as x, y, z triplets separated by '
        'semicolons, for example\n    0.5, 0.9, 0.2;  2.0, 0.9, 0.2\n\n'
        'In the aircraft frame (x aft from the nose tip, y right, z up), or in the parent\'s '
        'axes for a group placed on a parent. With Symmetric ticked, list one side only: '
        'every rotor off the centre plane gets a mirror image. The group has one rotor per '
        'position (and per mirror image).',
    'Radius R [m]':
        'Rotor radius: from the hub axis to the blade tip. Disc area = πR².\n\n'
        'A larger radius means a lower disc loading (thrust / area) and less induced power '
        'in hover.',
    'Root cutout [m]':
        'Radius where the lifting part of the blade starts. Inside it are the hub and the '
        'blade root, which give no lift. Must be at least 0 and less than R; typically 10 '
        'to 25 % of R.',
    'Blades N':
        'Number of blades on each rotor. Solidity σ = N × chord / (π R) is the fraction of '
        'the disc covered by blades.',
    'Chord at root cutout [m]':
        'Blade chord at the root cutout. The chord changes linearly to chord × taper at the '
        'tip.',
    'Taper c_tip/c_root':
        'Tip chord divided by the chord at the root cutout. 1 = a rectangular blade; less '
        'than 1 = a blade that narrows towards the tip.',
    'Twist root to tip [deg]':
        'Total blade twist from the root cutout to the tip, varying linearly and added to '
        'the collective.\n\n'
        'Negative (washout): the tip has less pitch than the root, which evens out the '
        'inflow over the disc. About −8° to −15° for lift rotors; propellers have much more.',
    'Speed [rpm]':
        'Rotational speed of the rotors. Tip speed = rpm × 2π / 60 × R; keep the tip Mach '
        'number below about 0.6 to 0.7 for noise and compressibility.',
    'Collective at root [deg]':
        'Blade pitch at the root cutout; the twist is added from there to the tip.\n\n'
        'Propellers fly at this pitch in design mode. Lift rotors use it only when "Trim '
        'lift rotors to the weight" (Flight & analysis) is off; otherwise their collective '
        'is found so that they carry the weight.',
    'Mass each, with motor [kg]':
        'Mass of one rotor including its motor and hub. Multiplied by the number of rotors '
        'in the group and added to the weight at the hub positions.',

    # --- ducted fan group (Propulsion/EDF.py) -----------------------------------------------
    'Fan positions':
        'Where the fans are: the middle of each duct, as x, y, z triplets separated by '
        'semicolons, for example\n    1.8, 0.21, 0.05\n\n'
        'In the aircraft frame (x aft from the nose tip, y right, z up), or in the parent\'s '
        'axes for a group placed on a parent. With Symmetric ticked, list one side only: every '
        'fan off the centre plane gets a mirror image. The group has one fan per position (and '
        'per mirror image). The thrust axis is set by the rotation above.',
    'Tip diameter D [m]':
        'Diameter of the fan at the blade tips (the inside of the duct at the fan). A 90 mm fan '
        'is 0.09. With the hub-to-tip ratio it gives the fan (annulus) area A = π D²/4 (1 − hub²).',
    'Hub-to-tip ratio':
        'Hub diameter divided by the tip diameter, at least 0 and below 1. Typical EDFs: 0.35 to '
        '0.5. The blade speed U is taken at the rms radius, the radius that halves the annulus.',
    'Exit area / fan area ε':
        'Area of the jet at the exit of the duct divided by the fan (annulus) area, ε = Ae / A. '
        '1 = the duct keeps its area behind the fan. Below 1 a nozzle speeds the jet up (better '
        'at high speed); above 1 a diffuser slows it (more static thrust for the power).',
    'Duct length [m]':
        'Length of the duct, centred on the fan. Used only to draw the duct; its drag is not '
        'included yet.',
    'Duct loss K':
        'Total pressure lost in the duct (inlet, struts, stator, walls) divided by the dynamic '
        'pressure at the fan, ½ ρ Vx². Good EDFs: 0.15 to 0.30; a sharp, separated inlet lip '
        'alone can cost 0.3 or more. 0 = no losses in the duct.',
    'Fan speed [rpm]':
        'Rotational speed of the fan. Fixed pitch: the rpm is the throttle. φ and ψ below are the '
        'fan at rest at this speed; Results → Ducted fans runs every fan at this speed. Tip Mach '
        'number = blade tip speed / speed of sound; the model leaves compressibility out, so keep '
        'it below about 0.7.',
    'Flow coefficient φ at rest':
        'φ = Vx / U at rest at the fan speed above: the axial speed at the fan over the blade speed '
        'at the rms radius. With ψ it fixes the fan: its blade angle β2 = atan((1 − ψ) / φ) and '
        'its efficiency η_f = κ φ² / (2 ψ ε²), κ = 1 + K ε². Typical: 0.6 to 0.9.',
    'Loading coefficient ψ at rest':
        'ψ = work per kg of air / U² at rest at the fan speed above (= swirl behind the fan / U). '
        'The shaft power follows: Ps = ṁ ψ U². ψ must be large enough that η_f stays at or below 1; '
        'the card shows η_f. Typical: 0.3 to 0.5.',
    'Mass of one fan unit [kg]':
        'Mass of one ducted fan unit: fan, motor and duct. Multiplied by the number of fans in the '
        'group and added to the weight at the fan positions.',
    'Maximum shaft power of one fan [W] (blank = no limit)':
        'Largest shaft power the motor of one fan gives. Full throttle is the fan speed above, or the '
        'lower rpm at which the fan takes this power. It limits the mission (a segment that needs more '
        'thrust cannot be flown), Results → Performance and the chart of the Design mode.\n\n'
        'Blank: full throttle is the fan speed.',
    'Duct drag area of one fan [m²] (blank = estimated)':
        'Drag of the outside of one duct, as a drag area D / q [m²]; added to the zero-lift drag of the '
        'aircraft (Aerodynamics, Mission, Performance).\n\n'
        'Blank: estimated as a smooth nacelle: skin friction over π × D × duct length, form factor '
        '1 + 0.35 / (length / D) (Raymer). A pod or pylon round the fan has more: type it here.',

    # --- multicopter frame -------------------------------------------------------------------
    'Layout':
        'How the arms are arranged.\n\n'
        '• Evenly spaced arms: "arms" arms at equal angles (quad, hexa, octo).\n'
        '• H-frame: two side rails with a rotor at each end, joined by rectangular hub '
        'plates.\n'
        '• Custom arm table: the arms listed in the "Custom arm table" card.\n\n'
        'Only the inputs of the chosen layout are used.',
    'Evenly spaced: arms':
        'Number of arms of the evenly spaced layout: 4 = quad, 6 = hexa, 8 = octo. At '
        'least 2.',
    'First arm, from the nose [deg]':
        'Angle of the first arm, measured from the nose, clockwise seen from above; the '
        'others follow every 360° / arms.\n\n'
        'Quad-X: 45°. Quad-plus: 0°. Hexa: 30° (or 0°).',
    'Arm length, hub to motor [m]':
        'Distance from the hub centre to the motor axis at the arm tip (evenly spaced '
        'layout). For a quad-X the motor-to-motor diagonal is twice this. Must be larger '
        'than the hub plate radius.',
    'H-frame: rail length [m]':
        'Length of each side rail of the H-frame, front rotor to rear rotor (along x). '
        'Must be longer than the hub plate.',
    'H-frame: rail spacing [m]':
        'Distance between the two side rails, left rotor to right rotor (along y).',
    'Coaxial: two rotors per arm':
        'Two rotors on every arm tip, one above and one below the arm (X8, Y6 layouts). '
        'Rotor groups placed at the arm tips get both positions, and every tip gets two '
        'motor mounts.',
    'Rotor plane above the arm [m]':
        'Height of the rotor disc above the arm centre line (motor and mount height). With '
        'coaxial rotors the lower rotor is the same distance below the arm.',
    'Section':
        'Cross-section of the arm tubes: round or square tube. A square tube is stiffer for '
        'the same outer size but has twice the drag coefficient (2.0 against 1.0).',
    'Outer diameter / side [m]':
        'Outside diameter of a round arm tube, or outer side of a square one.',
    'Wall thickness [m]':
        'Wall thickness of the arm tube; less than half the outer size.',
    'Plate diameter (H: length) [m]':
        'Diameter of the round hub plates. For an H-frame: the length (along x) of the '
        'rectangular plates, whose width is the rail spacing.',
    'Plate thickness [m]':
        'Thickness of each of the two hub plates (top and bottom).',
    'Plate spacing [m]':
        'Distance between the two hub plates: the height of the standoffs.',
    'Standoffs':
        'Number of standoff posts that hold the hub plates apart. 0 = none.',
    'Standoff diameter [m]':
        'Diameter of each (solid) standoff post.',
    'Arm modulus E [Pa]':
        'Young\'s modulus of the arm material, in Pa (70e9 = 70 GPa). Sets the tip '
        'deflection of the arms and their first bending frequency.\n\n'
        'Taken from the arm material when one is chosen.',
    'Arm allowable stress [Pa]':
        'Allowable (ultimate) bending stress of the arm material, in Pa (600e6 = 600 MPa). '
        'The arm check compares it with the stress at maximum thrust × safety factor: '
        'margin of safety = allowable / stress − 1.\n\n'
        'Taken from the arm material when one is chosen.',
    'Motor mount mass, each [kg]':
        'Mass of one motor mount at an arm tip (two per arm when coaxial). The motors and '
        'rotors themselves are in the rotor groups.',
    'Safety factor (ultimate)':
        'Factor on the maximum thrust load in the arm stress check. 1.5 is the usual '
        'aerospace ultimate factor.',
    'Resonance band (0.15 = ±15 %)':
        'An arm whose first bending frequency is closer than this fraction to the rotor\'s '
        'once-per-revolution frequency (rpm / 60) or to its blade-passing frequency '
        '(blades × rpm / 60) is flagged as a resonance.',

    # --- mission ----------------------------------------------------------------------------
    'Battery mass [kg] (blank = point mass "battery")':
        'Mass of the battery pack.\n\n'
        'Blank uses the mass of the point mass named "battery" (Point masses tab), so the '
        'battery is also in the weight and CG. Stored energy = mass × pack specific energy.',
    'Pack specific energy [Wh/kg]':
        'Energy stored per kg of battery pack, at pack level (with wiring and casing).\n\n'
        'Li-ion: about 150 to 250 Wh/kg. LiPo: about 130 to 200 Wh/kg.',
    'Reserve at landing (0 to 1)':
        'Fraction of the battery energy that must still be left at landing (0.2 = 20 %). '
        'The mission is flagged when it would use more than the rest.',
    'Motor efficiency':
        'Shaft power / electrical power of the motors (0 to 1). Brushless motors: about '
        '0.80 to 0.92.',
    'ESC efficiency':
        'Efficiency of the electronic speed controllers (0 to 1), typically 0.95 to 0.98.\n\n'
        'Battery power = shaft power / (motor efficiency × ESC efficiency) + avionics and '
        'payload power.',
    'Avionics + payload power [W]':
        'Electrical power drawn all the time besides the motors: flight controller, radios, '
        'sensors, cameras, payload.',
    'Extra drag area (stopped rotors, gear) [m²]':
        'Drag area f = D / q added in forward flight for what the component list does not '
        'model: stopped lift rotors, landing gear, motors, antennas. Drag = ½ρV² × f.',
    'Start altitude [m]':
        'Altitude of the take-off point above sea level (ISA). The end altitudes of the '
        'segments are on the same scale: they are not added to it.',

    # --- flight & analysis --------------------------------------------------------------------
    'Flight speed V [m/s]':
        'True airspeed of the forward-flight analyses: the aerodynamics of the surfaces and '
        'the whole aircraft (dynamic pressure, Reynolds number), and the design point of '
        'the propellers, which fly axially at V.\n\n'
        'The lift rotors use the climb speed instead.',
    'Altitude h [m]':
        'Flight altitude above sea level. Air density, temperature, speed of sound and '
        'viscosity come from the International Standard Atmosphere at this height '
        '(sea level: ρ = 1.225 kg/m³; 500 m: about 1.167 kg/m³).',
    'α sweep from [deg]':
        'First angle of attack of the aerodynamics sweep: lift, drag and moment curves are '
        'calculated from this angle to "α sweep to", every "α step".\n\n'
        'α is the angle between the flight path and the aircraft x axis.',
    'α sweep to [deg]':
        'Last angle of attack of the aerodynamics sweep (included). Go past the expected '
        'stall angle to see CL_max with the nonlinear lifting line.',
    'α step [deg]':
        'Spacing between the angles of the sweep. Smaller gives smoother curves but is '
        'slower, mostly for the nonlinear lifting line, which solves every angle on its own.',
    'Trim lift rotors to the weight':
        'On: the collective of the lift rotors is found so that together they carry the '
        'aircraft weight (from Weight & CG) at the climb speed: each gives weight × g / '
        'number of lift rotors.\n\n'
        'Off: they run at the "Collective at root" of their Rotor card. Propellers are never '
        'trimmed here.',
    'Lift rotor climb speed [m/s]':
        'Vertical climb speed of the lift rotors at their design point. 0 = hover. Climbing '
        'adds inflow through the disc and needs more power.',
    'Collective sweep from [deg]':
        'Start of the collective pitch sweep for the rotor performance curves (thrust, '
        'power, figure of merit / efficiency against collective). Collective = pitch at the '
        'root cutout.',
    'Collective sweep to [deg]':
        'End of the collective pitch sweep (included).',
    'Collective step [deg]':
        'Spacing between the collective angles of the sweep.',
    'Simulate rotor':
        'The rotor group run in the simulator: edgewise forward flight, with blade flapping '
        'and cyclic pitch. "off" skips the simulation.\n\n'
        'Its inflow model is chosen in the Solvers tab.',
    'Speed V [m/s]':
        'Flight speed of the simulated rotor. Advance ratio μ = V cos α_s / (ΩR): the speed '
        'across the disc compared to the tip speed.',
    'Shaft α [deg]':
        'Angle of attack of the rotor shaft, positive tilted aft (nose up).\n\n'
        'A negative angle tilts the disc forward, as a rotor does to pull the aircraft '
        'forward. −90° is axial flow (a propeller); 0° is a shaft perpendicular to the '
        'flight path.',
    'θ0 [deg] (blank = design)':
        'Collective pitch at the root cutout in the simulator. Blank = the collective found '
        'in design mode (trimmed, or the rotor\'s own).',
    'θ1s [deg]':
        'Longitudinal (sine) cyclic pitch. Blade pitch = θ0 + θ1s sin ψ + θ1c cos ψ, where ψ '
        'is the blade azimuth from the tail (ψ = 90° on the advancing side).\n\n'
        'Negative θ1s lowers the pitch on the advancing side; the blades then flap down at '
        'the front, tilting the disc (and the thrust) forward.',
    'θ1c [deg]':
        'Lateral (cosine) cyclic pitch: the cos ψ term of θ0 + θ1s sin ψ + θ1c cos ψ, '
        'largest over the tail (ψ = 0°) and the nose (ψ = 180°).\n\n'
        'It tilts the disc sideways: positive θ1c raises the advancing side.',
    'Lock number γ':
        'Ratio of the aerodynamic to the inertia forces on a blade, γ = ρ a c R⁴ / I_b '
        '(I_b = flap inertia of one blade).\n\n'
        'Light blades have a high γ: they flap more and settle faster. Helicopter rotors: '
        'about 5 to 10. Here it sets the flap inertia of the blades.',
    'Flap frequency ν_β':
        'Natural flap frequency of the blade divided by the rotor speed.\n\n'
        '1 = articulated (hinge at the shaft, no spring): no hub moments. Above 1 = hingeless '
        'or stiff blades (helicopters about 1.1 to 1.2; stiff drone propellers higher), '
        'which pass pitch and roll moments to the hub.',
    'Lift rotors: edgewise V [m/s]':
        'Forward speed the lift rotors see in the wake calculation (flow across the disc). '
        '0 = hover or climb: the tip vortices go straight down; with speed they are swept '
        'aft (a skewed wake).\n\n'
        'Propellers stay axial at the flight speed.',
    'Lift rotors: shaft α [deg]':
        'Shaft angle of the lift rotors in the wake calculation, positive tilted aft (as in '
        'the simulator). Sets how much of the flight speed passes through the disc.',
    'Wake length [turns]':
        'How many rotor revolutions of tip vortex are kept behind each blade for the '
        'Biot–Savart induced velocity. Longer is more accurate far below the rotor but '
        'slower; 4 to 8 is usual.',
    'Wake age step [deg]':
        'Spacing of the points along each tip vortex, in degrees of rotor rotation. Smaller '
        'gives smoother vortex lines and better accuracy close to the blades, but is slower; '
        '5° to 15° is usual.',
    'Initial core / tip chord':
        'Radius of the viscous core of the tip vortex as it leaves the blade tip, as a '
        'fraction of the tip chord. The core removes the infinite velocity at the vortex '
        'centre. Measured values: about 0.02 to 0.1.',
    'Core growth a1':
        'Eddy viscosity constant of the core growth (Squire / Lamb–Oseen): the core radius '
        'grows with wake age ζ as\n    r_c = √(r_c0² + 4 α_L δ ν ζ / Ω),  δ = 1 + a1 Γ / ν\n\n'
        'Experiments give a1 ≈ 1e-4 to 2e-4. Larger = vortices that spread out faster.',
    'Airframe interactions':
        'Also check which airframe parts (wing, tails, bodies, other rotors) sit inside '
        'each rotor\'s wake. Reported in the Rotor Wake results.',

    # --- solvers ------------------------------------------------------------------------------
    'Aerodynamics':
        'Method for the wing-like surfaces and the whole-aircraft polar.\n\n'
        '• Lifting line: Prandtl\'s classic method. Taper and twist; ignores sweep and '
        'dihedral; linear (no stall). Good for straight wings of moderate to high aspect '
        'ratio.\n'
        '• Semi-empirical: closed-form DATCOM / Helmbold lift slope, Nita–Scholz span '
        'efficiency, Schrenk loading. Handles sweep; the quickest.\n'
        '• Vortex lattice: horseshoe vortices on the mean surface. Taper, twist, sweep and '
        'dihedral; the most general linear method.\n'
        '• Nonlinear lifting line (stall): the lifting line with the airfoil\'s own lift '
        'curve, solved at each α, so sections stall and CL_max is found. Straight wings '
        'only; the slowest.',
    'Weight':
        'How the structure mass is estimated.\n\n'
        '• Build-up (parts): from the geometry and the materials (skin, ribs, struts, beam, '
        'frames, longerons).\n'
        '• Areal density: mass = areal density × area (planform area for surfaces, wetted '
        'area for bodies). Quick for early sizing when a typical kg/m² of the construction '
        'is known.',
    'Rotors, design mode':
        'Model for rotors in axial flow (hover, climb, propellers).\n\n'
        '• Uniform inflow (BET + momentum): blade elements with one inflow over the disc '
        'from momentum theory; also works in descent and for windmilling.\n'
        '• BEMT (momentum): blade element momentum theory, a separate inflow at each '
        'radius.\n'
        '• BEMT + Prandtl tip loss: BEMT with Prandtl\'s tip loss factor, which reduces the '
        'lift near the tip. The most realistic.\n'
        '• Momentum + profile power: the classic closed form (induced power with κ = 1.15, '
        'plus profile power); no stall.\n'
        '• Work in progress: a placeholder, runs momentum for now.',
    'Rotor simulator inflow':
        'Induced inflow model of the simulator (edgewise flight). All keep Glauert\'s mean '
        'induced inflow.\n\n'
        '• Uniform (Glauert): the same inflow over the whole disc.\n'
        '• Drees (linear): more inflow at the back of the disc, less at the front, with a '
        'lateral gradient.\n'
        '• Pitt–Peters (linear, with hub moments): the gradients follow from the thrust and '
        'the aerodynamic hub moments.\n'
        '• Mangler–Squire: the full disc distribution of a lightly loaded rotor, for the blend '
        'of its two load shapes that best fits the blade\'s own loading. The log says so if its '
        'induced power still comes out below the ideal (momentum theory), which is not '
        'physical.',
    'Rotor wake':
        'Path of the tip vortices in the prescribed wake.\n\n'
        '• Landgrebe: hover fit to experiments (the wake contracts to about 0.78 R; the '
        'vortex descends slowly until the next blade passes, then faster), scaled for climb '
        'and forward flight.\n'
        '• Kocurek–Tangler: a similar hover fit that includes the number of blades.\n'
        '• Momentum helix: the vortex rides the edge of the ideal (actuator disc) '
        'slipstream.',
    'Overlay every aerodynamics method in the plots':
        'Also draw the other aerodynamics methods in the Aerodynamics result plots, to '
        'compare them. The numbers still come from the chosen method.',
    'Areal density, surfaces [kg/m² of planform]':
        'Mass per m² of planform area of the wing-like surfaces whose weight model is Areal '
        'density and that have no value of their own. For example, foam-core composite '
        'wings: about 1.5 to 4 kg/m².',
    'Areal density, bodies [kg/m² of wetted area]':
        'Mass per m² of wetted (outer surface) area of the fuselage and bodies whose weight '
        'model is Areal density and that have no value of their own. For example, thin '
        'composite shells: about 0.8 to 2 kg/m².',
    'Size the structure with the empty-weight fraction':
        'Instead of building up the structure mass from its parts, size it so that empty '
        'mass / take-off mass equals the fraction below:\n'
        '    take-off mass = useful load / (1 − fraction)\n\n'
        'The rotors and the other point masses stay as entered; the structure gets the '
        'rest. Useful load = the point masses with "Useful load" ticked.',
    'Empty-weight fraction (empty / take-off mass)':
        'Empty mass divided by take-off mass (0 to 1). Small electric aircraft: about 0.5 '
        'to 0.7. Used only when the box above is ticked.',
    'Lifting line, semi-empirical: spanwise stations':
        'Number of spanwise points of the lifting line, and of the load distribution of the '
        'semi-empirical method. More gives a smoother spanwise loading but is slower.',
    'Vortex lattice: spanwise panels per side':
        'Panels across the span of each side of a surface in the vortex lattice method. '
        'More is more accurate but slower (the cost grows with the square of the panel '
        'count).',
    'Vortex lattice: chordwise panels':
        'Panels along the chord in the vortex lattice method. More gives a better '
        'aerodynamic centre and pitching moment.',
    'Nonlinear lifting line: spanwise stations':
        'Number of spanwise points of the nonlinear lifting line.',
    'Nonlinear lifting line: Newton iterations per α':
        'Maximum Newton iterations at each angle of attack. Increase it if the results warn '
        'that the solution did not converge (near stall).',
    'Rotor blades: radial stations':
        'Number of blade elements from the root cutout to the tip, in every rotor model.',
    'Rotor simulator: azimuth steps per revolution':
        'Steps per revolution of the simulator\'s blade flapping integration (72 = every '
        '5°). More is more accurate but slower.',

    # --- add component dialog -----------------------------------------------------------------
    'Name':
        'Name of the new component. It must be unique: it is used in the lists, in the '
        'results and as a parent name.',
    'Position':
        '• Absolute: the position is given in the aircraft frame (origin at the nose tip, '
        'x aft, y right, z up).\n'
        '• Relative to: the component is attached to a parent (the main body, or a surface '
        'or body). Its position is measured in the parent\'s axes, and it moves and turns '
        'with the parent.',

    # --- stability: control surfaces and tail dynamic pressure ------------------
    'Has ailerons':
        'Tick to give this main wing ailerons (on both sides, deflected opposite ways). They '
        'give the roll control power Cl_δa and the adverse yaw Cn_δa in Results → Stability '
        '(Nelson eq. 2.96 and Fig. 3.12).\n\n'
        'Sign as Nelson: a positive aileron angle rolls the right wing down.',
    'Has an elevator':
        'Tick to give this horizontal tail an elevator. It trims the aircraft (Results → '
        'Stability) and gives the elevator power Cm_δe.\n\n'
        'Sign as Nelson: positive = trailing edge down (nose-down moment). Without an elevator '
        'the trim leaves a pitching moment over and reports where the aircraft would trim by '
        'itself.',
    'Has a rudder':
        'Tick to give this vertical tail a rudder: the rudder power Cn_δr and the side force '
        'and roll it makes, in Results → Stability.\n\n'
        'Sign as Nelson: a positive rudder angle gives a side force to the right (nose left).',
    'Control chord / surface chord':
        'Chord of the control surface as a fraction of the local chord (0 to 1; 1 = an '
        'all-moving surface). It sets the flap effectiveness τ (Nelson Fig. 2.21): about '
        '0.25 at 0.1, 0.4 at 0.2, 0.55 at 0.35.',
    'Starts at (fraction of the span)':
        'Where the control surface begins along the span of one side: 0 = at the root, 1 = at '
        'the tip. For ailerons typically 0.5 to 0.6.',
    'Ends at (fraction of the span)':
        'Where the control surface ends along the span of one side (more than the start; 1 = '
        'at the tip). For ailerons typically 0.9 to 0.95.',
    'Largest deflection, each way [deg]':
        'Largest deflection of the control surface either way. Results → Stability flags a '
        'trim that needs more than this, and draws the limits on the CG sweep plots. '
        'Typically 20 to 30 deg.',
    'Dynamic pressure ratio η (blank = automatic)':
        'Dynamic pressure at this surface over the free-stream dynamic pressure (η, Nelson). '
        'The wake of the wing and the fuselage lowers it on a tail.\n\n'
        'Blank: 0.9 for a surface behind the main wing, 1.0 ahead of it. Used by the '
        'aircraft build-up (Results → Aerodynamics) and the stability; in the stability a '
        'propeller slipstream that reaches the surface (Rotor Wake results) raises it further.',

    # --- stability: moments of inertia -------------------------------------------
    'Ixx, roll [kg m²]':
        'Moment of inertia about the roll axis (x, along the fuselage), about the CG. Blank = '
        'computed from the weight build-up: every part\'s mass spread over its shape (plates '
        'for surfaces, shells for bodies, rods and discs for the frame, points for rotors and '
        'point masses). Results → Weight & CG lists the computed values.',
    'Iyy, pitch [kg m²]':
        'Moment of inertia about the pitch axis (y, to the right), about the CG. Blank = '
        'computed from the weight build-up.',
    'Izz, yaw [kg m²]':
        'Moment of inertia about the yaw axis (z, down), about the CG. Blank = computed from '
        'the weight build-up.',
    'Ixz, product [kg m²]':
        'Product of inertia Ixz = Σ m x z in body axes (x forward, z down; Nelson\'s sign, no '
        'minus). Zero when the mass ahead of the CG and behind it sits at the same height; '
        'positive when the mass ahead of the CG sits low. Blank = computed. It couples the '
        'roll and yaw motions (Stage 2).',

    # --- stability: Flight & analysis --------------------------------------------
    'CG sweep from [fraction of MAC]':
        'Forward end of the CG sweep in Results → Stability, measured from the leading edge of '
        'the main wing\'s mean aerodynamic chord as a fraction of it (0.25 = quarter chord).\n\n'
        'Blank: 0.40 MAC ahead of the neutral point (or further forward to take in the CG and '
        'every loading case).',
    'CG sweep to [fraction of MAC]':
        'Aft end of the CG sweep, as a fraction of the MAC from its leading edge.\n\nBlank: 0.05 '
        'MAC behind the neutral point (or further aft to take in the CG and every loading case).',
    'CG positions in the sweep':
        'Number of CG positions between the two ends of the sweep (3 to 200).',
    'Speed sweep from [m/s]':
        'Lowest speed of the trim sweep (elevator and angle of attack to trim against speed).\n\n'
        'Blank: 1.2 x the stall speed of the main wing.',
    'Speed sweep to [m/s]':
        'Highest speed of the trim sweep.\n\nBlank: 1.6 x the flight speed V.',
    'Speeds in the sweep':
        'Number of speeds in the trim sweep (3 to 200).',
    'Tail downwash (aircraft build-up, stability)':
        'How the main wing\'s downwash at a horizontal tail is found, for the aircraft build-up '
        '(Results → Aerodynamics) and the stability:\n\n'
        '• DATCOM (tail position): d ε / d α from the wing\'s aspect ratio, taper and sweep and '
        'the tail\'s distance behind and height above the wing (USAF DATCOM 4.4.1). A tail '
        'close behind the wing sees more downwash.\n'
        '• Simple 2 CL / (π AR): the elliptic wing\'s value far behind it, whatever the tail\'s '
        'position (the model before the stability module).',
    'T3 altitude H [m] (blank = flight altitude)':
        'The height H of the third timescale of the AE341 notes, T3 = H / V: the time to climb '
        'or descend through it at the flight speed (the slowest scale, of the altitude and '
        'density changes; about 100 s). The notes take the airplane\'s ceiling or its cruise '
        'altitude.\n\n'
        'The other two: T1 = √(Iyy / (q S c)) (pitching, about 1 s) and T2 = V / g (speed and '
        'flight path, about 10 s). Results → Stability → Modes & timescales draws every mode\'s '
        'time constant and period beside them.\n\nBlank: the flight altitude.',
    'Flying qualities: aircraft class (MIL-F-8785C)':
        'The class of airplane the modes are rated for (Nelson Table 4.7; MIL-F-8785C):\n\n'
        '• I: small, light airplanes (light utility, primary trainer, light observation)\n'
        '• II-L: medium weight, low-to-medium manoeuvrability, land-based\n'
        '• II-C: the same, carrier-based\n'
        '• III: large, heavy, low-to-medium manoeuvrability\n'
        '• IV: high manoeuvrability (fighter, attack)\n\n'
        'The class sets the spiral, roll and Dutch roll limits (Tables 5.4 to 5.6). Small '
        'electric aircraft and drones are usually rated as Class I.',
    'Flying qualities: flight phase category':
        'The flight phase the modes are rated for (Nelson Table 4.8):\n\n'
        '• A: non-terminal phases that need rapid manoeuvring, precision tracking or precise '
        'control of the flight path (combat, aerobatics, formation flying)\n'
        '• B: non-terminal phases flown with gradual manoeuvres (climb, cruise, loiter, '
        'descent)\n'
        '• C: terminal phases with accurate flight-path control (take-off, approach, landing)\n\n'
        'Each mode is given a level in Results → Stability: Level 1 clearly adequate, Level 2 '
        'adequate with more pilot workload, Level 3 safely controllable but with excessive '
        'workload.',

    # --- stability in hover: each lift rotor group ----------------------------------
    'Trimmed and controlled with':
        'What a lift rotor changes to carry its share of the weight and to steer in Results → '
        'Stability → Hover:\n\n'
        '• Collective pitch (speed held): the rpm stays as entered and the blade pitch is trimmed, as in '
        'Results → Rotors and in the mission.\n'
        '• Rotor speed (collective held): fixed blades, as on most small multicopters. The blade pitch '
        'stays at "Collective at root" and the rpm is trimmed.',
    'Highest speed [rpm] (blank = not known)':
        'The highest rpm the motor reaches under load. Used only when the group is controlled with its '
        'rotor speed: it gives the largest thrust, and so the thrust margin, the largest commands and the '
        'CG range.\n\nBlank: not known; those limits are then not shown.',
    'Lock number γ (blank = simulator)':
        'Ratio of the aerodynamic to the inertia forces of a flapping blade, for this group in hover: '
        'about 5 to 10 for helicopters, lower for heavy blades. It sets how much the disk tilts back when '
        'the aircraft moves, and the inertia of the spinning blades.\n\n'
        'Blank: the Lock number of the rotor simulator (Flight & analysis).',
    'Flap frequency ν_β (blank = simulator)':
        'Natural flapping frequency of a blade divided by the rotor speed, for this group in hover: 1.0 = '
        'freely hinged at the shaft; above 1 = stiff blades, which push moments into the hub (rigid '
        'propellers are well above 1.1).\n\n'
        'Blank: the flap frequency of the rotor simulator (Flight & analysis).',
    'Turning direction of each listed position':
        'Which way the rotors turn, seen from above: CCW (counter-clockwise), CW (clockwise) or auto, one '
        'entry for every listed hub position, separated by commas. Just "auto" sets them all '
        'automatically. A mirror image always turns the other way.\n\n'
        'Automatic: going round clockwise from the nose, neighbouring rotors alternate, starting with CCW; '
        'two rotors on one axis (coaxial) turn opposite ways.\n\n'
        'The torque of a rotor turns the airframe the other way, so the directions decide whether the yaw '
        'balances and how strong the yaw command is.',

    # --- stability in hover: Flight & analysis ---------------------------------------
    'Stabiliser':
        'A simple attitude controller for Results → Stability → Hover. The bare airframe is always shown; '
        'with the stabiliser on, its modes and responses are shown beside it.\n\n'
        '• Off: the bare airframe only.\n'
        '• On, gains typed in: the typed gains below.\n'
        '• On, suggested gains: gains worked out from the target frequency, damping and yaw time constant '
        'below.\n\n'
        'It feeds back the bank and pitch angles and the three rates, not the speed or the position, so a '
        'slow drift remains. Motors and sensors are taken to act at once.',
    'Suggested gains: attitude frequency [rad/s]':
        'Target natural frequency of the bank and pitch angles. Higher = quicker, with larger commands. '
        'Small multicopters often use 5 to 15 rad/s, larger aircraft less.',
    'Suggested gains: attitude damping ζ':
        'Target damping ratio of the bank and pitch angles: 0.7 settles quickly with little overshoot; 1 '
        'has none.',
    'Suggested gains: yaw time constant [s]':
        'Target time for a yaw rate to die away to 37 %. Yaw is the weakest command of a multicopter: a '
        'short time asks for more than the rotors can give.',
    'Typed gain: roll, per bank angle [N m/rad]':
        'Rolling moment against the bank angle, per radian of it. Used with "On, gains typed in". Blank = 0.',
    'Typed gain: roll rate [N m s/rad]':
        'Rolling moment against the roll rate, per rad/s. Used with "On, gains typed in". Blank = 0.',
    'Typed gain: pitch, per pitch angle [N m/rad]':
        'Pitching moment against the pitch angle, per radian of it. Used with "On, gains typed in". '
        'Blank = 0.',
    'Typed gain: pitch rate [N m s/rad]':
        'Pitching moment against the pitch rate, per rad/s. Used with "On, gains typed in". Blank = 0.',
    'Typed gain: yaw rate [N m s/rad]':
        'Yawing moment against the yaw rate, per rad/s. Used with "On, gains typed in". Blank = 0.',
    'Download of the wakes on the surfaces':
        'Tick to include the lift rotors\' wakes blowing down on the wing and the tails in hover: the '
        'rotors then have to carry the weight and this download.\n\n'
        'Estimated as the drag of the part of each surface inside a wake, at the wake velocity there (the '
        'Rotor Wake model, without flight speed). Off, the hover thrust is that of Results → Rotors and of '
        'the mission, which leave it out.',
    'Download: drag coefficient':
        'Drag coefficient of a surface lying flat in the wake, on its area inside the wake. 2.0 is a long '
        'section square to the flow (the value the airfoil models use there); a short surface has less, '
        'about 1.2.',
    'Run the sweeps':
        'Untick to leave out the four hover sweeps (CG along x, CG height, altitude, climb speed) and the '
        'loading cases. They take most of the time of the hover analysis.',
    'Sweep: CG x from [m]':
        'Forward end of the hover sweep of the CG along x, aft from the nose tip.\n\nBlank: as far forward '
        'as the rotors can still balance the aircraft.',
    'Sweep: CG x to [m]':
        'Aft end of the hover sweep of the CG along x.\n\nBlank: as far aft as the rotors can still balance '
        'the aircraft.',
    'Sweep: CG x positions':
        'Number of CG positions along x in the hover sweep (3 to 100).',
    'Sweep: CG z from [m]':
        'Lowest CG height of the hover sweep (z up, aircraft frame).\n\nBlank: below the CG and the rotor '
        'plane, with some room.',
    'Sweep: CG z to [m]':
        'Highest CG height of the hover sweep.\n\nBlank: above the CG and the rotor plane, with some room.',
    'Sweep: CG z positions':
        'Number of CG heights in the hover sweep (3 to 100).',
    'Sweep: altitude up to [m]':
        'Highest altitude of the hover sweep, which starts at sea level.\n\nBlank: 3000 m, or 1000 m above '
        'the flight altitude if that is higher.',
    'Sweep: altitudes':
        'Number of altitudes in the hover sweep (3 to 100).',
    'Sweep: climb speed up to [m/s]':
        'Fastest vertical climb of the hover sweep, which starts at hover.\n\nBlank: 5 m/s. Descent is not '
        'covered: most rotor models do not support it.',
    'Sweep: climb speeds':
        'Number of climb speeds in the hover sweep (3 to 100).',

    # --- forward flight and transition ------------------------------------------------
    'Pitch attitude in the transition':
        'What sets the pitch attitude of a design with a wing, lift rotors and propellers while the lift '
        'rotors turn. The equations leave it free, and it decides how fast the wing takes over.\n\n'
        '• Hold an angle of attack: the angle below, reached gradually as the speed builds up.\n'
        '• Fuselage level: the attitude of the hover at every speed. The wing takes over late, or never.\n'
        '• Lowest shaft power: the attitude that needs the least power of the lift rotors and propellers '
        'together, searched at every speed (slower).\n\n'
        'Not used for a multicopter: it tilts forward to overcome its drag.',
    'Angle of attack held [deg]':
        'Used with "Hold an angle of attack". Measured from the aircraft\'s x axis, not from the wing chord. More '
        'makes the wing carry more, but the lift rotors then also pull backwards, which the propellers '
        'have to overcome. Stay well below the stall.',
    'Balanced by':
        'Who holds the aircraft in balance (pitch, roll, yaw) while the lift rotors turn.\n\n'
        '• Blended with speed: the work moves smoothly from the lift rotors to the ailerons, elevator and '
        'rudder between two speeds.\n'
        '• Lift rotors until they stop: the surfaces stay centred until then.\n'
        '• Control surfaces first: they do as much as their largest deflection allows, the rotors the rest.\n\n'
        'Whatever one side cannot do goes to the other.',
    'Lift rotors stop at [m/s] (blank = auto)':
        'Above this speed the lift rotors stand still and the design flies on its wing.\n\n'
        'Blank: 1.2 times the stall speed, or the higher speed at which the wing carries the whole weight at '
        'the attitude chosen above. A lower typed speed needs a larger angle of attack; one too close to '
        'the stall cannot be flown.',
    'Blending starts at [m/s] (blank = auto)':
        'Below this speed the lift rotors alone balance the aircraft ("Blended with speed").\n\nBlank: half '
        'the speed at which the lift rotors stop.',
    'Blending ends at [m/s] (blank = auto)':
        'From this speed the control surfaces alone balance the aircraft ("Blended with speed").\n\nBlank: '
        'the speed at which the lift rotors stop.',
    'Suggested stabiliser gains':
        'Used when the stabiliser of Stability in hover is "On, suggested gains".\n\n'
        '• Found again at every speed: as an autopilot with a gain schedule. The pitch gains then also '
        'allow for the wing\'s own pitch stability or instability.\n'
        '• The hover gains at every speed: shows how far one set of gains goes.',
    'Rotor wakes on the other parts':
        'Tick to include the downwash of every lift rotor on the other lift rotors and on the wing and '
        'tails, from the prescribed tip vortex wake of Rotor Wake at every speed. The rear rotors then need '
        'more power and the wing lifts less.\n\nSlower. The flight in time leaves the wakes out.',
    'Drag coefficient of a stalled surface':
        'Drag coefficient of a surface square to the flow; used beyond its stall, where it behaves as a flat '
        'plate. 2.0 is a long section, a short surface has about 1.2.',
    'Highest speed [m/s] (blank = auto)':
        'Where the speed sweep ends; it starts in hover.\n\nBlank: 1.25 times the flight speed or the speed at '
        'which the lift rotors stop, whichever is higher; without a wing at most the advance ratio 0.35.',
    'Number of speeds':
        'Speeds from hover to the highest one (3 to 60). The flight speed and the speed at which the lift '
        'rotors stop are always added.',
    'Run the forward-flight sweeps':
        'Untick to leave out the sweeps of the CG, the altitude, the flight path angle and the angle of '
        'attack held, and the loading cases.',
    'Sweeps at the speed [m/s] (blank = auto)':
        'The speed those sweeps are made at.\n\nBlank: 0.7 times the speed at which the lift rotors stop, or the '
        'flight speed when they never stop.',
    'Forward sweep: CG x from [m]':
        'Forward end of the CG sweep, aft from the nose tip.\n\nBlank: 30 % of the wing\'s mean chord ahead of the '
        'CG (without a wing, a quarter of the distance between the front and rear rotors), and at least every '
        'loading case.',
    'Forward sweep: CG x to [m]':
        'Aft end of the CG sweep, aft from the nose tip.\n\nBlank: as far behind the CG as the other end is '
        'ahead of it.',
    'Forward sweep: CG x positions':
        'Number of CG positions in the sweep (3 to 60).',
    'Forward sweep: altitude up to [m]':
        'Highest altitude of the sweep, which starts at sea level.\n\nBlank: 3000 m, or 1000 m above the flight '
        'altitude if that is higher.',
    'Forward sweep: altitudes':
        'Number of altitudes in the sweep (3 to 60).',
    'Forward sweep: flight path from [deg]':
        'Steepest descent of the sweep, as a negative angle.\n\nBlank: -10 deg. Steep descents are left blank in '
        'the plots: the propellers would have to brake, or the rotor would fly into its own wake.',
    'Forward sweep: flight path to [deg]':
        'Steepest climb of the sweep.\n\nBlank: +15 deg.',
    'Forward sweep: flight paths':
        'Number of flight path angles in the sweep (3 to 60).',
    'Forward sweep: angles of attack held':
        'Number of angles in the sweep of the angle of attack held (3 to 60), from -2 deg to the angle with '
        'a stall margin of 1.2 in speed. Only with "Hold an angle of attack".',
    'Fly the transition in time':
        'Tick to fly the nonlinear model from hover to the speed below and back to hover, with an autopilot '
        'that follows the trims and holds the height. It shows height gained or lost, rotors or surfaces at '
        'their limits, and the energy.\n\nIt always needs the stabiliser: when that is off, its suggested '
        'gains are used here.',
    'In time: up to [m/s] (blank = flight speed)':
        'Speed the flight in time goes to.\n\nBlank: the flight speed.',
    'In time: acceleration [m/s²]':
        'Acceleration asked for, and the deceleration on the way back. When the propellers cannot give it the '
        'aircraft speeds up more slowly. On the wing alone it slows down only as fast as its drag allows.',
    'In time: time at that speed [s]':
        'How long the aircraft stays at the highest speed before it turns back to hover.',
    'Power in the transitions':
        'Where the mission takes the power of its Transition segments from.\n\n'
        '• Lift rotors at hover power: the full hover power the whole time, which is cautious.\n'
        '• From the transition trims: the trims of Results → Stability → Transition / forward flight between the '
        'two speeds, with the acceleration, flown as set in Flight & analysis. A segment then takes longer than '
        'its time when the propellers cannot speed the aircraft up that fast, or its drag cannot slow it down '
        'that fast; its note says so. Adds a few seconds to every Calculate.',

    # --- Design mode: resizing (GUI_Resize.py) -------------------------------------------
    'Resize: fill in':
        'Fills in the targets; every value can still be changed.\n\n• Blank: the margin, the tails, the battery and the '
        'rotors stay as they are.\n• Typical values: margin 10 %, V_H 0.5, V_V 0.04, battery for the typed mission, '
        'propellers and lift rotors resized.\n• Only the margin: 10 %, everything else stays.\n'
        '• Tails: ...: typical tail volume ratios of that class of aircraft (Gudmundsson, Table 11-4; the small UAV '
        'from the MIT design rules). The margin is not touched.',
    'Static margin [fraction of the MAC]':
        'How far the CG lies ahead of the neutral point, as a fraction of the mean aerodynamic chord: 0.10 = 10 %. '
        'Usual: 0.05 to 0.15. Larger is more stable and needs more elevator. It is the number of Results → Stability, '
        'at the flight speed and altitude. Blank: nothing is moved for it.',
    'Horizontal tail volume ratio V_H':
        'Tail area × tail arm / (wing area × MAC). Typical: 0.3 to 0.6 for small aircraft, 0.7 to 1.0 for larger ones. '
        'Blank: the horizontal tail stays as it is.',
    'Vertical tail volume ratio V_V':
        'Fin area × fin arm / (wing area × span). Typical: 0.02 to 0.05 for small aircraft, up to 0.09 for larger ones. '
        'Blank: the vertical tail stays as it is.',
    'The margin counts at the':
        '• CG of the design: with every point mass as entered, the number of Results → Stability.\n'
        '• Most aft CG of all loading cases: every loading case of the baseline then has at least this margin.',
    'Tail arms are measured from the':
        '• Wing quarter chord: as in the tables of typical values.\n• CG: as in the stability equations (Nelson). The '
        'ratio then changes with the CG.\n\nThe other end is the quarter chord of the tail.',
    'Wing area':
        '• From the point of the chart: the chosen point, or the suggested one, sets the wing loading; the area follows '
        'from the mass. A typed aspect ratio, taper or sweep (Wing shape and drag for the chart) is used too.\n'
        '• As it is: the wing keeps its size and shape.',
    'For the static margin':
        '• Move the wing: with everything that has it as parent. The rest stays.\n• Move a point mass: usually the '
        'battery; the wing stays.\n• Move wing and lift rotors: the centre of the lift rotors is kept at the CG, so that they '
        'share the hover evenly. Only the hubs move, not a boom they sit on.\n\nThe CG is worked out again for every place.',
    'Point mass that is moved':
        'Only used by "Move a point mass": the point mass of the baseline that is moved along the fuselage. '
        'Loading cases with a typed x keep it.',
    'For the horizontal tail volume':
        '• Same place, new area: the quarter chord stays, the tail keeps its shape.\n• Same area, new arm: the tail is '
        'moved aft or forward.',
    'For the vertical tail volume':
        '• Same place, new area: the quarter chord stays, the fin keeps its shape.\n• Same area, new arm: the fin is moved '
        'aft or forward.',
    'The fuselage':
        '• Keeps its length: a tail may not pass its end; the message says how long it would have to be.\n• Grows to carry '
        'the tail: it is lengthened (its nose and tail cone stay) until it reaches under the tail again, with the extra '
        'mass and drag. A boom that carries the tail grows in the same way.',
    'In a conflict, what gives way':
        'Targets can exclude each other: a larger tail is heavier and moves the CG aft. The closest design is then '
        'shown.\n\n• The tail volumes: the margin is met, the tails go as far towards their targets as possible.\n• The '
        'static margin: the tails are met, the margin gets as close as it can.\n• All by the same share: every target goes '
        'the same part of the way from the present value.',
    'In a conflict, the program should':
        '• Only show the closest: the design is shown but cannot be used.\n• Let me use the closest: it can be opened in Analyse '
        'or saved, after a question.\n• Only give a message: no design is shown.',
    'Payload [kg]':
        'New mass of the point mass called "payload". Blank: it stays as it is.',
    'The battery is sized':
        '• For the typed mission: the segments of the Mission step, landing exactly at the reserve.\n• For the range: every cruise '
        'segment is made longer (or shorter) by the same factor until the whole flight covers the range.\n• For the endurance: the '
        'loiter is made longer until the whole flight lasts that long.\n• Stays as it is.\n\nThe point mass called "battery" gets the '
        'new mass. The battery mass in the Mission step must be blank. The new design takes the longer mission with it.',
    'Range of the whole flight [km]':
        'Used by "For the range". Transitions, climb and descent count too. The mission needs a cruise segment.',
    'Endurance of the whole flight [min]':
        'Used by "For the endurance". From take-off to landing. The mission needs a loiter segment.',
    'Largest C-rate of the battery [1/h]':
        'Largest electrical power over the energy of the battery: 10 means empty in 6 minutes. When it is typed, the battery is as '
        'heavy as the energy or the peak power asks for, whichever is more. Blank: no limit; the table shows the rate.',
    'Rotors that are resized':
        '• Propellers and lift rotors: the propellers get the thrust that the requirements of the chart (or the chosen point) and '
        'every segment of the mission need; the lift rotors get the hover thrust to weight of the Requirements step (blank: they stay).\n'
        '• Propellers only: with a warning when the hover thrust is too low.\n• None, only report: the table shows what is needed.',
    'A propeller gets a':
        '• New diameter, same tip speed: all proportions of the blades are kept; thrust and power go with the disc area.\n'
        '• New rpm, same diameter: the thrust goes with the square of the speed of rotation.',
    'A lift rotor gets a':
        '• New diameter, same tip speed: all proportions of the blades are kept; thrust and power go with the disc area. The discs '
        'may not touch each other or the fuselage.\n• New rpm, same diameter: for example when there is no room.',
    'Resized rotors should':
        '• Match the need: a rotor that is stronger than needed becomes smaller and lighter.\n• Only grow: it stays as it is.',
    'Mass of a rotor with its motor':
        '• Goes with the power: the present kg per W is kept.\n• Goes with the torque: large, slow rotors are heavier.\n'
        '• From the W per kg: the power the motor needs (with its reserve) over the typed power per mass.\n• Stays as typed.',
    'Its power per mass [W/kg]':
        'Used by "From the W per kg": largest shaft power over the mass of rotor, motor and controller.',
    'Power reserve of the motors (0.2 = 20 %)':
        'Added to the shaft power a motor needs in its worst moment, for the power written into the rotor groups and for the mass '
        'from the W per kg. 0: exactly that power.',
    'Write the power the motors need into the rotor groups':
        'Ticked: the new design also gets the largest shaft power of one motor of every rotor group: the most it needs in '
        'the mission, for the requirements and in hover, plus the reserve. Not ticked: it is only in the table. A power that is '
        'typed already changes with its rotor.',
    'Propeller, largest radius [m]':
        'For a new diameter. Blank: no limit (the program does not know the clearance to the ground).',
    'Lift rotor, largest radius [m]':
        'For a new diameter. Blank: the discs may not touch each other, nor the fuselage or the hub of the frame.',
    'Wing root, front limit x [m]':
        'The leading edge of the wing root may not go further forward. Blank: the nose of the fuselage.',
    'Wing root, rear limit x [m]':
        'The leading edge of the wing root may not go further aft. Blank: the trailing edge of the root may reach the '
        'root of the first tail, or the end of the fuselage.',
    'Tail roots, rear limit x [m]':
        'The leading edge of the tail roots may not go further aft. Blank: the quarter chord of the root may reach the end '
        'of the fuselage (or of the boom that carries the tail).',
    'Point mass, front limit x [m]':
        'Only used by "Move a point mass". Blank: the nose of the fuselage.',
    'Point mass, rear limit x [m]':
        'Only used by "Move a point mass". Blank: the end of the fuselage.',

    # --- Design mode: requirements and chart (GUI_Sizing.py); performance (GUI_Performance.py) ---------------------------------------
    'Sizing preset':
        'Fills in the runway and safety values for a kind of operation. Every value can still be '
        'changed afterwards.\n\n• Paved runway: friction 0.04 rolling and 0.3 braking, obstacle 15 m, '
        'hover T/W 1.5.\n• Grass field: friction 0.08 and 0.2, obstacle 15 m, hover T/W 1.5.\n'
        '• Small UAV: paved, obstacle 10 m, hover T/W 1.3.\n\nAll of them: approach at 1.3 × the stall '
        'speed on a 3° path, service ceiling where the climb falls to 0.5 m/s. The hover T/W is '
        'filled in only for a design with lift rotors.',
    'Stall speed, at most [m/s]':
        'Highest stall speed the design may have, on the runway, with the landing flaps (or clean '
        'when no landing CL_max is typed). It limits the wing loading: a vertical line in the chart, '
        'allowed to its left.',
    'Cruise speed [m/s]':
        'Speed held in level flight with only a share of the full thrust; the share is the last field of the cruise.',
    'Cruise: altitude [m]':
        'Altitude of the cruise (standard atmosphere).',
    'Cruise: share of the full thrust (0 to 1)':
        'How much of the thrust the propellers have at that speed the cruise may take. 0.75 leaves a '
        'quarter in reserve; 1 = cruise at full power.',
    'Maximum speed [m/s]':
        'Speed held in level flight at full power.',
    'Maximum speed: altitude [m]':
        'Altitude of the maximum speed (standard atmosphere).',
    'Take-off distance, at most [m]':
        'Runway length for the take-off, by the textbook formula (the acceleration at 0.71 of the '
        'lift-off speed). The friction, the obstacle and the flaps are in the Runway card. Leave it '
        'blank for a design that takes off vertically.',
    'Take-off distance counts':
        '• Total over the obstacle: ground run, rotation, transition and climb to the height of the '
        'obstacle.\n• Ground run only: until the wheels leave the ground, the rotation included.\n'
        '\nResults → Performance always lists both.',
    'Landing distance, at most [m]':
        'Runway length for the landing. It limits the wing loading, like the stall speed. The '
        'approach alone takes obstacle height / tan(approach angle), whatever the wing: a shorter '
        'distance is not possible.',
    'Landing distance counts':
        '• Total over the obstacle: approach, flare, free roll and braking.\n'
        '• Ground run only: free roll and braking.',
    'Rate of climb [m/s]':
        'Steady rate of climb at full power.',
    'Climb: altitude [m]':
        'Altitude of the rate of climb (standard atmosphere).',
    'Climb: speed [m/s] (blank = best)':
        'Speed the climb is flown at.\n\nBlank: at every wing loading the speed that needs the least, '
        'from 1.1 × the stall speed up.',
    'Service ceiling [m]':
        'Altitude at which the best rate of climb is still the value in the Runway, flaps and climb '
        'card (0.5 m/s by default).',
    'Sustained turn: load factor':
        'Load factor n held in a level turn at constant speed and full power: lift = n × weight, bank '
        'angle = arccos(1 / n). n = 1.15 is a 30° bank, n = 2 a 60° bank.',
    'Turn: speed [m/s] (blank = cruise)':
        'Speed of the turn.\n\nBlank: the cruise speed.',
    'Turn: altitude [m]':
        'Altitude of the turn (standard atmosphere).',
    'Hover thrust to weight, at least':
        'Largest thrust of all lift rotors together in hover, divided by the weight. It is checked '
        'against the lift rotors of the design; it is no curve of the chart, because the wing does '
        'not matter for it. 1.3 to 2 is usual: the rest is left for climbing, steering and gusts.',
    'Vertical axis':
        '• T/W: thrust / weight.\n• P/W: shaft power / weight, in W per N, at the speed and altitude '
        'of each requirement.\n\nThe suggested point is the lowest one on the axis shown, so it can '
        'change with the axis.',
    'T/W is the':
        "• Static thrust at sea level: every curve is converted with the thrust the design's own "
        'propeller loses with speed and altitude, so that all of them can be compared with one '
        'number, the static thrust.\n• Each at its own speed and altitude: the thrust needed there, as '
        'in most textbook charts. The design then has another T/W for every curve, shown as rings.\n'
        '\nIt does not change P/W.',
    'W/S from [N/m²] (blank = auto)':
        'Lowest wing loading of the chart.\n\nBlank: a fifth of the present or the largest allowed one.',
    'W/S to [N/m²] (blank = auto)':
        'Highest wing loading of the chart.\n\nBlank: enough for the present design, the limits and the '
        'chosen point.',
    'Chosen W/S [N/m²] (blank = suggested)':
        'Wing loading of your own design point. Clicking in the chart fills it in.\n'
        '\nBlank: that of the suggested point.',
    'Chosen T/W (blank = lowest allowed)':
        'Thrust to weight ratio of your own design point, on the axis shown.\n'
        '\nBlank: the lowest that meets every requirement at the chosen wing loading. Used while the '
        'vertical axis is T/W.',
    'Chosen P/W [W/N] (blank = lowest allowed)':
        'Shaft power / weight of your own design point.\n\nBlank: the lowest that meets every '
        'requirement at the chosen wing loading. Used while the vertical axis is P/W.',
    'Runway altitude [m]':
        'Altitude of the runway (standard atmosphere), also used for the largest hover thrust.',
    'Friction, rolling':
        'Friction coefficient of the wheels with the brakes off: about 0.02 to 0.05 on concrete or '
        'asphalt, 0.05 to 0.1 on grass.',
    'Friction, braking':
        'Friction coefficient with the brakes on: about 0.3 to 0.5 on dry concrete, 0.2 on grass.',
    'Obstacle height [m]':
        'Height to clear at the end of the take-off and at the start of the landing. 15 m (50 ft) is '
        'the usual value; 0 = no obstacle.',
    'Rotation before lift-off [s]':
        'Time the aircraft rolls at the lift-off speed while the nose comes up. It adds to the ground '
        'run.',
    'Roll before braking [s]':
        'Time between touch-down and the brakes. It adds to the ground run.',
    'Approach speed / stall speed':
        'Speed over the obstacle as a multiple of the stall speed with the landing flaps. 1.3 is '
        'usual; at least 1.1, the touch-down speed.',
    'Approach angle [deg]':
        'Angle of the approach path below the horizon. 3° is usual; steeper is shorter.',
    'Thrust while braking / static thrust':
        'Thrust left while the brakes are on, as a share of the static thrust: 0 = propellers '
        'stopped, above 0 = idling, below 0 = reverse.',
    'Take-off CL_max (blank = clean)':
        'Largest lift coefficient with the take-off flaps.\n\nBlank: that of the clean aircraft, from '
        'its polar.',
    'Take-off flaps: extra CD':
        'Drag coefficient the take-off flaps add, on the wing area.',
    'Landing CL_max (blank = clean)':
        'Largest lift coefficient with the landing flaps; it also sets the stall speed of the '
        'requirement.\n\nBlank: that of the clean aircraft, from its polar.',
    'Landing flaps: extra CD':
        'Drag coefficient the landing flaps add, on the wing area.',
    'CL while rolling (blank = at α = 0)':
        'Lift coefficient on the ground, before the nose comes up.\n\nBlank: that of the aircraft at an '
        'angle of attack of 0.',
    'Ground runs in the results':
        'How Results → Performance works out the ground run and the braking.\n'
        '\n• Step by step: with the thrust and the drag at every speed.\n'
        '• Textbook formula: one acceleration, at 0.71 of the lift-off (or touch-down) speed.\n'
        '\nThe chart always uses the formula.',
    'Climb left at the service ceiling [m/s]':
        'Rate of climb that defines the service ceiling: 0.5 m/s (100 ft/min) by convention.',
    'Speeds, climb, turns: altitude [m] (blank = flight altitude)':
        'Altitude of the speeds, the climb and the turns in Results → Performance (in the Design mode: of the '
        'requirements filled in from the baseline).\n\nBlank: the altitude of the flight condition.',
    'Aspect ratio (blank = as it is)':
        'Span² / area of the main wing in the chart. Another value gives another polar, from the wing '
        'model of the design; the area follows from the wing loading. Sections keep their share of '
        'the span.\n\nBlank: the present wing.',
    'Taper, tip / root (blank = as it is)':
        'Tip chord / root chord of the main wing in the chart.\n\nBlank: the present wing.',
    'Leading edge sweep [deg] (blank = as it is)':
        "Sweep of the main wing's first section in the chart; the other sections turn with it.\n"
        '\nBlank: the present wing.',
    'When the wing grows':
        'What happens to the drag at another wing area.\n\n• Fuselage, tails and booms keep their drag '
        "area: only the wing's own drag grows with it.\n• CD0 constant (textbook): all drag grows with "
        'the wing area.',
    'CD0 (blank = from the polar)':
        'Zero-lift drag coefficient of the whole aircraft on its wing area.\n'
        "\nBlank: from the polar of the design at every speed, with the mission's extra drag area.",
    'k in CD0 + k CL² (blank = from the polar)':
        'Drag due to lift.\n\nBlank: from the polar of the design at every speed.',
    'Clean CL_max (blank = from the polar)':
        'Largest lift coefficient without flaps.\n\nBlank: from the polar of the design at its stall '
        'speed.',
    'Propeller efficiency (blank = own propeller)':
        'Used for P/W only: power = thrust × speed / efficiency.\n\nBlank: the power per thrust of the '
        "design's own propeller at full power, at every speed and altitude.",
    'Maximum shaft power each [W] (blank = no limit)':
        'Largest shaft power of the motor of one rotor. It limits Results → Performance and the '
        'chart of the Design mode: full power is then the largest thrust that takes no more than this.\n'
        '\nThe mission, the hover and the forward-flight results stay as they are; a note says where '
        'they need more.\n\nBlank: no limit; full power is the largest thrust over the blade pitch.',
}

# 'Role' means something else for a surface and a rotor group
ROLE_HELP = {
    'surfaces':
        'What the surface is.\n\n'
        '• Main wing: gives the lift, and the reference area and chord of the '
        'whole-aircraft coefficients.\n'
        '• Horizontal tail: analysed in the downwash of the main wing.\n'
        '• Vertical tail: a fin (give it X rotation 90°).\n'
        '• Other surface: any other lifting surface (canard, winglet, ...).',
    'rotors':
        'What the rotors do.\n\n'
        '• Lift rotor: thrust up; carries the weight in hover and climb. Designed at the '
        'climb speed and, with Trim on, at the collective that carries the weight.\n'
        '• Propulsion (propeller): thrust forward; designed at the flight speed V and at its '
        'own collective.',
    'fans':
        'What the fans do.\n\n'
        '• Lift fan: thrust up (give it rotation 0, 0, 0). It carries the weight in the hover, vertical '
        'and transition segments of the mission, with lift rotors if there are any; Results → Ducted fans '
        'runs it at the climb speed of Flight & analysis, along its axis.\n'
        '• Propulsion fan: thrust forward (Y rotation −90°); it pushes in wing-borne flight in the mission and '
        'gives the thrust of Results → Performance; Results → Ducted fans runs it at the flight speed V.\n\n'
        'The rpm is the throttle: the fan speed is full throttle. The stability, hover and forward-flight '
        'analyses do not use fans yet.',
}

# Solvers tab, Scope (keys of Main.SCOPES)
SCOPE_HELP = {
    'override':
        'Every component uses the global default model, unless it chooses its own in the '
        'per-component tables.',
    'global':
        'Every component uses the global defaults. The choices in the tables are kept but '
        'not used: handy to compare methods quickly.',
    'component':
        'Every component uses its own choice from the tables; the global defaults are not '
        'used. Picking this fills the tables from the present global defaults.',
}

# Solvers tab, per-component tables (keys of Main.SOLVER_LABELS, and 'areal')
_IN_TABLE = ('\n\nIn this table: the model of this one component. "Global default" follows the '
             'Global defaults card.')
SOLVER_COLUMN_HELP = {
    'aero': HELP['Aerodynamics'] + _IN_TABLE,
    'weight': HELP['Weight'] + _IN_TABLE,
    'rotor': HELP['Rotors, design mode'] + _IN_TABLE,
    'inflow': HELP['Rotor simulator inflow'] + _IN_TABLE,
    'wake': HELP['Rotor wake'] + _IN_TABLE,
    'areal':
        'Areal density of this one component, in kg per m² of planform area (surfaces) or of '
        'wetted area (bodies). Used when its weight model is Areal density. Blank = the '
        'global default of the Global defaults card.',
}

# materials card of a structure: one line per part (names of Main.MATERIAL_PARTS)
PART_HELP = {
    'skin': 'Skin: the outer shell (wrapped round the airfoil of a surface, or round a body).',
    'ribs': 'Ribs: the airfoil-shaped plates across the span of a surface.',
    'struts': 'Strut: the square spanwise bar at mid-chord.',
    'beam': 'Beam: the main spar at 35 % of the chord.',
    'frames': 'Frames: the ring frames / bulkheads along the body.',
    'longerons': 'Longerons: the stringers along the body.',
    'arms': 'Arms: the frame arm tubes. Their material also gives the modulus and the '
            'strength of the arm checks.',
    'hub plates': 'Hub plates: the two plates of the hub (top and bottom).',
    'standoffs': 'Standoffs: the posts that hold the hub plates apart.',
}
PART_HELP = {k: v + _SPEC_SUFFIX for k, v in PART_HELP.items()}

# added sections of a surface (keys of GUI_Design.SECTION_COLUMNS)
SECTION_HELP = {
    'span': 'Span of this section, one side, measured in plan view from where the section '
            'before it ends.',
    'c_tip': 'Chord at the tip of this section. The section starts with the tip chord of the '
             'one before it.',
    'sweep': 'Leading edge sweep of this section, positive backwards.',
    'dihedral': 'Dihedral of this section, positive tip up (for example a polyhedral outer '
                'panel).',
    'twist': 'Twist at the tip of this section, relative to the root chord of the surface (not '
             'to the section before it). Negative = washout.',
    'N': 'Number of ribs in this section, both end ribs included.',
}

# custom arm table of the frame (keys of GUI_Design.ARM_COLUMNS)
ARM_HELP = {
    'angle': 'Angle of the arm from the nose, clockwise seen from above (0° = straight '
             'forward, 90° = to the right).',
    'length': 'Distance from the hub centre to the motor axis at the arm tip [m]. Must be '
              'larger than the hub plate radius.',
}

# point mass table (keys of PointMassEditor.COLUMNS)
POINT_MASS_HELP = {
    'name': 'Name of the item (battery, payload, avionics, ...). A point mass called '
            '"battery" gives its mass to the mission when the battery mass there is blank.',
    'mass': 'Mass of the item [kg].',
    'x': 'Position of the item\'s CG along x: aft from the nose tip [m], in the aircraft '
         'frame.',
    'y': 'Position of the item\'s CG along y: to the right [m], in the aircraft frame.',
    'z': 'Position of the item\'s CG along z: up [m], in the aircraft frame.',
    'useful': 'Tick for useful load (battery, payload): what the aircraft is built to '
              'carry. The empty-weight fraction option (Solvers tab) sizes the structure '
              'from it.',
}

# loading cases (keys of GUI_Design.LoadingCaseEditor.COLUMNS)
LOADING_CASE_HELP = {
    'case': 'Name of the loading case (e.g. "No payload"). Rows with the same name belong to one case, '
            'so a case can change several point masses.',
    'item': 'The point mass this row changes (from the point mass table above).',
    'present': 'Untick to take the point mass out in this case (the payload dropped, the battery '
               'removed). Ticked: it stays, moved to the x given.',
    'x': 'Position along x (aft from the nose tip) the point mass moves to in this case [m]; its y and '
         'z stay. Blank when the row takes it out.',
}

# mission segments (keys of SegmentEditor.COLUMNS)
SEGMENT_HELP = {
    'name': 'Your label for the segment, shown in the results. Optional.',
    'kind': 'What the aircraft does in this segment (fields it needs in brackets):\n\n'
            '• Hover (time): the lift rotors carry the weight.\n'
            '• Vertical climb (end alt., rate): lift rotors, axial climb.\n'
            '• Vertical descent (end alt., rate): lift rotors, axial descent (the vortex ring '
            'state is handled with an empirical fit).\n'
            '• Transition (speed, time): the speed changes from the present speed to the '
            'given one (0 = back to hover); the lift rotors carry the full weight throughout.\n'
            '• Climb (forward) (end alt., speed, rate): climb in forward flight.\n'
            '• Cruise (distance or time, [speed]): level flight; blank speed = best range '
            'speed.\n'
            '• Loiter (time, [speed]): level flight; blank speed = best endurance speed.\n'
            '• Descent (forward) (end alt., speed, rate): descent in forward flight.\n\n'
            'Without a main wing the forward segments are flown on the lift rotors.',
    'h': 'Altitude at the end of a climb or descent segment [m], on the same scale as the '
         'start altitude (not added to it).',
    'V': 'Flight speed of the segment [m/s]. Transition: the speed at its end (0 = back to '
         'hover). Cruise and loiter: blank = the best range / best endurance speed.',
    'rate': 'Climb or sink rate of a climb or descent segment [m/s], positive in both '
            'cases.',
    'time': 'Duration of the segment [s]: hover, transition and loiter; a cruise may be '
            'given by time instead of distance.',
    'dist': 'Ground distance of a cruise segment [km] (or give its time instead).',
}

# materials of the design (keys of MaterialsPanel.ENTRIES)
MATERIAL_HELP = {
    'name': 'Name of the material in this design. The parts\' drop-downs in Components list '
            'it by this name; renaming it here renames it everywhere.',
    'rho': 'Density [kg/m³]. For example: carbon/epoxy about 1550 to 1600, aluminium 2700, '
           'balsa 100 to 200, foam about 30.',
    'E': 'Young\'s modulus (stiffness) [GPa]. Used for the deflection and vibration checks '
         'of the multicopter arms. For example: aluminium 69, woven carbon about 50 to 70. '
         'May be left blank when not needed.',
    'sigma': 'Allowable (ultimate) strength [MPa], used for the arm bending check (margin of '
             'safety). May be left blank when not needed.',
    'note': 'Free text: source, layup, supplier, ... Not used in any calculation.',
}


def help_text(label):
    '''The explanation of an input label (None when there is none).'''
    return HELP.get(label)


def missing(*specs):
    '''Labels of field lists [(key, label, type), ...] that have no explanation in HELP.'''
    return [label for spec in specs for _, label, _ in spec if label not in HELP]


# ------------------------------------------------------------------------------
# The ⓘ button and its explanation window
# ------------------------------------------------------------------------------
class _Tip:
    '''The one explanation window that can be open at a time.'''
    window = None              # the Toplevel, or None
    owner = None               # the InfoButton it belongs to
    pinned = False             # opened by a click (stays until closed)
    job = None                 # (button, after id) of a pending hover
    bound = False              # the application-wide bindings are made
    fonts = None               # (bold, small) fonts of the window
    icons = None               # (normal, hover) images of the button; () = use the ⓘ character


def _icons(widget):
    '''
    The button images: a filled blue circle with a white "i", drawn large and
    scaled down so it stays crisp at any display scaling. () when Pillow is
    not available (the button then shows the ⓘ character).
    '''
    if _Tip.icons is None:
        try:
            from PIL import Image, ImageDraw, ImageTk
        except ImportError:
            _Tip.icons = ()
            return _Tip.icons
        size = max(12, round(tkfont.nametofont('TkDefaultFont').metrics('linespace') * 0.8))
        S = 8 * size
        icons = []
        for colour in (COLOUR, HOVER):
            im = Image.new('RGBA', (S, S), (0, 0, 0, 0))
            draw = ImageDraw.Draw(im)
            draw.ellipse((0, 0, S - 1, S - 1), fill=colour)
            r = 0.09 * S                                       # the dot of the i
            draw.ellipse((S / 2 - r, 0.27 * S - r, S / 2 + r, 0.27 * S + r), fill='white')
            w = 0.075 * S                                      # its stem
            draw.rectangle((S / 2 - w, 0.42 * S, S / 2 + w, 0.78 * S), fill='white')
            icons.append(ImageTk.PhotoImage(im.resize((size, size), Image.LANCZOS),
                                            master=widget._root()))
        _Tip.icons = tuple(icons)
    return _Tip.icons


def hide(_event=None):
    '''Close the explanation window (and forget a pending hover).'''
    if _Tip.job is not None:
        button, job = _Tip.job
        _Tip.job = None
        try:
            button.after_cancel(job)
        except tk.TclError:
            pass
    if _Tip.window is not None:
        try:
            _Tip.window.destroy()
        except tk.TclError:
            pass
    _Tip.window, _Tip.owner, _Tip.pinned = None, None, False


def _fonts():
    if _Tip.fonts is None:
        base = tkfont.nametofont('TkDefaultFont').actual()
        _Tip.fonts = (tkfont.Font(family=base['family'], size=base['size'], weight='bold'),
                      tkfont.Font(family=base['family'], size=max(base['size'] - 1, 7)))
    return _Tip.fonts


def _click_anywhere(event):
    '''A click outside the pinned window and its button closes it.'''
    if _Tip.window is None or not _Tip.pinned:
        return
    widget = str(event.widget)
    if widget == str(_Tip.owner) or widget.startswith(str(_Tip.window)):
        return
    hide()


def _bind_globals(widget):
    if _Tip.bound:
        return
    root = widget._root()
    root.bind_all('<Button-1>', _click_anywhere, add='+')
    for sequence in ('<MouseWheel>', '<Escape>', '<<NotebookTabChanged>>'):
        root.bind_all(sequence, hide, add='+')
    _Tip.bound = True


def _show(button, pinned):
    hide()
    bold, small = _fonts()
    win = tk.Toplevel(button)
    win.withdraw()
    win.wm_overrideredirect(True)
    try:
        win.transient(button.winfo_toplevel())
    except tk.TclError:
        pass
    box = tk.Frame(win, background=TIP_BG, highlightthickness=1, highlightbackground=TIP_EDGE,
                   highlightcolor=TIP_EDGE)
    box.pack(fill='both', expand=True)
    width = tkfont.nametofont('TkDefaultFont').measure('0' * 62)
    tk.Label(box, text=button.title, font=bold, background=TIP_BG, justify='left',
             wraplength=width).pack(anchor='w', padx=10, pady=(8, 3))
    tk.Label(box, text=button.text, background=TIP_BG, justify='left',
             wraplength=width).pack(anchor='w', padx=10, pady=(0, 6))
    tk.Label(box, text='Click to close' if pinned else 'Click the %s to keep this open' % ICON,
             font=small, foreground='gray', background=TIP_BG).pack(anchor='e', padx=10, pady=(0, 6))
    for widget in [win, box] + box.winfo_children():
        widget.bind('<Button-1>', lambda e: (hide(), 'break')[1])

    # right of the button; to its left or higher up when it would leave the main window
    win.update_idletasks()
    w, h = win.winfo_reqwidth(), win.winfo_reqheight()
    root = button._root()
    right = max(root.winfo_rootx() + root.winfo_width(), button.winfo_rootx() + 1)
    bottom = max(root.winfo_rooty() + root.winfo_height(), button.winfo_rooty() + 1)
    x = button.winfo_rootx() + button.winfo_width() + 6
    y = button.winfo_rooty() - 6
    if x + w > right:
        x = max(button.winfo_rootx() - w - 6, root.winfo_rootx())
    if y + h > bottom:
        y = max(bottom - h, root.winfo_rooty())
    win.geometry('+%d+%d' % (x, y))
    win.deiconify()
    win.lift()
    _Tip.window, _Tip.owner, _Tip.pinned = win, button, pinned


class InfoButton(ttk.Label):
    '''
    A small ⓘ that explains an input: hover to read, click to keep it open.
    title is the heading of the explanation (usually the input's label).
    '''

    def __init__(self, parent, title, text):
        icons = _icons(parent)
        if icons:
            super().__init__(parent, image=icons[0], cursor='hand2', takefocus=0, padding=(1, 0))
        else:
            super().__init__(parent, text=ICON, foreground=COLOUR, cursor='hand2',
                             font=('Segoe UI Symbol', 10), takefocus=0, padding=(1, 0))
        self.title, self.text = title, text
        _bind_globals(self)
        self.bind('<Enter>', self._enter)
        self.bind('<Leave>', self._leave)
        self.bind('<Button-1>', self._click)
        self.bind('<Destroy>', self._destroyed)

    def _look(self, hover):
        if _Tip.icons:
            self.configure(image=_Tip.icons[1 if hover else 0])
        else:
            self.configure(foreground=HOVER if hover else COLOUR)

    def _enter(self, _event=None):
        self._look(True)
        if _Tip.owner is self:
            return
        if _Tip.job is not None:
            hide()
        _Tip.job = (self, self.after(DELAY, self._hovered))

    def _hovered(self):
        _Tip.job = None
        _show(self, pinned=False)

    def _leave(self, _event=None):
        self._look(False)
        if _Tip.job is not None and _Tip.job[0] is self:
            self.after_cancel(_Tip.job[1])
            _Tip.job = None
        if _Tip.owner is self and not _Tip.pinned:
            hide()

    def _click(self, _event=None):
        if _Tip.owner is self and _Tip.pinned:
            hide()
        else:
            _show(self, pinned=True)
        return 'break'

    def _destroyed(self, _event=None):
        if _Tip.owner is self or (_Tip.job is not None and _Tip.job[0] is self):
            hide()


def info(parent, label, text=None, title=None):
    '''An InfoButton explaining label (text, or HELP[label]); None when there is no explanation.'''
    text = text or HELP.get(label)
    if not text:
        return None
    return InfoButton(parent, title or label, text)


def labelled(parent, label, text=None, title=None, **label_options):
    '''A frame holding the label and its ⓘ side by side (for headings above table entries).'''
    frame = ttk.Frame(parent)
    ttk.Label(frame, text=label, **label_options).pack(side='left')
    button = info(frame, label, text, title)
    if button is not None:
        button.pack(side='left', padx=(2, 0))
    return frame

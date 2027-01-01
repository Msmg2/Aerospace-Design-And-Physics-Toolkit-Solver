'''
ADAPTS stability and control: START HERE.

This file is the guide to the stability code in the Controls folder. It holds
no calculation code: every function sits in a small file in one of the
subfolders and is imported here under a short name, so
    import AircraftStability as STB
    model = STB.aircraft_model(...);   STB.static_analysis(model, cg, W, V)
Main.run_stability builds the model from the aircraft dict and runs it.
(Named AircraftStability, not Stability: the empty Design/Stability.py comes
first on the import path.) The plan, the decisions and the stages are in
Docs/Stability_Plan.md. Built so far: Stage 1 (static stability of a fixed-wing
aircraft), Stage 2 (its modes and timescales), Stage 3 (rotorcraft in hover,
Main.run_hover) and Stage 4 (rotorcraft in forward flight and the lift + cruise
transition, Main.run_forward).

Contents
    1. Folder map, in reading order
    2. The model
    3. Axes, signs and units
    4. Sources and what was not checked
    5. Adding a term
    6. The hover model
    7. The forward-flight and transition model

==============================================================================
1. Folder map, in reading order
==============================================================================
AircraftStability.py       this guide and the imports

StabilityCharts/           the charts and empirical formulas (no aircraft dict)
  ControlEffectiveness.py  flap_effectiveness: tau (Nelson Fig. 2.21)
  Multhopp.py              upwash_gradient (Fig. 2.13), lamb_k2_k1 (Fig. 2.12),
                           multhopp_moment (eqs. 2.29, 2.31)
  Downwash.py              DOWNWASH_MODELS, downwash_gradient (DATCOM or
                           2 CL_a / pi AR), fin_sidewash (Section 2.6)
  BodyEmpirical.py         body_yaw_moment (Raymer), wing_position_dihedral
                           (DATCOM)
  WingLateral.py           dihedral_effect (Fig. 3.11), aileron_yaw_factor
                           (Fig. 3.12), roll_damping, yaw_damping_profile,
                           aileron_power (eq. 2.96)
  PropellerNormalForce.py  propeller_side_force_factor, ..._normal_force_slope,
                           ..._thrust_factor (Gudmundsson 24.2.11)

StabilityModel/            the model of a design, from the aircraft dict
  Axes.py                  G, MIRROR, unit, to_nelson, stability_rotation
  SurfaceGeometry.py       planform_data, span_fraction, wing_section_at,
                           quarter_chords, tail_distances
  Wings.py                 main_wings: the main wing panels and their
                           lateral terms (Nelson Table 3.4), ailerons
  Tails.py                 surface_panels, tail_eta, ETA_BEHIND, CONTROL_KINDS:
                           tails and other surfaces, eta, downwash, sidewash,
                           elevator and rudder
  Bodies.py                body_items, tail_flow: Multhopp, Raymer, the
                           wing-position term, drag
  Propellers.py            propeller_items, upwash_at, slipstream
  Build.py                 aircraft_model: all of it together

StaticAnalysis/            what is done with the model
  Loads.py                 STATE0, loads: forces and moments at any state;
                           aero_force (the thrust taken out)
  Trim.py                  trim, natural_trim, aero_coefficients,
                           has_elevator, control_limit, wind_axes
  Derivatives.py           derivatives (with the breakdown), LONGITUDINAL,
                           LATERAL, MEANING, STABLE_SIGN, GROUP_LABELS,
                           component_groups, by_group, neutral_point_slope
  Static.py                static_analysis (neutral point, static margin,
                           manoeuvre point), static_curves
  Sweeps.py                cg_sweep (with the loading cases), speed_sweep

DynamicAnalysis/           the modes and timescales (Stage 2)
  StateSpace.py            stability_inertia, dimensional (Nelson Tables 4.2,
                           5.1), longitudinal_matrices (eq. 4.50 kept whole),
                           lateral_matrices (eq. 5.27-5.29, with Ixz)
  Modes.py                 modal_decomposition (the AE695 pattern), mode_numbers,
                           modes, name_longitudinal, name_lateral
  Approximations.py        Nelson's phugoid, Lanchester, short period, roll,
                           spiral and Dutch roll approximations
  FlyingQualities.py       CLASSES, CATEGORIES, rate: MIL-F-8785C levels
                           (Nelson Tables 4.7, 4.8, 4.10, 5.4-5.6)
  Responses.py             expm, zoh, simulate, response (steps, pulses,
                           initial disturbances)
  Timescales.py            timescales (T1, T2, T3 of the AE341 notes), mode_times
  Dynamics.py              state_models, dynamic_analysis, mode_tracks (the
                           modes along the CG and speed sweeps), roots_at

HoverAnalysis/             any design with lift rotors in hover (Stage 3)
  Spin.py                  spin_directions: which way every rotor turns
  RotorCoefficients.py     HoverRotor: thrust, torque and their slopes near
                           hover, from the BEM models
  HoverTrim.py             hover_trim: rotor thrusts and attitude
  HoverDynamics.py         equations (nonlinear rigid body), linearise
                           (numerical Jacobian, breakdown by effect),
                           named_derivatives
  HoverModes.py            hover_modes (block by block, named by participation),
                           hover_approximations (Padfield)
  HoverQualities.py        rate_hover, climb_rating (ADS-33 from Padfield)
  Stabiliser.py            mixer (lift, roll, pitch, yaw commands), authority,
                           stabilise (attitude and rate feedback)
  Hover.py                 hover_analysis, hover_sweeps

TransitionAnalysis/        any design with lift rotors from hover to cruise (Stage 4)
  RotorMap.py              RotorMap: a lift rotor at any collective, advance ratio
                           and axial flow, from the simulator, joined to hover
  LiftRotors.py            LiftRotors: all of them, force and moment at any motion
  Airframe.py              WingedAirframe (the Stage 1 model with stall), DragAirframe
  PropellerMap.py          PropellerMap: power, largest thrust, dT/dV
  Allocation.py            Allocation: who balances, rotors or surfaces (CONTROL_RULES)
  ForwardTrim.py           Vehicle, Rules (ATTITUDE_RULES), trim_at, stop_speed
  ForwardDynamics.py       forces, linearise_forward (breakdown by part),
                           forward_derivatives
  ForwardModes.py          forward_modes (hover or aeroplane names), rate_forward
  Wakes.py                 WakeModel: the rotor wakes on the other parts (option)
  Forward.py               forward_point, forward_sweep, forward_sweeps,
                           forward_gains, forward_responses
  TransitionFlight.py      fly_transition: out and back in time
Its rotor points come from Aerodynamics/Rotor/SimulationBatch.py.

Elsewhere: Design/Inertia.py (moments of inertia from the weight build-up,
shown with the weight); Main.run_stability (the aircraft dict -> this code).

==============================================================================
2. The model
==============================================================================
The aircraft is a set of components, each giving a force and a moment for
any flight state (StaticAnalysis.Loads):
  lifting surfaces  from each surface's own linear aerodynamics
                    (Aerodynamics.SurfaceAero: lift slope, zero-lift angle,
                    Cm_ac, aerodynamic centre, CD0, span efficiency); lift
                    across and drag along the local air velocity at the
                    aerodynamic centre, with eta (0.9 behind the main wing
                    unless typed in), the main wing's downwash at a horizontal
                    tail (DATCOM by default; lagging by l_t / V for the
                    alpha-dot terms), the sidewash at a fin, the elevator and
                    rudder. Tails: one panel per side, with the rotation terms
                    (omega x r) that give the damping. The main wing: one
                    panel on the centre plane without rotation terms, plus
                    Nelson's formulas for its lateral terms (Table 3.4) --
                    as Nelson's Tables 3.3 and 3.4, where the tail alone
                    gives the pitch damping.
  bodies            Multhopp's moment in the wing's upwash and downwash,
                    Raymer's Cn_beta, the wing-position Cl_beta, drag.
  propellers        thrust (balancing the drag; d T / d V from the BEM rotor
                    at the trimmed collective), the normal force in the
                    wing's upwash, and the slipstream raising eta on the
                    surfaces in it (from the Rotor Wake results).
  lift rotors       stopped in wing-borne flight: no force.
Trim (StaticAnalysis.Trim): alpha, elevator and thrust for lift = weight,
thrust = drag, no pitching moment. Derivatives (StaticAnalysis.Derivatives):
central differences of the summed forces and moments at the trim, so the
breakdown by component adds up to the total; they reproduce Nelson's
closed-form tail terms (checked in Validation.py).

==============================================================================
3. Axes, signs and units
==============================================================================
Geometry: the aircraft frame (x aft, y right, z up, origin at the nose).
Results: Nelson's stability axes (x forward along the trim velocity, y
right, z down), derivatives per rad, rates nondimensional as p b / 2V,
q c / 2V, r b / 2V, alpha-dot c / 2V. Controls positive as Nelson: elevator
trailing edge down, rudder giving a side force to the right (nose left),
ailerons giving a right-wing-down rolling moment. Positions along x as
fractions of the main wing's MAC from its leading edge (h).

==============================================================================
4. Sources and what was not checked
==============================================================================
Nelson, Flight Stability and Automatic Control (2nd ed.): Figs. 2.12 and 2.13
read off the printed pages (a few per cent reading error), Figs. 2.21, 3.11
and 3.12 measured on them in pixels (about 0.5 %), eqs. 2.29, 2.31, 2.96,
Tables 3.3 and 3.4 (without the factor 2 in the yaw of the ailerons, see
WingLateral), Examples 2.4 and 3.1 (Validation.py). Pearson, NACA Technical
Note 589 (1937): the yaw of the ailerons. Gudmundsson, General Aviation Aircraft Design (2022):
Section 24.2.11 (propeller normal force) and Example 24-3 (Multhopp, SR22).
Not in Books/Past, so not checked against a page: the DATCOM downwash
formula and the DATCOM wing-position Cl_beta (the forms quoted by Roskam),
Raymer's body Cn_beta (it replaces Nelson's Fig. 2.29 nomogram, which
cannot be read reliably from the scan).

==============================================================================
5. Adding a term
==============================================================================
A chart or a formula: a function in the StabilityCharts file of its topic
(or a new file there), imported here. A new kind of contribution: its numbers
in the model (StabilityModel), its force and moment in Loads.loads under its
component's name -- the derivatives, the breakdown and the trim then include
it without further changes.

==============================================================================
6. The hover model
==============================================================================
Any design with lift rotors, the propellers stopped, in still air: a rigid body
carried by its rotors. Every rotor gives a thrust along its axis, a torque
against its rotation, an in-plane force and hub moments, from the speed of its
own hub (V + omega x r): the pitch and roll damping of a multicopter comes from
the rotors on one side climbing and on the other side sinking. The slopes come
from the design-mode BEM model (axial flow) and the simulator (edgewise flow),
see RotorCoefficients. Trim: thrusts and attitude for no net force and moment.
A and B: central differences of the nonlinear equations, 8 states u v w p q r
phi theta in Nelson's body axes (x forward, y right, z down).
Optional: the download of the wakes on the surfaces, an attitude stabiliser.
Left out: airframe drag (its slope is zero at hover), motor lag, dynamic
inflow, rotor on rotor interference, ground effect, the blade flapping due to
the airframe's own pitch and roll rates.
Source: Padfield, Helicopter Flight Dynamics (2nd ed.): the heave damping
(eq. 2.61), the hover phugoid (eqs. 4.126 to 4.132, Tables 4.4, 4.5), the
ADS-33 limits (Fig. 2.39, read off the figure; Tables 6.4, 6.5).
A new force on the airframe: add it to rotor_wrench or equations in
HoverDynamics under its own effect name; the breakdown then includes it.

==============================================================================
7. The forward-flight and transition model
==============================================================================
The same rigid body and states as in hover, now with the airframe and the
propellers of Stage 1 beside the lift rotors, at any speed from hover to cruise.
  lift rotors    thrust, torque, in-plane force and hub moments from the simulator
                 (no cyclic pitch) at the flow of each hub; joined to the hover analysis
                 so that both give the same at zero speed
  airframe       StaticAnalysis.Loads, with a stall added to every surface (the
                 lift levels off at CL_max, then a flat plate); a design without a
                 main wing has drag only
  propellers     thrust along their axis, normal force, d T / d V at the trimmed collective
Trim: six equations; the attitude is free when propellers push, so a rule sets it (hold
an angle of attack, fuselage level, lowest power). Moments are shared between the
rotors and the surfaces by a second rule. The lift rotors stop at 1.2 times the stall
speed, or when the wing can carry the weight. A and B: central differences; with the lift
rotors stopped they give the roots of Stage 2, at zero speed those of Stage 3.
Optional: the rotor wakes on the other parts, the stabiliser, the flight in time.
Left out: motor lag, dynamic inflow, blade flapping due to the airframe's own rates,
steep descent, turns, wind, the drag of stopped rotors.
Source: Padfield, Helicopter Flight Dynamics (2nd ed.): heave damping in forward
flight (eq. 2.67), the Lynx and Puma matrices and their roots (Appendix 4B.3).
A new force on the airframe: put it in Loads.loads (section 5) or, for a design without a
main wing, in the items of DragAirframe (Main.forward_vehicle); the breakdown by part
then includes it.
'''
# StabilityCharts/
from StabilityCharts.ControlEffectiveness import TAU_RATIO, TAU_VALUE, flap_effectiveness
from StabilityCharts.Multhopp import upwash_gradient, lamb_k2_k1, multhopp_moment
from StabilityCharts.Downwash import DOWNWASH_MODELS, downwash_gradient, fin_sidewash
from StabilityCharts.BodyEmpirical import body_yaw_moment, wing_position_dihedral
from StabilityCharts.WingLateral import (dihedral_effect, aileron_yaw_factor, chord_moment, roll_damping,
                                         yaw_damping_profile, aileron_power)
from StabilityCharts.PropellerNormalForce import (propeller_side_force_factor, propeller_normal_force_slope,
                                                  propeller_thrust_factor)

# StabilityModel/
from StabilityModel.Axes import G, MIRROR, unit, to_nelson, stability_rotation
from StabilityModel.SurfaceGeometry import (planform_data, span_fraction, wing_section_at, quarter_chords,
                                            tail_distances)
from StabilityModel.Wings import main_wings
from StabilityModel.Tails import CONTROL_KINDS, ETA_BEHIND, tail_eta, surface_panels
from StabilityModel.Bodies import body_items, tail_flow
from StabilityModel.Propellers import propeller_items, upwash_at, slipstream
from StabilityModel.Build import aircraft_model

# StaticAnalysis/
from StaticAnalysis.Loads import STATE0, loads, induced_velocity, aero_force
from StaticAnalysis.Trim import trim, natural_trim, aero_coefficients, has_elevator, control_limit, wind_axes
from StaticAnalysis.Derivatives import (LONGITUDINAL, LATERAL, COEFFS, MEANING, STABLE_SIGN, GROUP_LABELS,
                                        derivatives, perturbed_state, coefficients, neutral_point_slope,
                                        component_groups, by_group)
from StaticAnalysis.Static import static_analysis, static_curves
from StaticAnalysis.Sweeps import SWEEP_KEYS, cg_sweep, speed_sweep

# DynamicAnalysis/
from DynamicAnalysis.StateSpace import (LONG_STATES, LONG_CONTROLS, LAT_STATES, LAT_CONTROLS, STATE_LABELS,
                                        stability_inertia, dimensional, longitudinal_matrices, lateral_matrices)
from DynamicAnalysis.Modes import modal_decomposition, mode_numbers, modes, name_longitudinal, name_lateral
from DynamicAnalysis.Approximations import (phugoid, lanchester, short_period, roll, spiral, dutch_roll,
                                            approximations)
from DynamicAnalysis.FlyingQualities import (CLASSES, CATEGORIES, CLASS_LABELS, CATEGORY_LABELS, WORSE, rate,
                                             level_text, spiral_minimum, roll_maximum, dutch_roll_minimum)
from DynamicAnalysis.Responses import expm, zoh, simulate, response
from DynamicAnalysis.Timescales import timescales, mode_times
from DynamicAnalysis.Dynamics import (LONG_OUTPUTS, LAT_OUTPUTS, thrust_derivatives, state_models, named_modes,
                                      standard_responses, dynamic_analysis, mode_tracks, roots_at)

# HoverAnalysis/
from HoverAnalysis.Spin import SPIN_LABELS, spin_directions
from HoverAnalysis.RotorCoefficients import CONTROLS_HOVER, SLOPES, HoverRotor
from HoverAnalysis.HoverTrim import hover_trim, limits_along
from HoverAnalysis.HoverDynamics import (STATES as HOVER_STATES, EFFECTS, DERIVATIVES as HOVER_DERIVATIVES, inertia_tensor,
                                         rotor_wrench, equations, linearise, named_derivatives)
from HoverAnalysis.HoverModes import FAMILIES, LONG_FAMILIES, hover_modes, approximations as hover_approximations
from HoverAnalysis.HoverQualities import rate_hover, climb_rating
from HoverAnalysis.Stabiliser import (AXES as HOVER_AXES, AXIS_UNITS as HOVER_AXIS_UNITS, GAINS, CONTROLLERS, mixer,
                                      authority, suggested_gains, stabilise)
from HoverAnalysis.Hover import (HOVER_OUTPUTS, SWEEPS as HOVER_SWEEPS, SWEEP_DERIVATIVES as HOVER_SWEEP_DERIVATIVES,
                                 hover_responses, hover_analysis, hover_sweeps)

# TransitionAnalysis/
from Rotor.SimulationBatch import BATCH_INFLOW
from TransitionAnalysis.RotorMap import RotorMap
from TransitionAnalysis.LiftRotors import LiftRotors
from TransitionAnalysis.Airframe import WingedAirframe, DragAirframe, air_angles
from TransitionAnalysis.PropellerMap import PropellerMap
from TransitionAnalysis.Allocation import CONTROL_RULES, Allocation
from TransitionAnalysis.ForwardTrim import (ATTITUDE_RULES, MODES as FLIGHT_MODES, MARGIN as STOP_MARGIN, IDLE, Vehicle, Rules,
                                            trim_at, stop_speed, shaft_power, path_velocity)
from TransitionAnalysis.ForwardDynamics import (COMMANDS, COMMAND_UNITS, PARTS as FORWARD_PARTS, FORWARD_DERIVATIVES, forces,
                                                rates_of_change, linearise_forward, forward_derivatives)
from TransitionAnalysis.ForwardModes import forward_modes, rate_forward, is_longitudinal
from TransitionAnalysis.Wakes import WakeModel
from TransitionAnalysis.Forward import (GAIN_RULES, FORWARD_SWEEPS, FORWARD_OUTPUTS, trim_with_wakes, forward_gains, forward_authority,
                                        forward_point, forward_sweep, tracks as forward_tracks, forward_sweeps,
                                        forward_responses)
from TransitionAnalysis.TransitionFlight import PHASES, fly_transition

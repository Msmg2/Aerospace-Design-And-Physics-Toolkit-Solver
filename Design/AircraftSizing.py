'''
Performance and sizing of a design with a main wing: what it can do (A -> B), the T/W (or P/W)
against W/S chart of what it is asked to do, and the design resized for it (B -> A, Stages 5a
to 5c of Docs/Inverse_Plan.md).

This file is the guide to the folders Performance/, SizingChart/ and Resizing/ and imports
their functions, so Main.py and the GUI use one name for all of them (SZ). The analyses of the
aircraft dict are in Main.py (performance_airplane, run_performance, run_sizing, run_resize);
only Resizing/ changes one, always a copy.

    1. Folder map, in reading order
    2. How a result is made
    3. Equations
    4. Sources and what was not checked
    5. Adding a requirement or a target

==============================================================================
1. Folder map, in reading order
==============================================================================
Performance/               what a given design can do
  Airplane.py              Airplane: weight, polar, take-off and landing flaps, propulsion
  Thrust.py                Propulsion: thrust and shaft power at full power, with the largest
                           power of the motors; hover_thrust of a lift rotor; CombinedMap of
                           propellers with ducted fans (Propulsion/EDF.py FanMap)
  LevelFlight.py           speed_limits, level_curve (stall, highest speed, best L/D, power)
  Climb.py                 climb_at, climb_curve, climb_profile (ceilings, time to climb)
  Turn.py                  load_factor, turn_curve
  TakeOff.py               average_run, stepped_run, arc, climb_out, take_off
  Landing.py               air_part, landing
  Report.py                the log and the results table
SizingChart/               what the requirements need
  Requirements.py          REQUIREMENTS, PRESETS, the choices, check
  WingShape.py             wing_numbers, reshape: another area, aspect ratio, taper, sweep
  Curves.py                the textbook formulas of the curves (any units, no aircraft)
  Needs.py                 Conditions, curve, limit: the formulas with the drag and the
                           propeller of a design
  Chart.py                 sizing_chart: all curves, the suggested and the chosen point
  Report.py                the log and the results tables
Resizing/                  another design that does it
  Targets.py               TARGETS, the choices, FILLS (typical tail volumes), check
  TailVolume.py            volume, tail_area, tail_arm
  Moves.py                 build: another wing area, tails, places, fuselage, battery, rotors; measure
  Limits.py                Limits: how far the wing, the tails and a point mass may go
  Rotors.py                Similar, resized: a rotor made stronger or weaker; thrust_factor: how strong
                           the propellers must be; room: how large the lift rotors may get
  Energy.py                battery_mass; stretch_factor, stretched: the mission for a range or an endurance
  Powertrain.py            Powertrain: battery and rotors as functions of the mass of the design
  Solve.py                 Resizer: the design that closes, the place that gives the margin,
                           the closest design in a conflict
  Report.py                the before / after table, the notes and the log

==============================================================================
2. How a result is made
==============================================================================
Main.performance_airplane turns the aircraft dict into an Airplane: the mass of run_weight,
the whole-aircraft polar of aircraft_polar, the mission's extra drag area, and the propellers
as a PropellerMap with the largest shaft power of every group (rotors, P_max).
run_performance asks that Airplane for everything in Performance/. run_sizing builds the
same Airplane, with another wing shape or other drag numbers when they are typed, and
gives it to sizing_chart.
run_resize gives a Resizer three things: how to weigh a design (run_weight), how to find its
static margin (Main._MarginOf: the stability model of run_stability) and the wing loading of
the chart. The Resizer searches; run_resize then works out the chart and the aerodynamics of
the new design and lets it search again, until neither changes.
With a battery or rotors to size the Resizer also gets a Powertrain. After every pass
Main._PowerNeeds flies the mission with the new design (run_mission) and collects its energy,
its peak power and every thrust that the mission, the chart and the hover ask for; from them come
the battery and the size of the rotors at that mass. A design without a main wing (a
multicopter) goes the same way, with only the battery and the lift rotors to size.

==============================================================================
3. Equations
==============================================================================
Level flight and turn   T = D(V, L = n W)
Climb                   sin(gamma) = (T - D) / W,  L = W cos(gamma),  rate = V sin(gamma)
Turn                    radius = V^2 / (g sqrt(n^2 - 1)),  turn rate = g sqrt(n^2 - 1) / V
Ground run              a = g (T/W - D/W - mu (1 - L/W)),  s = integral of V / a dV
Chart                   T/W = q CD0_w / (W/S) + q f / W + k (n W/S) / q + V_climb / V
    CD0_w  zero-lift drag coefficient of the main wing (with its flaps)
    f      drag area of everything else: it does not grow with the wing (drag rule 'size');
           with 'constant' all of it is in CD0_w, as in the textbook
Static thrust           (T/W) x T(0, sea level) / T(V, h), from the design's own propeller
Shaft power             (P/W) = (T/W) x P(V, h) / T(V, h), or (T/W) x V / (typed efficiency)
Tail volumes            V_H = S_H l_H / (S c),  V_V = S_V l_V / (S b)
Resized wing            S = m(S) g / (W/S): the mass m depends on S (and on the tails)
Static margin           SM = (x_np - x_cg) / c; both change with the place of the wing
Battery                 m = max(E / (1 - reserve), P_max / C_max) / (energy per mass)
Rotor of another size   T ~ R^4 W^2,  P ~ R^5 W^3,  Q ~ R^5 W^2 at the same V / (W R)

==============================================================================
4. Sources and what was not checked
==============================================================================
S. Gudmundsson, General Aviation Aircraft Design, 2nd ed.: constraint diagram (section
3.2), climb (chapter 19), take-off (chapter 18), landing (chapter 23). C. D. Perkins and R. E.
Hage, Airplane Performance, Stability and Control, chapter 4, in the checks. Typical tail volumes:
Gudmundsson, Table 11-4, and the MIT notes named in Resizing/Targets.py. The checks are in
Validation.py (performance_checks, sizing_checks, resizing_checks, powertrain_checks).
Left out: the ground effect, wind and runway slope, the strength of the structure in a
turn, the trim drag, the falling battery voltage, and, in the chart, the Reynolds number of a
wing of another size. Resizing keeps the thickness of every part of the structure, the number
of ribs, the frame of a multicopter, the pitch and the blade shape of the rotors (a new diameter or
a new speed only), and the mass of a rotor follows one simple rule; it does not look for parts
that touch each other apart from the wing root, the tails and the discs of the lift rotors.

==============================================================================
5. Adding a requirement or a target
==============================================================================
Add it to REQUIREMENTS, its settings to Main.SIZING and its curve to Needs.curve (or
its W/S limit to Needs.limit and SPEED_LIMITS); then its fields in functional/GUI_Sizing.py.
A target for the resized design: add it to TARGETS, its settings to Main.RESIZE, the change that
gives it to Moves.build and its equation to Resizer.settle; then its fields in GUI_Resize.py.
'''
# Performance/
from Performance.Airplane import CONFIGS, Airplane
from Performance.Thrust import Propulsion, hover_thrust, CombinedMap
from Performance.LevelFlight import speed_limits, level_curve
from Performance.Climb import climb_at, climb_curve, climb_profile
from Performance.Turn import load_factor, turn_curve
from Performance.TakeOff import METHODS, average_run, stepped_run, arc, climb_out, take_off
from Performance.Landing import air_part, landing
from Performance.Report import report as performance_report, table as performance_table

# SizingChart/
from SizingChart.Requirements import (REQUIREMENTS, SPEED_LIMITS, DISTANCES, DRAG_RULES, BASES, AXES, PRESETS, preset, active,
                                      check)
from SizingChart.WingShape import wing_numbers, reshape
from SizingChart.Curves import (thrust_level, thrust_run, take_off_total, thrust_total, wing_loading_stall, landing_total,
                                wing_loading_landing)
from SizingChart.Needs import Conditions, curve, limit
from SizingChart.Chart import sizing_chart
from SizingChart.Report import report as sizing_report, point_table, requirement_table

# Resizing/
from Resizing.Targets import (TARGETS, ARMS, MARGIN_AT, WING_AREAS, MOVES, TAIL_RULES, GIVES, CONFLICTS, FUSELAGE_RULES, FILLS,
                              BATTERIES, PROPULSIONS, ROTOR_BY, ROTOR_MASSES, ROTOR_RULES, CHOICES as RESIZE_CHOICES, wanted,
                              check as check_resize)
from Resizing.TailVolume import volume, tail_area, tail_arm
from Resizing.Moves import build, measure, start as start_changes, tidy
from Resizing.Limits import Limits
from Resizing.Rotors import Similar, factors, resized, ScaledMap, thrust_to, thrust_factor, room
from Resizing.Energy import STRETCHED, battery_mass, shares, stretch_factor, stretched
from Resizing.Powertrain import Line, Powertrain, point_mass
from Resizing.Solve import Resizer
from Resizing.Report import report as resize_report, notes as resize_notes, table as resize_table, share_text as resize_share_text

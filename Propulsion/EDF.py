'''
ADAPTS electric ducted fans: START HERE.

Guide and entry file of the folder Propulsion. It holds no calculation code: it
imports the functions of the subfolder DuctedFan, so that "import EDF" and
EDF.BasicEDF work wherever the folder Propulsion is on the import path
(Main.py, Validation.py and the GUI put it there).

1. Folder map
-------------
DuctedFan/OneD.py      radii, BasicEDF, ReverseDesign
                       the fan at one operating point (written 2026-12-28)
DuctedFan/FanLine.py   blade, operating_point, throttle_phi, zero_thrust_j
                       a fixed blade at any speed and rpm
DuctedFan/FanGroup.py  size, check, blade_of, point, sweep, lines
                       one fan group of a design (aircraft['fans'], Main.py)
DuctedFan/FanPower.py  full, trim, rpm_for, at_power, duct_area, FanMap
                       full throttle, the rpm for a thrust, the fan at a shaft power,
                       the duct drag, the fans for the performance (Stage 2)
DuctedFan/FanCurves.py full_curve, power_curves, thrust_curves, static, tip_mach,
                       duct_drag, default_powers, default_thrusts, curves
                       the curves of the Ducted fans tab (results redesign, phase 2)
Do not call a file in another ADAPTS folder DuctedFan: it would hide this one.

2. The model at one operating point (OneD.py)
---------------------------------------------
One dimension: one speed over each cross-section, steady incompressible flow,
the jet at ambient pressure, no swirl ahead of the rotor, every loss of the duct
in one coefficient K. SI units.

    BasicEDF       design A -> B: the fan is given (areas, K, rpm, phi, psi);
                   returns thrust, jet speed, powers, efficiencies, the force on
                   the duct (lip thrust) and the velocity triangles
    ReverseDesign  design B -> A: the requirement is given (thrust, shaft power
                   and FM_e, FM_o or eta_f); returns the fan that meets it

Symbols (the same as in EDF_Course/source/edf_theory.py)
    A      annulus area at the rotor, between hub and tip [m^2]
    Ae     exit (jet) area [m^2];  eps = Ae / A
    h      hub-to-tip radius ratio [-] (the key 'hub' of a fan of a design)
    K      total pressure lost in the duct over 1/2 rho Vx^2 [-];  kappa = 1 + K eps^2
    V      flight speed [m/s];  Ve jet speed;  Vx = eps Ve axial speed at the rotor
    U      blade speed at the rms radius r_m [m/s]
    phi    flow coefficient Vx / U;  psi loading coefficient, work per kg / U^2
    eta_f  efficiency of rotor and stator: power given to the air / shaft power

Equations
    continuity    mdot = rho A Vx = rho Ae Ve
    momentum      T = mdot (Ve - V)
    Euler         Ps = mdot psi U^2,  Cw2 = psi U          (no swirl ahead of the rotor)
    energy        eta_f Ps = 1/2 mdot (kappa Ve^2 - V^2)
    rotor force   T_rotor = A dp0 = 1/2 rho A (kappa Ve^2 - V^2);  the rest of the
                  thrust, T - T_rotor = delta T, acts on the lip, the duct and the hub

Phi and psi are fan parameters, so the shaft power is not an input: Euler's
equation fixes it once phi, psi and the rpm are given. The energy equation then
gives the eta_f that this phi and psi imply.

3. The fan away from its design point (FanLine.py)
--------------------------------------------------
A fan of a design is given by phi and psi at rest at its rpm. That fixes its
blade, tan(beta2) = (1 - psi) / phi, and its efficiency eta_f = kappa phi^2 /
(2 psi eps^2). At any other speed and rpm it runs where its fan line
psi = 1 - phi tan(beta2) meets the throttle line of the duct,
2 eta_f psi = phi^2 (1/eps^2 + K) - (V/U)^2. eta_f and beta2 stay fixed (no
stall). Derivation: Docs/EDF_Integration_Plan.md.

4. In the design (FanGroup.py, Main.run_fans)
---------------------------------------------
A fan group of aircraft['fans'] is placed like a rotor group (positions, rx, ry,
rz; its axis is z turned by them). Main.run_fans runs a propulsion fan at the
flight speed along its axis and a lift fan at the climb speed of the rotor
settings, both at their own rpm (Stage 1 of Docs/EDF_Integration_Plan.md).

5. In the mission and the performance (FanPower.py; Stage 2)
-------------------------------------------------------------
Full throttle is the typed rpm, or the lower rpm at which the shaft power reaches
the optional P_max. The mission trims the rpm of every fan to the thrust it needs
(trim); the electric power is the shaft power over the mission's motor and ESC
efficiencies. Fans, and fans with rotors, share a thrust in proportion to their
full thrust; rotor groups among themselves keep their equal share per rotor. The
outside of every duct adds the drag area of duct_area (typed f_duct, or a smooth
nacelle) to the aircraft's zero-lift drag. Lift fans carry the weight in hover,
vertical climb and descent (the descent at the hover point) and the transition;
forward flight on lift fans without a wing, the stability, the hover and the
transition analyses do not use the fans yet (Stage 3).

6. The curves of the Ducted fans tab (FanCurves.py; results redesign, phase 2)
------------------------------------------------------------------------------
at_power finds the rpm where the shaft power is eta x the battery power (eta: the
mission's motor and ESC efficiencies), at most full throttle. FanCurves gives one
fan's curves over the flight speed per battery power and per thrust (the points
above full throttle kept, marked over), at full throttle, the duct drag, and at
rest over the rpm (T ~ rpm^2, Ps ~ rpm^3, FM_e and FM_o the same at every rpm),
and the tip Mach number over the rpm. Main.run_fans adds them to every group.

Planned next (owner's list, 2026-12-28):
    i) De Haller criterion            ii) blade design by a vortex law
    iii) custom blade design (r^n and other cases)
    iv) compressibility correction    v) momentum drag
    vi) moment                        vii) motor and battery
    viii) noise
'''
from DuctedFan.OneD import radii, BasicEDF, ReverseDesign
from DuctedFan.FanLine import blade, operating_point, throttle_phi, zero_thrust_j
from DuctedFan.FanGroup import KEYS, size, check, blade_of, point, sweep, lines
from DuctedFan.FanPower import full, trim, rpm_for, at_power, duct_area, FanMap
from DuctedFan.FanCurves import (M_TIP, full_curve, power_curves, thrust_curves, static, tip_mach, duct_drag,
                                 default_powers, default_thrusts, curves)

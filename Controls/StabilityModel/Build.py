'''
The stability model of a design, put together from its parts.

aircraft_model(aircraft, T, aero, rho, a_sound, downwash, drag_areas, wake)
    -> dict(ref, wings, panels, bodies, props, slipstream, flow, notes)

ref: the reference geometry of the largest main wing -- S (the area of every
main wing together, as the aerodynamics build-up uses), c (its MAC), b (its
span), x_mac (x of its MAC leading edge in the aircraft frame) -- and the air
density and speed of sound.

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Wings import main_wings
from StabilityModel.Tails import surface_panels
from StabilityModel.Bodies import body_items
from StabilityModel.Propellers import propeller_items, slipstream


def aircraft_model(aircraft, T, aero, rho, a_sound, downwash='datcom', drag_areas=None, wake=None):
    '''
    The stability model of a design.

    aircraft   : the design in the current format (Main.upgrade)
    T          : Geometry.transforms of it
    aero       : {surface name: Aerodynamics.SurfaceAero results} for every
                 included surface, at the flight speed and altitude
    rho, a_sound : air density [kg/m^3] and speed of sound [m/s]
    downwash   : 'datcom' or 'simple' (StabilityCharts.Downwash.DOWNWASH_MODELS)
    drag_areas : {main body or body name: zero-lift drag area D/q [m^2]}
                 (Main._drag_areas; a pair counts both)
    wake       : Main.run_wake results: the propeller slipstreams raise eta
                 on the surfaces they reach (None: no slipstream)

    Raises ValueError when the design has no main wing.
    '''
    notes = []
    wings = main_wings(aircraft, T, aero, notes)
    if not wings:
        raise ValueError('Stability: the design has no main wing (a surface with the role "Main wing"); '
                         'the static stability of Stage 1 is for fixed-wing aircraft')
    W0 = max(wings, key=lambda w: w['S'])
    S = sum(w['S'] for w in wings)
    pd = W0['pd']
    mac_le = W0['t'] + W0['R'] @ np.array([pd['x_le_mac'], pd['y_mac'], pd['z_mac']])
    ref = dict(S=float(S), c=float(W0['MAC']), b=float(W0['b']), x_mac=float(mac_le[0]), main=W0['name'],
               rho=float(rho), a_sound=float(a_sound), AR=float(W0['AR']), downwash=downwash)
    panels = wings + surface_panels(aircraft, T, aero, wings, S, downwash, notes)
    bodies, flow = body_items(aircraft, T, wings, panels, ref, drag_areas, notes)
    props = propeller_items(aircraft, T, W0, flow)
    return dict(ref=ref, wings=wings, panels=panels, bodies=bodies, props=props,
                slipstream=slipstream(wake, panels), flow=flow, notes=notes)

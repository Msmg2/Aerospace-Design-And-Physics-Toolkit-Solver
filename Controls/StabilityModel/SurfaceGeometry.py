'''
Planform numbers of a wing-like surface that the stability build-up needs.

planform_data    one side of a surface: area, quarter-chord sweep, dihedral,
                 MAC and its station, taper
span_fraction    share of a side's area between two span stations
wing_section_at  leading edge, trailing edge and chord of a main wing at a
                 distance from the centre plane (aircraft frame)
quarter_chords   the root and MAC quarter-chord points of a surface
                 (aircraft frame): where the downwash distances are measured
tail_distances   DATCOM's l_H and h_H of a tail behind a wing

Overview in AircraftStability.py.
'''
import numpy as np

import Geometry as GEO
from Common.Numerics import _trapz


def planform_data(s):
    '''
    One side of a surface (Geometry.planform) with its area A [m^2], the
    area-weighted quarter-chord sweep sweep_c4 [rad] and dihedral slope
    tan_dihedral, the MAC [m], its station y_mac, x_le_mac, z_mac [m] and the
    taper c_tip / c_root (own axes, origin at the root leading edge).
    '''
    p = GEO.planform(s)
    y, c, x_le, z = p['y'], p['c'], p['x_le'], p['z']
    seg = np.diff(y)
    area_k = 0.5 * (c[:-1] + c[1:]) * seg
    A = float(np.sum(area_k))
    tan_c4 = (x_le[1:] + 0.25 * c[1:] - x_le[:-1] - 0.25 * c[:-1]) / seg
    y_c = y[:-1] + seg * (c[:-1] + 2.0 * c[1:]) / (3.0 * (c[:-1] + c[1:]))
    y_mac = float(np.sum(area_k * y_c) / A)
    MAC = float(np.sum(seg * (c[:-1] ** 2 + c[:-1] * c[1:] + c[1:] ** 2) / 3.0) / A)
    return dict(p, A=A, sweep_c4=float(np.arctan(np.sum(area_k * tan_c4) / A)),
                tan_dihedral=float(np.sum(area_k * np.diff(z) / seg) / A), MAC=MAC, y_mac=y_mac,
                x_le_mac=float(np.interp(y_mac, y, x_le)), z_mac=float(np.interp(y_mac, y, z)),
                taper=float(c[-1] / c[0]))


def span_fraction(pd, y0, y1):
    '''share of one side's area between the stations y0 and y1 [m] (pd: planform_data)'''
    if y1 <= y0:
        return 0.0
    yy = np.linspace(y0, y1, 201)
    return float(_trapz(np.interp(yy, pd['y'], pd['c']), yy) / pd['A'])


def quarter_chords(s, Tn, pd=None):
    '''
    (root quarter-chord point, MAC quarter-chord point) [m] of the right side
    of a surface in the aircraft frame (Tn: its Geometry.transforms entry;
    pd: its planform_data if already made).
    '''
    pd = planform_data(s) if pd is None else pd
    root = Tn['t'] + Tn['R'] @ np.array([0.25 * pd['c'][0], 0.0, 0.0])
    mac = Tn['t'] + Tn['R'] @ np.array([pd['x_le_mac'] + 0.25 * pd['MAC'], pd['y_mac'], pd['z_mac']])
    return root, mac


def tail_distances(wing_root_c4, tail_mac_c4):
    '''
    DATCOM's distances of a tail behind a wing [m]: l_H from the wing's root
    quarter chord to the tail's MAC quarter chord along x, and h_H the
    tail's height above the wing's root chord plane.
    '''
    return float(tail_mac_c4[0] - wing_root_c4[0]), float(tail_mac_c4[2] - wing_root_c4[2])


def wing_section_at(w, y_abs):
    '''
    (leading edge x, trailing edge x, chord) [m] of a main wing w (a model
    wing item: pd, R, t) at the distance |y| from the centre plane, in the
    aircraft frame; None outside its span.
    '''
    pd = w['pd']
    if y_abs > pd['span'] + 1e-9:
        return None
    c = float(np.interp(y_abs, pd['y'], pd['c']))
    x_le = float(np.interp(y_abs, pd['y'], pd['x_le']))
    z = float(np.interp(y_abs, pd['y'], pd['z']))
    le = w['t'] + w['R'] @ np.array([x_le, y_abs, z])
    te = w['t'] + w['R'] @ np.array([x_le + c, y_abs, z])
    return float(le[0]), float(te[0]), c

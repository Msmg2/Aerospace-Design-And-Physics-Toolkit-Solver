'''
The main wing(s) of the stability model.

A main wing (role 'wing') is ONE panel on the centre plane: its lift and drag
at its aerodynamic centre and its Cm_ac couple, at the wing's angle of attack
(no rotation terms). Its lateral and rate terms are Nelson's formulas instead
(Table 3.4, stability axes), kept in item['lateral'] and added by
StaticAnalysis.Loads:
    Cl_beta = (Cl_beta / Gamma) Gamma (Fig. 3.11)
    Cl_p    strip theory with the wing lift slope
    Cn_r    the profile drag by strip theory
    CY_p    = CL_w (AR + cos L) / (AR + 4 cos L) tan L  (sweep_factor x CL_w)
    Cn_p = -CL_w / 8 and Cl_r = CL_w / 4 (made in Loads from the wing's CL)
    ailerons: Cl_da (eq. 2.96) and K of Cn_da = K CL_w Cl_da (Fig. 3.12)
Every term is on the wing's own area and span (Loads scales them to the
reference).

main_wings(aircraft, T, aero, notes) -> [wing item]

Overview in AircraftStability.py.
'''
import numpy as np

import Geometry as GEO
from StabilityModel.Axes import unit
from StabilityModel.SurfaceGeometry import planform_data, quarter_chords
from StabilityCharts.ControlEffectiveness import flap_effectiveness
from StabilityCharts.WingLateral import (dihedral_effect, roll_damping, yaw_damping_profile, aileron_power,
                                         aileron_yaw_factor)


def main_wings(aircraft, T, aero, notes):
    '''
    The model items of every included main wing (role 'wing') that has
    aerodynamics results in aero {name: SurfaceAero results}. notes: a list
    that receives the remarks for the log.

    Item: name, group 'wing', S (its area, both sides) [m^2], a (lift slope
    per rad), alpha0 (zero-lift angle of its chord) [rad], r (aerodynamic
    centre, aircraft frame) [m], n, c, couple_axis (normal, chord and span
    unit vectors), MAC [m], Cm_ac, CD0, kd = 1 / (pi e AR), eta = 1, AR, b,
    taper, sweep_c4 [rad], gamma (dihedral seen in the aircraft frame) [rad],
    root_c4 (root quarter chord point) [m], incidence [rad], alpha_stall
    [deg], pd (planform_data), R, t (placement), lateral (the terms above).
    '''
    out = []
    for name, s in aircraft['surfaces'].items():
        if not (s['include'] and s['role'] == 'wing' and name in aero):
            continue
        r, R, t = aero[name], T[name]['R'], T[name]['t']
        pair = GEO.surface_pair(s, T[name])
        pd = planform_data(s)
        S_w = float(r['S'] if pair else 0.5 * r['S'])
        b_w = float(r['b'] if pair else 2.0 * pd['span'])
        a_w, AR = float(r['CL_alpha']), float(r['AR'])
        span_dir = unit(R @ np.array([0.0, 1.0, pd['tan_dihedral']]))
        gamma = float(np.arctan2(span_dir[2], span_dir[1])) if pair else 0.0
        item = dict(name=name, group='wing', side='', S=S_w, a=a_w, alpha0=float(np.radians(r['alpha_L0'])),
                    r=t + R @ np.array([r['x_ac'], 0.0, pd['z_mac']]), n=R[:, 2].copy(), c=R[:, 0].copy(),
                    couple_axis=R[:, 1].copy(), MAC=float(r['MAC']), Cm_ac=float(r['Cm_ac']),
                    CD0=float(r['CD0']), kd=1.0 / (np.pi * float(r['e']) * AR), eta=1.0, eta_typed=None,
                    behind=False, rates=False, sidewash=0.0, eps=[], control=None, AR=AR, b=b_w,
                    taper=pd['taper'], sweep_c4=pd['sweep_c4'], gamma=gamma,
                    root_c4=quarter_chords(s, T[name], pd)[0], pd=pd, R=R, t=t, pair=pair,
                    alpha_stall=float(r['alpha_stall']), incidence=float(np.arctan2(-R[2, 0], R[0, 0])))
        lat = dict(S=S_w, b=b_w, Cl_beta=dihedral_effect(AR, pd['taper']) * gamma,
                   Cl_p=roll_damping(a_w, pd['y'], pd['c'], S_w, b_w) if pair else 0.0,
                   Cn_r=yaw_damping_profile(float(r['CD0']), pd['y'], pd['c'], S_w, b_w) if pair else 0.0,
                   sweep_factor=float((AR + np.cos(pd['sweep_c4'])) / (AR + 4.0 * np.cos(pd['sweep_c4']))
                                      * np.tan(pd['sweep_c4'])))
        ctl = s.get('control')
        if ctl and pair:
            y0, y1 = ctl['span0'] * pd['span'], ctl['span1'] * pd['span']
            tau = flap_effectiveness(ctl['cf'])
            lat['aileron'] = dict(kind='ailerons', cf=float(ctl['cf']), tau=tau, y0=y0, y1=y1,
                                  d_max=float(ctl['d_max']),
                                  Cl_da=aileron_power(a_w, tau, pd['y'], pd['c'], y0, y1, S_w, b_w),
                                  K=aileron_yaw_factor(AR, ctl['span0']))
        elif ctl:
            notes.append('%s: ailerons need a wing with a mirror image (Symmetric on); left out' % name)
        item['lateral'] = lat
        out.append(item)
    return out

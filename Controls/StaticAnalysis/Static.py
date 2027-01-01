'''
Static stability at one CG position: trim, derivatives, neutral point,
static margin, manoeuvre point, and the coefficient curves.

    h      = (x - x of the MAC leading edge) / MAC   (positions as a fraction
                                                      of the MAC)
    h_n    = h_cg - Cm_alpha / (d Cm_alpha / d h)     stick-fixed neutral point
                                                      (power, fuselage and
                                                      every tail included);
                                                      d Cm_alpha / d h is
                                                      CL_alpha in Nelson's
                                                      small-angle form, here
                                                      exact (drag and thrust
                                                      terms in)
    SM     = h_n - h_cg                               static margin
    h_m    = h_n - Cm_q / (2 mu - CL_q),  mu = 2 m / (rho S c)
                                                      stick-fixed manoeuvre
                                                      point: the CG where the
                                                      elevator per g of a
                                                      steady pull-up is zero
                                                      (Etkin, Dynamics of
                                                      Flight). The usual form
                                                      h_n - Cm_q / (2 mu)
                                                      leaves out the tail's
                                                      lift from the pitch
                                                      rate, CL_q, which is not
                                                      small for a light
                                                      aircraft (small mu)
    MM     = h_m - h_cg                               manoeuvre margin

static_analysis(model, cg, W, V, thrust_slope=None, curves=True) -> dict
static_curves(model, cg, trim)                                   -> dict

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Axes import G
from StaticAnalysis.Loads import STATE0, loads
from StaticAnalysis.Trim import trim, natural_trim, control_limit, aero_coefficients
from StaticAnalysis.Derivatives import derivatives, coefficients, neutral_point_slope


def static_analysis(model, cg, W, V, thrust_slope=None, curves=True, alpha_range=None, names=None):
    '''
    Trim, derivatives, neutral point, static margin and manoeuvre point at
    one CG position.

    cg           : CG [m] (aircraft frame);  W: weight [N];  V: speed [m/s]
    thrust_slope : None, or a function(T_each [N], V) -> {rotor group: d T / d V
                   [N s/m]} called after the trim (Main uses the BEM rotors);
                   without it a propeller keeps its power (d T / d V = -T / V)
    curves       : also the Cm-alpha, CL-alpha and lateral curves
    alpha_range  : angles [deg] of the Cm-alpha curves (default -6 deg to past
                   the stall)
    names        : the derivatives to compute (default all; Cm_alpha and
                   Cm_q are always computed)

    Returns dict(trim, derivatives, h_cg, h_n, h_m, SM, MM, x_np, x_mp [m],
    mu, cg, W, V, natural (no elevator: natural_trim), curves, notes)
    '''
    ref = model['ref']
    cg = np.asarray(cg, dtype=float)
    notes = []
    tr = trim(model, cg, W, V)
    if not tr['converged']:
        notes.append('the trim did not converge (a surface may be stalled or the elevator too weak)')
    if thrust_slope is not None and model['props']:
        slopes = thrust_slope(tr['T'] / len(model['props']), V)
        for pr in model['props']:
            pr['dTdV'] = slopes.get(pr['group_name'])
    base = dict(STATE0, V=V, alpha=tr['alpha'], de=tr['de'], T=tr['T'], alpha_ref=tr['alpha'], V_ref=V)
    der = derivatives(model, cg, base, None if names is None else
                      tuple(set(names) | {'Cm_alpha', 'Cm_q', 'CL_q'}))
    Cma, Cmq, CLq = der['Cm_alpha']['total'], der['Cm_q']['total'], der['CL_q']['total']
    slope = neutral_point_slope(model, cg, base)
    h_cg = (cg[0] - ref['x_mac']) / ref['c']
    h_n = h_cg - Cma / slope
    mu = 2.0 * (W / G) / (ref['rho'] * ref['S'] * ref['c'])
    h_m = h_n - Cmq / (2.0 * mu - CLq)
    out = dict(trim=tr, derivatives=der, h_cg=float(h_cg), h_n=float(h_n), h_m=float(h_m), SM=float(h_n - h_cg),
               MM=float(h_m - h_cg), x_np=float(ref['x_mac'] + h_n * ref['c']),
               x_mp=float(ref['x_mac'] + h_m * ref['c']), mu=float(mu), dCma_dh=float(slope), cg=cg, W=float(W),
               V=float(V), natural=None, notes=notes)
    if tr['elevator']:
        lim = control_limit(model, 'elevator')
        if abs(np.degrees(tr['de'])) > lim:
            notes.append('the elevator angle to trim, %.1f deg, is beyond its limit of %g deg'
                         % (np.degrees(tr['de']), lim))
    W0 = max(model['wings'], key=lambda w: w['S'])
    a_stall = np.radians(W0['alpha_stall']) - W0['incidence']
    if not tr['elevator']:
        nat = natural_trim(model, cg, tr)
        out['natural'] = nat
        if nat is None:
            notes.append('no elevator, and the pitching moment does not change with alpha: no trim')
        else:
            if Cma > 0:
                notes.append('no elevator: Cm = 0 at alpha = %.2f deg, but with Cm_alpha > 0 that is an unstable '
                             'balance, not a trim' % np.degrees(nat['alpha']))
            if nat['alpha'] > a_stall:
                notes.append('no elevator: Cm = 0 only at alpha = %.1f deg, beyond the stall of the main wing '
                             '(%.1f deg)' % (np.degrees(nat['alpha']), np.degrees(a_stall)))
    if tr['alpha'] > a_stall:
        notes.append('the trim angle of attack, %.1f deg, is beyond the stall of the main wing (%.1f deg)'
                     % (np.degrees(tr['alpha']), np.degrees(a_stall)))
    if curves:
        out['curves'] = static_curves(model, cg, tr, alpha_range)
    return out


def static_curves(model, cg, tr, alpha_range=None):
    '''
    Cm and CL against alpha for several elevator angles (trim, 0 and half
    the limit each way; thrust held at the trim value), and CY, Cl, Cn
    against beta for several rudder angles (stability axes of the trim).
    Angles in deg.
    '''
    V = tr['V']
    W0 = max(model['wings'], key=lambda w: w['S'])
    a_stall = W0['alpha_stall'] - np.degrees(W0['incidence'])
    alpha = (np.arange(-6.0, max(a_stall + 2.0, 8.0) + 0.01, 0.5) if alpha_range is None
             else np.asarray(alpha_range, dtype=float))
    e_max = control_limit(model, 'elevator') or 0.0
    de_list = sorted({round(float(np.degrees(tr['de'])), 2), 0.0} | ({-e_max / 2.0, e_max / 2.0} if e_max else set()))
    base = dict(STATE0, V=V, alpha=tr['alpha'], de=tr['de'], T=tr['T'], alpha_ref=tr['alpha'], V_ref=V)
    Cm, CL = {}, {}
    for de in de_list:
        rows = [aero_coefficients(model, cg, dict(base, alpha=np.radians(a), de=np.radians(de))) for a in alpha]
        CL[de] = np.array([r[0] for r in rows])
        Cm[de] = np.array([r[2] for r in rows])
    beta = np.arange(-15.0, 15.01, 1.0)
    r_max = control_limit(model, 'rudder') or 0.0
    dr_list = [0.0] + ([-r_max / 2.0, r_max / 2.0] if r_max else [])
    lat = {}
    for dr in dr_list:
        rows = []
        for b in beta:
            st = dict(base, beta=np.radians(b), dr=np.radians(dr))
            F, M = loads(model, cg, st)
            rows.append(coefficients(model, F, M, base, st)[[1, 3, 5]])
        lat[dr] = np.array(rows)
    return dict(alpha=alpha, de=de_list, Cm=Cm, CL=CL, beta=beta, dr=dr_list,
                CY={k: v[:, 0] for k, v in lat.items()}, Cl={k: v[:, 1] for k, v in lat.items()},
                Cn={k: v[:, 2] for k, v in lat.items()}, alpha_trim=float(np.degrees(tr['alpha'])),
                de_trim=float(np.degrees(tr['de'])), CL_trim=tr['CL'])

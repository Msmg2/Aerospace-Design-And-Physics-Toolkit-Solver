'''
The static stability over a range of CG positions (with the loading cases)
and the trim over a range of speeds.

cg_sweep(model, cg0, W, V, x_list, cases)  -> dict of arrays, plus cases
speed_sweep(model, cg, W, V_list)          -> dict of arrays

Overview in AircraftStability.py.
'''
import numpy as np

from StaticAnalysis.Static import static_analysis
from StaticAnalysis.Trim import trim

SWEEP_KEYS = ('Cm_alpha', 'CL_alpha', 'Cm_q', 'Cm_de', 'Cn_beta', 'Cl_beta', 'Cl_p', 'Cn_r')


def cg_sweep(model, cg0, W, V, x_list, cases=(), keep=False):
    '''
    The static stability over a range of CG positions along x (the CG's y
    and z kept from cg0), and at every loading case.

    x_list : CG x positions [m] (aircraft frame);  W: weight [N];  V [m/s]
    cases  : [dict(name, cg (3,) [m], W [N])] loading cases
    keep   : also keep every point's static_analysis result with every
             derivative (points, case_points), for the modes along the sweep
    Returns dict(x, h, SM, MM, h_n, h_m, de, alpha [deg], converged, T, and
    every SWEEP_KEYS derivative, as arrays; cases = [the same values per
    case, plus name, W, cg]; x_mac, c)
    '''
    kept = {}

    def one(cg, Wc, key):
        r = static_analysis(model, cg, Wc, V, curves=False, names=None if keep else SWEEP_KEYS)
        if keep:
            kept.setdefault(key, []).append(r)
        row = dict(x=float(cg[0]), h=r['h_cg'], SM=r['SM'], MM=r['MM'], h_n=r['h_n'], h_m=r['h_m'],
                   de=float(np.degrees(r['trim']['de'])), alpha=float(np.degrees(r['trim']['alpha'])),
                   converged=r['trim']['converged'], T=r['trim']['T'])
        row.update({k: r['derivatives'][k]['total'] for k in SWEEP_KEYS})
        return row

    rows = [one(np.array([x, cg0[1], cg0[2]]), W, 'points') for x in x_list]
    out = {k: np.array([r[k] for r in rows]) for k in rows[0]} if rows else {}
    out['cases'] = [dict(one(np.asarray(c['cg'], dtype=float), c['W'], 'case_points'), name=c['name'],
                         W=float(c['W']), cg=np.asarray(c['cg'], dtype=float)) for c in cases]
    out['x_mac'], out['c'] = model['ref']['x_mac'], model['ref']['c']
    if keep:
        out['points'], out['case_points'] = kept.get('points', []), kept.get('case_points', [])
    return out


def speed_sweep(model, cg, W, V_list, keep=False):
    '''
    Trim over a range of speeds V_list [m/s]: alpha, elevator [deg], CL, CD,
    thrust [N], power T V [W]. keep: also every point's static_analysis result
    with every derivative (points), for the modes along the sweep.
    '''
    rows, points, a0 = [], [], None
    for V in V_list:
        if keep:
            r = static_analysis(model, cg, W, V, curves=False)
            points.append(r)
            tr = r['trim']
        else:
            tr = trim(model, cg, W, V, alpha0=a0)
            a0 = tr['alpha'] if tr['converged'] else None
        rows.append(dict(V=float(V), alpha=float(np.degrees(tr['alpha'])), de=float(np.degrees(tr['de'])),
                         CL=tr['CL'], CD=tr['CD'], T=tr['T'], P=tr['T'] * V, converged=tr['converged']))
    out = {k: np.array([r[k] for r in rows]) for k in rows[0]} if rows else {}
    if keep:
        out['points'] = points
    return out

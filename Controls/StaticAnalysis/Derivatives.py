'''
Stability derivatives of the model at a trim, with their breakdown by
component.

Every derivative is a central difference of the summed forces and moments
(StaticAnalysis.Loads) for a small change of one stability-axis variable,
normalised by the trim's dynamic pressure q0:
    CX_u = (u0 / (q0 S)) dX/du, CZ_alpha = (1 / (q0 S)) dZ/d(w / u0), ...
so CX_u and CZ_u hold Nelson's -2 CD0 and -2 CL0 terms (Table 3.3); the rates
are nondimensional as p b / 2V, q c / 2V, r b / 2V and alpha-dot c / 2V; per
rad. CL and CD are the lift and drag of the aerodynamic forces (the
propellers' normal force in, their thrust out) in the wind axes of the
perturbed state: CL_alpha is the lift curve slope and CZ_alpha =
-(CL_alpha + CD0) as in Nelson's table. The derivative of every component's
own force and moment is its share: the shares add up to the total.

derivatives(model, cg, base)  -> {name: dict(total, parts {component: value})}
component_groups(model)       -> {component: group}
by_group(model, parts)        -> {group: value}
LONGITUDINAL, LATERAL         the names;  MEANING, STABLE_SIGN, GROUP_LABELS

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Axes import to_nelson, stability_rotation
from StaticAnalysis.Loads import loads, aero_force
from StaticAnalysis.Trim import wind_axes

LONGITUDINAL = ('CX_u', 'CX_alpha', 'CX_q', 'CX_de', 'CZ_u', 'CZ_alpha', 'CZ_alphadot', 'CZ_q', 'CZ_de',
                'Cm_u', 'Cm_alpha', 'Cm_alphadot', 'Cm_q', 'Cm_de',
                'CL_alpha', 'CD_alpha', 'CL_q', 'CL_de')
LATERAL = ('CY_beta', 'CY_p', 'CY_r', 'CY_da', 'CY_dr', 'Cl_beta', 'Cl_p', 'Cl_r', 'Cl_da', 'Cl_dr',
           'Cn_beta', 'Cn_p', 'Cn_r', 'Cn_da', 'Cn_dr')
COEFFS = ('CX', 'CY', 'CZ', 'Cl', 'Cm', 'Cn', 'CL', 'CD')
GROUP_LABELS = {'wing': 'Wing', 'htail': 'Horizontal tail', 'vtail': 'Vertical tail',
                'other': 'Other surfaces', 'body': 'Fuselage and bodies', 'power': 'Power'}
MEANING = {
    'CX_u': 'X force with speed', 'CX_alpha': 'X force with α', 'CX_q': 'X force with pitch rate',
    'CX_de': 'X force with elevator', 'CZ_u': 'Z force with speed', 'CZ_alpha': 'Z force with α',
    'CZ_alphadot': 'Z force with α-dot (downwash lag)', 'CZ_q': 'Z force with pitch rate',
    'CZ_de': 'Z force with elevator', 'Cm_u': 'pitching moment with speed',
    'Cm_alpha': 'pitch stiffness (static stability)', 'Cm_alphadot': 'pitching moment with α-dot',
    'Cm_q': 'pitch damping', 'Cm_de': 'elevator power', 'CL_alpha': 'lift curve slope',
    'CD_alpha': 'drag with α', 'CL_q': 'lift with pitch rate', 'CL_de': 'lift with elevator',
    'CY_beta': 'side force with sideslip', 'CY_p': 'side force with roll rate',
    'CY_r': 'side force with yaw rate', 'CY_da': 'side force with ailerons', 'CY_dr': 'side force with rudder',
    'Cl_beta': 'dihedral effect (roll stability)', 'Cl_p': 'roll damping', 'Cl_r': 'roll with yaw rate',
    'Cl_da': 'aileron power', 'Cl_dr': 'roll with rudder', 'Cn_beta': 'weathercock stability',
    'Cn_p': 'yaw with roll rate', 'Cn_r': 'yaw damping', 'Cn_da': 'adverse yaw of the ailerons',
    'Cn_dr': 'rudder power'}
# the sign a stable derivative (or a working control) has
STABLE_SIGN = {'Cm_alpha': -1, 'Cn_beta': 1, 'Cl_beta': -1, 'Cm_q': -1, 'Cl_p': -1, 'Cn_r': -1,
               'CL_alpha': 1, 'Cm_de': -1, 'Cn_dr': -1, 'Cl_da': 1}
STEP = 1e-5


def perturbed_state(base, var, h, ref):
    '''base with one stability-axis variable changed by h (u: fraction of V; alpha, beta, controls: rad;
    rates: nondimensional)'''
    V0, a0 = base['V_ref'], base['alpha_ref']
    to_body = stability_rotation(a0).T
    vel = np.array([V0, 0.0, 0.0])
    rates = np.zeros(3)
    st = dict(base)
    if var == 'u':
        vel[0] += h * V0
    elif var == 'alpha':
        vel[2] += h * V0
    elif var == 'beta':
        vel[1] += h * V0
    elif var == 'p':
        rates[0] = h * 2.0 * V0 / ref['b']
    elif var == 'q':
        rates[1] = h * 2.0 * V0 / ref['c']
    elif var == 'r':
        rates[2] = h * 2.0 * V0 / ref['b']
    elif var == 'alphadot':
        st['alphadot'] = h * 2.0 * V0 / ref['c']
    elif var in ('de', 'da', 'dr'):
        st[var] = base[var] + h
    else:
        raise ValueError('unknown state variable %s' % var)
    vb, wb = to_body @ vel, to_body @ rates
    V = float(np.linalg.norm(vb))
    st.update(V=V, alpha=float(np.arctan2(vb[2], vb[0])), beta=float(np.arcsin(vb[1] / V)),
              p=float(wb[0]), q=float(wb[1]), r=float(wb[2]))
    return st


def coefficients(model, F, M, base, st, F_aero=None):
    '''
    CX, CY, CZ, Cl, Cm, Cn (stability axes of the trim base) and CL, CD (of
    F_aero, default F, in the wind axes of the state st), on the trim's q.
    '''
    ref = model['ref']
    q0 = 0.5 * ref['rho'] * base['V_ref'] ** 2
    Sa = stability_rotation(base['alpha_ref'])
    f = Sa @ to_nelson(F) / (q0 * ref['S'])
    m = Sa @ to_nelson(M) / (q0 * ref['S'])
    lift, path = wind_axes(st['alpha'])
    Fa = F if F_aero is None else F_aero
    return np.array([f[0], f[1], f[2], m[0] / ref['b'], m[1] / ref['c'], m[2] / ref['b'],
                     Fa @ lift / (q0 * ref['S']), -(Fa @ path) / (q0 * ref['S'])])


def _all_coefficients(model, cg, base, st):
    '''({component: coefficients}, total coefficients) at the state st'''
    F, M, pp = loads(model, cg, st, parts=True)
    parts = {k: coefficients(model, f, m, base, st, aero_force(model, k, f)) for k, (f, m) in pp.items()}
    Fa = sum((aero_force(model, k, f) for k, (f, _) in pp.items()), np.zeros(3))
    return parts, coefficients(model, F, M, base, st, Fa)


def derivatives(model, cg, base, names=None):
    '''
    The derivatives names (default every one of LONGITUDINAL and LATERAL)
    at the state base (a trim: alpha_ref = alpha, V_ref = V), with the CG at
    cg [m]. Returns {name: dict(total, parts {component: value})}.
    '''
    ref = model['ref']
    wanted = {}
    for nm in (names or LONGITUDINAL + LATERAL):
        coef, var = nm.split('_', 1)
        wanted.setdefault(var, []).append((nm, COEFFS.index(coef)))
    out = {}
    for var, items in wanted.items():
        pp_p, tot_p = _all_coefficients(model, cg, base, perturbed_state(base, var, STEP, ref))
        pp_m, tot_m = _all_coefficients(model, cg, base, perturbed_state(base, var, -STEP, ref))
        d_tot = (tot_p - tot_m) / (2.0 * STEP)
        d_parts = {k: (pp_p[k] - pp_m[k]) / (2.0 * STEP) for k in pp_p if k in pp_m}
        for nm, i in items:
            out[nm] = dict(total=float(d_tot[i]), parts={k: float(v[i]) for k, v in d_parts.items()})
    return out


def neutral_point_slope(model, cg, base, dx=0.01):
    '''
    d Cm_alpha / d h: how the pitch stiffness changes when the CG moves aft
    by a fraction of the MAC (the moment about the CG is linear in its
    position, so a difference over dx [m] is exact). Nelson's small-angle
    value is CL_alpha; this one also holds the drag and thrust terms.
    '''
    shifted = np.asarray(cg, dtype=float) + np.array([dx, 0.0, 0.0])
    a = derivatives(model, cg, base, ('Cm_alpha',))['Cm_alpha']['total']
    b = derivatives(model, shifted, base, ('Cm_alpha',))['Cm_alpha']['total']
    return (b - a) / (dx / model['ref']['c'])


def component_groups(model):
    '''{component name: group} -- wing, htail, vtail, other, body or power'''
    out = {p['name']: p['group'] for p in model['panels']}
    out.update({b['name']: 'body' for b in model['bodies']})
    out['power'] = 'power'
    return out


def by_group(model, parts):
    '''a derivative's breakdown {component: value} summed by group {group: value}'''
    groups = component_groups(model)
    out = {}
    for k, v in parts.items():
        g = groups.get(k, 'other')
        out[g] = out.get(g, 0.0) + v
    return out

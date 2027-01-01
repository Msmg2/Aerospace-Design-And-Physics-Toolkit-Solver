'''
Forces and moments on the aircraft at any flight state, from the stability
model (StabilityModel.Build), total and by component.

The state (STATE0 gives every key): V [m/s], alpha, beta [rad], p, q, r [rad/s]
(Nelson body axes), alphadot [rad/s], de, da, dr [rad], T [N] (the thrust of
all propellers together), alpha_ref [rad] and V_ref [m/s] (the trim: the
stability axes of the wing's lateral terms, and the speed the thrust changes
from).

The air velocity relative to the aircraft is, in the aircraft frame,
    V (cos alpha cos beta, -sin beta, sin alpha cos beta)
and the rotation (Nelson's p, q, r) is (-p, q, -r) in it.

  panels      lift q eta S CL_a (alpha_local - alpha_0 + tau K_b sign delta)
              across the local air velocity, drag along it, at the
              aerodynamic centre, plus the Cm_ac couple. Local air velocity:
              - omega x r (tails and other surfaces only), - eps V z (the
              downwash eps = SUM k (CL_w - CL_a,w alpha-dot l_t / V), l_t from
              the CG), + (d sigma / d beta) v_y y (the sidewash at a fin);
              eta raised in the slipstream
  main wings  Nelson's lateral terms, in the stability axes of the trim
  bodies      the Multhopp couple Cm0 + Cm_alpha alpha_w (alpha_w: the
              largest main wing's angle from zero lift), Cn_beta beta and
              Cl_beta beta couples, drag q f along the air velocity at the
              wetted centroid
  propellers  thrust T / n + d T / d V (V - V_ref) along the axis (without
              d T / d V the power is kept: d T / d V = -T / V), and the
              normal force q A (d C_N / d alpha) f(T) along the crossflow at
              the hub (the pitch-plane crossflow scaled by the upwash);
              without propellers the thrust acts at the CG along the flight
              path

Two optional entries of a panel are used in the transition only (Stage 4,
TransitionAnalysis.Airframe puts them in; without them nothing changes):
  stall   dict(CL_max, Cd_plate): the lift levels off at CL_max and goes over to
          a flat plate at larger angles (stalled_section)
  blow    [(share, w)]: that share of the panel lies in a lift rotor's wake, which
          adds the air velocity w (3,) [m/s, aircraft frame]

loads(model, cg, state, parts=False) -> (F, M) or (F, M, {component: (F, M)})
stalled_section(alpha, CL, a, stall, CD0, kd) -> (CL, CD)
aero_force(model, name, F)  the aerodynamic part of a component's force (the
                            propellers' thrust taken out, their normal force
                            kept), for the lift and drag coefficients

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Axes import EX, EY, EZ, unit, cross, to_nelson, stability_rotation
from StabilityCharts.PropellerNormalForce import propeller_normal_force_slope, propeller_thrust_factor

STATE0 = dict(V=1.0, alpha=0.0, beta=0.0, p=0.0, q=0.0, r=0.0, alphadot=0.0, de=0.0, da=0.0, dr=0.0,
              T=0.0, alpha_ref=0.0, V_ref=1.0)


def induced_velocity(T, V, A, rho):
    '''momentum theory: induced velocity [m/s] of a propeller of disc area A [m^2] at thrust T [N] and speed V'''
    return -0.5 * V + np.sqrt(0.25 * V ** 2 + max(T, 0.0) / (2.0 * rho * A))


SOFT = 0.15                       # the lift curve bends between (1 - SOFT) and (1 + SOFT) times CL_max
PLATE_BLEND = np.radians(15.0)    # and goes over to the flat plate within this angle after it


def stalled_section(alpha, CL, a, stall, CD0, kd):
    '''
    Lift and drag coefficient of a panel at any angle. alpha: angle of its chord
    to the local air [rad]; CL: its linear lift coefficient (lift slope a per
    rad, the control surface included). Below 0.85 CL_max nothing changes; the
    lift then bends (a parabola) to level off at CL_max, and after that goes
    over to a flat plate with the normal force coefficient Cd_plate sin(alpha).
    '''
    top, size = stall['CL_max'], abs(CL)
    lo = (1.0 - SOFT) * top
    if size <= lo:
        return CL, CD0 + kd * CL ** 2
    hi = (1.0 + SOFT) * top
    attached = size - (size - lo) ** 2 / (4.0 * SOFT * top) if size < hi else top
    t = min(max((size - hi) / (a * PLATE_BLEND), 0.0), 1.0)
    t = t * t * (3.0 - 2.0 * t)
    sa, ca = np.sin(alpha), np.cos(alpha)
    return ((1.0 - t) * np.sign(CL) * attached + t * stall['Cd_plate'] * sa * ca,
            CD0 + (1.0 - t) * kd * attached ** 2 + t * stall['Cd_plate'] * sa ** 2)


def aero_force(model, name, F):
    '''
    The aerodynamic part of the force F of the component name: for 'power'
    (the propellers) the part along their thrust axes is taken out, so only
    the normal force is left (no propeller: the thrust stand-in at the CG is
    taken out whole). Other components: F itself.
    '''
    if name != 'power':
        return F
    axes = sum((pr['axis'] for pr in model['props']), np.zeros(3))
    if np.linalg.norm(axes) < 1e-9:
        return np.zeros(3)
    a = axes / np.linalg.norm(axes)
    return F - (F @ a) * a


def loads(model, cg, state, parts=False):
    '''
    Force [N] and moment [N m] about cg [m] on the aircraft at a state (see
    the module notes), in the aircraft frame. With parts, also
    {component name: (F, M)}: every surface by name, every body by name, and
    'power' for the propellers.
    '''
    st = dict(STATE0, **state)
    ref, rho = model['ref'], model['ref']['rho']
    V, alpha, beta = st['V'], st['alpha'], st['beta']
    cg = np.asarray(cg, dtype=float)
    air = V * np.array([np.cos(alpha) * np.cos(beta), -np.sin(beta), np.sin(alpha) * np.cos(beta)])
    omega = np.array([-st['p'], st['q'], -st['r']])
    qbar = 0.5 * rho * V ** 2
    S_ref, b_ref, c_ref = ref['S'], ref['b'], ref['c']
    out = {}

    def add(name, F, M):
        f, m = out.get(name, (np.zeros(3), np.zeros(3)))
        out[name] = (f + F, m + M)

    # thrust of every propeller
    props = model['props']
    thrust = []
    for pr in props:
        T0 = st['T'] / len(props)
        slope = pr['dTdV'] if pr['dTdV'] is not None else -T0 / max(st['V_ref'], 1e-6)
        thrust.append(T0 + slope * (V - st['V_ref']))

    # eta raised by the slipstreams
    gain = {}
    for sl in model['slipstream']:
        Tg = [th for pr, th in zip(props, thrust) if pr['group_name'] == sl['group']]
        vi = induced_velocity(float(np.mean(Tg)) if Tg else 0.0, V, sl['A'], rho)
        vi_ref = induced_velocity(sl['T_ref'], sl['V_ref'], sl['A'], rho)
        w_s = sl['w'] * (vi / vi_ref if vi_ref > 0 else 0.0)
        gain[sl['panel']] = gain.get(sl['panel'], 1.0) + sl['fraction'] * ((1.0 + w_s / V) ** 2 - 1.0)

    # main wings: angle from zero lift and lift coefficient (own area)
    wing_state = {}
    for w in model['wings']:
        a_abs = float(np.arctan2(air @ w['n'], air @ w['c'])) - w['alpha0']
        CLw = w['a'] * a_abs
        if w.get('stall'):
            CLw = stalled_section(a_abs + w['alpha0'], CLw, w['a'], w['stall'], 0.0, 0.0)[0]
        wing_state[w['name']] = (a_abs, CLw)
    W0 = max(model['wings'], key=lambda w: w['S'])
    alpha_w = wing_state[W0['name']][0]
    if W0.get('stall'):                           # (the bodies' moment stays that of the stall angle)
        top = (1.0 + SOFT) * W0['stall']['CL_max'] / W0['a']
        alpha_w = min(max(alpha_w, -top), top)

    # lifting surface panels
    for k, P in enumerate(model['panels']):
        d = P['r'] - cg
        w = air - cross(omega, d) if P['rates'] else air.copy()
        if P['eps']:
            lag = (P['r'][0] - cg[0]) / V
            eps = sum(e['k'] * (wing_state[e['wing']][1] - e['a_w'] * st['alphadot'] * lag) for e in P['eps'])
            w = w - eps * V * EZ
        if P['sidewash']:
            w = w + P['sidewash'] * air[1] * EY
        streams = [(1.0, w)]
        if P.get('blow'):                         # (the parts of the panel in the wakes of the lift rotors)
            streams = [(1.0 - sum(f for f, _ in P['blow']), w)] + [(f, w + jet) for f, jet in P['blow']]
        for share, w in streams:
            speed = float(np.linalg.norm(w))
            wh = w / speed
            angle = float(np.arctan2(w @ P['n'], w @ P['c']))
            CL = P['a'] * (angle - P['alpha0'])
            ctl = P['control']
            if ctl is not None:
                delta = st['de'] if ctl['kind'] == 'elevator' else st['dr']
                CL += P['a'] * ctl['tau'] * ctl['Kb'] * ctl['sign'] * delta
            if P.get('stall'):
                CL, CD = stalled_section(angle, CL, P['a'], P['stall'], P['CD0'], P['kd'])
            else:
                CD = P['CD0'] + P['kd'] * CL ** 2
            lift_dir = unit(P['n'] - (P['n'] @ wh) * wh)
            qp = 0.5 * rho * speed ** 2 * P['eta'] * gain.get(k, 1.0) * share
            F = qp * P['S'] * (CL * lift_dir + CD * wh)
            add(P['name'], F, cross(d, F) + qp * P['S'] * P['MAC'] * P['Cm_ac'] * P['couple_axis'])

    # main wing lateral terms (Nelson Table 3.4), in the stability axes of the trim
    Sa = stability_rotation(st['alpha_ref'])
    ws = Sa @ np.array([st['p'], st['q'], st['r']])
    for w in model['wings']:
        lat = w['lateral']
        k = (lat['S'] / S_ref) * (lat['b'] / b_ref)
        ph, rh = ws[0] * lat['b'] / (2.0 * st['V_ref']), ws[2] * lat['b'] / (2.0 * st['V_ref'])
        CLw = wing_state[w['name']][1]
        CY = CLw * lat['sweep_factor'] * ph * lat['S'] / S_ref
        Cl = (lat['Cl_beta'] * beta + lat['Cl_p'] * ph + CLw / 4.0 * rh) * k
        Cn = (-CLw / 8.0 * ph + lat['Cn_r'] * rh) * k
        ail = lat.get('aileron')
        if ail is not None:
            Cl += ail['Cl_da'] * st['da'] * k
            Cn += ail['K'] * CLw * ail['Cl_da'] * st['da'] * k      # (K is the whole ratio: WingLateral)
        add(w['name'], to_nelson(Sa.T @ (qbar * S_ref * np.array([0.0, CY, 0.0]))),
            to_nelson(Sa.T @ (qbar * S_ref * b_ref * np.array([Cl, 0.0, Cn]))))

    # bodies
    for B in model['bodies']:
        M = qbar * S_ref * c_ref * (B['Cm0'] + B['Cm_alpha'] * alpha_w) * EY
        M = M + qbar * S_ref * b_ref * (B['Cn_beta'] * beta * (-EZ) + B['Cl_beta'] * beta * (-EX))
        F = np.zeros(3)
        if B['f'] > 0:
            points = [B['r']] + ([B['r_mirror']] if 'r_mirror' in B else [])
            for pt in points:
                Fd = qbar * B['f'] / len(points) * air / V
                F = F + Fd
                M = M + cross(pt - cg, Fd)
        add(B['name'], F, M)

    # propellers
    for pr, th in zip(props, thrust):
        d = pr['r'] - cg
        w = air - cross(omega, d)
        if pr['upwash'] != 1.0:
            w = w + (pr['upwash'] - 1.0) * alpha_w * V * EZ
        crossflow = w - (w @ pr['axis']) * pr['axis']
        CNa = propeller_normal_force_slope(V / (pr['n'] * pr['D']), pr['SFF'], pr['blades'])
        F = th * pr['axis'] + qbar * pr['A'] * CNa * propeller_thrust_factor(th, rho, V, pr['D']) * crossflow / V
        add('power', F, cross(d, F))
    if not props and st['T'] != 0.0:
        add('power', -st['T'] * air / V, np.zeros(3))

    Ft = sum((f for f, _ in out.values()), np.zeros(3))
    Mt = sum((m for _, m in out.values()), np.zeros(3))
    if parts:
        return Ft, Mt, out
    return Ft, Mt

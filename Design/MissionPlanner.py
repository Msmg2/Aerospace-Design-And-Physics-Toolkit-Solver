'''
Mission planner for a battery-electric VTOL: lift + cruise aircraft (cruise
on the wing, pulled by propellers) and multicopters (cruise on the lift
rotors).

The mission is a list of segments (hover, vertical climb, transition, climb,
cruise, loiter, descent, ...). Each segment is flown at constant power. The
battery energy then gives the state of charge after every segment, the
reserve at landing and the peak C-rate.

Two ways of flying forward
--------------------------
wing-borne  (the aircraft has a main wing)  the wing carries the weight; the
            propellers are trimmed (BEM) to the drag from the aircraft polar
rotor-borne (no main wing: a multicopter)   the lift rotors carry the weight
            and tilt forward to overcome the drag; their power comes from
            momentum theory plus blade profile power, scaled to reproduce the
            BEM hover power so hover and slow flight join without a jump
FlyMission picks the mode from ac['wing'].

What is implemented
-------------------
DragModel / Drag   drag in wing-borne flight from a whole-aircraft polar
                   (lift, induced and parasite drag of every component), and
                   the zero-lift drag area for rotor-borne flight
WingPolar          a simple polar from one wing plus parasite items, for
                   stand-alone use
RotorTrim          collective of a rotor that gives a thrust (BEM.Design),
                   cached; the shaft power follows
LevelPower         wing-borne flight power
RotorBornePower    rotor-borne flight power
PowerCurve, RotorPowerCurve
                   electrical power against speed: best endurance speed
                   (minimum power) and best range speed (minimum energy per
                   metre), and the stall speed in wing-borne flight
FlyMission         flies the segment list, returns the segment table, time
                   histories (altitude, power, state of charge, distance) and
                   the totals (energy, reserve, range margin, C-rate)

Segment types (fields: h = end altitude [m], V = speed [m/s], rate = climb or
sink rate [m/s], time [s], dist [km]; see SEGMENT_TYPES)
    hover       time                 lift rotors carry the weight
    vclimb      h, rate              lift rotors, axial climb
    vdescent    h, rate              lift rotors, axial descent (uniform
                                     inflow model, handles the vortex ring
                                     state with an empirical fit)
    transition  V, time              speed changes from the current speed to
                                     V (0 = back to hover); lift rotors carry
                                     the full weight the whole time. Wing-
                                     borne: the propellers accelerate the
                                     aircraft and overcome the zero-lift drag
    climb       h, V, rate           climb in forward flight
    cruise      V, dist or time      level flight; V blank = best range speed
    loiter      V, time              level flight; V blank = best endurance
    descent     h, V, rate           descent in forward flight (wing-borne:
                                     propellers off when no thrust is needed)

Why it is crude
---------------
* quasi-steady: constant power in each segment at its mean altitude; no
  acceleration except in transitions, no turns, no wind
* transition: lift rotors at hover power the whole time (no wing lift, no
  edgewise inflow benefit), so it is conservative; ac['transition_power']
  replaces it (Main.run_mission with the option "From the transition trims")
* wing-borne flight: the lift comes from the aircraft polar (every surface on
  its own, no trim); parasite drag by skin friction build-up
* rotor-borne flight: uniform (Glauert) inflow, one mean blade drag
  coefficient, no rotor in-plane (H) force, not valid in a steep descent
* battery: constant usable energy (specific energy x mass), no voltage sag,
  no temperature or C-rate effect on capacity
* motor and ESC: constant efficiencies; avionics and payload: constant power
* several rotor groups share the thrust equally per rotor

Ducted fans (Fan, FanTrim; Stage 2 of Docs/EDF_Integration_Plan.md)
--------------------------------------------------------------------
A fan group (Fan) can be in ac['lift'] or ac['prop'] beside rotor groups. Its rpm is
trimmed to the thrust (EDF.trim), up to full throttle (its rpm, or P_max). When fan
groups take part, every fan group and the rotor groups together share the thrust in
proportion to their full thrust (the rotor groups among themselves still equally per
rotor). A lift fan in a vertical descent is taken at its hover point (no inflow from
below in the fan model); forward flight on lift fans without a wing is refused.

Every segment keeps the operating point of every rotor and fan group trimmed in it
(OperatingPoint: thrust and shaft power of one rotor or fan, rpm, collective or phi and
psi; phase 2 of Docs/Results_Redesign_Plan.md): the Ducted fans tab marks them on its
plots, and Main.export_csv writes them to mission_operating_points.csv.
'''
import os
import sys
import warnings
import numpy as np

# Run on its own (python MissionPlanner.py) or imported by a script in this
# folder, only this folder is on the import path: add Main and its analysis
# folders when they are missing, as Main.py does.
_MAIN = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _folder in ('', 'Aerodynamics', 'Structures', 'Controls', 'Design', 'Propulsion',
                'functional', 'existingdata'):
    _path = os.path.normpath(os.path.join(_MAIN, _folder))
    if _path not in sys.path:
        sys.path.insert(0, _path)

import Aerodynamics as AE
import MomentumCode as MC
import BEM
import EDF

G = 9.80665

# type: (label, required fields, optional fields)
SEGMENT_TYPES = {
    'hover':      ('Hover',                 ('time',),             ()),
    'vclimb':     ('Vertical climb',        ('h', 'rate'),         ()),
    'vdescent':   ('Vertical descent',      ('h', 'rate'),         ()),
    'transition': ('Transition',            ('V', 'time'),         ()),
    'climb':      ('Climb (forward)',       ('h', 'V', 'rate'),    ()),
    'cruise':     ('Cruise',                (),                    ('V', 'dist', 'time')),
    'loiter':     ('Loiter',                ('time',),             ('V',)),
    'descent':    ('Descent (forward)',     ('h', 'V', 'rate'),    ()),
}
FIELD_LABELS = dict(h='end altitude', V='speed', rate='rate', time='time', dist='distance')


# ------------------------------------------------------------------------------
# Drag
# ------------------------------------------------------------------------------
def DragModel(polar=None, parasite=None, f_extra=0.0):
    '''
    Aircraft drag for the mission.

    polar(V, h)    -> dict(alpha [deg], CL, CD (arrays over alpha), S_ref
                      [m^2], CL_max): the whole-aircraft polar for wing-borne
                      flight (None when there is no wing)
    parasite(V, h) -> zero-lift drag area D / q [m^2] of the airframe, used
                      in rotor-borne flight (None: only f_extra)
    f_extra        : extra drag area [m^2] (booms, stopped rotors, gear)
    '''
    return dict(polar=polar, parasite=parasite, f_extra=float(f_extra), _cache={})


def WingPolar(wing, others=(), fuselage=None, method='lifting_line'):
    '''
    A simple aircraft polar for DragModel: one wing carries all the lift, the
    other items add zero-lift drag.

    wing     : dict(S, b, lmb, sweep, dihedral, twist, airfoil) -- WingAero
               keyword arguments (S, b of both sides)
    others   : [dict(S, b, lmb, tc, x_tc)] surfaces with parasite drag only
    fuselage : dict(L, D, Swet) [m, m, m^2] or None
    Returns (polar, parasite) functions of (V, h).
    '''
    def parasite(V, h):
        _, _, rho, mu, a_sound = AE.ISA(h)
        f = 0.0
        for s in others:
            c_root = 2.0 * s['S'] / (s['b'] * (1.0 + s['lmb']))
            mac = 2.0 / 3.0 * c_root * (1.0 + s['lmb'] + s['lmb'] ** 2) / (1.0 + s['lmb'])
            f += s['S'] * AE.ParasiteDrag(s['S'], mac, s['tc'], s['x_tc'], rho * V * mac / mu, M=V / a_sound)
        if fuselage is not None:
            f += AE.BodyDrag(fuselage['L'], fuselage['D'], fuselage['Swet'], V, h)
        return f

    def polar(V, h):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            w = AE.WingAero(alpha=np.arange(-8.0, 25.01, 0.25), V=V, h=h, method=method, **wing)
        return dict(alpha=w['alpha'], CL=w['CL'], CD=w['CD'] + parasite(V, h) / wing['S'],
                    S_ref=wing['S'], CL_max=w['CL_max'])

    return polar, parasite


def _polar(model, V, h):
    '''the aircraft polar at (V, h), cached'''
    if model['polar'] is None:
        raise ValueError('wing-borne flight needs a main wing (a surface with the role "Main wing")')
    key = (round(V, 6), round(h, 3))
    if key not in model['_cache']:
        model['_cache'][key] = model['polar'](V, h)
    return model['_cache'][key]


def Drag(model, L, V, h):
    '''
    Drag [N] in wing-borne flight at speed V [m/s], altitude h [m], with the
    aircraft carrying the lift L [N] on its surfaces.
    Returns dict(D, CL, CL_max, stall, alpha [deg], L_D, q).
    '''
    if V <= 0:
        raise ValueError('Drag: the speed must be positive')
    _, _, rho, _, _ = AE.ISA(h)
    q = 0.5 * rho * V ** 2
    pol = _polar(model, V, h)
    S = pol['S_ref']
    CL = L / (q * S)
    top = int(np.argmax(pol['CL'])) + 1           # rising part of the lift curve
    # (kept rising: a lift curve that levels off at the stall may wobble)
    rising = np.maximum.accumulate(pol['CL'][:top])
    alpha = float(np.interp(CL, rising, pol['alpha'][:top]))
    D = q * S * float(np.interp(CL, rising, pol['CD'][:top])) + q * model['f_extra']
    return dict(D=D, CL=CL, CL_max=pol['CL_max'], stall=bool(CL > pol['CL_max']), alpha=alpha,
                L_D=L / D if D > 0 else np.nan, q=q)


def ParasiteArea(model, V, h):
    '''Zero-lift drag area D / q [m^2] of the airframe (rotor-borne flight).'''
    f = model['f_extra']
    if model['parasite'] is not None and V > 0.1:
        f += model['parasite'](V, h)
    return f


def StallSpeed(model, mass, h):
    '''Stall speed [m/s] at altitude h (level flight, CL_max of the aircraft polar).'''
    _, _, rho, _, _ = AE.ISA(h)
    pol = _polar(model, 15.0, h)
    return np.sqrt(2.0 * mass * G / (rho * pol['S_ref'] * pol['CL_max']))


# ------------------------------------------------------------------------------
# Rotors
# ------------------------------------------------------------------------------
def Rotor(rpm, count, n=30, name='', model=None, **blade):
    '''
    Rotor group for the mission: rpm, number of rotors and the BEM blade
    keyword arguments (N, airfoil, c, twist, tap, R, rcut). model: its own
    BEM design model (None: the model passed to the mission functions).
    '''
    if not rpm > 0:
        raise ValueError('rotor group%s: the speed must be positive (it is %g rpm)'
                         % (' "%s"' % name if name else '', rpm))
    return dict(W=rpm * 2.0 * np.pi / 60.0, count=int(count), name=name, blade=dict(n=n, **blade),
                model=model, _cache={})


def _groups(rotors):
    '''a rotor group, a list of groups or None -> list of groups'''
    if rotors is None:
        return []
    return [rotors] if isinstance(rotors, dict) else list(rotors)


def Fan(fan, count, name=''):
    '''
    Ducted fan group for the mission: the fan dict of the design (Main.py fans; the keys of
    EDF.KEYS, P_max, f_duct) and the number of fans.
    '''
    return dict(kind='fan', fan=dict(fan), count=int(count), name=name, _cache={})


def _is_fan(group):
    return group.get('kind') == 'fan'


def FanTrim(T, group, V, h):
    '''
    One fan of the group at the rpm that gives the thrust T [N] at the speed V [m/s] along its
    axis (V < 0, a descent: the hover point), altitude h [m]: the EDF point with P = shaft power,
    eta = T V / P and fan = True. Cached. Raises ValueError beyond full throttle.
    '''
    key = (round(T, 4), round(max(V, 0.0), 4), round(h, 2))
    cache = group['_cache']
    if key not in cache:
        _, _, rho, _, a_sound = AE.ISA(h)
        try:
            r = EDF.trim(group['fan'], T, max(V, 0.0), rho, a_sound)
        except ValueError as err:
            raise ValueError('fan group "%s": %s' % (group['name'], err)) from None
        cache[key] = dict(r, P=r['Ps'], fan=True)
    return cache[key]


def _full_thrust(group, V, h, model):
    '''thrust [N] of one rotor (largest over the collective) or one fan (full throttle) of a group'''
    key = ('full', round(V, 4), round(h, 2), model)
    cache = group['_cache']
    if key not in cache:
        _, _, rho, mu_air, a_sound = AE.ISA(h)
        if _is_fan(group):
            cache[key] = max(EDF.full(group['fan'], max(V, 0.0), rho, a_sound)['T'], 0.0)
        else:
            m = group.get('model') or model
            m = 'uniform' if V < 0 else m
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                cache[key] = max(BEM.Design(m, group['W'], th, V=V, rho=rho, a_sound=a_sound, mu_air=mu_air,
                                            **group['blade'])['T'] for th in np.arange(COLLECTIVES[0], COLLECTIVES[1] + 0.1, 2.5))
    return cache[key]


COLLECTIVES = (-10.0, 45.0)       # range of the collective pitch in the mission [deg]


def RotorTrim(T, rotor, V, h, model='bemt_tip', bounds=COLLECTIVES):
    '''
    BEM design results (BEM.Design) of one rotor of the group at the
    collective that gives the thrust T [N], axial speed V [m/s] (negative =
    descent, then the uniform inflow model is used), altitude h [m]. A group
    with its own model (Rotor(model=...)) uses that instead of model. Results
    are cached. Raises ValueError when the rotor cannot make the thrust.
    '''
    model = rotor.get('model') or model
    if V < 0:
        model = 'uniform'
    key = (round(T, 4), round(V, 4), round(h, 2), model)
    cache = rotor['_cache']
    if key in cache:
        return cache[key]
    _, _, rho, mu_air, a_sound = AE.ISA(h)

    def design(theta):
        return BEM.Design(model, rotor['W'], theta, V=V, rho=rho, a_sound=a_sound, mu_air=mu_air,
                          **rotor['blade'])

    tol = 1e-4 * abs(T) + 1e-4
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        # bracket the thrust, starting from the last trimmed collective
        a = float(np.clip(rotor.get('_last', 15.0), *bounds))
        ra = design(a)
        fa = ra['T'] - T
        best = ra['T']
        step = 3.0 if fa < 0 else -3.0
        while True:
            b = float(np.clip(a + step, *bounds))
            if b == a:
                raise ValueError('the rotor cannot make %.1f N (max %.1f N between %.0f and %.0f '
                                 'deg collective at %.1f m/s)' % (T, best, bounds[0], bounds[1], V))
            rb = design(b)
            fb = rb['T'] - T
            best = max(best, rb['T'])
            if fa * fb <= 0:
                break
            a, ra, fa, step = b, rb, fb, 1.5 * step
        # Illinois (false position) iterations
        res = ra if abs(fa) < abs(fb) else rb
        for _ in range(40):
            if abs(res['T'] - T) < tol:
                break
            c = b - fb * (b - a) / (fb - fa)
            res = design(c)
            fc = res['T'] - T
            if fc * fb < 0:
                a, fa = b, fb
            else:
                fa *= 0.5
            b, fb = c, fc
    rotor['_last'] = res['theta']
    cache[key] = res
    return res


def GroupPower(rotors, T_total, V, h, model='bemt_tip'):
    '''
    Shaft power [W] of one or more rotor groups that share the thrust T_total
    [N] equally per rotor, each trimmed with RotorTrim at the axial speed V.
    With fan groups (Fan) among them, every fan group and the rotor groups
    together take the same share of their full thrust (_full_thrust; the rotor
    groups as one, equally per rotor, the weakest rotor setting their full
    thrust), each fan trimmed with FanTrim.
    Returns (power, [BEM or EDF results of one rotor or fan of each group]).
    '''
    groups = _groups(rotors)
    fans = [g for g in groups if _is_fan(g)]
    rotor_groups = [g for g in groups if not _is_fan(g)]
    n = sum(g['count'] for g in rotor_groups)
    if fans:
        F_rotors = n * min(_full_thrust(g, V, h, model) for g in rotor_groups) if rotor_groups else 0.0
        F_fans = {id(g): g['count'] * _full_thrust(g, V, h, model) for g in fans}
        total = F_rotors + sum(F_fans.values())
        if total <= 0.0 or T_total > total * (1.0 + 1e-6):
            raise ValueError('the %s cannot make %.1f N (at most %.1f N at full throttle at %.1f m/s)'
                             % ('rotors and fans' if rotor_groups else 'fans', T_total, total, V))
        share = min(T_total / total, 1.0)
    P, ops = 0.0, []
    for g in groups:
        if _is_fan(g):
            op = FanTrim(share * F_fans[id(g)] / g['count'], g, V, h)
        else:
            op = RotorTrim((share * F_rotors if fans else T_total) / n, g, V, h, model)
        P += op['P'] * g['count']
        ops.append(op)
    return P, ops


def OperatingPoint(role, group, op, V):
    '''
    What one rotor or fan of a group does in a mission segment (phase 2 of Docs/Results_Redesign_Plan.md): op is its
    RotorTrim or FanTrim result at the axial speed V [m/s]. Returns dict(group (its name), role ('lift' or 'prop'),
    fan (True for a fan group), count, V (a fan: at least 0, as FanTrim takes it), T [N] and P [W shaft] of one rotor
    or fan, rpm, theta (collective [deg]; NaN for a fan), phi, psi (NaN for a rotor)).
    '''
    fan = _is_fan(group)
    return dict(group=group['name'], role=role, fan=fan, count=int(group['count']), V=float(max(V, 0.0) if fan else V),
                T=float(op['T']), P=float(op['P']), rpm=float(op['rpm'] if fan else group['W'] * 30.0 / np.pi),
                theta=np.nan if fan else float(op['theta']), phi=float(op['phi']) if fan else np.nan,
                psi=float(op['psi']) if fan else np.nan)


def _trim_text(op):
    '''how a rotor or fan of the notes is trimmed: its collective, or its rpm'''
    return '%.0f rpm' % op['rpm'] if op.get('fan') else 'θ0 = %.1f°' % op['theta']


# ------------------------------------------------------------------------------
# Forward flight power
# ------------------------------------------------------------------------------
def _electric(ac, P_shaft):
    return P_shaft / ac['eta'] + ac['P_aux']


def LevelPower(ac, V, h, model='bemt_tip', gamma=0.0):
    '''
    Wing-borne flight at speed V, flight path angle gamma [rad]: propeller
    thrust T = D + W sin(gamma) (propellers off when negative).
    Returns dict(P_elec, P_shaft, T, drag dict, op (propeller BEM results or None), ops (those of
    every propulsion group, GroupPower; [] when the propellers are off)).
    '''
    W = ac['mass'] * G
    drag = Drag(ac['drag'], W * np.cos(gamma), V, h)
    T = drag['D'] + W * np.sin(gamma)
    if T <= 0:
        return dict(P_elec=_electric(ac, 0.0), P_shaft=0.0, T=T, drag=drag, op=None, ops=[])
    if not _groups(ac['prop']):
        raise ValueError('wing-borne flight needs a propulsion rotor group (propeller) or a propulsion fan group')
    P_shaft, ops = GroupPower(ac['prop'], T, V, h, model)
    return dict(P_elec=_electric(ac, P_shaft), P_shaft=P_shaft, T=T, drag=drag, op=ops[0], ops=ops)


def _solidity(blade):
    '''blade area / disk area of a linearly tapered blade from rcut to R'''
    return (blade['N'] * 0.5 * blade['c'] * (1.0 + blade['tap']) * (blade['R'] - blade['rcut'])
            / (np.pi * blade['R'] ** 2))


def _reynolds_75(rotor, h):
    '''Reynolds number of the blade section at 0.75 R in hover'''
    _, _, rho, mu_air, _ = AE.ISA(h)
    b = rotor['blade']
    s = (0.75 * b['R'] - b['rcut']) / (b['R'] - b['rcut'])
    return rho * 0.75 * rotor['W'] * b['R'] * b['c'] * (1.0 - (1.0 - b['tap']) * s) / mu_air


def _blade_cd(airfoil, CT, sigma, Re=None):
    '''
    mean blade drag coefficient at the mean lift coefficient 6 CT / sigma,
    from the section model of the rotor code (Aerodynamics.SectionDrag): a
    simple airfoil's drag polynomial at its angle alpha_L0 + cl / a0, or a
    tabulated airfoil's polars at the Reynolds number Re
    '''
    return float(AE.SectionDrag(airfoil, 6.0 * CT / sigma, Re))


KAPPA = 1.15               # induced power factor of the rotor-borne model


def _hover_factor(rotor, T, h, model):
    '''
    Factor on the induced + profile power of the momentum model that makes
    it reproduce the BEM hover power of one rotor at the thrust T, so hover
    (BEM) and slow rotor-borne flight (momentum) join without a jump.
    '''
    key = ('hover factor', round(T, 3), round(h, 1), model)
    if key not in rotor['_cache']:
        op = RotorTrim(T, rotor, 0.0, h, model)
        _, _, rho, _, _ = AE.ISA(h)
        b = rotor['blade']
        A, WR = np.pi * b['R'] ** 2, rotor['W'] * b['R']
        CT, sigma = T / (rho * A * WR ** 2), _solidity(b)
        CP = (KAPPA * CT * np.sqrt(CT / 2.0)
              + sigma * _blade_cd(b['airfoil'], CT, sigma, _reynolds_75(rotor, h)) / 8.0)
        rotor['_cache'][key] = float(np.clip(op['P'] / (CP * rho * A * WR ** 3), 0.3, 3.0))
    return rotor['_cache'][key]


def RotorBornePower(ac, V, h, gamma=0.0, model='bemt_tip'):
    '''
    Forward flight on the lift rotors (no wing) at speed V [m/s], flight path
    angle gamma [rad]. The total thrust balances weight and drag,
        T sin(tilt) = D + W sin(gamma),   T cos(tilt) = W cos(gamma)
    so the disks tilt forward by tilt from the normal to the flight path and
    see the advance ratio mu = V cos(tilt) / (W R) and the inflow
    lam_fs = V sin(tilt) / (W R). Power coefficient per rotor:
        CP = CT lam_fs + k (KAPPA CT lam_i + sigma Cd / 8 (1 + 4.65 mu^2))
    climb and drag power, plus induced (Glauert inflow) and blade profile
    power scaled by the factor k that matches the BEM hover power.

    Returns dict(P_elec, P_shaft, T [N] total, tilt [rad], D [N], mu, f [m^2])
    '''
    lift = _groups(ac['lift'])
    if not lift:
        raise ValueError('rotor-borne flight needs lift rotors')
    _no_lift_fans(lift)
    W = ac['mass'] * G
    _, _, rho, _, _ = AE.ISA(h)
    f = ParasiteArea(ac['drag'], V, h)
    D = 0.5 * rho * V ** 2 * f
    Fx, Fz = D + W * np.sin(gamma), W * np.cos(gamma)
    T, tilt = np.hypot(Fx, Fz), np.arctan2(Fx, Fz)
    n = sum(g['count'] for g in lift)
    P, mu_max = 0.0, 0.0
    for g in lift:
        b = g['blade']
        A, WR = np.pi * b['R'] ** 2, g['W'] * b['R']
        CT, sigma = T / n / (rho * A * WR ** 2), _solidity(b)
        mu, lam_fs = V * np.cos(tilt) / WR, V * np.sin(tilt) / WR
        k = _hover_factor(g, W / n, h, model)
        try:
            lam_i = MC.ForwardInflow(CT, mu, lam_fs) - lam_fs
        except RuntimeError:
            raise ValueError('the descent is too steep for the rotor-borne model (vortex ring state)')
        cd = _blade_cd(b['airfoil'], CT, sigma, _reynolds_75(g, h))
        CP = CT * lam_fs + k * (KAPPA * CT * lam_i + sigma * cd / 8.0 * (1.0 + 4.65 * mu ** 2))
        P += max(CP, 0.0) * rho * A * WR ** 3 * g['count']
        mu_max = max(mu_max, mu)
    return dict(P_elec=_electric(ac, P), P_shaft=P, T=T, tilt=tilt, D=D, mu=mu_max, f=f)


def _no_lift_fans(lift):
    '''forward flight without a wing on lift fans is not modelled (they would have to tilt)'''
    if any(_is_fan(g) for g in lift):
        raise ValueError('forward flight without a wing on lift fans is not modelled yet (Stage 3 of '
                         'Docs/EDF_Integration_Plan.md)')


def _best(V, y):
    '''speed of the minimum of y(V): parabola through the grid minimum and its neighbours'''
    i = int(np.clip(np.argmin(y), 1, len(y) - 2))
    c = np.polyfit(V[i - 1:i + 2], y[i - 1:i + 2], 2)
    v = -c[1] / (2 * c[0]) if c[0] > 0 else V[int(np.argmin(y))]
    return float(np.clip(v, V[0], V[-1]))


def PowerCurve(ac, h, model='bemt_tip', n=18, V_max_factor=3.0):
    '''
    Electrical power against speed in level wing-borne flight, from 1.1 x the
    stall speed up to V_max_factor x stall speed (or until the propeller runs
    out of thrust).

    Returns dict(V, P_elec, D, L_D arrays, V_stall, V_end (best endurance,
    minimum power), V_range (best range, minimum energy per metre), P_end,
    P_range, h, mode='wing')
    '''
    if not _groups(ac['prop']):
        raise ValueError('wing-borne flight needs a propulsion rotor group (propeller) or a propulsion fan group')
    Vs = StallSpeed(ac['drag'], ac['mass'], h)
    V, P, D, LD = [], [], [], []
    for v in Vs * np.linspace(1.1, V_max_factor, n):
        try:
            r = LevelPower(ac, v, h, model)
        except ValueError:
            break                                 # propeller out of thrust
        V.append(v)
        P.append(r['P_elec'])
        D.append(r['drag']['D'])
        LD.append(r['drag']['L_D'])
    if len(V) < 3:
        raise ValueError('the propeller cannot sustain level flight above the stall speed '
                         '(%.1f m/s)' % Vs)
    V, P = np.array(V), np.array(P)
    V_end, V_range = _best(V, P), _best(V, P / V)
    return dict(V=V, P_elec=P, D=np.array(D), L_D=np.array(LD), V_stall=Vs, h=h, mode='wing',
                V_end=V_end, V_range=V_range,
                P_end=float(np.interp(V_end, V, P)), P_range=float(np.interp(V_range, V, P)))


def RotorPowerCurve(ac, h, model='bemt_tip', n=25, mu_max=0.35):
    '''
    Electrical power against speed in level rotor-borne flight, from hover up
    to the advance ratio mu_max of the slowest lift rotor.

    Returns the same dict as PowerCurve (V_stall is nan, mode='rotor').
    '''
    lift = _groups(ac['lift'])
    if not lift:
        raise ValueError('rotor-borne flight needs lift rotors')
    _no_lift_fans(lift)
    V = np.linspace(0.0, mu_max * min(g['W'] * g['blade']['R'] for g in lift), n)
    P = np.array([RotorBornePower(ac, v, h, 0.0, model)['P_elec'] for v in V])
    D = np.array([RotorBornePower(ac, v, h, 0.0, model)['D'] for v in V])
    V_end = _best(V, P)
    V_range = _best(V[1:], P[1:] / V[1:])
    return dict(V=V, P_elec=P, D=D, L_D=np.full(n, np.nan), V_stall=np.nan, h=h, mode='rotor',
                V_end=V_end, V_range=V_range,
                P_end=float(np.interp(V_end, V, P)), P_range=float(np.interp(V_range, V, P)))


# ------------------------------------------------------------------------------
# Mission
# ------------------------------------------------------------------------------
def _check(i, seg):
    kind = seg.get('kind')
    if kind not in SEGMENT_TYPES:
        raise ValueError('Mission segment %d: unknown type "%s" (one of %s)'
                         % (i, kind, ', '.join(SEGMENT_TYPES)))
    label, need, _ = SEGMENT_TYPES[kind]
    if seg.get('name'):
        label = '"%s", %s' % (seg['name'], label)
    missing = [FIELD_LABELS[k] for k in need if seg.get(k) is None]
    if missing:
        raise ValueError('Mission segment %d (%s): needs %s' % (i, label, ', '.join(missing)))
    for k in ('rate', 'time', 'dist'):
        if seg.get(k) is not None and seg[k] <= 0:
            raise ValueError('Mission segment %d (%s): %s must be positive'
                             % (i, label, FIELD_LABELS[k]))
    if kind == 'cruise' and seg.get('dist') is None and seg.get('time') is None:
        raise ValueError('Mission segment %d (Cruise): needs a distance or a time' % i)


def FlyMission(segments, ac, battery, h0=0.0, model='bemt_tip', verbose=False):
    '''
    Fly the mission.

    segments : [dict(kind, name, h, V, rate, time, dist)] (unused fields None)
    ac       : dict(mass [kg], drag = DragModel, lift = lift rotor group(s),
                    prop = propulsion rotor group(s) (Rotor, a list of them,
                    or None; fan groups (Fan) may be among both),
                    wing = True for wing-borne forward flight
                    (default: the drag model has a polar), eta = motor x ESC
                    efficiency, P_aux = avionics + payload power [W],
                    transition_power = None, or a function (speed before, speed
                    after [m/s], time [s], altitude [m]) -> (lift rotor and
                    propeller shaft power [W], note, the time it really takes
                    [s]) for the transitions)
    battery  : dict(mass [kg], e_spec [Wh/kg], reserve = state of charge to
                    keep at landing (0 to 1))
    h0       : altitude at the start [m];  model: BEM design model

    Returns
    -------
    dict: segments = [dict(name, kind, t0, t1, h0, h1, V, x0, x1, P_elec,
                           P_lift, P_prop (shaft), T_lift, T_prop (thrust of all
                           lift rotors and all propellers [N]; nan when the
                           transition power comes from elsewhere), E [Wh], soc0, soc1, note,
                           points (OperatingPoint of every rotor and fan group trimmed in it;
                           none in rotor-borne forward flight, where no group is trimmed on
                           its own, and in a transition with its power from elsewhere))],
          mode ('wing' or 'rotor'),
          E_batt, E_used [Wh], soc_end, reserve, feasible, empty_at /
          reserve_at (number of the segment where the battery empties / drops
          below the reserve, or None), t_total [s],
          dist [km], P_max [W], C_max [1/h], range_margin [km] (extra cruise
          at the best range speed down to the reserve), curve (power curve
          at the main cruise altitude or None), V_stall
    '''
    if not segments:
        raise ValueError('Mission: no segments')
    for i, seg in enumerate(segments, 1):
        _check(i, seg)
    m, W = ac['mass'], ac['mass'] * G
    E_batt = battery['mass'] * battery['e_spec']
    if E_batt <= 0:
        raise ValueError('Mission: the battery has no energy (mass x specific energy)')
    lift, prop = _groups(ac.get('lift')), _groups(ac.get('prop'))
    winged = bool(ac.get('wing', ac['drag']['polar'] is not None))
    curves = {}

    def curve(h):
        key = round(h, 1)
        if key not in curves:
            curves[key] = PowerCurve(ac, h, model) if winged else RotorPowerCurve(ac, h, model)
        return curves[key]

    def keep(role, groups, ops, V):
        '''the operating point of every group of a role in this segment (OperatingPoint)'''
        points.extend(OperatingPoint(role, g, op, V) for g, op in zip(groups, ops))

    def lift_power(h, V):
        if not lift:
            raise ValueError('hover and vertical segments need lift rotors or lift fans')
        P, ops = GroupPower(lift, W, V, h, model)
        keep('lift', lift, ops, V)
        return P, ops[0]

    out, t, h, x, V_now, E_used = [], 0.0, float(h0), 0.0, 0.0, 0.0
    for i, seg in enumerate(segments, 1):
        kind = seg['kind']
        label = SEGMENT_TYPES[kind][0]
        name = seg.get('name') or label
        h1, V, note, P_lift, P_prop, T_lift, T_prop = h, 0.0, '', 0.0, 0.0, 0.0, 0.0
        points = []
        try:
            if kind == 'hover':
                dt, T_lift = seg['time'], W
                P_lift, op = lift_power(h, 0.0)
                note = ('lift fans %s, FM_e = %.2f' % (_trim_text(op), op['FMe']) if op.get('fan') else
                        'lift rotors θ0 = %.1f°, FM = %.2f' % (op['theta'], op['FM']))
            elif kind in ('vclimb', 'vdescent'):
                h1, rate = seg['h'], seg['rate']
                up = kind == 'vclimb'
                if (h1 <= h) if up else (h1 >= h):
                    raise ValueError('the end altitude must be %s the current %.0f m'
                                     % ('above' if up else 'below', h))
                dt, T_lift = abs(h1 - h) / rate, W
                P_lift, op = lift_power(0.5 * (h + h1), rate if up else -rate)
                note = 'lift %s %s' % ('fans' if op.get('fan') else 'rotors', _trim_text(op))
                if op.get('fan') and not up:
                    note += ' (at the hover point)'
            elif kind == 'transition':
                V, dt = seg['V'], seg['time']
                if V < 0:
                    raise ValueError('the speed must be >= 0')
                Vm = 0.5 * (V_now + V)
                own = ac.get('transition_power')
                if own is not None:
                    P_lift, P_prop, note, dt = own(V_now, V, dt, h)
                    T_lift = T_prop = np.nan
                    note = '%.1f → %.1f m/s, %s' % (V_now, V, note)
                else:
                    T_lift = W
                    P_lift, op = lift_power(h, 0.0)
                    note = '%.1f → %.1f m/s, lift rotors at hover power' % (V_now, V)
                if own is not None:
                    pass
                elif winged:
                    T = m * (V - V_now) / dt
                    if Vm > 0:
                        T += Drag(ac['drag'], 0.0, Vm, h)['D']
                    if T > 0:
                        if not prop:
                            raise ValueError('needs a propulsion rotor group (propeller) or a propulsion fan group')
                        T_prop = T
                        P_prop, ops = GroupPower(prop, T, Vm, h, model)
                        keep('prop', prop, ops, Vm)
                else:
                    note += ' (no wing: the lift rotors accelerate the aircraft)'
                x += Vm * dt
            elif kind in ('climb', 'descent'):
                h1, V, rate = seg['h'], seg['V'], seg['rate']
                up = kind == 'climb'
                if (h1 <= h) if up else (h1 >= h):
                    raise ValueError('the end altitude must be %s the current %.0f m'
                                     % ('above' if up else 'below', h))
                if rate >= V:
                    raise ValueError('the rate must be smaller than the speed')
                gamma = np.arcsin(rate / V) * (1 if up else -1)
                dt = abs(h1 - h) / rate
                if winged:
                    r = LevelPower(ac, V, 0.5 * (h + h1), model, gamma)
                    P_prop, T_prop = r['P_shaft'], max(r['T'], 0.0)
                    keep('prop', prop, r['ops'], V)
                    note = 'γ = %.1f°, CL = %.2f, L/D = %.1f%s' % (
                        np.degrees(gamma), r['drag']['CL'], r['drag']['L_D'],
                        (', fans off (glide)' if all(_is_fan(g) for g in prop) else ', propeller off (glide)')
                        if r['op'] is None else '')
                    if r['drag']['stall']:
                        note += ', WING STALLED'
                else:
                    r = RotorBornePower(ac, V, 0.5 * (h + h1), gamma, model)
                    P_lift, T_lift = r['P_shaft'], r['T']
                    note = 'rotor-borne, γ = %.1f°, disk tilt %.1f°, μ = %.2f' % (
                        np.degrees(gamma), np.degrees(r['tilt']), r['mu'])
                x += V * np.cos(gamma) * dt
            else:                                 # cruise, loiter
                V = seg.get('V')
                if V is None:
                    c = curve(h)
                    V = c['V_range'] if kind == 'cruise' else c['V_end']
                    note = 'best %s speed, ' % ('range' if kind == 'cruise' else 'endurance')
                if V <= 0:
                    raise ValueError('the speed must be positive')
                if seg.get('dist') is not None:
                    dt = seg['dist'] * 1000.0 / V
                else:
                    dt = seg['time']
                if winged:
                    r = LevelPower(ac, V, h, model)
                    P_prop, T_prop = r['P_shaft'], max(r['T'], 0.0)
                    keep('prop', prop, r['ops'], V)
                    note += 'CL = %.2f, L/D = %.1f' % (r['drag']['CL'], r['drag']['L_D'])
                    if r['op'] is not None:
                        note += ', %s %s, η = %.2f' % ('fans' if r['op'].get('fan') else 'prop', _trim_text(r['op']),
                                                       r['op']['eta'])
                    if r['drag']['stall']:
                        note += ', WING STALLED'
                else:
                    r = RotorBornePower(ac, V, h, 0.0, model)
                    P_lift, T_lift = r['P_shaft'], r['T']
                    note += 'rotor-borne, disk tilt %.1f°, μ = %.2f, drag %.1f N' % (
                        np.degrees(r['tilt']), r['mu'], r['D'])
                x += V * dt
        except ValueError as err:
            raise ValueError('Mission segment %d (%s): %s' % (i, name, err))

        P_elec = _electric(ac, P_lift + P_prop)
        E = P_elec * dt / 3600.0
        soc0 = 1.0 - E_used / E_batt
        E_used += E
        out.append(dict(name=name, kind=kind, t0=t, t1=t + dt, h0=h, h1=h1, V=V,
                        x0=out[-1]['x1'] if out else 0.0, x1=x, P_lift=P_lift, P_prop=P_prop,
                        T_lift=float(T_lift), T_prop=float(T_prop), P_elec=P_elec, E=E, soc0=soc0,
                        soc1=1.0 - E_used / E_batt, note=note, points=points))
        t, h = t + dt, h1
        V_now = V if kind not in ('hover', 'vclimb', 'vdescent') else 0.0

    soc_end = 1.0 - E_used / E_batt
    empty = next((k for k, s in enumerate(out, 1) if s['soc1'] < 0), None)
    below = next((k for k, s in enumerate(out, 1) if s['soc1'] < battery['reserve']), None)
    P_max = max(s['P_elec'] for s in out)
    cruise_h = [s['h0'] for s in out if s['kind'] in ('cruise', 'loiter')]
    try:
        main = curve(max(cruise_h, key=cruise_h.count) if cruise_h else max(s['h1'] for s in out))
    except ValueError:
        main = None                               # e.g. hover only, no forward flight possible
    spare = (soc_end - battery['reserve']) * E_batt          # Wh above the reserve
    margin = spare * 3600.0 / main['P_range'] * main['V_range'] / 1000.0 if main else np.nan
    res = dict(segments=out, mode='wing' if winged else 'rotor', E_batt=E_batt, E_used=E_used,
               soc_end=soc_end, reserve=battery['reserve'], feasible=soc_end >= battery['reserve'],
               empty_at=empty, reserve_at=below,
               t_total=t, dist=x / 1000.0, P_max=P_max, C_max=P_max / E_batt,
               range_margin=margin, curve=main,
               V_stall=main['V_stall'] if main else np.nan, mass=m, battery=battery)

    if verbose:
        print('Mission: %.2f kg, battery %.2f kg x %.0f Wh/kg = %.0f Wh, reserve %.0f %%, forward '
              'flight %s' % (m, battery['mass'], battery['e_spec'], E_batt, 100 * battery['reserve'],
                             'on the wing' if winged else 'on the lift rotors (no main wing)'))
        print('  %-3s %-22s %8s %8s %7s %8s %9s %8s %7s  %s'
              % ('#', 'segment', 'time[s]', 'alt[m]', 'V[m/s]', 'dist[km]', 'P_el[W]',
                 'E[Wh]', 'SOC', 'notes'))
        for k, s in enumerate(out, 1):
            print('  %-3d %-22s %8.0f %4.0f→%-4.0f %7.1f %8.2f %9.0f %8.1f %6.1f%%  %s'
                  % (k, s['name'][:22], s['t1'] - s['t0'], s['h0'], s['h1'], s['V'],
                     (s['x1'] - s['x0']) / 1000.0, s['P_elec'], s['E'], 100 * s['soc1'], s['note']))
        print('  total: %.1f min, %.2f km, %.0f Wh used of %.0f Wh, SOC at landing %.1f %% '
              '(reserve %.0f %%): %s'
              % (t / 60.0, x / 1000.0, E_used, E_batt, 100 * soc_end, 100 * battery['reserve'],
                 'FEASIBLE' if res['feasible'] else 'NOT FEASIBLE'))
        if empty:
            print('  THE BATTERY IS EMPTY during segment %d (%s)' % (empty, out[empty - 1]['name']))
        elif below:
            print('  the charge drops below the reserve during segment %d (%s)'
                  % (below, out[below - 1]['name']))
        print('  peak power %.0f W = %.1f C   |   energy above the reserve: %+.0f Wh'
              % (P_max, res['C_max'], spare))
        if main:
            stall = 'stall %.1f m/s, ' % main['V_stall'] if winged else ''
            print('  %s at %.0f m: %sbest endurance %.1f m/s (%.0f W), '
                  'best range %.1f m/s (%.0f W, %.1f Wh/km)'
                  % ('wing-borne' if winged else 'rotor-borne', main['h'], stall, main['V_end'],
                     main['P_end'], main['V_range'], main['P_range'],
                     main['P_range'] / main['V_range'] / 3.6))
            print('  range margin: %+.1f km of extra cruise at the best range speed' % margin)
    return res


if __name__ == '__main__':
    # Example 1: a 32 kg lift + cruise aircraft, wing-borne cruise
    foil = AE.Airfoil(a0=5.73, alpha_L0=-2.0, Cl_max=1.3, Cd0=0.011, Cd2=0.6)
    lift = Rotor(3500, 4, N=2, airfoil=foil, c=0.055, twist=-15, tap=0.6, R=0.38, rcut=0.06)
    prop = Rotor(5000, 1, N=2, airfoil=foil, c=0.04, twist=-28, tap=0.6, R=0.25, rcut=0.05)
    polar, parasite = WingPolar(dict(S=3.0, b=5.0, lmb=0.5, airfoil=AE.Airfoil(alpha_L0=-2.0)),
                                [dict(S=0.4, b=1.0, lmb=0.6, tc=0.1, x_tc=0.3)],
                                dict(L=2.5, D=0.3, Swet=1.9))
    ac = dict(mass=32.4, eta=0.9 * 0.97, P_aux=40.0, lift=lift, prop=prop,
              drag=DragModel(polar, parasite, f_extra=0.02))
    mission = [dict(kind='hover', time=30), dict(kind='vclimb', h=30, rate=2),
               dict(kind='transition', V=20, time=15), dict(kind='climb', h=150, V=20, rate=2),
               dict(kind='cruise', dist=8), dict(kind='loiter', time=180),
               dict(kind='cruise', dist=8), dict(kind='descent', h=30, V=20, rate=2),
               dict(kind='transition', V=0, time=15), dict(kind='vdescent', h=0, rate=1),
               dict(kind='hover', time=30)]
    FlyMission(mission, ac, dict(mass=3.0, e_spec=200.0, reserve=0.2), verbose=True)

    # Example 2: the same rotors as a 20 kg quadcopter with no wing, rotor-borne cruise
    print()
    quad = dict(mass=20.0, eta=0.9 * 0.97, P_aux=40.0, wing=False,
                lift=Rotor(3500, 4, N=2, airfoil=foil, c=0.055, twist=-15, tap=0.6, R=0.38, rcut=0.06),
                prop=None, drag=DragModel(f_extra=0.08))
    FlyMission(mission, quad, dict(mass=4.0, e_spec=200.0, reserve=0.2), verbose=True)

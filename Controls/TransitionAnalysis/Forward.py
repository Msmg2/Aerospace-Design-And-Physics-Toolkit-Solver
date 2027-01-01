'''
The forward-flight and transition analysis of a design (Stage 4 of
Docs/Stability_Plan.md).

forward_point(vehicle, rules, V, ...)
    One speed: the trim (ForwardTrim), A and B with the breakdown (ForwardDynamics),
    the modes with their levels (ForwardModes), the commands' authority and the stabiliser.
forward_sweep(vehicle, rules, speeds, ...)     the same over the speeds, from hover up
forward_sweeps(...)
    At one speed, the modes against the CG along x (with the loading cases), the
    altitude, the flight path angle and the angle of attack held
tracks(points)            {mode name: complex root at every point, nan where absent}
forward_responses(point, title...)             the time responses at one point
trim_with_wakes(...)      the trim with the rotor wakes on the other parts (Wakes)

The stabiliser is the one of the hover analysis (HoverAnalysis.Stabiliser: off, typed or
suggested gains); its commands go to the lift rotors and the surfaces as Allocation shares
them. Suggested gains are found again at every speed, or kept at their hover values
(gains = 'speed' or 'hover', GAIN_RULES). In forward flight the pitching moment also changes
with the vertical speed w (the pitch stiffness Mw, unstable when the CG is behind the neutral point),
and w follows the attitude. forward_gains therefore places the pair of the three states w, q,
theta together at the target frequency wn and damping zeta:
    K_theta = I wn^2 (1 + s),   K_q = I (2 zeta wn + Mq + z s)   (at least 0.25 I wn^2 and 0)
    s = Mw Zq / (wn^2 + z^2 - 2 zeta wn z),   z = -Zw
At hover Zq = 0 and these are the gains of the hover analysis; roll and yaw are the same as there.

A point that cannot be trimmed keeps its reason and is left blank in the plots.
In a sweep at one speed all modes get the set of names of the design itself (ForwardModes), so
that a line does not break where the lift rotors happen to carry half the weight.

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Axes import G
from DynamicAnalysis.Responses import response
from HoverAnalysis.Stabiliser import AXES, GAINS, stabilise, suggested_gains
from TransitionAnalysis.ForwardDynamics import COMMANDS, linearise_forward, forward_derivatives
from TransitionAnalysis.ForwardModes import forward_modes, rate_forward, is_longitudinal
from TransitionAnalysis.ForwardTrim import trim_at

DEG = np.pi / 180.0
GAIN_RULES = {'speed': 'Found again at every speed', 'hover': 'The hover gains at every speed'}
FORWARD_SWEEPS = {'cg': 'CG x [m]', 'altitude': 'Altitude [m]', 'gamma': 'Flight path angle [deg]',
                  'alpha': 'Angle of attack held [deg]'}
FORWARD_OUTPUTS = {'long': ('Δ airspeed [m/s]', 'Δ climb rate [m/s]', 'Δq [deg/s]', 'Δθ [deg]'),
                   'lat': ('Δv [m/s]', 'Δp [deg/s]', 'Δr [deg/s]', 'Δφ [deg]')}


def trim_with_wakes(vehicle, rules, V, gamma=0.0, accel=0.0, start=None, wakes=None, on=None):
    '''trim_at, solved twice more with the wakes of the rotors when wakes (a WakeModel) is given; adds wakes = its notes'''
    tr = trim_at(vehicle, rules, V, gamma, accel, None, start, on=on)
    if wakes is None or not tr['ok'] or not tr['on']:
        return tr
    notes = []
    for _ in range(2):
        blow = wakes.velocities(vehicle, tr)
        notes = blow['notes']
        tr = trim_at(vehicle, rules, V, gamma, accel, blow, tr, on=on)
        if not tr['ok']:
            break
    return dict(tr, wakes=notes)


def forward_gains(lin, wn, zeta, tau_yaw):
    '''the suggested gains at a trim (see the module notes) [N m/rad, N m s/rad]'''
    out = suggested_gains(lin, wn, zeta, tau_yaw)
    A, I = lin['A'], 1.0 / lin['J_inv'][1, 1]
    z = -A[2, 2]
    size = wn ** 2 + z ** 2 - 2.0 * zeta * wn * z
    if size > 1e-3 * wn ** 2:
        shift = A[4, 2] * A[2, 4] / size
        out['K_theta'] = float(I * wn ** 2 * max(1.0 + shift, 0.25))
        out['K_q'] = float(max(I * (2.0 * zeta * wn + A[4, 4] + z * shift), 0.0))
    return out


def induced_reference(vehicle, tr):
    '''the mean hover induced velocity of the lift rotors at their thrusts [m/s] (at least 1)'''
    if not tr['on']:
        return 1.0
    A = np.pi * vehicle.rotors.R ** 2
    return max(float(np.mean(np.sqrt(np.maximum(tr['T'], 0.0) / (2.0 * vehicle.rho * A)))), 1.0)


def forward_authority(vehicle, tr, lin):
    '''
    {axis: dict(max, accel, limited_by)}: the largest command of each axis (in both
    directions) before a rotor or a surface reaches its limit, with the sharing of the trim
    '''
    dT, dsurf = tr['alloc'].command(tr['V'], tr['power_of'], tr['on'])
    names = ('ailerons', 'elevator', 'rudder')
    out = {}
    for j, axis in enumerate(AXES):
        if not lin['commands'][axis]:
            out[axis] = dict(max=0.0, accel=0.0, limited_by='nothing can give it')
            continue
        best, by = np.inf, 'no limit known'
        for sign in ((1.0,) if axis == 'lift' else (1.0, -1.0)):
            if tr['on']:
                for i in range(vehicle.rotors.n):
                    d = sign * dT[i, j]
                    room = (tr['T_max'][i] - tr['T'][i]) if d > 0 else tr['T'][i]
                    if abs(d) > 1e-12 and room / abs(d) < best:
                        best, by = max(room, 0.0) / abs(d), '%s at %s' % (vehicle.rotors.names[i],
                                                                         'its largest thrust' if d > 0 else 'zero thrust')
            for i in range(3):
                d = sign * dsurf[i, j]
                room = vehicle.airframe.d_max[i] - np.sign(d) * tr['surf'][i]
                if abs(d) > 1e-12 and room / abs(d) < best:
                    best, by = max(room, 0.0) / abs(d), 'the %s at the largest deflection' % names[i]
        gain = 1.0 / vehicle.mass if axis == 'lift' else lin['J_inv'][j - 1, j - 1]
        out[axis] = dict(max=float(best), accel=float(best * gain), limited_by=by)
    return out


def forward_point(vehicle, rules, V, settings, gamma=0.0, start=None, wakes=None, hover_gains=None, on=None,
                  names=None):
    '''
    names: None, or the set of mode names to use whatever the share ('hover' or 'wing').
    settings: Main.TRANSITION (controller, gains, the targets, fq_class, fq_category ...)
    hover_gains: {gain: value} of the hover, used when settings gains = 'hover'.

    Returns the dict of trim_at (key trim), and when ok also A, B, parts, derivatives, modes,
    held (None, or the stabiliser's result with its modes), gains (its gains, or the suggested ones
    when it is off, for the flight in time), authority, v_ref, residual.
    '''
    tr = trim_with_wakes(vehicle, rules, V, gamma, 0.0, start, wakes, on)
    out = dict(V=float(V), ok=tr['ok'], reason=tr['reason'], trim=tr)
    if not tr['ok']:
        return out
    lin = linearise_forward(vehicle, tr)
    v_ref = induced_reference(vehicle, tr)

    def named(A):
        found = forward_modes(A, V, v_ref, tr['alpha'], {'hover': 1.0, 'wing': 0.0}.get(names, tr['share']))
        for m in found:
            m['rating'] = rate_forward(m, settings['fq_class'], settings['fq_category'])
            m['long'] = is_longitudinal(m['name'])
        return found
    auth = forward_authority(vehicle, tr, lin)
    gains = {k: float(settings[k] or 0.0) for k in GAINS} if settings['controller'] == 'typed' else (
        hover_gains if hover_gains is not None and settings['gains'] == 'hover' else
        forward_gains(lin, settings['wn'], settings['zeta'], settings['tau_yaw']))
    held = None
    if settings['controller'] != 'off':
        held = stabilise(lin, dict(B=lin['B'][:, :4], available=lin['commands']), dict(settings, controller='typed', **gains),
                         auth)
        held['controller'] = settings['controller']
    if held:
        held['modes'] = named(held['A'])
    out['gains'] = gains
    out.update(A=lin['A'], B=lin['B'], parts=lin['parts'], derivatives=forward_derivatives(lin), modes=named(lin['A']),
               held=held, authority=auth, v_ref=v_ref, residual=lin['residual'], J_inv=lin['J_inv'])
    return out


def forward_sweep(vehicle, rules, speeds, settings, wakes=None):
    '''[forward_point at every speed], and the gains of the first one that can be trimmed'''
    points, start, gains = [], None, None
    for V in speeds:
        p = forward_point(vehicle, rules, V, settings, start=start, wakes=wakes, hover_gains=gains)
        if p['ok']:
            start = p['trim']
            if gains is None:
                gains = {k: p['gains'][k] for k in GAINS}
        points.append(p)
    return points, gains


def tracks(points, key='modes'):
    '''{mode name: complex array} over the points; key 'held': with the stabiliser'''
    out = {}
    for k, p in enumerate(points):
        if not p['ok'] or (key == 'held' and not p['held']):
            continue
        for m in (p['modes'] if key == 'modes' else p['held']['modes']):
            out.setdefault(m['name'], np.full(len(points), complex(np.nan, np.nan)))[k] = m['lam']
    return out


def _span(low, high, start, end, n, what):
    a, b = (low if start is None else float(start)), (high if end is None else float(end))
    if not b > a:
        raise ValueError('Forward flight: the %s sweep must end above where it starts' % what)
    return np.linspace(a, b, max(int(n), 3))


def forward_sweeps(vehicle, rules, V, settings, h, air_at, cases=(), chord=None, wakes=None, hover_gains=None):
    '''
    The sweeps at the speed V. h: the altitude of the analysis [m]; air_at(h) -> (rho, a, mu);
    cases: [dict(name, mass, cg, inertia)]; chord: the main wing's MAC, or None.

    Returns {'V': V, 'cg', 'altitude', 'gamma', 'alpha' (only with a held angle of attack):
    dict(x, points, tracks, held (tracks)), 'cases': dict(names, x, points, tracks)}. Blank
    settings: the CG 30 % of the MAC (or a quarter of the rotors' spread) each way, widened to
    the loading cases; the altitude 0 to 3000 m or 1000 m above the flight's; the path angle -10 to
    +15 deg; the angle of attack from -2 deg to the largest one of the rules.
    '''
    out = {'V': float(V)}
    base = forward_point(vehicle, rules, V, settings, wakes=wakes, hover_gains=hover_gains)
    names = base['modes'][0]['names'] if base['ok'] else None

    def run(x, make):
        points, start = [None] * len(x), base['trim'] if base['ok'] else None
        # outwards from the design's own value, each point starting from its neighbour
        here = int(np.argmin(np.abs(np.asarray(x) - make.here)))
        for order in (range(here, len(x)), range(here - 1, -1, -1)):
            near = start
            for i in order:
                veh, r, gamma = make(x[i])
                points[i] = forward_point(veh, r, V, settings, gamma, near, wakes, hover_gains, names=names)
                near = points[i]['trim'] if points[i]['ok'] else near
        return dict(x=np.asarray(x, dtype=float), points=points, tracks=tracks(points), held=tracks(points, 'held'))

    cg = vehicle.rotors.cg
    reach = 0.3 * chord if chord else 0.25 * max(float(np.ptp([r['hub'][0] for r in vehicle.rotors.rotors])), 0.05)
    xs = [c['cg'][0] for c in cases]

    def at_cg(x):
        return vehicle.changed(cg=np.array([x, cg[1], cg[2]])), rules, 0.0
    at_cg.here = cg[0]
    out['cg'] = run(_span(min([cg[0] - reach] + xs), max([cg[0] + reach] + xs), settings['cg_from'], settings['cg_to'],
                          settings['cg_n'], 'CG'), at_cg)

    def at_height(H):
        return vehicle.changed(air=air_at(H)), rules, 0.0
    at_height.here = h
    out['altitude'] = run(_span(0.0, max(3000.0, h + 1000.0), None, settings['h_to'], settings['h_n'], 'altitude'), at_height)

    def at_gamma(g):
        return vehicle, rules, np.radians(g)
    at_gamma.here = 0.0
    out['gamma'] = run(_span(-10.0, 15.0, settings['gamma_from'], settings['gamma_to'], settings['gamma_n'], 'flight path'),
                       at_gamma)

    if vehicle.airframe.winged and vehicle.props and rules.attitude == 'hold':
        def at_alpha(a):
            return vehicle, rules.with_(alpha=np.radians(a)), 0.0
        at_alpha.here = np.degrees(rules.alpha)
        out['alpha'] = run(_span(-2.0, max(np.degrees(rules.alpha_max), np.degrees(rules.alpha) + 1.0), None, None,
                                 settings['alpha_n'], 'angle of attack'), at_alpha)
    points = [forward_point(vehicle.changed(mass=c['mass'], cg=c['cg'], inertia=c['inertia']), rules, V, settings,
                            start=base['trim'] if base['ok'] else None, wakes=wakes, hover_gains=hover_gains, names=names) for c in cases]
    out['cases'] = dict(names=[c['name'] for c in cases], x=np.array(xs), points=points, tracks=tracks(points))
    return out


def forward_responses(point, mass):
    '''
    {'long': {title: dict(t, y (n, 4), closed (n, 4) or None)}, 'lat': ...} in FORWARD_OUTPUTS:
    a gust or a tilt to start from, and commands of a tenth of the authority (a hundredth of the
    weight for lift and thrust).
    '''
    tr, A, B, held, auth = point['trim'], point['A'], point['B'], point['held'], point['authority']
    u0, w0, th = tr['v'][0], tr['v'][2], tr['theta']
    V = max(tr['V'], 1e-9)
    modes = point['modes']
    grow = [m['sigma'] for m in modes if m['sigma'] > 0]
    slow = max([m['period'] if m['pair'] else 1.0 / max(abs(m['sigma']), 1e-6) for m in modes])
    t_end = float(np.clip(1.5 * slow, 5.0, 40.0))
    if grow:
        t_end = min(t_end, max(3.0 / max(grow), 2.0))
    C = {'long': np.zeros((4, 8)), 'lat': np.zeros((4, 8))}
    C['long'][0, [0, 2]] = (u0 / V, w0 / V) if tr['V'] > 0.1 else (1.0, 0.0)
    C['long'][1, [0, 2, 7]] = np.sin(th), -np.cos(th), u0 * np.cos(th) + w0 * np.sin(th)
    C['long'][2, 4] = C['long'][3, 7] = C['lat'][1, 3] = C['lat'][2, 5] = C['lat'][3, 6] = 1.0 / DEG
    C['lat'][0, 1] = 1.0

    def part(axis):
        m = auth[axis]['max']
        return 0.1 * m if np.isfinite(m) else 0.0
    lift = 0.01 * mass * G
    cases = {'long': [('gust: forward speed +1 m/s', 'initial', 0, 1.0), ('gust: 1 m/s up through the aircraft', 'initial', 2, 1.0),
                      ('initial pitch +2°', 'initial', 7, 2.0 * DEG),
                      ('lift step +1 %% of the weight (%.2f N)' % lift, 'step', 0, lift if tr['on'] else 0.0),
                      ('propeller thrust step +1 %% of the weight (%.2f N)' % lift, 'step', 4, lift if tr['T_prop_max'] > 0 else 0.0),
                      ('pitch pulse, 0.2 s, 10 %% of its authority (%.3g N m)' % part('pitch'), 'pulse', 2, part('pitch'))],
             'lat': [('gust: 1 m/s from the side', 'initial', 1, 1.0), ('initial bank +2°', 'initial', 6, 2.0 * DEG),
                     ('yaw step, 10 %% of its authority (%.3g N m)' % part('yaw'), 'step', 3, part('yaw')),
                     ('roll pulse, 0.2 s, 10 %% of its authority (%.3g N m)' % part('roll'), 'pulse', 1, part('roll'))]}
    out = {}
    for fam, rows in cases.items():
        out[fam] = {}
        for title, kind, index, amount in rows:
            if amount == 0.0:
                continue

            def run(M):
                r = response(M, B, kind, index, amount, t_end, n=300, duration=0.2)
                return r['t'], r['x'] @ C[fam].T
            t, y = run(A)
            out[fam][title] = dict(t=t, y=y, closed=None if held is None else run(held['A'])[1])
    return out

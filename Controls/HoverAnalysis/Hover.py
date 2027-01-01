'''
The hover analysis of a design (Stage 3 of Docs/Stability_Plan.md), and how
its modes move.

hover_analysis(rotors, groups, mass, cg, inertia, air, settings)
    trim (HoverTrim), A and B with the breakdown (HoverDynamics), the modes
    with their approximations and ADS-33 levels (HoverModes, HoverQualities),
    the commands, their authority and the stabiliser (Stabiliser), and the
    standard responses with and without it
hover_sweeps(..., analysis, air_at, cases)
    the modes against the CG along x (with the loading cases), the CG height,
    the altitude and the climb speed. The gains of the stabiliser stay those of
    the design; the moments of inertia too, but every loading case has its own.
    A point that cannot be trimmed is left blank (nan), with the reason.

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Axes import G
from DynamicAnalysis.Responses import response
from DynamicAnalysis.Timescales import mode_times
from HoverAnalysis.HoverTrim import hover_trim, limits_along
from HoverAnalysis.HoverDynamics import STATES, linearise, named_derivatives
from HoverAnalysis.HoverModes import hover_modes, approximations
from HoverAnalysis.HoverQualities import rate_hover, climb_rating
from HoverAnalysis.Stabiliser import AXES, mixer, authority, stabilise

DEG = np.pi / 180.0
SWEEP_DERIVATIVES = ('Xu', 'Yv', 'Zw', 'Mu', 'Lv', 'Mq', 'Lp', 'Nr')
SWEEPS = {'cg': 'CG x [m]', 'z': 'CG z [m]', 'altitude': 'Altitude [m]', 'climb': 'Climb speed [m/s]'}
# what the responses show: (label, state index, factor)
HOVER_OUTPUTS = {'long': (('Δu [m/s]', 0, 1.0), ('climb rate [m/s]', 2, -1.0), ('Δq [deg/s]', 4, 1.0 / DEG),
                          ('Δθ [deg]', 7, 1.0 / DEG)),
                 'lat': (('Δv [m/s]', 1, 1.0), ('Δp [deg/s]', 3, 1.0 / DEG), ('Δr [deg/s]', 5, 1.0 / DEG),
                         ('Δφ [deg]', 6, 1.0 / DEG))}


def _point(rotors, groups, mass, cg, inertia, air, climb=0.0, exact=True):
    '''trim and linear model at one condition: (trim, lin or None)'''
    trim = hover_trim(rotors, groups, mass, cg, air, climb, exact)
    return trim, linearise(trim, inertia) if trim['ok'] else None


def _v_ref(trim):
    '''the mean hover induced velocity of the rotors [m/s]'''
    return float(np.mean([r['c']['v_h'] for r in trim['rotors']]))


def hover_responses(A, B, A_closed, auth, mass, modes):
    '''
    {'long': {title: dict(t, y (n, 4), closed (n, 4) or None)}, 'lat': ...} in
    HOVER_OUTPUTS units: a push, a tilt and commands of a tenth of the authority
    (a hundredth of the weight for the lift).
    '''
    grow = [m['sigma'] for m in modes if m['sigma'] > 0]
    slow = max([m['period'] if m['pair'] else 1.0 / max(abs(m['sigma']), 1e-6) for m in modes])
    t_end = float(np.clip(2.0 * slow, 5.0, 40.0))
    if grow:
        t_end = min(t_end, max(3.0 / max(grow), 2.0))        # (a growth of about twentyfold at most)

    def part(axis):
        m = auth[axis]['max']
        return 0.1 * m if np.isfinite(m) else 0.0
    push, tilt = 1.0, 2.0 * DEG
    lift = 0.01 * mass * G
    cases = {'long': [('initial forward speed 1 m/s', 'initial', STATES.index('u'), push),
                      ('initial pitch +2°', 'initial', STATES.index('theta'), tilt),
                      ('lift step +1 %% of the weight (%.2f N)' % lift, 'step', AXES.index('lift'), lift),
                      ('pitch pulse, 0.2 s, 10 %% of its authority (%.3g N m)' % part('pitch'), 'pulse',
                       AXES.index('pitch'), part('pitch'))],
             'lat': [('initial sideways speed 1 m/s', 'initial', STATES.index('v'), push),
                     ('initial bank +2°', 'initial', STATES.index('phi'), tilt),
                     ('yaw step, 10 %% of its authority (%.3g N m)' % part('yaw'), 'step', AXES.index('yaw'),
                      part('yaw')),
                     ('roll pulse, 0.2 s, 10 %% of its authority (%.3g N m)' % part('roll'), 'pulse',
                      AXES.index('roll'), part('roll'))]}
    out = {}
    for fam, rows in cases.items():
        out[fam] = {}
        for title, kind, index, amount in rows:
            if amount == 0.0:                     # (a command the rotors cannot give, or no known limit)
                continue
            show = HOVER_OUTPUTS[fam]

            def run(M):
                r = response(M, B, kind, index, amount, t_end, duration=0.2)
                return r['t'], np.stack([r['x'][:, i] * k for _, i, k in show], axis=-1)
            t, y = run(A)
            out[fam][title] = dict(t=t, y=y, closed=None if A_closed is None else run(A_closed)[1])
    return out


def hover_analysis(rotors, groups, mass, cg, inertia, air, settings):
    '''
    rotors, groups, cg, air: see HoverTrim.hover_trim;  mass [kg];
    inertia: dict(Ixx, Iyy, Izz, Ixz) [kg m^2];  settings: Main.HOVER

    Returns dict(ok, reason, trim) and when ok also A, B, parts, derivatives,
    modes (each with approx and rating), v_ref, mixer, authority, climb
    (climb_rating), TW, stabiliser (None, or stabilise's result with modes),
    responses, mode_times, scales (dict of times [s]).
    '''
    trim, lin = _point(rotors, groups, mass, cg, inertia, air)
    out = dict(ok=trim['ok'], reason=trim['reason'], trim=trim)
    if not trim['ok']:
        return out
    v_ref = _v_ref(trim)
    modes = hover_modes(lin['A'], v_ref)
    approx = approximations(lin['A'])
    for m in modes:
        m['approx'] = approx.get(m['name'])
        m['rating'] = rate_hover(m)
    mix = mixer(trim, lin)
    auth = authority(trim, mix, lin['J_inv'])
    held = stabilise(lin, mix, settings, auth)
    if held:
        held['modes'] = hover_modes(held['A'], v_ref)
        for m in held['modes']:
            m['approx'], m['rating'] = None, rate_hover(m)
    top = sum(r['T_max'] for r in trim['rotors'])
    TW = float(top / trim['W'])
    needed = float(np.sum(trim['T'])) / trim['W']            # above 1 with a download
    slowest = min(r['c']['W'] for r in trim['rotors'])
    out.update(A=lin['A'], B=lin['B'], parts=lin['parts'], J=lin['J'], residual=lin['residual'],
               derivatives=named_derivatives(lin), modes=modes, v_ref=v_ref, mixer=mix, authority=auth, TW=TW,
               thrust_ratio=needed, climb=climb_rating(lin['A'][2, 2], TW / needed - 1.0), stabiliser=held,
               responses=hover_responses(lin['A'], mix['B'], held['A'] if held else None, auth, mass,
                                         modes),
               mode_times=mode_times(modes),
               scales={'rev': 2.0 * np.pi / slowest, 'v_h / g': v_ref / G},
               fastest=max(abs(m['lam']) for m in modes) / slowest)
    return out


# ------------------------------------------------------------------------------
# Sweeps
# ------------------------------------------------------------------------------
def _run(points, analysis, names):
    '''
    points: [(trim, lin)] -> dict(tracks {mode: complex array}, closed (the same
    with the stabiliser, or None), T (points, n), T_max, ok, reason, and every
    derivative of names)
    '''
    n = len(points)
    n_rot = len(analysis['trim']['rotors'])
    held = analysis['stabiliser']
    out = dict(tracks={}, closed={} if held else None, T=np.full((n, n_rot), np.nan), T_max=np.full((n, n_rot), np.nan),
               ok=np.zeros(n, dtype=bool), reason=[t['reason'] for t, _ in points],
               **{k: np.full(n, np.nan) for k in names})
    for k, (trim, lin) in enumerate(points):
        if lin is None:
            continue
        out['ok'][k] = True
        out['T'][k] = trim['T']
        out['T_max'][k] = [r['T_max'] for r in trim['rotors']]
        d = named_derivatives(lin)
        for name in names:
            out[name][k] = d[name]['total']
        v_ref = _v_ref(trim)
        found = [(out['tracks'], lin['A'])]
        if held:
            found.append((out['closed'], lin['A'] - mixer(trim, lin)['B'] @ held['K']))
        for tracks, A in found:
            for m in hover_modes(A, v_ref):
                tracks.setdefault(m['name'], np.full(n, np.nan + 0j))[k] = m['lam']
    return out


def _span(low, high, start, end, n, what):
    '''n values from low to high, each replaced by the typed start and end'''
    a, b = (low if start is None else float(start)), (high if end is None else float(end))
    if not b > a:
        raise ValueError('Hover: the %s sweep must end above where it starts' % what)
    return np.linspace(a, b, max(int(n), 3))


def hover_sweeps(rotors, groups, mass, cg, inertia, air, settings, analysis, h, air_at, cases=()):
    '''
    analysis: the hover_analysis result of the design (ok);  h: its altitude [m]
    air_at(h) -> (rho, a_sound, mu_air);  cases: [dict(name, mass, cg, inertia)]

    Returns {'cg', 'z', 'altitude', 'climb': dict(x (the swept values), ... see
    _run), 'cases': dict(names, x, z, ... see _run)}. Blank settings: the CG
    along x as far as every rotor stays between 2 % and 98 % of its way to zero or its
    largest thrust, widened to the loading cases; the CG height over the CG and
    the rotor plane with room on both sides; the altitude from 0 to 3000 m or
    1000 m above the flight altitude; the climb from 0 to 5 m/s.
    '''
    cg = np.asarray(cg, dtype=float)
    trim = analysis['trim']
    out = {}

    def moved(axis, value):
        c = cg.copy()
        c[axis] = value
        return c

    def run(points):
        return _run(points, analysis, SWEEP_DERIVATIVES)

    # the CG along x
    step = 0.01 * max(np.ptp([r['hub'][0] for r in trim['rotors']]), 0.05)
    near = hover_trim(rotors, groups, mass, moved(0, cg[0] + step), air, exact=False, slopes=False)
    if near['ok']:
        T_max = [r['T_max'] for r in trim['rotors']]
        down, up = limits_along(trim['T'], trim['T'] + (near['T'] - trim['T']) / step, T_max)
        down, up = (v if np.isfinite(v) else 50.0 * step for v in (down, up))
    else:
        down = up = 5.0 * step
    xs = [c['cg'][0] for c in cases]
    x = _span(min([cg[0] - down] + xs), max([cg[0] + up] + xs), settings['cg_from'], settings['cg_to'],
              settings['cg_n'], 'CG')
    out['cg'] = dict(x=x, **run([_point(rotors, groups, mass, moved(0, v), inertia, air, exact=False) for v in x]))

    # the CG height
    z_rotor = float(np.mean([r['hub'][2] for r in trim['rotors']]))
    R = max(groups[r['group']].R for r in trim['rotors'])
    room = max(abs(z_rotor - cg[2]), 0.5 * R)
    z = _span(min(cg[2], z_rotor) - room, max(cg[2], z_rotor) + room, settings['z_from'], settings['z_to'],
              settings['z_n'], 'CG height')
    out['z'] = dict(x=z, z_rotor=z_rotor,
                    **run([_point(rotors, groups, mass, moved(2, v), inertia, air, exact=False) for v in z]))

    # the altitude and the climb speed
    H = _span(0.0, max(3000.0, h + 1000.0), None, settings['h_to'], settings['h_n'], 'altitude')
    out['altitude'] = dict(x=H, **run([_point(rotors, groups, mass, cg, inertia, air_at(v), exact=False) for v in H]))
    Vc = _span(0.0, 5.0, None, settings['climb_to'], settings['climb_n'], 'climb')
    out['climb'] = dict(x=Vc, **run([_point(rotors, groups, mass, cg, inertia, air, climb=v) for v in Vc]))

    # the loading cases
    points = [_point(rotors, groups, c['mass'], c['cg'], c['inertia'], air, exact=False) for c in cases]
    out['cases'] = dict(names=[c['name'] for c in cases], x=np.array([c['cg'][0] for c in cases]),
                        z=np.array([c['cg'][2] for c in cases]), mass=np.array([c['mass'] for c in cases]), **run(points))
    return out

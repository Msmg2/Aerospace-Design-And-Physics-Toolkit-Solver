'''
The dynamics of the stability model at a trim (Stage 2 of
Docs/Stability_Plan.md): the state matrices, the modes with their names,
numbers, approximations and MIL-F-8785C levels, the AE341 timescales and
the standard time responses; and the modes along the CG and speed sweeps
(the pole migration).

state_models(model, static, mass, inertia)
    The dimensional derivatives and the longitudinal and lateral A and B at
    the trim of a StaticAnalysis.static_analysis result. inertia: the body-axis
    moments of inertia dict(Ixx, Iyy, Izz, Ixz) (Design/Inertia.py), turned
    into the stability axes of the trim. The thrust control derivatives come
    from the model (the propellers' force and moment per newton of thrust).
dynamic_analysis(model, static, mass, inertia, fq_class, fq_category, H)
    -> dict(state, long, lat, approximations, timescales, mode_times,
            responses, ...): see the code
mode_tracks(model, points, masses, inertias)
    -> dict(long, lat): {mode name: complex array of its root (the upper
       half-plane member of a pair) at every point, nan where the mode is not
       found -- a name can come and go, e.g. when the short period splits into
       real roots as the CG moves aft of the neutral point}

The shapes of the modes are drawn in angle states: Δu/u0, Δα and Δθ
(longitudinal; Δq = λ Δθ), Δβ, Δφ and Δψ = Δr / λ (lateral; Δp = λ Δφ).

Overview in AircraftStability.py.
'''
import numpy as np

from StabilityModel.Axes import G, to_nelson, stability_rotation
from StaticAnalysis.Loads import STATE0, loads
from DynamicAnalysis.StateSpace import (LONG_STATES, LONG_CONTROLS, LAT_STATES, LAT_CONTROLS, stability_inertia,
                                        dimensional, longitudinal_matrices, lateral_matrices)
from DynamicAnalysis.Modes import modes as find_modes, name_longitudinal, name_lateral
from DynamicAnalysis.Approximations import approximations
from DynamicAnalysis.FlyingQualities import rate
from DynamicAnalysis.Responses import response
from DynamicAnalysis.Timescales import timescales, mode_times

DEG = np.pi / 180.0
LONG_OUTPUTS = ('Δu [m/s]', 'Δα [deg]', 'Δq [deg/s]', 'Δθ [deg]')
LAT_OUTPUTS = ('Δβ [deg]', 'Δp [deg/s]', 'Δr [deg/s]', 'Δφ [deg]')


def thrust_derivatives(model, cg, tr):
    '''force X, Z [N] and pitching moment M [N m] per newton of thrust, stability axes of the trim tr'''
    base = dict(STATE0, V=tr['V'], alpha=tr['alpha'], de=tr['de'], T=tr['T'], alpha_ref=tr['alpha'], V_ref=tr['V'])
    h = max(1e-3 * abs(tr['T']), 1e-3)
    F1, M1 = loads(model, cg, dict(base, T=tr['T'] + h))
    F2, M2 = loads(model, cg, dict(base, T=tr['T'] - h))
    Sa = stability_rotation(tr['alpha'])
    dF = Sa @ to_nelson((F1 - F2) / (2.0 * h))
    dM = Sa @ to_nelson((M1 - M2) / (2.0 * h))
    return dict(X=float(dF[0]), Z=float(dF[2]), M=float(dM[1]))


def state_models(model, static, mass, inertia):
    '''See the module notes. Returns dict(d, I (stability axes), u0, Q, long=dict(A, B), lat=dict(A, B)).'''
    ref, tr = model['ref'], static['trim']
    u0 = float(static['V'])
    Q = 0.5 * ref['rho'] * u0 ** 2
    I = stability_inertia(inertia['Ixx'], inertia['Iyy'], inertia['Izz'], inertia['Ixz'], tr['alpha'])
    der = {k: v['total'] for k, v in static['derivatives'].items()}
    d = dimensional(der, Q, ref['S'], ref['c'], ref['b'], mass, u0, I,
                    thrust_derivatives(model, static['cg'], tr))
    A_lon, B_lon = longitudinal_matrices(d, u0, G)
    A_lat, B_lat = lateral_matrices(d, u0, G, I)
    return dict(d=d, I=I, u0=u0, Q=Q, long=dict(A=A_lon, B=B_lon), lat=dict(A=A_lat, B=B_lat))


def _long_display(u0):
    return lambda v, lam: {'Δu/u0': v[0] / u0, 'Δα': v[1] / u0, 'Δθ': v[3]}


def _lat_display(v, lam):
    return {'Δβ': v[0], 'Δφ': v[3], 'Δψ': v[2] / lam if abs(lam) > 1e-12 else v[2]}


def named_modes(sm):
    '''(longitudinal modes, lateral modes, their decompositions) of state_models sm, named'''
    lon, dec_lon = find_modes(sm['long']['A'], _long_display(sm['u0']))
    name_longitudinal(lon, 'Δα', 'Δu/u0')
    lat, dec_lat = find_modes(sm['lat']['A'], _lat_display)
    name_lateral(lat, 'Δβ')
    return lon, lat, dec_lon, dec_lat


def _duration(modes, low, high, cycles):
    '''a response length [s]: some periods or time constants of the slowest mode, held within low and high,
    and short enough that a divergence grows about twentyfold at most'''
    slow = max([m['period'] if m['pair'] else 1.0 / max(abs(m['sigma']), 1e-6) for m in modes] + [low / cycles])
    t = float(np.clip(cycles * slow, low, high))
    grow = [m['sigma'] for m in modes if m['sigma'] > 0]
    if grow:
        t = min(t, max(3.0 / max(grow), 2.0))
    return t


def standard_responses(sm, lon, lat, tr):
    '''
    {'long': {title: dict(t, y (n, 4) in LONG_OUTPUTS units)}, 'lat': {...}} for the standard inputs:
    elevator step and pulse, an initial angle of attack and speed, a thrust step; aileron and rudder pulses,
    a rudder step, an initial sideslip and bank angle.
    '''
    u0 = sm['u0']
    t_lon = _duration(lon, 20.0, 120.0, 2.0)
    t_lat = _duration(lat, 10.0, 60.0, 5.0)
    k_lon = np.array([1.0, 1.0 / (u0 * DEG), 1.0 / DEG, 1.0 / DEG])     # u, alpha = w / u0, q, theta
    k_lat = np.array([1.0 / DEG] * 4)
    T = max(abs(tr['T']), 1.0)
    long_cases = [('elevator step -1° (trailing edge up)', 'step', LONG_CONTROLS.index('de'), -1.0 * DEG, 1.0),
                  ('elevator pulse -2° for 1 s', 'pulse', LONG_CONTROLS.index('de'), -2.0 * DEG, 1.0),
                  ('initial angle of attack +2°', 'initial', LONG_STATES.index('w'), 2.0 * DEG * u0, 0.0),
                  ('initial speed +5 %', 'initial', LONG_STATES.index('u'), 0.05 * u0, 0.0),
                  ('thrust step +10 %% (%.1f N)' % (0.1 * T), 'step', LONG_CONTROLS.index('T'), 0.1 * T, 0.0)]
    lat_cases = [('aileron pulse +2° for 1 s (right wing down)', 'pulse', LAT_CONTROLS.index('da'), 2.0 * DEG, 1.0),
                 ('rudder pulse +2° for 1 s (nose left)', 'pulse', LAT_CONTROLS.index('dr'), 2.0 * DEG, 1.0),
                 ('rudder step +1°', 'step', LAT_CONTROLS.index('dr'), 1.0 * DEG, 0.0),
                 ('initial sideslip +2°', 'initial', LAT_STATES.index('beta'), 2.0 * DEG, 0.0),
                 ('initial bank +5°', 'initial', LAT_STATES.index('phi'), 5.0 * DEG, 0.0)]
    out = {'long': {}, 'lat': {}}
    for key, cases, t_end, k in (('long', long_cases, t_lon, k_lon), ('lat', lat_cases, t_lat, k_lat)):
        A, B = sm[key]['A'], sm[key]['B']
        for title, kind, index, amp, dur in cases:
            r = response(A, B, kind, index, amp, t_end, duration=dur)
            out[key][title] = dict(t=r['t'], y=r['x'] * k)
    return out


def dynamic_analysis(model, static, mass, inertia, fq_class='I', fq_category='B', H=None, responses=True):
    '''
    The dynamics at the trim of static (StaticAnalysis.static_analysis).
    mass [kg]; inertia: body-axis dict(Ixx, Iyy, Izz, Ixz) [kg m^2];
    fq_class, fq_category: FlyingQualities.CLASSES and CATEGORIES keys;
    H: the altitude of T3 [m].

    Returns dict(state = state_models, long / lat = dict(A, B, states,
    controls, modes, decomposition), approximations, timescales, mode_times,
    responses, fq_class, fq_category); every mode carries its name, numbers,
    shape, approx (Nelson's approximate roots, or None) and rating.
    '''
    sm = state_models(model, static, mass, inertia)
    lon, lat, dec_lon, dec_lat = named_modes(sm)
    tr, ref = static['trim'], model['ref']
    approx = approximations(sm['d'], sm['lat']['A'], sm['u0'], G,
                            tr['CL'] / tr['CD'] if tr['CD'] > 0 else np.inf)
    for m in lon + lat:
        a = approx.get(m['name'])
        m['approx'] = a['roots'] if a else None
        m['rating'] = rate(m, fq_class, fq_category)
    out = dict(state=sm, fq_class=fq_class, fq_category=fq_category, approximations=approx,
               long=dict(A=sm['long']['A'], B=sm['long']['B'], states=LONG_STATES, controls=LONG_CONTROLS,
                         modes=lon, decomposition=dec_lon),
               lat=dict(A=sm['lat']['A'], B=sm['lat']['B'], states=LAT_STATES, controls=LAT_CONTROLS, modes=lat,
                        decomposition=dec_lat),
               timescales=timescales(sm['I']['Iy'], sm['Q'], ref['S'], ref['c'], sm['u0'], H, G),
               mode_times=mode_times(lon + lat))
    if responses:
        out['responses'] = standard_responses(sm, lon, lat, tr)
    return out


def mode_tracks(model, points, masses, inertias):
    '''
    The modes at every point (static_analysis results, with every derivative)
    with its mass and inertia: dict(long, lat) of {mode name: complex array,
    nan where absent}.
    '''
    tracks = dict(long={}, lat={})
    for k, (st, m, I) in enumerate(zip(points, masses, inertias)):
        lon, lat, _, _ = named_modes(state_models(model, st, m, I))
        for key, found in (('long', lon), ('lat', lat)):
            for md in found:
                tracks[key].setdefault(md['name'], np.full(len(points), np.nan + 0j))[k] = md['lam']
    return tracks


def roots_at(track, k):
    '''the roots of one family's track dict at point k, fastest first, as [(name, root)]'''
    found = [(n, a[k]) for n, a in track.items() if not np.isnan(a[k].real)]
    return sorted(found, key=lambda nr: -abs(nr[1]))

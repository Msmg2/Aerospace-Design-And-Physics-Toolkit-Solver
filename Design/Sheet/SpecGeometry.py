'''
The shapes of a design worked out from the spec part (Docs/Parameter_Sheet_Plan.md, Stage 2): fuselage, wing,
tail, booms and the places of the lift rotors and the propeller. Called by Estimate.estimate in this order.

fuselage(e)         length (spec), diameter length / 6.4, nose 0.19 and tail cone 0.5 of the length
wing(e)             area from the first of wing_area, mean_chord, aspect_ratio given (else aspect ratio 7.5),
                    taper 0.65, a trapezoid of one section; root leading edge at 0.34 of the fuselage length, on
                    top of the fuselage, 2 deg incidence and dihedral
mac(c_root, taper, half_span, sweep)   (mean chord, its distance from the root, the x of its leading edge)
tails(e)            the tail of the spec: areas from V_H = S_h l_h / (S c) = 0.45 and V_V = S_v l_v / (S b) =
                    0.035, the arms from the wing's to the tail's quarter-chord point, the tail at the end of the
                    fuselage (found by iteration); a V-tail has the sum of the two areas and the dihedral
                    atan(sqrt(S_v / S_h))
lift_layout(e, x_c) booms and lift rotors (quadplane) centred on x_c (a first guess when None), and the
                    propeller at the tail (pusher) or the nose (tractor)
'''
import math

from Sheet import Typical as TY

R2 = 4      # digits of a length in m written by the estimates (0.1 mm)


def r4(x):
    return round(float(x), R2)


def fuselage(e):
    s = e.spec
    if 'length' in s:
        L = e.put('fuselage', 'L', s['length'], 'spec: length', 'spec')
    else:
        L = e.put('fuselage', 'L', r4(0.5 * s['span']), 'half the span (no length in the spec)')
    D = e.put('fuselage', 'D', r4(L / TY.FINENESS), 'length / %.1f' % TY.FINENESS)
    e.put('fuselage', 'Ln', r4(TY.NOSE * L), 'nose %.2f of the length' % TY.NOSE)
    e.put('fuselage', 'Lt', r4(TY.TAIL_CONE * L), 'tail cone %.2f of the length' % TY.TAIL_CONE)
    e.put('fuselage', 'lmb_t', TY.TAIL_END, 'tail end %.1f of the diameter' % TY.TAIL_END)
    e.put('fuselage', 'nose', 'parabolic', '')
    for k in ('x', 'y', 'z', 'rx', 'ry', 'rz'):
        e.put('fuselage', k, 0.0, '')
    # (the estimate weighs by areal densities: no material is needed, and none of the template's is named)
    for part, keys in (('fuselage', ('mat_sk', 'mat_fr', 'mat_l')), ('structure', ('mat_sk', 'mat_rib', 'mat_s', 'mat_beam')),
                       ('frame', ('mat_arm', 'mat_plate', 'mat_standoff'))):
        for k in keys:
            e.put(part, k, None, '')
    return L, D


def mac(c_root, taper, half_span, sweep):
    '''(mean aerodynamic chord, its spanwise place, the x of its leading edge from the root leading edge)'''
    c = 2.0 / 3.0 * c_root * (1 + taper + taper ** 2) / (1 + taper)
    y = half_span / 3.0 * (1 + 2 * taper) / (1 + taper)
    return c, y, y * math.tan(math.radians(sweep))


def wing(e):
    s, W = e.spec, 'surface: wing'
    b = s['span']
    if 'wing_area' in s:
        S, why = s['wing_area'], 'spec: wing_area'
    elif 'mean_chord' in s:
        S, why = b * s['mean_chord'], 'span x mean_chord'
    elif 'aspect_ratio' in s:
        S, why = b * b / s['aspect_ratio'], 'span^2 / aspect_ratio'
    else:
        S, why = b * b / TY.ASPECT_RATIO, 'span^2 / %.1f (typical aspect ratio, no wing size in the spec)' % TY.ASPECT_RATIO
    lam = s.get('taper', TY.TAPER)
    lam_why = 'spec: taper' if 'taper' in s else 'typical taper %.2f' % TY.TAPER
    c_r = 2.0 * S / (b * (1 + lam))
    L = e.get('fuselage', 'L')
    D = e.get('fuselage', 'D')
    e.put(W, 'role', 'wing', '', role='wing')
    e.put(W, 'symmetric', True, '')
    e.put(W, 'span', r4(b / 2), 'half of spec: span', 'spec')
    e.put(W, 'c_root', r4(c_r), 'area %.4g m2 (%s), taper %.3g (%s)' % (S, why, lam, lam_why))
    e.put(W, 'c_tip', r4(lam * c_r), 'taper x root chord')
    e.put(W, 'sweep', 0.0, '')
    e.put(W, 'dihedral', TY.DIHEDRAL, 'typical %.0f deg' % TY.DIHEDRAL)
    e.put(W, 'twist', 0.0, '')
    e.put(W, 'N', TY.WING_RIBS, '')
    e.put(W, 'x', r4(TY.WING_X * L), 'root leading edge at %.2f of the fuselage length' % TY.WING_X)
    e.put(W, 'y', 0.0, '')
    e.put(W, 'z', r4(0.85 * D / 2), 'a high wing, on top of the fuselage')
    e.put(W, 'ry', TY.INCIDENCE, 'typical incidence %.0f deg' % TY.INCIDENCE)
    foil = s.get('wing_airfoil', TY.WING_AIRFOIL)
    e.put(W, 'airfoil_name', foil, 'spec: wing_airfoil' if 'wing_airfoil' in s else 'typical: %s' % TY.WING_AIRFOIL,
          'spec' if 'wing_airfoil' in s else 'estimated')
    return S


def _wing_numbers(e):
    W = 'surface: wing'
    half, c_r, c_t = e.get(W, 'span'), e.get(W, 'c_root'), e.get(W, 'c_tip')
    lam = c_t / c_r
    S = half * (c_r + c_t)
    c, _, dx = mac(c_r, lam, half, e.get(W, 'sweep'))
    x_ac = e.get(W, 'x') + dx + 0.25 * c
    return S, 2 * half, c, x_ac


def _panel(area, shape):
    '''(one side span, root chord, tip chord) of a panel pair of the area (both sides) and shape (AR, taper, sweep)'''
    ar, lam, _ = shape
    b = math.sqrt(ar * area)
    c_r = 2.0 * area / (b * (1 + lam))
    return b / 2, c_r, lam * c_r


def _fin(area, shape):
    '''(height, root chord, tip chord) of a single fin of the area'''
    ar, lam, _ = shape
    h = math.sqrt(ar * area)
    c_r = 2.0 * area / (h * (1 + lam))
    return h, c_r, lam * c_r


def _arm(x_ac_w, L, c_r, lam, half, sweep):
    '''the tail's root leading edge (its trailing edge 5 % of its root chord ahead of the fuselage end) and arm'''
    x_le = L - 1.05 * c_r
    c, _, dx = mac(c_r, lam, half, sweep)
    return x_le, x_le + dx + 0.25 * c - x_ac_w


def _overlap(e, x_le, what):
    '''a note when the tail's root reaches forward over the wing's root trailing edge'''
    x_te = e.get('surface: wing', 'x') + e.get('surface: wing', 'c_root')
    if x_le < x_te:
        e.note('the %s sized by its tail volume reaches forward to x %.3g m, over the wing (its root trailing edge is '
               'at x %.3g m): the tail arm of the fuselage is short for these tail volumes; type the tail you have, '
               'or a longer fuselage' % (what, x_le, x_te))


def tails(e):
    '''see the module notes'''
    kind = e.spec.get('tail', 'conventional')
    if kind == 'none':
        return
    _tails(e, kind)
    for name, comp in e.ac['surfaces'].items():
        if comp.get('role') in ('htail', 'vtail') and ('surface: %s' % name, 'x') not in e.typed:
            _overlap(e, comp['x'], name)


def _tails(e, kind):
    S, b, c, x_ac = _wing_numbers(e)
    L, D = e.get('fuselage', 'L'), e.get('fuselage', 'D')
    z_end = 0.5 * TY.TAIL_END * D
    why = 'tail volume V_H %.2f' % TY.V_H
    why_v = 'tail volume V_V %.3f' % TY.V_V
    if kind in ('v_tail', 'inverted_v'):
        shape = TY.TAIL_SHAPES['v']
        area_h, area_v = 0.2 * S, 0.1 * S
        for _ in range(30):
            half, c_r, c_t = _panel(area_h + area_v, shape)
            x_le, arm = _arm(x_ac, L, c_r, shape[1], half, shape[2])
            area_h, area_v = TY.V_H * S * c / arm, TY.V_V * S * b / arm
        gamma = math.degrees(math.atan(math.sqrt(area_v / area_h)))
        half, c_r, c_t = _panel(area_h + area_v, shape)
        part = 'surface: v-tail'
        sign = 1.0 if kind == 'v_tail' else -1.0
        rule = '%s and %s: area %.4g m2 (projected %.4g + %.4g), arm %.3g m' % (why, why_v, area_h + area_v, area_h, area_v, arm)
        e.put(part, 'role', 'htail', 'a V-tail is a horizontal tail with dihedral (its rudder part is not modelled)', role='htail')
        _surface(e, part, half, c_r, c_t, shape[2], x_le, sign * z_end, rule)
        e.put(part, 'dihedral', round(sign * gamma, 1), 'atan(sqrt(S_v / S_h)): the projected areas of both volumes')
        return
    shape_h, shape_v = TY.TAIL_SHAPES['htail'], TY.TAIL_SHAPES['vtail']
    area_h, area_v = 0.2 * S, 0.1 * S
    twin = kind == 'twin_fin'
    for _ in range(30):
        half, c_r, c_t = _panel(area_h, shape_h)
        x_le, arm = _arm(x_ac, L, c_r, shape_h[1], half, shape_h[2])
        area_h = TY.V_H * S * c / arm
        h, f_r, f_t = _fin(area_v / (2 if twin else 1), shape_v)
        x_f, arm_v = _arm(x_ac, L, f_r, shape_v[1], h, shape_v[2])
        area_v = TY.V_V * S * b / arm_v
    half, c_r, c_t = _panel(area_h, shape_h)
    h, f_r, f_t = _fin(area_v / (2 if twin else 1), shape_v)
    z_h = z_end + (h if kind == 't_tail' else 0.0)
    e.put('surface: h-tail', 'role', 'htail', '', role='htail')
    _surface(e, 'surface: h-tail', half, c_r, c_t, shape_h[2], x_le, z_h,
             '%s: area %.4g m2, arm %.3g m%s' % (why, area_h, arm, ' (on top of the fin)' if kind == 't_tail' else ''))
    e.put('surface: h-tail', 'dihedral', 0.0, '')
    part = 'surface: fin'
    e.put(part, 'role', 'vtail', '', role='vtail')
    _surface(e, part, h, f_r, f_t, shape_v[2], x_f, z_end,
             '%s: area %.4g m2%s, arm %.3g m' % (why_v, area_v, ' (two fins)' if twin else '', arm_v))
    e.put(part, 'rx', 90.0, '')
    e.put(part, 'dihedral', 0.0, '')
    if twin:
        e.put(part, 'y', r4(half), 'twin fins at the tips of the horizontal tail')
        e.put(part, 'symmetric', True, '')
    else:
        e.put(part, 'y', 0.0, '')


def _surface(e, part, half, c_r, c_t, sweep, x_le, z, rule):
    e.put(part, 'span', r4(half), rule)
    e.put(part, 'c_root', r4(c_r), rule)
    e.put(part, 'c_tip', r4(c_t), rule)
    e.put(part, 'sweep', sweep, '')
    e.put(part, 'twist', 0.0, '')
    e.put(part, 'N', 4, '')
    e.put(part, 'x', r4(x_le), 'at the end of the fuselage')
    e.put(part, 'y', 0.0, '')
    e.put(part, 'z', r4(z), 'on the tail of the fuselage')
    e.put(part, 'airfoil_name', TY.TAIL_AIRFOIL, 'typical symmetric tail section')
    e.put(part, 'symmetric', True, '')
    e.put(part, 'weight_model', 'areal', '')


def lift_layout(e, x_c):
    '''booms, lift rotors (quadplane) and the propeller; x_c: the CG to centre the lift rotors on (None: a guess)'''
    L, D = e.get('fuselage', 'L'), e.get('fuselage', 'D')
    S, b, c, x_ac = _wing_numbers(e)
    if x_c is None:
        x_c = x_ac + 0.05 * c                 # (a first guess; place_cg puts the CG where it belongs)
    pusher = e.spec.get('pusher', e.layout == 'quadplane')
    x_p = r4(L + 0.04) if pusher else r4(-0.04)
    e.put('rotor: prop', 'positions', [(x_p, 0.0, 0.0)],
          'behind the fuselage (pusher)' if pusher else 'ahead of the nose (tractor)', role='propulsion')
    e.put('rotor: prop', 'symmetric', True, '')
    if e.layout != 'quadplane':
        return
    R = e.get('rotor: lift', 'R')
    c_r = e.get('surface: wing', 'c_root')
    if 'boom_length' in e.spec:
        s, why = e.spec['boom_length'], 'spec: boom_length (rotors at the boom ends)'
    else:
        s, why = c_r + 2 * R + 0.04, 'root chord + propeller diameter + 4 cm'
    y_b = max(0.3 * b / 2, R + D / 2 + 0.04)
    z_w = e.get('surface: wing', 'z')
    n = int(e.spec.get('lift_count', 4))
    xs = [x_c - s / 2, x_c + s / 2] if n in (4, 8) else [x_c - s / 2, x_c, x_c + s / 2]
    ys = [y_b] if n in (4, 6) else [y_b, y_b + 2 * R + 0.04]
    pos = [(r4(x), r4(y), r4(z_w + 0.03)) for y in ys for x in xs]
    e.put('rotor: lift', 'positions', pos, 'centred on the CG x %.3f m, %s; booms at %.3g m: 0.3 of the half span, '
          'clear of the fuselage' % (x_c, why, y_b), role='lift')
    e.put('rotor: lift', 'symmetric', True, '')
    for i, y in enumerate(ys):
        name = 'body: boom' if i == 0 else 'body: boom %d' % (i + 1)
        e.put_many(name, dict(x=r4(x_c - s / 2), y=r4(y), z=r4(z_w + 0.005), L=r4(s), D=TY.BOOM_D, Ln=0.005,
                              Lt=0.005, lmb_t=1.0, nose='conical', symmetric=True, weight_model='areal',
                              areal_density=TY.BOOM_AREAL), 'a %g mm carbon tube from the front to the rear lift '
                   'rotor' % (TY.BOOM_D * 1000))

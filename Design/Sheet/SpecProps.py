'''
Propellers and lift rotors worked out from the spec part (Docs/Parameter_Sheet_Plan.md, Stage 2).

helix(R, rcut, pitch)   (collective at the root cutout, twist root to tip) [deg]: the straight line fitted by
                        least squares to the helix angle atan(pitch / (2 pi r)) over the outer half of the blade
                        (r from R/2 to R), the part that makes most of the thrust
blades(e)               radius, cutout 0.14 R, chord 0.16 R, taper 0.5, blades, the angles of helix(), the airfoil
                        "Small prop" (Typical.SMALL_PROP) of the lift rotors (quadplane) and the propeller
thrust(e, name, rpm, V) thrust of one rotor of the group at the speed V [m/s] (BEM.Design, the design's model)
solve_rpm(e, name, T, V) the rpm at which one rotor of the group gives the thrust T at its blade angles
speeds(e)               lift rotors: the rpm that carries the weight in hover at the blade angle of the pitch
                        (they are then trimmed with the rpm, the collective held); propeller: the rpm that gives the
                        drag in level flight at the cruise speed; the highest rpm KV x cells x 3.7 V x 0.85, with a
                        note when the rpm needed is above it
'''
import math
import warnings

import numpy as np

import Main
from Sheet import Typical as TY

INCH = 0.0254


def helix(R, rcut, pitch):
    '''see the module notes'''
    r = np.linspace(0.5 * R, R, 21)
    phi = np.degrees(np.arctan(pitch / (2 * np.pi * r)))
    slope, at0 = np.polyfit(r, phi, 1)
    return float(at0 + slope * rcut), float(slope * (R - rcut))


def _group(e, part, prop, blades, role, why_prop, motor):
    D, P = prop
    R = D / 2
    rcut = TY.BLADE_CUTOUT * R
    theta, twist = helix(R, rcut, P)
    rule = '%s: %.3g x %.3g in' % (why_prop, D / INCH, P / INCH)
    e.put(part, 'role', role, '', role=role)
    e.put(part, 'R', round(R, 4), rule)
    e.put(part, 'rcut', round(rcut, 4), 'root cutout %.2f R' % TY.BLADE_CUTOUT)
    e.put(part, 'c', round(TY.BLADE_CHORD * R, 4), 'typical chord %.2f R' % TY.BLADE_CHORD)
    e.put(part, 'tap', TY.BLADE_TAPER, 'typical taper')
    e.put(part, 'N', int(blades[0]), blades[1], 'spec' if blades[1].startswith('spec') else 'estimated')
    e.put(part, 'theta', round(theta, 1), 'helix angle atan(pitch / 2 pi r) fitted over the outer half of the blade, '
          'at the root cutout (%s)' % rule)
    e.put(part, 'twist', round(twist, 1), 'the same line, root to tip')
    e.put(part, 'airfoil_name', TY.SMALL_PROP_NAME, 'a low-Reynolds-number propeller section')
    e.put(part, 'rx', 0.0, '')
    e.put(part, 'ry', 0.0 if role == 'lift' else -90.0, '')
    e.put(part, 'rz', 0.0, '')
    e.put(part, 'rpm', 5000.0, '')
    if role == 'lift':
        e.put(part, 'hover_control', 'rpm', 'fixed-pitch propellers: trimmed with their speed')


def blades(e):
    s = e.spec
    for key, value in TY.SMALL_PROP.items():
        e.put('airfoil: %s' % TY.SMALL_PROP_NAME, key, value, 'typical low-Reynolds-number propeller section')
    e.put('airfoil: %s' % TY.SMALL_PROP_NAME, 'kind', 'simple', '')
    span = s['span']
    if e.layout == 'quadplane':
        prop = s.get('lift_prop') or (0.11 * span, 0.55 * 0.11 * span)
        why = 'spec: lift_prop' if 'lift_prop' in s else 'no lift_prop in the spec: diameter 0.11 x span, pitch 0.55 x diameter'
        n = (s['lift_blades'], 'spec: lift_blades') if 'lift_blades' in s else (2, 'typical two blades')
        _group(e, 'rotor: lift', prop, n, 'lift', why, s.get('lift_motor'))
    prop = s.get('prop') or (0.21 * span, 0.37 * 0.21 * span)
    why = 'spec: prop' if 'prop' in s else 'no prop in the spec: diameter 0.21 x span, pitch 0.37 x diameter'
    n = (s['prop_blades'], 'spec: prop_blades') if 'prop_blades' in s else (2, 'typical two blades')
    _group(e, 'rotor: prop', prop, n, 'propulsion', why, s.get('prop_motor'))


def _count(up, name):
    T = Main.GEO.transforms(up)
    return len(Main.GEO.rotor_hubs(up['rotors'][name], T[name]))


def thrust(up, name, rpm, V, h):
    '''thrust [N] of one rotor of the group at rpm and the axial speed V, altitude h'''
    rot = dict(up['rotors'][name], rpm=rpm)
    _, _, rho, mu_air, a_sound = Main.AE.ISA(h)
    foil = Main._named_airfoil(up, rot, 'rotor %s' % name, {})
    blade = dict(n=up['solvers']['resolution']['blade_n'], N=rot['N'], airfoil=foil, c=rot['c'], twist=rot['twist'],
                 tap=rot['tap'], R=rot['R'], rcut=rot['rcut'])
    op = Main.BEM.Design(Main.model_of(up, 'rotor', rot), Main._rotor_speed(name, rot), rot['theta'], V=V, rho=rho,
                         a_sound=a_sound, mu_air=mu_air, **blade)
    return float(op['T'])


def solve_rpm(up, name, T_req, V, h):
    '''(rpm, reached): the rpm of the thrust T_req, by bisection on the logarithm of the rpm (300 to 60000); the
    warnings of the trial speeds (a tip Mach number above 1 at the top of the bracket) are not shown'''
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return _bisect(up, name, T_req, V, h)


def _bisect(up, name, T_req, V, h):
    lo, hi = math.log(300.0), math.log(60000.0)
    if thrust(up, name, math.exp(hi), V, h) < T_req:
        return math.exp(hi), False
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if thrust(up, name, math.exp(mid), V, h) < T_req:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-4:
            break
    return math.exp(0.5 * (lo + hi)), True


def _limit(e, part, motor, rpm, what):
    cells = (e.spec.get('battery') or (None,))[0]
    kv = motor[2] if motor else None
    if kv and cells:
        top = TY.rpm_max(kv, cells)
        if rpm > top:
            e.note('%s: needs %.0f rpm, above the %.0f rpm its motor gives (%g KV x %d cells x %.1f V x %.2f); a motor '
                   'with more KV, a larger pitch or a larger propeller is needed' % (what, rpm, top, kv, cells, TY.CELL_V,
                                                                                     TY.KV_LOAD))
        return top
    return None


def speeds(e):
    '''see the module notes'''
    up = e.design()
    h = e.an['flight']['h']
    W = Main.run_weight(up)['W']
    if e.layout == 'quadplane' and 'lift' in up['rotors']:
        n = _count(up, 'lift')
        T = W * Main.G / n
        rpm, ok = solve_rpm(up, 'lift', T, e.an['rotor']['climb'], h)
        if not ok:
            e.note('lift rotors: even 60000 rpm does not carry the weight at their blade angle')
        rpm = round(rpm, -1)
        e.put('rotor: lift', 'rpm', rpm, 'hover: %d rotors carry %.3g kg (%.3g N each) at the blade angle of the pitch'
              % (n, W, T))
        top = _limit(e, 'rotor: lift', e.spec.get('lift_motor'), rpm, 'lift rotors in hover')
        if top:
            e.put('rotor: lift', 'rpm_max', round(top, -1), 'KV x cells x %.1f V x %.2f' % (TY.CELL_V, TY.KV_LOAD))
        up = e.design()
    flight = e.an['flight']
    aero = Main.run_aero(up, dict(flight))['aircraft']
    _, _, rho, _, _ = Main.AE.ISA(h)
    V = flight['V']
    q = 0.5 * rho * V * V
    S = aero['S_ref']
    CL_req = W * Main.G / (q * S)
    CL, CD = np.asarray(aero['CL'], float), np.asarray(aero['CD'], float)
    top = int(np.nanargmax(CL))
    if CL_req > CL[top]:
        e.note('cruise at %.3g m/s needs CL %.2f, above the CL_max %.2f of the polar: the cruise speed is too low' % (V, CL_req, CL[top]))
    CD_req = float(np.interp(CL_req, CL[:top + 1], CD[:top + 1]))
    D = q * (S * CD_req + e.an['mission']['f_extra'])
    n = _count(up, 'prop')
    rpm, ok = solve_rpm(up, 'prop', D / n, V, h)
    if not ok:
        e.note('propeller: even 60000 rpm does not give the cruise drag at its blade angle')
    rpm = round(rpm, -1)
    e.put('rotor: prop', 'rpm', rpm, 'cruise at %.3g m/s: thrust = drag %.3g N (CL %.2f, CD %.4f, extra drag area %.3g m2)'
          % (V, D, CL_req, CD_req, e.an['mission']['f_extra']))
    _limit(e, 'rotor: prop', e.spec.get('prop_motor'), rpm, 'propeller at the cruise speed')

'''
Multicopter frame (quadcopter, hexacopter, octocopter, H-frame, ...): the main
body of a multicopter-type design. Geometry, weight and CG, and four simple
engineering checks.

Frame model
-----------
* hub: two plates (discs, or rectangles for an H-frame) held apart by
  standoffs
* arms: round or square tubes clamped between the plates, a motor mount at
  every tip (the motors and rotors themselves belong to the rotor groups)
* layouts
    'even'   n_arms arms at equal angles, the first at angle0 (quad-X: 4 arms
             from 45 deg; quad-plus: 4 arms from 0 deg; hexa: 6; octo: 8)
    'h'      H-frame: two side rails (length h_length, h_width apart) with a
             rotor at every rail end, joined by the rectangular hub plates
    'custom' a free table of arms, frame['arms'] = [(angle, length), ...]
  coaxial = True puts two rotors on every arm tip (above and below: X8, Y6)

Frame axes: origin at the hub centre (mid-height between the plates), x aft,
y right, z up -- the same orientation as the aircraft frame. An arm at
azimuth psi (measured from the nose, clockwise seen from above) has its tip
at (-L cos psi, L sin psi, 0).

What is implemented
-------------------
Layout          arms (root, tip, tube start, free length), plate outline
RotorPositions  rotor hub positions at the arm tips
TubeSection     area, second moment and section modulus of a tube
Weight          mass and CG with a breakdown (arms, plates, standoffs, mounts)
HoverBalance    hover thrust of every lift rotor from force and moment
                balance about the CG
ArmChecks       per arm: bending stress with margin of safety, tip
                deflection, first bending frequency against the rotor's
                1/rev and blade-pass frequencies
DragArea        drag area of the hub and arms in forward flight

Model assumptions
-----------------
* an arm is a cantilever from the plate edge to the motor axis, loaded by
  the rotor thrust at its tip (no weight relief, no torque, no landing loads)
* the tube runs from half the hub radius to the motor axis (even / custom);
  an H-frame rail runs the full h_length
* vibration: first bending mode of the cantilever with the tip mass (motor,
  rotor, mount) and 33/140 of the tube mass (Rayleigh); resonance is flagged
  when it lies within the given band of 1/rev or of the blade-pass frequency
* drag: tubes as cylinders in cross flow (Cd 1.0 round, 2.0 square) on their
  frontal area, hub stack as a bluff body (Cd 1.0); motors, rotors and
  interference are not included
'''
import numpy as np

LAYOUTS = {'even': 'Evenly spaced arms', 'h': 'H-frame', 'custom': 'Custom arm table'}
SECTIONS = {'round': 'Round tube', 'square': 'Square tube'}
CD_TUBE = {'round': 1.0, 'square': 2.0}
CD_HUB = 1.0


def _tip(angle, length):
    psi = np.deg2rad(angle)
    return np.array([-length * np.cos(psi), length * np.sin(psi), 0.0])


def Layout(frame):
    '''
    Arms and plate outline of the frame in its own axes.

    Returns dict:
      arms  = [dict(angle [deg], length [m] (hub centre to motor axis),
                    start, root, tip (3,) [m]: tube start, plate edge, motor
                    axis; tube = tube length [m]; free = cantilever length [m])]
      plate = outline of one plate (n, 2) [m] in the x-y plane
      width = hub width across the flow [m] (for the drag)
    '''
    layout = frame.get('layout', 'even')
    hub_d = frame['hub_d']
    if hub_d <= 0:
        raise ValueError('Frame: the hub size must be positive')
    arms = []
    if layout == 'h':
        Lx, Ly = frame['h_length'], frame['h_width']
        if Lx <= hub_d or Ly <= 0:
            raise ValueError('Frame: the H-frame rails must be longer than the hub plate '
                             '(rail length > hub length) and the rail spacing positive')
        for sx, sy in ((-1, 1), (1, 1), (1, -1), (-1, -1)):     # FR, RR, RL, FL
            tip = np.array([sx * Lx / 2, sy * Ly / 2, 0.0])
            root = np.array([sx * hub_d / 2, sy * Ly / 2, 0.0])
            start = np.array([0.0, sy * Ly / 2, 0.0])
            arms.append(dict(angle=float(np.degrees(np.arctan2(tip[1], -tip[0])) % 360.0),
                             length=float(np.hypot(tip[0], tip[1])), start=start, root=root, tip=tip,
                             tube=Lx / 2, free=(Lx - hub_d) / 2))
        plate = np.array([[-hub_d / 2, -Ly / 2], [hub_d / 2, -Ly / 2],
                          [hub_d / 2, Ly / 2], [-hub_d / 2, Ly / 2]])
        width = Ly
    else:
        if layout == 'even':
            n = int(frame['n_arms'])
            if n < 2:
                raise ValueError('Frame: at least 2 arms are needed')
            table = [(frame.get('angle0', 0.0) + 360.0 * i / n, frame['arm_length']) for i in range(n)]
        elif layout == 'custom':
            table = [(float(a), float(L)) for a, L in frame.get('arms', [])]
            if len(table) < 2:
                raise ValueError('Frame: the custom arm table needs at least 2 arms')
        else:
            raise ValueError('Frame: layout must be one of %s' % sorted(LAYOUTS))
        r_h = hub_d / 2
        for angle, L in table:
            if L <= r_h:
                raise ValueError('Frame: arm length %.3f m must exceed the hub radius %.3f m' % (L, r_h))
            arms.append(dict(angle=angle % 360.0, length=L, start=_tip(angle, r_h / 2),
                             root=_tip(angle, r_h), tip=_tip(angle, L), tube=L - r_h / 2, free=L - r_h))
        t = np.linspace(0.0, 2.0 * np.pi, 49)[:-1]
        plate = np.stack([r_h * np.cos(t), r_h * np.sin(t)], axis=-1)
        width = hub_d
    return dict(arms=arms, plate=plate, width=width)


def RotorPositions(frame):
    '''
    Hub positions of the rotors at the arm tips, in the frame axes [m]: one
    per arm at rotor_dz above the arm, or two per arm (rotor_dz above and
    below) for coaxial arms. Order: arm by arm, upper rotor first.
    '''
    dz = frame.get('rotor_dz', 0.0)
    out = []
    for arm in Layout(frame)['arms']:
        out.append(tuple(arm['tip'] + np.array([0.0, 0.0, dz])))
        if frame.get('coaxial', False):
            out.append(tuple(arm['tip'] - np.array([0.0, 0.0, dz])))
    return out


def TubeSection(shape, d, t):
    '''
    Area A [m^2], second moment of area I [m^4] and section modulus Z [m^3]
    of a tube: shape 'round' (outer diameter d) or 'square' (outer side d),
    wall thickness t (2 t = d is a solid bar).
    '''
    if shape not in SECTIONS:
        raise ValueError('Frame: the arm section must be one of %s' % sorted(SECTIONS))
    if d <= 0 or t <= 0 or 2.0 * t > d * (1.0 + 1e-12):
        raise ValueError('Frame: need arm size d > 0 and wall thickness 0 < t <= d / 2')
    di = max(d - 2.0 * t, 0.0)
    if shape == 'round':
        A, I = np.pi / 4.0 * (d ** 2 - di ** 2), np.pi / 64.0 * (d ** 4 - di ** 4)
    else:
        A, I = d ** 2 - di ** 2, (d ** 4 - di ** 4) / 12.0
    return A, I, I / (0.5 * d)


def Weight(frame, verbose=False):
    '''
    Mass [kg] and CG [m] (frame axes) of the frame.

    Returns (mass, CG, rows) with rows = [(part, mass, cg)].
    '''
    lay = Layout(frame)
    A, _, _ = TubeSection(frame['arm_section'], frame['arm_d'], frame['arm_t'])
    for key in ('rho_arm', 'rho_plate', 'plate_t'):
        if frame[key] <= 0:
            raise ValueError('Frame: %s must be positive' % key)
    rows = []
    m_arms, mom = 0.0, np.zeros(3)
    for arm in lay['arms']:
        m = frame['rho_arm'] * A * arm['tube']
        m_arms += m
        mom += m * 0.5 * (arm['start'] + arm['tip'])
    rows.append(('arms (%d)' % len(lay['arms']), m_arms, mom / m_arms))
    x, y = lay['plate'][:, 0], lay['plate'][:, 1]
    area = 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))   # polygon area
    if frame.get('layout', 'even') != 'h':
        area = np.pi * frame['hub_d'] ** 2 / 4.0                              # exact disc
    rows.append(('hub plates (2)', 2.0 * frame['rho_plate'] * frame['plate_t'] * area, np.zeros(3)))
    n_st = int(frame.get('n_standoff', 0))
    if n_st > 0:
        rows.append(('standoffs (%d)' % n_st, n_st * frame['rho_standoff'] * np.pi
                     * frame['standoff_d'] ** 2 / 4.0 * frame['stack_h'], np.zeros(3)))
    per_tip = 2 if frame.get('coaxial', False) else 1
    m_mount = frame.get('mount_mass', 0.0) * per_tip
    if m_mount > 0:
        tips = np.array([arm['tip'] for arm in lay['arms']])
        rows.append(('motor mounts (%d)' % (per_tip * len(tips)), m_mount * len(tips), tips.mean(axis=0)))
    mass = sum(m for _, m, _ in rows)
    CG = sum(m * np.asarray(p) for _, m, p in rows) / mass
    if verbose:
        print('Multicopter frame weight breakdown (origin: hub centre)')
        print('  %s, %d arms, %s %.1f x %.2f mm'
              % (LAYOUTS[frame.get('layout', 'even')], len(lay['arms']),
                 SECTIONS[frame['arm_section']].lower(), frame['arm_d'] * 1e3, frame['arm_t'] * 1e3))
        for name, m, p in rows + [('TOTAL', mass, CG)]:
            p = np.round(p, 9) + 0.0              # no "-0.0000" from round-off
            print('  %-18s W = %9.4f kg   CG = (%8.4f, %8.4f, %8.4f) m' % (name, m, p[0], p[1], p[2]))
    return mass, CG, rows


def HoverBalance(positions, CG, W):
    '''
    Hover thrust [N] of every lift rotor from force and moment balance about
    the CG, for rotors thrusting straight up at positions (n, 3) [m]:
        sum T = W,   sum T (x - x_cg) = 0,   sum T (y - y_cg) = 0
    With more than three rotors there are many solutions; the one closest to
    equal thrust is returned (least squares).

    Returns (T (n,), ok): ok is False when the rotors cannot balance the
    aircraft with positive thrust (CG outside the rotors, or rotors in line).
    '''
    P = np.asarray(positions, dtype=float).reshape(-1, 3)
    n = len(P)
    if n == 0:
        return np.zeros(0), False
    CG = np.asarray(CG, dtype=float)
    A = np.vstack([np.ones(n), P[:, 0] - CG[0], P[:, 1] - CG[1]])
    b = np.array([W, 0.0, 0.0])
    T0 = np.full(n, W / n)
    T = T0 + np.linalg.pinv(A) @ (b - A @ T0)
    scale = max(np.max(np.abs(P[:, :2] - CG[:2])), 1e-9)
    resid = A @ T - b
    balanced = abs(resid[0]) < 1e-6 * W and np.all(np.abs(resid[1:]) < 1e-6 * W * scale)
    return T, bool(balanced and np.all(T >= 0.0))


def ArmChecks(frame, loads):
    '''
    Structural checks of every arm.

    loads : one dict per arm (same order as Layout(frame)['arms']) with
            T_hover, T_max [N]  thrust at the arm tip in hover / at maximum
            m_tip [kg]          mass at the tip (motors, rotors, mounts)
            rpm, blades         of the rotor on the arm (None: no rotor)
    frame : uses E_arm, sigma_arm (allowable stress), safety (ultimate
            factor on the maximum thrust), resonance (band, e.g. 0.15)

    Returns a list of dicts per arm:
      angle, free, M_hover, M_max [N m] (root bending moment)
      sigma_hover, sigma_ult [Pa]; MS = sigma_arm / sigma_ult - 1
      defl_hover, defl_max [m] (tip deflection)
      f1 [Hz] first bending frequency; f_rev, f_bpf [Hz]
      margin_rev, margin_bpf = |f1 - f| / f; resonance (bool)
    '''
    lay = Layout(frame)
    A, I, Z = TubeSection(frame['arm_section'], frame['arm_d'], frame['arm_t'])
    E, sig, sf = frame['E_arm'], frame['sigma_arm'], frame.get('safety', 1.5)
    band = frame.get('resonance', 0.15)
    if E <= 0 or sig <= 0 or sf <= 0:
        raise ValueError('Frame: modulus, allowable stress and safety factor must be positive')
    if len(loads) != len(lay['arms']):
        raise ValueError('Frame: one load case per arm is needed')
    out = []
    for arm, load in zip(lay['arms'], loads):
        L = arm['free']
        M_h, M_x = load['T_hover'] * L, load['T_max'] * L
        sigma_ult = sf * M_x / Z
        m_eff = load['m_tip'] + 33.0 / 140.0 * frame['rho_arm'] * A * L
        f1 = np.sqrt(3.0 * E * I / (m_eff * L ** 3)) / (2.0 * np.pi) if m_eff > 0 else np.nan
        res = dict(angle=arm['angle'], length=arm['length'], free=L, M_hover=M_h, M_max=M_x,
                   sigma_hover=M_h / Z, sigma_ult=sigma_ult,
                   MS=sig / sigma_ult - 1.0 if sigma_ult > 0 else np.inf,
                   defl_hover=load['T_hover'] * L ** 3 / (3.0 * E * I),
                   defl_max=load['T_max'] * L ** 3 / (3.0 * E * I),
                   f1=f1, f_rev=np.nan, f_bpf=np.nan, margin_rev=np.nan, margin_bpf=np.nan,
                   resonance=False, T_hover=load['T_hover'], T_max=load['T_max'], m_tip=load['m_tip'])
        if load.get('rpm'):
            res['f_rev'] = load['rpm'] / 60.0
            res['f_bpf'] = load['blades'] * res['f_rev']
            res['margin_rev'] = abs(f1 - res['f_rev']) / res['f_rev']
            res['margin_bpf'] = abs(f1 - res['f_bpf']) / res['f_bpf']
            res['resonance'] = bool(res['margin_rev'] < band or res['margin_bpf'] < band)
        out.append(res)
    return out


def DragArea(frame):
    '''
    Drag area f = D / q [m^2] of the frame in forward flight (flow along x),
    with a breakdown: returns (f, dict(arms=..., hub=...)).
    '''
    lay = Layout(frame)
    d, cd = frame['arm_d'], CD_TUBE[frame['arm_section']]
    f_arms = 0.0
    for arm in lay['arms']:
        u = arm['tip'] - arm['root']
        L = np.linalg.norm(u)
        ux = abs(u[0]) / L
        # cross-flow part of the exposed tube, plus its end-on face
        f_arms += cd * d * L * np.sqrt(max(1.0 - ux ** 2, 0.0)) + cd * d * d * ux
    f_hub = CD_HUB * lay['width'] * (frame['stack_h'] + 2.0 * frame['plate_t'])
    return f_arms + f_hub, dict(arms=f_arms, hub=f_hub)


if __name__ == '__main__':
    # Example: a quad-X carbon frame with 0.6 m arms, 6 kg all-up
    frame = dict(layout='even', n_arms=4, angle0=45.0, arm_length=0.6, coaxial=False, rotor_dz=0.05,
                 arm_section='round', arm_d=0.025, arm_t=0.0015, rho_arm=1600.0, E_arm=70e9,
                 sigma_arm=600e6, hub_d=0.25, plate_t=0.002, rho_plate=1600.0, stack_h=0.04,
                 n_standoff=8, standoff_d=0.006, rho_standoff=2700.0, mount_mass=0.03,
                 safety=1.5, resonance=0.15)
    mass, CG, _ = Weight(frame, verbose=True)
    W = 6.0 * 9.80665
    pos = RotorPositions(frame)
    T, ok = HoverBalance(pos, (0.02, 0.0, 0.0), W)
    print('hover thrust per rotor [N]:', np.round(T, 2), 'balanced' if ok else 'NOT balanced')
    checks = ArmChecks(frame, [dict(T_hover=t, T_max=2.0 * t, m_tip=0.25, rpm=5000.0, blades=2) for t in T])
    for c in checks:
        print('  arm at %5.1f deg: sigma_ult = %6.1f MPa (MS %+.2f), tip deflection %.2f mm, f1 = %.1f Hz '
              '(1/rev %.1f, blade pass %.1f)%s'
              % (c['angle'], c['sigma_ult'] / 1e6, c['MS'], c['defl_max'] * 1e3, c['f1'], c['f_rev'],
                 c['f_bpf'], '  RESONANCE' if c['resonance'] else ''))
    print('drag area: %.4f m^2' % DragArea(frame)[0])

'''
The masses of a design worked out from the spec part, and its CG (Docs/Parameter_Sheet_Plan.md, Stage 2).
The typical values are those of Typical.py.

rotor_masses(e)   each lift rotor: motor + propeller + mount; the propeller: motor + propeller
point_masses(e)   battery (cells and capacity), payload, avionics, the ESCs with their wiring, the servos
airframe(e)       areal densities of the material; with the spec's airframe_mass, the densities of the fuselage
                  and the surfaces scaled so that they weigh that
place_cg(e)       the CG: the spec's cg behind the wing root leading edge, else 10 % of the MAC ahead of the
                  neutral point (Main.run_stability); the lift rotors and booms are centred on it, and the battery
                  is moved so that the CG lands there (a note when it then leaves the fuselage)
compare_mtow(e)   a note when the estimated mass is above the spec's MTOW
'''
import Main
from Sheet import Typical as TY
from Sheet import SpecGeometry as GE

G3 = 3      # digits of a mass in kg written by the estimates (1 g)


def _motor(e, key, prop_d):
    '''(motor mass, why) of the spec's motor of key ('lift_motor', 'prop_motor')'''
    m = e.spec.get(key)
    if m and m[0]:
        can = ' (can size)' if m[1] > TY.CAN_HEIGHT else ''
        return TY.motor_mass(m[0], m[1]), 'motor %02d%02d%s: %.0f g' % (m[0], m[1], can, 1000 * TY.motor_mass(m[0], m[1]))
    mass = 0.006 * prop_d / 0.0254
    return mass, 'motor %.0f g (no stator size in the spec: 6 g per inch of propeller)' % (1000 * mass)


def rotor_masses(e):
    for part, key, mount in (('rotor: lift', 'lift_motor', TY.MOUNT), ('rotor: prop', 'prop_motor', 0.0)):
        if part.split(': ')[1] not in e.ac['rotors']:
            continue
        D = 2 * e.get(part, 'R')
        N = e.get(part, 'N')
        motor, why = _motor(e, key, D)
        prop = TY.prop_mass(D, N)
        e.put(part, 'mass', round(motor + prop + mount, G3), '%s + propeller %.0f g (%d blades)%s' % (
            why, 1000 * prop, N, ' + mount %.0f g' % (1000 * mount) if mount else ''))


def _lift_count(e):
    if e.layout != 'quadplane' or 'lift' not in e.ac['rotors']:
        return 0
    up = e.design()
    T = Main.GEO.transforms(up)
    return len(Main.GEO.rotor_hubs(up['rotors']['lift'], T['lift']))


def point_masses(e, x_c=None):
    '''see the module notes; x_c: the CG the electronics sit at (None: a guess)'''
    s = e.spec
    L, D = e.get('fuselage', 'L'), e.get('fuselage', 'D')
    x_le, c_r = e.get('surface: wing', 'x'), e.get('surface: wing', 'c_root')
    S, b, c, x_ac = GE._wing_numbers(e)
    if x_c is None:
        x_c = x_ac + 0.05 * c
    cells, mah = s.get('battery') or (4, 5000.0)
    batt, wh = TY.battery_mass(cells, mah)
    why = ('%dS %.0f mAh: %.0f Wh at %.0f Wh/kg' % (cells, mah, wh, TY.PACK_WH_KG) if 'battery' in s else
           'no battery in the spec: 4S 5000 mAh, %.0f Wh at %.0f Wh/kg' % (wh, TY.PACK_WH_KG))
    old = e.point('battery')
    x_b = old[1][0] if old else 0.28 * L
    e.mass('battery', round(batt, G3), (round(x_b, 4), 0.0, -0.01), True, why,
           'moved so that the CG is where it belongs (place_cg)')
    if s.get('payload_mass'):
        e.mass('payload', round(s['payload_mass'], G3), (round(0.1 * L, 4), 0.0, 0.0), True, 'spec: payload_mass',
               'in the nose, 0.1 of the fuselage length', kind_mass='spec')
    e.mass('avionics', TY.AVIONICS, (round(x_c + 0.06, 4), 0.0, 0.03), False,
           'typical flight controller, GPS and receiver', 'just behind the CG')
    n = _lift_count(e)
    if n:
        motor = e.get('rotor: lift', 'mass')
        m_motor, _ = _motor(e, 'lift_motor', 2 * e.get('rotor: lift', 'R'))
        e.mass('lift ESCs + wiring', round(n * TY.esc_mass(m_motor), G3), (round(x_c, 4), 0.0, 0.0), False,
               '%d x (8 g + 0.3 x the motor mass %.0f g)' % (n, 1000 * m_motor), 'at the CG')
    m_prop, _ = _motor(e, 'prop_motor', 2 * e.get('rotor: prop', 'R'))
    pusher = s.get('pusher', e.layout == 'quadplane')
    e.mass('pusher ESC' if pusher else 'motor ESC', round(TY.esc_mass(m_prop), G3),
           (round(0.66 * L if pusher else 0.1 * L, 4), 0.0, 0.0), False,
           '8 g + 0.3 x the motor mass %.0f g' % (1000 * m_prop), 'near the motor')
    e.mass('servos', round(TY.SERVOS * TY.SERVO, G3), (round(x_le + c_r, 4), 0.0, 0.03), False,
           '%d servos of %.0f g (ailerons and tail)' % (TY.SERVOS, 1000 * TY.SERVO), 'at the wing trailing edge')


def airframe(e):
    s = e.spec
    material = s.get('material', 'epo_foam')
    surf, body = TY.AREAL[material]
    why = ('spec: material %s' % material) if 'material' in s else 'typical EPO foam (no material in the spec)'
    k = 1.0
    if 'airframe_mass' in s:
        e.put('solvers', 'weight', 'areal', '')
        e.put('solvers', 'areal_surface', surf, why)
        e.put('solvers', 'areal_body', body, why)
        for name, comp in e.ac['surfaces'].items():
            if comp.get('role') != 'wing':
                e.put('surface: %s' % name, 'areal_density', round(TY.TAIL_SHARE * surf, 3), 'tail %.2f x the wing' % TY.TAIL_SHARE)
        rows = Main.run_weight(e.design())['rows']
        names = ['fuselage'] + list(e.ac['surfaces'])
        frame = sum(r[1] for r in rows if r[0].split(' (')[0] in names)
        k = s['airframe_mass'] / frame
        why = 'scaled x %.3g so that fuselage, wing and tail weigh spec: airframe_mass %.3g kg' % (k, s['airframe_mass'])
    e.put('solvers', 'weight', 'areal', '')
    e.put('solvers', 'areal_surface', round(surf * k, 3), why)
    e.put('solvers', 'areal_body', round(body * k, 3), why)
    for name, comp in e.ac['surfaces'].items():
        if comp.get('role') != 'wing':
            e.put('surface: %s' % name, 'areal_density', round(TY.TAIL_SHARE * surf * k, 3),
                  'tail %.2f x the wing value' % TY.TAIL_SHARE)


def _target(e):
    '''(x of the CG wanted, why)'''
    x_le = e.get('surface: wing', 'x')
    if 'cg' in e.spec:
        return x_le + e.spec['cg'], 'spec: cg, %.3g m behind the wing root leading edge' % e.spec['cg']
    st = Main.run_stability(e.design(), e.an['flight'], settings=dict(Main.STABILITY))
    if not st.get('static'):
        S, b, c, x_ac = GE._wing_numbers(e)
        return x_ac, 'the quarter chord of the MAC (no stability result)'
    x_np, c = st['static']['x_np'], st['ref']['c']
    return x_np - TY.SM * c, '%.0f %% of the MAC (%.3g m) ahead of the neutral point x %.4g m' % (100 * TY.SM, c, x_np)


def place_cg(e):
    '''see the module notes'''
    for _ in range(3):
        x_c, why = _target(e)
        GE.lift_layout(e, x_c)
        point_masses(e, x_c)
        if 'cg' in e.spec:
            break
    if ('point mass: battery', 'position') in e.typed:
        w = Main.run_weight(e.design())
        e.note('the battery position is typed: the CG is at x %.4g m, not at x %.4g m (%s)' % (w['CG'][0], x_c, why))
        return
    for _ in range(2):
        w = Main.run_weight(e.design())
        m_b, p = e.point('battery')
        x_b = p[0] + (x_c - w['CG'][0]) * w['W'] / m_b
        e.mass('battery', m_b, (round(x_b, 4), p[1], p[2]), True, rule_place='moved so that the CG is at x %.4g m: %s'
               % (x_c, why))
    L, Lt = e.get('fuselage', 'L'), e.get('fuselage', 'Lt')
    if not 0.05 * L <= x_b <= L - Lt:
        e.note('the battery has to sit at x %.3g m for the CG, outside the fuselage cabin (x %.3g to %.3g m): move other '
               'masses or check the CG' % (x_b, 0.05 * L, L - Lt))


def compare_mtow(e):
    if 'mtow' in e.spec:
        W = Main.run_weight(e.design())['W']
        if W > e.spec['mtow']:
            e.note('the estimated mass %.3g kg is above the spec\'s MTOW %.3g kg' % (W, e.spec['mtow']))

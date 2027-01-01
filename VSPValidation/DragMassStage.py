'''
Stage 2: geometry, atmosphere, friction, parasite drag, mass, CG and inertia in both
programs, compared.

run_stage(folder, names, say)   every comparison; returns the stage's results
verdict(item)                   (passed or None, [quantity]) of one of them
show(stage)                     prints them
GROUPS                          the groups, in the order of the report

One comparison is an item: group, case, quantity, unit, adapts, vsp, diff (ADAPTS
less OpenVSP), how (what diff is a part of), limited (the limit of 1 % applies),
accepted (OpenVSP's value counts), and extra numbers of its group.

When a value of OpenVSP counts: every shape is measured with two meshes, which have
to give the same area, CG and moments of inertia (VspSettings.MEASURED); and the mass
of a shell has to be its area times the mass per area typed in, once or twice (see
VspShapes.py).

Overview in VSPValidation.py.
'''
import datetime
import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import AdaptsShapes as ADA
import ShapeCases as CASES
import VspRun
import VspSettings as SET
import VspShapes as VSP
from NacaSections import AIRFOILS, numbers, properties

GROUPS = {'atmosphere': 'Atmosphere', 'friction': 'Skin friction', 'mixed': 'Friction, partly laminar',
          'planform': 'Area, span and MAC', 'wetted': 'Wetted area of wings', 'bodies': 'Bodies: wetted area and centroid',
          'drag': 'Parasite drag', 'skin': 'Mass and CG of the skin', 'plate': 'Inertia of thin wings and bodies',
          'shell': 'Inertia of a wing with a section 12 % thick', 'aircraft': 'A whole aircraft',
          'factor': 'Form factor, the same formula', 'factors': 'Form factor against every formula',
          'airfoils': 'The six airfoils on the base wing', 'hidden': 'Wetted area of the template'}
FREE = ('mixed', 'factors', 'hidden')                      # compared only: another formula in OpenVSP
WING_EQUATIONS = ('HOERNER', 'DATCOM', 'TORENBEEK', 'KROO', 'SHEVELL', 'COVERT', 'EDET_CONV', 'JENKINSON_WING',
                  'SCHEMENSKY_4_SERIES_AF')
SAME = dict(wing='SHEVELL', body='SCHEMENSKY_FUSE')        # OpenVSP's names of the formulas ADAPTS uses (a wing without sweep)
BODY_EQUATIONS = ('HOERNER_STREAMBODY', 'TORENBEEK', 'SHEVELL', 'COVERT', 'JENKINSON_FUSE', 'SCHEMENSKY_FUSE')
PLATE = CASES._trapezoid('plate', 3.0, 1.0, 1.0)           # a wing with a chord of 1 m: its Reynolds number is that per metre
THIN = 0.001                                               # thickness ratio of a wing that stands for a plate


def _bodies_by_fineness(fr):
    return dict(label='', L=0.3 * fr, D=0.3, Ln=0.045 * fr, Lt=0.105 * fr, lmb_t=0.2, nose='parabolic')


# ------------------------------------------------------------------------------
# The OpenVSP scripts
# ------------------------------------------------------------------------------
def scripts():
    '''{name: script lines} of the whole stage.'''
    W, out = CASES.WING, {}
    for k, mesh in enumerate(VSP.MESHES):                  # 0 coarse, 1 fine
        for tc in CASES.THICKNESSES:
            out['wet_base_t%g_%d' % (100 * tc, k)] = VSP.wing(W['base'], tc, mesh, area=CASES.SKIN) + VSP.areas('a') + VSP.masses('m')
        for n in ('sweep30', 'dihedral5', 'dihedral10', 'cranked'):
            out['wet_%s_t12_%d' % (n, k)] = VSP.wing(W[n], CASES.WING_T, mesh, area=CASES.SKIN) + VSP.areas('a') + VSP.masses('m')
        for n in CASES.SKIN_WINGS:
            out['half_%s_%d' % (n, k)] = (VSP.wing(W[n], CASES.WING_T, mesh, pair=False, area=CASES.SKIN) + VSP.areas('a')
                                          + VSP.masses('m'))
        for n in CASES.INERTIA_WINGS:
            out['thin_%s_%d' % (n, k)] = VSP.wing(W[n], THIN, mesh, area=0.5 * CASES.SKIN) + VSP.areas('a') + VSP.masses('m')
        for n, b in CASES.BODIES.items():
            out['body_%s_%d' % (n, k)] = VSP.body(b, mesh, area=CASES.SKIN) + VSP.areas('a') + VSP.masses('m')
        for code in AIRFOILS:
            m, p, tc = numbers(code)
            for n, pair in (('foil', True), ('foilhalf', False)):
                out['%s_%s_%d' % (n, code, k)] = (VSP.wing(W['base'], tc, mesh, pair=pair, area=CASES.SKIN, line=(m, p)) + VSP.areas('a')
                                                  + VSP.masses('m'))
        out['apart_%d' % k] = _apart(mesh)
        out['template_%d' % k] = _template(mesh)
    out['planforms'] = []
    for i, n in enumerate(CASES.PLANFORMS):
        g = 'w%d' % i
        out['planforms'] += VSP.wing(W[n], CASES.WING_T, VSP.MESHES[0], g=g) + [
            '    Print( "VAL p_%s sizes = " + formatFloat( GetParmVal( %s, "TotalArea", "WingGeom" ), "", 0, 12 ) + " " + formatFloat( '
            'GetParmVal( %s, "TotalProjectedSpan", "WingGeom" ), "", 0, 12 ) + " " + formatFloat( GetParmVal( %s, "MAC", "WingGeom" ), '
            '"", 0, 12 ) );' % (n, g, g, g)]

    plate = VSP.wing(PLATE, CASES.WING_T, VSP.MESHES[0]) + VSP.form_factor('w', 'wing', 1.0) + VSP.drag_setup(6.0)
    out['air'] = list(plate)
    for i, h in enumerate(CASES.ALTITUDES):
        out['air'] += VSP.drag('h%d' % i, V=100.0, h=h)
    out['friction'] = list(plate)
    for i, Re in enumerate(CASES.REYNOLDS):
        for j, M in enumerate(CASES.MACHS):
            out['friction'] += VSP.drag('f%d_%d' % (i, j), Re_L=Re, M=M)
    out['laminar'] = list(plate) + VSP.laminar('w', 1.0)
    for i, Re in enumerate(CASES.REYNOLDS[:3]):
        out['laminar'] += VSP.drag('l%d' % i, Re_L=Re, M=0.0)
    for j, lam in enumerate(CASES.LAMINAR):
        out['laminar'] += VSP.laminar('w', lam)
        for i in (0, 2):
            out['laminar'] += VSP.drag('m%d_%d' % (i, j), Re_L=CASES.REYNOLDS[i], M=0.0)

    for n in CASES.DRAG_WINGS:
        for j, (V, h) in enumerate(CASES.FLIGHTS):
            r = ADA.wing_drag(W[n], CASES.WING_T, V, h)    # (only its form factor and area go in)
            out['drag_%s_%d' % (n, j)] = (VSP.wing(W[n], CASES.WING_T) + VSP.form_factor('w', 'wing', r['FF']) + VSP.drag_setup(r['S'])
                                          + VSP.drag('d', V=V, h=h))
    for code in AIRFOILS:
        (m, p, tc), (V, h) = numbers(code), CASES.FLIGHTS[0]
        r = ADA.wing_drag(W['base'], tc, V, h)
        out['foildrag_' + code] = (VSP.wing(W['base'], tc, line=(m, p)) + VSP.form_factor('w', 'wing', r['FF']) + VSP.drag_setup(r['S'])
                                   + VSP.drag('d', V=V, h=h) + VSP.form_factor('w', 'wing', 1.0, SAME['wing']) + VSP.drag('f', V=V, h=h))
    for n in CASES.DRAG_BODIES:
        for j, (V, h) in enumerate(CASES.FLIGHTS):
            out['drag_%s_%d' % (n, j)] = (VSP.body(CASES.BODIES[n]) + VSP.form_factor('b', 'body', ADA.body_factor(CASES.BODIES[n]))
                                          + VSP.drag_setup(1.0) + VSP.drag('d', V=V, h=h))
    for tc in CASES.FF_THICKNESSES:
        L = VSP.wing(PLATE, tc, VSP.MESHES[0]) + VSP.drag_setup(6.0)
        for e in WING_EQUATIONS:
            L += VSP.form_factor('w', 'wing', 1.0, e) + VSP.drag(e, Re_L=1e6, M=0.06)
        out['ffw_%g' % (100 * tc)] = L
    for fr in CASES.FF_FINENESS:
        L = VSP.body(_bodies_by_fineness(fr), VSP.MESHES[0]) + VSP.drag_setup(1.0)
        for e in BODY_EQUATIONS:
            L += VSP.form_factor('b', 'body', 1.0, e) + VSP.drag(e, Re_L=1e6, M=0.06)
        out['ffb_%g' % fr] = L
    return out


def _apart(mesh):
    '''The aircraft of ShapeCases.APART: closed thin wings (two faces share the mass per area), closed bodies, points.'''
    a, L = CASES.APART, []
    for i, s in enumerate(a['surfaces'].values()):
        L += VSP.wing(s['case'], THIN, mesh, g='s%d' % i, x=s['x'], z=s['z'], rx=s['rx'], pair=s['rx'] == 0.0, caps=True,
                      area=0.5 * a['areal_surface'])
    for i, b in enumerate(a['bodies'].values()):
        L += VSP.body(b, mesh, g='b%d' % i, x=b['x'], y=b['y'], z=b['z'], area=a['areal_body'])
    for i, (_, m, p, _) in enumerate(a['points']):
        L += VSP.point(m, *p, g='p%d' % i)
    return L + ['    { string a = "CompGeom"; SetAnalysisInputDefaults( a ); show( "a", ExecAnalysis( a ), '
                '"|Theo_Area|Total_Theo_Area|Total_Wet_Area|" ); }'] + VSP.masses('m')


def _template(mesh):
    parts, fus = ADA.template_parts()
    L = []
    for i, p in enumerate(parts.values()):
        L += VSP.wing(p['case'], p['tc'], mesh, g='s%d' % i, x=p['x'], z=p['z'], rx=p['rx'], pair=p['pair'], caps=True)
    L += VSP.body({k: fus[k] for k in ('L', 'D', 'Ln', 'Lt', 'lmb_t', 'nose')}, mesh, x=fus['x'], z=fus['z'])
    return L + ['    SetParmVal( b, "CapUMaxOption", "EndCap", 1 ); Update();'] + VSP.areas('a')


# ------------------------------------------------------------------------------
# The comparisons
# ------------------------------------------------------------------------------
class Items(list):
    '''The comparisons of the stage.'''
    def put(self, group, case, quantity, adapts, vsp, unit='', part=None, how='relative', accepted=True, **extra):
        '''part: what the difference is divided by (default: OpenVSP's value).'''
        diff = None if vsp is None else float((adapts - vsp) / (vsp if part is None else part))
        self.append(dict(group=group, case=case, quantity=quantity, unit=unit, adapts=float(adapts),
                         vsp=None if vsp is None else float(vsp), diff=diff, how=how, limited=group not in FREE,
                         accepted=bool(accepted and vsp is not None), **extra))


def _shell(R, name, area):
    '''
    A single shell weighed with two meshes: dict(area, mass, cg, k = moments of
    inertia per kg, factor, ok). area: the mass per area typed in.
    '''
    r = []
    for k in (0, 1):
        a, m = R['%s_%d' % (name, k)]['a'], R['%s_%d' % (name, k)]['m']
        A, M = a['Total_Theo_Area'][0], m['Total_Mass'][0]
        ratio = M / (A * area)
        r.append(dict(area=A, cg=np.array(m['Total_CG']), factor=int(round(ratio)), ratio=ratio,
                      k={q: m['Total_' + q][0] / M for q in ('Ixx', 'Iyy', 'Izz', 'Ixz')}))
    a, b = r
    size = np.sqrt(max(b['k'].values()))
    ok = (abs(a['area'] / b['area'] - 1.0) <= SET.MEASURED and np.max(np.abs(a['cg'] - b['cg'])) <= SET.MEASURED * size
          and all(abs(a['k'][q] - b['k'][q]) <= SET.MEASURED * max(b['k'].values()) for q in b['k'])
          and all(x['factor'] in (1, 2) and abs(x['ratio'] / x['factor'] - 1.0) <= SET.MEASURED for x in r))
    return dict(b, mass=b['area'] * area, ok=bool(ok))


def compare(R):
    '''Every comparison of the stage from the OpenVSP results R {script: values}.'''
    I, W = Items(), CASES.WING

    for i, h in enumerate(CASES.ALTITUDES):
        T, p, rho, mu, a = ADA.AE.ISA(h)
        v = R['air']['h%d' % i]
        for q, unit, ours, theirs in (
                ('Temperature', 'K', T, v['FC_Temp'][0]), ('Pressure', 'Pa', p, v['FC_Pres'][0]), ('Density', 'kg/m^3', rho, v['FC_Rho'][0]),
                ('Speed of sound', 'm/s', a, 100.0 / v['FC_Mach'][0]),
                ('Kinematic viscosity', 'm^2/s', mu / rho, 100.0 * v['Comp_Lref'][0] / v['Comp_Re'][0])):
            I.put('atmosphere', '%g m' % h, q, ours, theirs, unit, h=h)

    for i, Re in enumerate(CASES.REYNOLDS):
        for j, M in enumerate(CASES.MACHS):
            I.put('friction', 'Turbulent, Mach %g' % M, 'Friction coefficient', ADA.friction(Re, M), R['friction']['f%d_%d' % (i, j)]['Comp_Cf'][0],
                  Re=Re, M=M, lam=0.0)
    for i, Re in enumerate(CASES.REYNOLDS[:3]):
        I.put('friction', 'Laminar', 'Friction coefficient', ADA.friction(Re, 0.0, 1.0), R['laminar']['l%d' % i]['Comp_Cf'][0], Re=Re, M=0.0, lam=1.0)
    for i in (0, 2):
        for j, lam in enumerate(CASES.LAMINAR):
            I.put('mixed', '%g %% laminar' % (100 * lam), 'Friction coefficient', ADA.friction(CASES.REYNOLDS[i], 0.0, lam),
                  R['laminar']['m%d_%d' % (i, j)]['Comp_Cf'][0], Re=CASES.REYNOLDS[i], M=0.0, lam=lam)

    for n in CASES.PLANFORMS:
        t, (S, b, mac) = ADA.planform(W[n]), R['planforms']['p_' + n]['sizes']
        if not any(W[n]['z']):                             # (with dihedral OpenVSP gives the area along the panel)
            I.put('planform', W[n]['label'], 'Area', t['S'], S, 'm^2')
        I.put('planform', W[n]['label'], 'Span', t['b'], b, 'm')
        I.put('planform', W[n]['label'], 'Mean aerodynamic chord', t['MAC'], mac, 'm')

    for tc in CASES.THICKNESSES:
        v = _shell(R, 'wet_base_t%g' % (100 * tc), CASES.SKIN)
        I.put('wetted', 'Base wing, %g %% thick' % (100 * tc), 'Wetted area', ADA.wing_wetted(W['base'], tc), v['area'], 'm^2', accepted=v['ok'], tc=tc)
    for n in ('sweep30', 'dihedral5', 'dihedral10', 'cranked'):
        v = _shell(R, 'wet_%s_t12' % n, CASES.SKIN)
        I.put('wetted', '%s, 12 %% thick' % W[n]['label'], 'Wetted area', ADA.wing_wetted(W[n], CASES.WING_T), v['area'], 'm^2', accepted=v['ok'])

    for n, b in CASES.BODIES.items():
        v, (A, x) = _shell(R, 'body_' + n, CASES.SKIN), ADA.body_area(b)
        I.put('bodies', b['label'], 'Wetted area', A, v['area'], 'm^2', accepted=v['ok'])
        I.put('bodies', b['label'], 'Centroid', x, v['cg'][0], 'm', b['L'], 'part of the length', v['ok'])

    for j, (V, h) in enumerate(CASES.FLIGHTS):
        at = '%g m/s, %g m' % (V, h)
        for n in CASES.DRAG_WINGS:
            r, v = ADA.wing_drag(W[n], CASES.WING_T, V, h), R['drag_%s_%d' % (n, j)]['d']
            I.put('drag', '%s, %s' % (W[n]['label'], at), 'Reynolds number', r['Re'], v['Comp_Re'][0])
            I.put('drag', '%s, %s' % (W[n]['label'], at), 'Drag coefficient', r['CD0'], v['Comp_CD'][0], FF=r['FF'])
        for n in CASES.DRAG_BODIES:
            b = CASES.BODIES[n]
            r, v = ADA.body_drag(b, V, h), R['drag_%s_%d' % (n, j)]['d']
            I.put('drag', '%s, %s' % (b['label'], at), 'Reynolds number', r['Re'], v['Comp_Re'][0])
            I.put('drag', '%s, %s' % (b['label'], at), 'Drag area', r['f'], v['Comp_f'][0], 'm^2', FF=r['FF'])

    for n in CASES.SKIN_WINGS:
        c, (m, cg), v = W[n], ADA.wing_skin(W[n], CASES.symmetric(CASES.WING_T)), _shell(R, 'half_' + n, CASES.SKIN)
        half, mac = c['y'][-1], ADA.planform(c)['MAC']
        I.put('skin', c['label'], 'Mass of one side', m, v['mass'], 'kg', accepted=v['ok'])
        I.put('skin', c['label'], 'CG along the chord', cg[0], v['cg'][0], 'm', mac, 'part of the MAC', v['ok'])
        I.put('skin', c['label'], 'CG along the span', cg[1], v['cg'][1], 'm', half, 'part of the half span', v['ok'])
        if any(c['z']):
            I.put('skin', c['label'], 'CG height', cg[2], v['cg'][2], 'm', mac, 'part of the MAC', v['ok'])
    for n, b in CASES.BODIES.items():
        (m, cg), v = ADA.body_skin(b), _shell(R, 'body_' + n, CASES.SKIN)
        I.put('skin', b['label'], 'Mass', m, v['mass'], 'kg', accepted=v['ok'])
        I.put('skin', b['label'], 'CG along the axis', cg[0], v['cg'][0], 'm', b['L'], 'part of the length', v['ok'])

    names = dict(Ixx='Roll', Iyy='Pitch', Izz='Yaw', Ixz='Product')
    for group, prefix in (('plate', 'thin_%s'), ('shell', 'wet_%s_t12')):
        for n in CASES.INERTIA_WINGS:
            k, v = ADA.wing_inertia(W[n]), _shell(R, prefix % n, (0.5 if group == 'plate' else 1.0) * CASES.SKIN)
            for q in ('Ixx', 'Iyy', 'Izz') + (('Ixz',) if any(W[n]['z']) and any(W[n]['x_le']) else ()):
                I.put(group, W[n]['label'], names[q], k[q], v['k'][q], 'm^2', accepted=v['ok'])
    for n, b in CASES.BODIES.items():
        k, v = ADA.body_inertia(b), _shell(R, 'body_' + n, CASES.SKIN)
        for q in ('Ixx', 'Iyy'):
            I.put('plate', b['label'], names[q], k[q], v['k'][q], 'm^2', accepted=v['ok'])

    _airfoils(I, R)
    _aircraft(I, R)

    for tc in CASES.FF_THICKNESSES:
        v = {e: R['ffw_%g' % (100 * tc)][e]['Comp_FFOut'][0] for e in WING_EQUATIONS}
        case = 'Wing, %g %% thick' % (100 * tc)
        I.put('factor', case, 'Form factor', ADA.wing_factor(tc), v[SAME['wing']], tc=tc)
        I.put('factors', case, 'Form factor', ADA.wing_factor(tc), np.mean(list(v.values())), tc=tc, each=v)
    for fr in CASES.FF_FINENESS:
        v = {e: R['ffb_%g' % fr][e]['Comp_FFOut'][0] for e in BODY_EQUATIONS}
        case, ours = 'Body, length / diameter %g' % fr, ADA.body_factor(_bodies_by_fineness(fr))
        I.put('factor', case, 'Form factor', ours, v[SAME['body']], fineness=fr)
        I.put('factors', case, 'Form factor', ours, np.mean(list(v.values())), fineness=fr, each=v)

    a = [R['template_%d' % k]['a'] for k in (0, 1)]
    I.put('hidden', 'Lift + cruise template', 'Wetted area', ADA.template_area(), a[1]['Total_Wet_Area'][0], 'm^2',
          accepted=abs(a[0]['Total_Wet_Area'][0] / a[1]['Total_Wet_Area'][0] - 1.0) <= SET.MEASURED, whole=a[1]['Total_Theo_Area'][0])
    return list(I)


def _airfoils(I, R):
    '''The base wing with each airfoil: area, drag, mass and CG of the skin, inertia.'''
    c = CASES.WING['base']
    half, mac = c['y'][-1], ADA.planform(c)['MAC']
    for code in AIRFOILS:
        tc, (V, h) = numbers(code)[2], CASES.FLIGHTS[0]
        whole, side = (_shell(R, '%s_%s' % (n, code), CASES.SKIN) for n in ('foil', 'foilhalf'))
        d, v = ADA.wing_drag(c, tc, V, h), R['foildrag_' + code]
        (m, cg), k = ADA.wing_skin(c, code), ADA.wing_inertia(c)
        for q, ours, theirs, unit, part, how, ok in (
                ('Wetted area', ADA.wing_wetted(c, tc), whole['area'], 'm^2', None, 'relative', whole['ok']),
                ('Form factor', d['FF'], v['f']['Comp_FFOut'][0], '', None, 'relative', True),
                ('Drag coefficient', d['CD0'], v['d']['Comp_CD'][0], '', None, 'relative', True),
                ('Mass of one side', m, side['mass'], 'kg', None, 'relative', side['ok']),
                ('CG along the chord', cg[0], side['cg'][0], 'm', mac, 'part of the MAC', side['ok']),
                ('CG along the span', cg[1], side['cg'][1], 'm', half, 'part of the half span', side['ok']),
                ('CG height', cg[2], side['cg'][2], 'm', mac, 'part of the MAC', side['ok']),
                ('Roll inertia', k['Ixx'], whole['k']['Ixx'], 'm^2', None, 'relative', whole['ok']),
                ('Pitch inertia', k['Iyy'], whole['k']['Iyy'], 'm^2', None, 'relative', whole['ok']),
                ('Yaw inertia', k['Izz'], whole['k']['Izz'], 'm^2', None, 'relative', whole['ok'])):
            I.put('airfoils', properties(code)['name'], q, ours, theirs, unit, part, how, ok, airfoil=code)


def _aircraft(I, R):
    '''The whole aircraft: OpenVSP counts when no part hides another and every part has its own mass.'''
    a, ours = CASES.APART, ADA.apart()
    # mass per area of every closed shell, in OpenVSP's order (the two sides of a wing are one shell, a pair of bodies two)
    per_area = [0.5 * a['areal_surface']] * len(a['surfaces'])
    for b in a['bodies'].values():
        per_area += [a['areal_body']] * (2 if b['y'] else 1)
    runs, ok = [], True
    for k in (0, 1):
        g, m = R['apart_%d' % k]['a'], R['apart_%d' % k]['m']
        if len(g['Theo_Area']) != len(per_area):
            raise RuntimeError('Stage 2: OpenVSP lists %d parts of the aircraft, not %d' % (len(g['Theo_Area']), len(per_area)))
        own = float(np.dot(per_area, g['Theo_Area'])) + sum(p[1] for p in a['points'])
        ok &= (abs(m['Total_Mass'][0] / own - 1.0) <= SET.MEASURED
               and abs(g['Total_Wet_Area'][0] / g['Total_Theo_Area'][0] - 1.0) <= SET.MEASURED)
        runs.append(m)
    c, f = runs
    ok &= all(abs(c['Total_' + q][0] / f['Total_' + q][0] - 1.0) <= 2.0 * SET.MEASURED for q in ('Mass', 'Ixx', 'Iyy', 'Izz'))
    mac = ADA.planform(a['surfaces']['wing']['case'])['MAC']
    case = 'Aircraft with parts that do not touch'
    I.put('aircraft', case, 'Mass', ours['W'], f['Total_Mass'][0], 'kg', accepted=ok)
    I.put('aircraft', case, 'CG along the length', ours['CG'][0], f['Total_CG'][0], 'm', mac, 'part of the MAC', ok)
    I.put('aircraft', case, 'CG height', ours['CG'][2], f['Total_CG'][2], 'm', mac, 'part of the MAC', ok)
    for q, name in (('Ixx', 'Roll inertia'), ('Iyy', 'Pitch inertia'), ('Izz', 'Yaw inertia')):
        I.put('aircraft', case, name, ours[q], f['Total_' + q][0], 'kg m^2', accepted=ok)
    I.put('aircraft', case, 'Product of inertia', ours['Ixz'], f['Total_Ixz'][0], 'kg m^2', f['Total_Iyy'][0], 'part of the pitch inertia', ok)


def verdict(item):
    '''(passed, [quantity above the limit]); passed is None without a limit or when OpenVSP's value does not count.'''
    if not item['limited'] or not item['accepted']:
        return None, []
    ok = abs(item['diff']) <= SET.LIMIT
    return ok, [] if ok else [item['quantity']]


def show(stage):
    '''Print the count of every group and everything above the limit or not accepted.'''
    for g, name in GROUPS.items():
        own = [i for i in stage['items'] if i['group'] == g]
        top = max(own, key=lambda i: abs(i['diff'] or 0.0))
        v = [verdict(i)[0] for i in own]
        print('%-46s %3d values   %s   largest %+.3f %% (%s, %s)' % (
            name, len(own), '%d pass, %d above 1 %%, %d not accepted' % (v.count(True), v.count(False), sum(not i['accepted'] for i in own))
            if own[0]['limited'] else 'no limit, %d within 1 %%' % sum(abs(i['diff']) <= SET.LIMIT for i in own),
            100 * top['diff'], top['case'], top['quantity']))
    for i in stage['items']:
        if verdict(i)[0] is False or not i['accepted']:
            print('  %s  %s, %s: ADAPTS %.6g, OpenVSP %.6g (%+.2f %%)' % ('ABOVE 1 %' if i['accepted'] else 'NOT ACCEPTED', i['case'],
                                                                       i['quantity'], i['adapts'], i['vsp'], 100 * i['diff']))


def run_stage(folder, names=None, say=print):
    '''The whole stage (names is not used). folder: for OpenVSP's files. raw: everything OpenVSP printed, so that compare can be repeated without it.'''
    openvsp = VspRun.version(os.path.join(folder, 'version'))      # (first: it stops here when OpenVSP is missing)
    S = scripts()

    def one(name):
        return VSP.values(VspRun.run(VSP.script(S[name]), os.path.join(folder, name), makes=()))
    with ThreadPoolExecutor(SET.WORKERS) as pool:
        R = dict(zip(S, pool.map(one, S)))
    say('  %d OpenVSP runs done' % len(S))
    return dict(stage=2, title='Drag, geometry, atmosphere and mass', date=datetime.date.today().isoformat(), openvsp=openvsp,
                settings=dict(measured=SET.MEASURED, limit=SET.LIMIT, meshes=VSP.MESHES, skin=CASES.SKIN, runs=len(S)), items=compare(R), raw=R)

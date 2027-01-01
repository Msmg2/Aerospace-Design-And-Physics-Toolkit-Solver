'''
Writes the OpenVSP script (vspscript, AngelScript) of a wing case: the same
planform and the same panels as ADAPTS, scaled to a given span.

sections(case, n)             the planform as OpenVSP wing sections
wing_script(case, n, m, span) the script text
run_lines(S, b, c, mach, ...) the lines that make the panels and run VSPAERO

What makes the two programs see the same wing:
* n spanwise strips and m chordwise panels are SectTess_U = strips + 1 and
  Tess_W = 2 m + 1, with every clustering factor 1 (uniform panels)
* ADAPTS varies the twist angle linearly along a section, OpenVSP joins the two
  end chords with straight lines: a twisted section is cut into one section per
  strip, each end with the angle ADAPTS uses there
* OpenVSP measures the span of a section along the panel (dihedral), and its
  sweep in the plane of the panel
* the thin set (camber surface, no thickness) and a wake that stays flat

Overview in VSPValidation.py.
'''
import numpy as np

import VspSettings as SET
from NacaSections import angles, numbers


def sections(case, n):
    '''
    [dict(strips, span, c0, c1, sweep, dihedral, twist)] from the root to the
    tip, in metres and degrees: span along the panel, twist at the outer end.
    '''
    y, c, x, z, t = (np.asarray(case[k], dtype=float) for k in ('y', 'c', 'x_le', 'z', 'twist'))
    out = []
    for i in range(y.size - 1):
        strips = n * (y[i + 1] - y[i]) / y[-1]
        if abs(strips - round(strips)) > 1e-9:
            raise ValueError('%s: %d strips do not divide at the section joint' % (case['name'], n))
        strips = int(round(strips))
        parts = strips if t[i + 1] != t[i] else 1          # one section per strip where the twist changes
        f = np.linspace(0.0, 1.0, parts + 1)
        cc, tt = c[i] + f * (c[i + 1] - c[i]), t[i] + f * (t[i + 1] - t[i])
        dy, dx, dz = ((v[i + 1] - v[i]) / parts for v in (y, x, z))
        for k in range(parts):
            out.append(dict(strips=strips // parts, span=np.hypot(dy, dz), c0=cc[k], c1=cc[k + 1],
                            sweep=np.degrees(np.arctan2(dx, np.hypot(dy, dz))),
                            dihedral=np.degrees(np.arctan2(dz, dy)), twist=tt[k + 1]))
    return out


def run_lines(S, b, c, mach, alphas=SET.ALPHAS, cg=(0.0, 0.0, 0.0), more=()):
    '''
    The script lines that make the panels and run VSPAERO at the angles alphas (first and
    last [deg]). S, b, c: reference area, span and chord; cg: the moment point; more: other
    settings [(kind, name, value)].
    '''
    def put(kind, name, value):
        return '    { array<%s> v = { %s }; Set%sAnalysisInput( an, "%s", v ); }' % (
            kind, value, {'int': 'Int', 'double': 'Double', 'string': 'String'}[kind], name)
    sets = [put('int', 'GeomSet', 'SET_NONE'), put('int', 'ThinGeomSet', 'SET_ALL')]
    lines = ['    string an = "VSPAEROComputeGeometry"; SetAnalysisInputDefaults( an );'] + sets
    lines += ['    ExecAnalysis( an );', '    an = "VSPAEROSweep"; SetAnalysisInputDefaults( an );'] + sets
    for name, value in (('RefFlag', 0), ('FixedWakeFlag', 1), ('NCPU', SET.THREADS), ('AlphaNpts', len(alphas))):
        lines.append(put('int', name, value))
    for name, value in (('Sref', S), ('bref', b), ('cref', c), ('Xcg', cg[0]), ('Zcg', cg[2]),
                        ('AlphaStart', alphas[0]), ('AlphaEnd', alphas[-1]), ('MachStart', mach),
                        ('MachEnd', mach), ('ForwardGMRESConvergenceFactor', SET.CONVERGENCE),
                        ('NonLinearConvergenceFactor', SET.CONVERGENCE)):
        lines.append(put('double', name, '%.12g' % value))
    lines += [put(*m) for m in more]
    return lines + [put('string', 'RedirectFile', '"case.log"'), '    ExecAnalysis( an );']


def wing_script(case, n, m, span, alphas=None):
    '''
    The script of a wing case with n strips on one side and m chordwise panels, scaled to
    the span (tip to tip). alphas: other angles than those of its airfoil [deg].
    '''
    y, c = np.asarray(case['y'], dtype=float), np.asarray(case['c'], dtype=float)
    k = span / (2.0 * y[-1])
    dy = np.diff(y)
    S = np.sum((c[:-1] + c[1:]) * dy)
    mac = 2.0 / S * np.sum(dy * (c[:-1] ** 2 + c[:-1] * c[1:] + c[1:] ** 2) / 3.0)
    parts = sections(case, n)
    L = ['void main()', '{', '    string g = AddGeom( "WING" );']
    L += ['    InsertXSec( g, 1, XS_FOUR_SERIES );'] * (len(parts) - 1) + ['    Update();']
    for i, s in enumerate(parts, 1):
        x = 'XSec_%d' % i
        L.append('    SetDriverGroup( g, %d, SPAN_WSECT_DRIVER, ROOTC_WSECT_DRIVER, TIPC_WSECT_DRIVER );' % i)
        for name, value in (('Span', k * s['span']), ('Root_Chord', k * s['c0']), ('Tip_Chord', k * s['c1']),
                            ('Sweep', s['sweep']), ('Sweep_Location', 0.0), ('Dihedral', s['dihedral']),
                            ('Twist', s['twist']), ('Twist_Location', 0.25), ('SectTess_U', s['strips'] + 1),
                            ('InCluster', 1.0), ('OutCluster', 1.0)):
            L.append('    SetParmVal( g, "%s", "%s", %.12g );' % (name, x, value))
        L.append('    Update();')
    for name, value in (('Tess_W', 2 * m + 1),):
        L.append('    SetParmVal( g, "%s", "Shape", %d );' % (name, value))
    for name in ('LECluster', 'TECluster'):
        L.append('    SetParmVal( g, "%s", "WingGeom", 1.0 );' % name)
    camber, where, thick = numbers(case['airfoil'])
    for i in range(len(parts) + 1):
        for name, value in (('ThickChord', thick), ('Camber', camber), ('CamberLoc', where or 0.4)):
            L.append('    SetParmVal( g, "%s", "XSecCurve_%d", %.12g );' % (name, i, value))
    L += ['    Update();', '    SetVSP3FileName( "case.vsp3" );']
    L += run_lines(k * k * S, span, k * mac, case['mach'], alphas or angles(case['airfoil']))
    L += ['    while ( GetNumTotalErrors() > 0 ) { ErrorObj e = PopLastError(); Print( "ERROR " + e.GetErrorString() ); }',
          '}']
    return '\n'.join(L) + '\n'

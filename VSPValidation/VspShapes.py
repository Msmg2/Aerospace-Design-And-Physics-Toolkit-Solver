'''
OpenVSP scripts of Stage 2: shapes, and the tools that measure them.

wing(case, tc, mesh, ...)     script lines that add a wing with a NACA section
body(b, mesh, ...)            the same for a body of revolution, ADAPTS's exact shape
point(m, x, y, z)             a point mass
areas(tag), masses(tag)       the Comp Geom and Mass Properties tools
drag(tag, ...)                the Parasite Drag tool (drag_setup before it)
script(lines)                 the whole script
values(text)                  {tag: {result: [numbers]}} from what it prints

Things to know about these tools
* A body is a row of circles joined by straight lines. Every section position needs
  an Update() of its own, or OpenVSP limits it to the old place of its neighbour.
* Shells: OpenVSP weighs both faces of an open shell (a wing without tip caps, a body
  without an end cap) when it is alone, but one face next to other parts. A single
  shape is weighed alone, and its factor, 1 or 2, is found from its own area; the
  parts of an aircraft are closed.
* Of its friction equations only 'Schlichting Avg Roughness w Flow Correction' depends
  on the Mach number. For a smooth surface it is ADAPTS's equation.

Overview in VSPValidation.py.
'''
import os
import re
import sys

import numpy as np

import VspSettings as SET
from VspScript import sections

sys.path.insert(0, os.path.join(SET.MAIN, 'Design'))
from WeightEstimate import FuselageRadius                  # noqa: E402

MESHES = ((81, 12), (161, 24))                             # (points around a section, sections of a body's nose): coarse, fine
LIBRARY = '''
void show( string tag, string id, string wanted )
{
    array<string> @n = GetAllDataNames( id );
    for ( int i = 0; i < int( n.size() ); i++ )
    {
        if ( wanted.findFirst( "|" + n[i] + "|" ) < 0 ) continue;
        int t = GetResultsType( id, n[i] );
        string o = "VAL " + tag + " " + n[i] + " =";
        if ( t == DOUBLE_DATA )
        {
            array<double> @v = GetDoubleResults( id, n[i], 0 );
            for ( int k = 0; k < int( v.size() ); k++ ) o += " " + formatFloat( v[k], "", 0, 12 );
        }
        else if ( t == VEC3D_DATA )
        {
            array<vec3d> @v = GetVec3dResults( id, n[i], 0 );
            for ( int k = 0; k < int( v.size() ); k++ )
                o += " " + formatFloat( v[k].x(), "", 0, 12 ) + " " + formatFloat( v[k].y(), "", 0, 12 ) + " " + formatFloat( v[k].z(), "", 0, 12 );
        }
        Print( o );
    }
}
void seti( string a, string n, int x ) { array<int> v = { x }; SetIntAnalysisInput( a, n, v ); }
void setd( string a, string n, double x ) { array<double> v = { x }; SetDoubleAnalysisInput( a, n, v ); }
'''


def _put(g, group, **values):
    return ['    SetParmVal( %s, "%s", "%s", %.12g );' % (g, k, group, v) for k, v in values.items()]


def wing(case, tc, mesh=MESHES[-1], g='w', x=0.0, y=0.0, z=0.0, rx=0.0, pair=True, caps=False, area=None, line=(0.0, 0.4)):
    '''Script lines of a wing case with a NACA section: thickness tc, line = its camber and where that is. pair: both sides; caps: flat tips;
    area: skin [kg/m^2].'''
    around, _ = mesh
    parts = sections(case, 10)
    L = ['    string %s = AddGeom( "WING" );' % g]
    L += ['    InsertXSec( %s, 1, XS_FOUR_SERIES );' % g] * (len(parts) - 1) + ['    Update();']
    for i, s in enumerate(parts, 1):
        L.append('    SetDriverGroup( %s, %d, SPAN_WSECT_DRIVER, ROOTC_WSECT_DRIVER, TIPC_WSECT_DRIVER );' % (g, i))
        L += _put(g, 'XSec_%d' % i, Span=s['span'], Root_Chord=s['c0'], Tip_Chord=s['c1'], Sweep=s['sweep'], Sweep_Location=0.0,
                  Dihedral=s['dihedral'], Twist=0.0, SectTess_U=max(2, (around - 1) // 8 * s['strips'] // 10 + 1))
        L.append('    Update();')
    for i in range(len(parts) + 1):
        L += _put(g, 'XSecCurve_%d' % i, ThickChord=tc, Camber=line[0], CamberLoc=line[1] or 0.4)
    L += _put(g, 'Shape', Tess_W=around) + _put(g, 'EndCap', CapUMinOption=float(caps), CapUMaxOption=float(caps))
    if not pair:
        L += _put(g, 'Sym', Sym_Planar_Flag=0)
    return L + _place(g, x, y, z, rx) + _skin(g, area) + ['    Update();']


def body(b, mesh=MESHES[-1], g='b', x=0.0, y=0.0, z=0.0, area=None):
    '''Script lines of a body of revolution (the keys of an ADAPTS body); a second one mirrored when y is not 0.'''
    around, n_nose = mesh
    n_nose = n_nose if b['nose'] == 'parabolic' else 1
    xs = list(b['Ln'] * (1.0 - np.cos(np.linspace(0.0, 0.5 * np.pi, n_nose + 1)))) if n_nose > 1 else [0.0, b['Ln']]
    xs += [b['L'] - b['Lt']] if b['L'] - b['Lt'] > b['Ln'] + 1e-9 else []
    xs += [b['L']]
    r = FuselageRadius(np.array(xs), b['L'], b['D'], b['Ln'], b['Lt'], b['lmb_t'], b['nose'])[0]
    r[-1] = 0.5 * b['D'] * b['lmb_t']
    last = len(xs) - 1
    s = '%s_surf' % g
    L = ['    string %s = AddGeom( "FUSELAGE" ); Update();' % g] + _put(g, 'Design', Length=b['L'])
    L += ['    string %s = GetXSecSurf( %s, 0 );' % (s, g)]
    more = last + 1 - 5                                    # (a new fuselage has five sections)
    L += ['    InsertXSec( %s, 2, XS_CIRCLE );' % g] * more + ['    CutXSec( %s, 2 );' % g] * -more + ['    Update();']
    for i in range(1, last + 1):
        if r[i] > 0.0:
            L += ['    ChangeXSecShape( %s, %d, XS_CIRCLE ); Update();' % (s, i)]
            L += _put(g, 'XSecCurve_%d' % i, Circle_Diameter=2.0 * r[i])
        else:
            L += ['    ChangeXSecShape( %s, %d, XS_POINT ); Update();' % (s, i)]
    for i in range(1, last + 1):
        L += _put(g, 'XSec_%d' % i, XLocPercent=xs[i] / b['L']) + ['    Update();']
    for i in range(last + 1):
        L += _put(g, 'XSec_%d' % i, SectTess_U=4)
    L += ['    ClearSkinning( %s );' % g] + _put(g, 'Shape', Tess_W=around)
    if y:
        L += _put(g, 'Sym', Sym_Planar_Flag=2)             # SYM_XZ
    return L + _place(g, x, y, z, 0.0) + _skin(g, area) + ['    Update();']


def _place(g, x, y, z, rx):
    return _put(g, 'XForm', X_Rel_Location=x, Y_Rel_Location=y, Z_Rel_Location=z, X_Rel_Rotation=rx)


def _skin(g, area):
    return _put(g, 'Mass_Props', Density=0.0, Shell_Flag=1, Mass_Area=area) if area is not None else []


def point(m, x, y, z, g):
    '''Script lines of a point mass [kg].'''
    return ['    string %s = AddGeom( "BLANK" );' % g] + _place(g, x, y, z, 0.0) + _put(g, 'Mass_Props', PointMass=m) + ['    Update();']


def areas(tag):
    '''The Comp Geom tool: area and volume of the surface, whole (Theo) and outside the other parts (Wet).'''
    return ['    { string a = "CompGeom"; SetAnalysisInputDefaults( a ); show( "%s", ExecAnalysis( a ), "|Total_Theo_Area|Total_Wet_Area|" ); }'
            % tag]


def masses(tag):
    '''The Mass Properties tool.'''
    return ['    { string a = "MassProp"; SetAnalysisInputDefaults( a ); seti( a, "NumMassSlices", 50 ); show( "%s", ExecAnalysis( a ), '
            '"|Total_Mass|Total_CG|Total_Ixx|Total_Iyy|Total_Izz|Total_Ixz|" ); }' % tag]


def drag_setup(S):
    '''The Parasite Drag tool in SI units, with ADAPTS's friction equation. S: reference area [m^2].'''
    return ['    string d = "ParasiteDrag"; SetAnalysisInputDefaults( d );'] + [
        '    seti( d, "%s", %s );' % kv for kv in (
            ('GeomSet', 'SET_ALL'), ('LengthUnit', 'LEN_M'), ('AltLengthUnit', 'PD_UNITS_METRIC'), ('VelocityUnit', 'V_UNIT_M_S'),
            ('TempUnit', 'TEMP_UNIT_K'), ('PresUnit', 'PRES_UNIT_PA'), ('RefFlag', '0'), ('LamCfEqnChoice', 'CF_LAM_BLASIUS'),
            ('TurbCfEqnChoice', 'CF_TURB_ROUGHNESS_SCHLICHTING_AVG_FLOW_CORRECTION'))] + ['    setd( d, "Sref", %.12g );' % S]


DRAG = '|Comp_CD|Comp_Cf|Comp_Re|Comp_Swet|Comp_f|Comp_FFOut|Comp_Lref|FC_Mach|FC_Pres|FC_Rho|FC_Temp|'


def drag(tag, V=None, h=None, Re_L=None, M=None):
    '''One run of the Parasite Drag tool: at a speed and altitude of the standard atmosphere, or at a Reynolds number per metre and a Mach number.'''
    if V is not None:
        L = ['    seti( d, "FreestreamPropChoice", ATMOS_TYPE_US_STANDARD_1976 );', '    setd( d, "Vinf", %.12g );' % V,
             '    setd( d, "Altitude", %.12g );' % h]
    else:
        L = ['    seti( d, "FreestreamPropChoice", ATMOS_TYPE_MANUAL_RE_L );', '    setd( d, "Re_L", %.12g );' % Re_L,
             '    setd( d, "Mach", %.12g );' % M]
    return L + ['    show( "%s", ExecAnalysis( d ), "%s" );' % (tag, DRAG)]


def form_factor(g, kind, value, equation='MANUAL'):
    '''Sets the form factor of a part: a typed value, or one of OpenVSP's equations. kind: 'wing' or 'body'.'''
    group = 'ParasiteDragProps'
    name = 'FFWingEqnType' if kind == 'wing' else 'FFBodyEqnType'
    return ['    SetParmVal( %s, "%s", "%s", FF_%s_%s );' % (g, name, group, kind[0].upper(), equation)] + _put(
        g, group, FFUser=value) + ['    Update();']


def laminar(g, part):
    '''Sets the laminar part of the surface, 0 to 1.'''
    return _put(g, 'ParasiteDragProps', PercLam=100.0 * part) + ['    Update();']


def script(lines):
    '''The whole script.'''
    return LIBRARY + '\n'.join(['void main()', '{'] + lines + [
        '    while ( GetNumTotalErrors() > 0 ) { ErrorObj e = PopLastError(); Print( "ERROR " + e.GetErrorString() ); }', '}']) + '\n'


def values(text):
    '''{tag: {result: [numbers]}} of the printed results.'''
    out = {}
    for tag, key, numbers in re.findall(r'VAL (\S+) (\S+) =([^\n]*)', text):
        out.setdefault(tag, {})[key] = [float(v) for v in numbers.split()]
    return out

'''
A propeller or rotor of RotorCases.py in OpenVSP and VSPAERO.

script(case, ...)      the OpenVSP script
memory(...)            what a run needs [GB]
numbers(folder, ...)   thrust, power and the loads along the blade, from VSPAERO's files
one(job)               a run and its numbers; job: dict(case, folder, and options of script)
moves(run)             how much its wake still moves
settle(runs)           the result that counts, from the runs of a case (rules in VspSettings.py)

What makes the two programs see the same blade:
* chord, pitch and radius at the root and at the tip, with straight lines between them (OpenVSP's
  propeller has curves for them); the blade turns about its quarter chord, which lies on a radius
* the camber is given through the design lift coefficient, which OpenVSP turns into it; the script
  measures the factor
* strips: Tess_U = strips + 1 for the whole blade (the setting of its sections does nothing)
* the thin set (camber surface, no thickness), and forces without VSPAERO's friction

VSPAERO's two ways to turn a rotor:
* steady: the blades stand still and the air turns. Its wake moves along the axis with the velocity
  it causes, but keeps its radius: it does not contract
* turning: the blades move step by step, and the wake is free. Used in RotorTrials.py only

Overview in VSPValidation.py.
'''
import math
import os

import numpy as np

import VspRun
import VspSettings as SET
from NacaSections import numbers as section
from RotorCases import BLADES, RHO

STEADY, TURNING = 2, 1                                     # OpenVSP's names: pseudo steady, unsteady


def script(case, D, strips, panels=SET.ROTOR_PANELS, nodes=SET.ROTOR_NODES[0], iterations=10, steps=0, turns=0, threads=SET.THREADS):
    '''
    D: diameter in model units (the speed is scaled with it, the turning speed is that of the blade).
    steps, turns: a run with turning blades, steps per turn; 0: the steady mode with nodes and iterations of the wake.
    '''
    b = BLADES[case['blade']]
    k, x0 = 0.5 * D / b['R'], b['rcut'] / b['R']
    camber, where, thick = section(case['airfoil'])
    L = ['void main()', '{', '    string p = AddGeom( "PROP" );', '    CutXSec( p, 1 ); Update();', '    string s = GetXSecSurf( p, 0 );',
         '    ChangeXSecShape( s, 0, XS_FOUR_SERIES ); ChangeXSecShape( s, 1, XS_FOUR_SERIES );', '    Update();']

    def put(name, group, value):
        L.append('    SetParmVal( p, "%s", "%s", %.12g );' % (name, group, value))

    def curve(kind, root, tip):
        L.append('    { array<double> r = { %.12g, 1.0 }; array<double> v = { %s, %s }; SetPCurve( p, %s, r, v, LINEAR ); }' % (x0, root, tip, kind))
    for name, value in (('NumBlade', b['N']), ('Diameter', D), ('UseBeta34Flag', 0), ('Feather', 0), ('ConstructXoC', 0.25),
                        ('FeatherAxisXoC', 0.25), ('LECluster', 1), ('TECluster', 1), ('InCluster', 1), ('OutCluster', 1)):
        put(name, 'Design', value)
    put('RadiusFrac', 'XSec_0', x0)
    put('RadiusFrac', 'XSec_1', 1.0)
    curve('PROP_CHORD', *('%.12g' % (c / b['R']) for c in (b['c'], b['c'] * b['tap'])))
    curve('PROP_TWIST', *('%.12g' % t for t in (case['pitch'], case['pitch'] + b['twist'])))
    curve('PROP_THICK', *['%.12g' % thick] * 2)
    curve('PROP_CLI', '0.1', '0.1')
    for i in (0, 1):
        put('CamberLoc', 'XSecCurve_%d' % i, where or 0.4)
    put('Tess_U', 'Shape', strips + 1)
    put('Tess_W', 'Shape', 2 * panels + 1)
    L.append('    Update();')
    L.append('    double q = 0.1 * %.12g / GetParmVal( p, "Camber", "XSecCurve_0" );' % camber)
    curve('PROP_CLI', 'q', 'q')
    L.append('    Update();')
    L.append('    Print( "BLADE " + GetParmVal( p, "Camber", "XSecCurve_0" ) + " " + GetParmVal( p, "Camber", "XSecCurve_1" ) + " " + '
             'GetParmVal( p, "CamberLoc", "XSecCurve_1" ) + " " + GetParmVal( p, "ThickChord", "XSecCurve_1" ) + " " + '
             'GetParmVal( p, "Tess_U", "Shape" ) + " " + GetParmVal( p, "Tess_W", "Shape" ) );')
    L.append('    SetVSP3FileName( "case.vsp3" ); Update();')
    L.append('    SetParmVal( FindParm( FindUnsteadyGroup( 0 ), "RPM", "UnsteadyGroup" ), %.12g );' % b['rpm'])

    def give(kind, name, value):
        L.append('    { array<%s> v = { %s }; Set%sAnalysisInput( an, "%s", v ); }' % (kind, value, kind.capitalize(), name))

    def sets():
        give('int', 'GeomSet', 'SET_NONE')
        give('int', 'ThinGeomSet', 'SET_ALL')
    L.append('    string an = "VSPAEROComputeGeometry"; SetAnalysisInputDefaults( an );')
    sets()
    L.append('    ExecAnalysis( an ); an = "VSPAEROSweep"; SetAnalysisInputDefaults( an );')
    sets()
    whole = [('RefFlag', 0), ('NCPU', threads), ('AlphaNpts', 1), ('PropBladesMode', TURNING if steps else STEADY), ('NumWakeNodes', nodes), ('ManualVrefFlag', 1)]
    whole += [('AutoTimeStepFlag', 0), ('NumTimeSteps', steps * turns)] if steps else [('WakeNumIter', iterations)]
    real = [('Sref', D * D), ('bref', D), ('cref', D), ('AlphaStart', 0), ('AlphaEnd', 0), ('MachStart', 1e-4), ('MachEnd', 1e-4), ('Machref', 1e-3),
            ('Vinf', case['V'] * k), ('Vref', b['rpm'] / 60.0 * math.pi * D), ('Rho', RHO), ('ForwardGMRESConvergenceFactor', SET.CONVERGENCE),
            ('NonLinearConvergenceFactor', SET.CONVERGENCE)] + ([('TimeStepSize', 60.0 / b['rpm'] / steps)] if steps else [])
    for name, value in whole:
        give('int', name, '%d' % value)
    for name, value in real:
        give('double', name, '%.12g' % value)
    give('string', 'RedirectFile', '"case.log"')
    L += ['    ExecAnalysis( an );', '    while ( GetNumTotalErrors() > 0 ) { ErrorObj e = PopLastError(); Print( "ERROR " + e.GetErrorString() ); }', '}']
    return '\n'.join(L) + '\n'


def memory(strips, nodes):
    '''[GB], a little more than measured: 0.35 with 12 strips and 64 nodes, 1.2 with 24 and 64, 3.2 with 24 and 128'''
    return 0.4 * (strips * nodes / 768.0) ** 1.6


def numbers(folder, case, D, loads=True):
    '''
    dict(kT, kP, history: kT and kP of every wake iteration or step, x, dkT: thrust along the blade, d kT / d(r / R)).
    Forces of the vortices only (VSPAERO's friction is left out). loads=False: without x and dkT (turning blades,
    whose load file is another one).
    '''
    b = BLADES[case['blade']]
    n = b['rpm'] / 60.0
    with open(os.path.join(folder, 'case.rotor.1')) as f:
        rows = [t for t in (ln.split() for ln in f) if len(t) == 22 and t[0][0].isdigit()]
    T, P = (np.array([float(t[i]) for t in rows]) for i in (5, 8))      # the columns Thrusti, Poweri
    kT, kP = T / (RHO * n ** 2 * D ** 4), P / (RHO * n ** 3 * D ** 5)
    out = dict(kT=float(kT[-1]), kP=float(kP[-1]), history=[kT.tolist(), kP.tolist()])
    if not loads:
        return out
    s = VspRun.raw_strips(folder)[-1]
    blade = s['VortexSheet'] == 1
    x = np.hypot(s['Yavg'], s['Zavg'])[blade] / (0.5 * D)
    q = 0.5 * RHO * (n * math.pi * D) ** 2 * s['dArea'][blade]
    width = (1.0 - b['rcut'] / b['R']) / x.size
    return dict(out, x=x.tolist(), dkT=(-b['N'] * s['Cxi'][blade] * q / (RHO * n ** 2 * D ** 4) / width).tolist())


def one(job):
    '''the numbers of a run (or its error), with the options it was made with'''
    job = dict(job)
    case, folder = job.pop('case'), job.pop('folder')
    try:
        out = VspRun.run(script(case, **job), folder, makes=('case.rotor.1', 'case.lod'), timeout=SET.ROTOR_TIMEOUT,
                         memory=memory(job['strips'], job.get('nodes', SET.ROTOR_NODES[0])))
        built = [float(v) for v in out.split('BLADE')[1].split()[:6]]
        want = section(case['airfoil'])
        if abs(built[0] - want[0]) > 1e-6 or abs(built[1] - want[0]) > 1e-6 or abs(built[3] - want[2]) > 1e-9 or built[4:] != [job['strips'] + 1, 2 * job.get('panels', SET.ROTOR_PANELS) + 1]:
            raise RuntimeError('OpenVSP built another blade: %s' % built)
        return dict(job, **numbers(folder, case, job['D'], loads=not job.get('steps')))
    except Exception as e:                                 # one failed run must not stop the others
        return dict(job, error='%s: %s' % (type(e).__name__, str(e)[:200]))


def moves(r):
    '''how much the last iteration of the wake still changed the thrust of a run (relative)'''
    return abs(r['history'][0][-1] / r['history'][0][-2] - 1.0)


def settle(runs):
    '''
    (result, why): result: dict(kT, kP, x, dkT, coarse, strips, wake: what more strips and the longer wake change, sizes,
    still: the two rules) of the runs [small size, large size (coarse), many strips, long wake], None where a rule is not met.
    '''
    bad = [r['error'] for r in runs if 'error' in r]
    if bad:
        return None, bad[0]
    a, b, c, w = runs
    sizes = abs(a['kT'] / b['kT'] - 1.0)
    still = max(map(moves, (b, c, w)))
    f = c['strips'] / (c['strips'] - b['strips'])          # to infinitely many strips: the error falls as 1 / strips
    strips, wake = ({q: k * (r[q] - b[q]) for q in ('kT', 'kP')} for r, k in ((c, f), (w, 1.0)))
    out = dict(sizes=sizes, still=still, coarse=[b['kT'], b['kP']], strips=strips, wake=wake, x=c['x'],
               dkT=[v * (1.0 + (strips['kT'] + wake['kT'] - c['kT'] + b['kT']) / c['kT']) for v in c['dkT']])      # (along the blade: many strips, brought to the final thrust)
    out.update({q: b[q] + strips[q] + wake[q] for q in ('kT', 'kP')})
    why = 'two sizes %.2f %% apart' % (100 * sizes) if sizes > SET.ROTOR_SETTLED else 'wake still moving, %.2f %%' % (100 * still) if still > SET.ROTOR_STILL else ''
    return (None if why else out), why

'''
The same cases in ADAPTS, through its own functions (nothing is copied here).

wing_numbers(case, n, m, spacing)   the vortex lattice with n x m panels
other_methods(case)                 lift slope of the other linear wing methods
airfoil(case)                       the section: slope 2 pi, and the zero-lift angle,
                                    Cm0 and thickness of the case's airfoil
same_panels()                       with same_panels(): wings that differ in the airfoil only are solved faster

Overview in VSPValidation.py.
'''
import contextlib
import os
import sys
import warnings

import numpy as np

import VspSettings as SET

sys.path.insert(0, os.path.join(SET.MAIN, 'Aerodynamics'))
import Aerodynamics as AE                                  # noqa: E402
from Wing import VortexLattice                             # noqa: E402

from NacaSections import angles, properties                # noqa: E402


def airfoil(case):
    '''the airfoil of a case as ADAPTS takes it'''
    q = properties(case['airfoil'])
    return AE.Airfoil(a0=2.0 * np.pi, alpha_L0=q['alpha_L0'], Cm0=q['Cm0'], tc=q['tc'], name=q['name'])


def _solve(case, method, **options):
    p = AE.Planform(case['y'], case['c'], case['x_le'], case['z'], case['twist'])
    with warnings.catch_warnings():                        # (the lifting line warns that it ignores sweep)
        warnings.simplefilter('ignore')
        return p, AE.PLANFORM_METHODS[method](p, airfoil=airfoil(case), M=case['mach'], **options)


def wing_numbers(case, n, m, spacing='uniform'):
    '''The vortex lattice of ADAPTS in the same terms as VspRun.wing_numbers (CDi: one value, Trefftz plane).'''
    p, r = _solve(case, 'vlm', n_span=n, n_chord=m, spacing=spacing)
    a = np.radians(angles(case['airfoil'])[-1])
    c0, c1, c2 = r['CDi_coef']
    return dict(CL0=float(r['CL0']), CLa=float(r['CLa']), x_ac=float(r['x_ac'] / p['MAC']), Cm_ac=float(r['Cm_ac']),
                CL2=float(r['CL0'] + r['CLa'] * a), CDi=float(c0 + c1 * a + c2 * a * a), e=float(r['e']),
                y=r['y'].tolist(), c=r['c'].tolist(), cl0=r['cl0'].tolist(), cla=r['cla'].tolist())


@contextlib.contextmanager
def same_panels(memory=150e6):
    '''
    The velocities the vortices of a wing cause on each other depend on its panels, not on its
    airfoil, and take nine tenths of the time. In here ADAPTS's own function calculates them
    once for surfaces of the same shape. The results are the same. memory: what is kept at most [bytes].
    '''
    plain, kept = VortexLattice._segment, {}

    def once(P, A, B, tol):
        key = P.tobytes(), A.tobytes(), B.tobytes(), tol
        if key not in kept:
            v = plain(P, A, B, tol)
            while kept and sum(k.nbytes for k in kept.values()) + v.nbytes > memory:
                kept.pop(next(iter(kept)))                 # (the oldest)
            kept[key] = v
        return kept[key]
    VortexLattice._segment = once
    try:
        yield
    finally:
        VortexLattice._segment = plain


def other_methods(case):
    '''{method: lift slope per rad} of the lifting line and the semi-empirical method'''
    return {m: float(_solve(case, m)[1]['CLa']) for m in ('lifting_line', 'semi_empirical')}


def geometry(case, n):
    '''Strip centres of the case as defined: y, z of the section, chord and trailing edge [m] (n strips, uniform).'''
    y = np.asarray(case['y'], dtype=float)
    ym = (np.arange(n) + 0.5) * y[-1] / n
    c, x, z = (np.interp(ym, y, case[k]) for k in ('c', 'x_le', 'z'))
    return dict(y=ym, c=c, x_te=x + c, z=z)

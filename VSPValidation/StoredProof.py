'''
Do the checks of StoredCheck.py notice a mistake? Each entry of MISTAKES is built into ADAPTS
for a moment, the checks of the stage it belongs to are run, and it is taken out again.

swapped(old, new)    with swapped(f, g): every module of ADAPTS that knows the function f uses g
run(groups, say)     [dict(what, stage, real, caught: the names of the checks that fail)]; groups: the
                     checks without a mistake, which have to pass

The files of ADAPTS are not touched: only the running program is changed.

Overview in VSPValidation.py.
'''
import contextlib
import os
import sys

import AdaptsAircraft                                      # (puts the folders of ADAPTS on the path)
import StoredCheck
import VspSettings as SET
from Aerodynamics import ISA, ParasiteDrag
from DynamicAnalysis.StateSpace import lateral_matrices
from Geometry import body_wetted_area
from Inertia import _nelson
from Rotor.BladeElements import _tip_loss
from StabilityCharts.ControlEffectiveness import flap_effectiveness
from StabilityCharts.Downwash import downwash_gradient, fin_sidewash
from StabilityCharts.WingLateral import aileron_yaw_factor, roll_damping
from Wing.VortexLattice import _vortex_lattice


def _swap_inertia(*a):
    k = _nelson(*a)
    return dict(k, Ixx=k['Izz'], Izz=k['Ixx'])


def _dense_air(h):
    T, p, rho, mu, a = ISA(h)
    return T, p, 1.02 * rho, mu, a


# (what, stage, whether ADAPTS really had it, the function, what it is replaced by)
MISTAKES = (
    ('The lattice forgets the Mach number', 1, False, _vortex_lattice, lambda *a, **k: _vortex_lattice(*a, **dict(k, M=0.0))),
    ('The air is 2 % too dense', 2, False, ISA, _dense_air),
    ('The friction forgets the Mach number', 2, False, ParasiteDrag, lambda *a, **k: ParasiteDrag(*a, **dict(k, M=0.0))),
    ('The wetted area of bodies is 2 % too large', 2, False, body_wetted_area, lambda *a, **k: 1.02 * body_wetted_area(*a, **k)),
    ('Roll and yaw inertia are exchanged', 2, False, _nelson, _swap_inertia),
    ('The downwash is 10 % too small', 3, False, downwash_gradient, lambda *a, **k: 0.9 * downwash_gradient(*a, **k)),
    ('The roll damping is 1 % too large', 3, False, roll_damping, lambda *a, **k: 1.01 * roll_damping(*a, **k)),
    ('The fin counts 1 % too much', 3, False, fin_sidewash, lambda *a, **k: 1.01 * fin_sidewash(*a, **k)),
    ('The yaw of the ailerons is twice too large (STAB-6)', 4, True, aileron_yaw_factor, lambda *a, **k: 2.0 * aileron_yaw_factor(*a, **k)),
    ('The flap chart is read 3 % too low (STAB-7)', 4, True, flap_effectiveness, lambda *a, **k: 0.97 * flap_effectiveness(*a, **k)),
    ('The modes forget the product of inertia', 5, False, lateral_matrices, lambda d, u0, g, I, *a, **k: lateral_matrices(d, u0, g, dict(I, Ixz=0.0), *a, **k)),
    ('The tip loss counts every blade twice', 6, False, _tip_loss, lambda N, *a, **k: _tip_loss(2 * N, *a, **k)),
)


@contextlib.contextmanager
def swapped(old, new):
    '''A function is known by several modules (from ... import ...) and by their tables of methods.'''
    places = []
    for module in list(sys.modules.values()):
        file = getattr(module, '__file__', None)
        if not file or not os.path.abspath(file).startswith(SET.MAIN) or module.__name__ == __name__:
            continue
        names = vars(module)
        for d in [names] + [v for k, v in list(names.items()) if isinstance(v, dict) and not k.startswith('__')]:
            places += [(d, k) for k, v in list(d.items()) if v is old]
    if not places:
        raise RuntimeError('%s was not found' % old)
    AdaptsAircraft._solved.cache_clear()                   # (the wings that are solved already)
    try:
        for d, k in places:
            d[k] = new
        yield
    finally:
        for d, k in places:
            d[k] = old
        AdaptsAircraft._solved.cache_clear()


def run(groups, say=print):
    before = {c['name']: c['passed'] for g in groups for c in StoredCheck.checks(g)}
    out = []
    for what, stage, real, old, new in MISTAKES:
        with swapped(old, new):
            now = [c for g in StoredCheck.groups((stage,)) for c in StoredCheck.checks(g)]
        caught = [c['name'] for c in now if before[c['name']] and not c['passed']]
        say('  %-55s %s' % (what, 'caught by %d checks' % len(caught) if caught else 'NOT CAUGHT'))
        out.append(dict(what=what, stage=stage, real=real, checks=len(now), caught=caught))
    return out

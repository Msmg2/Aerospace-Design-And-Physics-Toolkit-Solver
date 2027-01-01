'''
Design mode by model name, and trim.

Design      runs the model chosen by its key in DESIGN_MODELS (ModelNames.py)
DesignTrim  the collective that gives a required thrust

Overview in Aerodynamics.py, section 5.
'''
import warnings
import numpy as np

from Rotor.ModelNames import DESIGN_MODELS
from Rotor.UniformInflow import UniformInflow
from Rotor.BEMT import NonUniformInflow
from Rotor.MomentumProfile import MomentumProfile
from Rotor.WorkInProgress import WorkInProgress


# ------------------------------------------------------------------------------
# Design mode (axial flow)
# ------------------------------------------------------------------------------
def Design(model, W, theta, n, N, airfoil, c, twist, tap, R, rcut, **kw):
    '''Design mode with the model chosen by name (see DESIGN_MODELS).'''
    if model == 'uniform':
        return UniformInflow(W, theta, n, N, airfoil, c, twist, tap, R, rcut, **kw)
    if model in ('bemt', 'bemt_tip'):
        return NonUniformInflow(W, theta, n, N, airfoil, c, twist, tap, R, rcut,
                                param=1 if model == 'bemt' else 2, **kw)
    if model == 'momentum':
        return MomentumProfile(W, theta, n, N, airfoil, c, twist, tap, R, rcut, **kw)
    if model == 'wip':
        return WorkInProgress(W, theta, n, N, airfoil, c, twist, tap, R, rcut, **kw)
    raise ValueError('Design: model must be one of %s' % sorted(DESIGN_MODELS))


def DesignTrim(T_req, model, W, n, N, airfoil, c, twist, tap, R, rcut,
               theta_bounds=(-10.0, 45.0), verbose=False, **kw):
    '''
    Collective (at the root cutout) that gives the thrust T_req [N], found by
    scanning theta_bounds in 2 deg steps (both bounds included) and refining
    the first crossing by bisection. Raises ValueError if the rotor cannot
    reach T_req (stall), or if T_req is already exceeded at the lowest
    collective (lower theta_bounds[0] then).

    Returns the Design results at the trimmed collective.
    '''
    def thrust(theta):
        return Design(model, W, theta, n, N, airfoil, c, twist, tap, R, rcut, **kw)['T']

    lo_b, hi_b = float(theta_bounds[0]), float(theta_bounds[1])
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        grid = np.append(np.arange(lo_b, hi_b - 1e-9, 2.0), hi_b)
        T_grid = np.array([thrust(th) for th in grid])
        above = np.nonzero(T_grid >= T_req)[0]
        if above.size == 0:
            i = int(np.argmax(T_grid))
            raise ValueError('DesignTrim: the rotor cannot produce T = %.2f N between '
                             '%g and %g deg collective (max %.2f N at %g deg)'
                             % (T_req, lo_b, hi_b, T_grid[i], grid[i]))
        if above[0] == 0:
            raise ValueError('DesignTrim: T = %.2f N is already exceeded at the lowest collective, '
                             '%g deg (T = %.2f N there); lower the lower bound of theta_bounds'
                             % (T_req, lo_b, T_grid[0]))
        lo, hi = grid[above[0] - 1], grid[above[0]]
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if thrust(mid) < T_req:
                lo = mid
            else:
                hi = mid
    return Design(model, W, 0.5 * (lo + hi), n, N, airfoil, c, twist, tap, R, rcut,
                  verbose=verbose, **kw)

'''
Design mode, model 'wip': WORK IN PROGRESS, the place for your own rotor
model. Until it is written it runs MomentumProfile (MomentumProfile.py) and
labels its results 'wip'.

To write it: compute the radial loads (phi, alpha, Cl, Cd, dCT, dCQ) with the
helpers in BladeElements.py and return
    _design_results(..., loads=(phi, alpha, Cl, Cd, dCT, dCQ))
like MomentumProfile.py does. Design (DesignMode.py) already calls it.
'''
from Rotor.MomentumProfile import MomentumProfile


# ------------------------------------------------------------------------------
# Design mode (axial flow)
# ------------------------------------------------------------------------------
def WorkInProgress(W, theta, n, N, airfoil, c, twist, tap, R, rcut, **kw):
    '''
    WORK IN PROGRESS: the place for your own rotor model.

    It takes the same inputs as the other design-mode models (see
    UniformInflow and the module notes) and must return the same results
    dict, which _design_results builds from the radial loads (pass your own
    loads=(phi, alpha, Cl, Cd, dCT, dCQ) to it). Until it is written it runs
    momentum theory plus profile power (MomentumProfile) and labels its
    results 'wip'.
    '''
    return MomentumProfile(W, theta, n, N, airfoil, c, twist, tap, R, rcut, method='wip', **kw)

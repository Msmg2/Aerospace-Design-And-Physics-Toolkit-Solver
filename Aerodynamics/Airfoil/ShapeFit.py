'''
A section outline as 18 numbers: the class / shape transformation (CST) of Kulfan, the form
in which NeuralNetwork.py takes a shape.

KulfanFit    the numbers of a shape (least squares)
KulfanShape  the outline the numbers stand for
FitError     the largest distance between the two, part of the chord

Each surface is the class function sqrt(x) (1 - x) times a sum of the 8 Bernstein
polynomials of degree 7, plus a term for the nose that both surfaces share and half of the
trailing edge thickness:
    y = sqrt(x) (1 - x) SUM w_i B_i(x) + w_LE x (1 - x)^8.5 +- x t_TE / 2
The 18 numbers, in the order the network takes them: 8 weights of the upper surface, 8 of the
lower one (nose to trailing edge), w_LE, t_TE.

Source: B. M. Kulfan, Universal Parametric Geometry Representation Method, Journal of
Aircraft 45 (2008), with her later nose term; the fit is that of AeroSandbox.

Part of the Aerodynamics folder; overview in Aerodynamics.py, section 3.
'''
from math import comb

import numpy as np

N_WEIGHTS = 8                                     # per surface


def _columns(x, upper):
    '''the factors of the 18 numbers at the points x (upper: which of them are on the upper surface)'''
    x = np.maximum(x, 0.0)                        # rounding; an open trailing edge can reach 1e-5 past 1
    n = N_WEIGHTS - 1
    B = np.stack([comb(n, i) * x ** i * (1.0 - x) ** (n - i) for i in range(n + 1)], axis=1)
    B = B * (np.sqrt(x) * (1.0 - x))[:, None]
    nose = x * np.maximum(1.0 - x, 0.0) ** (N_WEIGHTS + 0.5)
    return np.column_stack([np.where(upper[:, None], B, 0.0), np.where(upper[:, None], 0.0, B), nose,
                            np.where(upper, 0.5 * x, -0.5 * x)])


def KulfanFit(xy):
    '''The 18 numbers of a shape from AirfoilShapes.NormaliseShape (its 'xy').'''
    x, y = np.asarray(xy, dtype=float).T
    A = _columns(x, np.arange(x.size) <= int(np.argmin(x)))
    w = np.linalg.lstsq(A, y, rcond=None)[0]
    if w[-1] < 0.0:                               # no trailing edge of negative thickness: fitted without one
        w = np.append(np.linalg.lstsq(A[:, :-1], y, rcond=None)[0], 0.0)
    return w


def KulfanShape(w, n=100):
    '''The outline of the 18 numbers w in Selig order, n steps on each surface.'''
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, n + 1)))
    up, low = (_columns(x, np.full(x.size, side)) @ w for side in (True, False))
    return np.vstack([np.column_stack([x, up])[::-1], np.column_stack([x, low])[1:]])


def FitError(xy, w):
    '''The largest distance in y between the points xy and the outline of the numbers w.'''
    x, y = np.asarray(xy, dtype=float).T
    return float(np.max(np.abs(_columns(x, np.arange(x.size) <= int(np.argmin(x))) @ w - y)))

'''
The NeuralFoil network: section coefficients of a shape, in plain NumPy.

NeuralFoil   Cl, Cd, Cm, the transition points and the confidence of a shape given by the 18
             numbers of ShapeFit.py

NeuralFoil (Peter Sharpe, MIT licence, github.com/peterdsharpe/NeuralFoil) is a neural network
trained on some millions of XFOIL results: it returns nearly what XFOIL would, in milliseconds
and without failing to converge. This file evaluates the weights of version 0.3.2, size
"xlarge" (Data/neuralfoil_xlarge.npz), so the neuralfoil and aerosandbox packages are not
needed. The licence is in Data/NEURALFOIL_LICENSE.txt.

Of the network's 198 outputs only the first six are worked out here; the other 192 describe
the boundary layer along the chord.

Part of the Aerodynamics folder; overview in Aerodynamics.py, section 3.
'''
import os

import numpy as np

from Airfoil.AirfoilShapes import DATA

WEIGHTS_FILE = os.path.join(DATA, 'neuralfoil_xlarge.npz')
VERSION = 'NeuralFoil 0.3.2 xlarge'
_NET = {}                                         # read once


def _network():
    '''dict(layers = [(weight, bias)], mean, inv_cov = of the inputs the network was trained on)'''
    if not _NET:
        with np.load(WEIGHTS_FILE) as f:
            keys = sorted({int(k.split('.')[1]) for k in f.files if k.startswith('net.')})
            layers = [(f['net.%d.weight' % k].astype(float), f['net.%d.bias' % k].astype(float)) for k in keys]
            _NET['mean'], _NET['inv_cov'] = f['mean_inputs_scaled'], f['inv_cov_inputs_scaled']
        w, b = layers[-1]
        _NET['layers'] = layers[:-1] + [(w[:6], b[:6])]
    return _NET


def _evaluate(x):
    '''
    The six outputs (n, 6) of the inputs x (n, 25). The first one, the confidence, is lowered
    by the distance of x from the inputs the network was trained on.
    '''
    net, y = _network(), x.T
    for i, (w, b) in enumerate(net['layers']):
        if i:
            y = y / (1.0 + np.exp(-y))            # swish, between the layers
        y = w @ y + b[:, None]
    y = y.T
    d = x - net['mean'][None, :]
    y[:, 0] -= np.sum(d @ net['inv_cov'] * d, axis=1) / (2.0 * x.shape[1])
    return y


def NeuralFoil(w, alpha, Re, n_crit=9.0, xtr_upper=1.0, xtr_lower=1.0):
    '''
    Section coefficients of the shape with the 18 numbers w (ShapeFit.KulfanFit).

    alpha : angles of attack [deg], shape (n,);  Re : Reynolds number, a number or shape (n,)
    n_crit : amplification at which the flow turns turbulent (XFOIL's Ncrit)
    xtr_upper, xtr_lower : where a trip forces that at the latest, part of the chord (1: none)

    Returns dict(Cl, Cd, Cm (about the quarter chord), top_xtr, bot_xtr (where the flow turns
    turbulent, part of the chord), confidence (0 to 1)), arrays (n,).

    A section turned upside down at -alpha must give -Cl, Cd and -Cm. The network was
    trained as the mean of both evaluations, so that is what is returned.
    '''
    alpha = np.atleast_1d(np.asarray(alpha, dtype=float))
    a, one = np.radians(alpha), np.ones(alpha.size)
    x = np.column_stack([np.outer(one, w[:17]), one * w[17] * 50.0, np.sin(2.0 * a), np.cos(a), np.sin(a) ** 2,
                         one * (np.log(Re) - 12.5) / 3.5, one * (n_crit - 9.0) / 4.5, one * xtr_upper,
                         one * xtr_lower])
    turned = x.copy()
    turned[:, :8], turned[:, 8:16] = -x[:, 8:16], -x[:, :8]
    turned[:, 16], turned[:, 18] = -x[:, 16], -x[:, 18]
    turned[:, 23], turned[:, 24] = x[:, 24], x[:, 23]
    y, z = _evaluate(x), _evaluate(turned)
    z[:, [1, 3]] *= -1.0
    z[:, [4, 5]] = z[:, [5, 4]]
    y = 0.5 * (y + z)
    return dict(Cl=y[:, 1] / 2.0, Cd=np.exp(2.0 * (y[:, 2] - 2.0)), Cm=y[:, 3] / 20.0,
                top_xtr=np.clip(y[:, 4], 0.0, 1.0), bot_xtr=np.clip(y[:, 5], 0.0, 1.0),
                confidence=1.0 / (1.0 + np.exp(-np.clip(y[:, 0], -700.0, 700.0))))

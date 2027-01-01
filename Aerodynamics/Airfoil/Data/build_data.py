'''
Makes the data files of this folder from the Python packages neuralfoil and aerosandbox. ADAPTS
does not run it and does not need the packages; it is kept to show where the files come from
and to make them again for another version of NeuralFoil:

    python build_data.py

neuralfoil_xlarge.npz      the weights of the network, and the mean and inverse covariance of
                           the inputs it was trained on (NeuralNetwork.py)
NEURALFOIL_LICENSE.txt     its licence
airfoil_shapes.zip         the coordinate files that come with AeroSandbox (most of them from
                           the UIUC Airfoil Coordinates Database), and index.txt: name, t/c,
                           camber, title. Left out: files AirfoilShapes.py cannot read, and shapes
                           that the 18 numbers of ShapeFit.py miss by more than WORST_FIT
'''
import importlib.util
import glob
import os
import sys
import zipfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))

from Airfoil import AirfoilShapes as SH           # noqa: E402
from Airfoil import ShapeFit as FIT               # noqa: E402

SIZE = 'xlarge'
WORST_FIT = 0.01                                  # part of the chord


def package(name):
    '''folder of an installed package, found without importing it'''
    return os.path.dirname(importlib.util.find_spec(name).origin)


def network():
    folder = os.path.join(package('neuralfoil'), 'nn_weights_and_biases')
    out = {}
    for file in ('nn-%s.npz' % SIZE, 'scaled_input_distribution.npz'):
        with np.load(os.path.join(folder, file)) as f:
            out.update({k: f[k] for k in f.files if k.startswith('net.') or k in ('mean_inputs_scaled',
                                                                                 'inv_cov_inputs_scaled')})
    np.savez_compressed(os.path.join(HERE, 'neuralfoil_%s.npz' % SIZE), **out)
    licence = glob.glob(os.path.join(os.path.dirname(package('neuralfoil')), 'neuralfoil-*.dist-info', '**', 'LICENSE*'),
                        recursive=True)
    with open([p for p in licence if os.path.isfile(p)][0], encoding='utf-8') as f, \
            open(os.path.join(HERE, 'NEURALFOIL_LICENSE.txt'), 'w', encoding='utf-8') as g:
        g.write(f.read())


def shapes():
    folder = os.path.join(package('aerosandbox'), 'geometry', 'airfoil', 'airfoil_database')
    index, left_out = [], []
    with zipfile.ZipFile(SH.SHAPES_FILE, 'w', zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for path in sorted(glob.glob(os.path.join(folder, '*.dat')), key=str.lower):
            name = os.path.splitext(os.path.basename(path))[0]
            try:
                title, xy = SH.ReadShape(path)
                p = SH.ShapeProperties(xy)
                xy = SH.NormaliseShape(xy)['xy']
                miss = FIT.FitError(xy, FIT.KulfanFit(xy))
                if miss > WORST_FIT:
                    raise ValueError('the fit misses the shape by %.2f %% of the chord' % (100.0 * miss))
            except ValueError as err:
                left_out.append('%s: %s' % (name, err))
                continue
            with open(path, encoding='utf-8', errors='replace') as f:
                z.writestr(name + '.dat', f.read())
            index.append('%s\t%.4f\t%.4f\t%s\n' % (name, p['tc'], p['camber'], title.replace('\t', ' ')))
        z.writestr('index.txt', ''.join(index))
    print('%d shapes, %d left out' % (len(index), len(left_out)))
    print('\n'.join('  ' + line for line in left_out))


if __name__ == '__main__':
    network()
    shapes()

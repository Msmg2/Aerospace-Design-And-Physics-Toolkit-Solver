'''
Airfoil library of the ADAPTS design code.

An airfoil definition is a plain dict (it is stored in design files as is):

simple   dict(kind='simple', a0, alpha_L0, Cm0, Cl_max, tc, x_tc, Cd0, Cd1,
              Cd2, note) -- the parameters of Aerodynamics.Airfoil: a
              straight lift curve up to Cl_max, drag Cd0 + Cd1 a + Cd2 a^2
table    dict(kind='table', tc, x_tc, note,
              polars=[dict(Re, alpha [deg], Cl, Cd, Cm)]) -- polars at one
              or more Reynolds numbers, usually read from XFOIL / XFLR5
              files (FromFiles) or made from the outline of the section with
              the neural network NeuralFoil (FromNeuralFoil); see
              Aerodynamics.AirfoilTable for how they are interpolated and
              continued beyond the tabulated angles. A table made with
              NeuralFoil also has the entry neuralfoil = what it was made
              from, so that it can be made again:
                  dict(shape, alpha=(first, last, step) [deg], n_crit,
                       xtr_upper, xtr_lower, conf_min)
              shape    dict(kind='naca', code='2412'),
                       dict(kind='library', name='s1223') of the shape
                       database, or
                       dict(kind='file', name, points=[[x, y], ...])

How airfoils are used (see Main.py)
-----------------------------------
A design keeps its own list, aircraft['airfoils'] = {name: definition},
chosen from this library, typed in, or loaded from polar files. Every
wing-like surface and every rotor group then either names one of them
('airfoil_name') or keeps its own simple parameters ('airfoil').
build() turns a definition into the dict the solvers take.

Where the airfoils come from
----------------------------
LIBRARY          built-in simple airfoils: TYPICAL VALUES for Reynolds numbers
                 around 5e5 to 1e6 (lift slope, zero-lift angle and Cm from
                 the NACA section data, Cl_max and drag lowered for the
                 smaller scale). For anything that matters, load polars made
                 for your own Reynolds numbers.
personal folder  Library/airfoils/*.json in the Main folder, written by
                 save_user(); anything saved there is offered in every design.
                 An airfoil is known by the name stored in its file; the file
                 name is that name with special characters replaced (numbered
                 when another airfoil already has that file name).
library()        both together.
'''
import os
import re
import sys
import json

import numpy as np

# Run on its own (python AirfoilLibrary.py) or imported by a script in this
# folder, only this folder is on the import path: add Main and its analysis
# folders when they are missing, as Main.py does.
_MAIN = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _folder in ('', 'Aerodynamics', 'Structures', 'Controls', 'Design', 'Propulsion',
                'functional', 'existingdata'):
    _path = os.path.normpath(os.path.join(_MAIN, _folder))
    if _path not in sys.path:
        sys.path.insert(0, _path)

import Aerodynamics as AE

USER_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        'Library', 'airfoils')
SIMPLE_KEYS = ('a0', 'alpha_L0', 'Cm0', 'Cl_max', 'tc', 'x_tc', 'Cd0', 'Cd1', 'Cd2')
KINDS = {'simple': 'Parameters', 'table': 'Polar table'}
NEURAL = dict(alpha=(-15.0, 20.0, 0.5), n_crit=9.0, xtr_upper=1.0, xtr_lower=1.0,
              conf_min=AE.CONF_MIN)               # settings of a new NeuralFoil table


def Simple(a0=2.0 * np.pi, alpha_L0=0.0, Cm0=0.0, Cl_max=1.4, tc=0.12, x_tc=0.3,
           Cd0=0.01, Cd1=0.0, Cd2=0.5, note=''):
    '''A checked simple-parameter definition (see Aerodynamics.Airfoil for the parameters).'''
    a = AE.Airfoil(a0=a0, alpha_L0=alpha_L0, Cm0=Cm0, Cl_max=Cl_max, tc=tc, x_tc=x_tc,
                   Cd0=Cd0, Cd1=Cd1, Cd2=Cd2)
    return dict(kind='simple', note=str(note or ''), **{k: a[k] for k in SIMPLE_KEYS})


def Table(polars, tc=0.12, x_tc=0.3, note='', neuralfoil=None):
    '''
    A checked polar-table definition from polars = [dict(Re, alpha [deg],
    Cl, Cd, Cm)] (Cm may be missing). Angles are sorted, polars ordered by
    Reynolds number. neuralfoil: what FromNeuralFoil made them from.
    '''
    t = AE.AirfoilTable(polars=polars, tc=tc, x_tc=x_tc)       # checks everything
    out = dict(kind='table', tc=float(tc), x_tc=float(x_tc), note=str(note or ''),
               polars=[dict(Re=float(p['Re']), alpha=[float(round(v, 9)) for v in np.degrees(p['alpha'])],
                            Cl=[float(v) for v in p['Cl']], Cd=[float(v) for v in p['Cd']],
                            Cm=[float(v) for v in p['Cm']]) for p in t['polars']])
    if neuralfoil:
        out['neuralfoil'] = _recipe(neuralfoil)
    return out


def _recipe(d):
    '''A complete copy of the neuralfoil entry of a definition, with plain numbers (it goes into JSON files).'''
    d = {**NEURAL, **d}
    shape = dict(d['shape'])
    if shape.get('kind') == 'file':
        shape['points'] = [[round(float(x), 6), round(float(y), 6)] for x, y in shape['points']]
    elif shape.get('kind') not in ('naca', 'library'):
        raise ValueError('unknown kind of airfoil shape %r' % shape.get('kind'))
    return dict(shape=shape, alpha=[float(v) for v in d['alpha']],
                **{k: float(d[k]) for k in ('n_crit', 'xtr_upper', 'xtr_lower', 'conf_min')})


def shape_points(shape):
    '''The outline (n, 2) of the shape of a neuralfoil entry (see the notes above).'''
    if shape.get('kind') == 'naca':
        return AE.NacaShape(shape['code'])
    if shape.get('kind') == 'library':
        return AE.LibraryShape(shape['name'])
    if shape.get('kind') == 'file':
        return np.asarray(shape['points'], dtype=float)
    raise ValueError('unknown kind of airfoil shape %r' % shape.get('kind'))


def shape_name(shape):
    '''Name of the shape of a neuralfoil entry: 'NACA 2412', or its name in the database or the file.'''
    return 'NACA %s' % shape['code'] if shape.get('kind') == 'naca' else str(shape.get('name') or 'airfoil')


def FromNeuralFoil(shape, Re, note=None, **settings):
    '''
    Polar-table definition made with NeuralFoil (Aerodynamics.NeuralPolars) from the outline
    of the section. Thickness and its position are measured on the outline.

    shape    : dict(kind, ...), see the notes above;  Re : Reynolds numbers
    settings : alpha, n_crit, xtr_upper, xtr_lower, conf_min (NEURAL has the defaults)
    Returns (definition, notes about the polars [texts]).
    '''
    recipe = _recipe(dict(settings, shape=shape))
    xy = shape_points(recipe['shape'])
    size = AE.ShapeProperties(xy)
    polars, notes = AE.NeuralPolars(xy, Re, **{k: v for k, v in recipe.items() if k != 'shape'})
    if note is None:
        trips = ['%s surface tripped at %g %% chord' % (side, 100.0 * recipe[key])
                 for side, key in (('upper', 'xtr_upper'), ('lower', 'xtr_lower')) if recipe[key] < 1.0]
        note = 'NeuralFoil, %s, Ncrit %g, %s' % (shape_name(recipe['shape']), recipe['n_crit'],
                                                 ', '.join(trips) or 'natural transition')
    return Table(polars, tc=round(size['tc'], 4), x_tc=round(size['x_tc'], 3), note=note, neuralfoil=recipe), notes


def FromFiles(paths, tc=0.12, x_tc=0.3, Re=None, note=None):
    '''
    Polar-table definition from one or more polar files (Aerodynamics.LoadPolar
    formats), usually one file per Reynolds number.

    Re : for files that do not state it, {path: Reynolds number} or one
         number for all of them
    Returns (name found in the files or '', definition).
    '''
    paths = [paths] if isinstance(paths, str) else list(paths)
    polars = []
    for path in paths:
        if Re is None or isinstance(Re, dict):
            re_p = None if Re is None else Re.get(path)
        else:
            try:
                re_p = float(Re)
            except (TypeError, ValueError):
                raise ValueError('FromFiles: Re must be a number or a dict {path: Reynolds number}')
        polars += AE.LoadPolar(path, re_p)
    name = next((p['name'] for p in polars if p.get('name')), '')
    if note is None:
        note = 'from ' + ', '.join(os.path.basename(p) for p in paths)
    return name, Table(polars, tc=tc, x_tc=x_tc, note=note)


def normalise(definition):
    '''A complete, checked copy of a definition (missing entries get their defaults).'''
    if not isinstance(definition, dict):
        raise ValueError('an airfoil must be a dict of parameters or polars')
    if definition.get('kind', 'simple') == 'table':
        return Table(definition.get('polars') or [], definition.get('tc', 0.12),
                     definition.get('x_tc', 0.3), definition.get('note', ''), definition.get('neuralfoil'))
    if definition.get('kind', 'simple') != 'simple':
        raise ValueError('unknown airfoil kind %r' % definition.get('kind'))
    return Simple(note=definition.get('note', ''), **{k: definition[k] for k in SIMPLE_KEYS if k in definition})


def build(definition, name='airfoil'):
    '''The section data the solvers take (Aerodynamics.Airfoil or AirfoilTable) from a definition.'''
    if definition.get('kind', 'simple') == 'table':
        return AE.AirfoilTable(polars=definition['polars'], tc=definition.get('tc', 0.12),
                               x_tc=definition.get('x_tc', 0.3), name=name)
    return AE.Airfoil(name=name, **{k: definition[k] for k in SIMPLE_KEYS if k in definition})


def properties(definition, Re=None):
    '''
    Linear properties of a definition at the Reynolds number Re (None: the
    highest tabulated one): dict(a0 [1/rad], alpha_L0 [deg], Cm0, Cl_max).
    '''
    a0, aL0, Cm0, Cl_max = AE._section(build(definition), Re)
    return dict(a0=float(a0), alpha_L0=float(np.degrees(aL0)), Cm0=float(Cm0), Cl_max=float(Cl_max))


def summary(definition):
    '''One line of text describing a definition.'''
    if definition.get('kind', 'simple') == 'table':
        polars = definition['polars']
        res = [p['Re'] for p in polars]
        lo = min(min(p['alpha']) for p in polars)
        hi = max(max(p['alpha']) for p in polars)
        cl = [max(p['Cl']) for p in polars]
        text = '%d polar%s, Re %s' % (len(polars), '' if len(polars) == 1 else 's',
                                      '%.3g' % res[0] if len(res) == 1 else '%.3g to %.3g' % (min(res), max(res)))
        return text + ',  α %g° to %g°,  Cl_max %s' % (
            lo, hi, '%.2f' % cl[0] if len(cl) == 1 else '%.2f to %.2f' % (min(cl), max(cl)))
    d = definition
    return ('a0 = %.3g /rad,  α_L0 = %g°,  Cl_max = %g,  t/c = %g %%'
            % (d.get('a0', 2.0 * np.pi), d.get('alpha_L0', 0.0), d.get('Cl_max', 1.4), 100.0 * d.get('tc', 0.12)))


# built-in simple airfoils: typical values around Re = 5e5 to 1e6 (see the notes above)
_T = 'typical values for Re around 5e5 to 1e6; load polars for your own Reynolds numbers'
LIBRARY = {
    'NACA 0009':   Simple(6.2, 0.0, 0.0, 1.10, 0.09, 0.30, 0.007, 0.0, 0.5, _T),
    'NACA 0012':   Simple(6.1, 0.0, 0.0, 1.25, 0.12, 0.30, 0.008, 0.0, 0.5, _T),
    'NACA 2412':   Simple(6.1, -2.0, -0.047, 1.40, 0.12, 0.30, 0.008, 0.0, 0.5, _T),
    'NACA 4412':   Simple(6.1, -3.8, -0.093, 1.50, 0.12, 0.30, 0.009, 0.0, 0.5, _T),
    'NACA 4415':   Simple(6.1, -4.0, -0.095, 1.50, 0.15, 0.30, 0.010, 0.0, 0.5, _T),
    'NACA 23012':  Simple(6.1, -1.2, -0.014, 1.45, 0.12, 0.30, 0.008, 0.0, 0.5, _T),
    'Clark Y':     Simple(6.1, -3.5, -0.080, 1.40, 0.117, 0.28, 0.009, 0.0, 0.5, _T),
    'Flat plate':  Simple(2.0 * np.pi, 0.0, 0.0, 0.70, 0.03, 0.50, 0.015, 0.0, 1.0,
                          'thin plate with rounded edges; ' + _T),
    'Rotor blade (typical)': Simple(5.73, -2.0, 0.0, 1.30, 0.12, 0.30, 0.011, 0.0, 0.6,
                                    'the default blade section of the rotor code'),
}


def _file_name(name):
    return re.sub(r'[^A-Za-z0-9._ ()+-]', '_', name).strip() + '.json'


def _free_path(name):
    '''
    Path of the file for a personal airfoil: _file_name(name), numbered
    " (2)", " (3)", ... while that file already exists. Two names that differ
    only in special characters or capitals give the same file name (Windows
    ignores capitals), and the file holds the other airfoil then.
    '''
    stem = _file_name(name)[:-len('.json')]
    path, k = os.path.join(USER_DIR, stem + '.json'), 1
    while os.path.exists(path):
        k += 1
        path = os.path.join(USER_DIR, '%s (%d).json' % (stem, k))
    return path


def user_library():
    '''The personal airfoils {name: definition} from Library/airfoils/*.json ({} when there are none).'''
    out = {}
    if not os.path.isdir(USER_DIR):
        return out
    for file in sorted(os.listdir(USER_DIR)):
        if not file.lower().endswith('.json'):
            continue
        try:
            with open(os.path.join(USER_DIR, file), encoding='utf-8') as f:
                data = json.load(f)
            out[str(data.get('name') or os.path.splitext(file)[0])] = normalise(data)
        except (OSError, ValueError, KeyError, TypeError):
            continue                              # an unreadable file is skipped
    return out


def save_user(name, definition):
    '''Add an airfoil to the personal library (or replace the one with this name).'''
    name = str(name).strip()
    if not name:
        raise ValueError('The airfoil needs a name')
    os.makedirs(USER_DIR, exist_ok=True)
    delete_user(name, missing_ok=True)            # a renamed file must not stay behind
    with open(_free_path(name), 'w', encoding='utf-8') as f:
        json.dump(dict(name=name, **normalise(definition)), f, indent=1)


def delete_user(name, missing_ok=False):
    '''Remove an airfoil from the personal library (built-in airfoils cannot be removed).'''
    found = False
    if os.path.isdir(USER_DIR):
        for file in os.listdir(USER_DIR):
            path = os.path.join(USER_DIR, file)
            if not file.lower().endswith('.json'):
                continue
            try:
                with open(path, encoding='utf-8') as f:
                    stored = json.load(f).get('name') or os.path.splitext(file)[0]
            except (OSError, ValueError, AttributeError):
                continue
            if stored == name:
                os.remove(path)
                found = True
    if not found and not missing_ok:
        raise ValueError('"%s" is not in the personal library' % name)


def library():
    '''
    Every airfoil that can be chosen: {name: definition + source}, source =
    'built-in' or 'personal'. A personal airfoil replaces a built-in one of
    the same name.
    '''
    out = {name: dict(d, source='built-in') for name, d in LIBRARY.items()}
    for name, d in user_library().items():
        out[name] = dict(d, source='personal')
    return out


if __name__ == '__main__':
    for name, d in library().items():
        print('%-24s %-18s %s' % (name, KINDS[d['kind']], summary(d)))

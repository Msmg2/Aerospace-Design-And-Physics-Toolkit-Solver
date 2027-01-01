'''
Airfoil shapes: the outline of a section, from which NeuralPolars.py makes polars.

NacaShape        the NACA four- and five-digit sections, from their equations
ReadShape        a coordinate file (.dat): Selig or Lednicer order
ShapeNames       the shapes of the database that comes with ADAPTS (Data/airfoil_shapes.zip):
                 {name: dict(title, tc, camber)}
LibraryShape     one of them
NormaliseShape   nose at (0, 0), trailing edge at (1, 0), and what was done to get there
ShapeProperties  thickness, camber and their positions

A shape is an array of points (x, y), shape (n, 2), in Selig order: from the trailing edge
along the upper surface to the nose and back along the lower surface.

Part of the Aerodynamics folder; overview in Aerodynamics.py, section 3.
'''
import io
import os
import re
import zipfile

import numpy as np

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Data')
SHAPES_FILE = os.path.join(DATA, 'airfoil_shapes.zip')
MIN_POINTS = 20                                   # of a coordinate file: the fit has 18 unknowns

# Mean lines of the five-digit sections for a design lift coefficient of 0.3 (first digit 2):
# {second digit: (m, k1)}, and with reflex (third digit 1): {second digit: (m, k1, k2 / k1)}
_FIVE = {1: (0.0580, 361.400), 2: (0.1260, 51.640), 3: (0.2025, 15.957), 4: (0.2900, 6.643),
         5: (0.3910, 3.230)}
_REFLEX = {2: (0.1300, 51.990, 0.000764), 3: (0.2170, 15.793, 0.00677), 4: (0.3180, 6.520, 0.0303),
           5: (0.4410, 3.191, 0.1355)}


# ------------------------------------------------------------------------------
# NACA sections (Abbott and von Doenhoff, Theory of Wing Sections, 1959)
# ------------------------------------------------------------------------------
def _mean_line(code, x):
    '''height and slope of the mean line at x (parts of the chord)'''
    if len(code) == 4:
        m, p = int(code[0]) / 100.0, int(code[1]) / 10.0
        if m == 0.0:
            return 0.0 * x, 0.0 * x
        if p == 0.0:
            raise ValueError('NACA %s: a section with camber needs its position (second digit 1 to 9)' % code)
        front = x < p
        k = np.where(front, m / p ** 2, m / (1.0 - p) ** 2)
        return k * (np.where(front, 0.0, 1.0 - 2.0 * p) + 2.0 * p * x - x * x), 2.0 * k * (p - x)
    family = {'0': _FIVE, '1': _REFLEX}.get(code[2], {})
    if int(code[1]) not in family:
        raise ValueError('NACA %s: the mean line %s is not one of the five-digit series (210 to 250, or with '
                         'reflex 221 to 251)' % (code, code[:3]))
    m, k1 = family[int(code[1])][:2]
    k1 = k1 * int(code[0]) / 2.0                  # the camber is proportional to the design lift
    front = x < m
    if code[2] == '0':
        y = np.where(front, x ** 3 - 3.0 * m * x ** 2 + m ** 2 * (3.0 - m) * x, m ** 3 * (1.0 - x))
        dy = np.where(front, 3.0 * x ** 2 - 6.0 * m * x + m ** 2 * (3.0 - m), -m ** 3)
    else:
        ratio = family[int(code[1])][2]
        part = np.where(front, 1.0, ratio)
        y = part * (x - m) ** 3 - ratio * (1.0 - m) ** 3 * x - m ** 3 * x + m ** 3
        dy = 3.0 * part * (x - m) ** 2 - ratio * (1.0 - m) ** 3 - m ** 3
    return k1 / 6.0 * y, k1 / 6.0 * dy


def NacaShape(code, n=100):
    '''
    Outline of a NACA four-digit (2412) or five-digit (23012, with reflex 23112) section
    with n steps on each surface, closer together at the nose and the trailing edge. The
    thickness is put on at right angles to the mean line; the trailing edge is open
    (0.25 % of the chord on a 12 % section), as in the original definition.
    '''
    code = re.sub(r'^\s*naca[\s_-]*', '', str(code), flags=re.IGNORECASE).strip()
    if not re.fullmatch(r'\d{4,5}', code):
        raise ValueError('"%s" is not a NACA four- or five-digit code (such as 2412 or 23012)' % code)
    t = int(code[-2:]) / 100.0
    if t == 0.0:
        raise ValueError('NACA %s has no thickness' % code)
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, n + 1)))
    half = 5.0 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x ** 2 + 0.2843 * x ** 3 - 0.1015 * x ** 4)
    y, slope = _mean_line(code, x)
    a = np.arctan(slope)
    upper = np.column_stack([x - half * np.sin(a), y + half * np.cos(a)])
    lower = np.column_stack([x + half * np.sin(a), y - half * np.cos(a)])
    return np.vstack([upper[::-1], lower[1:]])


# ------------------------------------------------------------------------------
# Coordinate files
# ------------------------------------------------------------------------------
def _parse(lines, where):
    '''(name, points in Selig order) from the lines of a coordinate file'''
    name, points = '', []
    for line in lines:
        cells = [c for c in re.split(r'[;,\s]+', line.strip()) if c]
        try:
            pair = [float(c) for c in cells]
        except ValueError:
            pair = []
        if len(pair) == 2:
            points.append(pair)
        elif cells and not points and not name:
            name = ' '.join(line.split())
    xy = np.array(points, dtype=float).reshape(-1, 2)
    # Lednicer: the numbers of points of the two surfaces first, then each one from the nose back
    if len(xy) and np.all(xy[0] >= 2.0) and np.all(xy[0] == np.round(xy[0])):
        n_up, n_low = int(xy[0, 0]), int(xy[0, 1])
        if len(xy) != 1 + n_up + n_low:
            raise ValueError('%s: %d + %d points are announced, %d are there' % (where, n_up, n_low, len(xy) - 1))
        xy = np.vstack([xy[1:1 + n_up][::-1], xy[1 + n_up:]])
    if len(xy):
        xy = xy[np.r_[True, np.any(np.diff(xy, axis=0) != 0.0, axis=1)]]        # repeated points
    if len(xy) < MIN_POINTS:
        raise ValueError('%s: %d points found, at least %d are needed (one "x y" pair per line)'
                         % (where, len(xy), MIN_POINTS))
    if not np.all(np.isfinite(xy)):
        raise ValueError('%s: a coordinate is not a number' % where)
    x, y = xy.T
    area = 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)
    return name, (xy if area > 0.0 else xy[::-1])                       # lower surface first: turned round


def ReadShape(path):
    '''
    (name, points) of a coordinate file: an optional line with the name, then one "x y" pair
    per line, either once around from the trailing edge (Selig) or the numbers of points
    followed by the upper and the lower surface, each from the nose (Lednicer). Any chord
    length and position. ValueError when the file does not hold one closed section.
    '''
    where = os.path.basename(str(path))
    with open(path, encoding='utf-8', errors='replace') as f:
        name, xy = _parse(f.read().splitlines(), where)
    try:
        ShapeProperties(xy)
    except ValueError as err:
        raise ValueError('%s: %s' % (where, err))
    return name or os.path.splitext(where)[0], xy


# ------------------------------------------------------------------------------
# The database
# ------------------------------------------------------------------------------
_NAMES = {}                                       # read once


def ShapeNames():
    '''The shapes of the database: {name: dict(title, tc, camber)}, tc and camber as parts of the chord.'''
    if not _NAMES:
        with zipfile.ZipFile(SHAPES_FILE) as z, io.TextIOWrapper(z.open('index.txt'), encoding='utf-8') as f:
            for line in f:
                name, tc, camber, title = line.rstrip('\n').split('\t')
                _NAMES[name] = dict(title=title, tc=float(tc), camber=float(camber))
    return dict(_NAMES)


def LibraryShape(name):
    '''The points of a shape of the database.'''
    if name not in ShapeNames():
        raise ValueError('"%s" is not in the shape database' % name)
    with zipfile.ZipFile(SHAPES_FILE) as z:
        return _parse(z.read(name + '.dat').decode('utf-8', 'replace').splitlines(), name)[1]


# ------------------------------------------------------------------------------
# Position, size, thickness and camber
# ------------------------------------------------------------------------------
def NormaliseShape(xy):
    '''
    The shape moved, turned and scaled so that its nose (the point farthest from the middle
    of the trailing edge) is at (0, 0) and its trailing edge at (1, 0).

    Returns dict(xy, nose = where the nose was, chord = how long the chord was, rotation =
    angle [deg] it was turned by, nose up positive): the angle of attack of the turned shape
    is alpha + rotation when alpha is measured from the x axis of the coordinates.
    '''
    xy = np.asarray(xy, dtype=float)
    te = 0.5 * (xy[0] + xy[-1])
    distance = np.hypot(*(xy - te).T)
    i = int(np.argmax(distance))
    chord = float(distance[i])
    if chord <= 0.0:
        raise ValueError('the shape has no length')
    nose = xy[i].copy()
    x, y = ((xy - nose) / chord).T
    xt, yt = (te - nose) / chord
    a = -np.arctan2(yt, xt)
    turned = np.column_stack([x * np.cos(a) - y * np.sin(a), x * np.sin(a) + y * np.cos(a)])
    return dict(xy=turned, nose=nose, chord=chord, rotation=float(np.degrees(a)))


def ShapeProperties(xy):
    '''
    dict(tc, x_tc, camber, x_camber) of a shape, as parts of the chord: the largest distance
    between the surfaces and the largest height of the line halfway between them (its sign
    kept), with their positions. Both are measured at right angles to the x axis of the
    coordinates when the nose is within 1 % of the chord of the height of the trailing edge
    (the point farthest from the trailing edge is a little above the nose of a section with
    camber), otherwise to the line from that point to the trailing edge.
    '''
    shape = NormaliseShape(xy)
    p = shape['xy']
    if abs(np.sin(np.radians(shape['rotation']))) < 0.01:
        xy = np.asarray(xy, dtype=float)
        x0, x1 = np.min(xy[:, 0]), 0.5 * (xy[0, 0] + xy[-1, 0])
        p = (xy - [x0, 0.5 * (xy[0, 1] + xy[-1, 1])]) / (x1 - x0)
    i = int(np.argmin(p[:, 0]))
    x = np.linspace(0.0, 1.0, 1001)[1:-1]
    sides = []
    for side in (p[:i + 1], p[i:]):
        if len(side) < 4:
            raise ValueError('one surface has fewer than 4 points')
        side = side[np.argsort(side[:, 0], kind='stable')]
        sides.append(np.interp(x, side[:, 0], side[:, 1]))
    t, z = sides[0] - sides[1], 0.5 * (sides[0] + sides[1])
    k, j = int(np.argmax(t)), int(np.argmax(np.abs(z)))
    if t[k] <= 0.0 or np.min(t) < -0.005:
        raise ValueError('the upper and the lower surface cross')
    return dict(tc=float(t[k]), x_tc=float(x[k]), camber=float(z[j]), x_camber=float(x[j]))

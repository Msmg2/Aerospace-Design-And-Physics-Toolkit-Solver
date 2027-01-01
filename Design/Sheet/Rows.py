'''
A design file as the rows of a parameter sheet, and the pieces Build.py needs to go back
(Docs/Parameter_Sheet_Plan.md, Stage 1).

A design file is the dict Save inputs writes: the aircraft dict (Main.AIRCRAFT) plus 'analysis'
(the settings of Flight & analysis, Mission and the Design mode). Each value of it becomes one row
(part, parameter, value, unit, source, description); see the plan for the parts.

to_rows(data)          [Row] of a design file, in the order of the window (comment rows between
                       the parts); every value written so that Build.py reads back the same value
part_of(text)          (kind, name) of the part column: ('surface', 'wing'), ('loading case', 2),
                       ('flight', None); None when it is no part a sheet has
resolve(group, param)  (label group, key, path) of a parameter of a part of that group
encode(value, kind)    the text of a value;  decode(text, kind): the value (ValueError)
'''
import json
import re
from collections import namedtuple

from Sheet.Labels import LABELS, label

Row = namedtuple('Row', 'part param value unit source description')

# parts with one dict each: part name -> (where: 'aircraft' or 'analysis', its key there, label group)
SINGLE = {
    'aircraft': ('aircraft', None, 'aircraft'),
    'fuselage': ('aircraft', 'fuselage', 'fuselage'),
    'frame': ('aircraft', 'frame', 'frame'),
    'structure': ('aircraft', 'structure', 'structure'),
    'inertia': ('aircraft', 'inertia', 'inertia'),
    'solvers': ('aircraft', 'solvers', 'solvers'),
    'flight': ('analysis', 'flight', 'flight'),
    'rotor settings': ('analysis', 'rotor', 'rotor settings'),
    'wake': ('analysis', 'wake', 'wake'),
    'mission': ('analysis', 'mission', 'mission'),
    'stability': ('analysis', 'stability', 'stability'),
    'hover': ('analysis', 'hover', 'hover'),
    'forward': ('analysis', 'forward', 'forward'),
    'performance': ('analysis', 'performance', 'performance'),
    'sizing': ('analysis', 'sizing', 'sizing'),
    'resize': ('analysis', 'resize', 'resize'),
}
# parts with a name: part kind -> (key of the dict of the aircraft, label group)
NAMED = {
    'surface': ('surfaces', 'surface'),
    'body': ('bodies', 'body'),
    'rotor': ('rotors', 'rotor'),
    'fan': ('fans', 'fan'),
    'point mass': ('point_masses', 'point mass'),
    'material': ('materials', 'material'),
    'airfoil': ('airfoils', 'airfoil'),
    'results': ('results', None),                 # (the values to try of a result tab: any parameter)
    'analysis': (None, None),                     # (a setting of the analysis this version does not know)
    'other': (None, None),                        # (an entry of the aircraft dict this version does not know)
}
# parts with a number, counted from 1
NUMBERED = {'loading case': 'loading case', 'segment': 'segment'}
SPEC = 'spec'

# nested dicts of a part: {group: {key: label group}}; lists of dicts: {group: {key: (name, label group)}}
NESTED = {
    'surface': {'airfoil': 'surface airfoil', 'control': 'control', 'structure': 'structure'},
    'rotor': {'airfoil': 'rotor airfoil'},
    'airfoil': {'neuralfoil': 'neuralfoil'},
    'solvers': {'resolution': 'resolution'},
    'rotor settings': {'sim': 'sim'},
}
LISTS = {
    'surface': {'sections': ('added section', 'section')},
    'airfoil': {'polars': ('polar', 'polar')},
}
# a list of the analysis that is written as numbered parts, and the entry that says it is empty
EMPTY_SEGMENTS = 'segments'

YES = ('yes', 'y', 'true', 'on', '1')
NO = ('no', 'n', 'false', 'off', '0')
NONE_WORDS = ('none', 'blank', 'null')
_INT = re.compile(r'^[+-]?\d+$')


# --- the part column ----------------------------------------------------------------------------
def part_of(text):
    '''(kind, name) of a part: ('surface', 'wing'), ('segment', 3), ('flight', None), ('spec', None); None if unknown'''
    text = ' '.join(str(text).split())
    low = text.lower()
    if low in SINGLE or low == SPEC:
        return low, None
    if ':' in text:
        kind, name = text.split(':', 1)
        kind, name = ' '.join(kind.split()).lower(), name.strip()
        if kind in NAMED and name:
            return kind, name
        return None
    for kind in NUMBERED:
        m = re.match(r'^%s\s+(\d+)$' % kind, low)
        if m and int(m.group(1)) >= 1:
            return kind, int(m.group(1))
    return None


def part_text(kind, name=None):
    '''the part column of (kind, name)'''
    if name is None:
        return kind
    if kind in NUMBERED:
        return '%s %d' % (kind, name)
    return '%s: %s' % (kind, name)


def group_of(kind):
    '''the label group of a kind of part (None: any parameter goes)'''
    if kind in SINGLE:
        return SINGLE[kind][2]
    if kind in NAMED:
        return NAMED[kind][1]
    return NUMBERED.get(kind)


# --- the parameter column -----------------------------------------------------------------------
def resolve(group, param):
    '''
    (label group, key, path) of a parameter of a part whose dict has the label group: path is the list of
    keys (and list indices, from 0) from the part's dict to the value. None when the group has no such
    parameter. group None (results, analysis, other): any parameter, path from its dots, no label.
    '''
    param = ' '.join(str(param).split())
    if group is None:
        if not param:
            return None
        return None, param, param.split('.')
    if param in LABELS[group]:
        return group, param, [param]
    if '.' not in param:
        return None
    head, rest = param.split('.', 1)
    sub = NESTED.get(group, {}).get(head)
    if sub is not None:
        if rest in LABELS[sub]:
            return sub, rest, [head] + rest.split('.')
        return None
    for key, (name, sub) in LISTS.get(group, {}).items():
        m = re.match(r'^%s\s+(\d+)$' % name, head)
        if m and int(m.group(1)) >= 1 and rest in LABELS[sub]:
            return sub, rest, [key, int(m.group(1)) - 1, rest]
    return None


def description(group, key, param):
    '''the description of a row'''
    found = label(group, key) if group else None
    if found is None:
        return ''
    head = param.split('.', 1)[0] if '.' in param else ''
    for name, sub in (v for d in LISTS.values() for v in d.values()):
        if head.startswith(name + ' ') and sub == group:
            return '%s %s: %s' % (name.capitalize(), head[len(name) + 1:], found[0])
    return found[0]


# --- values -------------------------------------------------------------------------------------
def _number_text(v):
    if v is None:
        return 'none'
    if isinstance(v, bool):
        return 'yes' if v else 'no'
    if isinstance(v, int):
        return str(v)
    return repr(float(v))


def encode(value, kind=None):
    '''the text of a value (kind None: by its type)'''
    if value is None:
        return 'none'
    if isinstance(value, bool):
        return 'yes' if value else 'no'
    if isinstance(value, (int, float)):
        return _number_text(value)
    if isinstance(value, str):
        return value
    if kind in ('numbers', 'optional numbers'):
        return ', '.join(_number_text(v) for v in value)
    if kind == 'points':
        return '; '.join(', '.join(_number_text(v) for v in p) for p in value)
    return json.dumps(value, ensure_ascii=False)


def _number(text):
    t = text.strip()
    if _INT.match(t):
        return int(t)
    v = float(t)
    if v != v or v in (float('inf'), float('-inf')):
        raise ValueError
    return v


def _numbers(text, optional=False):
    parts = [p.strip() for p in (text.split(',') if ',' in text else text.split())]
    if parts and parts[-1] == '':
        parts = parts[:-1]
    out = []
    for p in parts:
        if optional and p.lower() in NONE_WORDS:
            out.append(None)
        else:
            out.append(_number(p))
    if not out:
        raise ValueError
    return out


def decode(text, kind):
    '''
    The value of a text for an input of the kind (Labels.py); kind None: guessed from the text. ValueError with
    a short reason when the text does not fit.
    '''
    t = str(text).strip()
    low = t.lower()
    if kind is None:
        if low in NONE_WORDS:
            return None
        if low in ('yes', 'no', 'true', 'false'):
            return low in ('yes', 'true')
        if t[:1] in '[{':
            try:
                return json.loads(t)
            except ValueError:
                raise ValueError('is not readable (it starts like a list in JSON)')
        try:
            return _number(t)
        except ValueError:
            return t
    if kind == 'none':
        if low in NONE_WORDS:
            return None
        raise ValueError('can only be none here (the values are given in the rows with a dot)')
    if kind in ('optional number', 'optional text', 'optional numbers') and low in NONE_WORDS:
        return None
    try:
        if kind in ('number', 'optional number'):
            return float(_number(t))
        if kind == 'int':
            v = _number(t)
            if isinstance(v, float) and not v.is_integer():
                raise ValueError
            return int(v)
    except ValueError:
        raise ValueError('"%s" is not %s' % (t, 'a whole number' if kind == 'int' else 'a number'))
    if kind == 'bool':
        if low in YES:
            return True
        if low in NO:
            return False
        raise ValueError('"%s" is not yes or no' % t)
    if kind in ('text', 'choice', 'optional text'):
        return t
    try:
        if kind == 'numbers':
            return [float(v) for v in _numbers(t)]
        if kind == 'optional numbers':
            return _numbers(t, optional=True)
        if kind == 'points':
            rows = [p for p in t.split(';')]
            if rows and rows[-1].strip() == '':
                rows = rows[:-1]
            return [[float(v) for v in _numbers(p)] for p in rows]
    except ValueError:
        raise ValueError('"%s" is not a list of numbers%s' % (t, ' (x, y, z; x, y, z)' if kind == 'points' else ''))
    raise ValueError('unknown kind %r' % kind)


# --- a design file as rows ----------------------------------------------------------------------
def _leaves(group, d, prefix=''):
    '''(param, label group, key, value) of every value of a dict of the label group, in the order of the labels'''
    out = []
    labels = LABELS.get(group, {}) if group else {}
    keys = [k for k in labels if '.' not in k and k in d] + [k for k in d if k not in labels]
    nested, lists = NESTED.get(group, {}), LISTS.get(group, {})
    for k in keys:
        v = d[k]
        if k in nested and isinstance(v, dict):
            sub = nested[k]
            for param, value in _dotted(v):
                out.append((prefix + k + '.' + param, sub, param, value))
        elif k in lists and isinstance(v, list):
            name, sub = lists[k]
            for i, item in enumerate(v):
                for p, g, key, value in _leaves(sub, item):
                    out.append(('%s%s %d.%s' % (prefix, name, i + 1, p), g, key, value))
        else:
            out.append((prefix + k, group if group and k in labels else None, k, v))
    return out


def _dotted(d, prefix=''):
    '''(dotted key, value) of a nested dict'''
    out = []
    for k, v in d.items():
        if isinstance(v, dict) and v:
            out += _dotted(v, prefix + k + '.')
        else:
            out.append((prefix + k, v))
    return out


def _rows_of(part, group, d, source):
    rows = []
    for param, g, key, value in _leaves(group, d):
        found = label(g, key) if g else None
        kind = found[2] if found else None
        rows.append(Row(part, param, encode(value, kind), found[1] if found else '', source,
                        description(g, key, param)))
    return rows


def comment(text):
    return Row('# ' + text, '', '', '', '', '')


def mark_key(part, param):
    '''the key of a value in the entry 'estimated' of a design file'''
    return '%s|%s' % (part, param)


def live_marks(data):
    '''{(part, parameter): mark} of the marks (Build.py) whose value the design still has'''
    marks = data.get('estimated') or {}
    if not marks:
        return {}
    out = {}
    for row in to_rows(dict(data, estimated={})):
        m = marks.get(mark_key(row.part, row.param))
        if m and m.get('value') == row.value:
            out[(row.part, row.param)] = m
    return out


def to_rows(data, source='typed', comments=()):
    '''
    The rows of a design file (the aircraft dict, upgraded, plus 'analysis' if there is one). Nothing is
    left out: a value this version has no label for is still written, by its type. comments: lines put
    at the top as comment rows. A design made from a spec part (its entries 'spec' and 'estimated', Build.py)
    gets its spec rows first, and the source of a row is 'estimated' or 'spec' while its value is still the one
    of the estimate.
    '''
    ac = {k: v for k, v in data.items() if k not in ('analysis', 'spec', 'estimated')}
    an = data.get('analysis') or {}
    marks, given = data.get('estimated') or {}, data.get('spec') or {}
    rows = [comment('ADAPTS parameter sheet: one row per input. Columns: part, parameter, value, unit '
                    '(blank = the unit of ADAPTS), source, description (not read).')]
    rows += [comment(line) for line in comments]
    if given:
        rows.append(comment('Spec part: what is published. The rows below marked estimated or spec are worked out '
                            'from it again when the sheet is read; write typed in their source to keep a value.'))
        rows += [Row(SPEC, k, given[k].get('value', ''), given[k].get('unit', ''), 'spec', LABELS[SPEC][k][0])
                 for k in LABELS[SPEC] if k in given]
    body = _body_rows(ac, an, source)
    if marks:
        for i, row in enumerate(body):
            m = marks.get(mark_key(row.part, row.param))
            if m and m.get('value') == row.value:
                body[i] = row._replace(source=m.get('kind', 'estimated'))
    return rows + body


def _body_rows(ac, an, source):
    rows = []

    def single(part):
        where, key, group = SINGLE[part]
        d = (ac if where == 'aircraft' else an).get(key) if key else {'design': ac.get('design', 'fixed_wing')}
        if d is None:
            return []
        if part == 'mission':
            d = {k: v for k, v in d.items() if k != 'segments'}
            if not an['mission'].get('segments'):
                d[EMPTY_SEGMENTS] = None
        return _rows_of(part, group, d, source)

    rows.append(comment('Aircraft and main body (the frame is used when design = multicopter)'))
    for part in ('aircraft', 'fuselage', 'frame', 'structure'):
        rows += single(part)
    for kind in ('surface', 'body', 'rotor', 'fan'):
        key, group = NAMED[kind]
        if ac.get(key):
            rows.append(comment('%s' % {'surface': 'Wing-like surfaces', 'body': 'Bodies of revolution',
                                         'rotor': 'Rotor groups', 'fan': 'Ducted fan groups'}[kind]))
        for name, comp in (ac.get(key) or {}).items():
            rows += _rows_of(part_text(kind, name), group, comp, source)
    rows.append(comment('Point masses, moments of inertia, loading cases'))
    for pm in ac.get('point_masses') or []:
        d = dict(mass=pm[1], position=list(pm[2]), useful=bool(pm[3]))
        rows += _rows_of(part_text('point mass', str(pm[0])), 'point mass', d, source)
    rows += single('inertia')
    for i, case in enumerate(ac.get('loading_cases') or []):
        rows += _rows_of(part_text('loading case', i + 1), 'loading case', case, source)
    rows.append(comment('Materials and airfoils of the design'))
    for kind in ('material', 'airfoil'):
        key, group = NAMED[kind]
        for name, d in (ac.get(key) or {}).items():
            rows += _rows_of(part_text(kind, name), group, d, source)
    rows.append(comment('Solvers'))
    rows += single('solvers')
    known = set(SINGLE) | {'aircraft', 'fuselage', 'frame', 'structure', 'inertia', 'solvers', 'design', 'surfaces',
                           'bodies', 'rotors', 'fans', 'point_masses', 'loading_cases', 'materials', 'airfoils', 'spec',
                           'estimated'}
    for key, value in ac.items():
        if key not in known:
            rows += _rows_of(part_text('other', key), None, value if isinstance(value, dict) else {'value': value}, source)
    if an:
        rows.append(comment('Flight & analysis, mission, Design mode'))
        for part in ('flight', 'rotor settings', 'wake', 'mission'):
            rows += single(part)
        for i, seg in enumerate((an.get('mission') or {}).get('segments') or []):
            rows += _rows_of(part_text('segment', i + 1), 'segment', seg, source)
        for part in ('stability', 'hover', 'forward', 'performance', 'sizing', 'resize'):
            rows += single(part)
        for tab, settings in (an.get('results') or {}).items():
            rows += _rows_of(part_text('results', tab), None, settings, source)
        taken = {SINGLE[p][1] for p in SINGLE if SINGLE[p][0] == 'analysis'} | {'results'}
        for key, value in an.items():
            if key not in taken:
                rows += _rows_of(part_text('analysis', key), None, value if isinstance(value, dict) else {'value': value},
                                 source)
    return rows

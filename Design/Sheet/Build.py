'''
A design file from the cells of a parameter sheet (Docs/Parameter_Sheet_Plan.md, Stages 1 and 2).

build(cells)  -> (data, notes): data is a design file (the aircraft dict, upgraded, plus 'analysis'),
                 notes are what the reader should know (a material taken from the library, a check of an
                 estimate). Every problem of the sheet is collected first; if there is any, SheetError lists
                 them all and nothing is returned.

A sheet without a spec part (Stage 1)
    The sheet describes the whole design: the components, point masses, loading cases,
    materials and airfoils are exactly those it lists (each starts from the values a new one
    has in the window, Main.new_component). The settings it does not list keep their
    defaults (Main.FLIGHT, Main.MISSION, ...); a sheet without segment rows flies the default
    mission (the row  mission, segments, none  says there are no segments). An empty value means
    "not given". A material or airfoil that a component names but the sheet does not define
    is taken from the template's list, else from the library (a note says which).
A sheet with a spec part (Stage 2; rows with the part 'spec', SpecParse.py)
    The rows of the detailed part whose source is typed (or blank) are put into the design first; then
    Estimate.estimate works out everything else from the spec part, never a typed value; then the typed rows
    are put in once more, so that they win wherever the estimate replaced a whole list. Rows of the
    detailed part marked estimated or spec are worked out again: their value is not used, and a note says
    so when it differs from the new estimate (write typed in the source to keep a value). A component,
    point mass, material, airfoil, segment or loading case a typed row names is changed, or added when the
    estimate has none of that name or number.
    The design file then holds two more entries: 'spec', the spec rows as given ({row: dict(value,
    unit)}), and 'estimated', {"part|parameter": dict(kind, rule, value)} for every value of the design
    that was not typed: kind 'spec' (taken from a spec row) or 'estimated', the rule it came from
    ('' for a default the estimate did not touch) and its value as the sheet writes it. Export writes a
    row as estimated (or spec) only while its value is still that value: a value changed in the window is
    typed from then on, and Undo brings the mark back with the value (Rows.to_rows).
'''
import copy

import Main
import Material_Properties as MAT
import AirfoilLibrary as AFL

from Sheet.Labels import label
from Sheet.Units import factor
from Sheet.CsvFile import Problem
from Sheet.Rows import (SINGLE, NAMED, NUMBERED, SPEC, EMPTY_SEGMENTS, part_of, part_text, group_of, resolve,
                        decode, encode, to_rows, mark_key)

SOURCES = ('', 'typed', 'estimated', 'spec')
DERIVED = ('estimated', 'spec')

# lists of a fixed length: (label group, key) -> length; lists of points: their width
LENGTHS = {('point mass', 'position'): 3, ('flight', 'alpha'): 3, ('rotor settings', 'theta_sweep'): 3,
           ('neuralfoil', 'alpha'): 3}
WIDTHS = {('rotor', 'positions'): 3, ('fan', 'positions'): 3, ('frame', 'arms'): 2, ('neuralfoil', 'shape.points'): 2}


def _choices():
    '''(label group, key) -> the words it may be'''
    STB, SZ, MP, MF, S = Main.STB, Main.SZ, Main.MP, Main.MF, Main.SOLVER_CHOICES
    own = {'aero_model': S['aero'], 'weight_model': S['weight'], 'rotor_model': S['rotor'],
           'inflow_model': S['inflow'], 'wake_model': S['wake']}
    out = {('aircraft', 'design'): Main.DESIGNS, ('surface', 'role'): Main.SURFACE_ROLES,
           ('rotor', 'role'): Main.ROTOR_ROLES, ('fan', 'role'): Main.FAN_ROLES,
           ('rotor', 'hover_control'): STB.CONTROLS_HOVER,
           ('fuselage', 'nose'): ('parabolic', 'conical'), ('body', 'nose'): ('parabolic', 'conical'),
           ('frame', 'layout'): MF.LAYOUTS, ('frame', 'arm_section'): MF.SECTIONS,
           ('solvers', 'scope'): Main.SCOPES, ('material', 'kind'): MAT.KINDS, ('airfoil', 'kind'): AFL.KINDS,
           ('neuralfoil', 'shape.kind'): ('naca', 'library', 'file'),
           ('mission', 'transition'): Main.TRANSITION_POWER, ('segment', 'kind'): MP.SEGMENT_TYPES,
           ('hover', 'controller'): STB.CONTROLLERS, ('forward', 'attitude'): STB.ATTITUDE_RULES,
           ('forward', 'control'): STB.CONTROL_RULES, ('forward', 'gains'): STB.GAIN_RULES,
           ('performance', 'method'): SZ.METHODS, ('sizing', 'to_kind'): SZ.DISTANCES,
           ('sizing', 'ldg_kind'): SZ.DISTANCES, ('sizing', 'drag_rule'): SZ.DRAG_RULES, ('sizing', 'basis'): SZ.BASES,
           ('sizing', 'axis'): SZ.AXES, ('resize', 'arm'): SZ.ARMS, ('resize', 'margin_at'): SZ.MARGIN_AT,
           ('resize', 'wing'): SZ.WING_AREAS, ('resize', 'move'): SZ.MOVES, ('resize', 'htail'): SZ.TAIL_RULES,
           ('resize', 'vtail'): SZ.TAIL_RULES, ('resize', 'gives'): SZ.GIVES, ('resize', 'conflict'): SZ.CONFLICTS,
           ('resize', 'fuselage'): SZ.FUSELAGE_RULES, ('resize', 'battery'): SZ.BATTERIES,
           ('resize', 'propulsion'): SZ.PROPULSIONS, ('resize', 'prop_by'): SZ.ROTOR_BY,
           ('resize', 'lift_by'): SZ.ROTOR_BY, ('resize', 'rotor_rule'): SZ.ROTOR_RULES,
           ('resize', 'rotor_mass'): SZ.ROTOR_MASSES}
    for solver in S:
        out[('solvers', solver)] = S[solver]
    for group in ('fuselage', 'body', 'surface', 'rotor'):
        for key, words in own.items():
            out[(group, key)] = words
    return out


class SheetError(ValueError):
    '''the problems of a sheet (Problem rows, in the order of their lines); its text lists them, one a line'''

    def __init__(self, problems):
        self.problems = sorted(problems, key=lambda p: (p.line == 0, p.line))
        super().__init__(report(self.problems))


def report(problems):
    '''the problems as lines of text: "line 12 (rotor: lift, rpm): ..."'''
    out = []
    for p in problems:
        where = ', '.join(x for x in (p.part, p.param) if x)
        head = ('line %d' % p.line) if p.line else ''
        if where:
            head = ('%s (%s)' % (head, where)) if head else where
        out.append(('%s: %s' % (head, p.text)) if head else p.text)
    return '\n'.join(out)


def defaults():
    '''(aircraft dict, analysis) a sheet starts from: no components, materials or airfoils; default settings'''
    ac = Main.template('empty')
    ac['materials'], ac['airfoils'] = {}, {}
    an = {k: copy.deepcopy(v) for k, v in (('flight', Main.FLIGHT), ('rotor', Main.ROTOR), ('wake', Main.WAKE),
                                            ('mission', Main.MISSION), ('stability', Main.STABILITY),
                                            ('hover', Main.HOVER), ('forward', Main.TRANSITION),
                                            ('performance', Main.PERFORMANCE), ('sizing', Main.SIZING),
                                            ('resize', Main.RESIZE))}
    an['flight']['alpha'] = list(an['flight']['alpha'])
    an['rotor']['theta_sweep'] = list(an['rotor']['theta_sweep'])
    return ac, an


class _Reader:
    def __init__(self):
        self.problems, self.notes = [], []
        self.choices = _choices()

    def bad(self, cell, text):
        self.problems.append(Problem(cell.line, cell.part, cell.param, text))

    def value(self, cell, group):
        '''(path, value) of a cell of a part of the label group (None after a problem)'''
        res = resolve(group, cell.param)
        if res is None:
            self.bad(cell, 'unknown parameter "%s" of %s' % (cell.param, cell.part))
            return None
        g, key, path = res
        found = label(g, key) if g else None
        kind, unit = (found[2], found[1]) if found else (None, '')
        try:
            v = decode(cell.value, kind)
        except ValueError as err:
            self.bad(cell, str(err))
            return None
        if cell.unit:
            if kind in ('text', 'choice', 'optional text', 'bool', 'none') or (found is None):
                self.bad(cell, 'a value of this kind has no unit (the unit column must be blank)')
                return None
            try:
                f = factor(cell.unit, unit)
            except ValueError as err:
                hint = (' (is it the rest of a list? In a file separated by semicolons a list must be in quotes)'
                        if cell.unit[:1].isdigit() or cell.unit[:1] in '-.' else '')
                self.bad(cell, str(err) + hint)
                return None
            if f != 1.0:
                if (g, key) in WIDTHS and unit == '':
                    self.bad(cell, 'this list mixes units: give it in the units of the description')
                    return None
                v = _scaled(v, f)
        words = self.choices.get((g, key))
        if words is not None and v is not None and v not in words:
            self.bad(cell, '"%s" is not one of %s' % (v, ', '.join(words)))
            return None
        if (g, key) in LENGTHS and v is not None and len(v) != LENGTHS[(g, key)]:
            self.bad(cell, 'needs %d numbers, not %d' % (LENGTHS[(g, key)], len(v)))
            return None
        if (g, key) in WIDTHS and v is not None and any(len(p) != WIDTHS[(g, key)] for p in v):
            self.bad(cell, 'every point needs %d numbers (separated by commas; points by semicolons)' % WIDTHS[(g, key)])
            return None
        return path, v


def _scaled(v, f):
    '''v x f (12 digits: 828 mm comes out as 0.828 m, not 0.8280000000000001)'''
    if v is None or isinstance(v, bool):
        return v
    if isinstance(v, (int, float)):
        return float('%.12g' % (float(v) * f))
    return [_scaled(u, f) for u in v]


def _put(target, path, value, make=None):
    '''target[path[0]][path[1]]... = value; make(key) gives a missing nested dict (None: an empty one); list
    indices grow the list with None'''
    d = target
    for i, k in enumerate(path[:-1]):
        nxt = path[i + 1]
        if isinstance(k, int):
            while len(d) <= k:
                d.append(None)
            if d[k] is None:
                d[k] = {}
            d = d[k]
            continue
        if d.get(k) is None:
            d[k] = [] if isinstance(nxt, int) else ((make(k) if make else None) or {})
        d = d[k]
    d[path[-1]] = value


def _norm(param):
    return ' '.join(str(param).split())


def _collect(r, cells):
    '''({(kind, name): [cells with a value]} of the detailed part, [cells of the spec part])'''
    parts, seen, spec = {}, {}, []
    for c in cells:
        if c.part.startswith('#'):
            continue
        p = part_of(c.part) if c.part else None
        if p is None:
            r.bad(c, 'unknown part "%s"' % c.part if c.part else 'the part is empty')
            continue
        if p[0] == SPEC:
            spec.append(c)
            continue
        if c.source.lower() not in SOURCES:
            r.bad(c, 'the source must be typed, estimated or spec (or blank)')
        if not c.param:
            r.bad(c, 'the parameter is empty')
            continue
        if c.value == '':
            continue                              # (not given)
        key = (p, _norm(c.param))
        if key in seen:
            r.bad(c, 'given twice (also in line %d)' % seen[key])
            continue
        seen[key] = c.line
        parts.setdefault(p, []).append(c)
    return parts, spec


def _apply(r, parts, ac, an, merge):
    '''
    Put the cells of the parts into the design. merge False (no spec part): the collections are exactly the parts
    given; merge True: the parts change what ac and an hold, or add to it.
    '''
    numbered = {'loading case': {}, 'segment': {}}
    results, extra_an, extra_ac = {}, {}, {}
    if not merge:
        for key in ('surfaces', 'bodies', 'rotors', 'fans', 'materials', 'airfoils'):
            ac[key] = {}
        ac['point_masses'] = []
    for (kind, name), cells_of in parts.items():
        group = group_of(kind)
        if kind in SINGLE:
            where, key, _ = SINGLE[kind]
            target = (ac if where == 'aircraft' else an)
            d = target if key is None else target[key]
            for c in cells_of:
                got = r.value(c, group)
                if got is not None:
                    _put(d, got[0], got[1])
        elif kind in ('surface', 'body', 'rotor', 'fan'):
            comps = ac.setdefault(NAMED[kind][0], {})
            comps[name] = _component(r, kind, cells_of, comps.get(name))
        elif kind == 'point mass':
            found = [i for i, pm in enumerate(ac['point_masses']) if pm[0] == name]
            pm = _point_mass(r, name, cells_of, ac['point_masses'][found[0]] if found else None)
            if pm is not None:
                if found:
                    ac['point_masses'][found[0]] = pm
                else:
                    ac['point_masses'].append(pm)
        elif kind == 'material':
            ac['materials'][name] = _material(r, cells_of, ac['materials'].get(name))
        elif kind == 'airfoil':
            ac['airfoils'][name] = _airfoil(r, cells_of, ac['airfoils'].get(name))
        elif kind in NUMBERED:
            numbered[kind][name] = cells_of
        else:                                     # results, analysis, other: any parameter
            d = {}
            for c in cells_of:
                got = r.value(c, None)
                if got is not None:
                    _put(d, got[0], got[1])
            if kind == 'results':
                results[name] = d
            else:
                (extra_an if kind == 'analysis' else extra_ac)[name] = d['value'] if list(d) == ['value'] else d
    ac.update(extra_ac)
    names = {pm[0] for pm in ac['point_masses']}
    if merge:                                     # (the point masses of the loading cases are checked at the end)
        _merge_numbered(r, 'loading case', numbered['loading case'], ac['loading_cases'])
        _merge_numbered(r, 'segment', numbered['segment'], an['mission']['segments'])
    else:
        cases = {n: _numbered(r, 'loading case', c) for n, c in numbered['loading case'].items()}
        _references(r, names, cases, parts)
        ac['loading_cases'] = _in_order(r, 'loading case', cases)
        segments = _in_order(r, 'segment', {n: _numbered(r, 'segment', c) for n, c in numbered['segment'].items()})
        if an['mission'].get('segments', []) is None:       # (the row  mission, segments, none)
            if segments:
                r.problems.append(Problem(0, 'mission', EMPTY_SEGMENTS, 'says there are no segments, but segment rows '
                                                                        'are given'))
            an['mission']['segments'] = []
        elif segments:
            an['mission']['segments'] = segments
    if results:
        an['results'] = dict(an.get('results') or {}, **results)
    an.update(extra_an)


def _merge_numbered(r, kind, found, items):
    '''change the numbered rows of items (a list) by the cells found {number: cells}; new ones follow without a gap'''
    for n in sorted(found):
        cells_of = found[n]
        if n <= len(items):
            _fill(r, items[n - 1], NUMBERED[kind], cells_of)
        elif n == len(items) + 1:
            items.append(_numbered(r, kind, cells_of))
        else:
            r.problems.append(Problem(cells_of[0].line, part_text(kind, n), '', 'is not the next %s: there are %d'
                                      % (kind, len(items))))


def build(cells):
    '''(design file, notes) of the cells of a sheet; SheetError with every problem'''
    r = _Reader()
    parts, spec_cells = _collect(r, cells)
    if not any(c.value != '' for c in spec_cells):
        for p, cells_of in parts.items():
            for c in cells_of:
                if c.source.lower() == 'estimated':
                    r.notes.append('line %d (%s, %s): marked estimated, taken as written (the sheet has no spec part to '
                                   'work it out from)' % (c.line, c.part, c.param))
        ac, an = defaults()
        _apply(r, parts, ac, an, merge=False)
        return _finish(r, ac, an)
    return _build_spec(r, parts, spec_cells)


def _finish(r, ac, an):
    _library(r, ac)
    if r.problems:
        raise SheetError(r.problems)
    try:
        aircraft = Main.upgrade(ac)
        Main.placements(aircraft)
    except (ValueError, KeyError, TypeError, IndexError) as err:
        what = ('entry %s is missing' % err) if isinstance(err, KeyError) else str(err)
        raise SheetError([Problem(0, '', '', 'the design cannot be used: %s' % what)])
    return dict(aircraft, analysis=an), r.notes


def _build_spec(r, parts, spec_cells):
    '''a sheet with a spec part: see the module notes'''
    from Sheet.SpecParse import read_spec, LATER
    from Sheet.Estimate import estimate
    spec, given, problems = read_spec(spec_cells)
    r.problems += problems
    first = spec_cells[0].line
    for key in ('layout', 'span'):
        if key not in spec and not any(p.param == key for p in problems):
            r.problems.append(Problem(first, SPEC, key, 'the spec part needs its %s' % key))
    if spec.get('layout') in LATER:
        r.problems.append(Problem(first, SPEC, 'layout', 'the layout %s is estimated from Stage 3 of '
                                                         'Docs/Parameter_Sheet_Plan.md on; this version estimates a '
                                                         'quadplane or a fixed wing' % spec['layout']))
    typed = {p: [c for c in cs if c.source.lower() not in DERIVED] for p, cs in parts.items()}
    typed = {p: cs for p, cs in typed.items() if cs}
    derived = [c for cs in parts.values() for c in cs if c.source.lower() in DERIVED]
    ac, an = defaults()
    ac['loading_cases'] = []
    _apply(r, typed, ac, an, merge=True)          # (also when the spec part has problems: every one is listed)
    if r.problems:
        raise SheetError(r.problems)
    keys = {(part_text(*p), _norm(c.param)) for p, cs in typed.items() for c in cs}
    try:
        e = estimate(spec, ac, an, keys)
    except (ValueError, KeyError, TypeError, IndexError, ZeroDivisionError) as err:
        what = ('entry %s is missing' % err) if isinstance(err, KeyError) else str(err)
        raise SheetError([Problem(first, SPEC, '', 'the design cannot be worked out from the spec part: %s' % what)])
    _apply(r, typed, ac, an, merge=True)
    _references(r, {pm[0] for pm in ac['point_masses']}, dict(enumerate(ac['loading_cases'], 1)), parts)
    ac.pop('spec', None)
    ac.pop('estimated', None)
    data, notes = _finish(r, ac, an)
    rows = {(row.part, row.param): row for row in to_rows(data) if not row.part.startswith('#')}
    marks = {}
    for key, row in rows.items():
        if key in keys:
            continue
        kind, rule = e.marks.get(key, ('estimated', ''))
        marks[mark_key(*key)] = dict(kind=kind, rule=rule, value=row.value)
    gone, changed = [], []
    for c in derived:
        key = (part_text(*part_of(c.part)), _norm(c.param))
        row = rows.get(key)
        if row is None:
            gone.append('line %d (%s, %s)' % (c.line, c.part, c.param))
            continue
        got = r.value(c, group_of(part_of(c.part)[0]))
        found = label(*resolve(group_of(part_of(c.part)[0]), key[1])[:2]) if got else None
        if got is not None and encode(got[1], found[2] if found else None) != row.value:
            changed.append('line %d (%s, %s) %s -> %s' % (c.line, c.part, c.param, c.value, row.value))
    if changed:
        notes.append('%d rows marked estimated or spec differ from the new estimate (the spec part changed, or they were '
                     'edited without writing typed in their source); the new values are used: %s%s'
                     % (len(changed), '; '.join(changed[:12]), '; ...' if len(changed) > 12 else ''))
    if gone:
        notes.append('%d rows marked estimated or spec belong to nothing the new estimate has, and are not used (write '
                     'typed in their source to keep them): %s%s' % (len(gone), '; '.join(gone[:12]),
                                                                    '; ...' if len(gone) > 12 else ''))
    if r.problems:
        raise SheetError(r.problems)
    data['spec'] = given
    data['estimated'] = marks
    return data, e.notes + notes


def _first(r, cells_of, group, param):
    '''the value of one parameter of a part (None when it is not given or cannot be read)'''
    for c in cells_of:
        if _norm(c.param) == param:
            got = r.value(c, group)
            return got[1] if got else None
    return None


def _fill(r, d, group, cells_of, skip=(), make=None):
    for c in cells_of:
        if _norm(c.param) in skip:
            continue
        got = r.value(c, group)
        if got is not None:
            _put(d, got[0], got[1], make)


def _component(r, kind, cells_of, existing=None):
    group = NAMED[kind][1]
    role = _first(r, cells_of, group, 'role') if kind != 'body' else None
    comp = existing if existing is not None else Main.new_component(NAMED[kind][0], role)
    if existing is not None and role is not None:
        comp['role'] = role
    params = {_norm(c.param) for c in cells_of}

    def make(key):
        if key == 'control':
            return Main.control_for(comp.get('role')) or dict(cf=0.25, span0=0.0, span1=1.0, d_max=20.0)
        if key == 'structure':
            return copy.deepcopy(Main.STRUCTURE)
        return None
    _fill(r, comp, group, cells_of, skip=('role',), make=make)
    for key in ('control', 'structure'):
        if key in params and any(p.startswith(key + '.') for p in params):
            c = next(c for c in cells_of if _norm(c.param) == key)
            r.bad(c, 'is none, but %s.* rows are given too' % key)
    if kind == 'surface':
        sections = comp.get('sections') or []
        for i, s in enumerate(sections):
            missing = [k for k in ('span', 'c_tip') if s is None or k not in s]
            if missing:
                r.problems.append(Problem(cells_of[0].line, cells_of[0].part, 'added section %d' % (i + 1),
                                          'needs %s (added sections are numbered 1, 2, 3 without a gap)'
                                          % ' and '.join(missing)))
        comp['sections'] = [s for s in sections if s is not None]
    return comp


def _point_mass(r, name, cells_of, existing=None):
    d = {}
    if existing is not None:
        d = dict(mass=existing[1], position=list(existing[2]), useful=existing[3])
    _fill(r, d, 'point mass', cells_of)
    missing = [k for k in ('mass', 'position') if k not in d]
    if missing:
        r.problems.append(Problem(cells_of[0].line, cells_of[0].part, '', 'needs %s' % ' and '.join(missing)))
        return None
    useful = d.get('useful', name.lower() in Main.USEFUL_NAMES)
    return (name, d['mass'], tuple(d['position']), bool(useful))


def _material(r, cells_of, existing=None):
    d = dict(existing) if existing is not None else dict(kind='other', note='')
    _fill(r, d, 'material', cells_of)
    if 'rho' not in d:
        r.problems.append(Problem(cells_of[0].line, cells_of[0].part, 'rho', 'a material needs its density rho'))
    return d


def _airfoil(r, cells_of, existing=None):
    kind = _first(r, cells_of, 'airfoil', 'kind') or (existing or {}).get('kind') or 'simple'
    if existing is not None and existing.get('kind', 'simple') == kind:
        d = copy.deepcopy(existing)
    elif kind == 'table':
        d = dict(kind='table', tc=0.12, x_tc=0.3, note='', polars=[])
    else:
        d = AFL.Simple()
    d['kind'] = kind
    _fill(r, d, 'airfoil', cells_of, skip=('kind',))
    if kind == 'table':
        polars = d.get('polars') or []
        if not polars:
            r.problems.append(Problem(cells_of[0].line, cells_of[0].part, '', 'a table airfoil needs its polars '
                                                                              '(rows polar 1.Re, polar 1.alpha, ...)'))
        for i, p in enumerate(polars):
            missing = [k for k in ('Re', 'alpha', 'Cl', 'Cd') if p is None or k not in p]
            if missing:
                r.problems.append(Problem(cells_of[0].line, cells_of[0].part, 'polar %d' % (i + 1),
                                          'needs %s (polars are numbered 1, 2, 3 without a gap)' % ', '.join(missing)))
        d['polars'] = [p for p in polars if p is not None]
    elif any(_norm(c.param).startswith(('polar ', 'neuralfoil.')) for c in cells_of):
        r.problems.append(Problem(cells_of[0].line, cells_of[0].part, 'kind', 'polars need kind = table'))
    return d


def _numbered(r, kind, cells_of):
    group = NUMBERED[kind]
    if kind == 'segment':
        seg_kind = _first(r, cells_of, group, 'kind')
        if seg_kind is None:
            r.problems.append(Problem(cells_of[0].line, cells_of[0].part, 'kind', 'a segment needs its type (kind)'))
        d = Main.segment(seg_kind or 'hover')
        _fill(r, d, group, cells_of, skip=('kind',))
        return d
    d = dict(present=True, x=None)
    _fill(r, d, group, cells_of)
    missing = [k for k in ('case', 'item') if k not in d]
    if missing:
        r.problems.append(Problem(cells_of[0].line, cells_of[0].part, '', 'needs %s' % ' and '.join(missing)))
    return d


def _in_order(r, kind, found):
    '''the numbered parts as a list; a gap is a problem'''
    if not found:
        return []
    n = max(found)
    gaps = [i for i in range(1, n + 1) if i not in found]
    if gaps:
        r.problems.append(Problem(0, part_text(kind, gaps[0]), '', 'is missing: %s rows are numbered 1, 2, 3 without a '
                                                                   'gap (the last is %d)' % (kind, n)))
    return [found[i] for i in sorted(found)]


def _library(r, ac):
    '''materials and airfoils named but not defined: from the template, else from the library'''
    used_mats = set()
    blocks = [ac['fuselage'], ac['frame'], ac['structure']] + list(ac['bodies'].values())
    blocks += [s['structure'] for s in ac['surfaces'].values() if s.get('structure')]
    for b in blocks:
        used_mats |= {v for k, v in b.items() if k.startswith('mat_') and v}
    used_foils = {c.get('airfoil_name') for group in ('surfaces', 'rotors') for c in ac[group].values()} - {None}
    for names, own, template, library, what in ((used_mats, ac['materials'], Main.MATERIALS, MAT.library, 'Material'),
                                                (used_foils, ac['airfoils'], Main.AIRFOILS, AFL.library, 'Airfoil')):
        for name in sorted(n for n in names if n not in own):
            if name in template:
                own[name] = copy.deepcopy(template[name])
                r.notes.append('%s "%s" is not in the sheet: taken from the template' % (what, name))
                continue
            lib = library()
            if name in lib:
                own[name] = copy.deepcopy(lib[name])
                r.notes.append('%s "%s" is not in the sheet: taken from the library' % (what, name))
            else:
                r.problems.append(Problem(0, '', '', '%s "%s" is named but neither the sheet nor the library has it'
                                                     % (what, name)))


def _references(r, names, cases, parts):
    '''the loading cases {number: row} name point masses that are there'''
    for n, case in sorted(cases.items()):
        if case.get('item') and case['item'] not in names:
            cells_of = parts.get(('loading case', n)) or []
            line = next((c.line for c in cells_of if c.param.strip() == 'item'), 0)
            r.problems.append(Problem(line, part_text('loading case', n), 'item',
                                      'there is no point mass "%s"' % case['item']))

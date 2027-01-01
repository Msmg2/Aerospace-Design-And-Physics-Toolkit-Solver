'''
The spec part of a parameter sheet read into numbers (Docs/Parameter_Sheet_Plan.md, Stage 2).

read_spec(cells)   -> (spec, given, problems): spec {key: value in the units of ADAPTS}, given {key: dict(value,
                      unit)} as typed (kept in the design file and written back by Export), problems
prop(text, unit)   (diameter, pitch) [m] of "8x4.5", "8 x 4.5", "8*4.5" or "8045" (inches unless unit is mm or cm)
motor(text)        (stator diameter [mm], stator height [mm], KV) of "2807 1300KV"; a part not given is None
battery(text)      (cells, capacity [mAh]) of "6S 5000mAh", "6s 5Ah", "4S3300"
LAYOUTS            the layouts this stage estimates; multicopter and edf_jet come with Stage 3
'''
import re

from Sheet.Labels import SPEC
from Sheet.Units import factor
from Sheet.CsvFile import Problem
from Sheet.Rows import decode

LAYOUTS = ('quadplane', 'fixed_wing')
LATER = ('multicopter', 'edf_jet')
TAILS = ('conventional', 't_tail', 'v_tail', 'inverted_v', 'twin_fin', 'none')
MATERIALS = ('epo_foam', 'epp_foam', 'balsa', 'composite')
CHOICES = {'layout': LAYOUTS + LATER, 'tail': TAILS, 'material': MATERIALS}
INCH = 0.0254


def prop(text, unit=''):
    '''(diameter, pitch) in m'''
    t = str(text).strip().lower().replace(' ', '')
    m = re.match(r'^(\d+(?:\.\d+)?)[x*](\d+(?:\.\d+)?)$', t)
    if m:
        d, p = float(m.group(1)), float(m.group(2))
    elif re.match(r'^\d{4}$', t):
        d, p = int(t[:2]) / 10.0, int(t[2:]) / 10.0
    else:
        raise ValueError('"%s" is not diameter x pitch, such as 8x4.5' % text)
    u = (unit or 'in').strip().lower()
    scale = {'in': INCH, 'inch': INCH, '"': INCH, 'mm': 1e-3, 'cm': 1e-2, 'm': 1.0}.get(u)
    if scale is None:
        raise ValueError('a propeller is given in in, mm or cm, not "%s"' % unit)
    if not (d > 0 and p > 0):
        raise ValueError('a propeller needs a diameter and a pitch above zero')
    return d * scale, p * scale


def motor(text):
    '''(stator diameter mm, stator height mm, KV); a part the text does not give is None'''
    t = str(text).strip()
    kv = re.search(r'(\d+(?:\.\d+)?)\s*kv\b', t, re.I)
    rest = t[:kv.start()] + t[kv.end():] if kv else t
    size = re.search(r'(?<!\d)(\d{2})(\d{2})(?!\d)', rest)
    if not kv and not size:
        raise ValueError('"%s" is neither a stator size (such as 2807) nor a KV (such as 1300KV)' % text)
    return ((float(size.group(1)), float(size.group(2))) if size else (None, None)) + (float(kv.group(1)) if kv else None,)


def battery(text):
    '''(cells, capacity in mAh)'''
    t = str(text).strip()
    cells = re.search(r'(\d+)\s*s\b|(\d+)\s*s(?=\d)', t, re.I)
    cap = re.search(r'(\d+(?:\.\d+)?)\s*(mah|ah)?\s*$', t[cells.end():] if cells else t, re.I)
    if not cells or not cap:
        raise ValueError('"%s" is not cells and capacity, such as 6S 5000mAh' % text)
    n = int(cells.group(1) or cells.group(2))
    c = float(cap.group(1))
    unit = (cap.group(2) or '').lower()
    mah = c * 1000.0 if unit == 'ah' or (not unit and c < 100) else c
    if n < 1 or mah <= 0:
        raise ValueError('a battery needs at least one cell and a capacity above zero')
    return n, mah


def read_spec(cells):
    '''the cells of the part spec -> (spec, given, problems); see the module notes'''
    spec, given, problems = {}, {}, []

    def bad(c, text):
        problems.append(Problem(c.line, c.part, c.param, text))
    for c in cells:
        key = ' '.join(c.param.split())
        if key not in SPEC:
            bad(c, 'unknown row "%s" of the spec part' % key)
            continue
        if c.value == '':
            continue
        if key in given:
            bad(c, 'given twice in the spec part')
            continue
        description, unit, kind = SPEC[key]
        try:
            if kind == 'prop':
                value = prop(c.value, c.unit)
            elif kind == 'motor':
                value = motor(c.value)
            elif kind == 'battery':
                value = battery(c.value)
            else:
                value = decode(c.value, kind)
                if kind in ('number', 'int') and c.unit:
                    f = factor(c.unit, unit)
                    value = float('%.12g' % (value * f)) if f != 1.0 else value
                elif c.unit and kind not in ('number', 'int'):
                    raise ValueError('a value of this kind has no unit')
                if kind == 'choice':
                    value = value.lower()
                    if value not in CHOICES[key]:
                        raise ValueError('"%s" is not one of %s' % (value, ', '.join(CHOICES[key])))
                if kind in ('number', 'int') and key != 'cg' and not value > 0:
                    raise ValueError('must be above zero')
        except ValueError as err:
            bad(c, str(err))
            continue
        spec[key] = value
        given[key] = dict(value=c.value, unit=c.unit)
    return spec, given, problems

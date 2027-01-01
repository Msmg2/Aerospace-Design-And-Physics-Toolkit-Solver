'''
Reading polar files into an AirfoilTable.

LoadPolar   one file -> a list of polars. Reads XFOIL and XFLR5 exports, or any
            text / CSV table whose header row names alpha, cl, cd (and cm)
LoadPolars  one or more files -> AirfoilTable (AirfoilModels.py)
_split, _header_key, _reynolds_from_name, _NUMBER, _COLUMNS, _UNIT :
            parsing helpers

Part of the Aerodynamics folder; overview in Aerodynamics.py, section 3.
'''
import math
import os
import re

from Airfoil.AirfoilModels import AirfoilTable


_NUMBER = r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?'
_COLUMNS = dict(alpha='alpha', aoa='alpha', alfa='alpha', cl='Cl', cd='Cd', cm='Cm', cm025='Cm',
                cmc4='Cm', re='Re', reynolds='Re')
_UNIT = re.compile(r'[\(\[\{]([^\)\]\}]*)[\)\]\}]')       # a unit in brackets: "(deg)", "[-]"


def _split(line):
    '''cells of a table line: separated by , ; or tab when the line has one, else by blanks'''
    for sep in (';', ',', '\t'):
        if sep in line:
            cells = [c.strip() for c in line.split(sep)]
            return [c.replace(',', '.') for c in cells] if sep == ';' else cells
    return line.split()


def _header_key(cell):
    '''
    Column name of a header cell: lower case, letters and digits only, a
    unit in brackets dropped ("Alpha (deg)" -> "alpha", "AoA [deg]" -> "aoa")
    '''
    return re.sub(r'[^a-z0-9]', '', _UNIT.sub('', cell).lower())


def _reynolds_from_name(path):
    '''
    Reynolds number from a file name, or None when the name does not give
    it clearly (LoadPolar then asks for it):
        "..._Re200k", "..._Re_500k", "..._re2M"    thousands, millions
        "..._re3e5", "..._Re=1.5e6"                with an exponent
        "..._Re100000"                             the number itself (1000 or more)
        "NACA 2412_T1_Re0.200_M0.00_N9.0"          XFLR5: a decimal number below
                                                   100 is in millions
        "xf-n2412-il-200000"                       airfoiltools: a lone 5 to 8
                                                   digit number
    "Re" must start the name or follow a blank, "_", "-" or ".". A whole
    number below 1000 after it ("Re200") is ambiguous, and a value outside
    1e3 to 1e9 is not believed: both give None.
    '''
    stem = os.path.splitext(os.path.basename(str(path)))[0]
    m = re.search(r'(?:^|[ _\-.])re(?:ynolds)?[ _=\-]*(\d+(?:\.\d*)?|\.\d+)(?:e([-+]?\d+))?([km])?'
                  r'(?![a-z0-9])', stem, re.IGNORECASE)
    if m:
        number, exponent, suffix = m.groups()
        value = float(number)
        if exponent is not None and suffix is not None:
            return None
        if exponent is not None:
            value *= 10.0 ** int(exponent)
        elif suffix is not None:
            value *= 1e3 if suffix.lower() == 'k' else 1e6
        elif '.' in number:
            if value >= 100.0:
                return None
            value *= 1e6
        elif value < 1000.0:
            return None
    else:
        m = re.search(r'(?<!\d)(\d{5,8})(?!\d)', stem)
        if not m:
            return None
        value = float(m.group(1))
    return value if 1e3 <= value <= 1e9 else None


def LoadPolar(path, Re=None):
    '''
    Read a polar file. Understood are
    * XFOIL polar save files and XFLR5 polar exports (text or CSV): the
      Reynolds number and the airfoil name are taken from their header
    * any text / CSV table with a header row that names the columns alpha
      (or aoa), cl, cd and optionally cm, in any order, separated by commas,
      semicolons (decimal commas allowed), tabs or blanks. A unit in
      brackets after a name is allowed ("Alpha (deg)"); alpha in radians
      ("alpha [rad]") is converted to degrees. A column re (or reynolds)
      splits the file into one polar per Reynolds number
    * files with several such blocks one after the other

    Re : Reynolds number for a file that does not state it. When it is None
         the file name is tried (_reynolds_from_name: "..._Re200k",
         "..._Re0.200_..." in millions, a 5 to 8 digit number, ...); if the
         name does not give it clearly either, a ValueError asks for it.

    Returns a list of polars [dict(Re, alpha [deg], Cl, Cd, Cm, name)], ready
    for AirfoilTable(polars=...).
    '''
    with open(path, encoding='utf-8', errors='replace') as f:
        lines = f.read().splitlines()
    blocks, block, columns = [], None, None
    re_file, name = None, ''
    for line in lines:
        cells = _split(line.strip())
        keys = [_header_key(c) for c in cells]
        if ('alpha' in keys or 'aoa' in keys or 'alfa' in keys) and 'cl' in keys and 'cd' in keys:
            columns = {}
            for i, key in enumerate(keys):        # first column of each kind wins
                columns.setdefault(_COLUMNS.get(key), i)
            unit = _UNIT.search(cells[columns['alpha']])
            to_deg = 180.0 / math.pi if (unit and 'rad' in unit.group(1).lower()) else 1.0
            block = dict(Re=re_file, name=name, rows=[], to_deg=to_deg)
            blocks.append(block)
            continue
        if block is not None:
            try:
                row = {k: float(cells[i]) for k, i in columns.items() if k is not None}
            except (ValueError, IndexError):
                row = None
            if row is not None:
                block['rows'].append(row)
                continue
        # not a data row: header text
        m = re.search(r'\bRe\s*=\s*(\d+\.?\d*)\s*e\s*(\d+)', line)          # XFOIL: Re = 0.200 e 6
        if m:
            re_file = float(m.group(1)) * 10.0 ** int(m.group(2))
        else:
            m = re.search(r'\bRe(?:ynolds(?:\s+number)?)?\b\s*[=:,;]?\s*(%s)' % _NUMBER, line)
            if m and float(m.group(1)) > 0:
                re_file = float(m.group(1))
        m = re.search(r'(?:Calculated polar for|Airfoil)\s*[:,;]\s*(.+)', line)
        if m:
            name = m.group(1).strip(' ,;')
    polars = []
    for block in blocks:
        rows = block['rows']
        if len(rows) < 2:
            continue
        groups = {}
        for row in rows:
            groups.setdefault(row.get('Re', block['Re']), []).append(row)
        for re_p, group in groups.items():
            if re_p is None:
                re_p = Re if Re is not None else _reynolds_from_name(path)
            if re_p is None:
                raise ValueError('%s does not state its Reynolds number; please give it' % path)
            group.sort(key=lambda r: r['alpha'])
            polars.append(dict(Re=float(re_p), name=block['name'],
                               alpha=[r['alpha'] * block['to_deg'] for r in group],
                               Cl=[r['Cl'] for r in group],
                               Cd=[r['Cd'] for r in group], Cm=[r.get('Cm', 0.0) for r in group]))
    if not polars:
        raise ValueError('%s: no polar table found (it needs a header row with alpha, cl and cd, '
                         'followed by rows of numbers)' % path)
    return polars


def LoadPolars(paths, tc=0.12, x_tc=0.3, name=None, Re=None):
    '''
    AirfoilTable from one or more polar files (see LoadPolar), usually one
    file per Reynolds number. Re: for files that do not state it, either
    {path: Reynolds number} or one number for all of them. name defaults to
    the airfoil name found in the files.
    '''
    polars = []
    for path in ([paths] if isinstance(paths, str) else list(paths)):
        if Re is None or isinstance(Re, dict):
            re_p = None if Re is None else Re.get(path)
        else:
            try:
                re_p = float(Re)
            except (TypeError, ValueError):
                raise ValueError('LoadPolars: Re must be a number or a dict {path: Reynolds number}')
        polars += LoadPolar(path, re_p)
    if name is None:
        name = next((p['name'] for p in polars if p['name']), 'table')
    return AirfoilTable(polars=polars, tc=tc, x_tc=x_tc, name=name)

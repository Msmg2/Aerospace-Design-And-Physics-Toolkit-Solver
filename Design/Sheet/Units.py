'''
Units of a parameter sheet (Docs/Parameter_Sheet_Plan.md, Stage 1).

Every input of ADAPTS has one unit, its "ADAPTS unit" (Labels.py). A row of a sheet may give
its value in another unit of the same kind; convert() turns it into the ADAPTS unit. A blank
unit is the ADAPTS unit.

UNITS      {spelling: (dimension, factor)}: value in that unit x factor = value in the base unit
           of the dimension (SI, except the angle (deg), the rotor speed (rpm) and the time of a
           distance flown (km): there the base is ADAPTS's own)
lookup     (dimension, factor) of a spelling, or None
factor     the factor from the unit given to the ADAPTS unit; ValueError when the two units are not of
           one kind (a length cannot be given in kg) or the unit is not known
convert    (value, unit given, ADAPTS unit) -> the value in the ADAPTS unit (numbers in lists one by one)
'''
import math

_DEG = 180.0 / math.pi

# (dimension, factor to the base unit of that dimension), with the spellings of each
_TABLE = [
    # length, base m
    (('m', 'metre', 'metres', 'meter', 'meters'), 'length', 1.0),
    (('mm',), 'length', 1e-3),
    (('cm',), 'length', 1e-2),
    (('dm',), 'length', 0.1),
    (('km',), 'length', 1e3),
    (('in', 'inch', 'inches', '"'), 'length', 0.0254),
    (('ft', 'foot', 'feet', "'"), 'length', 0.3048),
    (('mi', 'mile', 'miles'), 'length', 1609.344),
    (('nmi', 'NM'), 'length', 1852.0),
    # area, base m^2
    (('m²', 'm2', 'm^2', 'sq m'), 'area', 1.0),
    (('cm²', 'cm2', 'cm^2'), 'area', 1e-4),
    (('mm²', 'mm2', 'mm^2'), 'area', 1e-6),
    (('dm²', 'dm2', 'dm^2'), 'area', 1e-2),
    (('in²', 'in2', 'in^2', 'sq in'), 'area', 0.0254 ** 2),
    (('ft²', 'ft2', 'ft^2', 'sq ft'), 'area', 0.3048 ** 2),
    # mass, base kg
    (('kg',), 'mass', 1.0),
    (('g', 'gram', 'grams'), 'mass', 1e-3),
    (('oz',), 'mass', 0.028349523125),
    (('lb', 'lbs', 'lbm'), 'mass', 0.45359237),
    # angle, base deg
    (('deg', '°', 'degree', 'degrees'), 'angle', 1.0),
    (('rad', 'radian', 'radians'), 'angle', _DEG),
    # per angle, base 1/rad
    (('1/rad', '/rad', 'per rad'), 'per angle', 1.0),
    (('1/deg', '/deg', 'per deg', '1/°'), 'per angle', _DEG),
    (('1/rad²', '1/rad2', '1/rad^2', '/rad²', '/rad2'), 'per angle squared', 1.0),
    (('1/deg²', '1/deg2', '1/deg^2', '/deg²', '/deg2'), 'per angle squared', _DEG ** 2),
    # speed, base m/s
    (('m/s', 'mps'), 'speed', 1.0),
    (('km/h', 'kph', 'kmh'), 'speed', 1.0 / 3.6),
    (('kn', 'kt', 'kts', 'knot', 'knots'), 'speed', 1852.0 / 3600.0),
    (('mph',), 'speed', 0.44704),
    (('ft/s', 'fps'), 'speed', 0.3048),
    (('ft/min', 'fpm'), 'speed', 0.3048 / 60.0),
    # acceleration, base m/s^2
    (('m/s²', 'm/s2', 'm/s^2'), 'acceleration', 1.0),
    # rotation speed, base rpm
    (('rpm', 'rev/min', '1/min'), 'rotation', 1.0),
    (('rps', 'rev/s'), 'rotation', 60.0),
    # frequency, base rad/s
    (('rad/s',), 'frequency', 1.0),
    (('Hz', 'hz'), 'frequency', 2.0 * math.pi),
    # power, base W
    (('W', 'watt', 'watts'), 'power', 1.0),
    (('kW',), 'power', 1e3),
    (('hp',), 'power', 745.69987158227),
    # time, base s
    (('s', 'sec', 'second', 'seconds'), 'time', 1.0),
    (('min', 'minute', 'minutes'), 'time', 60.0),
    (('h', 'hr', 'hour', 'hours'), 'time', 3600.0),
    # density, base kg/m^3
    (('kg/m³', 'kg/m3', 'kg/m^3'), 'density', 1.0),
    (('g/cm³', 'g/cm3', 'g/cm^3', 'g/cc'), 'density', 1e3),
    # areal density, base kg/m^2
    (('kg/m²', 'kg/m2', 'kg/m^2'), 'areal density', 1.0),
    (('g/m²', 'g/m2', 'g/m^2', 'gsm'), 'areal density', 1e-3),
    (('g/dm²', 'g/dm2', 'g/dm^2'), 'areal density', 0.1),
    (('oz/ft²', 'oz/ft2', 'oz/ft^2'), 'areal density', 0.028349523125 / 0.3048 ** 2),
    # pressure, stress and wing loading, base Pa = N/m^2
    (('Pa', 'N/m²', 'N/m2', 'N/m^2'), 'pressure', 1.0),
    (('kPa',), 'pressure', 1e3),
    (('MPa', 'N/mm²', 'N/mm2'), 'pressure', 1e6),
    (('GPa',), 'pressure', 1e9),
    (('psi',), 'pressure', 6894.757293168),
    (('kgf/m²', 'kgf/m2'), 'pressure', 9.80665),
    # specific energy, base Wh/kg
    (('Wh/kg',), 'specific energy', 1.0),
    (('kWh/kg',), 'specific energy', 1e3),
    (('J/kg',), 'specific energy', 1.0 / 3600.0),
    # power per force and per mass
    (('W/N',), 'power per force', 1.0),
    (('W/kg',), 'power per mass', 1.0),
    (('kW/kg',), 'power per mass', 1e3),
    # C-rate, base 1/h
    (('1/h', 'C', '/h'), 'rate per hour', 1.0),
    # moment of inertia, base kg m^2
    (('kg m²', 'kg m2', 'kg m^2', 'kg*m^2', 'kg.m²', 'kg.m2', 'kgm2'), 'inertia', 1.0),
    (('g cm²', 'g cm2', 'g*cm^2', 'g.cm2'), 'inertia', 1e-7),
    # gains (no other spelling)
    (('N m/rad', 'Nm/rad'), 'moment per angle', 1.0),
    (('N m s/rad', 'Nms/rad'), 'moment per rate', 1.0),
    # a plain number, base 1
    (('', '-', '1'), 'ratio', 1.0),
    (('%', 'percent'), 'ratio', 0.01),
]

UNITS = {}
for _names, _dim, _factor in _TABLE:
    for _name in _names:
        UNITS[_name] = (_dim, _factor)
_LOWER = {}
for _name, _value in UNITS.items():
    _LOWER.setdefault(_name.lower(), _value)


def lookup(unit):
    '''(dimension, factor) of a spelling, or None when it is not known (the case counts only where it must:
    mm and Mm, m and M are the same here)'''
    unit = ' '.join(str(unit or '').split())
    if unit in UNITS:
        return UNITS[unit]
    return _LOWER.get(unit.lower())


def factor(given, adapts):
    '''the factor that turns a value in the unit given into the ADAPTS unit (ValueError when they do not fit)'''
    given = ' '.join(str(given or '').split())
    if given == '' or given == adapts:
        return 1.0
    a, g = lookup(adapts), lookup(given)
    if g is None:
        raise ValueError('the unit "%s" is not known' % given)
    if a is None or a[0] != g[0]:
        raise ValueError('a value in "%s" cannot be turned into %s' % (given, ('"%s"' % adapts) if adapts else 'a plain number'))
    return g[1] / a[1]


def convert(value, given, adapts):
    '''
    The value (a number, None, or lists of them) in the ADAPTS unit. Numbers in lists are converted one by
    one; None stays None.
    '''
    f = factor(given, adapts)
    if f == 1.0:
        return value

    def one(v):
        if v is None or isinstance(v, bool) or not isinstance(v, (int, float)):
            return v
        return float(v) * f

    if isinstance(value, (list, tuple)):
        return [[one(u) for u in v] if isinstance(v, (list, tuple)) else one(v) for v in value]
    return one(value)

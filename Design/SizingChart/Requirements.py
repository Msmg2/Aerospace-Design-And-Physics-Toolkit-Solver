'''
What the design is asked to do: the requirements of the T/W against W/S chart, and the
presets that fill in the runway and safety values.

REQUIREMENTS         {key: (name, unit, symbol)}, in the order of the tables
SPEED_LIMITS         the requirements that only limit the wing loading
active(s)            the keys that are given (blank = not used)
check(s, winged)     ValueError when a value makes no sense or something is missing
PRESETS              {name: (performance settings, sizing settings)}
preset(name, lifted) the two dicts of values a preset fills in
The settings are Main.SIZING (requirements) and Main.PERFORMANCE (runway).
'''

REQUIREMENTS = {
    'V_stall': ('Stall speed', 'm/s', 'V_S'),
    'V_cruise': ('Cruise speed', 'm/s', 'V_C'),
    'V_max': ('Maximum speed', 'm/s', 'V_max'),
    's_to': ('Take-off distance', 'm', 's_TO'),
    's_ldg': ('Landing distance', 'm', 's_L'),
    'roc': ('Rate of climb', 'm/s', 'RC'),
    'ceiling': ('Service ceiling', 'm', 'h_s'),
    'n_turn': ('Sustained turn load factor', '', 'n'),
    'TW_hover': ('Hover thrust to weight', '', 'T/W'),
}
SPEED_LIMITS = ('V_stall', 's_ldg')               # vertical lines of the chart
DISTANCES = {'total': 'Total over the obstacle', 'ground': 'Ground run only'}
DRAG_RULES = {'size': 'Fuselage, tails and booms keep their drag area',
              'constant': 'CD0 constant (textbook)'}
BASES = {'static': 'Static thrust at sea level', 'own': 'Each at its own speed and altitude'}
AXES = {'TW': 'T/W', 'PW': 'P/W'}

_COMMON = dict(V_app=1.3, gamma_app=3.0, roc_service=0.5)
PRESETS = {
    'Paved runway': (dict(_COMMON, mu_roll=0.04, mu_brake=0.3, h_obst=15.0), dict(TW_hover=1.5)),
    'Grass field': (dict(_COMMON, mu_roll=0.08, mu_brake=0.2, h_obst=15.0), dict(TW_hover=1.5)),
    'Small UAV': (dict(_COMMON, mu_roll=0.04, mu_brake=0.3, h_obst=10.0), dict(TW_hover=1.3)),
}


def preset(name, lifted=True):
    '''(performance values, sizing values) of a preset; the hover T/W only for a design with lift rotors'''
    perf, size = PRESETS[name]
    return dict(perf), dict(size) if lifted else {}


def active(s):
    return [key for key in REQUIREMENTS if s.get(key) is not None]


def check(s):
    '''ValueError with a sentence the user can act on'''
    for key in active(s):
        name = REQUIREMENTS[key][0]
        if not s[key] > 0:
            raise ValueError('Sizing: %s must be above 0 (blank = not used)' % name.lower())
    if s.get('n_turn') is not None:
        if s['n_turn'] < 1.0:
            raise ValueError('Sizing: the turn load factor must be at least 1')
        if s.get('V_turn') is None and s.get('V_cruise') is None:
            raise ValueError('Sizing: the turn needs a speed (its own, or a cruise speed)')
    for key, name in (('AR', 'aspect ratio'), ('taper', 'taper ratio'), ('CD0', 'CD0'), ('k', 'k'), ('CL_max', 'CL_max'),
                      ('eta_prop', 'propeller efficiency'), ('WS', 'chosen W/S'), ('TW', 'chosen T/W'), ('PW', 'chosen P/W'),
                      ('V_turn', 'turn speed'), ('V_roc', 'climb speed'), ('share_cruise', 'cruise share of the full thrust')):
        if s.get(key) is not None and not s[key] > 0:
            raise ValueError('Sizing: the %s must be above 0' % name)
    if s.get('eta_prop') is not None and s['eta_prop'] > 1.0:
        raise ValueError('Sizing: the propeller efficiency must be at most 1')
    if s['share_cruise'] > 1.0:
        raise ValueError('Sizing: the cruise share of the full thrust must be at most 1')
    lo, hi = s.get('WS_min'), s.get('WS_max')
    if (lo is not None and not lo > 0) or (hi is not None and not hi > (lo or 0.0)):
        raise ValueError('Sizing: the W/S range of the chart must be above 0 and grow')

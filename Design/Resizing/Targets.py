'''
What the resized design has to reach, and the ways to get there: the choices of the
Targets step of the GUI's Design mode, the values its drop-down fills in, and the check of the settings.

TARGETS        {key: (name, symbol)}: static margin and the two tail volume ratios
BATTERIES, PROPULSIONS, ROTOR_BY, ROTOR_MASSES, ROTOR_RULES
               the choices for the battery and the rotors (Powertrain.py)
FILLS          {name: values}: starting values and typical tail volumes by aircraft class
check(s)       ValueError when a setting makes no sense
wanted(s)      the targets that are given (blank = that part of the design stays)
The settings are Main.RESIZE.

Sources of FILLS: S. Gudmundsson, General Aviation Aircraft Design, 2nd ed., Table 11-4
(after Raymer); for the small UAV the middle of the ranges 0.30 to 0.60 and 0.02 to 0.05 of
"Basic Aircraft Design Rules" (MIT Unified Engineering, Lab 11 notes, 16 April 2009), which
also give a static margin of 0.05 to 0.15. Those notes measure the arm from the CG, the table
from the wing's quarter chord.
'''

TARGETS = {'SM': ('Static margin', 'SM'), 'V_H': ('Horizontal tail volume', 'V_H'), 'V_V': ('Vertical tail volume', 'V_V')}
TAILS = {'V_H': 'htail', 'V_V': 'vtail'}          # target: role of the surfaces it sizes

ARMS = {'quarter': 'Wing quarter chord', 'cg': 'CG'}
MARGIN_AT = {'design': 'CG of the design', 'cases': 'Most aft CG of all loading cases'}
WING_AREAS = {'chart': 'From the point of the chart', 'keep': 'As it is'}
MOVES = {'wing': 'Move the wing', 'mass': 'Move a point mass', 'both': 'Move wing and lift rotors'}
TAIL_RULES = {'area': 'Same place, new area', 'arm': 'Same area, new arm'}
GIVES = {'tails': 'The tail volumes', 'margin': 'The static margin', 'share': 'All by the same share'}
CONFLICTS = {'off': 'Only show the closest', 'warn': 'Let me use the closest', 'stop': 'Only give a message'}
FUSELAGE_RULES = {'keep': 'Keeps its length', 'stretch': 'Grows to carry the tail'}
BATTERIES = {'mission': 'For the typed mission', 'range': 'For the range', 'endurance': 'For the endurance', 'keep': 'Stays as it is'}
PROPULSIONS = {'both': 'Propellers and lift rotors', 'prop': 'Propellers only', 'none': 'None, only report'}
ROTOR_BY = {'radius': 'New diameter, same tip speed', 'rpm': 'New rpm, same diameter'}
ROTOR_MASSES = {'power': 'Goes with the power', 'torque': 'Goes with the torque', 'specific': 'From the W per kg', 'keep': 'Stays as typed'}
ROTOR_RULES = {'match': 'Match the need', 'grow': 'Only grow'}
CHOICES = dict(arm=ARMS, margin_at=MARGIN_AT, wing=WING_AREAS, move=MOVES, htail=TAIL_RULES, vtail=TAIL_RULES, gives=GIVES,
               conflict=CONFLICTS, fuselage=FUSELAGE_RULES, battery=BATTERIES, propulsion=PROPULSIONS, prop_by=ROTOR_BY,
               lift_by=ROTOR_BY, rotor_mass=ROTOR_MASSES, rotor_rule=ROTOR_RULES)

FILLS = {
    'Blank (keep the design)': dict(SM=None, V_H=None, V_V=None, payload=None, battery='keep', propulsion='none'),
    'Typical values': dict(SM=0.10, V_H=0.50, V_V=0.04, battery='mission', propulsion='both'),
    'Only the margin': dict(SM=0.10, V_H=None, V_V=None, payload=None, battery='keep', propulsion='none'),
    'Tails: small UAV': dict(V_H=0.45, V_V=0.035),
    'Tails: sailplane': dict(V_H=0.50, V_V=0.02),
    'Tails: homebuilt': dict(V_H=0.50, V_V=0.04),
    'Tails: general aviation, one engine': dict(V_H=0.70, V_V=0.04),
    'Tails: general aviation, two engines': dict(V_H=0.80, V_V=0.07),
    'Tails: agricultural': dict(V_H=0.50, V_V=0.04),
    'Tails: twin turboprop': dict(V_H=0.90, V_V=0.08),
}


def wanted(s):
    return [key for key in TARGETS if s.get(key) is not None]


def check(s):
    '''ValueError with a sentence the user can act on'''
    for key, choices in CHOICES.items():
        if s[key] not in choices:
            raise ValueError('Resizing: %s must be one of %s' % (key, ', '.join(choices)))
    if s['SM'] is not None and not -0.5 < s['SM'] < 1.0:
        raise ValueError('Resizing: the static margin is a fraction of the MAC, for example 0.10 for 10 %')
    for key in TAILS:
        if s[key] is not None and not 0.0 < s[key] < 5.0:
            raise ValueError('Resizing: the %s ratio must be above 0 (typical: 0.5 and 0.04)' % TARGETS[key][0].lower())
    for key, name in (('payload', 'payload'), ('range', 'range'), ('endurance', 'endurance'), ('C_max', 'largest C-rate'),
                      ('W_per_kg', 'power of a motor per kg'), ('R_prop_max', 'largest propeller radius'),
                      ('R_lift_max', 'largest lift rotor radius')):
        if s[key] is not None and not s[key] > 0:
            raise ValueError('Resizing: the %s must be above 0' % name)
    if s['battery'] in ('range', 'endurance') and s[s['battery']] is None:
        raise ValueError('Resizing: type the %s the battery is sized for' % s['battery'])
    if s['rotor_mass'] == 'specific' and s['W_per_kg'] is None:
        raise ValueError('Resizing: type the power per kg of a rotor with its motor')
    if s['motor_reserve'] is None or not 0.0 <= s['motor_reserve'] <= 5.0:
        raise ValueError('Resizing: the reserve of the motors is a fraction, for example 0.2 for 20 %')
    for what in ('wing', 'mass'):
        lo, hi = s['x_%s_min' % what], s['x_%s_max' % what]
        if lo is not None and hi is not None and not hi > lo:
            raise ValueError('Resizing: the range of the %s must grow (%g to %g m)' % (what, lo, hi))

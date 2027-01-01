'''
The battery, the propellers and the lift rotors as functions of the mass of the design.

Within one pass the battery and the thrust of the rotors are straight lines over the mass of the design (Line): a
heavier design needs more of both, but the power of the avionics and the drag of the fuselage do not grow with it.
Main.run_resize works out what is needed with the mission, the chart and the hover of the design of the last pass
and lays the lines through its last two passes, until the need no longer changes; Resizer.settle uses them to close the
mass.

Line(M, value, share) value + slope (mass - M); share: the part of the value that grows with the mass at first
    .meet(M, value)   the line through the last point and this one
Powertrain(ac, s)     s: Main.RESIZE settings
    .battery          Line: mass of the battery [kg] (None: the battery stays);  .part: only this part of it (a conflict)
    .k                {'propulsion', 'lift'}: Line of the thrust factor of the rotors (None: they stay)
    .rated            {role: largest shaft power of one rotor / mass of the design [W/kg]}, for the mass rule 'specific'
    .cap              {role: largest thrust factor the room allows}
    .factors(role, M) Similar of the rotors of a role for the design mass M
    .changes(M)       what Moves.build puts into the design: dict(masses {point mass: kg}, rotors {group: dict})
    .short            the roles whose rotors have reached the room at the last changes()
'''
import numpy as np

from Resizing.Rotors import Similar, factors, resized, room

ROLES = {'propulsion': 'prop', 'lift': 'lift'}    # role of a rotor group: prefix of its settings


def point_mass(ac, name):
    '''the first point mass of that name (small and capital letters are the same), or None'''
    return next((n for n, _, _, _ in ac['point_masses'] if n.lower() == name), None)


class Line:
    '''See the module notes.'''

    def __init__(self, M, value, share=1.0):
        self.M, self.value, self.slope = float(M), float(value), share * value / M

    def __call__(self, M):
        return max(self.value + self.slope * (M - self.M), 0.05 * self.value)

    def meet(self, M, value):
        if abs(M / self.M - 1.0) > 3e-3:          # (not from two masses that are the same)
            self.slope = (value - self.value) / (M - self.M)
        self.slope = float(np.clip(self.slope, 0.2 * value / M, 1.2 * value / M))
        self.M, self.value = float(M), float(value)


class Powertrain:
    '''See the module notes.'''

    def __init__(self, ac, s):
        self.ac, self.s = ac, s
        self.battery, self.k, self.rated, self.part = None, dict(propulsion=None, lift=None), {}, 1.0
        self.battery_name, self.payload_name = point_mass(ac, 'battery'), point_mass(ac, 'payload')
        if s['payload'] is not None and self.payload_name is None:
            raise ValueError('Resizing: a payload needs a point mass called "payload" in the design')
        self.touch = ''
        self.cap = dict(propulsion=np.inf, lift=np.inf)
        for role, prefix in ROLES.items():
            if s[prefix + '_by'] != 'radius':
                continue
            R = [r['R'] for r in ac['rotors'].values() if r['include'] and r['role'] == role and r['positions']]
            most = s['R_%s_max' % prefix]
            if R and most is not None:
                self.cap[role], what = (most / max(R)) ** 2, 'the typed largest radius'
            elif R and role == 'lift':
                free, what = room(ac)
                self.cap[role] = max(free, 1.0) ** 2      # (discs that overlap already may stay)
            else:
                continue
            if role == 'lift':
                self.touch = what
            else:
                self.touch_prop = what
        self.short = []

    @property
    def sized(self):
        '''something follows the mass'''
        return self.battery is not None or any(k is not None for k in self.k.values())

    def factors(self, role, M):
        k = self.k[role]
        if k is None:
            return Similar()
        k = k(M)
        if k > self.cap[role] * (1.0 + 1e-9):     # (the thrust that is needed does not fit)
            self.short.append(role)
        if self.s['rotor_rule'] == 'grow':
            k = max(k, 1.0)
        return Similar(*factors(self.s[ROLES[role] + '_by'], min(k, self.cap[role])))

    def changes(self, M):
        self.short, masses, rotors = [], {}, {}
        if self.battery is not None:
            masses[self.battery_name] = float(self.part * self.battery(M))
        if self.s['payload'] is not None:
            masses[self.payload_name] = float(self.s['payload'])
        for role in ROLES:
            if self.k[role] is None:
                continue
            f = self.factors(role, M)
            for n, r in self.ac['rotors'].items():
                if r['include'] and r['role'] == role:
                    P = self.rated.get(role)
                    rotors[n] = resized(r, f, self.s, None if P is None else P * M)
        return dict(masses=masses, rotors=rotors)

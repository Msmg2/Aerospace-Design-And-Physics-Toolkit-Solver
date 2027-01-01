'''
How far the wing, the tails and the point mass may be moved.

Limits(ac, s)          the limits of a design with the settings s (Main.RESIZE)
    .passed(ac)        [(rule, by how much [m], text)] of the limits another design passes
    .room(ac)          the distance to the nearest limit [m] (below 0: passed)
    .range(what)       (lowest, highest) place worth looking at, for 'wing' (its root leading
                       edge) or 'mass' [m]

Automatic limits (a typed one replaces it): the wing root and the point mass stay between the nose
and the end of the fuselage, the wing root ends before the root of a tail begins, and the
quarter chord of a tail root stays over the body that carries it (rule 'keep' of the fuselage). An
automatic limit the present design passes already is moved to where the design is.
'''
import numpy as np

import Geometry as GEO
from Resizing.Moves import TAIL_ROLES, _overhang, ancestors, measure, of_role, root_places

TOL = 1e-6


class Limits:
    '''See the module notes.'''

    def __init__(self, ac, s):
        self.s = s
        self.mass = next((p for n, _, p, _ in ac['point_masses'] if n == s['mass']), None)
        m = measure(ac, 0.0)
        self.main, wings = m['main'], of_role(ac, 'wing')
        T = GEO.transforms(ac)
        # (tails behind the wing; one that hangs from a wing moves with it)
        self.tails = [] if self.main is None else [
                      n for role in TAIL_ROLES for n in of_role(ac, role)
                      if not any(a in wings for a in ancestors(ac, n)) and root_places(ac, T, n)[1] > m['x_LE']]
        self.now = {}
        self.now = {rule: max(by, 0.0) for rule, by, _ in self._rules(ac)}

    def _rules(self, ac):
        '''(rule, overrun [m], text) of every limit that applies'''
        s, T, out = self.s, GEO.transforms(ac), []
        if self.main is None:                     # (no wing: nothing is moved)
            return out
        x_LE, _, x_TE = root_places(ac, T, self.main)
        body = None if ac['design'] == 'multicopter' else GEO.body_axis(ac['fuselage'], T['body'])[:, 0]
        if s['x_wing_min'] is not None:
            out.append(('typed wing min', s['x_wing_min'] - x_LE, 'the wing is ahead of its typed limit (root at x = %.3f m)' % x_LE))
        elif body is not None:
            out.append(('wing nose', body[0] - x_LE, 'the wing root reaches the nose of the fuselage'))
        if s['x_wing_max'] is not None:
            out.append(('typed wing max', x_LE - s['x_wing_max'], 'the wing is behind its typed limit (root at x = %.3f m)' % x_LE))
        else:
            if self.tails:
                n = min(self.tails, key=lambda n: root_places(ac, T, n)[0])
                out.append(('wing tail', x_TE - root_places(ac, T, n)[0], 'the wing root reaches the %s' % n))
            if body is not None:
                out.append(('wing end', x_TE - body[1], 'the wing root reaches the end of the fuselage'))
        if s['x_tail_max'] is not None:
            tails = [n for role in TAIL_ROLES for n in of_role(ac, role)]
            if tails:
                x = max(root_places(ac, T, n)[0] for n in tails)
                out.append(('typed tail max', x - s['x_tail_max'], 'a tail is behind its typed limit (root at x = %.3f m)' % x))
        elif s['fuselage'] == 'keep':
            for name, over in _overhang(ac).items():
                what = 'fuselage' if name == 'body' else name
                out.append(('tail ' + name, over, 'a tail passes the end of the %s, which would have to be %.2f m long'
                            % (what, (ac['fuselage'] if name == 'body' else ac['bodies'][name])['L'] + over)))
        mass = next((p for n, _, p, _ in ac['point_masses'] if n == s['mass']), None)
        if mass is not None and s['move'] == 'mass':
            lo, hi = s['x_mass_min'], s['x_mass_max']
            if lo is not None or body is not None:
                out.append(('typed mass min' if lo is not None else 'mass nose', (body[0] if lo is None else lo) - mass[0],
                            'the point mass %s reaches %s' % (s['mass'], 'its typed limit' if lo is not None else 'the nose')))
            if hi is not None or body is not None:
                out.append(('typed mass max' if hi is not None else 'mass end', mass[0] - (body[1] if hi is None else hi),
                            'the point mass %s reaches %s' % (s['mass'], 'its typed limit' if hi is not None else 'the end of the fuselage')))
        return out

    def passed(self, ac):
        out = []
        for rule, by, text in self._rules(ac):
            free = 0.0 if rule.startswith('typed') else self.now.get(rule, 0.0)
            if by > free + TOL:
                out.append((rule, by - free, text))
        return out

    def room(self, ac):
        return min([(0.0 if rule.startswith('typed') else self.now.get(rule, 0.0)) - by for rule, by, _ in self._rules(ac)], default=1.0)

    def range(self, what, ac):
        '''what: 'wing' or 'mass'; ac: the present design'''
        s, T = self.s, GEO.transforms(ac)
        here = root_places(ac, T, self.main)[0] if what == 'wing' else float(self.mass[0])
        body = None if ac['design'] == 'multicopter' else GEO.body_axis(ac['fuselage'], T['body'])[:, 0]
        ends = body if body is not None else np.array([here - 1.0, here + 1.0])
        lo, hi = s['x_%s_min' % what], s['x_%s_max' % what]
        lo, hi = min(ends[0], here) if lo is None else lo, max(ends[1], here) if hi is None else hi
        if what == 'wing' and s['fuselage'] == 'stretch' and s['x_wing_max'] is None:
            hi += 0.5 * (ends[1] - ends[0])       # (the fuselage may grow)
        return float(lo), float(hi)

'''
Finds the design that has the wanted wing loading, tail volumes and static margin.

Resizer(ac, s, weigh, margin, shape, power)
    ac       the present design (upgraded);  s: Main.RESIZE settings
    weigh    weigh(ac) -> (mass [kg], CG (3,), anything else to keep) of a design
    margin   margin(ac, what weigh gave, full) -> dict(SM, ...) of a design; full: with everything the
             table shows, not only the margin the search needs
    shape    dict(AR, taper, sweep) of the main wings (None = kept)
    power    a Powertrain: the battery and the rotors that follow the mass (None: they stay)
    .settle(m, share, WS)  the design with the wing loading and the tail volumes at the position m
    .search(share, SM, WS) the position m that gives the margin as well
    .solve(WS)             the design to show: the wanted one, or the closest one in a conflict

m is the shift of the wing [m] (options 'wing' and 'both') or the place of the point mass
(option 'mass').

settle   A larger wing or tail is heavier, a heavier design needs a larger wing, and the CG moves:
         the areas, shifts and the mass are repeated until none changes (a fixed point, with
         Anderson's acceleration). Below some wing loading no mass closes: the wing then adds
         more weight than it can carry.
search   The margin is worked out from the present place outwards, in growing steps, within the limits. Where it
         crosses the wanted value the place is refined; the nearest crossing is taken (in later passes the
         one nearest to the last place, so that they do not jump between two). Without one, the
         place with the closest margin is kept.
solve    In a conflict the targets that give way go from what the design has (share 0) to the wanted
         value (share 1), and the largest share that has a solution is found by halving. For a tail
         volume share 0 is the tail as it is, untouched, at that place of the wing.
'''
import numpy as np

from Resizing.Limits import Limits
from Resizing.Moves import build, measure, start
from Resizing.Targets import TAILS, TARGETS
from Resizing.TailVolume import volume

G = 9.80665
SM_TOL = 1e-5                     # the search ends here
CLOSED = 1e-6                     # a design closes when its areas and shifts change by less (relative, m)
HEAVIEST = 8.0                    # x the present mass: beyond it nothing closes
SHARE_TOL = 1e-3                  # while the share of a conflict is looked for
SHARE_WIDTH = 4e-3                # the share is known this well
SM_JUMP = 5e-3                    # a crossing this close counts as met (the slipstream share of a tail changes in steps)
NAMES = {'wing': 'wing', 'both': 'wing', 'mass': 'point mass'}


class NoDesign(ValueError):
    '''nothing closes at this place: the text says why'''


class Resizer:
    '''See the module notes.'''

    def __init__(self, ac, s, weigh, margin, shape=None, power=None):
        self.ac, self.s, self.weigh, self.margin, self.shape, self.power = ac, s, weigh, margin, shape, power
        self.limits = Limits(ac, s)
        mass, CG, self.weight = weigh(ac)
        self.before = self._point(ac, start(), 0.0, mass, CG, self.weight, True)
        self.here = 0.0 if s['move'] != 'mass' else (None if self.limits.mass is None else float(self.limits.mass[0]))
        self.before['m'] = self.here
        self.count = 0                            # designs worked out
        self._last = None                         # (a start for the next one)

    # --- one design -----------------------------------------------------------------
    def _point(self, ac, v, m, mass, CG, weight, full=False):
        geo = measure(ac, float(CG[0]), self.s['arm'])
        out = dict(ac=ac, v=v, m=m, mass=float(mass), CG=np.asarray(CG, dtype=float), geo=geo,
                   WS=float(mass) * G / geo['S'] if geo['S'] else np.nan,
                   weight=weight, passed=self.limits.passed(ac))
        if full:
            out.update(self.margin(ac, weight, True))
        return out

    def point_of(self, ac, m):
        '''the point of a finished design'''
        mass, CG, weight = self.weigh(ac)
        return self._point(ac, None, m, mass, CG, weight, True)

    def _changes(self, u, m, tails):
        '''the changes (Moves.build) of the unknowns u'''
        v = start()
        if u[0]:
            v['S'] = self.before['geo']['S'] * float(np.exp(u[0]))
        for i, key in enumerate(tails, 1):
            role = TAILS[key]
            if self.s[role] == 'area':
                v['k'][role] = float(np.exp(u[i]))
            else:
                v['d'][role] = float(u[i])
        if self.s['move'] == 'mass':
            v['x_mass'] = m if m != self.here else None
        else:
            v['dx'] = m
            if self.s['move'] == 'both' and self.before['geo']['lift'] is not None:
                v['dr'] = float(u[1 + len(tails)])
        if self.power is not None:                # (the last unknown: the mass the battery and the rotors are made for)
            v['power'] = self.power.changes(self.before['mass'] * float(np.exp(u[-1])))
        return v

    def settle(self, m, share, WS, limit=30):
        '''the point of a design (dict: ac, m, mass, CG, geo, WS, passed, ...), without its margin; NoDesign when nothing closes'''
        s, geo_0 = self.s, self.before['geo']
        tails = [key for key in TAILS if s[key] is not None]
        for key in tails:
            if geo_0['tails'][key] is None:
                raise NoDesign('%s: the design has no such tail' % TARGETS[key][0])
        both = s['move'] == 'both' and geo_0['lift'] is not None
        powered = self.power is not None
        n = 1 + len(tails) + both + powered
        u = self._last.copy() if self._last is not None and self._last.size == n else np.zeros(n)
        us, gs, sizes = [], [], []
        for _ in range(limit):
            v = self._changes(u, m, tails)
            ac = build(self.ac, v, s, self.shape)
            mass, CG, weight = self.weigh(ac)
            geo = measure(ac, float(CG[0]), s['arm'])
            g = u.copy()
            if WS is not None:
                g[0] = np.log(mass * G / WS / geo_0['S'])
            for i, key in enumerate(tails, 1):
                tail, length, arm = geo['tails'][key], geo['c'] if key == 'V_H' else geo['b'], s[TAILS[key]] == 'arm'
                l = tail['arm'] - (u[i] if arm else 0.0)      # (that of the tail as it is)
                if not l > 0:
                    raise NoDesign('the %s is not behind the %s' % (TARGETS[key][0].lower().replace(' volume', ''),
                                                                    'wing' if s['arm'] == 'quarter' else 'CG'))
                V = share * s[key] + (1.0 - share) * volume(geo_0['tails'][key]['S'], l, geo['S'], length)
                if arm:
                    g[i] = u[i] + (V - tail['V']) * geo['S'] * length / tail['S']
                else:
                    g[i] = u[i] + np.log(V / tail['V'])
            if both:
                i = 1 + len(tails)
                g[i] = u[i] + float(CG[0]) - geo['lift']
            if powered:
                g[-1] = np.log(mass / self.before['mass'])
            f = g - u
            if not np.all(np.isfinite(f)) or abs(u[0]) > np.log(40.0) or mass > HEAVIEST * self.before['mass']:
                break
            if np.max(np.abs(f)) < CLOSED:
                self._last = u
                self.count += 1
                return self._point(ac, v, m, mass, CG, weight)
            size = float(np.max(np.abs(f)))
            if len(sizes) > 9 and size > 0.1 * min(sizes[:5]):
                break                             # (it does not settle)
            sizes.append(size)
            us, gs = (us + [u])[-5:], (gs + [g])[-5:]
            u = u + np.clip(_anderson(us, gs) - u, -0.6, 0.6)
        self._last = None
        raise NoDesign('no mass closes%s: %s' % ('' if WS is None else ' at W/S = %.1f N/m^2' % WS,
                                                 'a larger wing or tail adds more weight than it carries' if not powered else
                                                 'what a heavier design needs of wing, tails, battery and rotors is heavier still'))

    def _try(self, m, share, WS, margin=True):
        '''a point (with its margin when it passes no limit), or dict(m, bad = why there is none)'''
        try:
            p = self.settle(m, share, WS)
        except NoDesign as err:
            return dict(m=m, bad=str(err))
        return self._with_margin(p) if margin and not p['passed'] else p

    def _with_margin(self, p):
        if 'SM' not in p:
            p.update(self.margin(p['ac'], p['weight'], False))
        return p

    # --- the margin ---------------------------------------------------------------------
    @staticmethod
    def _good(p):
        return 'bad' not in p and not p['passed']

    def search(self, share, SM, WS, near=None, tol=SM_TOL):
        '''
        dict(point (or None), met, reason, scan [points in order]). The point has the wing loading and the tail volumes; met: it
        has the margin as well and passes no limit. near: where the search starts (None: at the present place).
        '''
        good = self._good

        def why(points):
            if not points:
                return ''
            p = min(points, key=lambda p: abs(p['m'] - (self.here or 0.0)))
            return p['bad'] if 'bad' in p else '; '.join(text for _, _, text in p['passed'])

        if SM is None or self.here is None:       # nothing to move
            p = self._try(self.here or 0.0, share, WS)
            if 'bad' in p:
                return dict(point=None, met=False, reason=p['bad'], scan=[])
            self._with_margin(p)
            return dict(point=p, met=not p['passed'] and SM is None, reason=why([p]) if p['passed'] else '', scan=[])
        lo, hi = self.limits.range('mass' if self.s['move'] == 'mass' else 'wing', self.ac)
        if self.s['move'] != 'mass':
            x = self.before['geo']['x_LE']
            lo, hi = lo - x, hi - x
        first = float(np.clip(self.here if near is None else near, lo, hi))
        points = self._outwards(first, lo, hi, share, SM, WS, 0.06 if near is None else 0.02)
        ends = []                                 # the last good place before a limit
        for a, b in zip(points[:-1], points[1:]):
            if good(a) != good(b):
                ends.append(self._edge(a if good(a) else b, b if good(a) else a, share, WS))
        scan = sorted([p for p in points if good(p)] + ends, key=lambda p: p['m'])
        if not scan:
            some = [p for p in points if 'bad' not in p]
            p = min(some, key=lambda p: sum(by for _, by, _ in p['passed'])) if some else None
            if p:
                self._with_margin(p)
            return dict(point=p, met=False, reason=why([p] if p else points), scan=[])
        crossings = [(a, b) for a, b in zip(scan[:-1], scan[1:]) if (a['SM'] - SM) * (b['SM'] - SM) <= 0]
        if crossings:
            a, b = min(crossings, key=lambda ab: min(abs(ab[0]['m'] - first), abs(ab[1]['m'] - first)))
            p = self._refine(a, b, SM, share, WS, tol)
            if good(p) and abs(p['SM'] - SM) < max(SM_JUMP, tol):
                return dict(point=p, met=True, reason='', scan=scan)
        k = min(range(len(scan)), key=lambda k: abs(scan[k]['SM'] - SM))
        if len(scan) > 1 and k in (0, len(scan) - 1):
            q = scan[1 if k == 0 else k - 1]      # (the closest margin may lie just before the end)
            for f in (0.3, 0.6):
                inner = self._try(scan[k]['m'] + f * (q['m'] - scan[k]['m']), share, WS)
                if good(inner) and abs(inner['SM'] - SM) < abs(scan[k]['SM'] - SM):
                    scan.insert(max(k, 1), inner)
                    k = max(k, 1)
                    break
        p = scan[k]
        if 0 < k < len(scan) - 1:
            p = self._closest(scan[k - 1], p, scan[k + 1], SM, share, WS, 6 if tol > SM_TOL else 14)
            if abs(p['SM'] - SM) < SM_JUMP or (p['SM'] - SM) * (scan[k]['SM'] - SM) < 0:
                p = self._refine(scan[k], p, SM, share, WS, tol)      # (the crossing lay between two places)
                return dict(point=p, met=True, reason='', scan=scan)
        reason = 'the margin gets no closer than %.1f %% of the MAC, with the %s at x = %.2f m' % (
            100.0 * p['SM'], NAMES[self.s['move']], self.place(p))
        if any(p is e for e in ends):
            q = min((q for q in points if not good(q)), key=lambda q: abs(q['m'] - p['m']))
            reason += ' (there %s)' % why([q])
        elif min(abs(p['m'] - lo), abs(p['m'] - hi)) < 1e-9:
            reason += ' (the end of its range)'
        return dict(point=p, met=False, reason=reason, scan=scan)

    def _outwards(self, first, lo, hi, share, SM, WS, step):
        '''
        The points around the place first, in order, worked out from there outwards in growing steps (the first
        one is the share step of the range; each point starts the next). A side ends where its good points end, where the
        margin moves away from SM while the other side comes closer, or where it has moved away twice; everything ends at
        the first crossing, which is the nearest one.
        '''
        good, step = self._good, step * (hi - lo)
        points = [self._try(first, share, WS)]
        middle = points[0] if good(points[0]) else None
        last, away, open_, size, better = [middle, middle], [0, 0], [first < hi, first > lo], [step, step], [False, False]
        at = [first, first]
        while any(open_):
            k = 0 if open_[0] and (not open_[1] or abs(at[0] - first) <= abs(at[1] - first)) else 1
            at[k] = min(at[k] + size[k], hi) if k == 0 else max(at[k] - size[k], lo)
            size[k] = min(1.7 * size[k], 0.12 * (hi - lo))
            p, a = self._try(at[k], share, WS), last[k]
            points.append(p)
            open_[k] = lo < at[k] < hi
            if good(p):
                if a is not None:
                    if (a['SM'] - SM) * (p['SM'] - SM) <= 0:
                        break
                    if abs(p['SM'] - SM) > abs(a['SM'] - SM):
                        away[k] += 1
                    else:
                        away[k], better[k] = 0, True
                last[k] = p
                if away[k] >= 2:
                    open_[k] = False
                for j in (0, 1):
                    if away[j] and not better[j] and better[1 - j]:
                        open_[j] = False
            elif a is not None:
                open_[k] = False
        return sorted(points, key=lambda p: p['m'])

    def place(self, p):
        '''where the moved part is: the root leading edge of the wing, or the point mass [m]'''
        return p['geo']['x_LE'] if self.s['move'] != 'mass' else p['m']

    def _refine(self, a, b, SM, share, WS, tol):
        '''between two points on both sides of the margin: the one that has it (or just more of it, at a jump)'''
        fa, fb = a['SM'] - SM, b['SM'] - SM
        for k in range(40):
            if abs(fa) < tol or abs(fb) < tol or abs(b['m'] - a['m']) < 1e-6:
                break
            t = fa / (fa - fb) if k % 3 < 2 else 0.5
            p = self._try(a['m'] + float(np.clip(t, 0.02, 0.98)) * (b['m'] - a['m']), share, WS)
            if not self._good(p):
                break
            f = p['SM'] - SM
            if f * fa > 0:
                a, fa = p, f
            else:
                b, fb = p, f
        if min(abs(fa), abs(fb)) < tol:
            return a if abs(fa) <= abs(fb) else b
        return a if fa > 0 else b

    def _edge(self, inside, outside, share, WS):
        '''the last good place before the limit between two places: interpolated, or halved where no mass closes'''
        ra = self.limits.room(inside['ac'])
        for k in range(12):
            closes = 'bad' not in outside
            if abs(outside['m'] - inside['m']) < (2e-4 if closes else 4e-3) or ra < 1e-4:
                break
            t = 0.5
            if closes and k % 4 < 3:
                rb = self.limits.room(outside['ac'])
                t = float(np.clip((ra - 2e-5) / (ra - rb), 0.02, 0.98))
            p = self._try(inside['m'] + t * (outside['m'] - inside['m']), share, WS, margin=False)
            if self._good(p):
                inside, ra = p, self.limits.room(p['ac'])
            else:
                outside = p
        return self._with_margin(inside)

    def _closest(self, a, best, b, SM, share, WS, times):
        '''the closest margin between a and b (best lies between them), by halving the wider side'''
        for _ in range(times):
            left = best['m'] - a['m'] > b['m'] - best['m']
            p = self._try(0.5 * ((a['m'] if left else b['m']) + best['m']), share, WS)
            if self._good(p) and abs(p['SM'] - SM) < abs(best['SM'] - SM):
                a, best, b = (a, p, best) if left else (best, p, b)
                if abs(p['SM'] - SM) < SM_JUMP:
                    break
            elif left:
                a = p
            else:
                b = p
        return best

    # --- the design to show -------------------------------------------------------------------
    def solve(self, WS, hint=None):
        '''
        dict(point, ok (every target met within the limits), share (of the way the targets that give
        way have gone), width (how well that share is known), reasons [text] (see explain), scan). hint: the
        result of the last pass, for a wing loading or an aerodynamics that changed a little.
        '''
        s = self.s
        near = hint['point']['m'] if hint and hint.get('point') else None
        if near is not None and not hint['ok'] and hint['width']:
            best = self._share(WS, hint['share'], hint['width'], near)
            if best is not None:                  # (the same conflict, a little further)
                return dict(best, ok=False, reasons=hint['reasons'])
        full = self.search(1.0, s['SM'], WS, near)
        if full['met']:
            return dict(full, ok=True, share=1.0, width=0.0, reasons=[])
        reasons = [full['reason']] if full['reason'] else []
        if s['SM'] is not None and self.here is None:
            reasons.append('the design has no point mass called "%s" to move' % s['mass'])
        given, gives = any(s[k] is not None for k in TAILS), s['gives']
        share, width, best = 1.0, 0.0, full
        reached = full['point'] is not None and not full['point']['passed']
        if (given or (gives == 'share' and s['SM'] is not None)) and not (gives == 'margin' and reached):
            nothing = self._at(0.0, WS, None, SHARE_TOL)
            if nothing['met']:
                best = self._share(WS, 0.5, 0.25, nothing['point']['m'], nothing)
                share, width = best['share'], best['width']
            elif nothing['point'] is not None and (not reached or gives == 'tails'):
                share, best = 0.0, nothing        # (the margin cannot be had with the present tails either)
                reasons.append('with the tails as they are, %s' % nothing['reason'])
        return dict(best, ok=False, share=share, width=width, reasons=[r for r in dict.fromkeys(reasons) if r])

    def explain(self, res, WS):
        '''the reasons of a conflict once more, for the final wing loading, with the fuselage that would solve it'''
        out = list(res['reasons'])
        full = self.search(1.0, self.s['SM'], WS)
        if full['reason'] or full['met']:         # (for the final wing loading and rotors the targets may be met)
            out = ([full['reason']] if full['reason'] else []) + out[1:]
        arms = any(self.s[k] is not None and self.s[role] == 'arm' for k, role in TAILS.items())
        if arms and self.s['fuselage'] == 'keep' and self.s['x_tail_max'] is None:
            free = Resizer(self.ac, dict(self.s, fuselage='stretch'), self.weigh, self.margin, self.shape, self.power)
            free = free.search(1.0, self.s['SM'], WS)
            if free['met'] and free['point']['geo']['L'] > self.before['geo']['L'] + 1e-3:
                out = ['the tails pass the end of the fuselage: all targets need a fuselage of %.2f m instead of %.2f m'
                       % (free['point']['geo']['L'], self.before['geo']['L'])] + out[1:]
        return out

    def _at(self, share, WS, near=None, tol=SM_TOL):
        '''search with the targets that give way gone the share of their way'''
        SM = self.s['SM']
        if self.s['gives'] == 'share' and SM is not None:
            SM = self.before['SM'] + share * (SM - self.before['SM'])
        return self.search(share, SM, WS, near, tol)

    def _share(self, WS, guess, width, near, known=None):
        '''
        The largest share that has a solution, from a guess: steps of the width (doubled) up or down until a share with
        and one without a solution are known, then four halvings. known: the result of the share 0. None: no share has one.
        '''
        lo, hi, best, share, step = 0.0, 1.0, known, float(np.clip(guess, 0.0, 1.0)), width
        found, failed = known is not None, False
        while not (found and failed) or hi - lo > max(width / 8.0, SHARE_WIDTH):
            r = self._at(share, WS, near, SHARE_TOL)
            if r['met']:
                lo, best, near, found = share, r, r['point']['m'], True
                if share >= 1.0:
                    break
            else:
                hi, failed = share, True
                if share <= 0.0:
                    return None
            if found and failed:
                share = 0.5 * (lo + hi)
            else:
                share = min(share + step, 1.0) if found and lo == share else max(share - step, 0.0)
                step *= 2.0
        best = self._at(lo, WS, best['point']['m'])
        return dict(best, share=lo, width=hi - lo)


def _anderson(us, gs):
    '''the next guess of the fixed point u = g(u) from the last few pairs'''
    if len(us) == 1:
        return gs[-1]
    F = np.array([g - u for u, g in zip(us, gs)])
    dF = np.diff(F, axis=0).T
    dG = np.diff(np.array(gs), axis=0).T
    w, *_ = np.linalg.lstsq(dF, F[-1], rcond=1e-10)
    return gs[-1] - dG @ w

'''
The Transition / forward flight condition of Results -> Stability
(Main.run_forward; Stage 4 of Docs/Stability_Plan.md), drawn on the figure of the
Stability tab (GUI_Stability.StabilityTab). It runs with its own button; the note beside
the button says when its results are older than the design. A slider picks the speed
the detailed views show.

  Trim & power         against the speed: who carries the weight, the attitude, how much of
                       their largest thrust the rotors and propellers use, the control
                       surfaces with their limits, the shaft power, and the wing's lift
                       coefficient against its largest one
  Derivatives          the main derivatives at the chosen speed, split by part of the aircraft
  Modes against speed  every mode's root (real part and frequency), pitch and roll-yaw apart;
                       with the stabiliser on also with it
  Modes & timescales   at the chosen speed: the poles with their paths over the speed, the
                       shape of a mode, the table of the modes with their levels, the
                       timescales, and the responses to a chosen input
  Sweeps               every mode's root against the CG, the altitude, the flight path angle
                       and the angle of attack held, at the speed of the settings
  Flight in time       the transition flown out and back: speed, height, attitude, thrusts,
                       surfaces and power

ForwardViews(tab): show(result, shapes), draw(view), summary(view), choices(), points()
'''
import textwrap

import numpy as np
from matplotlib.lines import Line2D

import Main

STB = Main.STB
VIEWS = ('Trim & power', 'Derivatives', 'Modes against speed', 'Modes & timescales', 'Sweeps', 'Flight in time')
# (a set that stays apart for colour-blind readers, which matplotlib's own green and orange do not)
BLUE, ORANGE, TEAL, RED, VIOLET = '#1f77b4', '#e8871e', '#17a398', '#d62728', '#7b3fa0'
SERIES = (BLUE, ORANGE, VIOLET, TEAL)
PART_COLOURS = {'rotors': RED, 'wing': BLUE, 'htail': ORANGE, 'vtail': TEAL, 'other': 'tab:olive', 'body': '0.55',
                'power': VIOLET, 'inertia': '0.8'}
KEY = ('Zw', 'Xu', 'Mw', 'Mq', 'Mu', 'Lv', 'Nv', 'Nr')
SYMBOL = {k: '%s_%s' % (k[0], k[1:]) for k in KEY}
# the kind of a mode gives its colour, in both sets of names
KINDS = (('fast oscillation', BLUE, ('pitch oscillation', 'roll oscillation', 'short period', 'Dutch roll')),
         ('slow oscillation', ORANGE, ('phugoid', 'roll-spiral oscillation')),
         ('height or roll', TEAL, ('heave', 'roll')),
         ('pitch, speed or spiral', RED, ('pitch', 'speed', 'spiral', 'directional')),
         ('yaw', VIOLET, ('yaw',)))


def base_name(name):
    return name.rstrip('0123456789 ')


def colour_of(name):
    b = base_name(name)
    for _, colour, names in KINDS:
        if b in names:
            return colour
    return next((c for _, c, names in KINDS if b.split()[0] in names), 'tab:gray')


def line_of(name):
    '''solid: an oscillation; dashed: a real root that decays; dotted: one that grows'''
    b = base_name(name)
    return '-' if ('oscillation' in b or b in ('short period', 'phugoid', 'Dutch roll')) else (':' if 'divergence' in b else '--')


def _numbers(m):
    if m['pair']:
        return 'ζ %.2f, ωn %.3g rad/s' % (m['zeta'], m['omega_n'])
    if m['sigma'] < 0:
        return 'τ %.3g s' % m['tau']
    return 'doubles in %.3g s' % m['t_double'] if m['sigma'] > 0 else 'neutral'


class ForwardViews:
    '''See the module notes.'''

    def __init__(self, tab):
        self.tab = tab
        self.result, self.shapes = None, None
        self.index, self._responses = 0, {}

    @property
    def fig(self):
        return self.tab.fig

    def show(self, result, shapes):
        self.result, self.shapes, self._responses = result, shapes, {}
        if result and result.get('ok'):
            self.index = result['here']

    def speeds(self):
        r = self.result
        return r['speeds'] if r and r.get('ok') else np.zeros(0)

    def point(self):
        '''the forward_point at the slider's speed'''
        return self.result['points'][self.index]

    def responses(self):
        if self.index not in self._responses:
            p = self.point()
            self._responses[self.index] = STB.forward_responses(p, self.result['mass']) if p['ok'] else {'long': {}, 'lat': {}}
        return self._responses[self.index]

    def choices(self):
        '''(modes, longitudinal inputs, lateral inputs) for the drop-downs'''
        r = self.result
        if not r or not r.get('ok') or not self.point()['ok']:
            return [], [], []
        resp = self.responses()
        return [m['name'] for m in self.point()['modes']], list(resp['long']), list(resp['lat'])

    def draw(self, view):
        {'Trim & power': self._trim, 'Derivatives': self._derivatives, 'Modes against speed': self._speed,
         'Modes & timescales': self._modes, 'Sweeps': self._sweeps, 'Flight in time': self._flight}[view]()

    # --- the text above the plots -------------------------------------------------
    def summary(self, view):
        r = self.result
        if view == 'Flight in time':
            f = r['flight']
            if not f:
                text = 'The flight in time is switched off (Flight & analysis → Forward flight and transition).'
            elif not f['ok']:
                text = 'Not completed: %s' % f['reason']
            else:
                text = ('Hover to %.1f m/s and back in %.0f s, %.0f m; shaft energy: lift rotors %.1f Wh, propellers %.1f Wh'
                        % (f['V_target'], f['t'][-1], f['x'][-1], f['E_lift'], f['E_prop']))
            if f and f['notes']:
                text += '\n' + '; '.join(f['notes'])
        elif view == 'Sweeps':
            text = 'Modes at %.1f m/s against the CG, the altitude, the flight path and the angle of attack held' % r['V_sweep']
        else:
            p = self.point()
            if not p['ok']:
                text = '%.2f m/s: %s' % (p['V'], p['reason'])
            elif view in ('Trim & power', 'Derivatives'):
                t = p['trim']
                text = ('%.2f m/s, %s: α %.2f°, pitch %.2f°; lift rotors carry %.0f %% of the weight; shaft power %.0f W'
                        % (p['V'], STB.FLIGHT_MODES[t['mode']], round(np.degrees(t['alpha']), 6) + 0.0,
                           round(np.degrees(t['theta']), 6) + 0.0, 100 * t['share'], t['P_lift'] + np.nan_to_num(t['P_prop'])))
                if t['over']:
                    text += '   |   ' + '; '.join(t['over'])
            else:
                text = '%.2f m/s:  ' % p['V'] + '   '.join('%s: %s (%s)' % (m['name'], Main._root_text(m['lam']), _numbers(m))
                                                          for m in p['modes'])
                if p['held']:
                    grow = [m for m in p['held']['modes'] if m['sigma'] > 1e-9]
                    text += '\nWith the stabiliser: ' + ('every mode decays' if not grow else 'still growing: ' + ', '.join(
                        '%s %s' % (m['name'], Main._root_text(m['lam'])) for m in grow))
            if np.isfinite(r['V_stop']):
                text += '\nStall %.1f m/s; the lift rotors stop at %.1f m/s (%s)' % (r['V_stall'], r['V_stop'], r['V_stop_why'])
            elif r['winged'] and r['pushed']:
                text += '\nThe lift rotors do not stop: %s' % r['V_stop_why']
        if r['notes']:
            text += '   |   %d note%s in the log' % (len(r['notes']), '' if len(r['notes']) == 1 else 's')
        return text

    # --- helpers -----------------------------------------------------------------
    def _message(self, text):
        ax = self.fig.add_subplot(1, 1, 1)
        ax.set_axis_off()
        ax.text(0.5, 0.5, text, ha='center', va='center', color='gray', wrap=True, transform=ax.transAxes)

    def _speed_marks(self, axes):
        '''the chosen speed, and the speed the lift rotors stop at'''
        r = self.result
        for ax in axes:
            ax.axvline(self.point()['V'], color='crimson', lw=0.9, ls=':')
            if np.isfinite(r['V_stop']) and r['V_stop'] <= r['speeds'][-1]:
                ax.axvline(r['V_stop'], color='0.35', lw=0.9, ls='-.')
            ax.grid(True, lw=0.4, alpha=0.6)
            ax.set_xlabel('V [m/s]')

    def _mark_legend(self, extra=()):
        r = self.result
        entries = list(extra) + [Line2D([], [], color='crimson', lw=0.9, ls=':', label='the chosen speed')]
        if np.isfinite(r['V_stop']) and r['V_stop'] <= r['speeds'][-1]:
            entries.append(Line2D([], [], color='0.35', lw=0.9, ls='-.', label='the lift rotors stop'))
        self.fig.legend(handles=entries, loc='outside lower center', ncol=min(len(entries), 9), fontsize=7.5)

    def _roots(self, ax_re, ax_im, x, tracks, keep):
        '''the roots of the modes keep(name) picks, against x'''
        for name, a in tracks.items():
            if keep(name):
                kw = dict(color=colour_of(name), alpha=1.0 if base_name(name) == name else 0.55, marker='.', ms=3)
                ax_re.plot(x, a.real, ls=line_of(name), **kw)
                if np.any(np.abs(np.nan_to_num(a.imag)) > 0):
                    ax_im.plot(x, np.abs(a.imag), ls='-', **kw)
        ax_re.axhline(0.0, color='k', lw=0.8)
        for ax in (ax_re, ax_im):
            ax.grid(True, lw=0.4, alpha=0.6)

    @staticmethod
    def _root_legend():
        entries = [Line2D([], [], color=c, label=label) for label, c, _ in KINDS]
        return entries + [Line2D([], [], color='0.3', ls=ls, label=t) for ls, t in (
            ('-', 'solid: oscillates'), ('--', 'dashed: decays'), (':', 'dotted: grows'))]

    # --- views -------------------------------------------------------------------
    def _trim(self):
        r = self.result
        good = [p for p in r['points'] if p['ok']]
        V = np.array([p['V'] for p in good])
        t = [p['trim'] for p in good]
        full = r['winged']
        axes = self.fig.subplots(2, 3 if full else 2, sharex=True)
        ax_w, ax_a, ax_u = axes[0] if full else (axes[0][0], axes[0][1], axes[1][0])
        ax_p = axes[1][1]
        names = [(ax_w, 'Who carries the weight'), (ax_a, 'Attitude'), (ax_u, 'Use of the thrust')]
        names += [(axes[1][0], 'Control surfaces'), (ax_p, 'Shaft power'), (axes[1][2], 'Lift coefficient of the main wing')] if full else [
            (ax_p, 'Shaft power')]
        self.tab.plots.name([n for _, n in names], [ax for ax, _ in names])

        share = 100 * np.array([q['share'] for q in t])
        ax_w.fill_between(V, 0, share, color=RED, alpha=0.35, lw=0)
        ax_w.plot(V, share, color=RED, label='lift rotors')
        if full:
            ax_w.fill_between(V, share, 100, color=BLUE, alpha=0.2, lw=0)
            ax_w.plot([], [], color=BLUE, alpha=0.4, lw=6, label='wing, tails and propellers')
        ax_w.set(ylabel='share of the weight [%]', ylim=(0, max(105, 1.05 * share.max())), title='Who carries the weight')
        ax_w.legend(fontsize=7)

        ax_a.plot(V, [np.degrees(q['theta']) for q in t], color=BLUE, label='pitch attitude')
        if full:
            ax_a.plot(V, [np.degrees(q['alpha']) for q in t], color=ORANGE, ls='--', label='angle of attack')
        ax_a.axhline(0.0, color='k', lw=0.6)
        ax_a.set(ylabel='[deg]', title='Attitude (nose up positive)')
        ax_a.legend(fontsize=7)

        used = np.array([100 * q['T'] / q['T_max'] if q['on'] else np.full(len(r['rotor_names']), np.nan) for q in t])
        if np.any(np.isfinite(used) & (used > 0)):
            ax_u.plot(V, np.nanmax(np.where(np.isfinite(used), used, -np.inf), axis=1, initial=-np.inf).clip(min=0) * np.where(
                np.isfinite(used).any(axis=1), 1.0, np.nan), color=RED, label='lift rotor used the most')
            ax_u.plot(V, np.nanmin(np.where(np.isfinite(used), used, np.inf), axis=1, initial=np.inf) * np.where(
                np.isfinite(used).any(axis=1), 1.0, np.nan), color=RED, ls='--', lw=1.0, label='lift rotor used the least')
        if r['pushed']:
            ax_u.plot(V, [100 * q['T_prop'] / q['T_prop_max'] for q in t], color=VIOLET, label='propellers')
        ax_u.axhline(100.0, color='crimson', lw=0.8)
        ax_u.set(ylabel='thrust / largest thrust [%]', title='How much of their thrust they use', ylim=(0, 110))
        ax_u.legend(fontsize=7)

        P_l, P_p = np.array([q['P_lift'] for q in t]), np.array([np.nan_to_num(q['P_prop']) for q in t])
        ax_p.plot(V, P_l, color=RED, label='lift rotors')
        if r['pushed']:
            ax_p.plot(V, P_p, color=VIOLET, label='propellers')
            ax_p.plot(V, P_l + P_p, color='k', lw=1.8, label='together')
        ax_p.set(ylabel='shaft power [W]', title='Shaft power', ylim=(0, None))
        ax_p.legend(fontsize=7)
        shown = [ax_w, ax_a, ax_u, ax_p]
        if full:
            ax_s, ax_c = axes[1][0], axes[1][2]
            colours = (TEAL, ORANGE, VIOLET)
            for i, name in enumerate(('ailerons', 'elevator', 'rudder')):
                if r['has_surfaces'][i]:
                    ax_s.plot(V, [np.degrees(q['surf'][i]) for q in t], color=colours[i], label=name)
            for d in sorted({round(float(np.degrees(d)), 6) for d, has in zip(r['d_max'], r['has_surfaces']) if has}):
                for sign in (1, -1):
                    ax_s.axhline(sign * d, color='crimson', lw=0.8, ls='-' if d == np.degrees(np.max(r['d_max'])) else '--')
            ax_s.set(ylabel='deflection [deg]', title='Control surfaces (red: their limits)')
            if np.any(r['has_surfaces']):
                ax_s.legend(fontsize=7)
            ax_c.plot(V, [q['stall'] for q in t], color=BLUE)
            ax_c.axhline(1.0, color='crimson', lw=0.8)
            ax_c.annotate('stall', (V[0], 1.0), xytext=(2, -9), textcoords='offset points', fontsize=7, color='0.3')
            ax_c.set(ylabel='CL / CL_max', title='Lift coefficient of the main wing', ylim=(min(0, min(q['stall'] for q in t)), None))
            shown += [ax_s, ax_c]
        self._speed_marks(shown)
        gone = [p for p in r['points'] if not p['ok']]
        for ax in shown:
            for p in gone:
                ax.axvline(p['V'], color='0.75', lw=3.0, alpha=0.5, zorder=0)
        self._mark_legend([Line2D([], [], color='0.75', lw=3.0, alpha=0.5, label='no trim there (see the log)')] if gone else ())

    def _derivatives(self):
        p = self.point()
        if not p['ok']:
            return self._message('No trim at %.2f m/s: %s' % (p['V'], p['reason']))
        d = p['derivatives']
        order = [k for k in STB.FORWARD_PARTS if any(abs(d[n]['parts'].get(k, 0.0)) > 1e-9 for n in KEY)]
        axes = [self.fig.add_subplot(2, 4, i + 1) for i in range(len(KEY))]
        self.tab.plots.name([SYMBOL[name] for name in KEY], axes, same_y=True)
        for ax, name in zip(axes, KEY):
            vals = [d[name]['parts'].get(k, 0.0) for k in order]
            y = np.arange(len(order))
            ax.barh(y, vals, color=[PART_COLOURS[k] for k in order], height=0.7)
            total = d[name]['total']
            ax.axvline(total, color='k', lw=1.6)
            ax.axvline(0.0, color='0.3', lw=0.6)
            lo, hi = min(vals + [0.0, total]), max(vals + [0.0, total])
            pad = 0.08 * (hi - lo) if hi > lo else 1e-3
            ax.set_xlim(lo - pad, hi + pad)
            ax.set_yticks(y, [STB.FORWARD_PARTS[k] for k in order], fontsize=8)
            ax.invert_yaxis()
            sign = d[name]['sign']
            ok = sign is None or abs(total) < 1e-12 or np.sign(total) == sign
            ax.set_title('%s = %+.4g %s\n%s%s' % (SYMBOL[name], total, d[name]['unit'], d[name]['meaning'],
                                                  '' if ok else ' (destabilising)'), fontsize=8.5, color='black' if ok else 'crimson')
            ax.tick_params(axis='x', labelsize=7)
            ax.locator_params(axis='x', nbins=5)
            ax.grid(True, lw=0.4, alpha=0.6, axis='x')
        self.fig.legend(handles=[Line2D([], [], color='k', lw=1.6, label='total (black line), at %.2f m/s' % p['V'])],
                        loc='outside lower center', fontsize=7.5)

    def _speed(self):
        r = self.result
        sets = [('', r['tracks'])] + ([(', with the stabiliser', r['held'])] if r['held'] else [])
        axes = self.fig.subplots(2, 2 * len(sets), sharex=True, squeeze=False)
        columns = [label + title for title, _ in sets for label in ('Pitch, speed, height', 'Roll and yaw')]
        self.tab.plots.name(columns * 2, axes.ravel())                                # (both plots of a column together)
        for k, (title, tracks) in enumerate(sets):
            for j, (label, keep) in enumerate((('Pitch, speed, height', STB.is_longitudinal),
                                               ('Roll and yaw', lambda n: not STB.is_longitudinal(n)))):
                ax_re, ax_im = axes[0][2 * k + j], axes[1][2 * k + j]
                self._roots(ax_re, ax_im, r['speeds'], tracks, keep)
                ax_re.set_yscale('symlog', linthresh=0.1)
                ax_re.set_title(label + title, fontsize=9)
                self._speed_marks([ax_re, ax_im])
                ax_re.set_xlabel('')
        axes[0][0].set_ylabel('real part σ [1/s]')
        axes[1][0].set_ylabel('frequency ωd [rad/s]')
        extra = self._root_legend()
        change = next((0.5 * (a['V'] + b['V']) for a, b in zip(r['points'], r['points'][1:]) if a['ok'] and b['ok']
                       and a['modes'][0]['names'] != b['modes'][0]['names']), None)
        if change is not None:
            for ax in axes.ravel():
                ax.axvline(change, color='0.6', lw=5.0, alpha=0.35, zorder=0)
            extra.append(Line2D([], [], color='0.6', lw=5.0, alpha=0.35, label='hover names → aeroplane names'))
        self._mark_legend(extra)

    def _modes(self):
        r, tab, p = self.result, self.tab, self.point()
        if not p['ok']:
            return self._message('No trim at %.2f m/s: %s' % (p['V'], p['reason']))
        modes, held = p['modes'], p['held']
        ax_poles = self.fig.add_subplot(2, 3, 1)
        ax_table = self.fig.add_subplot(2, 3, 2)
        ax_shape = self.fig.add_subplot(2, 3, 3, projection='polar')
        ax_time = self.fig.add_subplot(2, 3, 4)
        ax_lon, ax_lat = self.fig.add_subplot(2, 3, 5), self.fig.add_subplot(2, 3, 6)
        tab.plots.name(('Poles', 'Table of the modes', 'Mode shape', 'Timescales', 'Pitch and height response', 'Roll and yaw response'),
                       (ax_poles, ax_table, ax_shape, ax_time, ax_lon, ax_lat))

        for name, a in r['tracks'].items():
            for sign in (1.0, -1.0):
                ax_poles.plot(a.real, sign * a.imag, color=colour_of(name), lw=1.0, alpha=0.5)
        shown = list(modes) + (held['modes'] if held else [])
        for found, marker, kw in ((modes, 'x', dict(mew=2.2)), (held['modes'] if held else [], 'o', dict(mew=1.5, mfc='none'))):
            for m in found:
                ys = [m['lam'].imag, -m['lam'].imag] if m['pair'] else [0.0]
                ax_poles.plot([m['lam'].real] * len(ys), ys, marker, color=colour_of(m['name']), ms=8, **kw)
        size = max(abs(m['lam']) for m in shown)
        ax_poles.set_xlim(-1.12 * size, max(0.25 * size, 1.3 * max([m['lam'].real for m in shown] + [0.0])))
        ax_poles.set_ylim(-0.7 * size, 0.7 * size)
        ax_poles.axvline(0.0, color='k', lw=0.8)
        ax_poles.axhline(0.0, color='k', lw=0.5)
        ax_poles.set(xlabel='real part σ [1/s]', ylabel='imaginary part [rad/s]')
        ax_poles.set_title('Poles at %.2f m/s (stable left of 0)' % p['V'], fontsize=9)
        ax_poles.grid(True, lw=0.4, alpha=0.6)
        entries = [Line2D([], [], ls='none', marker='s', color=c, label=label) for label, c, _ in KINDS]
        entries += [Line2D([], [], ls='none', marker='x', mew=2, color='0.3', label='bare airframe')]
        if held:
            entries += [Line2D([], [], ls='none', marker='o', mfc='none', color='0.3', label='with the stabiliser')]
        entries += [Line2D([], [], color='0.3', lw=1.0, label='path over the speed')]
        self.fig.legend(handles=entries, loc='outside upper center', ncol=len(entries), fontsize=7.5)

        # the modes and the commands as text
        ax_table.set_axis_off()
        lines = ['%-22s %-9s %s' % ('mode', 'level', 'time or damping')]
        lines += ['%-22s %-9s %s' % (m['name'][:22], STB.level_text(m['rating']['level']).replace('below Level 3', '< Level 3'),
                                     _numbers(m)) for m in modes]
        lines += ['', '%-8s %-22s %s' % ('command', 'largest acceleration', 'limited by')]
        for a in STB.HOVER_AXES:
            q = p['authority'][a]
            text = ('%.3g %s' % (q['accel'], 'm/s²' if a == 'lift' else 'rad/s²') if np.isfinite(q['accel']) and q['accel'] > 0 else
                    'no limit known' if q['accel'] > 0 else 'not available')
            lines.append('%-8s %-22s %s' % (a, text, q['limited_by'][:34]))
        ax_table.text(0.0, 1.0, '\n'.join(lines), family='monospace', fontsize=7, va='top', transform=ax_table.transAxes)
        ax_table.set_title('Modes with their levels, and the commands', fontsize=9)

        m = next((q for q in modes if q['name'] == tab.mode.get()), modes[0])
        for k, (label, z) in enumerate(m['shape'].items()):
            if abs(z) < 1e-3:
                continue
            ax_shape.annotate('', xy=(np.angle(z), abs(z)), xytext=(0.0, 0.0),
                              arrowprops=dict(arrowstyle='->', color=SERIES[k % 4], lw=2.0))
            ax_shape.plot([], [], color=SERIES[k % 4], lw=2.0, label='%s  %.2f ∠ %.0f°' % (label, abs(z), np.degrees(np.angle(z))))
        ax_shape.set_rmax(1.1)
        ax_shape.set_rticks([0.5, 1.0])
        ax_shape.tick_params(labelsize=7)
        ax_shape.set_title('Mode shape: %s (largest = 1)' % m['name'], fontsize=9)
        ax_shape.legend(fontsize=7.5, loc='center left', bbox_to_anchor=(1.25, 0.5))

        times = STB.mode_times(modes)
        for k, mt in enumerate(times):
            ax_time.plot(mt['tau'], k, 'o', color=BLUE if mt['stable'] else 'crimson', ms=7)
            if np.isfinite(mt['period']):
                ax_time.plot(mt['period'], k, 's', color='0.35', ms=6)
        for marker, colour, label in (('o', BLUE, 'time constant, decay'), ('o', 'crimson', 'time constant, growth'),
                                      ('s', '0.35', 'period')):
            ax_time.plot([], [], marker, color=colour, label=label)
        ax_time.set_xscale('log')
        ax_time.set_yticks(np.arange(len(times)), [t['name'] for t in times], fontsize=7.5)
        ax_time.set_ylim(-0.6, len(times) + 0.6)
        ax_time.legend(fontsize=6.5, loc='upper center', ncol=3, handletextpad=0.3, columnspacing=1.0)
        ax_time.set_xlabel('time [s] (log)')
        ax_time.set_title('Timescales', fontsize=9)
        ax_time.grid(True, which='both', lw=0.3, alpha=0.5, axis='x')

        resp = self.responses()
        for ax, part, var in ((ax_lon, 'long', tab.long_input), (ax_lat, 'lat', tab.lat_input)):
            q = resp[part].get(var.get())
            if q is None:
                ax.set_axis_off()
                continue
            for j, lab in enumerate(STB.FORWARD_OUTPUTS[part]):
                ax.plot(q['t'], q['y'][:, j], color=SERIES[j], label=lab)
                if q['closed'] is not None:
                    ax.plot(q['t'], q['closed'][:, j], color=SERIES[j], ls='--')
            if q['closed'] is not None:
                ax.plot([], [], color='0.3', ls='--', label='with the stabiliser')
            ax.axhline(0.0, color='k', lw=0.5)
            ax.set_xlabel('t [s]')
            ax.set_title(('Pitch and height: ' if part == 'long' else 'Roll and yaw: ') + var.get(), fontsize=8.5)
            ax.legend(fontsize=7)
            ax.grid(True, lw=0.4, alpha=0.6)

    def _sweeps(self):
        r = self.result
        sw = r['sweeps']
        if not sw:
            return self._message('The sweeps are switched off (Flight & analysis → Forward flight and transition).')
        keys = [k for k in STB.FORWARD_SWEEPS if k in sw]
        now = {'cg': None, 'altitude': r['h'], 'gamma': 0.0, 'alpha': np.degrees(r['rules'].alpha)}
        titles = {'cg': 'CG along x', 'altitude': 'Altitude', 'gamma': 'Flight path (climb positive)', 'alpha': 'Angle of attack held'}
        top, low = self.fig.subplots(2, len(keys), sharey='row', squeeze=False)
        self.tab.plots.name([titles[key] for key in keys] * 2, [*top, *low])          # (both plots of a sweep together)
        for k, key in enumerate(keys):
            s, ax_re, ax_im = sw[key], top[k], low[k]
            self._roots(ax_re, ax_im, s['x'], s['tracks'], lambda n: True)
            here = r['cg_x'] if key == 'cg' else now[key]
            for ax in (ax_re, ax_im):
                ax.axvline(here, color='crimson', lw=0.9, ls=':')
            if key == 'cg':
                cs = sw['cases']
                for i, name in enumerate(cs['names']):
                    for m, a in cs['tracks'].items():
                        if not np.isnan(a[i].real):
                            ax_re.plot(cs['x'][i], a[i].real, 'os^Dv'[i % 5], mfc='none', mec=colour_of(m), ms=6)
                            if abs(a[i].imag) > 0:
                                ax_im.plot(cs['x'][i], abs(a[i].imag), 'os^Dv'[i % 5], mfc='none', mec=colour_of(m), ms=6)
                    ax_im.plot([], [], 'os^Dv'[i % 5], mfc='none', mec='k', ms=6, label=name)
                if cs['names']:
                    ax_im.legend(fontsize=7)
            ax_re.set_title(titles[key], fontsize=9.5)
            gone = [q['reason'] for q in s['points'] if not q['ok']]
            ax_im.set_xlabel(STB.FORWARD_SWEEPS[key] + ('\nblank: %s' % textwrap.fill(gone[0], 60) if gone else ''), fontsize=9)
        top[0].set_yscale('symlog', linthresh=0.1)
        top[0].set_ylabel('real part σ [1/s]')
        low[0].set_ylabel('frequency ωd [rad/s]')
        entries = self._root_legend() + [Line2D([], [], color='crimson', lw=0.9, ls=':', label='the design')]
        self.fig.legend(handles=entries, loc='outside lower center', ncol=len(entries), fontsize=7.5)

    def _flight(self):
        r = self.result
        f = r['flight']
        if not f:
            return self._message('The flight in time is switched off (Flight & analysis → Forward flight and transition).')
        if 't' not in f or f['t'].size < 2:
            return self._message('The transition was not flown: %s' % f['reason'])
        t = f['t']
        axes = self.fig.subplots(2, 3, sharex=True)
        (ax_v, ax_h, ax_a), (ax_t, ax_s, ax_p) = axes
        self.tab.plots.name(('Airspeed', 'Height gained or lost', 'Attitude', 'Lift rotors',
                             'Control surfaces' if np.any(r['has_surfaces']) else 'Pitch rate', 'Shaft power'), axes.ravel())
        ax_v.plot(t, f['V'], color=BLUE)
        ax_v.axhline(f['V_target'], color='0.4', lw=0.8, ls='--')
        ax_v.annotate('asked for', (t[0], f['V_target']), xytext=(2, -9), textcoords='offset points', fontsize=7, color='0.3')
        ax_v.set(ylabel='[m/s]', title='Airspeed')
        ax_h.plot(t, f['h'], color=BLUE)
        ax_h.axhline(0.0, color='k', lw=0.6)
        ax_h.set(ylabel='[m]', title='Height gained or lost')
        ax_a.plot(t, f['theta'], color=BLUE, label='pitch attitude')
        if r['winged']:
            ax_a.plot(t, np.where(np.abs(f['alpha']) < 40.0, f['alpha'], np.nan), color=ORANGE, ls='--', label='angle of attack')
        ax_a.axhline(0.0, color='k', lw=0.6)
        ax_a.set(ylabel='[deg]', title='Attitude')
        ax_a.legend(fontsize=7)
        used = 100 * f['T'] / np.where(np.isfinite(f['T_max']), f['T_max'], np.nan)
        if np.any(np.isfinite(used)):
            for i, name in enumerate(r['rotor_names']):
                ax_t.plot(t, np.nan_to_num(used[:, i]), lw=1.2, label=name)
            ax_t.axhline(100.0, color='crimson', lw=0.8)
            ax_t.set(ylabel='thrust / largest thrust [%]', title='Lift rotors', ylim=(0, 110))
        else:
            for i, name in enumerate(r['rotor_names']):
                ax_t.plot(t, f['T'][:, i], lw=1.2, label=name)
            ax_t.set(ylabel='thrust [N]', title='Lift rotors')
        ax_t.legend(fontsize=6.5, ncol=2)
        if np.any(r['has_surfaces']):
            for i, (name, colour) in enumerate(zip(('ailerons', 'elevator', 'rudder'), (TEAL, ORANGE, VIOLET))):
                if r['has_surfaces'][i]:
                    ax_s.plot(t, f['surf'][:, i], color=colour, label=name)
                    for sign in (1, -1):
                        ax_s.axhline(sign * np.degrees(r['d_max'][i]), color='crimson', lw=0.8)
            ax_s.set(ylabel='[deg]', title='Control surfaces (red: their limits)')
            ax_s.legend(fontsize=7)
        else:
            ax_s.plot(t, f['q'], color=BLUE)
            ax_s.set(ylabel='[deg/s]', title='Pitch rate')
        ax_p.plot(t, f['P_lift'], color=RED, label='lift rotors')
        if r['pushed']:
            ax_p.plot(t, f['P_prop'], color=VIOLET, label='propellers')
        ax_p.set(ylabel='[W]', title='Shaft power', ylim=(0, None))
        ax_p.legend(fontsize=7)
        shades = {'accelerate': TEAL, 'cruise': '0.6', 'decelerate': ORANGE, 'hover': '0.8'}
        edges = [0] + [i for i in range(1, len(t)) if f['phase'][i] != f['phase'][i - 1]] + [len(t) - 1]
        for ax in axes.ravel():
            for a, b in zip(edges, edges[1:]):
                ax.axvspan(t[a], t[b], color=shades[f['phase'][a]], alpha=0.10, lw=0)
            for when, _ in f['stops']:
                ax.axvline(when, color='0.35', lw=0.9, ls='-.')
            ax.grid(True, lw=0.4, alpha=0.6)
        for ax in axes[1]:
            ax.set_xlabel('t [s]')
        entries = [Line2D([], [], color=c, lw=7, alpha=0.3, label=STB.PHASES[k]) for k, c in shades.items() if k in f['phase']]
        if f['stops']:
            entries.append(Line2D([], [], color='0.35', lw=0.9, ls='-.', label='the lift rotors stop or start'))
        self.fig.legend(handles=entries, loc='outside lower center', ncol=len(entries), fontsize=7.5)

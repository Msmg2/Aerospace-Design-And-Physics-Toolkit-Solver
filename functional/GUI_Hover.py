'''
The Hover condition of Results -> Stability (Main.run_hover; Stage 3 of
Docs/Stability_Plan.md), in four views, drawn on the figure of the Stability
tab (GUI_Stability.StabilityTab):

  Trim & rotors        the design from above with every rotor's direction of
                       rotation and thrust, the thrust used against the largest
                       one, and the largest acceleration of every command
  Derivatives          the main derivatives split by effect
  Sweeps               every mode's root (real part and frequency) against the CG
                       along x (with the loading cases), the CG height, the
                       altitude and the climb speed
  Modes & timescales   the pole map with the paths over the two CG sweeps, the
                       oscillations against the ADS-33 limits, the shape of a
                       chosen mode, every mode's time constant and period, and
                       the responses to a chosen input; with the stabiliser on
                       also its poles (circles) and responses (dashed)

HoverViews(tab): show(result, shapes), draw(view), summary(view), choices()
'''
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon

import Main
from GUI_Common import draw_shapes

STB = Main.STB
VIEWS = ('Trim & rotors', 'Derivatives', 'Sweeps', 'Modes & timescales')
FAMILY_COLOURS = {'heave': 'tab:green', 'pitch': 'tab:blue', 'roll': 'tab:orange', 'yaw': 'tab:purple'}
EFFECT_COLOURS = {'thrust': 'tab:blue', 'inplane': 'tab:orange', 'hub': 'tab:olive', 'torque': 'tab:purple',
                  'gyro': 'tab:pink', 'body': '0.55'}
KEY = ('Zw', 'Xu', 'Mu', 'Mq', 'Nr', 'Yv', 'Lv', 'Lp')
SYMBOL = {'Zw': 'Z_w', 'Xu': 'X_u', 'Mu': 'M_u', 'Mq': 'M_q', 'Nr': 'N_r', 'Yv': 'Y_v', 'Lv': 'L_v', 'Lp': 'L_p'}


def colour_of(name):
    return FAMILY_COLOURS.get(name.split()[0], 'tab:gray')


def size_of(name):
    '''marker size: the roots of pitch and roll can coincide, so roll is drawn smaller, inside'''
    return 12 if name.startswith('pitch') else 7.5


def line_of(name):
    '''solid: an oscillation; dashed: a real root that decays; dotted: one that grows'''
    return '-' if 'oscillation' in name else (':' if 'divergence' in name else '--')


def _numbers(m):
    if m['pair']:
        return 'ζ %.2f, ωn %.3g rad/s' % (m['zeta'], m['omega_n'])
    if m['sigma'] < 0:
        return 'τ %.3g s' % m['tau']
    return 'doubles in %.3g s' % m['t_double'] if m['sigma'] > 0 else 'neutral'


class HoverViews:
    '''See the module notes.'''

    def __init__(self, tab):
        self.tab = tab
        self.result, self.shapes = None, None

    @property
    def fig(self):
        return self.tab.fig

    def show(self, result, shapes):
        self.result, self.shapes = result, shapes

    def choices(self):
        '''(modes, longitudinal inputs, lateral inputs) for the drop-downs'''
        r = self.result
        if not r or not r.get('ok'):
            return [], [], []
        return [m['name'] for m in r['modes']], list(r['responses']['long']), list(r['responses']['lat'])

    def draw(self, view):
        {'Trim & rotors': self._trim, 'Derivatives': self._derivatives, 'Sweeps': self._sweeps,
         'Modes & timescales': self._modes}[view]()

    def summary(self, view):
        r = self.result
        tr = r['trim']
        if view == VIEWS[0]:
            used = [100 * q['T'] / q['T_max'] for q in tr['rotors']]
            text = ('Hover at %.0f m: every rotor %s; bank %.2f°, pitch %.2f°'
                    % (r['h'], ('at %.0f to %.0f %% of its largest thrust' % (min(used), max(used))
                                if max(used) - min(used) > 0.5 else 'at %.0f %% of its largest thrust' % used[0])
                       if np.isfinite(r['TW']) else 'balanced (largest thrust not known)',
                       round(np.degrees(tr['phi']), 6) + 0.0, round(np.degrees(tr['theta']), 6) + 0.0))
            if np.isfinite(r['TW']):
                text += '; largest thrust / weight %.2f' % r['TW']
            if r['thrust_ratio'] > 1.0 + 1e-9:
                text += '; download adds %.1f %% to the thrust' % (100 * (r['thrust_ratio'] - 1.0))
        else:
            text = '   '.join('%s: %s (%s)%s' % (m['name'], Main._root_text(m['lam']), _numbers(m),
                                                 '' if m['rating']['level'] is None else
                                                 ' [%s]' % STB.level_text(m['rating']['level'])) for m in r['modes'])
            s = r['stabiliser']
            if s:
                grow = [m for m in s['modes'] if m['sigma'] > 1e-9]
                text += '\nWith the stabiliser: ' + ('every mode decays' if not grow else 'still growing: ' + ', '.join(
                    '%s %s' % (m['name'], Main._root_text(m['lam'])) for m in grow))
        if r['notes']:
            text += '   |   %d note%s in the log' % (len(r['notes']), '' if len(r['notes']) == 1 else 's')
        return text

    # --- views -------------------------------------------------------------------
    def _trim(self):
        r = self.result
        rotors = r['trim']['rotors']
        grid = self.fig.add_gridspec(2, 2, width_ratios=(1.35, 1.0))
        axes = ax, ax_t, ax_c = [self.fig.add_subplot(g) for g in (grid[:, 0], grid[0, 1], grid[1, 1])]
        self.tab.plots.name(('From above', 'Thrust of every rotor', 'Largest commands'), axes)
        if self.shapes is not None:
            draw_shapes(ax, self.shapes, 1, 0)
        for q in rotors:
            R, (x, y) = 0.62 * self._radius(q), (q['hub'][0], q['hub'][1])
            colour = 'tab:red' if q['spin'] > 0 else 'tab:blue'
            # seen from above with the nose up the page, y runs to the right: counter-clockwise stays so
            t = np.radians(np.linspace(40.0, 320.0, 60)) * q['spin']
            px, py = y + R * np.cos(t), x - R * np.sin(t)
            ax.plot(px, py, color=colour, lw=1.8)
            ax.annotate('', xy=(px[-1], py[-1]), xytext=(px[-4], py[-4]),
                        arrowprops=dict(arrowstyle='-|>', color=colour, lw=1.8))
            ax.text(y, x, '%s\n%.1f N' % (q['name'], q['T']), ha='center', va='center', fontsize=8)
        cg = r['trim']['cg']
        ax.plot(cg[1], cg[0], 'X', color='crimson', mec='k', ms=11, label='CG')
        ax.plot([], [], color='tab:red', lw=1.8, label='turns counter-clockwise')
        ax.plot([], [], color='tab:blue', lw=1.8, label='turns clockwise')
        ax.set_aspect('equal', adjustable='datalim')
        ax.invert_yaxis()
        ax.set(xlabel='y (right) [m]', ylabel='x (aft) [m]', title='From above, nose up: thrust of every rotor')
        ax.legend(fontsize=8, loc='upper right')

        n = np.arange(len(rotors))
        T, top = np.array([q['T'] for q in rotors]), np.array([q['T_max'] for q in rotors])
        if np.all(np.isfinite(top)):
            ax_t.bar(n, top, color='0.88', edgecolor='0.6', label='largest thrust')
        ax_t.bar(n, T, color='tab:blue', width=0.55, label='hover')
        for i, q in enumerate(rotors):
            ax_t.text(i, T[i], '%.1f°\n%.0f rpm' % (q['c']['theta'], q['c']['rpm']), ha='center', va='bottom', fontsize=7.5)
        ax_t.set_xticks(n, [q['name'] for q in rotors], fontsize=8, rotation=20 if len(n) > 4 else 0)
        ax_t.set(ylabel='thrust [N]', title='Thrust of every rotor (collective, speed)')
        ax_t.legend(fontsize=8, loc='lower right')

        axes = STB.HOVER_AXES
        acc = [r['authority'][a]['accel'] for a in axes]
        y = np.arange(len(axes))
        shown = [a if np.isfinite(a) and a > 0 else np.nan for a in acc]
        ax_c.barh(y, shown, color=[FAMILY_COLOURS[f] for f in ('heave', 'roll', 'pitch', 'yaw')])
        ax_c.set_xscale('log')
        ok = [v for v in shown if np.isfinite(v)]
        if ok:
            ax_c.set_xlim(0.3 * min(ok), 8.0 * max(ok))
        for i, (a, v) in enumerate(zip(axes, shown)):
            text = ('%.3g %s' % (v, 'm/s²' if a == 'lift' else 'rad/s²') if np.isfinite(v) else
                    'no limit known' if acc[i] > 0 else 'not available')
            ax_c.annotate(text, (v if np.isfinite(v) else ax_c.get_xlim()[0], i), xytext=(4, 0),
                          textcoords='offset points', va='center', fontsize=8)
        ax_c.set_yticks(y, axes)
        ax_c.invert_yaxis()
        ax_c.set(xlabel='acceleration [m/s² or rad/s²] (log)', title='Largest command of each axis alone')
        for a in (ax, ax_t, ax_c):
            a.grid(True, lw=0.4, alpha=0.6)

    def _radius(self, q):
        for item in self.shapes or ():
            if item['type'] == 'rotor' and item['name'] == q['group']:
                d = item['polys'][0]
                return 0.5 * float(np.max(np.ptp(d, axis=0)))
        return 0.2

    def _derivatives(self):
        d = self.result['derivatives']
        order = [k for k in STB.EFFECTS if any(abs(d[n]['parts'][k]) > 1e-9 for n in KEY)]
        axes = [self.fig.add_subplot(2, 4, i + 1) for i in range(len(KEY))]
        self.tab.plots.name([SYMBOL[name] for name in KEY], axes, same_y=True)
        for ax, name in zip(axes, KEY):
            vals = [d[name]['parts'][k] for k in order]
            y = np.arange(len(order))
            ax.barh(y, vals, color=[EFFECT_COLOURS[k] for k in order])
            total = d[name]['total']
            ax.axvline(total, color='k', lw=1.6)
            ax.axvline(0.0, color='0.3', lw=0.6)
            lo, hi = min(vals + [0.0, total]), max(vals + [0.0, total])
            pad = 0.08 * (hi - lo) if hi > lo else 1e-3
            ax.set_xlim(lo - pad, hi + pad)
            ax.set_yticks(y, [STB.EFFECTS[k] for k in order], fontsize=8)
            ax.invert_yaxis()
            sign = d[name]['sign']
            ok = sign is None or abs(total) < 1e-12 or np.sign(total) == sign
            ax.set_title('%s = %+.4g %s\n%s' % (SYMBOL[name], total, d[name]['unit'], d[name]['meaning']), fontsize=8.5,
                         color='black' if ok else 'crimson')
            ax.tick_params(axis='x', labelsize=7)
            ax.locator_params(axis='x', nbins=5)
            ax.grid(True, lw=0.4, alpha=0.6, axis='x')

    def _sweeps(self):
        r = self.result
        sw = r['sweeps']
        if not sw:
            ax = self.fig.add_subplot(1, 1, 1)
            ax.set_axis_off()
            ax.text(0.5, 0.5, 'The sweeps are switched off (Flight & analysis → Stability in hover).', ha='center',
                    va='center', color='gray', transform=ax.transAxes)
            return
        now = {'cg': r['trim']['cg'][0], 'z': r['trim']['cg'][2], 'altitude': r['h'], 'climb': 0.0}
        titles = {'cg': 'CG along x', 'z': 'CG height', 'altitude': 'Altitude', 'climb': 'Climb speed'}
        top, low = self.fig.subplots(2, 4, sharey='row')
        self.tab.plots.name([titles[key] for key in STB.HOVER_SWEEPS] * 2, [*top, *low])      # (both plots of a sweep together)
        names = []
        for k, (key, label) in enumerate(STB.HOVER_SWEEPS.items()):
            s, ax_re, ax_im = sw[key], top[k], low[k]
            for name, arr in s['tracks'].items():
                names += [name] if name not in names else []
                kw = dict(color=colour_of(name), alpha=1.0 if not name[-1].isdigit() else 0.55)
                # (a single point between gaps would not show as a line)
                ax_re.plot(s['x'], arr.real, ls=line_of(name), marker='.', ms=3, **kw)
                if 'oscillation' in name:
                    ax_im.plot(s['x'], np.abs(arr.imag), ls='-', marker='.', ms=3, **kw)
            for ax in (ax_re, ax_im):
                ax.axvline(now[key], color='crimson', lw=0.9, ls=':')
                if key == 'z':
                    ax.axvline(s['z_rotor'], color='0.4', lw=0.9, ls='-.')
                ax.grid(True, lw=0.4, alpha=0.6)
            if key == 'cg':
                cs = sw['cases']
                for i, name in enumerate(cs['names']):
                    for m, arr in cs['tracks'].items():
                        if not np.isnan(arr[i].real):
                            ax_re.plot(cs['x'][i], arr[i].real, 'os^Dv'[i % 5], mfc='none', mec=colour_of(m), ms=6)
                            if 'oscillation' in m:
                                ax_im.plot(cs['x'][i], abs(arr[i].imag), 'os^Dv'[i % 5], mfc='none', mec=colour_of(m), ms=6)
                    ax_im.plot([], [], 'os^Dv'[i % 5], mfc='none', mec='k', ms=6, label=name)
                if cs['names']:
                    ax_im.legend(fontsize=7)
            ax_re.axhline(0.0, color='k', lw=0.8)
            ax_re.set_title(titles[key], fontsize=9.5)
            ax_im.set_xlabel(label)
            gone = [why for good, why in zip(s['ok'], s['reason']) if not good]
            if gone:
                ax_re.annotate('blank: %s' % gone[0], (0.03, 0.03), xycoords='axes fraction', fontsize=6.5, color='gray',
                               wrap=True)
        top[0].set_yscale('symlog', linthresh=0.1)
        top[0].set_ylabel('real part σ [1/s] (symlog)')
        low[0].set_ylabel('frequency ωd [rad/s]')
        entries = [Line2D([], [], color=c, label=f) for f, c in FAMILY_COLOURS.items()]
        entries += [Line2D([], [], color='0.3', ls=ls, label=t) for ls, t in (
            ('-', 'oscillation'), ('--', 'real root, decays'), (':', 'real root, grows'))]
        entries += [Line2D([], [], color='crimson', lw=0.9, ls=':', label='the design'),
                    Line2D([], [], color='0.4', lw=0.9, ls='-.', label='rotor plane')]
        self.fig.legend(handles=entries, loc='outside lower center', ncol=len(entries), fontsize=7.5)

    def _modes(self):
        r, tab = self.result, self.tab
        modes, held = r['modes'], r['stabiliser']
        ax_poles = self.fig.add_subplot(2, 3, 1)
        ax_fq = self.fig.add_subplot(2, 3, 2)
        ax_shape = self.fig.add_subplot(2, 3, 3, projection='polar')
        ax_time = self.fig.add_subplot(2, 3, 4)
        ax_lon, ax_lat = self.fig.add_subplot(2, 3, 5), self.fig.add_subplot(2, 3, 6)
        tab.plots.name(('Poles', 'Oscillations against ADS-33', 'Mode shape', 'Timescales', 'Pitch and heave response', 'Roll and yaw response'),
                       (ax_poles, ax_fq, ax_shape, ax_time, ax_lon, ax_lat))

        def cross(ax, m, marker, **kw):
            ys = [m['lam'].imag, -m['lam'].imag] if m['pair'] else [0.0]
            ax.plot([m['lam'].real] * len(ys), ys, marker, color=colour_of(m['name']), **kw)

        # pole map: x the bare airframe, o with the stabiliser; the paths over the CG sweeps
        if r['sweeps']:
            for key, ls in (('cg', ':'), ('z', '-')):
                for name, arr in r['sweeps'][key]['tracks'].items():
                    for sign in (1.0, -1.0):
                        ax_poles.plot(arr.real, sign * arr.imag, ls=ls, lw=1.0, alpha=0.6, color=colour_of(name))
        shown = list(modes) + (held['modes'] if held else [])
        for m in modes:
            cross(ax_poles, m, 'x', ms=size_of(m['name']), mew=2.2)
        for m in (held['modes'] if held else []):
            cross(ax_poles, m, 'o', ms=size_of(m['name']), mew=1.6, mfc='none')
        size = max(abs(m['lam']) for m in shown)
        grow = max([m['lam'].real for m in shown] + [0.0])
        ax_poles.set_xlim(-1.15 * size, max(0.25 * size, 1.3 * grow))
        ax_poles.set_ylim(-0.8 * size, 0.8 * size)
        ax_poles.axvline(0.0, color='k', lw=0.8)
        ax_poles.axhline(0.0, color='k', lw=0.5)
        ax_poles.set(xlabel='real part σ [1/s]', ylabel='imaginary part [rad/s]')
        ax_poles.set_title('Poles (stable left of 0)', fontsize=9)
        entries = [Line2D([], [], ls='none', marker='s', color=c, label=f) for f, c in FAMILY_COLOURS.items()]
        entries += [Line2D([], [], ls='none', marker='x', mew=2, color='0.3', label='bare airframe')]
        if held:
            entries += [Line2D([], [], ls='none', marker='o', mfc='none', color='0.3', label='with the stabiliser')]
        if r['sweeps']:
            entries += [Line2D([], [], color='0.3', ls=':', label='path over the CG along x'),
                        Line2D([], [], color='0.3', ls='-', label='path over the CG height')]
        self.fig.legend(handles=entries, loc='outside upper center', ncol=len(entries), fontsize=7.5)

        self._limits(ax_fq, shown)
        for m in modes:
            if m['pair']:
                ax_fq.plot(m['lam'].real, m['lam'].imag, 'x', color=colour_of(m['name']), ms=size_of(m['name']), mew=2.4,
                           label=m['name'])
        for m in (held['modes'] if held else []):
            if m['pair']:
                ax_fq.plot(m['lam'].real, m['lam'].imag, 'o', color=colour_of(m['name']), ms=size_of(m['name']), mew=1.6, mfc='none',
                           label='%s, stabilised' % m['name'])
        if any(m['pair'] for m in shown):
            ax_fq.legend(fontsize=7, loc='upper right')

        m = next((q for q in modes if q['name'] == tab.mode.get()), modes[0])
        for k, (label, z) in enumerate(m['shape'].items()):
            if abs(z) < 1e-3:
                continue
            ax_shape.annotate('', xy=(np.angle(z), abs(z)), xytext=(0.0, 0.0),
                              arrowprops=dict(arrowstyle='->', color='C%d' % k, lw=2.0))
            ax_shape.plot([], [], color='C%d' % k, lw=2.0, label='%s  %.2f ∠ %.0f°' % (label, abs(z),
                                                                                    np.degrees(np.angle(z))))
        ax_shape.set_rmax(1.1)
        ax_shape.set_rticks([0.5, 1.0])
        ax_shape.tick_params(labelsize=7)
        ax_shape.set_title('Mode shape: %s (v = %.1f m/s)' % (m['name'], r['v_ref']), fontsize=9)
        ax_shape.legend(fontsize=7.5, loc='center left', bbox_to_anchor=(1.25, 0.5))

        times = r['mode_times']
        level = {q['name']: q['rating']['level'] for q in modes}
        for k, mt in enumerate(times):
            ax_time.plot(mt['tau'], k, 'o', color='tab:blue' if mt['stable'] else 'crimson', ms=7)
            if np.isfinite(mt['period']):
                ax_time.plot(mt['period'], k, 's', color='0.35', ms=6)
        ax_time.plot([], [], 'o', color='tab:blue', label='time constant, decay')
        ax_time.plot([], [], 'o', color='crimson', label='time constant, growth')
        ax_time.plot([], [], 's', color='0.35', label='period')
        for (name, t), colour in zip(r['scales'].items(), ('tab:brown', 'tab:purple')):
            ax_time.axvline(t, color=colour, lw=1.3, ls='--',
                            label={'rev': 'one rotor turn', 'v_h / g': 'induced velocity / g'}[name] + ' %.2g s' % t)
        ax_time.set_xscale('log')
        ax_time.set_yticks(np.arange(len(times)), [t['name'] + {1: ' (L1)', 2: ' (L2)', 3: ' (L3)', STB.WORSE: ' (<L3)'}
                                                   .get(level.get(t['name']), '') for t in times], fontsize=7.5)
        ax_time.set_ylim(-0.6, len(times) + 1.1)
        ax_time.legend(fontsize=6.5, loc='upper center', ncol=3, handletextpad=0.3, columnspacing=1.0)
        ax_time.set_xlabel('time [s] (log)')
        ax_time.set_title('Timescales', fontsize=9)
        ax_time.grid(True, which='both', lw=0.3, alpha=0.5, axis='x')

        for ax, part, var in ((ax_lon, 'long', tab.long_input), (ax_lat, 'lat', tab.lat_input)):
            resp = r['responses'][part].get(var.get())
            if resp is None:
                ax.set_axis_off()
                continue
            for j, (lab, _, _) in enumerate(STB.HOVER_OUTPUTS[part]):
                ax.plot(resp['t'], resp['y'][:, j], color='C%d' % j, label=lab)
                if resp['closed'] is not None:
                    ax.plot(resp['t'], resp['closed'][:, j], color='C%d' % j, ls='--')
            if resp['closed'] is not None:
                ax.plot([], [], color='0.3', ls='--', label='with the stabiliser')
            ax.axhline(0.0, color='k', lw=0.5)
            ax.set_xlabel('t [s]')
            ax.set_title(('Pitch and heave: ' if part == 'long' else 'Roll and yaw: ') + var.get(), fontsize=8.5)
            ax.legend(fontsize=7)
            ax.grid(True, lw=0.4, alpha=0.6)

    def _limits(self, ax, modes):
        '''the ADS-33 regions of the pitch and roll oscillations (HoverQualities), sized to the roots shown'''
        from HoverAnalysis.HoverQualities import ZETA_1, OMEGA_1, ZETA_1_SLOW, OMEGA_2, SIGMA_2
        pairs = [m['lam'] for m in modes if m['pair']]
        top = 1.25 * max([l.imag for l in pairs] + [1.1])
        left = -1.25 * max([-l.real for l in pairs] + [0.45])
        right = 1.25 * max([l.real for l in pairs] + [0.25])
        ax.set_facecolor((0.84, 0.15, 0.16, 0.12))                                       # Level 3
        amber, green = '#fbe3b8', '#cfe8cf'
        ax.add_patch(Polygon([(left, 0), (0, 0), (0, top), (left, top)], fc=amber, ec='none'))
        ax.add_patch(Polygon([(0, 0), (SIGMA_2, 0), (SIGMA_2, OMEGA_2), (0, OMEGA_2)], fc=amber, ec='none'))
        slope = np.sqrt(1.0 - ZETA_1 ** 2) / ZETA_1                                        # omega_d / -sigma at zeta 0.35
        ax.add_patch(Polygon([(0, 0), (left, 0), (left, min(top, -left * slope)), (-top / slope, top)]
                             if top < -left * slope else [(0, 0), (left, 0), (left, -left * slope)], fc=green, ec='none'))
        if top < -left * slope:
            ax.add_patch(Polygon([(left, 0), (left, top), (-top / slope, top), (0, 0)], fc=green, ec='none'))
        a = np.linspace(np.arccos(ZETA_1_SLOW), np.arccos(ZETA_1), 40)                     # angle from the -sigma axis
        ax.add_patch(Polygon([(0, 0)] + [(-OMEGA_1 * np.cos(t), OMEGA_1 * np.sin(t)) for t in a], fc=green, ec='none'))
        ax.axvline(0.0, color='k', lw=0.8)
        ax.set_xlim(left, right)
        ax.set_ylim(0.0, top)
        for text, c in (('Level 1', green), ('Level 2', amber), ('Level 3', '#f3dede')):
            ax.plot([], [], 's', color=c, mec='0.6', label=text)
        ax.set(xlabel='real part σ [1/s]', ylabel='ωd [rad/s]')
        ax.set_title('Pitch and roll oscillations: ADS-33 limits (piloted helicopters)', fontsize=8.5)
        ax.grid(True, lw=0.4, alpha=0.6)

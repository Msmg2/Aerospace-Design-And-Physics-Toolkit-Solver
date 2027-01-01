'''
Results -> Performance (Main.run_performance; Stage 5a of Docs/Inverse_Plan.md): what the
design can do at full power. The settings (RUNWAY_FIELDS: runway, flaps, climb) are in Design
Parameters -> Flight & analysis, the largest shaft power of the motors on every rotor group.

  Speed & power      drag and thrust, and the shaft power, over the speed in level flight
  Climb & ceiling    the rate of climb over the speed, and the best one over the altitude
  Turns              the load factor and the turn radius over the speed
  Take-off & landing the ground runs, and the path over the obstacle
  Table              every number, with its remark

Values to try (the new look's left column; phase 3 of Docs/Results_Redesign_Plan.md): the altitude of the speeds, climb
and turns, the runway altitude, the rolling friction and the extra drag area (Apply puts them into Flight & analysis and
Mission), the largest shaft power of each propeller (Apply puts it into every propulsion rotor group) and the mass (a
setting of the tab; blank = the weight estimate). Worked out as they are typed (one to three seconds), with a button
Recalculate and the tick "Work out as I type" beside. While values of the design differ, the design's curves are drawn
thin and grey behind. The cursor follows the speed (the distance on Take-off & landing).

PerformanceTab(parent): show(result)
'''
import copy
import tkinter as tk
from tkinter import ttk

import numpy as np

import Main
from GUI_Column import Field
from GUI_Common import ResultTab, hint

SZ = Main.SZ
VIEWS = ('Speed & power', 'Climb & ceiling', 'Turns', 'Take-off & landing', 'Table')
BLUE, ORANGE, TEAL, INK, MUTED = '#257de0', '#f47230', '#00b894', '#191919', '#666666'
WARN = '#dc3c3d'
DESIGN = '0.6'
RUNWAY_KEYS = ('h', 'h_runway', 'mu_roll')        # values to try kept in the settings Main.PERFORMANCE


def optional_float(text):
    '''a number, or None when left blank'''
    return float(text) if text.strip() else None


# the settings Main.PERFORMANCE: a card of Flight & analysis, and of the Requirements step of the Design mode
RUNWAY_FIELDS = [
    ('h_runway',    'Runway altitude [m]',                         float),
    ('mu_roll',     'Friction, rolling',                           float),
    ('mu_brake',    'Friction, braking',                           float),
    ('h_obst',      'Obstacle height [m]',                         float),
    ('t_rotate',    'Rotation before lift-off [s]',                float),
    ('t_free',      'Roll before braking [s]',                     float),
    ('V_app',       'Approach speed / stall speed',                float),
    ('gamma_app',   'Approach angle [deg]',                        float),
    ('idle',        'Thrust while braking / static thrust',        float),
    ('CL_to',       'Take-off CL_max (blank = clean)',             optional_float),
    ('dCD_to',      'Take-off flaps: extra CD',                    float),
    ('CL_ldg',      'Landing CL_max (blank = clean)',              optional_float),
    ('dCD_ldg',     'Landing flaps: extra CD',                     float),
    ('CL_ground',   'CL while rolling (blank = at α = 0)',         optional_float),
    ('method',      'Ground runs in the results',                  SZ.METHODS),
    ('roc_service', 'Climb left at the service ceiling [m/s]',     float),
    ('h',           'Speeds, climb, turns: altitude [m] (blank = flight altitude)', optional_float),
]


class PerformanceTab(ResultTab):
    '''See the module notes.'''

    TITLE = 'Performance'
    WHATIF_BUTTON = True                          # (one to three seconds: Recalculate beside, worked out as typed at first)

    def __init__(self, parent):
        self.view = tk.StringVar(value=VIEWS[0])
        super().__init__(parent, top=self._controls, figsize=(7, 5.5))
        self.result = None

    # --- values to try ----------------------------------------------------------------
    def _run(self):
        '''(the design, the analysis settings, the names of the included propulsion rotor groups) of the last Calculate'''
        found = self.context() if self.context is not None else None
        if not found or 'performance' not in found[1] or not (self.result or {}).get('ok'):
            return None
        aircraft, an = found
        props = [n for n, r in aircraft.get('rotors', {}).items() if r['include'] and r['role'] == 'propulsion']
        return aircraft, an, props

    def whatif_fields(self):
        found = self._run()
        if found is None:
            return []
        A, D, S = 'Analysis settings', 'Design', 'Setting of the tab'
        out = [Field('h', 'Altitude of speeds, climb and turns', 'm', -500.0, 20000.0, section=A, blank='the flight altitude'),
               Field('h_runway', 'Runway altitude', 'm', -500.0, 6000.0, section=A),
               Field('mu_roll', 'Friction, rolling', '', 0.0, 1.0, section=A),
               Field('f_extra', 'Extra drag area (stopped rotors, gear)', 'm²', 0.0, 10.0, section=A)]
        if found[2]:
            out.append(Field('P_max', 'Largest shaft power of each propeller', 'W', 1.0, 1e7, section=D, blank='no limit'))
        out.append(Field('mass', 'Mass', 'kg', 0.01, 1e5, kind='setting', section=S, blank='the weight estimate',
                         compare=True))
        return out

    def whatif_design(self):
        found = self._run()
        if found is None:
            return {}
        aircraft, an, props = found
        p = an['performance']
        out = {k: (None if p.get(k) is None else float(p[k])) for k in RUNWAY_KEYS}
        out['f_extra'] = float(an['mission']['f_extra'] or 0.0)
        if props:
            P = aircraft['rotors'][props[0]].get('P_max')
            out['P_max'] = None if P is None else float(P)
        out['mass'] = None
        return out

    def whatif_compute(self, values):
        found = self._run()
        if found is None:
            raise ValueError('Press Calculate first')
        aircraft, an, props = found
        ac = copy.deepcopy(aircraft)
        if 'P_max' in values:
            for n in props:
                ac['rotors'][n]['P_max'] = values['P_max']
        settings = dict(an['performance'], **{k: values[k] for k in RUNWAY_KEYS if k in values})
        mission = dict(an['mission'], f_extra=values.get('f_extra', an['mission']['f_extra']))
        weight = Main.run_weight(ac)
        if values.get('mass') is not None:
            weight = dict(weight, W=float(values['mass']))
        try:
            return Main.run_performance(ac, an['flight'], settings, weight=weight, mission=mission, rotor_settings=an['rotor'])
        except RuntimeError as err:
            raise ValueError(str(err)) from None

    def whatif_changes(self, values):
        out = {('analysis', 'performance', k): values[k] for k in RUNWAY_KEYS if k in values}
        if 'f_extra' in values:
            out[('analysis', 'mission', 'f_extra')] = values['f_extra']
        found = self._run()
        if 'P_max' in values and found is not None:
            out.update({('rotors', n, 'P_max'): values['P_max'] for n in found[2]})
        return out

    def _ref(self):
        '''the design's result to draw behind (while values of the design differ), or None'''
        ref = self.reference()
        return ref if ref and ref.get('ok') else None

    def _controls(self, parent):
        frame = ttk.Frame(parent)
        ttk.Label(frame, text='View').pack(side='left')
        box = ttk.Combobox(frame, textvariable=self.view, values=VIEWS, state='readonly', width=20)
        box.pack(side='left', padx=(6, 0))
        box.bind('<<ComboboxSelected>>', lambda e: self.redraw())
        hint(frame, 'Runway, flaps and climb settings: Design Parameters → Flight & analysis. Largest motor power: every rotor group.')
        return frame

    def open_view(self):
        return '%s / %s' % (self.TITLE, self.view.get())

    def show(self, result):
        self.result = result
        self.set_text(result.get('log') or result.get('note', ''))
        self.refresh_values()
        self.redraw()

    def redraw(self):
        self.clear_figure()
        r = self.showing()
        if not r or not r.get('ok'):
            self.summary.set((r or {}).get('note') or 'Press Calculate')
            self.draw()
            return
        self.summary.set(self._summary(r))
        {VIEWS[0]: self._speed, VIEWS[1]: self._climb, VIEWS[2]: self._turn, VIEWS[3]: self._runway, VIEWS[4]: self._table}[
            self.view.get()](r)
        self.draw()

    @staticmethod
    def _summary(r):
        lim, parts = r['level']['limits'], []
        parts.append('W/S %.1f N/m²' % r['WS'] + (', static T/W %.3f' % r['TW'] if np.isfinite(r['TW']) else ''))
        parts.append('stall %.1f m/s' % lim['V_stall'] + (', maximum %.1f m/s at %.0f m' % (lim['V_max'], r['h']) if lim['ok'] else ''))
        if r['climb']:
            c = r['profile']['service']
            parts.append('climb %.1f m/s' % r['climb']['rate_max'] + (', ceiling %.0f m' % c if np.isfinite(c) else ''))
        for key, name in (('take_off', 'take-off'), ('landing', 'landing')):
            if r[key]['ok']:
                parts.append('%s %.0f m (%.0f m on the ground)' % (name, r[key]['total'], r[key]['ground']))
        if r['hover'] and np.isfinite(r['hover']['TW']):
            parts.append('hover T/W %.2f' % r['hover']['TW'])
        text = '   |   '.join(parts)
        if r['notes']:
            text += '\n' + '; '.join(n[:1].upper() + n[1:] for n in r['notes'])
        return text

    # --- helpers --------------------------------------------------------------------
    @staticmethod
    def _dress(ax, x, y, title):
        ax.set(xlabel=x, ylabel=y)
        ax.set_title(title, fontsize=10)
        ax.grid(True, lw=0.4, alpha=0.6)
        ax.set_axisbelow(True)
        if ax.get_legend_handles_labels()[0]:
            ax.legend(fontsize=8)

    def _message(self, text):
        ax = self.fig.add_subplot(1, 1, 1)
        ax.set_axis_off()
        ax.text(0.5, 0.5, text, ha='center', va='center', color='gray', wrap=True, transform=ax.transAxes)

    @staticmethod
    def _dot(ax, x, y, text, dx=6, dy=6):
        ax.plot(x, y, 'o', ms=8, mfc=INK, mec='white', mew=1.2, zorder=5)
        ax.annotate(text, (x, y), xytext=(dx, dy), textcoords='offset points', fontsize=8, color=INK)

    # --- the views -------------------------------------------------------------------
    def _speed(self, r):
        lv = r['level']
        lim, V = lv['limits'], lv['V']
        a, b = self.fig.subplots(2, 1, sharex=True)
        self.plots.name(('Drag and thrust', 'Shaft power'), (a, b))
        ref = self._ref()
        if ref is not None:
            a.plot(ref['level']['V'], ref['level']['D'], color=DESIGN, lw=1.0, label='design: drag', zorder=1)
            if ref['level']['T'] is not None:
                b.plot(ref['level']['V'], ref['level']['P_need'], color=DESIGN, lw=1.0, label='design: power needed', zorder=1)
        a.plot(V, lv['D'], color=BLUE, lw=2, label='drag = thrust needed')
        if lv['T'] is not None:
            a.plot(V, lv['T'], color=ORANGE, lw=2, ls='--', label='thrust at full power')
            b.plot(V, lv['P_need'], color=BLUE, lw=2, label='shaft power needed')
            b.plot(V, lv['P'], color=ORANGE, lw=2, ls='--', label='shaft power at full power')
            if np.isfinite(lv['P_min']):
                self._dot(b, lv['V_P'], lv['P_min'], 'least power %.0f W at %.1f m/s' % (lv['P_min'], lv['V_P']), dy=-14)
        else:
            b.plot(V, lv['D'] * V, color=BLUE, lw=2, label='drag x speed')
        self._dot(a, lv['V_LD'], r['mass'] * Main.G / lv['LD'], 'best L/D %.1f at %.1f m/s' % (lv['LD'], lv['V_LD']), dy=-14)
        for ax in (a, b):
            if lim['ok']:
                ax.axvline(lim['V_max'], color=MUTED, lw=1, ls=':', label='maximum speed %.1f m/s%s'
                           % (lim['V_max'], ' (motor power)' if lim['limited'] else ''))
            ax.set_ylim(bottom=0.0)
        self._dress(a, '', 'force [N]', 'Level flight at %.0f m, from the stall speed %.1f m/s' % (r['h'], lim['V_stall']))
        pushers = {'fans': 'the fans', 'both': 'the propellers and fans'}.get(r.get('pushers'), 'the propellers')
        self._dress(b, 'speed [m/s]', 'shaft power [W]', 'Shaft power of %s' % pushers if lv['T'] is not None else
                    'Power (no propellers or fans)')

    def _climb(self, r):
        c, p = r['climb'], r['profile']
        if not c:
            self._message('No climb: %s.' % (r['level']['limits']['reason'] or 'the design cannot hold level flight'))
            return
        a, b = self.fig.subplots(1, 2)
        self.plots.name(('Rate of climb', 'Climb over the altitude'), (a, b))
        ref = self._ref()
        if ref is not None and ref['climb']:
            a.plot(ref['climb']['V'], ref['climb']['rate'], color=DESIGN, lw=1.0, label='design', zorder=1)
            b.plot(ref['profile']['rate'], ref['profile']['h'], color=DESIGN, lw=1.0, label='design', zorder=1)
        a.plot(c['V'], c['rate'], color=BLUE, lw=2, label='rate of climb' if self.new_look() else None)
        a.axhline(0.0, color='k', lw=0.8)
        self._dot(a, c['V_Y'], c['rate_max'], 'best rate %.2f m/s at %.1f m/s' % (c['rate_max'], c['V_Y']), dx=-60, dy=8)
        rate_X = c['V_X'] * np.sin(c['gamma_max'])
        self._dot(a, c['V_X'], rate_X, 'steepest %.1f° at %.1f m/s' % (np.degrees(c['gamma_max']), c['V_X']), dx=8, dy=-12)
        a.margins(y=0.15)
        self._dress(a, 'speed [m/s]', 'rate of climb [m/s]', 'Climb at full power, %.0f m' % r['h'])
        b.plot(p['rate'], p['h'], color=BLUE, lw=2, label='best rate of climb')
        s = r['settings']['roc_service']
        if np.isfinite(p['service']):
            self._dot(b, s, p['service'], 'service ceiling %.0f m' % p['service'])
        if np.isfinite(p['absolute']):
            self._dot(b, 0.0, p['absolute'], 'absolute ceiling %.0f m' % p['absolute'])
        b.set_xlim(left=min(0.0, float(np.min(p['rate']))))
        b.margins(y=0.1)
        self._dress(b, 'best rate of climb [m/s]', 'altitude [m]', 'Climb over the altitude')

    def _turn(self, r):
        t = r['turn']
        if not t or not t['ok']:
            self._message('No level turn: %s.' % ((t or {}).get('reason') or r['level']['limits']['reason'] or 'no level flight'))
            return
        a, b = self.fig.subplots(1, 2)
        self.plots.name(('Load factor', 'Turn radius'), (a, b))
        ref = self._ref()
        if ref is not None and ref['turn'] and ref['turn']['ok']:
            a.plot(ref['turn']['V'], ref['turn']['n'], color=DESIGN, lw=1.0, label='design', zorder=1)
        a.plot(t['V'], t['n'], color=BLUE, lw=2, label='held at full power')
        a.plot(t['V'], np.minimum(t['n_stall'], 1.6 * np.nanmax(t['n'])), color=ORANGE, lw=2, ls='--', label='wing stalls')
        a.set_ylim(1.0, 1.5 * np.nanmax(t['n']))
        self._dress(a, 'speed [m/s]', 'load factor', 'Sustained turn at %.0f m' % r['h'])
        i = t['tightest']
        if i is not None:
            shown = np.where(t['radius'] <= 8.0 * t['radius'][i], t['radius'], np.nan)
            b.plot(t['V'], shown, color=BLUE, lw=2)
            self._dot(b, t['V'][i], t['radius'][i], 'tightest %.1f m at %.1f m/s' % (t['radius'][i], t['V'][i]), dy=-14)
            b.set_ylim(bottom=0.0)
        self._dress(b, 'speed [m/s]', 'turn radius [m]', 'Radius of that turn')

    def _runway(self, r):
        top, low = self.fig.subplots(2, 1)
        self.plots.name(('Take-off', 'Landing'), (top, low))
        s = r['settings']
        for ax, key, name in ((top, 'take_off', 'Take-off'), (low, 'landing', 'Landing')):
            d = r[key]
            if not d['ok']:
                ax.set_axis_off()
                ax.text(0.5, 0.5, '%s: %s.' % (name, d['reason']), ha='center', va='center', color='gray', wrap=True,
                        transform=ax.transAxes)
                continue
            gamma = np.radians(d['gamma'] if key == 'take_off' else s['gamma_app'])
            high = d['h_transition'] if key == 'take_off' else d['h_flare']
            angle = np.linspace(0.0, np.arccos(np.clip(1.0 - high / d['R'], -1.0, 1.0)), 25)
            x_arc, h_arc = d['R'] * np.sin(angle), d['R'] * (1.0 - np.cos(angle))
            if key == 'take_off':
                g = d['ground']
                parts = (('ground run', 0.0, d['s_run']), ('rotation', d['s_run'], g), ('transition', g, g + d['s_transition']),
                         ('climb', g + d['s_transition'], d['total']))
                x, h = np.concatenate([[0.0], g + x_arc, [d['total']]]), np.concatenate([[0.0], h_arc, [s['h_obst']]])
                wall, words = d['total'], 'lift-off %.1f m/s, climbs at %.1f°' % (d['V_LOF'], d['gamma'])
            else:
                f = d['s_approach'] + d['s_flare']
                parts = (('approach', 0.0, d['s_approach']), ('flare', d['s_approach'], f), ('free roll', f, f + d['s_free']),
                         ('braking', f + d['s_free'], d['total']))
                x = np.concatenate([[0.0], f - x_arc[::-1], [d['total']]])
                h = np.concatenate([[s['h_obst']], h_arc[::-1], [0.0]])
                wall, words = 0.0, 'approach %.1f m/s, touch-down %.1f m/s' % (d['V_A'], d['V_TD'])
            ax.plot(x, h, color=BLUE, lw=2.2, zorder=4)
            ax.fill_between(x, h, color=BLUE, alpha=0.08, lw=0)
            ax.plot([wall, wall], [0.0, s['h_obst']], color=WARN, lw=4, solid_capstyle='butt', zorder=3)
            tall = max(s['h_obst'], 1.0)
            for i, (text, x0, x1) in enumerate(parts):
                ax.axvline(x1, color=MUTED, lw=0.6, ls=':')
                # (short parts next to each other: their names on two levels)
                ax.annotate('%s\n%.0f m' % (text, x1 - x0), (0.5 * (x0 + x1), (-0.18 if i % 2 == 0 else -0.52) * tall), ha='center',
                            va='top', fontsize=7.5, color=INK, annotation_clip=False)
            ax.set_ylim(-1.0 * tall, 1.35 * tall)
            ax.axhline(0.0, color='k', lw=1.0)
            ax.set_yticks([0.0, s['h_obst']] if s['h_obst'] > 0 else [0.0])
            ax.margins(x=0.03)
            self._dress(ax, 'distance [m]', 'height [m]', '%s: %.0f m in all, %.0f m on the ground; %s' % (name, d['total'], d['ground'], words))
            ax.grid(False)

    def _table(self, r):
        rows = SZ.performance_table(r)
        ax = self.fig.add_subplot(1, 1, 1)
        ax.set_axis_off()
        last, lines = None, 0
        count = len(rows) + 1.4 * len({g for g, _, _, _ in rows})
        for group, name, value, remark in rows:
            if group != last:
                lines += 1.4 if last is not None else 0.7
                ax.text(0.01, 1.0 - lines / (count + 1.0), group, fontsize=9, fontweight='bold', color=INK, transform=ax.transAxes, va='center')
                last = group
            lines += 1.0
            y = 1.0 - lines / (count + 1.0)
            for x, text, align, colour in ((0.03, name, 'left', INK), (0.42, value, 'right', INK), (0.45, remark, 'left', MUTED)):
                ax.text(x, y, text, fontsize=8.5, ha=align, color=colour, transform=ax.transAxes, va='center')

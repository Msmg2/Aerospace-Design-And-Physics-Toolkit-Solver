'''
Results -> Ducted fans (Main.run_fans; Stages 1 and 2 of Docs/EDF_Integration_Plan.md, phase 2 of
Docs/Results_Redesign_Plan.md): every ducted fan group of the design at the flight condition and over the flight
speed, as the Fan Plotter of the EDF course shows one fan. The fans are inputs of Design Parameters -> Components; the
flight speed, the altitude and the climb speed (lift fans) are in Flight & analysis; the mission and the performance
use the fans in their own tabs.

The twelve plots (What to plot in the left column; those of DEFAULT_OFF start hidden):
  Thrust and shaft power          per fan at its own rpm, from rest to zero thrust, every group
  Efficiency and duct share       T V / Ps, and the share of the thrust on lip, duct and hub, every group
  Operating point on the fan line phi and psi: the fan line of the blade, the throttle lines at rest, at the
                                  flight condition and at zero thrust, the points as the speed rises; the mission's
                                  points and the point at the cursor's speed (of the group chosen)
  Velocity triangles              at the rms radius at the flight condition, of the group chosen
  and of the group chosen, per fan, over the flight speed along its axis unless said:
  Rpm for a thrust                the rpm and the shaft power each thrust needs, full throttle as a limit line
  Thrust at battery powers        one curve per battery power, with full throttle
  Jet speed                       per battery power, with V_e = V (no thrust)
  Overall efficiency              T V / battery power per battery power (right axis: T V / shaft power)
  Duct drag and net thrust        thrust - duct drag at full throttle and per battery power, and the duct drag
  Mission points                  the mission's segments (by number) on the thrust map
  At rest over the rpm            thrust and shaft power from 0 to the typed rpm; FM_e and FM_o the same at every rpm
  Tip Mach number                 over the rpm, with 0.7 and the rpm of full throttle at rest
A curve above full throttle (the typed rpm, or the shaft power above P_max) is drawn dotted.

Cursor: the flight speed; its table has one row per battery power and per thrust, and full throttle: thrust, rpm,
shaft power, jet speed, phi, psi, T V / battery power and a note (above full throttle, too fast for the power).

Values to try (the new look's left column): the curves (battery powers, thrusts, speeds up to, the battery power of
the fan line and the triangles, the speed of the operating point, the altitude, the motor x ESC efficiency: settings
of the tab, kept in the design file) and the fan values of the group chosen (Apply puts them into the design). The fans
are worked out again at once (Main.run_fans).

FanTab(parent): show(result, mission=None); .context() -> (aircraft, analysis settings) of the last Calculate, set by
the window; mission: the result of Main.run_mission (its points per segment), or None
'''
import copy
import tkinter as tk
from tkinter import ttk

import numpy as np
from matplotlib.lines import Line2D

import EDF
import Main
from GUI_Column import Field
from GUI_Common import ResultTab, hint
from GUI_Cursor import COLOUR as CURSOR
from GUI_Style import shades, DEFAULT_SHADE

# the design's values that can be tried (Design Parameters -> Components -> the fan group)
FAN_VALUES = ('rpm', 'phi', 'psi', 'D', 'hub', 'eps', 'L', 'K', 'P_max', 'f_duct')
KW = ('powers', 'P_point')                        # settings typed in kW, given to Main.run_fans in W

PLOTS = ('Thrust and shaft power', 'Efficiency and duct share', 'Operating point on the fan line', 'Velocity triangles',
         'Rpm for a thrust', 'Thrust at battery powers', 'Jet speed', 'Overall efficiency', 'Duct drag and net thrust',
         'Mission points', 'At rest over the rpm', 'Tip Mach number')
SPEED = 'flight speed along the fan axis [m/s]'
RPM = 'fan speed [rpm]'

COLOURS = ('#2e8b57', '#257de0', '#f47230', '#8e44ad', '#c0392b', '#16a085')
POWER, THRUST = '#0072b2', '#d55e00'              # the families: battery powers, thrusts
INK, MUTED, DESIGN = '#191919', '#777777', '0.6'


def kw(P):
    '''a battery power [W] as the plots name it'''
    return '%.3g kW' % (P / 1e3)


def _interp(V, y, x):
    '''y at x along V, straight between the neighbours; NaN where a neighbour is NaN or x is outside'''
    V, y = np.asarray(V, float), np.asarray(y, float)
    if not len(V) or not V[0] <= x <= V[-1]:
        return float('nan')
    i = int(np.clip(np.searchsorted(V, x) - 1, 0, len(V) - 2))
    if not (np.isfinite(y[i]) and np.isfinite(y[i + 1])):
        return float(y[i] if abs(x - V[i]) <= abs(x - V[i + 1]) else y[i + 1])
    w = 0.0 if V[i + 1] == V[i] else (x - V[i]) / (V[i + 1] - V[i])
    return float(y[i] + w * (y[i + 1] - y[i]))


def _near(V, flags, x):
    '''the flag of the point of V nearest to x'''
    return bool(np.asarray(flags)[int(np.argmin(np.abs(np.asarray(V, float) - x)))]) if len(V) else False


def _split(ax, x, y, over, label, colour, lw=2.0, ls='-', **kw):
    '''
    A curve: drawn as ls where the fan can fly it, dotted where it is above full throttle (both parts meet). The
    name goes to the part where the whole curve ends (its name then stands at that end). Returns (part, dotted part).
    '''
    y, over = np.asarray(y, float), np.asarray(over, bool)
    edge = over.copy()
    edge[1:] |= over[:-1]
    edge[:-1] |= over[1:]
    inside, beyond = np.where(~over, y, np.nan), np.where(edge, y, np.nan)
    ends = np.flatnonzero(np.isfinite(y))
    named = np.isfinite(inside).sum() >= 2 and not (len(ends) and over[ends[-1]] and np.isfinite(beyond).sum() >= 2)
    a, = ax.plot(x, inside, color=colour, lw=lw, ls=ls, label=label if named else '_' + label, **kw)
    b, = ax.plot(x, beyond, color=colour, lw=0.8 * lw, ls=':', label='_' + label if named else label, **kw)
    b.solid = (lw, ls)                            # (its legend entry is drawn as the part that can be flown)
    return a, b


def _legend(ax, **kw):
    '''the legend of a plot, the dotted parts of _split shown as the part that can be flown'''
    handles, labels = ax.get_legend_handles_labels()
    if not handles:
        return
    shown = [Line2D([], [], color=h.get_color(), lw=h.solid[0], ls=h.solid[1]) if hasattr(h, 'solid') else h for h in handles]
    ax.legend(shown, labels, **dict(dict(fontsize=7), **kw))


class FanTab(ResultTab):
    '''See the module notes.'''

    TITLE = 'Ducted fans'
    DEFAULT_OFF = ('Efficiency and duct share', 'Velocity triangles', 'Jet speed', 'Duct drag and net thrust',
                   'At rest over the rpm', 'Tip Mach number')

    def __init__(self, parent):
        super().__init__(parent, top=self._controls, figsize=(7, 5.5))
        self.result = self.mission = None
        self.context = None                       # set by the window
        self.cursor.rows = self._cursor_rows

    def _controls(self, parent):
        frame = ttk.Frame(parent)
        ttk.Label(frame, text='Fan group').pack(side='left')
        self.group = tk.StringVar()
        self.group_box = ttk.Combobox(frame, textvariable=self.group, state='readonly', width=16)
        self.group_box.pack(side='left', padx=(4, 0))
        self.group_box.bind('<<ComboboxSelected>>', lambda e: (self.refresh_values(), self.redraw()))
        hint(frame, 'Fans: Design Parameters → Components (Add component: Ducted fan group). Speed, altitude, climb '
                    'speed: → Flight & analysis. Motor and ESC efficiencies: → Mission.')
        return frame

    def show(self, result, mission=None):
        self.result, self.mission = result, mission
        names = list((result or {}).get('fans', {}))
        self.group_box['values'] = names
        if self.group.get() not in names:
            self.group.set(names[0] if names else '')
        self.set_text((result or {}).get('log', ''))
        self.refresh_values()
        self.redraw()

    # --- values to try ----------------------------------------------------------------
    def _fan(self):
        '''(the design, the analysis settings, the name and the dict of the group chosen) of the last Calculate, or None'''
        if self.context is None or not self.group.get():
            return None
        found = self.context()
        if not found:
            return None
        aircraft, an = found
        fan = aircraft.get('fans', {}).get(self.group.get())
        return None if fan is None else (aircraft, an, self.group.get(), fan)

    def whatif_fields(self):
        if self._fan() is None:
            return []
        S, F = 'Curves of the tab', 'Fan group "%s"' % self.group.get()
        return [Field('powers', 'Battery powers per fan', 'kW', 1e-3, 1e4, kind='setting', many=True, section=S,
                      blank='25, 50, 75 and 100 % of full throttle at rest'),
                Field('thrusts', 'Thrusts per fan', 'N', 1e-3, 1e5, kind='setting', many=True, section=S,
                      blank='25, 50 and 75 % of full throttle at rest'),
                Field('V_max', 'Speeds up to', 'm/s', 1.0, 1000.0, kind='setting', section=S,
                      blank='where the thrust at the fan speed falls to zero'),
                Field('P_point', 'Battery power of the fan line and the triangles', 'kW', 1e-3, 1e4, kind='setting',
                      section=S, blank='the fan at its own speed'),
                Field('V', 'Speed of the operating point', 'm/s', 0.0, 400.0, kind='setting', section=S,
                      blank='the flight condition (a lift fan: the climb speed)'),
                Field('h', 'Altitude', 'm', -500.0, 20000.0, kind='setting', section=S, blank='the flight condition'),
                Field('eta', 'Motor × ESC efficiency', '', 0.05, 1.0, kind='setting', section=S,
                      blank="the mission's (Mission settings)"),
                Field('rpm', 'Fan speed', 'rpm', 1000.0, 300000.0, section=F),
                Field('phi', 'Flow coefficient φ at rest', '', 0.05, 3.0, section=F),
                Field('psi', 'Loading coefficient ψ at rest', '', 0.05, 1.5, section=F),
                Field('D', 'Tip diameter D', 'm', 0.01, 5.0, section=F),
                Field('hub', 'Hub-to-tip ratio', '', 0.0, 0.95, section=F),
                Field('eps', 'Exit area / fan area ε', '', 0.05, 5.0, section=F),
                Field('L', 'Duct length', 'm', 0.0, 10.0, section=F),
                Field('K', 'Duct loss K', '', 0.0, 10.0, section=F),
                Field('P_max', 'Largest shaft power of one fan', 'W', 1.0, 1e7, section=F, blank='no limit'),
                Field('f_duct', 'Duct drag area of one fan', 'm²', 0.0, 10.0, section=F,
                      blank='estimated (a smooth nacelle)')]

    def whatif_design(self):
        found = self._fan()
        if found is None:
            return {}
        fan = found[3]
        out = {k: (None if fan.get(k) is None else float(fan[k])) for k in FAN_VALUES}
        out.update({k: None for k in ('powers', 'thrusts', 'V_max', 'P_point', 'V', 'h', 'eta')})
        return out

    def whatif_compute(self, values):
        found = self._fan()
        if found is None:
            raise ValueError('Press Calculate first')
        aircraft, an, name, _ = found
        ac = copy.deepcopy(aircraft)
        ac['fans'][name].update({k: values[k] for k in FAN_VALUES if k in values})
        EDF.check(ac['fans'][name], name)
        flight, rotor = dict(an['flight']), dict(an['rotor'])
        if values.get('V') is not None:
            flight['V'] = rotor['climb'] = values['V']
        if values.get('h') is not None:
            flight['h'] = values['h']
        settings = {k: values.get(k) for k in ('powers', 'thrusts', 'V_max', 'P_point', 'eta')}
        for k in KW:
            if settings[k] is not None:
                settings[k] = [1e3 * p for p in settings[k]] if k == 'powers' else 1e3 * settings[k]
        # blank powers and thrusts: those of the design's curves, so that the curves of other fan values compare
        mine = (((getattr(self, 'result', None) or {}).get('fans') or {}).get(name) or {}).get('curves')
        if mine:
            for k, key in (('powers', 'P'), ('thrusts', 'T')):
                if settings[k] is None:
                    settings[k] = [c[key] for c in mine[k]]
        return Main.run_fans(ac, flight, settings, rotor_settings=rotor, mission=an.get('mission'))

    def whatif_changes(self, values):
        return {('fans', self.group.get(), k): values[k] for k in FAN_VALUES if k in values}

    # --- the mission's points ---------------------------------------------------------
    def mission_points(self, name):
        '''[(number of the segment, MissionPlanner.OperatingPoint)] of the fan group name in the last mission'''
        segments = (self.mission or {}).get('segments') or []
        return [(i, p) for i, s in enumerate(segments, 1) for p in s.get('points', ()) if p['fan'] and p['group'] == name]

    # --- drawing ----------------------------------------------------------------------
    def redraw(self):
        self.clear_figure()
        r = self.showing()
        fans = (r or {}).get('fans') or {}
        if not fans:
            ax = self.fig.add_subplot(1, 1, 1)
            ax.set_axis_off()
            ax.text(0.5, 0.5, 'No ducted fan group is included.\n\nAdd one in Design Parameters → Components '
                              '(Add component: Ducted fan group),\nor start from the template "%s".'
                    % Main.TEMPLATES['edf_jet'], ha='center', va='center', color='gray', transform=ax.transAxes)
            self.summary.set('No ducted fans' if r is not None else 'Press Calculate')
            self.draw()
            return
        self.summary.set(self._summary(r))
        grid = self.fig.add_gridspec(3, 4)
        axes = [self.fig.add_subplot(grid[k // 4, k % 4]) for k in range(len(PLOTS))]
        self.plots.name(PLOTS, axes)
        a, b, c, d, e, f, g, h, i, j, k, l = axes
        ref = self.reference()                    # (the design, while values are tried)
        name = self.group.get() if self.group.get() in fans else next(iter(fans))
        refs = ((ref or {}).get('fans') or {}).get(name)
        self._groups(a, b, c, fans, refs)
        G = fans[name]
        C = G['curves']
        if C['point'] is not None:
            self._triangles(d, name, dict(G, point=C['point']), kw(C['P_point']))
        else:
            self._triangles(d, name, G)
        self._fan_line_extra(c, name, G)
        self._rpm_for_thrust(e, name, G, refs)
        self._thrust(f, name, G, refs)
        self._jet(g, name, G)
        self._efficiency(h, name, G)
        self._net(i, name, G)
        self._mission(j, name, G)
        self._static(k, name, G)
        self._tip(l, name, G)
        self.draw()

    @staticmethod
    def _dress(ax, x, y, title, legend=True):
        ax.set(xlabel=x, ylabel=y)
        ax.set_title(title, fontsize=9)
        ax.grid(True, lw=0.4, alpha=0.6)
        ax.set_axisbelow(True)
        if legend:
            _legend(ax)

    def _groups(self, a, b, c, fans, refs):
        '''the first three plots: every group, one colour each'''
        a2 = a.twinx()
        self.plots.follow(a2, a)
        for n, (name, g) in enumerate(fans.items()):
            col = COLOURS[n % len(COLOURS)]
            s, p = g['sweep'], g['point']
            a.plot(s['V'], s['T'], color=col, lw=2, label='%s: thrust' % name)
            a2.plot(s['V'], s['Ps'] / 1e3, color=col, lw=1.5, ls='--', label='%s: shaft power' % name)
            a.plot(g['V'], p['T'], 'o', ms=7, mfc=col, mec='white', mew=1.2, zorder=5)
            b.plot(s['V'], s['eta'], color=col, lw=2, label='%s: T V / Ps' % name)
            b.plot(s['V'], s['delta'], color=col, lw=1.5, ls='--', label='%s: duct share' % name)
            b.plot(g['V'], p['eta'], 'o', ms=7, mfc=col, mec='white', mew=1.2, zorder=5)
            L = g['lines']
            c.plot(L['phi'], L['psi_fan'], color=col, lw=2, label='%s: fan line, β2 %.1f°' % (name, g['blade']['beta2']))
            for phi_t, ls in zip(L['throttle'], (':', '-.', '--')):
                c.plot(phi_t, L['psi'], color=col, lw=0.9, ls=ls, alpha=0.7)
            along = g['curves']['along']
            if along is not None:                 # (the points as the speed rises, at the battery power chosen)
                c.plot(along['phi'], along['psi'], '.', color=col, ms=4)
                q = g['curves']['point'] or p
            else:
                c.plot(s['phi'], s['psi'], '.', color=col, ms=4)
                q = p
            c.plot(q['phi'], q['psi'], 'o', ms=8, mfc=col, mec='white', mew=1.2, zorder=5)
            c.plot(s['phi'][0], s['psi'][0], 's', ms=7, mfc='white', mec=col, mew=1.5, zorder=5)
        if refs is not None:
            s0 = refs['sweep']
            a.plot(s0['V'], s0['T'], color=DESIGN, lw=1.2, label='design: thrust', zorder=1)
            a2.plot(s0['V'], s0['Ps'] / 1e3, color=DESIGN, lw=1.0, ls='--', label='design: shaft power', zorder=1)
        a.axhline(0.0, color='k', lw=0.6)
        a.set_ylim(bottom=min(0.0, a.get_ylim()[0]))
        a2.set_ylim(bottom=0.0)
        self._dress(a, SPEED, 'thrust per fan [N]', 'Thrust (solid), shaft power (dashed)')
        a2.set_ylabel('shaft power per fan [kW]')
        if self.new_look() and a2.get_legend_handles_labels()[0]:     # (its curves get their names at the ends)
            a2.legend(fontsize=7, loc='lower left')
        lowest = min([-0.05] + [float(np.nanmin(g['sweep']['delta'])) for g in fans.values()
                                if np.any(np.isfinite(g['sweep']['delta']))])
        b.set_ylim(max(lowest - 0.05, -1.5), 1.0)
        b.axhline(0.0, color='k', lw=0.6)
        self._dress(b, SPEED, 'efficiency, share of the thrust',
                    'T V / Ps (solid), duct share δ (dashed)')
        c.set_xlim(left=0.0)
        c.set_ylim(0.0, 1.0)
        self._dress(c, 'flow coefficient φ', 'loading coefficient ψ',
                    'Fan line; throttle lines: rest ··· flight -·- no thrust ---')

    def _fan_line_extra(self, c, name, G):
        '''on the fan line: the mission's points of the group chosen, and its point at the cursor's speed'''
        pts = self.mission_points(name)
        if pts:
            colour = 'none' if self._differs else INK
            c.plot([p['phi'] for _, p in pts], [p['psi'] for _, p in pts], 'D', ms=5, mfc=colour, mec=INK, mew=1.0,
                   zorder=6, label='mission segments of %s' % name + (' (of the design)' if self._differs else ''))
            for n, p in pts:
                c.annotate(str(n), (p['phi'], p['psi']), xytext=(4, 3), textcoords='offset points', fontsize=7, color=INK)
            c.legend(fontsize=7)
        C, p0 = G['curves'], G['point']
        if C['along'] is not None:
            V, phi, psi, rpm = C['V'], C['along']['phi'], C['along']['psi'], C['along']['rpm']
        else:
            V, phi, psi, rpm = G['sweep']['V'], G['sweep']['phi'], G['sweep']['psi'], np.full(len(G['sweep']['V']), p0['rpm'])
        K = (p0['kappa'] - 1.0) / p0['eps'] ** 2
        grid = np.linspace(0.0, 1.0, 60)
        dot, = c.plot([], [], 'o', ms=9, color=CURSOR, mec='white', zorder=7)
        line, = c.plot([], [], color=CURSOR, lw=1.3, zorder=6)

        def update(x):
            q, n = _interp(V, phi, x), _interp(V, rpm, x)
            if not (np.isfinite(q) and np.isfinite(n) and n > 0):
                dot.set_data([], [])
                line.set_data([], [])
                return
            U = n * np.pi / 30.0 * G['size']['r_m']
            dot.set_data([q], [_interp(V, psi, x)])
            line.set_data(EDF.throttle_phi(grid, x / U, G['blade']['eta_f'], K, p0['eps']), grid)
        self.cursor.follow([dot, line], update)

    def _rpm_for_thrust(self, ax, name, G, refs):
        C = G['curves']
        V = C['V']
        ax2 = ax.twinx()
        self.plots.follow(ax2, ax)
        items = []
        for t, colour in zip(C['thrusts'], shades(THRUST, len(C['thrusts']), DEFAULT_SHADE)):
            label = '%.3g N' % t['T']
            items.append(_split(ax, V, t['rpm'], t['over'], label, colour)
                         + _split(ax2, V, t['Ps'] / 1e3, t['over'], '_' + label, colour, lw=1.3, ls='--'))
        self.family('thrusts', items, THRUST)
        ax.plot(V, C['full']['rpm'], color='k', lw=1.5, label='full throttle')
        if refs is not None:
            for t in refs['curves']['thrusts']:
                ax.plot(refs['curves']['V'], t['rpm'], color=DESIGN, lw=1.0, zorder=1, label='_design')
            ax.plot([], [], color=DESIGN, lw=1.0, label='design')
        ax.yaxis.set_major_formatter('{x:,.0f}')
        ax.set_ylim(bottom=0.0)
        ax2.set_ylim(bottom=0.0)
        ax2.set_ylabel('shaft power per fan [kW]')
        self._dress(ax, SPEED, 'fan speed [rpm]', 'Rpm (solid), shaft power (dashed) for a thrust')

    def _thrust(self, ax, name, G, refs):
        C = G['curves']
        V = C['V']
        items = [_split(ax, V, p['T'], p['over'], kw(p['P']), colour)
                 for p, colour in zip(C['powers'], shades(POWER, len(C['powers']), DEFAULT_SHADE))]
        self.family('powers', items, POWER)
        ax.plot(V, np.maximum(C['full']['T'], 0.0), color='k', lw=1.5, label='full throttle')
        if refs is not None:
            R = refs['curves']
            ax.plot(R['V'], np.maximum(R['full']['T'], 0.0), color=DESIGN, lw=1.2, zorder=1, label='design: full throttle')
            for p in R['powers']:
                ax.plot(R['V'], p['T'], color=DESIGN, lw=0.9, zorder=1, label='_design')
        ax.axhline(0.0, color='k', lw=0.6)
        ax.set_ylim(bottom=0.0)
        self._dress(ax, SPEED, 'thrust per fan [N]', 'Thrust at battery powers (η %.3f)' % C['eta'])

    def _jet(self, ax, name, G):
        C = G['curves']
        V = C['V']
        items = [_split(ax, V, p['Ve'], p['over'], kw(p['P']), colour)
                 for p, colour in zip(C['powers'], shades(POWER, len(C['powers']), DEFAULT_SHADE))]
        self.family('powers', items, POWER)
        ax.plot(V, V, color=DESIGN, lw=1.2, label='no thrust: V_e = V')
        ax.set_ylim(bottom=0.0)
        self._dress(ax, SPEED, 'jet speed V_e [m/s]', 'Jet speed at battery powers')

    def _efficiency(self, ax, name, G):
        C = G['curves']
        V, eta = C['V'], C['eta']
        items = [_split(ax, V, p['overall'], p['over'], kw(p['P']), colour)
                 for p, colour in zip(C['powers'], shades(POWER, len(C['powers']), DEFAULT_SHADE))]
        self.family('powers', items, POWER)
        top = max([0.0] + [float(np.nanmax(p['overall'])) for p in C['powers'] if np.any(np.isfinite(p['overall']))])
        ax.set_ylim(0.0, max(0.1, 1.15 * top))
        right = ax.secondary_yaxis('right', functions=(lambda y: y / eta, lambda y: y * eta))
        right.set_ylabel('T V / shaft power', fontsize=8)
        self._dress(ax, SPEED, 'T V / battery power', 'Overall efficiency at battery powers')

    def _net(self, ax, name, G):
        C = G['curves']
        V, D = C['V'], C['duct']
        items = [_split(ax, V, p['T'] - D, p['over'], kw(p['P']), colour)
                 for p, colour in zip(C['powers'], shades(POWER, len(C['powers']), DEFAULT_SHADE))]
        self.family('powers', items, POWER)
        ax.plot(V, np.maximum(C['full']['T'], 0.0) - D, color='k', lw=1.5, label='full throttle')
        ax.plot(V, D, color=MUTED, lw=1.5, ls='--', label='duct drag')
        ax.axhline(0.0, color='k', lw=0.6)
        self._dress(ax, SPEED, 'force per fan [N]', 'Net thrust (thrust − duct drag)')

    def _mission(self, ax, name, G):
        C = G['curves']
        V = C['V']
        items = [_split(ax, V, p['T'], p['over'], kw(p['P']), colour, lw=1.0, alpha=0.8)
                 for p, colour in zip(C['powers'], shades(POWER, len(C['powers']), DEFAULT_SHADE))]
        self.family('powers', items, POWER)
        ax.plot(V, np.maximum(C['full']['T'], 0.0), color='k', lw=1.5, label='full throttle')
        pts = self.mission_points(name)
        if pts:
            design = ' (of the design)' if self._differs else ''
            ax.plot([p['V'] for _, p in pts], [p['T'] for _, p in pts], 'o', ms=8, mfc='none' if design else INK, mec=INK,
                    mew=1.2, zorder=6, label='mission segments' + design)
            for n, p in pts:
                ax.annotate(str(n), (p['V'], p['T']), xytext=(5, 4), textcoords='offset points', fontsize=8, color=INK,
                            fontweight='bold')
            ax.set_xlim(0.0, max(V[-1], 1.05 * max(p['V'] for _, p in pts)))
        else:
            why = ('no mission result (see the Mission tab)' if not self.mission else
                   'the mission does not use the group %s' % name)
            ax.text(0.5, 0.55, why, transform=ax.transAxes, ha='center', va='center', color=MUTED, fontsize=8)
        ax.set_ylim(bottom=0.0)
        self._dress(ax, SPEED, 'thrust per fan [N]', 'Mission segments on the thrust map')

    def _static(self, ax, name, G):
        st = G['curves']['static']
        ax2 = ax.twinx()
        self.plots.follow(ax2, ax)
        ax.plot(st['rpm'], st['T'], color=POWER, lw=2, label='thrust')
        ax2.plot(st['rpm'], st['Ps'] / 1e3, color=THRUST, lw=1.5, ls='--', label='shaft power')
        if st['limited']:
            ax.axvline(st['rpm_full'], color='crimson', lw=1.0, ls='-.', label='full throttle (P_max)')
        ax.set_ylim(bottom=0.0)
        ax2.set_ylim(bottom=0.0)
        ax2.set_ylabel('shaft power per fan [kW]')
        ax.xaxis.set_major_formatter('{x:,.0f}')
        FMe, FMo = st['FMe'][-1], st['FMo'][-1]
        self._dress(ax, RPM, 'thrust per fan [N]', 'At rest: FM_e %.3f, FM_o %.3f at every rpm' % (FMe, FMo),
                    legend=False)
        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = ax2.get_legend_handles_labels()
        ax.legend(h1 + h2, l1 + l2, fontsize=7, loc='upper left')

    def _tip(self, ax, name, G):
        tip, st = G['curves']['tip'], G['curves']['static']
        ax.plot(tip['rpm'], tip['M'], color=POWER, lw=2, label='tip Mach number')
        ax.axhline(EDF.M_TIP, color='crimson', lw=1.0, ls='--', label='%.1f: compressibility matters' % EDF.M_TIP)
        ax.axvline(st['rpm'][-1], color=INK, lw=1.0, ls=':', label='fan speed %.0f rpm' % st['rpm'][-1])
        if st['limited']:
            ax.axvline(st['rpm_full'], color='crimson', lw=1.0, ls='-.', label='full throttle at rest (P_max)')
        if tip['rpm_limit'] <= tip['rpm'][-1]:
            ax.annotate('%.0f rpm' % tip['rpm_limit'], (tip['rpm_limit'], EDF.M_TIP), xytext=(-4, 6),
                        textcoords='offset points', ha='right', fontsize=7, color='crimson')
        ax.set_ylim(0.0, max(0.8, 1.05 * float(tip['M'][-1])))
        ax.xaxis.set_major_formatter('{x:,.0f}')
        self._dress(ax, RPM, 'tip Mach number', 'Tip Mach number', legend=False)
        _legend(ax, loc='lower right')

    @staticmethod
    def _triangles(ax, name, g, power=None):
        '''
        Inlet and exit velocity triangles at the rms radius, to scale: the axial flow to the right, the blade
        moving up. Each triangle closes as C = W + U: C and W start at a common point, U joins their tips.
        power: the battery power of the point (None: the fan at its own rpm).
        '''
        p = g['point']
        Vx, U, Cw2 = p['Vx'], p['U'], p['Cw2']

        def arrow(x0, y0, x1, y1, colour, text, where=0.5, dx=0.0, dy=0.0, ha='center'):
            ax.annotate('', xy=(x1, y1), xytext=(x0, y0),
                        arrowprops=dict(arrowstyle='-|>', color=colour, lw=1.8, shrinkA=0, shrinkB=0))
            ax.text(x0 + where * (x1 - x0) + dx, y0 + where * (y1 - y0) + dy, text, color=colour, fontsize=8,
                    ha=ha, va='center', bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.85))

        x2 = 1.7 * Vx                              # where the exit triangle starts
        pad = 0.04 * U
        # inlet: C1 = (Vx, 0) with no swirl, W1 = C1 - U = (Vx, -U), U from the tip of W1 up to the tip of C1
        arrow(0, 0, Vx, 0, INK, 'C1 = Vx = %.0f m/s' % Vx, dy=pad + 0.03 * U)
        arrow(0, 0, Vx, -U, '#257de0', 'W1, β1 = %.1f°' % p['b1'], dx=-0.06 * Vx, ha='right')
        arrow(Vx, -U, Vx, 0, MUTED, 'U = %.0f m/s' % U, dx=0.05 * Vx, ha='left')
        # exit: C2 = (Vx, Cw2), W2 = C2 - U = (Vx, Cw2 - U), U from the tip of W2 up to the tip of C2
        arrow(x2, 0, x2 + Vx, Cw2, INK, 'C2, α2 = %.1f°' % p['a2'], dy=pad + 0.03 * U)
        arrow(x2, 0, x2 + Vx, Cw2 - U, '#f47230', 'W2, β2 = %.1f°' % p['b2'], dx=-0.06 * Vx, ha='right')
        arrow(x2 + Vx, Cw2 - U, x2 + Vx, Cw2, MUTED, 'U', dx=0.05 * Vx, ha='left', where=0.3)
        ax.plot([x2, x2 + 1.15 * Vx], [0, 0], color=MUTED, lw=0.6, ls=':')
        ax.text(x2 + 1.08 * Vx, 0.5 * Cw2, 'Cw2 = ψU\n= %.0f m/s' % Cw2, color=MUTED, fontsize=7, ha='left', va='center')
        ax.set_xlim(-0.6 * Vx, x2 + 1.6 * Vx)
        ax.set_ylim(-1.12 * U, max(Cw2, 0.0) + 0.22 * U)
        ax.set_aspect('equal', adjustable='box')
        ax.set_xticks([])
        ax.set_yticks([])
        at = '%.0f rpm' % p['rpm'] + (', %s battery power' % power if power else '')
        ax.set_title('Triangles of %s at r_rms, %.1f m/s, %s: inlet | exit' % (name, g['V'], at), fontsize=9)
        for side in ('top', 'right', 'left', 'bottom'):
            ax.spines[side].set_visible(False)

    # --- the cursor's table -----------------------------------------------------------
    def _cursor_rows(self, label, x):
        '''the table at the cursor's flight speed x: full throttle, every battery power, every thrust (GUI_Cursor.rows)'''
        r = self.showing()
        fans = (r or {}).get('fans') or {}
        if label != SPEED or not fans:
            return None
        name = self.group.get() if self.group.get() in fans else next(iter(fans))
        G = fans[name]
        C = G['curves']
        V, eta = C['V'], C['eta']
        fan = (self._fan() or (None, None, None, {}))[3]
        P_max = self.whatif_values().get('P_max', fan.get('P_max')) if self.tried is not None else fan.get('P_max')

        def number(v, form):
            return form % v if np.isfinite(v) else '-'

        def row(at, T, n, Ps, Ve, phi, psi, note):
            overall = T * x / (Ps / eta) if np.isfinite(T) and np.isfinite(Ps) and Ps > 0 else float('nan')
            return (at, number(T, '%.2f'), number(n, '%.0f'), number(Ps, '%.0f'), number(Ve, '%.1f'), number(phi, '%.3f'),
                    number(psi, '%.3f'), number(overall, '%.3f'), note)

        def over_note(n, Ps):
            if P_max is not None and np.isfinite(Ps) and Ps > P_max * (1.0 + 1e-9):
                return 'above P_max (%.0f W)' % P_max
            if np.isfinite(n) and n > G['curves']['static']['rpm'][-1] * (1.0 + 1e-9):
                return 'above the fan speed (%.0f rpm)' % G['curves']['static']['rpm'][-1]
            return 'above full throttle'

        F = C['full']
        rows = [row('full throttle', max(_interp(V, F['T'], x), 0.0), _interp(V, F['rpm'], x), _interp(V, F['Ps'], x),
                    _interp(V, F['Ve'], x), _interp(V, F['phi'], x), _interp(V, F['psi'], x),
                    'P_max sets it' if _near(V, F['limited'], x) else '')]
        for p in C['powers']:
            values = [_interp(V, p[k], x) for k in ('T', 'rpm', 'Ps', 'Ve', 'phi', 'psi')]
            if _near(V, p['none'], x):
                note = 'too fast for this power'
                values = [float('nan')] * 6
            else:
                note = over_note(values[1], values[2]) if _near(V, p['over'], x) else ''
            rows.append(row(kw(p['P']) + ' battery', *values, note))
        for t in C['thrusts']:
            n, Ps = _interp(V, t['rpm'], x), _interp(V, t['Ps'], x)
            rows.append(row('for %.3g N' % t['T'], t['T'], n, Ps, float('nan'), _interp(V, t['phi'], x),
                            _interp(V, t['psi'], x), over_note(n, Ps) if _near(V, t['over'], x) else ''))
        columns = [('%s, per fan' % name, 150), ('Thrust [N]', 75), ('Rpm', 70), ('Shaft power [W]', 100),
                   ('Jet speed [m/s]', 95), ('φ', 55), ('ψ', 55), ('T V / battery power', 120), ('Note', 200)]
        return columns, rows

    def whatif_values(self):
        '''the values typed last that could be read ({} before any)'''
        return dict(getattr(self, '_values', None) or {})

    # --- the summary ------------------------------------------------------------------
    @staticmethod
    def _summary(r):
        lines = []
        for name, g in r['fans'].items():
            p = g['point']
            share = ', duct share = %.2f' % p['delta'] if np.isfinite(p['delta']) else ''
            full = g.get('full') or {}
            limit = (', full throttle = %.0f rpm by P_max (%.1f N each)' % (full['rpm'], full['T'])) if full.get('limited') else ''
            lines.append('%s (%d × %s) at %.1f m/s, %.0f rpm: thrust = %.1f N each (%.1f N), shaft power = %.0f W each '
                         '(%.0f W), jet = %.1f m/s, φ = %.3f, ψ = %.3f, η_f = %.3f, T V/Ps = %.3f%s, tip Mach = %.2f, '
                         'duct drag = %.2f N%s'
                         % (name, g['count'], Main.FAN_ROLES[g['role']].lower(), g['V'], p['rpm'], p['T'], g['T_total'],
                            p['Ps'], g['P_total'], p['Ve'], p['phi'], p['psi'], p['eta_f'], p['eta'], share, p['M_tip'],
                            g.get('D_duct', 0.0), limit))
            C = g.get('curves')
            if C:
                lines.append('Curves of %s: battery powers %s kW per fan (η motor × ESC = %.3f), thrusts %s N per fan, '
                             'speeds up to %.1f m/s'
                             % (name, ', '.join('%.3g' % (q['P'] / 1e3) for q in C['powers']), C['eta'],
                                ', '.join('%.3g' % t['T'] for t in C['thrusts']), C['V_max']))
        notes = '; '.join(n[:1].upper() + n[1:] for n in r.get('notes', []))
        return '\n'.join(lines) + ('\n' + notes + '.' if notes else '')

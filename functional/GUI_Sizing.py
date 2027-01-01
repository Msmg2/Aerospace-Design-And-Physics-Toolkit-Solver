'''
The requirements and the T/W (or P/W) against W/S chart of the Design mode (B -> A; Main.run_sizing, Stage
5a of Docs/Inverse_Plan.md). The mode itself is GUI_Inverse.py; the cards that resize the design are in
GUI_Resize.py.

SizingPanel(steps, owner)  its cards, on the steps they belong to: presets and quick fill, the requirements
                           and the runway on 'requirements'; the chart, the wing shape and drag, and the
                           tables of the last chart on 'point'
    .cards                 the FieldGroups, for undo, save and load (those of the ResizePanel too)
    .settings()            (Main.PERFORMANCE settings, Main.SIZING settings, Main.RESIZE settings)
    .set(perf, size, resize)
                           fill the cards
    .resize                the GUI_Resize.ResizePanel
    .show(result)          the tables of the design point
    .pick(WS, value)       a click in the chart: that point becomes the chosen one
draw_chart(fig, result)    the chart; returns its axes
chart_text(result)         the lines above it
'''
import tkinter as tk
from tkinter import ttk

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import Main
from GUI_Performance import RUNWAY_FIELDS
from GUI_Resize import ResizePanel

SZ = Main.SZ
# one colour per requirement, always the same (an order in which neighbours stay apart for
# colour-blind readers); the line style tells the same thing again
STYLE = {'V_cruise': ('#257de0', '-'), 'V_max': ('#f47230', '--'), 's_to': ('#00b894', '-'), 'roc': ('#f2a600', '--'),
         'ceiling': ('#ee7fac', '-'), 'n_turn': ('#008a17', '--'), 'V_stall': ('#6a4ce2', '-'), 's_ldg': ('#ec4647', '--')}
INK, MUTED = '#191919', '#666666'


def optional_float(text):
    '''a number, or None when left blank'''
    return float(text) if text.strip() else None


REQUIREMENT_FIELDS = [
    ('V_stall',      'Stall speed, at most [m/s]',                  optional_float),
    ('V_cruise',     'Cruise speed [m/s]',                          optional_float),
    ('h_cruise',     'Cruise: altitude [m]',                        float),
    ('share_cruise', 'Cruise: share of the full thrust (0 to 1)',   float),
    ('V_max',        'Maximum speed [m/s]',                         optional_float),
    ('h_max',        'Maximum speed: altitude [m]',                 float),
    ('s_to',         'Take-off distance, at most [m]',              optional_float),
    ('to_kind',      'Take-off distance counts',                    SZ.DISTANCES),
    ('s_ldg',        'Landing distance, at most [m]',               optional_float),
    ('ldg_kind',     'Landing distance counts',                     SZ.DISTANCES),
    ('roc',          'Rate of climb [m/s]',                         optional_float),
    ('h_roc',        'Climb: altitude [m]',                         float),
    ('V_roc',        'Climb: speed [m/s] (blank = best)',           optional_float),
    ('ceiling',      'Service ceiling [m]',                         optional_float),
    ('n_turn',       'Sustained turn: load factor',                 optional_float),
    ('V_turn',       'Turn: speed [m/s] (blank = cruise)',          optional_float),
    ('h_turn',       'Turn: altitude [m]',                          float),
]
HOVER_FIELDS = [('TW_hover', 'Hover thrust to weight, at least', optional_float)]
WING_FIELDS = [
    ('AR',        'Aspect ratio (blank = as it is)',            optional_float),
    ('taper',     'Taper, tip / root (blank = as it is)',       optional_float),
    ('sweep',     'Leading edge sweep [deg] (blank = as it is)', optional_float),
    ('drag_rule', 'When the wing grows',                        SZ.DRAG_RULES),
    ('CD0',       'CD0 (blank = from the polar)',               optional_float),
    ('k',         'k in CD0 + k CL² (blank = from the polar)',  optional_float),
    ('CL_max',    'Clean CL_max (blank = from the polar)',      optional_float),
    ('eta_prop',  'Propeller efficiency (blank = own propeller)', optional_float),
]
CHART_FIELDS = [
    ('axis',   'Vertical axis',                              SZ.AXES),
    ('basis',  'T/W is the',                                 SZ.BASES),
    ('WS_min', 'W/S from [N/m²] (blank = auto)',             optional_float),
    ('WS_max', 'W/S to [N/m²] (blank = auto)',               optional_float),
    ('WS',     'Chosen W/S [N/m²] (blank = suggested)',      optional_float),
    ('TW',     'Chosen T/W (blank = lowest allowed)',        optional_float),
    ('PW',     'Chosen P/W [W/N] (blank = lowest allowed)',  optional_float),
]
# ------------------------------------------------------------------------------
# The chart
# ------------------------------------------------------------------------------
def draw_chart(fig, res):
    ax = fig.add_subplot(1, 1, 1)
    if not res.get('keys'):
        ax.set_axis_off()
        ax.text(0.5, 0.5, res.get('note') or 'Type a requirement (a speed, a distance, a climb, a turn) to see its curve.',
                ha='center', va='center', color=MUTED, wrap=True, transform=ax.transAxes)
        return ax
    WS, column, points = res['WS'], res['column'], [p for p in (res['design'], res['suggested'], res['chosen']) if p]
    handles = []

    def name(key):
        return SZ.REQUIREMENTS[key][0]
    tops = [p['value'] for p in points if p['value'] is not None and np.isfinite(p['value'])]
    tops += [p['needs'][p['by']] for p in points if p['needs'] and np.isfinite(p['needs'][p['by']])]
    if column != 'TW_static':
        tops += [v for v in res['design']['has'].values() if np.isfinite(v)]
    top = 1.5 * max(tops) if tops and max(tops) > 0 else 1.0
    if res['curves']:
        low = np.where(np.isfinite(res['envelope']), res['envelope'], 10.0 * top)
        ax.fill_between(WS, low, 10.0 * top, where=WS <= res['WS_limit'] * (1.0 + 1e-9), color='#dcefe0', lw=0, zorder=0)
        handles.append(Patch(facecolor='#dcefe0', label='meets every requirement'))
    for key, c in res['curves'].items():
        colour, line = STYLE[key]
        y = np.where(np.isfinite(c[column]), c[column], np.nan)
        ax.plot(WS, y, color=colour, ls=line, lw=2.0, zorder=3, label=name(key))   # (the new look names it at its end)
        handles.append(Line2D([], [], color=colour, ls=line, lw=2.0, label=name(key)))
    for key, x in res['limits'].items():
        colour, line = STYLE[key]
        ax.axvline(x, color=colour, ls=line, lw=2.0, zorder=3, label=name(key) + ' (W/S at most)')
        handles.append(Line2D([], [], color=colour, ls=line, lw=2.0, label=name(key) + ' (W/S at most)'))

    def mark(p, marker, size, face, text, z):
        ax.plot(p['WS'], p['value'], ls='', marker=marker, ms=size, mfc=face, mec='white', mew=1.2, zorder=z)
        handles.append(Line2D([], [], ls='', marker=marker, ms=size, mfc=face, mec='white', label=text))
    now = res['design']
    if np.isfinite(now['value']):
        mark(now, 'o', 9, INK, 'baseline', 5)
    else:                                         # a different value on every curve
        for key, v in now['has'].items():
            ax.plot(now['WS'], v, ls='', marker='o', ms=8, mfc='white', mec=STYLE[key][0], mew=2.0, zorder=5)
        if now['has']:
            handles.append(Line2D([], [], ls='', marker='o', ms=8, mfc='white', mec=MUTED, mew=2.0,
                                  label='the baseline gives, per requirement'))
    if res['suggested'] and res['suggested']['value'] is not None:
        mark(res['suggested'], '*', 17, '#257de0', 'suggested', 6)
    if res['chosen'] and res['chosen']['value'] is not None:
        mark(res['chosen'], 'X', 12, '#dc3c3d', 'chosen', 7)
    ax.set_xlim(WS[0], WS[-1])
    ax.set_ylim(0.0, top)
    ax.set_xlabel('W/S [N/m²]')
    ax.set_ylabel({'TW_static': 'T/W, static at sea level', 'TW': 'T/W at the condition of each requirement',
                   'PW': 'P/W, shaft power [W/N]'}[column])
    ax.grid(True, lw=0.4, alpha=0.6)
    ax.set_axisbelow(True)
    fig.legend(handles=handles, loc='outside lower center', ncol=2, fontsize=8, frameon=False)
    return ax


def chart_text(res):
    if not res.get('keys'):
        return res.get('note') or 'No requirement is given yet.'
    axis, unit = SZ.AXES[res['axis']], ' W/N' if res['axis'] == 'PW' else ''

    def words(name, p):
        value = '' if p['value'] is None or not np.isfinite(p['value']) else ', %s %.3f%s' % (axis, p['value'], unit)
        return '%s: W/S %.1f N/m² (wing %.2f m²)%s' % (name, p['WS'], p['S'], value)
    lines = [words('Baseline', res['design'])]
    if res['suggested']:
        by = res['suggested']['by']
        lines.append(words('Suggested', res['suggested']) + (', set by the %s' % SZ.REQUIREMENTS[by][0].lower() if by else ''))
    if res['chosen']:
        missed = [r['name'].lower() for r in res['rows'] if not r['met']]
        lines.append(words('Chosen', res['chosen']) + (': MISSES the ' + ', the '.join(missed) if missed else ', meets everything'))
    if res['reason']:
        lines.append(res['reason'][:1].upper() + res['reason'][1:])
    return '\n'.join(lines)


# ------------------------------------------------------------------------------
# The sub-tab
# ------------------------------------------------------------------------------
class SizingPanel:
    '''
    See the module notes. steps: {step: its CardFlow}; owner: the GUI_Inverse.InverseMode (its aircraft, read(),
    analysis() and on_change() are used).
    '''

    def __init__(self, steps, owner, field_group, list_table, fill, help_module):
        self.owner, self._fill = owner, fill
        ch = dict(on_change=owner.on_change)
        size, perf = dict(Main.SIZING), dict(Main.PERFORMANCE)

        self.tab = tab = steps['requirements']
        card = tab.add(ttk.LabelFrame(tab, text='Quick fill', padding=8))
        help_module.labelled(card, 'Preset', help_module.HELP['Sizing preset'], title='Preset').grid(row=0, column=0, sticky='w')
        self.preset = tk.StringVar(value='choose...')
        box = ttk.Combobox(card, textvariable=self.preset, values=list(SZ.PRESETS), state='readonly', width=16)
        box.grid(row=0, column=1, sticky='w', padx=(6, 0))
        box.bind('<<ComboboxSelected>>', lambda e: self.use_preset(self.preset.get()))
        for row, (text, command) in enumerate((('Requirements from the baseline', self.from_design),
                                               ('Clear the requirements', self.clear)), 1):
            ttk.Button(card, text=text, command=command).grid(row=row, column=0, columnspan=2, sticky='ew', pady=(6, 0))
        self.message = tk.StringVar(value='Every value stays editable.')
        ttk.Label(card, textvariable=self.message, foreground='gray', wraplength=260, justify='left').grid(
            row=3, column=0, columnspan=2, sticky='w', pady=(6, 0))

        self.requirements = tab.add(field_group(tab, 'Requirements (blank = not used)', REQUIREMENT_FIELDS, size, columns=2,
                                                width=8, **ch))
        self.hover = tab.add(field_group(tab, 'Hover (designs with lift rotors)', HOVER_FIELDS, size, width=8, **ch))
        self.runway = tab.add(field_group(tab, 'Runway, flaps and climb', RUNWAY_FIELDS, perf, columns=2, width=8, **ch))

        tab = steps['point']
        self.chart = tab.add(field_group(tab, 'Chart and chosen point', CHART_FIELDS, size, width=8, **ch))
        ttk.Button(self.chart, text='Use the suggested point', command=self.unpick).grid(
            row=self.chart.next_row, column=0, columnspan=2, sticky='ew', pady=(6, 0))
        self.wing = tab.add(field_group(tab, 'Wing shape and drag for the chart', WING_FIELDS, size, width=8, **ch))

        card = tab.add(ttk.LabelFrame(tab, text='The requirements at the design point', padding=8))
        columns = (('name', 'Requirement', 34, 'w'), ('asked', 'Asked for', 11, 'e'), ('needs', 'Needs', 20, 'e'),
                   ('gives', 'At the point', 11, 'e'), ('met', 'Met', 6, 'center'), ('now', 'Met by the baseline', 17, 'center'))
        frame, self.need_table = list_table(card, columns, height=9)
        frame.grid(row=0, column=0, sticky='ew')
        columns = (('name', 'Point', 34, 'w'), ('design', 'Baseline', 18, 'e'), ('suggested', 'Suggested', 18, 'e'),
                   ('chosen', 'Chosen', 18, 'e'))
        frame, self.point_table = list_table(card, columns, height=7)
        frame.grid(row=1, column=0, sticky='ew', pady=(8, 0))
        self.notes = tk.StringVar(value='')
        ttk.Label(card, textvariable=self.notes, foreground='gray', justify='left', wraplength=760).grid(
            row=2, column=0, sticky='w', pady=(6, 0))
        self.resize = ResizePanel(steps, owner, field_group, list_table, fill, help_module)
        self.cards = (self.requirements, self.hover, self.chart, self.runway, self.wing) + self.resize.cards
        self._lifted = True
        self.result = None

    # --- settings ------------------------------------------------------------------
    def settings(self):
        size = {}
        for card in (self.requirements, self.hover, self.chart, self.wing):
            size.update(card.values())
        return self.runway.values(), size, self.resize.settings()

    def set(self, perf, size, resize):
        self.runway.set(perf)
        for card in (self.requirements, self.hover, self.chart, self.wing):
            card.set(size)
        self.resize.set(resize)

    def lifted(self):
        '''the baseline has lift rotors'''
        return any(r['include'] and r['role'] == 'lift' and r['positions'] for r in self.owner.aircraft['rotors'].values())

    def refresh(self):
        '''another baseline: the hover card shows only with lift rotors; the point masses to choose from are its own'''
        self.resize.refresh()
        lifted = self.lifted()
        if lifted != self._lifted:
            self._lifted = lifted
            if lifted:
                self.tab.cards.insert(2, self.hover)
            else:
                self.tab.cards.remove(self.hover)
                self.hover.grid_remove()
            self.tab.reflow()

    # --- the buttons -----------------------------------------------------------------
    def use_preset(self, name):
        perf, size = SZ.preset(name, self.lifted())
        self.runway.set(perf)
        self.hover.set(size)
        self.message.set('%s: friction %g and %g, obstacle %g m%s. Every value stays editable.'
                         % (name, perf['mu_roll'], perf['mu_brake'], perf['h_obst'],
                            ', hover T/W %g' % size['TW_hover'] if size else ''))

    def from_design(self):
        '''fill the requirements with what the baseline does now: every curve then passes through its point'''
        self.message.set('Working out the performance of the baseline...')
        self.tab.update_idletasks()
        try:
            aircraft, an = self.owner.read(), self.owner.analysis()
            weight = Main.run_weight(aircraft)
            perf = Main.run_performance(aircraft, an['flight'], an['performance'], weight=weight, mission=an['mission'],
                                        rotor_settings=an['rotor'])
            if not perf['ok']:
                raise ValueError(perf['note'])
            self.set(an['performance'], dict(Main.requirements_of(perf, an['sizing'], aircraft, weight, an['mission']),
                                             WS=None, TW=None, PW=None))
        except (ValueError, RuntimeError) as err:
            self.message.set('Not filled in: %s' % err)
            return
        self.message.set('Filled in with what the baseline does now. Change what it should do instead.')

    def clear(self):
        self.requirements.set({k: v for k, v in Main.SIZING.items() if v is None})
        self.hover.set(dict(TW_hover=None))
        self.message.set('No requirement is used.')

    def unpick(self):
        self.chart.set(dict(WS=None, TW=None, PW=None))

    def pick(self, WS, value):
        axis = {label: key for key, label in SZ.AXES.items()}[self.chart.vars['axis'].get()]
        self.chart.set({'WS': float('%.4g' % WS), axis: float('%.4g' % value)})

    # --- the tables --------------------------------------------------------------------
    def show(self, res):
        self.result = res
        if res is None or not res.get('keys'):
            self._fill(self.need_table, [])
            self._fill(self.point_table, [])
            self.notes.set((res or {}).get('note', ''))
            return
        self._fill(self.need_table, [('r%d' % i, r) for i, r in enumerate(SZ.requirement_table(res))])
        self._fill(self.point_table, [('p%d' % i, r) for i, r in enumerate(SZ.point_table(res))])
        self.notes.set('\n'.join('Note: %s.' % w for w in res['warnings']))

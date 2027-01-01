'''
The part of the Design mode (B -> A, GUI_Inverse.py) that resizes the baseline (Main.run_resize; Stages 5b and
5c of Docs/Inverse_Plan.md): the static margin and the tail volumes to reach, how the design may change, the
battery and the rotors, the limits, and the design before and after.

ResizePanel(steps, owner, ...)   its cards: the inputs on the step 'targets', the table on 'result'
    .cards                       the FieldGroups, for undo, save and load
    .settings(), .set(s)         the Main.RESIZE settings
    .show(result)                the before / after table (None: nothing worked out yet)
    .outdated()                  an input changed: the result cannot be used any more
    .on_size, .on_open, .on_save what the three buttons do (set by GUI_Inverse)
draw_before_after(fig, top, side, before, after, res)
                                 both designs in the two plots, the baseline in grey
before_after_text(res)           the lines above them
'''
import tkinter as tk
from tkinter import ttk

from matplotlib.lines import Line2D

import Main
from GUI_Common import draw_shapes

SZ = Main.SZ
INK, MUTED = '#191919', '#666666'


def optional_float(text):
    '''a number, or None when left blank'''
    return float(text) if text.strip() else None


TARGET_FIELDS = [
    ('SM',        'Static margin [fraction of the MAC]',  optional_float),
    ('V_H',       'Horizontal tail volume ratio V_H',     optional_float),
    ('V_V',       'Vertical tail volume ratio V_V',       optional_float),
    ('margin_at', 'The margin counts at the',             SZ.MARGIN_AT),
    ('arm',       'Tail arms are measured from the',      SZ.ARMS),
]
CHANGE_FIELDS = [
    ('wing',     'Wing area',                             SZ.WING_AREAS),
    ('move',     'For the static margin',                 SZ.MOVES),
    ('mass',     'Point mass that is moved',              ('battery',)),
    ('htail',    'For the horizontal tail volume',        SZ.TAIL_RULES),
    ('vtail',    'For the vertical tail volume',          SZ.TAIL_RULES),
    ('fuselage', 'The fuselage',                          SZ.FUSELAGE_RULES),
    ('gives',    'In a conflict, what gives way',         SZ.GIVES),
    ('conflict', 'In a conflict, the program should',     SZ.CONFLICTS),
]
POWER_FIELDS = [
    ('payload',       'Payload [kg]',                         optional_float),
    ('battery',       'The battery is sized',                 SZ.BATTERIES),
    ('range',         'Range of the whole flight [km]',       optional_float),
    ('endurance',     'Endurance of the whole flight [min]',  optional_float),
    ('C_max',         'Largest C-rate of the battery [1/h]',  optional_float),
    ('propulsion',    'Rotors that are resized',              SZ.PROPULSIONS),
    ('prop_by',       'A propeller gets a',                   SZ.ROTOR_BY),
    ('lift_by',       'A lift rotor gets a',                  SZ.ROTOR_BY),
    ('rotor_rule',    'Resized rotors should',                SZ.ROTOR_RULES),
    ('rotor_mass',    'Mass of a rotor with its motor',       SZ.ROTOR_MASSES),
    ('W_per_kg',      'Its power per mass [W/kg]',            optional_float),
    ('motor_reserve', 'Power reserve of the motors (0.2 = 20 %)', float),
    ('motors',        'Write the power the motors need into the rotor groups', bool),
]
LIMIT_FIELDS = [
    ('x_wing_min', 'Wing root, front limit x [m]',        optional_float),
    ('x_wing_max', 'Wing root, rear limit x [m]',         optional_float),
    ('x_tail_max', 'Tail roots, rear limit x [m]',        optional_float),
    ('x_mass_min', 'Point mass, front limit x [m]',       optional_float),
    ('x_mass_max', 'Point mass, rear limit x [m]',        optional_float),
    ('R_prop_max', 'Propeller, largest radius [m]',       optional_float),
    ('R_lift_max', 'Lift rotor, largest radius [m]',      optional_float),
]


class ResizePanel:
    '''See the module notes. steps: {step: its CardFlow}; owner: the GUI_Inverse.InverseMode.'''

    def __init__(self, steps, owner, field_group, list_table, fill, help_module):
        self.owner, self._fill = owner, fill
        self.on_size = self.on_open = self.on_save = lambda: None
        ch = dict(on_change=owner.on_change)
        defaults, tab = dict(Main.RESIZE), steps['targets']

        self.targets = card = tab.add(field_group(tab, 'What to reach (blank = stays as it is)', TARGET_FIELDS, defaults, width=8,
                                                  **ch))
        help_module.labelled(card, 'Fill in', help_module.HELP['Resize: fill in'], title='Fill in').grid(
            row=card.next_row, column=0, sticky='w', pady=(6, 0))
        self.fill_name = tk.StringVar(value='choose...')
        box = ttk.Combobox(card, textvariable=self.fill_name, values=list(SZ.FILLS), state='readonly', width=30)
        box.grid(row=card.next_row, column=1, sticky='ew', pady=(6, 0))
        box.bind('<<ComboboxSelected>>', lambda e: self.use_fill(self.fill_name.get()))
        self.changes = tab.add(field_group(tab, 'How the design may change', CHANGE_FIELDS, defaults, width=8, **ch))
        self.power = tab.add(field_group(tab, 'Payload, battery and rotors', POWER_FIELDS, defaults, width=8, **ch))
        self.limits = tab.add(field_group(tab, 'Limits (blank = automatic)', LIMIT_FIELDS, defaults, width=8, **ch))
        self.cards = (self.targets, self.changes, self.power, self.limits)

        tab = steps['result']
        card = self.result_card = ttk.LabelFrame(tab, text='New design', padding=8)
        row = ttk.Frame(card)
        row.grid(row=0, column=0, sticky='w')
        self.size_button = ttk.Button(row, text='Size the design', command=lambda: self.on_size())
        self.size_button.pack(side='left')
        self.open_button = ttk.Button(row, text='Open in Analyse  (A → B)', command=lambda: self.on_open(), state='disabled')
        self.open_button.pack(side='left', padx=(8, 0))
        self.save_button = ttk.Button(row, text='Save new design...', command=lambda: self.on_save(), state='disabled')
        self.save_button.pack(side='left', padx=(8, 0))
        self.message = tk.StringVar(value=self.START)
        self.message_label = ttk.Label(card, textvariable=self.message, justify='left', wraplength=700)
        self.message_label.grid(row=1, column=0, sticky='w', pady=(6, 4))
        columns = (('name', 'Value', 44, 'w'), ('before', 'Baseline', 12, 'e'), ('after', 'New', 12, 'e'), ('want', 'Wanted', 10, 'e'))
        frame, self.table = list_table(card, columns, height=24)
        frame.grid(row=2, column=0, sticky='ew')
        self.notes = tk.StringVar(value='')
        ttk.Label(card, textvariable=self.notes, foreground='gray', justify='left', wraplength=700).grid(row=3, column=0, sticky='w', pady=(6, 0))
        tab.add(card)
        self.result, self.fresh = None, False

    START = ('Size the design works out the wing area for the point of the chart, the sizes and places for the targets, the battery and '
             'the rotors, until the mass closes. It takes 10 to 30 s. The baseline and the design open in Analyse do not change.')

    # --- settings ---------------------------------------------------------------
    def settings(self):
        out = {}
        for card in self.cards:
            out.update(card.values())
        return out

    def set(self, values):
        for card in self.cards:
            card.set(values)

    def refresh(self):
        '''the drop-down of the point masses lists those of the baseline'''
        self.changes.widgets['mass'].configure(values=[pm[0] for pm in self.owner.aircraft['point_masses']])

    def use_fill(self, name):
        self.set(SZ.FILLS[name])

    # --- the result ---------------------------------------------------------------
    def show(self, res, message=None, colour=''):
        '''res: Main.run_resize result, or None; message: instead of the one of the result'''
        self.result, self.fresh = res, res is not None
        self._fill(self.table, [] if not res or not res.get('before') else [('r%d' % i, r) for i, r in enumerate(SZ.resize_table(res))])
        self.notes.set('' if not res else '\n'.join('Note: %s.' % n for n in res.get('notes', [])))
        if message is None and res is not None:
            message, colour = self._verdict(res)
        self.message.set(message or self.START)
        self.message_label.configure(foreground=colour)
        self._usable(res is not None and res.get('applies') and res.get('aircraft'))

    def _usable(self, on):
        for button in (self.open_button, self.save_button):
            button.configure(state='normal' if on else 'disabled')

    @staticmethod
    def _verdict(res):
        if not res.get('before'):
            return res.get('note', ''), 'crimson'
        if res['ok']:
            return ('Every target is met. Open in Analyse puts the new design%s there in the place of the open one (one Undo there brings that '
                    'back) and calculates it.' % (' with its longer mission' if res['segments'] else ''), 'darkgreen')
        text = res['note'] + '.'
        if res['after'] is not None:
            text += '\nShown is the closest design%s.' % SZ.resize_share_text(res)
            text += ' It can be used all the same.' if res['applies'] else ' It cannot be used (see "In a conflict, the program should" in step 5).'
        return text, 'crimson'

    def outdated(self):
        '''an input changed since the result'''
        if self.fresh:
            self.fresh = False
            self._usable(False)
            self.message.set('The inputs changed: press Size the design again.')
            self.message_label.configure(foreground='darkorange')


# ------------------------------------------------------------------------------
# The preview
# ------------------------------------------------------------------------------
def draw_before_after(fig, top, side, before, after, res):
    '''before, after: Main.drawing of the two designs'''
    top.clear()
    side.clear()
    for leg in list(fig.legends):
        leg.remove()
    for ax, i, j in ((top, 1, 0), (side, 0, 2)):
        ax.set_axis_on()
        draw_shapes(ax, before, i, j, ghost=True)
        draw_shapes(ax, after, i, j)
        for p, colour, size in ((res['before'], '0.45', 9), (res['after'], 'crimson', 12)):
            CG, z = p['CG'], p['CG'][2]
            ax.plot(CG[i], CG[j], 'X', color=colour, mec='k', ms=size, zorder=6)
            if p['geo']['S']:
                place = (p['x_np'], 0.0, z)
                ax.plot(place[i], place[j], 'D', color=colour, mec='k', ms=size - 3, zorder=6)
        ax.set_aspect('equal', adjustable='datalim')
        ax.grid(True, lw=0.4, alpha=0.6)
    top.set_title('Top view (nose up)', fontsize=10)
    top.set_xlabel('y (right) [m]')
    top.set_ylabel('x (aft) [m]')
    top.invert_yaxis()
    side.set_title('Side view', fontsize=10)
    side.set_xlabel('x (aft) [m]')
    side.set_ylabel('z (up) [m]')
    line = dict(ls='', mec='k')
    handles = [Line2D([], [], color='0.45', ls='--', label='baseline'),
               Line2D([], [], color='tab:blue' if res['before']['geo']['S'] else 'tab:purple', label='new design'),
               Line2D([], [], marker='X', color='crimson', ms=10, label='CG (grey: baseline)', **line)]
    if res['before']['geo']['S']:
        handles.append(Line2D([], [], marker='D', color='crimson', ms=8, label='neutral point (grey: baseline)', **line))
    fig.legend(handles=handles, loc='outside lower center', ncol=2, fontsize=8, frameon=False)


def before_after_text(res):
    b, a = res['before'], res['after']
    lines = ['Mass %.2f → %.2f kg' % (b['mass'], a['mass'])]
    if b['geo']['S']:
        lines[0] += ',  wing %.2f → %.2f m²,  static margin %.1f → %.1f %% of the MAC' % (
            b['geo']['S'], a['geo']['S'], 100.0 * b['SM_design'], 100.0 * a['SM_design'])
    if b.get('power') and a.get('power'):
        m, n = b['power']['mission'], a['power']['mission']
        lines.append('Battery %.2f → %.2f kg,  mission %.1f → %.1f km in %.0f → %.0f min,  charge at landing %.0f → %.0f %%' % (
            m['battery']['mass'], n['battery']['mass'], m['dist'], n['dist'], m['t_total'] / 60.0, n['t_total'] / 60.0, 100.0 * m['soc_end'], 100.0 * n['soc_end']))
    tails = ['%s %.3f → %.3f' % (key, b['geo']['tails'][key]['V'], a['geo']['tails'][key]['V']) for key in ('V_H', 'V_V') if b['geo']['tails'][key]]
    if tails:
        lines.append(',  '.join(tails))
    if not res['ok']:
        lines.append('The closest design: not every target is met.')
    return '\n'.join(lines)

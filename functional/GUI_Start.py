'''
The two modes of the ADAPTS window, and the start screen that asks which one to open.

MODES                      {key: (name, direction, what goes in and comes out, what it is for)}
StartScreen(parent, on_choice)
                           one large button per mode; on_choice(key)
ModeSwitch(parent, on_choice)
                           the two buttons at the top left of the window; .show(key) marks the one that is open
'''
import tkinter as tk
from tkinter import ttk

MODES = {
    'analyse': ('Analyse', 'A → B', 'Geometry in, performance out',
                'You have a design, or build one from components. ADAPTS works out its mass, aerodynamics, stability, '
                'performance, rotors and mission.'),
    'design': ('Design', 'B → A', 'Requirements in, geometry out',
               'You know what the aircraft should do. ADAPTS starts from a baseline you choose and works out the wing, tails, '
               'battery and rotors that do it.'),
}


def mode_label(key):
    '''"Analyse  A → B"'''
    return '%s  %s' % MODES[key][:2]


class StartScreen(ttk.Frame):
    '''See the module notes.'''

    def __init__(self, parent, on_choice):
        super().__init__(parent)
        self.columnconfigure(0, weight=1)
        self.rowconfigure(0, weight=1)
        ttk.Style(self).configure('Start.TButton', font=('Segoe UI', 14, 'bold'), padding=(24, 14))
        box = ttk.Frame(self)
        box.grid(row=0, column=0)
        ttk.Label(box, text='ADAPTS', font=('Segoe UI', 30, 'bold')).grid(row=0, column=0, columnspan=2)
        ttk.Label(box, text='What do you want to do?', font=('Segoe UI', 13)).grid(row=1, column=0, columnspan=2, pady=(4, 26))
        self.buttons = {}
        for column, (key, (_, _, short, text)) in enumerate(MODES.items()):
            card = ttk.Frame(box, padding=22, relief='solid', borderwidth=1)
            card.grid(row=2, column=column, sticky='nsew', padx=16)
            ttk.Label(card, text=short, font=('Segoe UI', 12, 'bold')).pack(anchor='w')
            ttk.Label(card, text=text, wraplength=400, justify='left').pack(anchor='w', pady=(8, 20))
            self.buttons[key] = ttk.Button(card, text=mode_label(key), style='Start.TButton', command=lambda k=key: on_choice(k))
            self.buttons[key].pack(side='bottom', fill='x')
        ttk.Label(box, text='Each mode has its own design and its own inputs. You can switch at the top left at any time.',
                  foreground='gray').grid(row=3, column=0, columnspan=2, pady=(26, 0))


class ModeSwitch(ttk.Frame):
    '''See the module notes.'''

    def __init__(self, parent, on_choice):
        super().__init__(parent)
        ttk.Style(self).configure('Mode.Toolbutton', font=('Segoe UI', 11, 'bold'), padding=(18, 5))
        self.mode = tk.StringVar(value='')
        for key in MODES:
            ttk.Radiobutton(self, text=mode_label(key), value=key, variable=self.mode, style='Mode.Toolbutton',
                            command=lambda k=key: on_choice(k)).pack(side='left', padx=(0, 4))

    def show(self, key):
        self.mode.set(key)

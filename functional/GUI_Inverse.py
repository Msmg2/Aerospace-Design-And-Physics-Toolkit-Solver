'''
The Design mode of the ADAPTS window (B -> A, Docs/Inverse_Plan.md): requirements in, geometry out. It has
its own baseline, mission and settings; the design open in the Analyse mode is only read when it is copied
as the baseline, and only replaced by the button Open in Analyse.

InverseMode(parent, bar, set_status, copy_open, open_design)
    parent, bar        frames for the steps with the preview, and for the toolbar buttons
    set_status(text, colour)
    copy_open()        the design of the Analyse mode in the format of a design file (ValueError while an
                       input there cannot be read)
    open_design(data)  hands a design file (a dict) to the Analyse mode

The steps are tabs, in the order they are used:
    1 Baseline         the design the sizing starts from (a template, a saved file, a copy of the open one)
    2 Requirements     what it should do (GUI_Sizing.py), and the runway
    3 Mission          flight condition, battery and powertrain, segments
    4 Design point     the T/W against W/S chart and the chosen point (GUI_Sizing.py)
    5 Targets          margin, tails, battery, rotors and the limits (GUI_Resize.py)
    6 New design       Size the design, the table before / after, Open in Analyse, Save new design
The preview at the right is GUI_InversePreview.py. The analyses are Main.run_sizing (the chart, half a second
after an edit) and Main.run_resize (Size the design, F5).

design_file(result, analysis)  the new design of a Main.run_resize result as a design file, with the settings
                               it was sized with and the mission its battery was made for

Save... writes the baseline and every input of the mode in the format of the other design files, so the Analyse
mode loads it too (it uses the baseline and leaves the requirements out). A name ending in .csv writes a
parameter sheet instead, and a sheet can be loaded and taken as the baseline (GUI_SheetDialog.py,
Docs/Parameter_Sheet_Plan.md).
'''
import copy
import json
import time
import traceback
import tkinter as tk
from tkinter import ttk, messagebox, filedialog

import Main
import GUI_Help as HELP
import GUI_SheetDialog as SHEET
from GUI_Common import Divider, History
from GUI_Design import (DEFAULT_ANALYSIS, FLIGHT_FIELDS, MISSION_FIELDS, FieldGroup, SegmentEditor, analysis_groups, fill,
                        list_table, page, solvers_from_analysis)
from GUI_InversePreview import InversePreview
from GUI_Sizing import SizingPanel
from GUI_View import DIVIDERS

SZ = Main.SZ
STEPS = {
    'baseline': ('1  Baseline', 'The sizing changes sizes, places and masses. The components, airfoils, materials and models come from '
                                'the baseline. Choose one that has the layout you want.'),
    'requirements': ('2  Requirements', 'Type what the aircraft should do. A blank requirement is not used. Every one adds a curve to the '
                                        'chart at the right. For a multicopter only the hover thrust to weight counts.'),
    'mission': ('3  Mission', 'The battery is sized for this mission, and the static margin counts at this flight condition. In step 5 a '
                              'range or an endurance can stretch the mission.'),
    'point': ('4  Design point', 'The green area of the chart meets every requirement, and the star is its lowest point. Click in the chart to '
                                 'choose another one. The new wing gets the wing loading of the chosen point.'),
    'targets': ('5  Targets', 'What the new design should reach besides the chart, and what may change for it. Blank targets leave that part '
                              'as it is.'),
    'result': ('6  New design', None),
}
CARRIED = ('rotor', 'wake', 'stability', 'hover', 'forward')      # settings of the baseline this mode has no inputs for


def design_file(result, analysis):
    '''See the module notes. analysis: the settings the result was worked out with.'''
    settings = {k: copy.deepcopy(v) for k, v in analysis.items() if k not in ('sizing', 'resize')}
    if result['segments']:
        settings['mission']['segments'] = copy.deepcopy(result['segments'])
    return dict(copy.deepcopy(result['aircraft']), analysis=settings)


class InverseMode(ttk.Frame):
    '''See the module notes.'''

    def __init__(self, parent, bar, set_status, copy_open, open_design):
        super().__init__(parent)
        self.set_status, self.copy_open, self.open_design = set_status, copy_open, open_design
        self.aircraft = Main.template('lift_cruise')
        self.source = 'Template: ' + Main.TEMPLATES['lift_cruise']
        self.carried = {k: copy.deepcopy(DEFAULT_ANALYSIS[k]) for k in CARRIED}
        self.alpha = tuple(Main.FLIGHT['alpha'])  # (the sweep of the baseline, not an input here)
        self.active = False                       # the mode is open (nothing is worked out while it is not)
        self._busy = True                         # inputs are being filled in: their changes are no edits
        self._job = None
        self._chart = None                        # (inputs, Main.run_sizing result)
        self._sized = None                        # (inputs, settings, Main.run_resize result)

        self._toolbar(bar)
        pane = ttk.PanedWindow(self, orient='horizontal')
        pane.pack(fill='both', expand=True)
        left = ttk.Frame(pane)
        left.columnconfigure(0, weight=1)
        left.rowconfigure(0, weight=1)
        self.notebook = ttk.Notebook(left)
        self.notebook.grid(row=0, column=0, sticky='nsew')
        self.steps = {key: page(self.notebook, title, intro) for key, (title, intro) in STEPS.items()}
        foot = ttk.Frame(left, padding=(0, 6))
        foot.grid(row=1, column=0, sticky='ew')
        self.back_button = ttk.Button(foot, text='◀  Back', command=lambda: self.go(-1))
        self.back_button.pack(side='left')
        self.next_button = ttk.Button(foot, text='Next  ▶', command=lambda: self.go(1))
        self.next_button.pack(side='left', padx=(6, 0))
        self._baseline_card()
        self._mission_cards()
        self.sizing = SizingPanel(self.steps, self, FieldGroup, list_table, fill, HELP)
        self.resize = self.sizing.resize
        self.resize.on_size, self.resize.on_open, self.resize.on_save = self.size, self.open, self.save_design
        self.preview = InversePreview(pane, on_pick=self.sizing.pick, on_view=self.draw)
        self.divider = Divider(pane, ((left, 3), (self.preview, 2)), DIVIDERS['steps_width'])
        for flow in self.steps.values():          # first layout; refined on resize
            flow.reflow(900)
        self.segments.load(Main.template_mission('lift_cruise'))
        self.sizing.refresh()
        self._busy = False
        self.history = History(self, self.state, self.restore, self._history_changed)
        self.notebook.bind('<<NotebookTabChanged>>', lambda e: self._step_changed())

    # --- the window ------------------------------------------------------------------
    def _toolbar(self, bar):
        ttk.Button(bar, text='▶  Size the design  (F5)', style='Accent.TButton', command=self.size).pack(side='left')
        ttk.Button(bar, text='Reset defaults', command=self.reset).pack(side='left', padx=(6, 0))
        ttk.Separator(bar, orient='vertical').pack(side='left', fill='y', padx=10)
        self.undo_button = ttk.Button(bar, text='↶ Undo', width=8, command=self.undo, state='disabled')
        self.undo_button.pack(side='left')
        self.redo_button = ttk.Button(bar, text='↷ Redo', width=8, command=self.redo, state='disabled')
        self.redo_button.pack(side='left', padx=(6, 0))
        ttk.Separator(bar, orient='vertical').pack(side='left', fill='y', padx=10)
        ttk.Button(bar, text='Save inputs...', command=self.save_inputs).pack(side='left')
        ttk.Button(bar, text='Load inputs...', command=self.load_inputs).pack(side='left', padx=(6, 0))
        ttk.Button(bar, text='Export tables...', command=self.export).pack(side='left', padx=(6, 0))

    def _baseline_card(self):
        tab = self.steps['baseline']
        card = tab.add(ttk.LabelFrame(tab, text='Choose the baseline', padding=10))
        ttk.Label(card, text='A template').grid(row=0, column=0, sticky='w')
        self.template_name = tk.StringVar(value='choose...')
        box = ttk.Combobox(card, textvariable=self.template_name, values=list(Main.TEMPLATES.values()), state='readonly', width=30)
        box.grid(row=0, column=1, sticky='ew', padx=(8, 0))
        box.bind('<<ComboboxSelected>>', lambda e: self.use_template(
            {label: key for key, label in Main.TEMPLATES.items()}[self.template_name.get()]))
        ttk.Button(card, text='Copy the design open in Analyse', command=self.use_open).grid(
            row=1, column=0, columnspan=2, sticky='ew', pady=(8, 0))
        ttk.Button(card, text='A saved design file...', command=self.use_file).grid(row=2, column=0, columnspan=2, sticky='ew', pady=(6, 0))
        ttk.Label(card, foreground='gray', justify='left', wraplength=340,
                  text='Its mission and flight condition come with it. The requirements and the targets stay as they are typed. The '
                       'baseline is a copy: the original does not change.').grid(row=3, column=0, columnspan=2, sticky='w', pady=(8, 0))
        card = tab.add(ttk.LabelFrame(tab, text='The baseline now', padding=10))
        self.about = tk.StringVar(value='')
        ttk.Label(card, textvariable=self.about, justify='left', wraplength=420).grid(row=0, column=0, sticky='w')

    def _mission_cards(self):
        tab = self.steps['mission']
        ch = dict(on_change=self.on_change)
        self.flight = tab.add(FieldGroup(tab, 'Flight condition', FLIGHT_FIELDS[:2], Main.FLIGHT, **ch))
        self.mission = tab.add(FieldGroup(tab, 'Battery and powertrain', MISSION_FIELDS, Main.MISSION, **ch))
        self.segments = tab.add(SegmentEditor(tab, Main.MISSION['segments'], on_change=self.on_change))

    def activate(self, on):
        '''the mode is opened or left'''
        self.active = on
        if on:
            self.refresh()

    # --- the steps ---------------------------------------------------------------------
    def step(self):
        return list(STEPS)[self.notebook.index('current')]

    def go_to(self, step):
        self.notebook.select(self.steps[step].scroll)

    def go(self, move):
        self.notebook.select(min(max(self.notebook.index('current') + move, 0), len(STEPS) - 1))

    def _step_changed(self):
        '''another step: its own view at the right'''
        step = self.step()
        self.back_button.configure(state='disabled' if step == 'baseline' else 'normal')
        self.next_button.configure(state='disabled' if step == 'result' else 'normal')
        if step in ('baseline', 'mission') or not self.winged():
            view = 'baseline'
        else:
            view = 'chart'
        if step == 'result':
            view = 'after' if self._has_design() else view
        self.preview.view.set(view)
        self.draw()

    # --- what the panels ask of their owner ----------------------------------------------
    def read(self):
        '''a copy of the baseline'''
        return copy.deepcopy(self.aircraft)

    def analysis(self):
        '''every setting, in the format of a design file (ValueError while an input cannot be read)'''
        performance, sizing, resize = self.sizing.settings()
        return dict(copy.deepcopy(self.carried), flight=dict(self.flight.values(), alpha=self.alpha),
                    mission=dict(self.mission.values(), segments=self.segments.segments()),
                    performance=performance, sizing=sizing, resize=resize)

    def winged(self):
        return any(s['include'] and s['role'] == 'wing' for s in self.aircraft['surfaces'].values())

    def on_change(self):
        '''every edit: work the preview out a moment later, record it for undo'''
        if self._busy:
            return
        self.history.edited()
        if self._job is not None:
            self.after_cancel(self._job)
        self._job = self.after(400, self.refresh)

    # --- undo / redo -----------------------------------------------------------------------
    def _cards(self):
        return (self.flight, self.mission) + self.sizing.cards

    def state(self):
        '''what undo restores: the baseline and the raw text of every input'''
        return dict(aircraft=copy.deepcopy(self.aircraft), source=self.source, carried=copy.deepcopy(self.carried), alpha=self.alpha,
                    fields=[{k: v.get() for k, v in card.vars.items()} for card in self._cards()],
                    segments=self.segments.segments())

    def restore(self, state):
        self._busy = True
        try:
            self.aircraft, self.carried = copy.deepcopy(state['aircraft']), copy.deepcopy(state['carried'])
            self.source, self.alpha = state['source'], state['alpha']
            for card, values in zip(self._cards(), state['fields']):
                for key, value in values.items():
                    card.vars[key].set(value)
            self.segments.load(state['segments'])
            self.sizing.refresh()
        finally:
            self._busy = False
        self.refresh()

    def _history_changed(self):
        self.undo_button.configure(state='normal' if self.history.can_undo() else 'disabled')
        self.redo_button.configure(state='normal' if self.history.can_redo() else 'disabled')

    def undo(self):
        if self.history.undo():
            self.set_status('Undone (Ctrl+Y to redo)', 'gray')

    def redo(self):
        if self.history.redo():
            self.set_status('Redone', 'gray')

    # --- the baseline ------------------------------------------------------------------------
    def set_baseline(self, data, source, everything=False):
        '''
        data: a design file. Its mission and flight condition are taken too; everything: also its requirements,
        runway and targets. Data that cannot be used raises an error before anything is changed.
        '''
        if not isinstance(data, dict):
            raise ValueError('This is not an ADAPTS design file')
        data = dict(data)
        an = data.pop('analysis', None)
        groups = analysis_groups(an) if an else None
        if an and 'mission' in an:
            self.segments.rows(an['mission']['segments'])
        if an and 'solvers' not in data:
            data['solvers'] = solvers_from_analysis(an)
        aircraft = Main.upgrade(data)
        Main.placements(aircraft)
        aircraft['airfoils'] = copy.deepcopy(aircraft['airfoils'])     # (upgrade shares the polar tables)

        self.history.record()                     # (an edit not yet in the undo list)
        self._busy = True
        try:
            self.aircraft, self.source = aircraft, source
            if an:
                self.carried = {k: copy.deepcopy(an[k]) if an.get(k) else copy.deepcopy(DEFAULT_ANALYSIS[k]) for k in CARRIED}
                self.alpha = tuple(an['flight']['alpha'])
                self.flight.set(an['flight'])
                if 'mission' in an:
                    self.mission.set({**{k: v for k, v in Main.MISSION.items() if k == 'transition'}, **an['mission']})
                    self.segments.load(an['mission']['segments'])
                if everything:
                    self.sizing.set(groups['performance'], groups['sizing'], groups['resize'])
            if self.carried['rotor'].get('simulate') not in aircraft['rotors']:
                self.carried['rotor'] = dict(self.carried['rotor'], simulate=None)
            self.sizing.refresh()
        finally:
            self._busy = False
        self.history.record()
        self.refresh()

    def _try_baseline(self, data, source, everything=False):
        '''set_baseline with its errors in a message; True when it was taken'''
        try:
            self.set_baseline(data() if callable(data) else data, source, everything)
        except (OSError, ValueError, KeyError, TypeError, IndexError, AttributeError) as err:
            SHEET.cannot_read(self, 'Baseline', source, err)       # (a sheet's problems in a list)
            return False
        self.set_status('Baseline: %s' % self.source)
        return True

    def use_template(self, key):
        an = {k: copy.deepcopy(DEFAULT_ANALYSIS[k]) for k in CARRIED + ('flight',)}
        an['mission'] = dict(copy.deepcopy(Main.MISSION), segments=Main.template_mission(key))
        return self._try_baseline(dict(Main.template(key), analysis=an), 'Template: ' + Main.TEMPLATES[key])

    def use_open(self):
        return self._try_baseline(self.copy_open, 'Copy of the design open in Analyse')

    def use_file(self, path=None, everything=False):
        path = path or SHEET.ask_open(self, 'A saved design file or parameter sheet')
        if not path:
            return False
        notes = []

        def data():
            found, said = SHEET.read(path)        # (a design file, or a parameter sheet)
            notes.extend(said)
            return found
        if not self._try_baseline(data, path, everything):
            return False
        SHEET.show_read(self, 'Baseline', path, self.aircraft, notes)   # (the marks of the estimates come with the baseline)
        return True

    def _about(self, weight):
        ac, lines = self.aircraft, [self.source, '']
        lines.append('Main body: %s' % Main.DESIGNS[ac['design']])
        lines.append('Total mass: %.2f kg' % weight['W'])
        for name, s in ac['surfaces'].items():
            if s['include']:
                lines.append('%s: %.3f m²' % (name, Main.surface_summary(ac, name)['S']))
        for name, r in ac['rotors'].items():
            if r['include']:
                lines.append('%s: %s, radius %.3g m' % (name, 'lift rotors' if r['role'] == 'lift' else 'propeller', r['R']))
        lines += ['%s: %.2f kg' % (pm[0], pm[1]) for pm in ac['point_masses']]
        self.about.set('\n'.join(lines))

    # --- the preview ---------------------------------------------------------------------------
    def _inputs(self):
        '''every input as text, to tell whether results still belong to them; None while one cannot be read'''
        try:
            return json.dumps([self.aircraft, self.analysis()], sort_keys=True, default=str)
        except ValueError:
            return None

    def _fresh(self):
        '''the new design belongs to the present inputs'''
        return self._sized is not None and self._sized[0] == self._inputs()

    def _has_design(self):
        return self._fresh() and self._sized[2].get('after') is not None

    def refresh(self):
        '''the previews and the state of the new design, after an edit or when the mode is opened'''
        if self._job is not None:
            self.after_cancel(self._job)
            self._job = None
        if not self.active:
            return
        fresh = self._fresh()
        if self._sized is not None and fresh != self.resize.fresh:       # (undo can bring the inputs back)
            if fresh:
                self.resize.show(self._sized[2])
            else:
                self.resize.outdated()
        self.preview.allow_after(self._has_design())
        if self.preview.view.get() == 'after' and not self._has_design():
            self.preview.view.set('chart' if self.winged() else 'baseline')
        self.draw()

    def draw(self):
        if not self.active:
            return
        view = self.preview.view.get()
        try:
            weight = Main.run_weight(self.aircraft)
            self._about(weight)
            chart = self._worked_chart() if view == 'chart' or self.step() == 'point' else None
            if view == 'chart':
                self.preview.show_chart(chart)
            elif view == 'after' and self._has_design():
                res = self._sized[2]
                self.preview.show_after(Main.drawing(res['before']['ac']), Main.drawing(res['after']['ac']), res)
            else:
                self.preview.show_baseline(Main.drawing(self.aircraft), weight)
        except (ValueError, RuntimeError) as err:      # half-typed inputs are normal here
            self.sizing.show(None)
            self.preview.show_error(str(err))
        except Exception as err:                  # unexpected: its type too, the details in the console
            traceback.print_exc()
            self.preview.show_error('unexpected %s: %s (details in the console)' % (type(err).__name__, err))

    def _requirements(self, an):
        '''the settings of the chart; the hover T/W only for a design with lift rotors'''
        return an['sizing'] if self.sizing.lifted() else dict(an['sizing'], TW_hover=None)

    def _worked_chart(self):
        '''Main.run_sizing on the present inputs (the last result again when nothing changed), its tables filled in'''
        an = self.analysis()
        made_of = json.dumps([self.aircraft, an['sizing'], an['performance'], an['mission']['f_extra'], an['rotor']], sort_keys=True, default=str)
        if self._chart is None or self._chart[0] != made_of:
            self.preview.info.set('Working out the chart...')
            self.update_idletasks()
            self._chart = made_of, Main.run_sizing(self.aircraft, self._requirements(an), an['performance'], mission=an['mission'],
                                                   rotor_settings=an['rotor'])
        self.sizing.show(self._chart[1])
        return self._chart[1]

    # --- the new design ---------------------------------------------------------------------------
    def size(self):
        '''the button Size the design (F5): Main.run_resize; True when it ran'''
        start = time.perf_counter()
        self.go_to('result')

        def failed(what):
            self._sized = None
            self.resize.show(None, 'Not sized: %s' % what, 'crimson')
            self.set_status('The design was not sized: %s' % what, 'crimson')
            self.refresh()
            return False

        def tell(text):
            self.set_status('Sizing the design: %s...' % text, 'gray')
            self.update_idletasks()
        try:
            an = self.analysis()
        except ValueError as err:
            return failed(err)
        self.resize.size_button.configure(state='disabled')
        root = self.winfo_toplevel()
        root.config(cursor='watch')
        try:
            result = Main.run_resize(self.aircraft, an['flight'], an['resize'], self._requirements(an), an['performance'],
                                     mission=an['mission'], rotor_settings=an['rotor'], wake_settings=an['wake'], progress=tell,
                                     transition=an['forward'])
        except (ValueError, RuntimeError) as err:
            return failed(err)
        except Exception as err:                  # unexpected: its type too, the details in the console
            traceback.print_exc()
            return failed('unexpected %s: %s (details in the console)' % (type(err).__name__, err))
        finally:
            self.resize.size_button.configure(state='normal')
            root.config(cursor='')
        self._sized = self._inputs(), an, result
        self.resize.show(result)
        took = time.perf_counter() - start
        if not result.get('before'):
            self.set_status('The design was not sized: %s' % result.get('note', ''), 'crimson')
        elif result.get('after') is None:         # (no design closes, or a conflict where the program should stop)
            self.set_status('No new design (%.1f s): the reason is in step 6' % took, 'crimson')
        elif result.get('ok'):
            self.set_status('Sized in %.1f s: every target is met' % took, 'darkgreen')
        else:
            self.set_status('Sized in %.1f s, but not every target can be met' % took, 'darkorange')
        if self._has_design():
            self.preview.view.set('after')
        self.refresh()
        return True

    def _new_design(self, action):
        '''the new design as a design file, or None: there is none that may be used, or the user said no'''
        self.refresh()                            # (an edit of the last moment)
        if not self._fresh() or not self._sized[2].get('applies') or not self._sized[2].get('aircraft'):
            return None
        _, an, result = self._sized
        if not result['ok'] and not messagebox.askyesno(
                action, 'Not every target is met:\n\n%s\n\nUse the closest design all the same?' % result['note']):
            return None
        return design_file(result, an)

    def open(self):
        '''the button Open in Analyse'''
        data = self._new_design('Open in Analyse')
        if data is not None:
            self.open_design(data)

    def _write(self, data, path):
        '''data as a JSON file or a parameter sheet (a path the user picks when None); True when it was written'''
        path = path or SHEET.ask_save(self)
        if not path:
            return False                          # the user pressed Cancel
        try:
            SHEET.write(data, path)
        except (OSError, TypeError, ValueError) as err:
            self.set_status('Not saved: %s' % err, 'crimson')
            messagebox.showerror('Cannot save', 'Nothing was saved to\n%s\n\n%s' % (path, err))
            return False
        self.set_status('Saved %s' % path)
        return True

    def save_design(self, path=None):
        '''the button Save new design...'''
        data = self._new_design('Save new design')
        return data is not None and self._write(data, path)

    # --- files -----------------------------------------------------------------------------------------
    def save_inputs(self, path=None):
        try:
            data = dict(self.read(), analysis=self.analysis())
        except ValueError as err:
            messagebox.showerror('Cannot save', str(err))
            return False
        return self._write(data, path)

    def load_inputs(self, path=None):
        return self.use_file(path, everything=True)

    def reset(self):
        '''the lift + cruise template and every input as at the start'''
        self.set_baseline(dict(Main.template('lift_cruise'), analysis=copy.deepcopy(DEFAULT_ANALYSIS)),
                          'Template: ' + Main.TEMPLATES['lift_cruise'], everything=True)

    def export(self, folder=None):
        '''the chart and the new design as CSV tables, in a new dated folder (Main.export_csv)'''
        results = {}
        try:
            chart = self._worked_chart()
            if chart.get('keys'):
                results['sizing'] = chart
        except (ValueError, RuntimeError):
            pass                                  # (the preview says why there is no chart)
        if self._fresh() and self._sized[2].get('before'):
            results['resize'] = self._sized[2]
        if not results:
            messagebox.showinfo('Export tables', 'There is nothing to export yet: type a requirement for the chart, or press Size the design.')
            return None
        folder = folder or filedialog.askdirectory(title='Folder for the tables (a new dated folder is made in it)')
        if not folder:
            return None
        try:
            path, files = Main.export_csv(results, folder)
        except OSError as err:
            messagebox.showerror('Export tables', 'Cannot write the files:\n%s' % err)
            return None
        self.set_status('Exported %d CSV files to %s%s' % (len(files), path, '' if 'resize' in results else
                                                           ' (the chart only: the design is not sized with these inputs)'), 'darkgreen')
        return path

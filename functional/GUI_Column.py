'''
The left column of a result tab in the new look (Docs/Results_Redesign_Plan.md, phases 1 and 2), as in the Fan Plotter
of the EDF course: which plots to draw, values to try ("what-if") without touching the design, and the summary as a
list. The column holds no results: ResultTab (GUI_Common.py) fills it and reacts to it. What to plot and the values
scroll (the mouse wheel over them, or the bar beside them) when they are taller than their room; the summary keeps
the rest of the column's height.

Column(parent, on_plot, on_all, on_values, on_restore, on_apply, on_recalc=None)
    on_plot(name, on)   a plot was ticked or unticked;  on_all()  "Show all"
    on_values()         a value was typed (half a second after the last key), or the reference tick changed
    on_restore()        "Restore values";  on_apply()  "Apply to design";  on_recalc()  "Recalculate" (phase 3)
    .set_plots(names, off)       the ticks of the plots of the view that is open
    .set_fields(fields, texts)   the what-if fields (a list of Field), and the texts in them; no fields: no section
    .texts()                     {key: text typed}
    .reference                   tk.BooleanVar: draw the design's own curves behind those of the values tried
    .live                        tk.BooleanVar: work the values out as they are typed ("Work out as I type")
    .set_mode(button, live)      a tab that is slow: the button Recalculate (and the tick live) shown or not, and
                                 whether the tick starts on
    .tell(text, colour)          the line under the fields (a value that cannot be used, what Apply did)
    .buttons(restore, apply)     whether Restore and Apply can be pressed
    .summary                     GUI_Summary.SummaryList
    .show_summary(on)
Field(key, label, unit, low, high, kind='design', blank='', many=False, section='', choices=None)
    kind 'design': a value of the design (Apply copies it there); 'setting': of the tab only (it is kept in the design
    file, Apply does not use it). blank: what an empty field means (text in grey under it), '' when it may not be empty.
    many: a list of numbers, apart by commas, semicolons or spaces (the decimal mark is then the point); read gives a
    tuple. section: a heading the field stands under (fields of one section follow each other). choices: {value:
    label} of a drop-down list instead of a number (low and high are not used); read gives the value. compare: a
    setting that changes the result itself (a CG, a mass, a model), not only what is drawn: while it differs, the design
    is drawn behind as for a value of the design (always true for kind 'design')
    .show(value)                 the text of a value in the field
'''
import re
import tkinter as tk
from tkinter import ttk

from GUI_Summary import SummaryList

DELAY = 450                                       # ms after the last key before the values are read
MOST = 12                                         # numbers in a list field, at most
SHARE = 0.62                                      # of the column's height, at most, for what to plot and the values


class Field:
    '''See the module notes.'''

    def __init__(self, key, label, unit, low, high, kind='design', blank='', many=False, section='', choices=None,
                 compare=False):
        self.key, self.label, self.unit, self.low, self.high, self.kind, self.blank = key, label, unit, low, high, kind, blank
        self.many, self.section, self.choices = many, section, dict(choices) if choices else None
        self.compare = compare or kind == 'design'

    def show(self, value):
        '''See the module notes.'''
        if self.choices is not None:
            return '' if value is None else self.choices.get(value, str(value))
        return show_number(value)

    def _number(self, text):
        try:
            x = float(text)
        except ValueError:
            raise ValueError('%s: "%s" is not a number' % (self.label, text)) from None
        if not self.low <= x <= self.high:
            raise ValueError('%s: must be between %g and %g' % (self.label, self.low, self.high))
        return x

    def read(self, text):
        '''the value of a text: a float (a tuple of them for a list), None for an empty field that may be empty;
        ValueError otherwise'''
        text = (text or '').strip()
        if not text:
            if self.blank:
                return None
            raise ValueError('%s: type a number' % self.label if self.choices is None else '%s: choose one' % self.label)
        if self.choices is not None:
            found = [v for v, label in self.choices.items() if label == text or v == text]
            if not found:
                raise ValueError('%s: "%s" is not one of the choices' % (self.label, text))
            return found[0]
        if not self.many:
            return self._number(text.replace(',', '.'))
        parts = [p for p in re.split(r'[,;\s]+', text) if p]
        if len(parts) > MOST:
            raise ValueError('%s: at most %d numbers' % (self.label, MOST))
        return tuple(self._number(p) for p in parts)

    def __repr__(self):
        return 'Field(%r)' % self.key


def show_number(x):
    '''a value as the fields show it (a list apart by commas)'''
    if x is None:
        return ''
    if isinstance(x, (tuple, list)):
        return ', '.join('%.6g' % v for v in x)
    return '%.6g' % x


class Column(ttk.Frame):
    '''See the module notes.'''

    def __init__(self, parent, on_plot, on_all, on_values, on_restore, on_apply, on_recalc=None):
        super().__init__(parent, padding=(2, 0, 6, 0))
        self.on_plot, self.on_all, self.on_values = on_plot, on_all, on_values
        self.columnconfigure(0, weight=1)
        self._job, self._quiet = None, False
        bold = ('Segoe UI', 10, 'bold')

        # what to plot and the values, in a part that scrolls
        self.view = tk.Canvas(self, highlightthickness=0, borderwidth=0, height=10)
        self.bar = ttk.Scrollbar(self, orient='vertical', command=self.view.yview)
        self.view.configure(yscrollcommand=self.bar.set)
        self.view.grid(row=0, column=0, sticky='nsew')
        self.body = body = ttk.Frame(self.view)
        body.columnconfigure(0, weight=1)
        self._window = self.view.create_window(0, 0, window=body, anchor='nw')
        body.bind('<Configure>', lambda e: self._fit())
        self.view.bind('<Configure>', lambda e: (self.view.itemconfigure(self._window, width=e.width), self._fit()))
        self.bind('<Configure>', lambda e: self._fit())
        self.bind_all('<MouseWheel>', self._scroll, add='+')     # (as the Design panel does: only over this part)
        self.view.configure(background=ttk.Style().lookup('TFrame', 'background') or 'SystemButtonFace')

        # what to plot
        self.plot_head = ttk.Label(body, text='What to plot', font=bold)
        self.plot_head.grid(row=0, column=0, sticky='w')
        self.plot_box = ttk.Frame(body)
        self.plot_box.grid(row=1, column=0, sticky='ew', pady=(2, 8))
        self._names, self._ticks = None, {}
        self.every = ttk.Button(self.plot_box, text='Show all', command=lambda: self.on_all())

        # values to try
        self.value_box = ttk.Frame(body)
        self.value_box.columnconfigure(1, weight=1)
        ttk.Label(self.value_box, text='Values to try', font=bold).grid(row=0, column=0, columnspan=3, sticky='w')
        self.fields_box = ttk.Frame(self.value_box)
        self.fields_box.grid(row=1, column=0, columnspan=3, sticky='ew', pady=(2, 0))
        self.fields_box.columnconfigure(0, weight=1)
        self.reference = tk.BooleanVar(value=True)
        ttk.Checkbutton(self.value_box, text='Show the design for comparison', variable=self.reference,
                        command=lambda: self.on_values()).grid(row=2, column=0, columnspan=3, sticky='w', pady=(4, 0))
        row = ttk.Frame(self.value_box)
        row.grid(row=3, column=0, columnspan=3, sticky='w', pady=(4, 0))
        self.restore_button = ttk.Button(row, text='Restore values', command=lambda: on_restore())
        self.restore_button.pack(side='left')
        self.apply_button = ttk.Button(row, text='Apply to design', command=lambda: on_apply())
        self.apply_button.pack(side='left', padx=(6, 0))
        # a slow tab: Recalculate, and whether the values are worked out as they are typed
        self.slow = ttk.Frame(self.value_box)
        self.recalc_button = ttk.Button(self.slow, text='Recalculate', command=lambda: on_recalc and on_recalc())
        self.recalc_button.pack(side='left')
        self.live = tk.BooleanVar(value=True)
        self.live_tick = ttk.Checkbutton(self.slow, text='Work out as I type', variable=self.live,
                                         command=lambda: self.live.get() and self.on_values())
        self.live_tick.pack(side='left', padx=(8, 0))
        self.note = ttk.Label(self.value_box, wraplength=220, justify='left')
        self.note.grid(row=5, column=0, columnspan=3, sticky='w', pady=(4, 0))
        self.value_box.bind('<Configure>', lambda e: self._wrap(e.width))
        self._fields, self._vars, self._wrapped = [], {}, []

        # summary
        self.summary_head = ttk.Label(self, text='Summary', font=bold)
        self.summary = SummaryList(self)
        self._summary_on = True
        self.show_summary(True)

    # --- the part that scrolls -------------------------------------------------------------
    def _fit(self):
        '''the height of the part that scrolls, and its bar: all it holds, or at most SHARE of the column (the
        whole column without the summary)'''
        self.view.configure(scrollregion=(0, 0, self.body.winfo_reqwidth(), self.body.winfo_reqheight()))
        need, room = self.body.winfo_reqheight(), self.winfo_height()
        if room <= 1:
            return
        most = room - 4 if not self._summary_on else max(120, int(SHARE * room))
        height = min(need, most)
        if int(float(self.view.cget('height'))) != height:
            self.view.configure(height=height)
        if need > height + 1:
            self.bar.grid(row=0, column=1, sticky='ns')
        else:
            self.bar.grid_remove()
            self.view.yview_moveto(0.0)

    def _scroll(self, event):
        '''the mouse wheel anywhere: scrolls when the pointer is over the part that scrolls, and it is too tall'''
        try:
            widget = self.winfo_containing(event.x_root, event.y_root)
        except (KeyError, tk.TclError):           # (over a menu or a window that is going)
            return
        mine = str(self.view)
        if widget is None or not (str(widget) == mine or str(widget).startswith(mine + '.')):
            return
        if self.body.winfo_reqheight() > self.view.winfo_height() + 1:
            self.view.yview_scroll(int(-event.delta / 120) or (-1 if event.delta > 0 else 1), 'units')

    def _wrap(self, width):
        '''the texts wrapped to the width of the column: a field's label to what its entry and unit leave'''
        self.note.configure(wraplength=max(120, width - 8))
        for label, entry, unit in self._wrapped:
            room = width - 4 if entry is None else width - entry.winfo_reqwidth() - unit.winfo_reqwidth() - 14
            label.configure(wraplength=max(60, room))

    # --- plots ---------------------------------------------------------------------------
    def set_plots(self, names, off):
        names = list(names)
        if names != self._names:
            for widget in self.plot_box.winfo_children():
                if widget is not self.every:
                    widget.destroy()
            self._ticks = {}
            for row, name in enumerate(names):
                var = self._ticks[name] = tk.BooleanVar()
                ttk.Checkbutton(self.plot_box, text=name, variable=var,
                                command=lambda n=name: self.on_plot(n, self._ticks[n].get())).grid(row=row, column=0, sticky='w')
            self.every.grid(row=len(names), column=0, sticky='w', pady=(4, 0))
            if len(names) < 2:
                self.every.grid_remove()
            self._names = names
        for name, var in self._ticks.items():
            var.set(name not in off)
        self.every.state(['!disabled'] if any(n in off for n in names) else ['disabled'])
        for widget in (self.plot_head, self.plot_box):
            if len(names) >= 2:
                widget.grid()
            else:
                widget.grid_remove()

    # --- values to try -------------------------------------------------------------------
    def set_fields(self, fields, texts):
        '''See the module notes. The texts are put in without calling on_values.'''
        if [(f.key, f.label, f.section) for f in fields] != [(f.key, f.label, f.section) for f in self._fields]:
            for widget in self.fields_box.winfo_children():
                widget.destroy()
            self._vars, self._wrapped = {}, []
            row, section = 0, None
            for f in fields:
                if f.section and f.section != section:
                    ttk.Label(self.fields_box, text=f.section, font=('Segoe UI', 9, 'bold'),
                              foreground='#555555').grid(row=row, column=0, columnspan=3, sticky='w', pady=(6 if row else 0, 0))
                    row += 1
                section = f.section
                label = ttk.Label(self.fields_box, text=f.label, justify='left')
                label.grid(row=row, column=0, sticky='w', pady=(3, 0))
                var = self._vars[f.key] = tk.StringVar()
                if f.choices is not None:         # (a drop-down list: blank first when it may be empty)
                    entry = ttk.Combobox(self.fields_box, textvariable=var, state='readonly', width=14,
                                         values=([''] if f.blank else []) + list(f.choices.values()))
                else:
                    entry = ttk.Entry(self.fields_box, textvariable=var, width=12 if f.many else 9)
                entry.grid(row=row, column=1, sticky='e', padx=(4, 0), pady=(3, 0))
                unit = ttk.Label(self.fields_box, text=f.unit, foreground='gray')
                unit.grid(row=row, column=2, sticky='w', padx=(3, 0), pady=(3, 0))
                self._wrapped.append((label, entry, unit))
                row += 1
                if f.blank:
                    hint = ttk.Label(self.fields_box, text='blank: %s' % f.blank, foreground='gray', font=('Segoe UI', 8),
                                     justify='left')
                    hint.grid(row=row, column=0, columnspan=3, sticky='w')
                    self._wrapped.append((hint, None, None))
                    row += 1
                var.trace_add('write', lambda *_: self._typed())
            self._fields = list(fields)
            self._wrap(self.value_box.winfo_width())
        self._quiet = True
        try:
            for key, var in self._vars.items():
                var.set(texts.get(key, ''))
        finally:
            self._quiet = False
        if fields:
            self.value_box.grid(row=2, column=0, sticky='ew', pady=(0, 8))
        else:
            self.value_box.grid_remove()

    def texts(self):
        return {key: var.get() for key, var in self._vars.items()}

    def _typed(self):
        if self._quiet:
            return
        if self._job is not None:
            self.after_cancel(self._job)
        self._job = self.after(DELAY, self._read)

    def _read(self):
        self._job = None
        self.on_values()

    def set_mode(self, button, live=True):
        '''See the module notes.'''
        if button:
            self.slow.grid(row=4, column=0, columnspan=3, sticky='w', pady=(4, 0))
        else:
            self.slow.grid_remove()
        self.live.set(bool(live) or not button)

    def tell(self, text, colour=''):
        self.note.configure(text=text, foreground=colour)

    def buttons(self, restore, apply):
        self.restore_button.state(['!disabled'] if restore else ['disabled'])
        self.apply_button.state(['!disabled'] if apply else ['disabled'])

    # --- summary -------------------------------------------------------------------------
    def show_summary(self, on):
        self._summary_on = on
        if on:
            self.rowconfigure(0, weight=0)
            self.rowconfigure(2, weight=1)
            self.summary_head.grid(row=1, column=0, columnspan=2, sticky='w', pady=(4, 0))
            self.summary.grid(row=2, column=0, columnspan=2, sticky='nsew')
        else:
            self.rowconfigure(0, weight=1)
            self.rowconfigure(2, weight=0)
            self.summary_head.grid_remove()
            self.summary.grid_remove()
        self._fit()

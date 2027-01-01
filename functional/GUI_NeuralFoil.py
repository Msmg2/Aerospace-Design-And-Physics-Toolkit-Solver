'''
The dialog "Generate with NeuralFoil" of the Airfoils tab (GUI_Design.AirfoilsPanel): polars
from the outline of a section. The calculation is AirfoilLibrary.FromNeuralFoil.

NeuralFoilDialog(parent, name, reynolds, recipe=None, fixed_name=False)
    name       name offered for the airfoil
    reynolds   {component: (lowest, highest)} from Main.airfoil_reynolds, for the suggestion;
               or a list of Reynolds numbers, to start from those
    recipe     the neuralfoil entry of an airfoil that is made again: the dialog starts from it
    fixed_name the name cannot be changed (the airfoil keeps it)
    .result    None (cancelled) or dict(name, definition, notes)
    .generate()  the same dict from what is typed in; ValueError when it cannot be used
read_reynolds, show_reynolds   a list of Reynolds numbers from text ("50k, 2e5, 1M") and back
ShapeView                      the outline, with its thickness and camber
'''
import os
import re
import tkinter as tk
from tkinter import ttk, messagebox, filedialog

import Aerodynamics as AE
import AirfoilLibrary as AFL
import GUI_Help as HELP
from GUI_Design import FieldGroup, list_table, fill, picked

SHAPE_FILES = [('Airfoil coordinates', '*.dat *.txt *.cor'), ('All files', '*.*')]

POLAR_FIELDS = [
    ('Re',       'Reynolds numbers',              str),
    ('first',    'First angle [deg]',             float),
    ('last',     'Last angle [deg]',              float),
    ('step',     'Angle step [deg]',              float),
    ('conf_min', 'Lowest confidence',             float),
]
LAYER_FIELDS = [
    ('n_crit',    'Ncrit',                        float),
    ('xtr_upper', 'Trip, upper surface at x/c',   float),
    ('xtr_lower', 'Trip, lower surface at x/c',   float),
]
SOURCES = (('naca', 'NACA code'), ('file', 'Coordinate file'), ('library', 'Shape database'))


def read_reynolds(text):
    '''Reynolds numbers from text, separated by commas, semicolons or blanks: "50000, 2e5, 500k, 1.5M".'''
    out = []
    for cell in re.split(r'[,;\s]+', text.strip()):
        if not cell:
            continue
        m = re.fullmatch(r'(\d+\.?\d*(?:[eE][+-]?\d+)?|\.\d+)([kKmM]?)', cell)
        if not m or not float(m.group(1)) > 0.0:
            raise ValueError('Reynolds numbers: cannot read "%s" (write 200000, 2e5 or 200k)' % cell)
        out.append(float(m.group(1)) * {'': 1.0, 'k': 1e3, 'm': 1e6}[m.group(2).lower()])
    if not out:
        raise ValueError('Reynolds numbers: at least one is needed')
    return sorted(set(out))


def show_reynolds(values):
    '''The text read_reynolds turns back into the same numbers: "50k, 200k, 1.5M".'''
    out = []
    for v in values:
        unit, sign = (1e6, 'M') if v >= 1e6 else (1e3, 'k') if v >= 1e3 else (1.0, '')
        short = '%.4g' % (v / unit)
        out.append(short + sign if float(short) * unit == v else repr(float(v)))
    return ', '.join(out)


class ShapeView(tk.Canvas):
    '''The outline of a section, drawn to fit; show(xy) or show(None, text).'''

    def __init__(self, parent):
        super().__init__(parent, width=440, height=130, background='white', highlightthickness=1,
                         highlightbackground='#c8c8c8')
        self.xy, self.text = None, ''
        self.bind('<Configure>', lambda e: self._draw())

    def show(self, xy, text=''):
        self.xy, self.text = xy, text
        self._draw()

    def _draw(self):
        self.delete('all')
        w, h = max(self.winfo_width(), 50), max(self.winfo_height(), 50)
        if self.xy is not None:
            p = AE.NormaliseShape(self.xy)['xy']
            low, high = p[:, 1].min(), p[:, 1].max()
            size = min(w - 24.0, (h - 40.0) / max(high - low, 0.01))
            x = 0.5 * (w - size) + size * p[:, 0]
            y = 0.5 * (h - 20.0) - size * (p[:, 1] - 0.5 * (low + high))
            self.create_polygon(*[float(v) for xy in zip(x, y) for v in xy], fill='#dce8f5', outline='#1f5fa8', width=2)
        self.create_text(w / 2, h - 12, text=self.text, fill='#404040' if self.xy is not None else 'crimson',
                         width=w - 12)


class NeuralFoilDialog(tk.Toplevel):
    '''See the module notes.'''

    LIST = (('name', 'Name', 15, 'w'), ('tc', 't/c [%]', 7, 'e'), ('camber', 'Camber [%]', 12, 'e'),
            ('title', 'Title in the file', 30, 'w'))

    def __init__(self, parent, name, reynolds, recipe=None, fixed_name=False):
        super().__init__(parent)
        self.title('Generate polars with NeuralFoil')
        self.transient(parent.winfo_toplevel())
        self.result, self._file, self._named = None, None, name
        recipe = recipe or {}
        start = {**AFL.NEURAL, **recipe}
        shape = recipe.get('shape') or dict(kind='naca', code='2412')
        self.columnconfigure(0, weight=1)
        self.rowconfigure(0, weight=1)
        body = ttk.Frame(self, padding=12)
        body.grid(row=0, column=0, sticky='nsew')
        body.columnconfigure(0, weight=1)
        body.rowconfigure(0, weight=1)

        # the shape: three sources, and the outline of the one chosen
        box = ttk.LabelFrame(body, text='Shape of the section', padding=8)
        box.grid(row=0, column=0, rowspan=2, sticky='nsew', padx=(0, 10))
        box.columnconfigure(1, weight=1)
        box.rowconfigure(3, weight=1)
        self.source = tk.StringVar(value=shape['kind'])
        for row, (kind, label) in enumerate(SOURCES):
            ttk.Radiobutton(box, text=label, variable=self.source, value=kind,
                            command=self._shape_changed).grid(row=row, column=0, sticky='w', pady=2)
            FieldGroup._info(HELP.info(box, label), row, 2)
        self.code = tk.StringVar(value=shape.get('code', '2412'))
        entry = ttk.Entry(box, textvariable=self.code, width=12)
        entry.grid(row=0, column=1, sticky='w', padx=(8, 0), pady=2)
        self.code.trace_add('write', lambda *_: self._use('naca'))
        line = ttk.Frame(box)
        line.grid(row=1, column=1, sticky='ew', padx=(8, 0), pady=2)
        ttk.Button(line, text='Choose...', command=self._choose_file).pack(side='left')
        self.file_name = tk.StringVar(value='none chosen')
        ttk.Label(line, textvariable=self.file_name, foreground='gray').pack(side='left', padx=6)
        self.search = tk.StringVar()
        find = ttk.Entry(box, textvariable=self.search)
        find.grid(row=2, column=1, sticky='ew', padx=(8, 0), pady=2)
        frame, self.tree = list_table(box, self.LIST, height=8)
        frame.grid(row=3, column=0, columnspan=3, sticky='nsew', pady=(4, 6))
        self.tree.bind('<<TreeviewSelect>>', lambda e: self._picked())
        self.view = ShapeView(box)
        self.view.grid(row=4, column=0, columnspan=3, sticky='ew')

        # the polars
        if isinstance(reynolds, dict):
            text, hint = self._suggest(reynolds)
        else:
            text, hint = show_reynolds(reynolds), ''
        self.polars = FieldGroup(body, 'Polars', POLAR_FIELDS, dict(
            Re=text, first=start['alpha'][0], last=start['alpha'][1], step=start['alpha'][2],
            conf_min=start['conf_min']), width=30)
        self.polars.grid(row=0, column=1, sticky='new')
        if hint:
            ttk.Label(self.polars, text=hint, foreground='gray', justify='left', wraplength=360).grid(
                row=self.polars.next_row, column=0, columnspan=3, sticky='w', pady=(6, 0))
        self.layer = FieldGroup(body, 'Boundary layer', LAYER_FIELDS, start, width=10)
        self.layer.grid(row=1, column=1, sticky='new', pady=(10, 0))

        last = ttk.Frame(body)
        last.grid(row=2, column=0, columnspan=2, sticky='ew', pady=(12, 0))
        ttk.Label(last, text='Name in this design').pack(side='left')
        self.name = tk.StringVar(value=name)
        ttk.Entry(last, textvariable=self.name, width=28,
                  state='disabled' if fixed_name else 'normal').pack(side='left', padx=(8, 0))
        self.fixed_name = fixed_name
        ttk.Button(last, text='Cancel', command=self.destroy).pack(side='right')
        ttk.Button(last, text='Generate', command=self._ok).pack(side='right', padx=(0, 6))
        self.bind('<Return>', lambda e: self._ok())
        self.bind('<Escape>', lambda e: self.destroy())

        self._fill_list()
        if shape['kind'] == 'file':
            self._file = dict(shape)
            self.file_name.set(shape.get('name', ''))
        elif shape['kind'] == 'library':
            self.search.set(shape['name'])
            self._fill_list()
            if self.tree.exists(shape['name']):
                self.tree.selection_set(shape['name'])
        self.source.set(shape['kind'])
        self.search.trace_add('write', lambda *_: self._searched())
        self._shape_changed()
        entry.focus_set()
        self.update_idletasks()
        top = parent.winfo_toplevel()
        self.geometry('+%d+%d' % (top.winfo_rootx() + 90, top.winfo_rooty() + 60))
        self.minsize(self.winfo_reqwidth(), self.winfo_reqheight())
        self.grab_set()

    @staticmethod
    def _suggest(ranges):
        '''(Reynolds numbers as text, where they come from) for {component: (lowest, highest)}'''
        if not ranges:
            return '50k, 100k, 200k, 500k, 1M', 'No surface or rotor to take the Reynolds numbers from.'
        low, high = min(v[0] for v in ranges.values()), max(v[1] for v in ranges.values())
        return (show_reynolds(AE.SuggestReynolds(low, high)), 'Suggested for the components of this design at the flight '
                'condition and rpm typed in:\n' + '\n'.join('%s: %.2g to %.2g' % ((n,) + v) for n, v in ranges.items()))

    # --- the shape -----------------------------------------------------------
    def _fill_list(self):
        '''The shapes whose name or title holds every word of the search.'''
        words = self.search.get().lower().split()
        fill(self.tree, [(n, (n, '%.1f' % (100.0 * d['tc']), '%.1f' % (100.0 * d['camber']), d['title']))
                         for n, d in AE.ShapeNames().items()
                         if all(w in n.lower() or w in d['title'].lower() for w in words)], picked(self.tree))

    def _searched(self):
        self._fill_list()
        rows = self.tree.get_children()
        if rows and not picked(self.tree):
            self.tree.selection_set(rows[0])
        self._use('library')

    def _picked(self):
        if picked(self.tree) and self.focus_get() is self.tree:
            self._use('library')
        elif self.source.get() == 'library':
            self._shape_changed()

    def _use(self, kind):
        self.source.set(kind)
        self._shape_changed()

    def _choose_file(self):
        path = filedialog.askopenfilename(title='Coordinates of an airfoil', filetypes=SHAPE_FILES, parent=self)
        if path:
            try:
                self.load_file(path)
            except (OSError, ValueError) as err:
                messagebox.showerror('Coordinate file', str(err), parent=self)

    def load_file(self, path):
        name, xy = AE.ReadShape(path)
        self._file = dict(kind='file', name=name, points=xy.tolist())
        self.file_name.set(os.path.basename(path))
        self._use('file')

    def shape(self):
        '''The shape chosen, as AirfoilLibrary keeps it; ValueError when there is none.'''
        kind = self.source.get()
        if kind == 'naca':
            code = re.sub(r'^\s*naca[\s_-]*', '', self.code.get(), flags=re.IGNORECASE).strip()
            AE.NacaShape(code)                    # raises when it is not a code
            return dict(kind='naca', code=code)
        if kind == 'file':
            if self._file is None:
                raise ValueError('Choose a coordinate file first')
            return dict(self._file)
        name = picked(self.tree)
        if not name:
            raise ValueError('Select a shape in the list first')
        return dict(kind='library', name=name)

    def _shape_changed(self):
        '''Draw the outline, and offer its name while none was typed.'''
        try:
            shape = self.shape()
            xy = AFL.shape_points(shape)
            p = AE.ShapeProperties(xy)
        except (ValueError, KeyError) as err:
            self.view.show(None, str(err))
            return
        self.view.show(xy, '%s:  t/c %.1f %% at %.0f %% chord,  camber %.1f %% at %.0f %%' % (
            AFL.shape_name(shape), 100.0 * p['tc'], 100.0 * p['x_tc'], 100.0 * p['camber'], 100.0 * p['x_camber']))
        if not self.fixed_name and self.name.get() == self._named:
            self._named = AFL.shape_name(shape)
            self.name.set(self._named)

    # --- the polars ----------------------------------------------------------
    def generate(self):
        shape, p, layer = self.shape(), self.polars.values(), self.layer.values()
        name = self.name.get().strip()
        if not name:
            raise ValueError('The airfoil needs a name')
        definition, notes = AFL.FromNeuralFoil(shape, read_reynolds(p['Re']), alpha=(p['first'], p['last'], p['step']),
                                               conf_min=p['conf_min'], **layer)
        return dict(name=name, definition=definition, notes=notes)

    def _ok(self):
        try:
            self.result = self.generate()
        except (ValueError, KeyError, OSError) as err:
            messagebox.showerror('NeuralFoil', str(err), parent=self)
            return
        self.destroy()

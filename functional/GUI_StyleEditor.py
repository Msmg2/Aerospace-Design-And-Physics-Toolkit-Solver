'''
Where the user chooses the colour, line style and width of curves, and the strength of the shades of a family of
curves (Docs/Results_Redesign_Plan.md, phase 1; the new look). The choices belong to the view (GUI_View.py: styles and
shades) and are kept with its presets. A change takes effect at once.

CurveEditor(parent, name, style, on_change)
    one curve: opened by a double click or a right click on a curve or on its name. style: dict(color, ls, lw) as it
    is drawn now; on_change(style) with the user's choice, on_change(None) for "Default" (the tab's own again)
StyleDialog(parent, title, curves, families, on_style, on_shade, on_default)
    every curve of the open view of a tab (View menu -> Colours and line styles...).
    curves: [(key, plot, name, style)]; families: [(key, plot, name, strength)];
    on_style(key, style or None), on_shade(key, strength or None), on_default(): every choice of this view goes
'''
import tkinter as tk
from tkinter import colorchooser, ttk

from matplotlib.colors import to_hex

from GUI_View import LINE_STYLES, WIDTHS

NAMES = {name: ls for ls, name in LINE_STYLES.items()}


def _hex(colour):
    try:
        return to_hex(colour)
    except (ValueError, TypeError):
        return '#000000'


def _ls(style):
    '''the line style as LINE_STYLES knows it (an unknown one counts as solid)'''
    ls = style.get('ls', '-')
    return ls if ls in LINE_STYLES else '-'


class _StyleRow:
    '''the colour, line style and width of one curve, as widgets in a grid row; changed(style) on every change'''

    def __init__(self, parent, row, column, style, changed):
        self.style, self.changed = dict(color=_hex(style.get('color')), ls=_ls(style), lw=float(style.get('lw', 1.5))), changed
        self.swatch = tk.Label(parent, width=3, background=self.style['color'], relief='solid', borderwidth=1, cursor='hand2')
        self.swatch.grid(row=row, column=column, padx=(0, 4), pady=1)
        self.swatch.bind('<Button-1>', lambda e: self._colour(parent))
        self.ls = tk.StringVar(value=LINE_STYLES[self.style['ls']])
        box = ttk.Combobox(parent, textvariable=self.ls, values=list(NAMES), state='readonly', width=9)
        box.grid(row=row, column=column + 1, padx=(0, 4), pady=1)
        box.bind('<<ComboboxSelected>>', lambda e: self._set(ls=NAMES[self.ls.get()]))
        self.lw = tk.StringVar(value='%g' % self.style['lw'])
        spin = ttk.Spinbox(parent, from_=WIDTHS[0], to=WIDTHS[1], increment=0.25, textvariable=self.lw, width=5,
                           command=self._width)
        spin.grid(row=row, column=column + 2, pady=1)
        spin.bind('<Return>', lambda e: self._width())
        spin.bind('<FocusOut>', lambda e: self._width())

    def _colour(self, parent):
        chosen = colorchooser.askcolor(self.style['color'], parent=parent, title='Colour of the curve')[1]
        if chosen:
            self.swatch.configure(background=chosen)
            self._set(color=chosen.lower())

    def _width(self):
        try:
            w = float(self.lw.get())
        except ValueError:
            return
        if WIDTHS[0] <= w <= WIDTHS[1] and w != self.style['lw']:
            self._set(lw=round(w, 2))

    def _set(self, **change):
        self.style.update(change)
        self.changed(dict(self.style))


class CurveEditor(tk.Toplevel):
    '''See the module notes.'''

    def __init__(self, parent, name, style, on_change):
        super().__init__(parent)
        self.title('Curve')
        self.transient(parent.winfo_toplevel())
        self.resizable(False, False)
        box = ttk.Frame(self, padding=10)
        box.pack(fill='both', expand=True)
        ttk.Label(box, text=name, font=('Segoe UI', 10, 'bold')).grid(row=0, column=0, columnspan=3, sticky='w', pady=(0, 6))
        for col, text in enumerate(('Colour', 'Line', 'Width')):
            ttk.Label(box, text=text, foreground='gray').grid(row=1, column=col, sticky='w')
        _StyleRow(box, 2, 0, style, on_change)
        row = ttk.Frame(box)
        row.grid(row=3, column=0, columnspan=3, sticky='ew', pady=(10, 0))
        ttk.Button(row, text='Default', command=lambda: (on_change(None), self.destroy())).pack(side='left')
        ttk.Button(row, text='Close', command=self.destroy).pack(side='right')
        ttk.Label(box, text='The choice is kept with the view (save it as a preset to keep it for good).',
                  foreground='gray').grid(row=4, column=0, columnspan=3, sticky='w', pady=(8, 0))
        self.bind('<Escape>', lambda e: self.destroy())
        x, y = parent.winfo_pointerxy()
        self.geometry('+%d+%d' % (x + 12, y + 12))


class StyleDialog(tk.Toplevel):
    '''See the module notes.'''

    def __init__(self, parent, title, curves, families, on_style, on_shade, on_default):
        super().__init__(parent)
        self.title('Colours and line styles')
        self.transient(parent.winfo_toplevel())
        outer = ttk.Frame(self, padding=10)
        outer.pack(fill='both', expand=True)
        ttk.Label(outer, text=title, font=('Segoe UI', 10, 'bold')).pack(anchor='w')
        if not curves and not families:
            ttk.Label(outer, text='The plots of this view have no curves to choose for.').pack(anchor='w', pady=8)
        holder = tk.Canvas(outer, highlightthickness=0, height=min(32 * (len(curves) + 2 * len(families) + 2), 460))
        bar = ttk.Scrollbar(outer, orient='vertical', command=holder.yview)
        grid = ttk.Frame(holder)
        grid.bind('<Configure>', lambda e: holder.configure(scrollregion=holder.bbox('all'), width=e.width))
        holder.create_window((0, 0), window=grid, anchor='nw')
        holder.configure(yscrollcommand=bar.set)
        holder.pack(side='left', fill='both', expand=True, pady=(6, 0))
        bar.pack(side='left', fill='y', pady=(6, 0))
        row = 0
        if curves:
            for col, text in enumerate(('Plot', 'Curve', 'Colour', 'Line', 'Width', '')):
                ttk.Label(grid, text=text, foreground='gray').grid(row=row, column=col, sticky='w', padx=(0, 8))
            row += 1
            for key, plot, name, style in curves:
                ttk.Label(grid, text=plot).grid(row=row, column=0, sticky='w', padx=(0, 8))
                ttk.Label(grid, text=name).grid(row=row, column=1, sticky='w', padx=(0, 8))
                _StyleRow(grid, row, 2, style, lambda s, k=key: on_style(k, s))
                ttk.Button(grid, text='Default', width=8, command=lambda k=key: on_style(k, None)).grid(row=row, column=5, padx=(6, 0))
                row += 1
        if families:
            ttk.Label(grid, text='Families of curves: how light the lightest shade is', foreground='gray').grid(
                row=row, column=0, columnspan=6, sticky='w', pady=(10, 2))
            row += 1
            for key, plot, name, strength in families:
                ttk.Label(grid, text=plot).grid(row=row, column=0, sticky='w', padx=(0, 8))
                ttk.Label(grid, text=name).grid(row=row, column=1, sticky='w', padx=(0, 8))
                scale = ttk.Scale(grid, from_=0.0, to=1.0, value=strength)
                scale.grid(row=row, column=2, columnspan=3, sticky='ew')
                scale.bind('<ButtonRelease-1>', lambda e, k=key, s=scale: on_shade(k, round(float(s.get()), 3)))
                ttk.Button(grid, text='Default', width=8, command=lambda k=key: on_shade(k, None)).grid(row=row, column=5, padx=(6, 0))
                row += 1
        buttons = ttk.Frame(self, padding=(10, 0, 10, 10))
        buttons.pack(fill='x')
        ttk.Button(buttons, text='Default for every curve here', command=lambda: (on_default(), self.destroy())).pack(side='left')
        ttk.Button(buttons, text='Close', command=self.destroy).pack(side='right')
        self.bind('<Escape>', lambda e: self.destroy())
        self.geometry('+%d+%d' % (parent.winfo_rootx() + 80, parent.winfo_rooty() + 80))

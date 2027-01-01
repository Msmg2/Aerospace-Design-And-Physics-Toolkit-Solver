'''
The cursor of a result tab in the new look (Docs/Results_Redesign_Plan.md, phase 1), as in the Fan Plotter of the EDF
course: the plots that share an x axis (the same quantity along x: flight speed, time, CG, ...) get a vertical line and
a dot on every curve at the same x, moved with a slider or by clicking and dragging in one of them; a table under the
plots gives the value of every curve there. Only the line and the dots are drawn again when the cursor moves, on a
picture of the plots kept from the last full drawing (blitting).

group(axes, label=None)          the plots that share an x axis, among (axes, name) pairs: those with the x label most
                                 plots with curves have (or the label given, when a plot has it), and the plots joined
                                 to them (a second y axis, shared x); [] when none has a curve to follow. Plots drawn
                                 to scale (equal axes: the drawings of the aircraft) are left out
labels(axes)                     the x labels the cursor can follow, the one of most plots first (phase 3: a drop-down
                                 over the slider chooses among them when there are several)
followable(ax)                   its curves the cursor can follow: lines in data coordinates with a line style, two
                                 finite points or more, x only rising or only falling
value_at(line, x)                the y of a curve at x (NaN outside it)
unit(label)                      the unit of an axis label, from its [brackets] ('' when it has none)
curve_label(ax, line)            the name of a curve in the table: its label, or else the quantity of its y axis
CursorBar(parent, canvas, fig, toolbar)
    .attach(axes)                after every full drawing of the figure: (axes, name) of the plots shown
    .detach()                    no cursor (the markers are taken away)
    .move(x)                     put the cursor at x
    .rows                        None, or a function (x label, x) -> (columns, rows) of a table the tab makes itself
                                 (phase 2): columns [(title, width)], rows [tuple of texts]; None for the plain table
    .follow(artists, update)     markers in a plot off the shared axis, drawn with the cursor: update(x) sets them
                                 (the fan line's point at the cursor's speed, phase 2); set after every full drawing
'''
import re
import tkinter as tk
from tkinter import ttk

import numpy as np

from GUI_Style import curve_name

COLOUR = '#f47230'                                # the cursor, as in the Fan Plotter


def followable(ax):
    '''See the module notes.'''
    out = []
    for line in ax.get_lines():
        if getattr(line, 'is_cursor', False) or not line.get_visible() or line.get_transform() is not ax.transData:
            continue
        if line.get_linestyle() in ('None', '', ' '):
            continue
        x = np.asarray(line.get_xdata(), dtype=float)
        y = np.asarray(line.get_ydata(), dtype=float)
        if x.ndim != 1 or x.shape != y.shape:
            continue
        ok = np.isfinite(x) & np.isfinite(y)
        if ok.sum() < 2:
            continue
        steps = np.diff(x[ok])
        if np.all(steps >= 0) or np.all(steps <= 0):
            out.append(line)
    return out


def value_at(line, x):
    '''See the module notes.'''
    xs = np.asarray(line.get_xdata(), dtype=float)
    ys = np.asarray(line.get_ydata(), dtype=float)
    ok = np.isfinite(xs) & np.isfinite(ys)
    xs, ys = xs[ok], ys[ok]
    if len(xs) < 2:
        return float('nan')
    if xs[0] > xs[-1]:
        xs, ys = xs[::-1], ys[::-1]
    if not xs[0] <= x <= xs[-1]:
        return float('nan')
    return float(np.interp(x, xs, ys))


def unit(label):
    '''See the module notes.'''
    found = re.search(r'\[([^\[\]]+)\]\s*$', label or '')
    return found.group(1) if found else ''


def curve_label(ax, line):
    '''See the module notes.'''
    label = line.get_label() or ''
    if label and not label.startswith('_'):
        return label
    quantity = re.sub(r'\s*\[[^\[\]]*\]\s*$', '', ax.get_ylabel() or '').strip()
    return quantity or curve_name(line)


def _shown(axes):
    return [(ax, name) for ax, name in axes if ax.get_visible() and getattr(ax, 'name', '') == 'rectilinear'
            and ax.get_aspect() == 'auto']


def labels(axes):
    '''See the module notes. axes: [(axes, name)], in the order of the plots.'''
    shown = _shown(axes)
    counts, order = {}, [ax.get_xlabel().strip() for ax, _ in shown]
    for ax, _ in shown:
        label = ax.get_xlabel().strip()
        if label and followable(ax):
            counts[label] = counts.get(label, 0) + 1
    return sorted(counts, key=lambda k: (-counts[k], order.index(k)))


def group(axes, label=None):
    '''See the module notes. axes: [(axes, name)], in the order of the plots.'''
    shown, found = _shown(axes), labels(axes)
    if not found:
        return []
    best = label if label in found else found[0]
    members = [ax for ax, _ in shown if ax.get_xlabel().strip() == best]
    out = []
    for ax, name in shown:
        if ax in members or any(ax.get_shared_x_axes().joined(ax, m) for m in members):
            if followable(ax):
                out.append((ax, name))
    return out


class CursorBar(ttk.Frame):
    '''See the module notes.'''

    def __init__(self, parent, canvas, fig, toolbar=None):
        super().__init__(parent, padding=(0, 4, 0, 0))
        self.canvas, self.fig, self.toolbar = canvas, fig, toolbar
        self.columnconfigure(2, weight=1)
        self.axis = tk.StringVar()                # (the x quantity followed, when there are several)
        self.axis_box = ttk.Combobox(self, textvariable=self.axis, state='readonly', width=22)
        self.axis_box.bind('<<ComboboxSelected>>', lambda e: self._choose())
        self.title = ttk.Label(self, text='', font=('Segoe UI', 10, 'bold'), anchor='w')
        self.title.grid(row=0, column=1, sticky='w')
        self.slider = ttk.Scale(self, from_=0.0, to=1.0, command=self._slid)
        self.slider.grid(row=0, column=2, sticky='ew', padx=(6, 6))
        self.table = ttk.Treeview(self, columns=('plot', 'curve', 'value'), show='headings', height=4, selectmode='none')
        self._columns = None
        self._plain()
        self.bar = ttk.Scrollbar(self, orient='vertical', command=self.table.yview)
        self.table.configure(yscrollcommand=self.bar.set)
        self.table.grid(row=1, column=0, columnspan=3, sticky='ew', pady=(4, 0))
        self.bar.grid(row=1, column=3, sticky='ns', pady=(4, 0))
        self.note = ttk.Label(self, text='', foreground='gray')
        self.members, self.curves, self.markers = [], [], []
        self.rows, self.extras = None, []
        self.chosen, self._axes = None, []        # (the x label the user chose; the plots of the last attach)
        self.x, self.range, self.label = None, (0.0, 1.0), ''
        self._background, self._dragging, self._setting = None, False, False
        for event, call in (('draw_event', self._drawn), ('button_press_event', self._press),
                            ('motion_notify_event', self._motion), ('button_release_event', self._release)):
            canvas.mpl_connect(event, call)

    # --- the table ------------------------------------------------------------------------------
    def _set_columns(self, columns):
        '''columns: [(title, width)]; the first stretches, the others are numbers (to the right)'''
        if columns == self._columns:
            return
        keys = ['c%d' % i for i in range(len(columns))]
        self.table.configure(columns=keys)
        for i, (key, (title, width)) in enumerate(zip(keys, columns)):
            self.table.heading(key, text=title, anchor='w' if i == 0 else 'e')
            self.table.column(key, width=width, stretch=i == 0 or i == len(keys) - 1, anchor='w' if i == 0 else 'e')
        self._columns = columns

    def _plain(self):
        self._set_columns([('Plot', 200), ('Curve', 260), ('Value', 140)])
        self.table.column('c0', stretch=False)
        self.table.column('c1', stretch=True, anchor='w')
        self.table.heading('c1', anchor='w')
        self.table.column('c2', stretch=False)

    def follow(self, artists, update):
        '''See the module notes.'''
        for a in artists:
            a.set_animated(True)
            a.is_cursor = True
            a.set_label('_cursor')
        self.extras.append((list(artists), update))

    # --- the plots it follows ------------------------------------------------------------------
    def attach(self, axes):
        '''See the module notes. Call it after the tab has drawn its plots, before the canvas draws them.'''
        self.detach()
        self._axes = list(axes)
        found = labels(axes)
        self.members = group(axes, self.chosen)
        if not self.members:
            self.note.configure(text='No plot here has curves along a shared x axis for the cursor.')
            self.note.grid(row=0, column=0, columnspan=4, sticky='w')
            for widget in (self.axis_box, self.title, self.slider, self.table, self.bar):
                widget.grid_remove()
            return
        self.note.grid_remove()
        for widget in (self.title, self.slider, self.table, self.bar):
            widget.grid()
        if len(found) > 1:                        # (several quantities along x: which one the cursor follows)
            self.axis_box['values'] = found
            self.axis.set(self.chosen if self.chosen in found else found[0])
            self.axis_box.grid(row=0, column=0, sticky='w', padx=(0, 6))
        else:
            self.axis_box.grid_remove()
        self.curves = [(ax, name, line) for ax, name in self.members for line in followable(ax)]
        xs = np.concatenate([np.asarray(line.get_xdata(), dtype=float) for _, _, line in self.curves])
        xs = xs[np.isfinite(xs)]
        self.range = (float(xs.min()), float(xs.max()))
        self.label = next(ax.get_xlabel().strip() for ax, _ in self.members if ax.get_xlabel().strip())
        for ax, _ in self.members:
            limits = ax.get_xlim(), ax.get_ylim()     # (the cursor does not change the limits)
            line = ax.axvline(self.range[0], color=COLOUR, lw=1.2, animated=True)
            dots, = ax.plot([], [], 'o', ms=6, color=COLOUR, mec='white', mew=0.8, animated=True, zorder=6)
            if ax.get_xlim() != limits[0]:
                ax.set_xlim(*limits[0])
            if ax.get_ylim() != limits[1]:
                ax.set_ylim(*limits[1])
            for m in (line, dots):
                m.is_cursor = True
                m.set_label('_cursor')
            self.markers.append((ax, line, dots))
        self._setting = True
        try:
            self.slider.configure(from_=self.range[0], to=self.range[1])
        finally:
            self._setting = False
        x = self.x if self.x is not None and self.range[0] <= self.x <= self.range[1] else self.range[0]
        self.move(x, draw=False)

    def detach(self):
        '''See the module notes. The markers that follow (follow) stay: the tab sets them anew with its plots.'''
        for _, line, dots in self.markers:
            for m in (line, dots):
                try:
                    m.remove()
                except (ValueError, NotImplementedError):
                    pass                          # (its plot was cleared already)
        self.markers, self.members, self.curves, self._background = [], [], [], None
        self.table.delete(*self.table.get_children())

    def _extras(self):
        '''the artists of follow whose plot is shown'''
        return [a for artists, _ in self.extras for a in artists if a.axes is not None and a.axes.get_visible()]

    # --- moving ------------------------------------------------------------------------------
    def move(self, x, draw=True):
        if not self.members:
            return
        self.x = float(min(max(x, self.range[0]), self.range[1]))
        self.title.configure(text='%s  %.4g' % (self.label.split('[')[0].strip() or 'x', self.x)
                             + (' %s' % unit(self.label) if unit(self.label) else ''))
        self._setting = True
        try:
            self.slider.set(self.x)
        finally:
            self._setting = False
        for ax, line, dots in self.markers:
            line.set_xdata([self.x, self.x])
            ys = [value_at(c, self.x) for a, _, c in self.curves if a is ax]
            ys = [y for y in ys if np.isfinite(y)]
            dots.set_data([self.x] * len(ys), ys)
        for _, update in self.extras:
            update(self.x)
        self.table.delete(*self.table.get_children())
        own = self.rows(self.label, self.x) if self.rows is not None else None
        if own is not None:
            columns, rows = own
            self._set_columns(columns)
            tall = min(max(len(rows), 3), 9)
            if int(self.table.cget('height')) != tall:
                self.table.configure(height=tall)
            for row in rows:
                self.table.insert('', 'end', values=row)
        else:
            self._plain()
            if int(self.table.cget('height')) != 4:
                self.table.configure(height=4)
            for ax, name, line in self.curves:
                y = value_at(line, self.x)
                text = '-' if not np.isfinite(y) else '%.4g %s' % (y, unit(ax.get_ylabel()))
                self.table.insert('', 'end', values=(name, curve_label(ax, line), text.strip()))
        if draw:
            self._blit()

    def _paint(self):
        '''the cursor and the markers that follow it, on the picture of the plots'''
        for ax, line, dots in self.markers:
            if ax.get_visible():
                ax.draw_artist(line)
                ax.draw_artist(dots)
        for a in self._extras():
            a.axes.draw_artist(a)

    def _blit(self):
        if self._background is None:
            self.canvas.draw_idle()
            return
        self.canvas.restore_region(self._background)
        self._paint()
        self.canvas.blit(self.fig.bbox)

    def _drawn(self, _event):
        '''a full drawing: keep its picture (without the cursor), then draw the cursor on it'''
        if not self.markers:
            return
        self._background = self.canvas.copy_from_bbox(self.fig.bbox)
        self._paint()

    def _slid(self, value):
        if not self._setting:
            self.move(float(value))

    def _choose(self):
        '''another x quantity chosen in the drop-down: the cursor follows its plots (kept for the next drawings)'''
        self.chosen, self.x = self.axis.get(), None
        self.attach(self._axes)
        self.canvas.draw_idle()

    # --- the mouse -----------------------------------------------------------------------------
    def _free(self):
        '''no zoom or pan of the toolbar is on'''
        return not str(getattr(self.toolbar, 'mode', '') or '')

    def _mine(self, event):
        return event.inaxes is not None and any(event.inaxes is ax for ax, _ in self.members) and event.xdata is not None

    def _press(self, event):
        if event.button == 1 and not event.dblclick and self._free() and self._mine(event):
            self._dragging = True
            self.move(event.xdata)

    def _motion(self, event):
        if self._dragging and self._mine(event):
            self.move(event.xdata)

    def _release(self, _event):
        self._dragging = False

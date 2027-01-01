'''
Helpers shared by the result tabs of the ADAPTS GUI (moved here from
GUI_AIHELPHELPME.py unchanged, so that tabs in their own files, such as
GUI_Stability.py, can use them without a circular import).

SELECTED                  colour of the selected component in the drawings
FAN_EDGE, FAN_FACE        colours of a ducted fan in the drawings
shape_points(shapes)      every point of the shapes of Main.drawing, (n, 3)
text_box(parent, height)  monospace text widget with scrollbars
embed_figure(fig, master) a matplotlib canvas that fits its widget (150 % DPI)
draw_shapes(ax, shapes, i, j, selected)
                          the shapes of Main.drawing seen along one axis
draw_views(fig, top, side, shapes, result, selected)
                          top and side view of a design, with its CGs
ResultTab                 a result tab in the Classic look (view controls, summary
                          line, figure with toolbar, resizable log below) or the new
                          one (left column, cursor, the log in the Console tab);
                          parts and single plots can be hidden (apply_view; GUI_View.py
                          says what a view is); values to try (what-if)
line_style(line)          dict(color, ls, lw) of a curve as it is drawn
split_changes(changes)    the changes of Apply apart: of the aircraft dict, and of the analysis settings
put_values(aircraft, changes)
                          a copy of an aircraft dict with the values tried put in (Apply)
Divider(pane, parts, share)
                          shows and hides the two parts of a pane, and keeps the
                          divider between them at a share of its size
History                   the undo list of a panel
hint(parent, text)        a grey note in a row of view controls
'''
import copy
import time
import types
import tkinter as tk
from tkinter import ttk

import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

from matplotlib.colors import to_hex

from Geometry import convex_hull
from GUI_Column import Column, show_number
from GUI_CurveNames import name_ends
from GUI_Cursor import CursorBar
from GUI_PlotLayout import PlotSet
from GUI_Style import DEFAULT_SHADE, curve_name, key as style_key, remap, restyle, scale_text, shades
from GUI_StyleEditor import CurveEditor, StyleDialog
from GUI_Summary import SummaryList
from GUI_View import DIVIDERS, TEXT_SIZES, complete

SELECTED = 'tab:orange'
FAN_EDGE, FAN_FACE = 'seagreen', (0.18, 0.55, 0.34, 0.25)      # a ducted fan in the drawings


def shape_points(shapes):
    '''Every point of the shapes (Main.drawing) as one (n, 3) array (moved here from GUI_AIHELPHELPME.py).'''
    pts = [np.zeros((1, 3))]
    for item in shapes:
        pts += [np.asarray(p).reshape(-1, 3) for p in item['polys'] + item['grids']]
        pts += [np.array([a, b]) for a, b, _ in item['lines']]
        if item['points']:
            pts.append(np.array(item['points']).reshape(-1, 3))
    return np.vstack(pts)


def text_box(parent, height):
    '''Monospace text widget with scrollbars; returns (frame, text).'''
    frame = ttk.Frame(parent)
    frame.columnconfigure(0, weight=1)
    frame.rowconfigure(0, weight=1)
    text = tk.Text(frame, font=('Consolas', 9), wrap='none', height=height)
    ybar = ttk.Scrollbar(frame, orient='vertical', command=text.yview)
    xbar = ttk.Scrollbar(frame, orient='horizontal', command=text.xview)
    text.configure(yscrollcommand=ybar.set, xscrollcommand=xbar.set)
    text.grid(row=0, column=0, sticky='nsew')
    ybar.grid(row=0, column=1, sticky='ns')
    xbar.grid(row=1, column=0, sticky='ew')
    return frame, text


def embed_figure(fig, master, size=(500, 300)):
    '''
    FigureCanvasTkAgg that fills the space it is given. The requested size is
    kept small so the plot never pushes other widgets out of the window. On
    high-DPI Windows screens matplotlib raises the figure dpi when the plot is
    first shown (<Map>) and asks for a bigger widget; when the layout cannot
    give it that space the figure stays too big and gets clipped, so refit it
    to the widget's real size right after.

    With a fractional screen scaling the picture can also come out one pixel
    smaller than the widget, which would leave a line of the previous picture
    along an edge; the image is therefore wiped just before every new picture
    is copied into it.
    '''
    canvas = FigureCanvasTkAgg(fig, master=master)
    widget = canvas.get_tk_widget()
    widget.configure(width=size[0], height=size[1])

    def refit():
        widget.configure(width=size[0], height=size[1])
        w, h = widget.winfo_width(), widget.winfo_height()
        if w > 1 and h > 1:
            canvas.resize(types.SimpleNamespace(width=w, height=h))

    def wipe(_event=None):
        photo = getattr(canvas, '_tkphoto', None)
        if photo is not None:
            photo.blank()

    widget.bind('<Map>', lambda e: widget.after_idle(refit), add='+')
    canvas.mpl_connect('draw_event', wipe)
    return canvas


def draw_shapes(ax, shapes, i, j, selected=None, ghost=False):
    '''
    Draw the shapes of Main.drawing seen along one aircraft axis: i and j are
    the aircraft axes (0 = x, 1 = y, 2 = z) shown along the plot's x and y.
    The component called selected is outlined in orange. ghost: only thin grey dashed outlines (a design to
    compare with).
    '''
    if ghost:
        thin = dict(color='0.45', lw=1.0, ls='--', zorder=1)
        for item in shapes:
            outlines = [convex_hull(g.reshape(-1, 3)[:, [i, j]]) for g in item['grids']] + [q[:, [i, j]] for q in item['polys']]
            for p in outlines:
                ax.plot(np.append(p[:, 0], p[0, 0]), np.append(p[:, 1], p[0, 1]), **thin)
            for a, b, _ in item['lines']:
                ax.plot([a[i], b[i]], [a[j], b[j]], **thin)
        return
    for item in shapes:
        sel = item['name'] == selected
        lw = 2.2 if sel else 1.0
        if item['type'] == 'body':
            for g in item['grids']:           # silhouette of the body of revolution
                hull = convex_hull(g.reshape(-1, 3)[:, [i, j]])
                ax.fill(hull[:, 0], hull[:, 1], fc='0.85', ec=SELECTED if sel else '0.4', lw=lw)
        elif item['type'] == 'surface':
            for q in item['polys']:
                ax.fill(q[:, i], q[:, j], fc=(0.12, 0.47, 0.71, 0.3),
                        ec=SELECTED if sel else 'tab:blue', lw=max(lw, 1.3))
        elif item['type'] == 'rotor':
            for d in item['polys']:
                ax.plot(d[:, i], d[:, j], color=SELECTED if sel else 'tab:purple', lw=max(lw, 1.2))
        elif item['type'] == 'fan':                # the duct seen from the side, the hub disc
            for g in item['grids']:
                hull = convex_hull(g.reshape(-1, 3)[:, [i, j]])
                ax.fill(hull[:, 0], hull[:, 1], fc=FAN_FACE, ec=SELECTED if sel else FAN_EDGE, lw=max(lw, 1.2))
            for d in item['polys']:
                ax.plot(d[:, i], d[:, j], color=SELECTED if sel else FAN_EDGE, lw=0.8)
        elif item['type'] == 'frame':
            for p in item['polys']:
                ax.fill(p[:, i], p[:, j], fc='0.85', ec=SELECTED if sel else '0.4', lw=lw)
            for a, b, _ in item['lines']:
                ax.plot([a[i], b[i]], [a[j], b[j]], color=SELECTED if sel else '0.3', lw=3.0,
                        solid_capstyle='round')


def draw_views(fig, top, side, shapes, result=None, selected=None, legend_title='CG of'):
    '''
    Top view (nose up: span across the plot, x downwards, so a long wing fits
    a wide plot) and side view (nose left) of the aircraft from its shapes
    (Main.drawing); with a run_weight result also every component CG and the
    total CG.
    '''
    top.clear()
    side.clear()
    for leg in fig.legends:
        leg.remove()
    draw_shapes(top, shapes, 1, 0, selected)
    draw_shapes(side, shapes, 0, 2, selected)

    if result is not None:
        # component CGs (one colour per component, mirrored pairs and rotor
        # groups share it)
        colours = {}
        for name, m, p in result['rows']:
            base = name.replace(' (R)', '').replace(' (L)', '').split(' #')[0]
            first = base not in colours
            if first:
                colours[base] = 'C%d' % (len(colours) % 10)
            mark = dict(marker='o', ls='', ms=6, mec='k', mew=0.5, color=colours[base])
            top.plot(p[1], p[0], label=base if first else None, **mark)
            side.plot(p[0], p[2], **mark)
        CG = result['CG']
        top.plot(CG[1], CG[0], 'X', color='crimson', mec='k', ms=13, label='total CG')
        side.plot(CG[0], CG[2], 'X', color='crimson', mec='k', ms=13)
        fig.legend(loc='outside right center', fontsize=8, title=legend_title)

    top.set_title('Top view (nose up)', fontsize=10)
    top.set_xlabel('y (right) [m]')
    top.set_ylabel('x (aft) [m]')
    top.invert_yaxis()
    side.set_title('Side view', fontsize=10)
    side.set_xlabel('x (aft) [m]')
    side.set_ylabel('z (up) [m]')
    for ax in (top, side):
        ax.set_aspect('equal', adjustable='datalim')
        ax.grid(True, lw=0.4, alpha=0.6)


class Hint(ttk.Label):
    '''a grey note at the end of a row of view controls'''

    def __init__(self, parent, **kw):
        super().__init__(parent, foreground='gray', **kw)
        self.show(True)

    def show(self, on):
        if on:
            self.pack(side='left', padx=(12, 0))
        else:
            self.pack_forget()


def hint(parent, text):
    return Hint(parent, text=text)


class Divider:
    '''
    The two parts of a PanedWindow and the divider between them, kept at a share of the height (or width) also when the
    window changes size and when a hidden part comes back. parts: (widget, weight) of both; share: that of the first one.
    turned(True) puts the first one last. moved(share) is called when the user has dragged the divider.
    '''

    def __init__(self, pane, parts, share, moved=None):
        self.pane, self.parts, self.share, self.moved = pane, parts, share, moved
        self.vertical = str(pane.cget('orient')) == 'vertical'
        self._dragging, self._job, self._turned = False, None, False
        self.show(True, True)
        pane.bind('<Configure>', lambda e: self.place(), add='+')
        for widget, _ in parts:                   # (Tk shares the space out anew a moment after a part was added)
            widget.bind('<Configure>', lambda e: self._correct(), add='+')
        pane.bind('<Button-1>', lambda e: self._drag(True), add='+')
        pane.bind('<ButtonRelease-1>', lambda e: self._drag(False), add='+')

    def turned(self, on):
        '''takes effect with the next show()'''
        self._turned = on

    def show(self, *on):
        '''which of the two parts are shown'''
        now = [str(p) for p in self.pane.panes()]
        shown = [part for part, yes in zip(self.parts, on) if yes]
        if self._turned:
            shown.reverse()
        if now == [str(widget) for widget, _ in shown]:
            return
        for (widget, _), yes in zip(self.parts, on):
            if not yes and str(widget) in now:
                self.pane.forget(widget)
        for i, (widget, weight) in enumerate(shown):
            self.pane.insert(i if i < len(self.pane.panes()) else 'end', widget, weight=weight)
        self.place()

    def _size(self):
        '''0 while it is not laid out, or has only one part'''
        size = self.pane.winfo_height() if self.vertical else self.pane.winfo_width()
        return size if size > 100 and len(self.pane.panes()) > 1 else 0

    def _place(self):
        '''where the divider belongs [px]'''
        return int(round((1.0 - self.share if self._turned else self.share) * self._size()))

    def _off_place(self):
        return self._size() and abs(self.pane.sashpos(0) - self._place()) > 1.5

    def place(self, share=None):
        if share is not None:
            self.share = share
        if self._size():
            self.pane.sashpos(0, self._place())

    def _correct(self):
        if self._job is None and not self._dragging and self._off_place():
            self._job = self.pane.after_idle(self._corrected)

    def _corrected(self):
        self._job = None
        if not self._dragging:
            self.place()

    def _drag(self, on):
        self._dragging = on
        if not on and self._off_place():
            self.share = self.pane.sashpos(0) / self._size()
            if self._turned:
                self.share = 1.0 - self.share
            if self.moved:
                self.moved(self.share)


def _inside(widget):
    '''every widget in a widget'''
    for child in widget.winfo_children():
        yield child
        yield from _inside(child)


class ResultTab(ttk.Frame):
    '''
    A result tab, in one of two looks (GUI_View.LOOKS; Docs/Results_Redesign_Plan.md, phase 1):
      Classic   view controls, the summary as bold lines (or as a list beside the plots), the figure with its toolbar,
                and a resizable log (the console) below
      new       a column on the left (GUI_Column.py: which plots, values to try, the summary as a list), the view
                controls above the plots, the cursor and its table below them (GUI_Cursor.py); the log is shown in
                the window's Console tab (GUI_ConsoleTab.py). Curves get the palette of GUI_Style.py, the user's own
                colours and line styles, and names at their ends instead of a legend (GUI_CurveNames.py)
    The text size of the view holds in both. A tab names its plots in self.plots (GUI_PlotLayout.PlotSet) and ends
    every redraw with self.draw(), which arranges and decorates them; a redraw makes the plots anew (one that makes the
    figure anew starts with self.clear_figure()). self.summary is one text, shown as lines above the plots or taken
    apart as a list: GUI_Summary.py says how to write it.

    A family of curves of one quantity (several powers, several rpm) is named with self.family(name, lines) before
    draw(): the new look colours it in shades of one colour, darker = more (the lines in rising order; an item may be
    a tuple of lines that get the same shade, such as a curve and its part above a limit).

    Values to try (what-if): a tab that has them says which (whatif_fields), what the design's values are
    (whatif_design), how its result is worked out for other values (whatif_compute) and what Apply puts into the
    design (whatif_changes); its redraw shows self.showing() and, while values of the design differ, self.reference()
    behind (the design with the tab's settings). Settings alone change what is shown, without a reference.
    A tab with many plots names those it starts with hidden in DEFAULT_OFF (until the view says otherwise), and may
    fill the cursor's table itself (self.cursor.rows) and add markers that follow the cursor (self.cursor.follow).
    A slow tab sets WHATIF_BUTTON (the button Recalculate, and the tick "Work out as I type", on at first when
    WHATIF_LIVE): values typed are then worked out on the button only, unless the tick is on (phase 3).
    self.context(), set by the window, gives (the design, the analysis settings) of the last Calculate.
    '''

    TITLE = ''                                    # as on the tab
    END_NAMES = True                              # names at the curve ends in the new look
    MOST_NAMES = 6                                # a plot with more curves keeps its legend
    DEFAULT_OFF = ()                              # plots hidden while the view has no list for the tab
    WHATIF_BUTTON = False                         # the button Recalculate (a slow tab)
    WHATIF_LIVE = True                            # values worked out as they are typed, at first

    def __init__(self, parent, top=None, figsize=(7, 5)):
        super().__init__(parent, padding=6)
        self.columnconfigure(0, weight=1)
        self.rowconfigure(2, weight=1)
        self.controls = top(self) if top is not None else ttk.Frame(self)
        inside = list(_inside(self.controls))
        self.hints = [w for w in inside if isinstance(w, Hint)]
        self.has_inputs = any(isinstance(w, (ttk.Entry, ttk.Button, ttk.Radiobutton, ttk.Scale, ttk.Combobox)) for w in inside)
        self.summary = tk.StringVar(value='Press Calculate')
        self.summary_label = label = ttk.Label(self, textvariable=self.summary, font=('Segoe UI', 10, 'bold'),
                                               wraplength=900, justify='left')
        label.grid(row=1, column=0, sticky='w', pady=(0, 4))
        self.bind('<Configure>', lambda e: label.configure(wraplength=max(300, e.width - 20)))

        outer = ttk.PanedWindow(self, orient='horizontal')      # the left column of the new look | the rest
        outer.grid(row=2, column=0, sticky='nsew')
        middle = ttk.PanedWindow(outer, orient='horizontal')    # the summary beside the plots (Classic) | the rest
        pane = ttk.PanedWindow(middle, orient='vertical')       # the plots | the console (Classic)
        plot = self.plot_area = ttk.Frame(pane)
        plot.columnconfigure(0, weight=1)
        plot.rowconfigure(1, weight=1)
        self.fig = Figure(figsize=figsize, layout='constrained')
        self.plots, self._off = PlotSet(self.fig), {}
        self.canvas = embed_figure(self.fig, plot)
        self.canvas.get_tk_widget().grid(row=1, column=0, sticky='nsew')
        self.toolbar_frame = ttk.Frame(plot)
        self.toolbar_frame.grid(row=2, column=0, sticky='ew')
        self.toolbar = NavigationToolbar2Tk(self.canvas, self.toolbar_frame)
        self.toolbar.update()
        self.cursor = CursorBar(plot, self.canvas, self.fig, self.toolbar)
        self.console, self.text = text_box(pane, height=8)
        self.divider = Divider(pane, ((plot, 4), (self.console, 1)), DIVIDERS['console'])
        self.summary_list = SummaryList(middle)
        self.side = Divider(middle, ((self.summary_list, 0), (pane, 1)), DIVIDERS['summary'])
        self.column = Column(outer, on_plot=lambda name, on: self.on_plot and self.on_plot(name, on),
                             on_all=lambda: self.on_all and self.on_all(), on_values=self._values_changed,
                             on_restore=self.restore_values, on_apply=self._apply_values, on_recalc=self.recalculate)
        self.column.set_mode(self.WHATIF_BUTTON, self.WHATIF_LIVE)
        self.context = getattr(self, 'context', None)      # (set by the window)
        self.whatif_time = None                   # how long the last values tried took [s]
        self.left = Divider(outer, ((self.column, 0), (middle, 1)), DIVIDERS['column'])
        self._at_side = False
        self.summary.trace_add('write', lambda *_: self._list_summary())
        self.filled = False                       # results were shown (they always come with their log)
        # set by the window: a plot ticked in the column, "Show all", a curve's style chosen, a shade chosen, Apply
        self.on_plot = self.on_all = self.on_style = self.on_shade = self.on_apply = None
        self._view = complete()
        self._families, self._family_keys, self._named = [], [], []
        self.tried, self._settings = None, {}     # the result for the values tried (None: the design's); settings
        self._base, self._differs = None, False   # the design with the settings; whether values of the design differ
        self.canvas.mpl_connect('button_press_event', self._clicked)
        self._show_parts(self._view)

    def set_text(self, text):
        self.filled = True
        self.text.delete('1.0', 'end')
        self.text.insert('1.0', text)

    # --- what is shown -----------------------------------------------------------------
    def new_look(self):
        return self._view['look'] == 'new'

    def open_view(self):
        '''name of the view that is open, for the plots that are off in it'''
        return self.TITLE

    def hidden_plots(self):
        '''the names of the plots that are off in the view that is open (DEFAULT_OFF while the view has none)'''
        return list(self._off.get(self.open_view(), self.DEFAULT_OFF))

    def apply_view(self, view):
        '''view: see GUI_View.py'''
        old, self._view = self._view, view
        before, self._off = self.hidden_plots(), view['plots']
        self._show_parts(view)
        self.divider.place(view['layout']['console'])
        self.side.place(view['layout']['summary'])
        self.left.place(view['layout']['column'])
        looks = (any(old[k] != view[k] for k in ('look', 'text', 'styles', 'shades'))
                 or ('cursor' in old['hidden']) != ('cursor' in view['hidden']))
        if self.filled and (before != self.hidden_plots() or looks):
            self.toolbar.update()                 # (its Home view belongs to the plots as they were)
            self.redraw()                         # (anew: plots with equal scales keep the limits of their old size)

    def _list_summary(self):
        if self.new_look():
            self.column.summary.show(self.summary.get())
        elif self._at_side:
            self.summary_list.show(self.summary.get())

    def _place_controls(self, on, new):
        '''the view controls: above the whole tab (Classic), or above the plots beside the column (new)'''
        self.controls.grid_forget()
        if on:
            self.controls.grid(in_=self.plot_area if new else self, row=0, column=0, sticky='ew', pady=(0, 4))
            self.controls.lift()                  # (the plots, made after it, would cover it in the new look)

    def _show_parts(self, view):
        hidden = set(view['hidden'])
        new = view['look'] == 'new'
        hints, summary = 'hints' not in hidden, 'summary' not in hidden
        for h in self.hints:
            h.show(hints)
        # (a row with nothing to choose from is there for its hint only)
        self._place_controls('controls' not in hidden and (self.has_inputs or hints), new)
        if new:
            self._at_side = False
            self.side.show(False, True)
            self.left.show('column' not in hidden, True)
            self.summary_label.grid_remove()
            self.column.show_summary(summary)
            self.divider.show('plots' not in hidden, False)       # (the log is in the window's Console tab)
            if 'cursor' in hidden:
                self.cursor.grid_remove()
            else:
                self.cursor.grid(row=3, column=0, sticky='ew')
        else:
            self.left.show(False, True)
            self._at_side = summary and view['summary'] != 'top'
            self.side.turned(view['summary'] == 'right')
            self.side.show(self._at_side, True)
            if summary and not self._at_side:
                self.summary_label.grid()
            else:
                self.summary_label.grid_remove()
            self.divider.show('plots' not in hidden, 'console' not in hidden)
            self.cursor.grid_remove()
        if 'toolbar' in hidden:
            self.toolbar_frame.grid_remove()
        else:
            self.toolbar_frame.grid()
        self._list_summary()

    def redraw(self):
        '''the results again, after a choice in the view controls or another set of plots'''
        self.draw()

    def clear_figure(self):
        self.fig.clear()
        self.plots.clear()
        self.cursor.extras = []                   # (markers that followed the cursor in the plots gone)

    def draw(self):
        off = self.hidden_plots()
        self.plots.arrange(off)
        self._decorate()
        self.canvas.draw_idle()
        self.column.set_plots(self.plots.names(), off)

    # --- how the plots look (the new look; the text size in both) ---------------------------------
    def family(self, name, lines, colour=None):
        '''See the class notes. colour: of the family (None: that of its last line, after the palette)'''
        items = []
        for item in lines:
            item = [x for x in (item if isinstance(item, (tuple, list)) else (item,)) if x is not None]
            if item:
                items.append(item)
        if items:
            self._families.append((name, items, colour))

    def _shown(self):
        '''(axes, plot name) of the plots that are shown, and of the axes that follow them'''
        return [(ax, name) for ax, name in self.plots.named() if ax.get_visible() and ax in self.fig.axes]

    def curve_key(self, plot, line):
        return style_key(self.open_view(), plot, curve_name(line))

    def _decorate(self):
        view, new = self._view, self.new_look()
        self._named, self._family_keys = [], []
        if new:
            remap(self.fig)
            for name, items, colour in self._families:
                plot = dict(self._shown()).get(items[0][0].axes, '')
                k = style_key(self.open_view(), plot, name)
                strength = view['shades'].get(k, DEFAULT_SHADE)
                self._family_keys.append((k, plot, name, strength))
                for item, c in zip(items, shades(colour or items[-1][0].get_color(), len(items), strength)):
                    for line in item:
                        line.set_color(c)
            for ax, plot in self._shown():
                for line in ax.get_lines():
                    restyle(line, view['styles'].get(self.curve_key(plot, line)))
            if self.END_NAMES:
                for ax, _ in self._shown():
                    self._named += name_ends(ax, self.MOST_NAMES)
        self._families = []
        scale_text(self.fig, TEXT_SIZES[view['text']][1])
        if new and 'cursor' not in view['hidden']:
            self.cursor.attach(self._shown())
        else:
            self.cursor.detach()

    # --- the user's colours and line styles ---------------------------------------------------
    def _curve_at(self, event):
        '''(plot name, curve) under the mouse: a curve, or the name at its end'''
        shown = dict(self._shown())
        for text in self._named:
            if text.get_visible() and text.contains(event)[0]:
                return shown.get(text.curve.axes, ''), text.curve
        for ax, plot in reversed(self._shown()):  # (a second y axis lies on top)
            if getattr(ax, 'name', '') != 'rectilinear' or not ax.bbox.contains(event.x, event.y):
                continue
            for line in ax.get_lines():
                if not getattr(line, 'is_cursor', False) and line.get_visible() and line.contains(event)[0]:
                    return plot, line
        return None

    def _clicked(self, event):
        '''a double click or a right click on a curve: its editor (the new look)'''
        if not self.new_look() or self.on_style is None or str(getattr(self.toolbar, 'mode', '') or ''):
            return
        if not ((event.button == 1 and event.dblclick) or event.button == 3):
            return
        found = self._curve_at(event)
        if found is not None:
            plot, line = found
            k = self.curve_key(plot, line)
            CurveEditor(self, '%s: %s' % (plot, curve_name(line)), line_style(line), lambda s, k=k: self.on_style(k, s))

    def style_dialog(self):
        '''View menu -> Colours and line styles...: every curve of the open view'''
        curves, seen = [], set()
        for ax, plot in self._shown():
            if getattr(ax, 'name', '') != 'rectilinear':
                continue
            for line in ax.get_lines():
                k = self.curve_key(plot, line)
                if getattr(line, 'is_cursor', False) or not line.get_visible() or k in seen:
                    continue
                seen.add(k)
                curves.append((k, plot, curve_name(line), line_style(line)))
        families = list(self._family_keys)

        def default():
            for k, *_ in curves:
                self.on_style(k, None)
            for k, *_ in families:
                self.on_shade(k, None)
        StyleDialog(self, self.open_view(), curves[:80], families, lambda k, s: self.on_style(k, s),
                    lambda k, v: self.on_shade(k, v), default)

    # --- values to try (what-if) ---------------------------------------------------------------
    def whatif_fields(self):
        '''the fields of the values to try (GUI_Column.Field); none: the tab has no values to try'''
        return []

    def whatif_design(self):
        '''{key: value} of the design (of a 'setting' field: its default, None for blank)'''
        return {}

    def whatif_compute(self, values):
        '''the tab's result for the values tried; ValueError when it cannot be worked out'''
        raise ValueError('This tab has no values to try')

    def whatif_changes(self, values):
        '''{path in the aircraft dict (a tuple): value} that Apply puts into the design'''
        return {}

    def showing(self):
        '''the result to draw: that of the values tried, or the design's'''
        return self.tried if self.tried is not None else getattr(self, 'result', None)

    def reference(self):
        '''the design's result to draw behind (with the tab's settings), while values of the design differ and the
        column asks for it (else None)'''
        if self.tried is None or not self._differs or not self.column.reference.get() or not self.new_look():
            return None
        return self._base if self._base is not None else getattr(self, 'result', None)

    def whatif_settings(self):
        '''the values of the 'setting' fields that are not their default (kept in the design file; a list as a list)'''
        return {k: list(v) if isinstance(v, tuple) else v for k, v in self._settings.items()}

    def set_whatif_settings(self, settings):
        def number(v):
            return isinstance(v, (int, float)) and not isinstance(v, bool)
        self._settings = {}
        for k, v in (settings or {}).items():
            if number(v):
                self._settings[k] = float(v)
            elif isinstance(v, (list, tuple)) and v and all(number(x) for x in v):
                self._settings[k] = tuple(float(x) for x in v)
            elif isinstance(v, str) and v:        # (the choice of a drop-down list, such as the rotor model)
                self._settings[k] = v

    def refresh_values(self):
        '''the fields after a Calculate or another choice in the tab: the design's values, the settings kept;
        the result for the settings is worked out (no redraw here)'''
        fields, design = self.whatif_fields(), self.whatif_design()

        def fits(f, v):                           # (a setting kept for the field: of its kind, one of its choices)
            if f.choices is not None:
                return v in f.choices
            return isinstance(v, tuple) if f.many else isinstance(v, float)
        for f in fields:
            if f.kind == 'setting' and f.key in self._settings and not fits(f, self._settings[f.key]):
                self._settings.pop(f.key)
        texts = {f.key: f.show(self._settings.get(f.key, design.get(f.key)) if f.kind == 'setting' else design.get(f.key))
                 for f in fields}
        self.column.set_fields(fields, texts)
        self.column.tell('')
        self._read_values(redraw=False)

    def restore_values(self):
        fields, design = self.whatif_fields(), self.whatif_design()
        for f in fields:
            self._settings.pop(f.key, None)
        self.column.set_fields(fields, {f.key: f.show(design.get(f.key)) for f in fields})
        self._read_values(force=True)

    def _values_changed(self):
        self._read_values()

    def recalculate(self):
        '''the button Recalculate: the values typed are worked out now'''
        if self.column._job is not None:          # (a key typed just before: it is read now)
            self.column.after_cancel(self.column._job)
            self.column._job = None
        self._read_values(force=True)

    def _read_values(self, redraw=True, force=False):
        '''the values typed: the result for them (when the tab works them out as they are typed, or force), the
        buttons, and the plots again'''
        fields = self.whatif_fields()
        if not fields:
            self.tried = None
            return
        design = self.whatif_design()
        try:
            values = {f.key: f.read(t) for f, t in zip(fields, (self.column.texts().get(f.key, '') for f in fields))}
        except ValueError as err:
            self.column.tell(str(err), 'crimson')
            return
        for f in fields:
            if f.kind == 'setting':
                if values[f.key] is None or values[f.key] == design.get(f.key):
                    self._settings.pop(f.key, None)
                else:
                    self._settings[f.key] = values[f.key]
        changed = [f for f in fields if f.kind == 'design' and values[f.key] != design.get(f.key)]
        set_apart = [f for f in fields if f.kind == 'setting' and f.key in self._settings]
        compared = [f for f in fields if f.compare]                   # (the design is drawn behind while one differs)
        differs = [f for f in compared if values[f.key] != design.get(f.key)]
        shown_only = [f for f in set_apart if not f.compare]          # (settings of what is drawn only)
        self._values = values
        if (changed or set_apart) and not (force or self.column.live.get()):
            # (a slow tab: the values wait for Recalculate; the plots stay as they are)
            if values == getattr(self, '_worked', None) and self.tried is not None:
                return                            # (these values are the ones worked out last)
            self.column.tell('Press Recalculate to work these values out%s.'
                             % (' (the plots show the values worked out last)' if self.tried is not None else ''), 'darkorange')
            self.column.buttons(True, bool(changed))
            return
        if changed or set_apart:
            start = time.perf_counter()
            try:
                tried, base = self.whatif_compute(values), None
                if differs and shown_only:        # (the design behind, with the same settings of what is drawn)
                    base = self.whatif_compute(dict(values, **{f.key: design.get(f.key) for f in compared}))
            except ValueError as err:             # (the plots stay as they were)
                self.column.tell(str(err), 'crimson')
                self.column.buttons(True, False)
                return
            self.tried, self._base, self._differs = tried, base, bool(differs)
            self._worked = dict(values)
            self.whatif_time = time.perf_counter() - start
            took = ' (worked out in %.1f s)' % self.whatif_time if self.whatif_time >= 0.3 else ''
            if differs:
                self.column.tell('The plots show the values tried, not the design%s.%s'
                                 % (' (drawn thin and grey behind)' if self.column.reference.get() else '', took), 'darkorange')
            else:
                self.column.tell('Settings of this tab: kept with the design file.%s' % took, 'gray')
        else:
            self.tried, self._base, self._differs = None, None, False
            self.column.tell('')
        self.column.buttons(bool(changed or set_apart), bool(changed))
        if redraw and self.filled:
            self.redraw()

    def _apply_values(self):
        values = getattr(self, '_values', None)
        if not values or self.on_apply is None:
            return
        changes = self.whatif_changes(values)
        if changes:
            self.on_apply(self, changes)
            self.column.tell('Put into the design. Press Calculate (F5) to work it out.', 'darkgreen')


def split_changes(changes):
    '''
    The changes of Apply apart (phase 3): (those of the aircraft dict {path: value}, those of the analysis settings
    {(group, key): value}); a path ('analysis', group, key) is a setting of Design Parameters, such as ('analysis',
    'mission', 'P_aux') or ('analysis', 'flight', 'V')
    '''
    plane = {p: v for p, v in changes.items() if p[0] != 'analysis'}
    other = {tuple(p[1:3]): v for p, v in changes.items() if p[0] == 'analysis'}
    return plane, other


def put_values(aircraft, changes):
    '''a copy of an aircraft dict with the values Apply puts in: changes {path (a tuple of keys): value}'''
    out = copy.deepcopy(aircraft)
    for path, value in changes.items():
        place = out
        for k in path[:-1]:
            place = place[k]
        place[path[-1]] = value
    return out


def line_style(line):
    '''dict(color, ls, lw) of a curve as it is drawn (a line style GUI_View does not know counts as solid)'''
    ls = line.get_linestyle()
    return dict(color=to_hex(line.get_color()), ls=ls if ls in ('-', '--', ':', '-.') else '-',
                lw=round(float(line.get_linewidth()), 2))


class History:
    '''
    The undo list of a panel. state(): what undo restores, comparable with ==;  restore(state): puts it back;
    changed(): the list changed (for the buttons). edited() is called after every edit: the state is recorded
    half a second after the last one, so that a typed number is one step.
    '''

    STEPS = 100                                   # kept
    DELAY = 500                                   # ms after the last edit

    def __init__(self, widget, state, restore, changed):
        self.widget, self.state, self._restore, self.changed = widget, state, restore, changed
        self._undo, self._redo, self._job = [state()], [], None

    def edited(self):
        self._forget()
        self._job = self.widget.after(self.DELAY, self.record)
        self.changed()

    def _forget(self):
        if self._job is not None:
            self.widget.after_cancel(self._job)
            self._job = None

    def record(self):
        '''the present state becomes a step (if it differs from the last one)'''
        self._forget()
        s = self.state()
        if s != self._undo[-1]:
            self._undo.append(s)
            del self._undo[:-self.STEPS - 1]
            self._redo = []
        self.changed()

    def can_undo(self):
        return len(self._undo) > 1 or self._job is not None

    def can_redo(self):
        return bool(self._redo)

    def undo(self):
        '''one step back (an edit not yet recorded is recorded first); True if it did'''
        if self._job is not None:
            self.record()
        if len(self._undo) < 2:
            return False
        self._redo.append(self._undo.pop())
        self._restore(self._undo[-1])
        self.changed()
        return True

    def redo(self):
        if not self._redo:
            return False
        self._undo.append(self._redo.pop())
        self._restore(self._undo[-1])
        self.changed()
        return True

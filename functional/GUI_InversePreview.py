'''
The right side of the Design mode (B -> A, GUI_Inverse.py): one figure with three views, chosen with the
buttons above it.

InversePreview(parent, on_pick, on_view)
    .view                      'baseline', 'chart' or 'after' (a StringVar)
    .show_baseline(shapes, weight)          the design the sizing starts from
    .show_chart(result)                     the T/W against W/S chart of Main.run_sizing
    .show_after(before, after, result)      the baseline in grey and the new design (Main.run_resize)
    .show_message(text)                     nothing to draw, and why
    .show_error(text)                       an input cannot be read: the last picture stays
    .allow_after(on)                        whether there is a new design to show
    .apply_view(view)                       the look and the text size of the window's view (GUI_View.py; phase 4 of
                                            Docs/Results_Redesign_Plan.md): the text size in both looks; in the new
                                            look the chart's requirement curves are named at their ends (the legend
                                            below keeps the area, the marks and the W/S limits) and a cursor along W/S
                                            gives every curve's value in a table under the chart
on_pick(W/S, value) is called for a click in the chart, on_view() when another view is chosen.
'''
import tkinter as tk
from tkinter import ttk

from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import NavigationToolbar2Tk

import Main
from GUI_Common import embed_figure, draw_views
from GUI_Cursor import CursorBar
from GUI_CurveNames import name_ends
from GUI_Resize import before_after_text, draw_before_after
from GUI_Sizing import chart_text, draw_chart
from GUI_Style import remap, scale_text
from GUI_View import TEXT_SIZES

VIEWS = {'baseline': 'Baseline', 'chart': 'Chart', 'after': 'Before / after'}
MOST_NAMES = 12                                   # requirement curves named at their ends, at most


class InversePreview(ttk.Frame):
    '''See the module notes.'''

    def __init__(self, parent, on_pick, on_view):
        super().__init__(parent, padding=(10, 8, 6, 6))
        self.columnconfigure(0, weight=1)
        self.rowconfigure(2, weight=1)
        self.heading = tk.StringVar(value='')
        ttk.Label(self, textvariable=self.heading, font=('Segoe UI', 11, 'bold')).grid(row=0, column=0, sticky='w')
        self.view = tk.StringVar(value='baseline')
        switch = ttk.Frame(self)
        switch.grid(row=0, column=1, sticky='e')
        self.buttons = {}
        for key, text in VIEWS.items():
            self.buttons[key] = ttk.Radiobutton(switch, text=text, value=key, variable=self.view, command=on_view)
            self.buttons[key].pack(side='left', padx=(8, 0))
        self.info = tk.StringVar(value='')
        self.info_label = ttk.Label(self, textvariable=self.info, wraplength=500, justify='left')
        self.info_label.grid(row=1, column=0, columnspan=2, sticky='w', pady=(2, 6))
        self.bind('<Configure>', lambda e: self.info_label.configure(wraplength=max(250, e.width - 30)))
        self.fig = Figure(figsize=(4, 4), layout='constrained')
        self.chart = None                         # the axes of the chart while it is shown
        self.on_pick = on_pick
        self.canvas = embed_figure(self.fig, self, size=(300, 300))
        self.canvas.mpl_connect('button_press_event', self._clicked)
        self.canvas.get_tk_widget().grid(row=2, column=0, columnspan=2, sticky='nsew')
        frame = ttk.Frame(self)
        frame.grid(row=3, column=0, columnspan=2, sticky='ew')
        self.toolbar = NavigationToolbar2Tk(self.canvas, frame)
        self.toolbar.update()
        self.cursor = CursorBar(self, self.canvas, self.fig, self.toolbar)
        self.look, self.factor = 'new', 1.0       # (of the window's view, apply_view)
        self.allow_after(False)

    def apply_view(self, view):
        '''See the module notes. The picture is drawn again by the owner (on_view).'''
        self.look, self.factor = view['look'], TEXT_SIZES[view['text']][1]

    def allow_after(self, on):
        self.buttons['after'].configure(state='normal' if on else 'disabled')

    def _start(self, heading, info):
        '''an empty figure under a heading and its lines'''
        self.cursor.detach()
        self.fig.clear()
        self.chart = None
        self.heading.set(heading)
        self.info.set(info)
        self.info_label.configure(foreground='')

    def _done(self, chart=None):
        '''the text size; in the new look the chart's names at the curve ends and the cursor'''
        if chart is not None and self.look == 'new':
            remap(self.fig)
            curves = [line for line in chart.get_lines() if not line.get_label().startswith('_')]
            if curves:
                chart.legend(fontsize=8)          # (name_ends takes the names from a legend)
                named = {t.curve for t in name_ends(chart, MOST_NAMES)}
                if chart.get_legend() is not None:
                    chart.get_legend().remove()   # (lines across the plot stay in the legend below)
                for leg in list(self.fig.legends):     # the legend below without the curves named at their ends
                    keep = [(h, t.get_text()) for h, t in zip(_handles(leg), leg.get_texts())
                            if t.get_text() not in {line.get_label() for line in named}]
                    leg.remove()
                    if keep:
                        self.fig.legend([h for h, _ in keep], [t for _, t in keep], loc='outside lower center', ncol=2,
                                        fontsize=8, frameon=False)
            self.cursor.attach([(chart, 'Chart')])
            self.cursor.grid(row=4, column=0, columnspan=2, sticky='ew')
        else:
            self.cursor.grid_remove()
        scale_text(self.fig, self.factor)
        self.toolbar.update()                     # (its Home view belongs to the previous plot)
        self.canvas.draw_idle()

    def show_baseline(self, shapes, weight):
        self._start('Baseline', 'Total mass %.3f kg     CG = (%.3f, %.3f, %.3f) m' % ((weight['W'],) + tuple(weight['CG'])))
        draw_views(self.fig, self.fig.add_subplot(2, 1, 1), self.fig.add_subplot(2, 1, 2), shapes, weight)
        self._done()

    def show_chart(self, result):
        self._start('%s against W/S' % Main.SZ.AXES[result.get('axis', 'TW')], chart_text(result))
        axes = draw_chart(self.fig, result)
        self.chart = axes if result.get('keys') else None
        self._done(self.chart)

    def show_after(self, before, after, result):
        self._start('Before and after', before_after_text(result))
        draw_before_after(self.fig, self.fig.add_subplot(2, 1, 1), self.fig.add_subplot(2, 1, 2), before, after, result)
        self._done()

    def show_message(self, text):
        self._start(VIEWS[self.view.get()], text)
        self._done()

    def show_error(self, text):
        self.info.set('Preview not updated: %s' % text)
        self.info_label.configure(foreground='crimson')

    def _clicked(self, event):
        if self.chart is not None and event.inaxes is self.chart and event.button == 1 and not self.toolbar.mode:
            self.on_pick(float(event.xdata), float(event.ydata))


def _handles(legend):
    '''the handles of a legend (their attribute was renamed in matplotlib 3.7)'''
    return list(getattr(legend, 'legend_handles', None) or getattr(legend, 'legendHandles', []))

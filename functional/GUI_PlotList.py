'''
The list that opens with the button Plots at the top right of the ADAPTS window: a tick for every plot of the view that is
open. It stays open while plots are switched, and closes with Escape or a click anywhere else.

PlotList(button, bar)      opens below the button; bar: GUI_ViewBar.ViewBar
'''
import tkinter as tk
from tkinter import ttk


class PlotList(tk.Toplevel):
    '''See the module notes.'''

    def __init__(self, button, bar):
        super().__init__(button)
        self.bar = bar
        self.withdraw()
        self.overrideredirect(True)
        self.transient(button.winfo_toplevel())
        box = ttk.Frame(self, padding=10, relief='solid', borderwidth=1)
        box.pack(fill='both', expand=True)
        box.columnconfigure(0, weight=1)
        place, names, _ = bar.plots_here()
        ttk.Label(box, text=place or 'Plots', font=('Segoe UI', 10, 'bold')).grid(row=0, column=0, columnspan=2, sticky='w', pady=(0, 6))
        self.ticks, self.only = {}, {}
        for row, name in enumerate(names, start=1):
            var = self.ticks[name] = tk.BooleanVar()
            ttk.Checkbutton(box, text=name, variable=var, command=lambda n=name: self._do(bar.show_plot, n, self.ticks[n].get())).grid(
                row=row, column=0, sticky='w', pady=1)
            self.only[name] = ttk.Button(box, text='Only', width=5, command=lambda n=name: self._do(bar.show_only, n))
            self.only[name].grid(row=row, column=1, sticky='e', padx=(16, 0), pady=1)
        self.every = ttk.Button(box, text='Show all', command=lambda: self._do(bar.show_every_plot))
        if names:
            self.every.grid(row=len(names) + 1, column=0, columnspan=2, sticky='ew', pady=(8, 0))
        else:
            ttk.Label(box, text='There is nothing to choose in this view.\nOpen a result tab with two plots or more.',
                      justify='left').grid(row=1, column=0, columnspan=2, sticky='w')
        self._show_ticks()
        self.bind('<Escape>', lambda e: self.destroy())
        self.bind('<FocusOut>', lambda e: self.after(50, self._left))
        self.update_idletasks()
        x = button.winfo_rootx() + button.winfo_width() - self.winfo_reqwidth()
        self.geometry('+%d+%d' % (max(x, 0), button.winfo_rooty() + button.winfo_height() + 2))
        self.deiconify()
        self.lift()
        self.focus_force()

    def _do(self, action, *args):
        action(*args)
        self._show_ticks()                        # (the last plot stays: its tick comes back)

    def _show_ticks(self):
        _, names, off = self.bar.plots_here()
        for name, var in self.ticks.items():
            var.set(name not in off)
        self.every.state(['!disabled'] if off else ['disabled'])

    def _left(self):
        '''the focus went somewhere: close, unless it is still in the list'''
        if self.winfo_exists():
            focus = self.focus_displayof()
            if focus is None or focus.winfo_toplevel() is not self:
                self.destroy()

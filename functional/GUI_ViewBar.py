'''
The View list, the button Plots (its list is GUI_PlotList.py) and the menu Show / hide at the top right of the ADAPTS
window. What a view and a preset are is in GUI_View.py; this file holds the view that is on the screen and changes it.

ViewBar(parent, presets, apply, tabs, here, tell)
    presets            GUI_View.Presets
    apply(view)        puts a view into effect
    tabs()             (titles of the result sub-tabs, titles of the main tabs) that can be hidden
    here()             the result tab in front (GUI_Common.ResultTab), or None
    tell(text, colour) the status line
    .start()           the view used last
    .moved(key, share) a divider was dragged
    .set_look(look), .set_text(size)          the look of the result tabs (GUI_View.LOOKS) and the text size
    .set_style(key, style), .set_shade(key, strength)
                       the user's colour, line style and width of a curve, the strength of a family's shades (None:
                       the default again); from the editors of GUI_StyleEditor.py
    .remember()        keep the view for the next start
PresetDialog(parent, bar)  rename and delete the user's own presets
'''
import time
import tkinter as tk
from tkinter import ttk, messagebox, simpledialog

from GUI_PlotList import PlotList
from GUI_View import FIRST, LOOKS, NEW_ONLY, PANELS, RESULT_PARTS, SUMMARY_AT, TEXT_SIZES, complete, same, tab_key


class ViewBar(ttk.Frame):
    '''See the module notes.'''

    def __init__(self, parent, presets, apply, tabs, here, tell):
        super().__init__(parent)
        self.presets, self._apply, self._tabs, self._here, self._tell = presets, apply, tabs, here, tell
        self.name, self.view = FIRST, complete()  # the preset the view came from (None: none that is saved)
        ttk.Label(self, text='View').pack(side='left')
        self.shown_name = tk.StringVar()
        self.box = ttk.Combobox(self, textvariable=self.shown_name, state='readonly', width=26,
                                postcommand=lambda: self.box.configure(values=self.presets.names()))
        self.box.pack(side='left', padx=(6, 0))
        self.box.bind('<<ComboboxSelected>>', lambda e: self.use(self.shown_name.get()))
        self.plot_button = ttk.Button(self, text='Plots  ▾', width=8, command=self.choose_plots)
        self.plot_button.pack(side='left', padx=(6, 0))
        self.plot_list, self._closed = None, 0.0
        button = ttk.Menubutton(self, text='Show / hide')
        self.menu = tk.Menu(button, tearoff=False, postcommand=self._fill)
        self.summary_menu, self.tab_menu = tk.Menu(self.menu, tearoff=False), tk.Menu(self.menu, tearoff=False)
        self.look_menu, self.text_menu = tk.Menu(self.menu, tearoff=False), tk.Menu(self.menu, tearoff=False)
        button['menu'] = self.menu
        button.pack(side='left', padx=(6, 0))
        self._ticks = []                          # the variables of the menu (Tk does not keep them)

    # --- the view on the screen -------------------------------------------------------------
    def start(self):
        self.name, view = self.presets.last
        self._set(view)

    def use(self, name):
        '''a preset is chosen in the list'''
        view = self.presets.get(name)
        if view is not None:
            self.name = name
            self._set(view)
        self.box.selection_clear()

    def _set(self, view):
        self.view = complete(view)
        self._apply(self.view)
        self._show_name()

    def _show_name(self):
        saved = self.presets.get(self.name)
        self.shown_name.set('Not saved' if saved is None else self.name if same(saved, self.view) else '%s (changed)' % self.name)

    def show_item(self, key, on):
        '''a part, a panel or a tab (GUI_View.tab_key)'''
        hidden = set(self.view['hidden']) - {key} if on else set(self.view['hidden']) | {key}
        results = [tab_key(t) for t in self._tabs()[0]]
        if key in results and all(k in hidden for k in results):
            self._tell('One result tab has to stay', 'darkorange')
            return
        self._set(dict(self.view, hidden=hidden))

    def summary_at(self, place):
        '''place: a key of GUI_View.SUMMARY_AT; a hidden summary is shown again'''
        self._set(dict(self.view, summary=place, hidden=set(self.view['hidden']) - {'summary'}))

    def set_look(self, look):
        self._set(dict(self.view, look=look))

    def set_text(self, size):
        self._set(dict(self.view, text=size))

    def set_style(self, key, style):
        styles = dict(self.view['styles'])
        if style:
            styles[key] = style
        else:
            styles.pop(key, None)
        self._set(dict(self.view, styles=styles))

    def set_shade(self, key, strength):
        shades = dict(self.view['shades'])
        if strength is None:
            shades.pop(key, None)
        else:
            shades[key] = strength
        self._set(dict(self.view, shades=shades))

    def style_dialog(self):
        '''the colours and line styles of the result tab in front'''
        tab = self._here()
        if tab is None:
            self._tell('Open a result tab first', 'darkorange')
        else:
            tab.style_dialog()

    def default_styles(self):
        self._set(dict(self.view, styles={}, shades={}))

    # --- the plots of the view that is open -------------------------------------------------------
    def plots_here(self):
        '''(name of the view, names of its plots, those that are off); no names when there is nothing to choose'''
        tab = self._here()
        names = tab.plots.names() if tab is not None else []
        if len(names) < 2:
            return (tab.open_view() if tab is not None else ''), [], []
        hidden = self.view['plots'].get(tab.open_view(), getattr(tab, 'DEFAULT_OFF', ()))
        return tab.open_view(), names, [n for n in names if n in hidden]

    def _set_plots(self, off):
        place, names, _ = self.plots_here()
        if not names:
            return
        if off.issuperset(names):
            self._tell('One plot has to stay (to hide them all: Show / hide → Plots)', 'darkorange')
            return
        # (names this design does not have stay as they are chosen)
        tab = self._here()
        others = set(self.view['plots'].get(place, getattr(tab, 'DEFAULT_OFF', ()))) - set(names)
        self._set(dict(self.view, plots=dict(self.view['plots'], **{place: off | others})))

    def show_plot(self, name, on):
        off = set(self.plots_here()[2])
        self._set_plots(off - {name} if on else off | {name})

    def show_only(self, name):
        self._set_plots(set(self.plots_here()[1]) - {name})

    def show_every_plot(self):
        self._set_plots(set())

    def choose_plots(self):
        '''the button Plots: opens its list, or closes it'''
        if time.monotonic() - self._closed < 0.4:  # (this click has just closed it)
            return
        self.plot_list = PlotList(self.plot_button, self)
        self.plot_list.bind('<Destroy>', lambda e: setattr(self, '_closed', time.monotonic()), add='+')

    def moved(self, key, share):
        self._set(dict(self.view, layout=dict(self.view['layout'], **{key: share})))

    # --- the menu ----------------------------------------------------------------------------
    def _tick(self, menu, label, on, command, state='normal'):
        '''a line with a tick; command(whether it is ticked now)'''
        var = tk.BooleanVar(value=on)
        self._ticks.append(var)
        menu.add_checkbutton(label=label, variable=var, command=lambda: command(var.get()), state=state)

    def _items(self, menu, items):
        '''items: {key: label}; a part the look does not have is greyed out'''
        new = self.view['look'] == 'new'
        for key, label in items.items():
            state = 'disabled' if (key in NEW_ONLY and not new) else 'normal'
            self._tick(menu, label, key not in self.view['hidden'], lambda on, k=key: self.show_item(k, on), state)

    def _choices(self, menu, label, items, now, command, state='normal'):
        '''a cascade of radio lines: items {key: label}'''
        var = tk.StringVar(value=now)
        self._ticks.append(var)
        for key, text in items.items():
            menu.add_radiobutton(label=text, value=key, variable=var, command=lambda k=key: command(k))
        self.menu.add_cascade(label=label, menu=menu, state=state)

    def _fill(self):
        '''the menu is opened: made anew, with the ticks of the view on the screen'''
        for menu in (self.menu, self.summary_menu, self.tab_menu, self.look_menu, self.text_menu):
            menu.delete(0, 'end')
        self._ticks = []
        menu = self.menu
        new = self.view['look'] == 'new'
        self._choices(self.look_menu, 'Look of the result tabs', LOOKS, self.view['look'], self.set_look)
        self._choices(self.text_menu, 'Text size of the plots', {k: v[0] for k, v in TEXT_SIZES.items()}, self.view['text'],
                      self.set_text)
        menu.add_command(label='Colours and line styles...', command=self.style_dialog, state='normal' if new else 'disabled')
        menu.add_command(label='Every colour and line style back to the default', command=self.default_styles,
                         state='normal' if new and (self.view['styles'] or self.view['shades']) else 'disabled')
        menu.add_separator()
        menu.add_command(label='Every result tab', state='disabled')
        self._items(menu, RESULT_PARTS)
        at = tk.StringVar(value='' if 'summary' in self.view['hidden'] else self.view['summary'])
        self._ticks.append(at)
        for key, label in SUMMARY_AT.items():
            self.summary_menu.add_radiobutton(label=label, value=key, variable=at, command=lambda k=key: self.summary_at(k))
        menu.add_cascade(label='Place of the summary (Classic)', menu=self.summary_menu, state='disabled' if new else 'normal')
        menu.add_separator()
        for k, titles in enumerate(self._tabs()):
            if k:
                self.tab_menu.add_separator()
            self._items(self.tab_menu, {tab_key(t): t for t in titles})
        menu.add_cascade(label='Tabs', menu=self.tab_menu)
        menu.add_separator()
        menu.add_command(label='Beside the inputs', state='disabled')
        self._items(menu, PANELS)
        menu.add_separator()
        menu.add_command(label='Save as preset...', command=self.save)
        menu.add_command(label='Manage presets...', command=lambda: PresetDialog(self, self))

    # --- presets -------------------------------------------------------------------------------
    def _try(self, action):
        '''action() with its errors in a message; its result, or None'''
        try:
            return action()
        except ValueError as err:
            messagebox.showerror('View presets', str(err), parent=self)
        except OSError as err:
            messagebox.showerror('View presets', 'The presets cannot be written:\n%s' % err, parent=self)
        return None

    def save(self, name=None):
        '''the view on the screen as a preset; name: None asks for it'''
        if name is None:
            name = simpledialog.askstring('Save as preset', 'Name of the preset:', parent=self,
                                          initialvalue=self.name if self.name in self.presets.own else '')
            if name is None:
                return                            # the user pressed Cancel
            if name.strip() in self.presets.own and not messagebox.askyesno(
                    'Save as preset', 'Replace the preset "%s" with the view on the screen?' % name.strip(), parent=self):
                return
        saved = self._try(lambda: self.presets.save(name, self.view))
        if saved is not None:
            self.name = saved
            self._show_name()
            self._tell('View saved as "%s"' % saved, 'darkgreen')

    def rename(self, old, new):
        new = self._try(lambda: self.presets.rename(old, new))
        if new is not None and self.name == old:
            self.name = new
        self._show_name()
        return new

    def delete(self, name):
        self._try(lambda: self.presets.delete(name))
        if self.name == name and name not in self.presets.own:
            self.name = None
        self._show_name()

    def remember(self):
        try:
            self.presets.remember(self.name, self.view)
        except OSError:
            pass                                  # (closing the window must not depend on it)


class PresetDialog(tk.Toplevel):
    '''See the module notes.'''

    def __init__(self, parent, bar):
        super().__init__(parent)
        self.bar = bar
        self.title('Manage presets')
        self.transient(parent.winfo_toplevel())
        self.resizable(False, False)
        box = ttk.Frame(self, padding=12)
        box.pack(fill='both', expand=True)
        ttk.Label(box, text='Your presets. The built-in ones always stay.\nTo change one: choose it in the View list, set the '
                            'view,\nand save it under the same name.', justify='left').grid(row=0, column=0, columnspan=3, sticky='w')
        self.list = tk.Listbox(box, height=8, width=42, exportselection=False)
        self.list.grid(row=1, column=0, columnspan=3, sticky='ew', pady=8)
        self.list.bind('<<ListboxSelect>>', lambda e: self._buttons())
        self.list.bind('<Double-Button-1>', lambda e: self._rename())
        self.rename_button = ttk.Button(box, text='Rename...', command=self._rename)
        self.rename_button.grid(row=2, column=0, sticky='w')
        self.delete_button = ttk.Button(box, text='Delete', command=self._delete)
        self.delete_button.grid(row=2, column=1, sticky='w', padx=6)
        ttk.Button(box, text='Close', command=self.destroy).grid(row=2, column=2, sticky='e')
        box.columnconfigure(2, weight=1)
        self.bind('<Escape>', lambda e: self.destroy())
        self._fill()
        self.geometry('+%d+%d' % (max(parent.winfo_rootx() - 120, 0), parent.winfo_rooty() + 40))
        self.grab_set()
        self.list.focus_set()

    def _fill(self, choose=None):
        names = sorted(self.bar.presets.own, key=str.lower)
        self.list.delete(0, 'end')
        self.list.insert('end', *names)
        if choose in names:
            self.list.selection_set(names.index(choose))
        self._buttons()

    def _chosen(self):
        at = self.list.curselection()
        return self.list.get(at[0]) if at else None

    def _buttons(self):
        for button in (self.rename_button, self.delete_button):
            button.state(['!disabled'] if self._chosen() else ['disabled'])

    def _rename(self):
        old = self._chosen()
        if old is None:
            return
        new = simpledialog.askstring('Rename preset', 'New name:', initialvalue=old, parent=self)
        if new is not None:
            self._fill(self.bar.rename(old, new) or old)

    def _delete(self):
        name = self._chosen()
        if name is not None and messagebox.askyesno('Delete preset', 'Delete the preset "%s"?' % name, parent=self):
            self.bar.delete(name)
            self._fill()

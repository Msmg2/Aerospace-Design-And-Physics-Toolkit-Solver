'''
The Console sub-tab of the Results in the new look (Docs/Results_Redesign_Plan.md, phase 1): the text log of one
analysis, in place of the console under the plots of every tab (the Classic look keeps that one). It shows the log of
the result tab looked at last; the list at its top picks another one. Find looks for a text, Copy puts the whole log
on the clipboard.

ConsoleTab(parent, sources)
    sources()            {title: result tab}: the tabs whose logs it can show (each keeps its log in .text)
    .follow(title)       the result tab looked at last
    .show()              read the log of the chosen tab again (after a Calculate)
'''
import tkinter as tk
from tkinter import ttk

from GUI_Common import text_box


class ConsoleTab(ttk.Frame):
    '''See the module notes.'''

    TITLE = 'Console'

    def __init__(self, parent, sources):
        super().__init__(parent, padding=6)
        self.sources = sources
        self.columnconfigure(0, weight=1)
        self.rowconfigure(1, weight=1)
        row = ttk.Frame(self)
        row.grid(row=0, column=0, sticky='ew', pady=(0, 4))
        ttk.Label(row, text='Log of').pack(side='left')
        self.choice = tk.StringVar()
        self.box = ttk.Combobox(row, textvariable=self.choice, state='readonly', width=24,
                                postcommand=lambda: self.box.configure(values=list(self.sources())))
        self.box.pack(side='left', padx=(6, 18))
        self.box.bind('<<ComboboxSelected>>', lambda e: self.show())
        ttk.Label(row, text='Find').pack(side='left')
        self.query = tk.StringVar()
        entry = ttk.Entry(row, textvariable=self.query, width=24)
        entry.pack(side='left', padx=(6, 4))
        entry.bind('<Return>', lambda e: self.find())
        ttk.Button(row, text='Next', command=self.find).pack(side='left')
        ttk.Button(row, text='Copy', command=self.copy).pack(side='left', padx=(18, 0))
        self.found = ttk.Label(row, text='', foreground='gray')
        self.found.pack(side='left', padx=(12, 0))
        frame, self.text = text_box(self, height=20)
        frame.grid(row=1, column=0, sticky='nsew')
        self.text.tag_configure('found', background='#ffe08a')
        self.text.configure(state='disabled')

    def follow(self, title):
        if title in self.sources() and title != self.choice.get():
            self.choice.set(title)
            self.show()

    def show(self):
        tab = self.sources().get(self.choice.get())
        log = tab.text.get('1.0', 'end-1c') if tab is not None else ''
        self.text.configure(state='normal')
        self.text.delete('1.0', 'end')
        self.text.insert('1.0', log or '(no log: press Calculate)')
        self.text.configure(state='disabled')
        self.found.configure(text='')

    def find(self):
        '''the next place of the text, from the one found last (or the top)'''
        what = self.query.get()
        self.text.tag_remove('found', '1.0', 'end')
        if not what:
            return
        start = self.text.index('found_end') if 'found_end' in self.text.mark_names() else '1.0'
        at = self.text.search(what, start, nocase=True, stopindex='end') or self.text.search(what, '1.0', nocase=True, stopindex='end')
        if not at:
            self.found.configure(text='not found')
            return
        end = '%s+%dc' % (at, len(what))
        self.text.tag_add('found', at, end)
        self.text.mark_set('found_end', end)
        self.text.see(at)
        self.found.configure(text='line %s' % at.split('.')[0])

    def copy(self):
        self.clipboard_clear()
        self.clipboard_append(self.text.get('1.0', 'end-1c'))
        self.found.configure(text='copied')

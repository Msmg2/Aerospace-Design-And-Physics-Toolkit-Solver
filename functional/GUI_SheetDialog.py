'''
Design files and parameter sheets in the window (Docs/Parameter_Sheet_Plan.md, Stage 1): what
Load inputs... and Save inputs... of both modes, and the Design mode's "A saved design file...",
use to pick, read and write a file. A .json file is a design file as before; a .csv file is a
parameter sheet (Design/ParameterSheet.py).

ask_open(parent)        the path of a design file or a sheet to read ('' after Cancel)
ask_save(parent)        the path to write to, its extension from the file type chosen
read(path)              (design file, notes); OSError, ValueError (a sheet's SheetError lists
                        every problem)
write(data, path)       a design file to .json or .csv
cannot_read(parent, title, path, err)   the message after a failed read: a sheet's problems in
                        a list window, anything else in a message box
show_list(parent, title, heading, lines, error)  a window with a list that can be copied
show_read(parent, title, path, data, notes)   after a read: the notes, and the values worked out from a spec part
                        with the rule of each (ParameterSheet.estimates); report_lines gives the same text
save_blank(parent)      writes a blank sheet (the spec rows without values) where the user picks
examples()              {menu label: path} of the example sheets in Library/sheets
'''
import os
import json
import tkinter as tk
from tkinter import ttk, messagebox, filedialog

import Main

OPEN_TYPES = [('ADAPTS design or parameter sheet', '*.json *.csv'), ('ADAPTS design (JSON)', '*.json'),
              ('Parameter sheet (CSV)', '*.csv'), ('All files', '*.*')]
SAVE_TYPES = [('ADAPTS design (JSON)', '*.json'), ('Parameter sheet (CSV)', '*.csv')]
EXAMPLE_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'Library', 'sheets')


def ask_open(parent=None, title=None):
    return filedialog.askopenfilename(parent=parent, title=title or 'Load inputs', filetypes=OPEN_TYPES)


def ask_save(parent=None, title=None):
    '''the path to save to; without an extension it gets that of the file type chosen'''
    chosen = tk.StringVar(parent, value=SAVE_TYPES[0][0])
    path = filedialog.asksaveasfilename(parent=parent, title=title or 'Save inputs', filetypes=SAVE_TYPES,
                                        defaultextension='', typevariable=chosen)
    if not path:
        return ''
    if os.path.splitext(path)[1].lower() not in ('.json', '.csv'):
        path += '.csv' if chosen.get() == SAVE_TYPES[1][0] else '.json'
    return path


def is_sheet(path):
    return os.path.splitext(path)[1].lower() == '.csv'


def read(path):
    '''(design file, notes) of a .json design file or a .csv sheet'''
    notes = []
    data = Main.read_design(path, notes)
    return data, notes


def write(data, path):
    '''write a design file as .json, or as a parameter sheet when the path ends in .csv'''
    if is_sheet(path):
        Main.write_sheet(data, path)
        return
    text = json.dumps(data, indent=1)             # first, so a failure leaves no half-written file
    with open(path, 'w', encoding='utf-8') as f:
        f.write(text)


def cannot_read(parent, title, path, err):
    '''the message after a read that failed'''
    problems = getattr(err, 'problems', None)
    if problems:
        show_list(parent, title, 'Nothing was loaded: the sheet has %d problem%s. Correct them and load it again.'
                  % (len(problems), '' if len(problems) == 1 else 's'), [path, ''] + str(err).split('\n'), error=True)
        return
    what = ('entry %s is missing' % err) if isinstance(err, KeyError) else str(err)
    messagebox.showerror(title, '%s\n\n%s' % (path, what), parent=parent)


WAIT = True          # show_list waits until its window is closed (Validation.py sets False)


def show_list(parent, title, heading, lines, error=False):
    '''a window with a heading and a list (selectable, with a Copy button); waits until it is closed (WAIT)'''
    win = tk.Toplevel(parent)
    win.title(title)
    win.transient(parent)
    win.columnconfigure(0, weight=1)
    win.rowconfigure(1, weight=1)
    ttk.Label(win, text=heading, wraplength=760, foreground='crimson' if error else '',
              font=('Segoe UI', 10, 'bold')).grid(row=0, column=0, columnspan=2, sticky='w', padx=12, pady=(10, 6))
    text = tk.Text(win, width=110, height=min(28, max(6, len(lines) + 1)), wrap='word', font=('Consolas', 10),
                   relief='flat', borderwidth=0, padx=6, pady=4)
    bar = ttk.Scrollbar(win, orient='vertical', command=text.yview)
    text.configure(yscrollcommand=bar.set)
    text.insert('1.0', '\n'.join(lines))
    text.configure(state='disabled')
    text.grid(row=1, column=0, sticky='nsew', padx=(12, 0))
    bar.grid(row=1, column=1, sticky='ns', padx=(0, 12))
    buttons = ttk.Frame(win)
    buttons.grid(row=2, column=0, columnspan=2, sticky='e', padx=12, pady=10)

    def copy():
        win.clipboard_clear()
        win.clipboard_append('\n'.join(lines))
    ttk.Button(buttons, text='Copy', command=copy).pack(side='left')
    ok = ttk.Button(buttons, text='OK', command=win.destroy)
    ok.pack(side='left', padx=(6, 0))
    win.bind('<Escape>', lambda e: win.destroy())
    win.bind('<Return>', lambda e: win.destroy())
    ok.focus_set()
    if WAIT:
        try:
            win.grab_set()
        except tk.TclError:
            pass
        parent.wait_window(win)
    return win


def show_notes(parent, title, path, notes):
    '''the notes of a sheet that was read (nothing when there are none)'''
    if notes:
        show_list(parent, title, 'Loaded. %d note%s on how the sheet was read:' % (len(notes), '' if len(notes) == 1 else 's'),
                  [path, ''] + list(notes))


def report_lines(path, data, notes):
    '''(heading, lines) of what reading a file gave: its notes, and the values worked out from a spec part'''
    import ParameterSheet as PS
    found = PS.estimates(data) if data.get('estimated') else []
    lines = [path, '']
    if notes:
        lines += ['Notes:'] + ['  ' + n for n in notes] + ['']
    if found:
        lines += ['Worked out from the spec part (the rule of each after the colon):'] + ['  ' + f for f in found]
        heading = ('Loaded. The values below were worked out from the spec part; they stay marked estimated in a sheet '
                   'saved from here until they are changed.%s' % (' Read the notes first.' if notes else ''))
    else:
        heading = 'Loaded. %d note%s on how the sheet was read:' % (len(notes), '' if len(notes) == 1 else 's')
    return heading, lines


def show_read(parent, title, path, data, notes):
    '''the notes and the estimates of a file that was read (nothing when there are neither)'''
    if notes or data.get('estimated'):
        heading, lines = report_lines(path, data, notes)
        show_list(parent, title, heading, lines)


def save_blank(parent=None, path=None):
    '''Write a blank parameter sheet (the spec rows without values) where the user picks; the path, or '' '''
    import ParameterSheet as PS
    path = path or filedialog.asksaveasfilename(parent=parent, title='Blank parameter sheet', defaultextension='.csv',
                                                filetypes=[SAVE_TYPES[1]], initialfile='My_aircraft.csv')
    if not path:
        return ''
    text = PS.blank_text()
    try:
        with open(path, 'w', encoding='utf-8-sig', newline='') as f:
            f.write(text)
    except OSError as err:
        messagebox.showerror('Blank parameter sheet', 'Nothing was written to\n%s\n\n%s' % (path, err), parent=parent)
        return ''
    return path


def examples():
    '''{menu label: path} of the example parameter sheets (Library/sheets/*.csv)'''
    if not os.path.isdir(EXAMPLE_DIR):
        return {}
    out = {}
    for name in sorted(os.listdir(EXAMPLE_DIR)):
        if name.lower().endswith('.csv'):
            out['%s (example sheet)' % os.path.splitext(name)[0].replace('_', ' ')] = os.path.join(EXAMPLE_DIR, name)
    return out

'''
The summary of a result tab as a list beside the plots, one value per line, instead of the bold lines above them.
The tabs write their summary as one text for both; here it is taken apart.

blocks(text)               [(heading, [(name, value), ...]), ...]; heading and name may be ''. The marks the summaries
                           are written with:
                               a new line, or  |          a new block
                               two spaces or more, or  ;  a new entry
                               a comma                    a new entry too, when every piece has a number (not in a place
                                                          such as "at x = 1, y = 2")
                               text:  at the start        the heading of the block
                               name = 1.2, name: 1.2 or name 1.2
                           Nothing in brackets is taken apart, and neither is a sentence. No text is lost.
SummaryList(parent)        the list; .show(text)
'''
import re
import tkinter as tk
import tkinter.font as tkfont
from tkinter import ttk

NUMBER = re.compile(r'[+\-−×]?\d[\d.]*(e[+\-]?\d+)?[°%]?$')


def _cut(text, mark, once=False):
    '''text cut at every match of mark (a pattern) outside brackets; once: at the first one only'''
    out, start, depth, i = [], 0, 0, 0
    while i < len(text):
        depth += (text[i] in '([') - (text[i] in ')]')
        m = mark.match(text, i) if depth == 0 else None
        if m:
            out.append(text[start:i])
            start = i = m.end()
            if once:
                break
        else:
            i += 1
    return out + [text[start:]]


ENTRY, COMMA, COLON, EQUALS = (re.compile(p) for p in (r'\s{2,}|;\s', r',\s', r':\s', r'\s(=\s|(?=≈\s))'))


def _entries(part):
    '''at the commas, when every piece has a number'''
    pieces = _cut(part, COMMA)
    place = len(pieces) > 1 and re.search(r'\bat \S+ = ', pieces[0]) and ' = ' in pieces[1]
    return pieces if all(re.search(r'\d', p) for p in pieces) and not place else [part]


def _pair(entry):
    '''(name, value) of one entry'''
    for mark in (COLON, EQUALS):
        cut = _cut(entry, mark, once=True)
        if len(cut) == 2 and cut[0] and not re.search(r'\s[+\-]?\d', cut[0]):
            return cut[0], cut[1]
    words = _cut(entry, re.compile(r'\s'))
    for i, word in enumerate(words):              # name 1.2 unit
        if NUMBER.match(word):
            return ' '.join(words[:i]), ' '.join(words[i:])
    return '', entry


def _sentence(text):
    return bool(re.search(r'[a-z)]\.(\s|$)', text))


def _block(text):
    '''one block, or two when a later part has a heading of its own'''
    if _sentence(text):
        return [('', [('', text)])]
    parts = [p.strip() for p in _cut(text, ENTRY) if p.strip()]
    heading, rest = '', parts
    ends = next((i for i, p in enumerate(parts) if p.endswith(':')), None)
    first = _cut(parts[0], COLON, once=True)
    if ends is not None:                          # "wing, Lifting line:   S = ..."
        heading, rest = ', '.join(parts[:ends + 1])[:-1], parts[ends + 1:]
    elif len(first) == 2 and not re.match(r'[+\-]?\d', first[1]) and (len(parts) > 1 or len(_entries(first[1])) > 1):
        heading, rest = first[0], [first[1]] + parts[1:]
    elif len(parts) > 1 and not re.search(r'\d', parts[0]):        # "FEASIBLE   23.0 min, ..."
        heading, rest = parts[0], parts[1:]
    out = [(heading, [])]
    for part in rest:
        own = _cut(part, COLON, once=True)
        if len(own) == 2 and len(_entries(own[1])) >= 3:
            out.append((own[0], [_pair(e) for e in _entries(own[1])]))
        elif len(own) == 2:
            out[-1][1].append((own[0], own[1]))
        else:
            out[-1][1].extend(_pair(e) for e in _entries(part))
    return out


def blocks(text):
    '''See the module notes.'''
    out = []
    for line in text.split('\n'):
        found = []
        for piece in re.split(r'\s+\|\s+', line.strip()):
            for heading, entries in _block(piece.strip()) if piece.strip() else ():
                if found and not heading and not found[-1][0]:
                    found[-1][1].extend(entries)  # (blocks without a heading beside each other: one)
                else:
                    found.append((heading, entries))
        out += found
    return out


class SummaryList(ttk.Frame):
    '''See the module notes.'''

    FONT = ('Segoe UI', 10)

    def __init__(self, parent):
        super().__init__(parent, padding=(0, 0, 4, 0))
        self.columnconfigure(0, weight=1)
        self.rowconfigure(0, weight=1)
        ground = ttk.Style(self).lookup('TFrame', 'background') or 'SystemButtonFace'
        self.box = tk.Text(self, wrap='word', font=self.FONT, width=20, height=5, relief='flat', borderwidth=0, background=ground,
                           highlightthickness=0, padx=6, pady=2, cursor='arrow', state='disabled')
        self.box.grid(row=0, column=0, sticky='nsew')
        self.bar = ttk.Scrollbar(self, orient='vertical', command=self.box.yview)
        self.columnconfigure(1, minsize=self.bar.winfo_reqwidth())       # (its room stays, so that the text does not jump)
        self.box.configure(yscrollcommand=self._scrolled)
        self.font = tkfont.Font(self, font=self.FONT)
        self.box.tag_configure('heading', font=self.FONT + ('bold',), spacing1=10, spacing3=2)
        self.box.tag_configure('gap', spacing1=8)
        self.box.tag_configure('name', foreground='#555555')
        self._text, self._width = '', 0
        self.box.bind('<Configure>', lambda e: self._resized(e.width))

    def _scrolled(self, first, last):
        self.bar.set(first, last)
        if float(first) <= 0.0 and float(last) >= 1.0:
            self.bar.grid_forget()
        else:
            self.bar.grid(row=0, column=1, sticky='ns')

    def _resized(self, width):
        if width != self._width:
            self._width = width
            self._write()

    def show(self, text):
        if text != self._text:
            self._text = text
            self._write()

    def _write(self):
        '''names in a column as wide as the longest that fits in half of the list; a longer one has its value on the next line'''
        found, box, half = blocks(self._text), self.box, max(0.5 * (self._width or 200), 60)
        widths = [self.font.measure(n) for _, entries in found for n, _ in entries if n]
        column = int(max([w for w in widths if w <= half] or [0.3 * half])) + 14
        box.configure(state='normal', tabs=(column,))
        box.delete('1.0', 'end')
        box.tag_configure('entry', lmargin2=column, spacing3=1)
        box.tag_configure('alone', lmargin2=12, spacing3=1)
        for i, (heading, entries) in enumerate(found):
            if heading:
                box.insert('end', heading + '\n', ('heading',))
            for j, (name, value) in enumerate(entries):
                gap = ('gap',) if i and j == 0 and not heading else ()
                if not name:
                    box.insert('end', value + '\n', ('alone',) + gap)
                    continue
                far = self.font.measure(name) > half
                box.insert('end', name + ('\n' if far else ''), ('name', 'entry') + gap)
                box.insert('end', '\t' + value + '\n', ('entry',) + (() if far else gap))
        box.configure(state='disabled')

'''
What the ADAPTS window shows, and the presets of it. Only the data: the menu is in GUI_ViewBar.py, and the
window puts a view into effect in GUI_AIHELPHELPME.App.apply_view.

A view is a dict of what is switched OFF, so that anything added to the program later is shown:
    hidden   keys of RESULT_PARTS and PANELS, and tabs as tab_key(title)
    plots    {view of a result tab: names of its plots}, e.g. {'Stability / Wing-borne / Static': ['Lift']}; a tab
             that hides some plots at first (ResultTab.DEFAULT_OFF) does so while its view has no list here, and an
             empty list shows every plot of it (phase 2)
of where things are:
    summary  a key of SUMMARY_AT (the Classic look; the new look has the summary in its left column)
    layout   where the dividers stand, as shares (DIVIDERS)
and of how the result tabs look (Docs/Results_Redesign_Plan.md, phase 1):
    look     a key of LOOKS: 'new' (the left column, the cursor, the Console tab) or 'classic' (as before)
    text     a key of TEXT_SIZES, for every plot
    styles   {curve key: dict(color='#rrggbb', ls=a key of LINE_STYLES, lw=width)}: the user's own colour, line style
             and width of a curve (the new look); a curve key is 'view of the tab|plot|curve' (GUI_Style.key)
    shades   {family key: strength from 0 to 1}: how far the shades of a family of curves go towards white

RESULT_PARTS, PANELS       {key: label in the menu}: the parts of every result tab, and the panels beside the inputs
CLASSIC_ONLY, NEW_ONLY     the parts that a look does not have (the menu greys them out)
SUMMARY_AT                 {key: label in the menu}: above the plots as lines, or beside them as a list (GUI_Summary.py)
LOOKS, TEXT_SIZES          {key: label in the menu}; TEXT_SIZES: {key: (label, factor on every text)}
LINE_STYLES                {matplotlib line style: name}
DIVIDERS                   {key: share at the start}
BUILT_IN                   {name: view}: the presets that are always there; 'Classic' is the window as it was
complete(view)             a full copy; entries that cannot be used are left out (a view saved before the new look
                           opens in it)
same(a, b)                 whether two views show the same
Presets(path)              the built-in presets, the user's own ones and the view used last, kept in the personal
                           library (VIEWS_FILE)
'''
import copy
import json
import os
import re

RESULT_PARTS = {'summary': 'Summary', 'controls': 'View controls', 'hints': 'Hint texts', 'plots': 'Plots',
                'toolbar': 'Plot toolbar', 'console': 'Console (text log)', 'column': 'Left column',
                'cursor': 'Cursor and its table'}
CLASSIC_ONLY, NEW_ONLY = ('summary_place',), ('column', 'cursor')
PANELS = {'view3d': '3D view', 'preview': '2D preview', 'design_preview': 'Preview of the Design mode'}
SUMMARY_AT = {'top': 'Above the plots', 'left': 'To the left of the plots', 'right': 'To the right of the plots'}
LOOKS = {'new': 'New: left column, cursor, Console tab', 'classic': 'Classic: as before'}
TEXT_SIZES = {'small': ('Small', 0.85), 'normal': ('Normal', 1.0), 'large': ('Large', 1.3)}
LINE_STYLES = {'-': 'solid', '--': 'dashed', ':': 'dotted', '-.': 'dash-dot'}
# console: the plots against the console, in every result tab; summary: the summary beside them, of the width;
# column: the left column of the new look against the rest, of the width; inputs_height: the inputs against the
# 3D view; inputs_width: both against the 2D preview; steps_width: the steps of the Design mode against its preview
DIVIDERS = {'console': 0.72, 'summary': 0.20, 'column': 0.17, 'inputs_height': 0.58, 'inputs_width': 0.60,
            'steps_width': 0.60}
LIMITS = (0.05, 0.95)                             # of a divider
WIDTHS = (0.3, 8.0)                               # of a line, in the user's styles [points]
VIEWS_FILE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'Library', 'views.json')
_COLOUR = re.compile(r'#[0-9a-fA-F]{6}$')


def tab_key(title):
    return 'tab:' + title


def _number(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and x == x


def _style(found):
    '''the usable part of one curve's style (None: nothing usable)'''
    if not isinstance(found, dict):
        return None
    out = {}
    if isinstance(found.get('color'), str) and _COLOUR.match(found['color']):
        out['color'] = found['color'].lower()
    if found.get('ls') in LINE_STYLES:
        out['ls'] = found['ls']
    if _number(found.get('lw')) and WIDTHS[0] <= found['lw'] <= WIDTHS[1]:
        out['lw'] = round(float(found['lw']), 2)
    return out or None


def complete(view=None):
    '''See the module notes. view may come from a file edited by hand.'''
    view = view if isinstance(view, dict) else {}
    hidden, plots, layout, styles, shades = (view.get(k) for k in ('hidden', 'plots', 'layout', 'styles', 'shades'))

    def names(found):
        return sorted({n for n in found if isinstance(n, str)}) if isinstance(found, (list, tuple, set)) else []
    out = dict(hidden=names(hidden), plots={}, summary='top', layout=dict(DIVIDERS), look='new', text='normal',
               styles={}, shades={})
    if isinstance(view.get('summary'), str) and view['summary'] in SUMMARY_AT:
        out['summary'] = view['summary']
    for key, table in (('look', LOOKS), ('text', TEXT_SIZES)):
        if isinstance(view.get(key), str) and view[key] in table:
            out[key] = view[key]
    for place, off in (plots.items() if isinstance(plots, dict) else ()):
        # (an empty list too: every plot of a tab that hides some at first is shown; not one of names that cannot be used)
        if isinstance(place, str) and isinstance(off, (list, tuple, set)) and (names(off) or not off):
            out['plots'][place] = names(off)
    for key, share in (layout.items() if isinstance(layout, dict) else ()):
        if key in DIVIDERS and _number(share) and LIMITS[0] <= share <= LIMITS[1]:
            out['layout'][key] = round(float(share), 3)
    for key, found in (styles.items() if isinstance(styles, dict) else ()):
        if isinstance(key, str) and _style(found):
            out['styles'][key] = _style(found)
    for key, strength in (shades.items() if isinstance(shades, dict) else ()):
        if isinstance(key, str) and _number(strength) and 0.0 <= strength <= 1.0:
            out['shades'][key] = round(float(strength), 3)
    return out


def same(a, b):
    '''dividers within 1 % of the window count as the same'''
    a, b = complete(a), complete(b)
    return (all(a[k] == b[k] for k in ('hidden', 'plots', 'summary', 'look', 'text', 'styles', 'shades'))
            and all(abs(a['layout'][k] - b['layout'][k]) <= 0.01 for k in DIVIDERS))


BUILT_IN = {
    'Everything': complete(),
    'Plots and summary': complete(dict(hidden=['hints', 'console'])),
    'Plots only': complete(dict(hidden=['summary', 'hints', 'toolbar', 'console', 'column', 'cursor'])),
    'Classic': complete(dict(look='classic')),
}
FIRST = 'Everything'                              # the preset of the very first start


class Presets:
    '''
    See the module notes. The file is read once, here; save, rename, delete and remember write it (OSError when that
    fails). A file that cannot be read is put aside (views.json.unreadable) before a new one is written.
    '''

    def __init__(self, path=None):
        self.path, self.own, self._unreadable = path or VIEWS_FILE, {}, False
        self.last = FIRST, copy.deepcopy(BUILT_IN[FIRST])
        try:
            with open(self.path, encoding='utf-8') as f:
                data = json.load(f)
            presets, last = data.get('presets') or {}, data.get('last') or {}
            self.own = {name: complete(view) for name, view in presets.items() if name not in BUILT_IN}
            if last:
                name = last.get('name')
                self.last = (name if name in self.names() else None), complete(last.get('view'))
        except FileNotFoundError:
            pass
        except (OSError, ValueError, AttributeError):
            self._unreadable = True

    def names(self):
        return list(BUILT_IN) + sorted(self.own, key=str.lower)

    def get(self, name):
        '''a copy of a preset; None when there is none of this name'''
        view = BUILT_IN.get(name) or self.own.get(name)
        return copy.deepcopy(view)

    def _write(self, own, last):
        '''the file first: when it cannot be written nothing changes here either'''
        text = json.dumps(dict(presets=own, last=dict(name=last[0], view=last[1])), indent=1, ensure_ascii=False)
        os.makedirs(os.path.dirname(self.path), exist_ok=True)
        if self._unreadable and os.path.isfile(self.path):
            os.replace(self.path, self.path + '.unreadable')
        with open(self.path, 'w', encoding='utf-8') as f:
            f.write(text)
        self.own, self.last, self._unreadable = own, last, False

    def _new_name(self, name):
        name = (name or '').strip()
        if not name:
            raise ValueError('The preset needs a name')
        if name in BUILT_IN:
            raise ValueError('"%s" is a built-in preset: choose another name' % name)
        return name

    def save(self, name, view):
        '''a new preset, or a new view for the one of this name; its name'''
        name = self._new_name(name)
        self._write(dict(self.own, **{name: complete(view)}), self.last)
        return name

    def rename(self, old, new):
        new = self._new_name(new)
        if new != old and new in self.own:
            raise ValueError('There is already a preset "%s"' % new)
        last = (new, self.last[1]) if self.last[0] == old else self.last
        self._write({new if name == old else name: view for name, view in self.own.items()}, last)
        return new

    def delete(self, name):
        last = (None, self.last[1]) if self.last[0] == name else self.last
        self._write({n: view for n, view in self.own.items() if n != name}, last)

    def remember(self, name, view):
        '''the view the window opens with next time, and the preset it came from'''
        self._write(self.own, (name, complete(view)))

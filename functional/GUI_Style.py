'''
Colours, line styles and text size of the plots of the result tabs (Docs/Results_Redesign_Plan.md, phase 1). The new
look changes the colours of matplotlib's own cycle into a palette that colour-blind readers can tell apart, colours a
family of curves of one quantity in shades of one colour, and applies the user's own colour, line style and width of a
curve; the Classic look keeps the colours the tabs draw with. The text size holds in both. No Tk in here.

PALETTE                         ten colours (Okabe and Ito, with four more), in place of matplotlib's ten
remap(fig)                      every colour of matplotlib's cycle (C0 to C9, the tab: colours) on the figure becomes
                                the one of PALETTE in its place; other colours (black, grey, crimson, ...) stay
shades(colour, n, strength)     n shades of one colour from light to full: a family, darker = more. strength 0: all
                                the same; 1: the first is 80 % of the way to white
scale_text(fig, factor)         every text and tick label of the figure at factor times the size it was made with; then
                                fit_titles, and again whenever the figure changes size
fit_titles(fig)                 a plot title wider than its plot is made smaller until it fits, down to TITLE_LEAST of
                                its size (a long title at Large text would run into the next one)
key(place, plot, curve)        the key of a curve, or of a family, in the styles of a view (GUI_View.py)
curve_name(line)                the name of a curve: its label, or 'line n' in its plot when it has none
restyle(line, style)            the user's colour, line style and width of one curve
'''
import matplotlib
from matplotlib.collections import Collection
from matplotlib.colors import TABLEAU_COLORS, to_rgb, to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.text import Text

PALETTE = ('#0072b2', '#e69f00', '#009e73', '#d55e00', '#aa4499', '#8c6d31', '#cc79a7', '#7f7f7f', '#999933', '#56b4e9')
DEFAULT_SHADE = 0.7                               # strength of a family's shades until the user sets one
TITLE_LEAST = 0.7                                 # fit_titles makes a title no smaller than this share of its size
_OLD = [tuple(round(c, 3) for c in to_rgb(h)) for h in TABLEAU_COLORS.values()]      # (matplotlib's cycle, in order)
_NEW = dict(zip(_OLD, (to_rgb(h) for h in PALETTE)))


def _new(colour):
    '''the palette's colour in place of one of the cycle, with the alpha it had (None: not one of the cycle)'''
    try:
        rgba = to_rgba(colour)
    except (ValueError, TypeError):
        return None
    rgb = _NEW.get(tuple(round(c, 3) for c in rgba[:3]))
    return None if rgb is None else rgb + (rgba[3],)


def _arrays(found):
    '''colours of a collection, each changed when it is one of the cycle (None: none was)'''
    out, changed = [], False
    for c in found:
        new = _new(tuple(c))
        out.append(new if new is not None else tuple(c))
        changed = changed or new is not None
    return out if changed else None


def remap(fig):
    '''See the module notes.'''
    for a in fig.findobj(lambda a: isinstance(a, (Line2D, Patch, Collection))):
        if isinstance(a, Line2D):
            for get, put in ((a.get_color, a.set_color), (a.get_markerfacecolor, a.set_markerfacecolor),
                             (a.get_markeredgecolor, a.set_markeredgecolor)):
                new = _new(get())
                if new is not None:
                    put(new)
        elif isinstance(a, Patch):
            for get, put in ((a.get_facecolor, a.set_facecolor), (a.get_edgecolor, a.set_edgecolor)):
                new = _new(get())
                if new is not None:
                    put(new)
        else:
            for get, put in ((a.get_facecolor, a.set_facecolor), (a.get_edgecolor, a.set_edgecolor)):
                found = get()
                new = _arrays(found) if len(found) else None
                if new is not None:
                    put(new)


def shades(colour, n, strength=DEFAULT_SHADE):
    '''See the module notes.'''
    rgb = to_rgb(colour)
    out = []
    for i in range(n):
        towards_white = strength * 0.8 * (1.0 - i / (n - 1)) if n > 1 else 0.0
        out.append(tuple(c + (1.0 - c) * towards_white for c in rgb))
    return out


def _base(text):
    '''the size a text was made with (kept on the text, so that a second scaling does not grow it again)'''
    if not hasattr(text, '_adapts_size'):
        text._adapts_size = text.get_fontsize()
    return text._adapts_size


def scale_text(fig, factor):
    '''See the module notes. Nothing is changed at factor 1 on a figure that was never scaled.'''
    texts = fig.findobj(lambda a: isinstance(a, Text))
    if factor == 1.0 and not any(hasattr(t, '_adapts_size') for t in texts):
        return
    for ax in fig.axes:                           # (the tick labels made later, when the plot is zoomed, too)
        for axis, labels in ((ax.xaxis, ax.get_xticklabels()), (ax.yaxis, ax.get_yticklabels())):
            if labels:
                axis.set_tick_params(labelsize=_base(labels[0]) * factor)
    for t in fig.findobj(lambda a: isinstance(a, Text)):
        t.set_fontsize(_base(t) * factor)
    for ax in fig.axes:
        for t in _titles(ax):
            t._adapts_full = t.get_fontsize()
    fit_titles(fig)
    if not getattr(fig, '_adapts_fits', False):   # (again when the window, and with it the figure, changes size)
        fig._adapts_fits = True
        fig.canvas.mpl_connect('resize_event', lambda event: fit_titles(fig))


def _titles(ax):
    return [t for t in (ax.title, getattr(ax, '_left_title', None), getattr(ax, '_right_title', None)) if t is not None and t.get_text()]


def fit_titles(fig):
    '''See the module notes.'''
    get = getattr(fig.canvas, 'get_renderer', None)
    if get is None:
        return
    renderer = get()
    for ax in fig.axes:
        if not ax.get_visible():
            continue
        room = ax.get_window_extent(renderer).width
        for t in _titles(ax):
            full = getattr(t, '_adapts_full', None)
            if full is None:
                continue
            t.set_fontsize(full)
            wide = t.get_window_extent(renderer).width
            if room > 0 and wide > room:
                t.set_fontsize(max(TITLE_LEAST * full, full * room / wide))


def key(place, plot, curve):
    '''See the module notes.'''
    return '%s|%s|%s' % (place, plot, curve)


def curve_name(line):
    '''See the module notes.'''
    label = line.get_label() or ''
    if label and not label.startswith('_'):
        return label
    ax = line.axes
    return 'line %d' % (ax.get_lines().index(line) + 1) if ax is not None and line in ax.get_lines() else 'line'


def restyle(line, style):
    '''See the module notes.'''
    if not style:
        return
    if 'color' in style:
        line.set_color(style['color'])
        if line.get_marker() not in (None, 'None', '', ' '):
            line.set_markerfacecolor(style['color'])
    if 'ls' in style:
        line.set_linestyle(style['ls'])
    if 'lw' in style:
        line.set_linewidth(style['lw'])


def cycle():
    '''matplotlib's colour cycle as PALETTE (for the plots a tab makes in the new look)'''
    return matplotlib.cycler(color=list(PALETTE))

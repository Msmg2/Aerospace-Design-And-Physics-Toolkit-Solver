'''
Names at the ends of the curves of a plot instead of its legend box, the way the Fan Plotter of the EDF course writes
them (Docs/Results_Redesign_Plan.md, phase 1): each name beside the last point of its curve that is in view, in the
colour of the curve, the names pushed apart where they would overlap. No Tk in here.

curves(ax)                 the curves of a plot whose names can go at their ends: lines in data coordinates, with a
                           line style, a name in the legend, and two points or more in view (not a line across the
                           plot such as axvline, not markers only)
name_ends(ax, most=6)      replaces the legend of a plot by names at the curve ends (on a second y axis, whose numbers
                           are on the right, the names stand to the left of the ends); what has no end to name (bars,
                           markers, lines across the plot) stays in a smaller legend. A plot without a legend, or with
                           more than most curves, is left as it is. Returns the names (matplotlib annotations; each
                           knows its curve as .curve)
place(ends, gap)           heights in [0, 1] for names wanted at the heights ends, at least gap apart where they can be
'''
import numpy as np

SIZE = 8.0                                        # of a name [points], at least (the legend's size + 1 when larger)


def _in_view(ax, line):
    '''(x, y) of the last finite point of a line inside the plot, or None'''
    x = np.asarray(line.get_xdata(), dtype=float)
    y = np.asarray(line.get_ydata(), dtype=float)
    if x.shape != y.shape or len(x) < 2:
        return None
    (x0, x1), (y0, y1) = sorted(ax.get_xlim()), sorted(ax.get_ylim())
    inside = np.isfinite(x) & np.isfinite(y) & (x >= x0) & (x <= x1) & (y >= y0) & (y <= y1)
    if inside.sum() < 2:
        return None
    i = np.flatnonzero(inside)[-1]
    return float(x[i]), float(y[i])


def curves(ax):
    '''See the module notes.'''
    legend = ax.get_legend()
    if legend is None:
        return []
    names = {t.get_text() for t in legend.get_texts()}
    out = []
    for line in ax.get_lines():
        label = line.get_label() or ''
        if (label in names and not label.startswith('_') and line.get_visible() and line.get_transform() is ax.transData
                and line.get_linestyle() not in ('None', '', ' ') and _in_view(ax, line) is not None):
            out.append(line)
    return out


def place(ends, gap):
    '''See the module notes. ends: wanted heights in [0, 1], in any order; the heights in the same order.'''
    order = sorted(range(len(ends)), key=lambda i: ends[i])
    y = [min(max(ends[i], 0.0), 1.0) for i in order]
    for k in range(1, len(y)):
        y[k] = max(y[k], y[k - 1] + gap)
    if y and y[-1] > 1.0:                         # (pushed out of the top: push down from there)
        y[-1] = 1.0
        for k in range(len(y) - 2, -1, -1):
            y[k] = min(y[k], y[k + 1] - gap)
    out = [0.0] * len(ends)
    for k, i in enumerate(order):
        out[i] = y[k]
    return out


def name_ends(ax, most=6):
    '''See the module notes.'''
    legend = ax.get_legend()
    if legend is None or getattr(ax, 'name', '') in ('3d', 'polar'):
        return []
    ax.get_xlim()                                 # (the limits of the autoscaled plot, before anything is placed)
    ax.get_ylim()
    named = curves(ax)
    if not named or len(named) > most:
        return []
    texts = legend.get_texts()
    size = max(SIZE, (texts[0].get_fontsize() if texts else SIZE) + 1.0)
    height = max(ax.get_position().height * ax.figure.get_figheight() * 72.0, 40.0)      # of the plot [points]
    to_axes = ax.transAxes.inverted()
    ends = [_in_view(ax, line) for line in named]
    heights = place([float(to_axes.transform(ax.transData.transform(e))[1]) for e in ends], 1.25 * size / height)
    # (a second y axis has its numbers on the right: its names go to the left of the ends, inside the plot)
    right = ax.yaxis.get_label_position() == 'right'
    out = []
    for line, (x, _), y in zip(named, ends, heights):
        text = ax.annotate(line.get_label(), xy=(x, y), xycoords=('data', 'axes fraction'), xytext=(-5 if right else 5, 0),
                           textcoords='offset points', ha='right' if right else 'left', va='center', color=line.get_color(),
                           fontsize=size, annotation_clip=False,
                           bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.8))
        text.curve = line
        out.append(text)
    # what has no end to name stays in a legend of its own
    handles, labels = ax.get_legend_handles_labels()
    rest = [(h, label) for h, label in zip(handles, labels) if h not in named and label in {t.get_text() for t in texts}]
    where, fontsize = getattr(legend, '_loc', 'best'), (texts[0].get_fontsize() if texts else SIZE)
    legend.remove()
    if rest:
        ax.legend([h for h, _ in rest], [label for _, label in rest], loc=where, fontsize=fontsize)
    return out

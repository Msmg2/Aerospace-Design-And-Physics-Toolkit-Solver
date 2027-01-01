'''
The plots of a figure by name, so that some can be hidden while the others grow into their space (no Tk in here).

PlotSet(fig)
    .name(names, axes, same_y)     the plots of the view on the figure; plots with the same name are switched together.
                                   same_y: every plot has the same y ticks, so only the first of a row is labelled
    .follow(ax, leader)            an axes that belongs to a plot: its colour bar, or its second y axis
    .unfollow()                    those of the last redraw are gone
    .clear()                       the figure was cleared
    .names()                       the names, each once, in their order
    .named()                       (axes, name) of every plot and of the axes that follow one
    .arrange(hidden)               hide these plots, place the others; with nothing hidden every plot is where it was made
fit(specs, fig)                    places for the plots that are left: whole rows and columns that became empty go;
                                   when gaps stay, the plots are set in one row, in two from four plots on, and in
                                   rows of at most four from nine plots on
'''
from matplotlib.gridspec import GridSpec
from matplotlib.transforms import Bbox


def fit(specs, fig):
    '''See the module notes. specs: the SubplotSpecs the plots were made at; the new ones, in the same order.'''
    cells = [(s.rowspan.start, s.colspan.start) for s in specs]
    rows, cols = sorted({r for r, _ in cells}), sorted({c for _, c in cells})
    if len(rows) * len(cols) == len(cells) and all(len(s.rowspan) == len(s.colspan) == 1 for s in specs):
        grid = GridSpec(len(rows), len(cols), figure=fig)
        return [grid[rows.index(r), cols.index(c)] for r, c in cells]
    n = len(cells)
    rows = 1 if n <= 3 else 2 if n <= 8 else -(-n // 4)       # (nine plots or more: rows of at most four)
    lines = [n // rows + (1 if r < n % rows else 0) for r in range(rows)]
    grid = GridSpec(len(lines), 1, figure=fig)
    places = []
    for row, count in enumerate(lines):           # (every row has its own columns: fewer plots, wider ones)
        inside = grid[row, 0].subgridspec(1, count)
        places += [inside[0, k] for k in range(count)]
    order = sorted(range(n), key=lambda i: cells[i])
    out = [None] * n
    for place, i in zip(places, order):
        out[i] = place
    return out


def _box(spec, fig):
    '''((left, right), (bottom, top)) of a place, before the room for the labels is taken off'''
    b = spec.get_position(fig)
    return tuple((round(p, 6), round(q, 6)) for p, q in ((b.x0, b.x1), (b.y0, b.y1)))


class PlotSet:
    '''See the module notes.'''

    def __init__(self, fig):
        self.fig = fig
        self.clear()

    def clear(self):
        self._plots, self._followers, self._same_y = [], [], False      # [(name, axes, the place it was made at)]
        self._lent = []                           # the axes that show the label of a hidden plot
        self._off = set()                         # what is hidden now

    def name(self, names, axes, same_y=False):
        self._plots = [(n, ax, ax.get_subplotspec()) for n, ax in zip(names, axes)]
        self._followers, self._same_y = [], same_y

    def follow(self, ax, leader):
        self._followers.append((ax, leader))

    def unfollow(self):
        self._followers = []

    def names(self):
        return list(dict.fromkeys(n for n, _, _ in self._plots))

    def named(self):
        '''[(axes, name)] of the plots, and of the axes that belong to one (its second y axis), under its name'''
        names = {ax: n for n, ax, _ in self._plots}
        return [(ax, n) for n, ax, _ in self._plots] + [(ax, names[lead]) for ax, lead in self._followers if lead in names]

    def arrange(self, hidden=()):
        if not self._plots:
            return
        off = {n for n in self.names() if n in hidden}
        if len(off) == len(self.names()):         # (the names of a view can depend on the design)
            off = set()
        left = [(ax, made) for n, ax, made in self._plots if n not in off]
        places = [made for _, made in left]
        if off:
            places = fit(places, self.fig)
        now = {ax: place for (ax, _), place in zip(left, places)}
        for ax, leader in [(ax, ax) for _, ax, _ in self._plots] + self._followers:
            on = leader in now
            if on and ax.get_subplotspec() is not None:
                ax.set_subplotspec(now[leader])
            elif on and off != self._off:         # a colour bar has no place of its own: start beside the new one of its plot
                p, b = now[leader].get_position(self.fig), ax.get_position(original=True)     # (else the layout takes the gap for a margin)
                ax.set_position(Bbox.from_bounds(p.x1, p.y0, b.width, p.height))
            ax.set_visible(on)
            ax.set_in_layout(on)
            ax.set_navigate(on)
        self._off = off
        for axis in self._lent:
            axis.set_label_text('')
        self._lent = []
        self._label(now)

    def _label(self, now):
        '''plots that share an axis: numbers and label at the lowest of a column and the first of a row, wherever they are now'''
        made = {ax: _box(place, self.fig) for _, ax, place in self._plots}
        now = {ax: _box(place, self.fig) for ax, place in now.items()}
        for ax in now:
            for x, axis, joined, side in ((True, ax.xaxis, ax.get_shared_x_axes().joined, 'labelbottom'),
                                          (False, ax.yaxis, ax.get_shared_y_axes().joined, 'labelleft')):
                shares = [b for b in made if b is not ax and (joined(ax, b) or (self._same_y and not x))]
                if not shares:
                    continue
                line, way = (0, 1) if x else (1, 0)
                # another plot of the group exactly in line with it, and nearer to the edge the numbers are at
                outer = not any(now[b][line] == now[ax][line] and now[b][way][0] < now[ax][way][0] for b in shares if b in now)
                axis.set_tick_params(which='both', **{side: outer})
                axis.offsetText.set_visible(outer)
                if outer and not axis.get_label_text():            # the label was at a plot that is hidden
                    texts = [(b.get_xlabel if x else b.get_ylabel)() for b in shares if made[b][line] == made[ax][line]]
                    if any(texts):
                        axis.set_label_text(next(text for text in texts if text))
                        self._lent.append(axis)

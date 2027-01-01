'''
A result tab that is not implemented yet (AeroElasticity), in the frame of every result tab (phase 4 of
Docs/Results_Redesign_Plan.md): its note is drawn in the plot area, in the new look and in Classic, and the summary
says that it is not implemented.

PLACEHOLDERS                         [(tab title, module, what will go there)]
PlaceholderTab(parent, title, module, note)
'''
from GUI_Common import ResultTab

PLACEHOLDERS = [
    ('AeroElasticity', 'AeroElasticity.py', 'Aeroelastic analysis.'),
]


class PlaceholderTab(ResultTab):
    '''See the module notes.'''

    def __init__(self, parent, title, module, note):
        self.TITLE, self.module, self.note = title, module, note
        super().__init__(parent, figsize=(7, 4))
        self.summary.set('%s: not implemented yet' % title)
        self.filled = True                        # (drawn again when the look or the text size changes)
        self.redraw()

    def redraw(self):
        self.clear_figure()
        ax = self.fig.add_subplot(1, 1, 1)
        ax.set_axis_off()
        ax.text(0.02, 0.85, self.TITLE, fontsize=16, fontweight='bold', transform=ax.transAxes, va='top')
        ax.text(0.02, 0.68, self.note, fontsize=11, transform=ax.transAxes, va='top')
        ax.text(0.02, 0.55, 'Not implemented yet. Connect it to %s through Main.py here.' % self.module, fontsize=10,
                color='gray', transform=ax.transAxes, va='top')
        self.draw()

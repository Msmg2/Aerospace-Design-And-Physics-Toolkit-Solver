'''
Results -> Weight & CG and Results -> Materials (Main.run_weight; moved out of GUI_AIHELPHELPME.py in phase 4 of
Docs/Results_Redesign_Plan.md).

Weight & CG: the top and side views of the design with every component's CG and the total CG. Values to try (the new
look's left column): the mass and the x position of every point mass (Apply puts them into Point masses); the weight
and the drawing are worked out again as they are typed, and the design's total CG is marked in grey beside the CG of
the values tried.
Materials: the mass of the design by material, and every component split by the material of its parts (no values to
try).

point_mass_values(aircraft, values)   the point masses of the design with the values tried
WeightTab(parent): show(shapes, result);  MaterialsTab(parent): show(weight)
'''
import copy
import tkinter as tk
from tkinter import ttk

import numpy as np

import Main
from GUI_Column import Field
from GUI_Common import ResultTab, hint, draw_views

DESIGN = '0.6'


def point_mass_values(aircraft, values):
    '''See the module notes. values: 'm<i>' (mass [kg]) and 'x<i>' (x [m]) of point mass i; the rest of a row stays.'''
    out = []
    for i, pm in enumerate(aircraft['point_masses']):
        name, m, p = pm[0], pm[1], tuple(pm[2])
        rest = tuple(pm[3:])
        m = float(values.get('m%d' % i, m))
        p = (float(values.get('x%d' % i, p[0])),) + tuple(p[1:])
        out.append((name, m, p) + rest)
    return out


class WeightTab(ResultTab):
    '''See the module notes.'''

    TITLE = 'Weight & CG'

    def __init__(self, parent):
        super().__init__(parent)
        self.ax_top = self.fig.add_subplot(2, 1, 1)
        self.ax_side = self.fig.add_subplot(2, 1, 2)
        self.plots.name(('Top view', 'Side view'), (self.ax_top, self.ax_side))
        self.shapes, self.result = [], None

    def show(self, shapes, result):
        self.shapes, self.result = shapes, result
        self.set_text(result['log'])
        self.refresh_values()
        self.redraw()

    # --- values to try ----------------------------------------------------------------
    def _run(self):
        found = self.context() if self.context is not None else None
        return found[0] if found else None

    def whatif_fields(self):
        aircraft = self._run()
        if aircraft is None:
            return []
        out = []
        for i, pm in enumerate(aircraft.get('point_masses', [])):
            out += [Field('m%d' % i, '%s: mass' % pm[0], 'kg', 0.0, 1e5, section='Point masses'),
                    Field('x%d' % i, '%s: x' % pm[0], 'm', -1000.0, 1000.0, section='Point masses')]
        return out

    def whatif_design(self):
        aircraft = self._run()
        if aircraft is None:
            return {}
        out = {}
        for i, pm in enumerate(aircraft.get('point_masses', [])):
            out['m%d' % i], out['x%d' % i] = float(pm[1]), float(pm[2][0])
        return out

    def whatif_compute(self, values):
        aircraft = self._run()
        if aircraft is None:
            raise ValueError('Press Calculate first')
        ac = copy.deepcopy(aircraft)
        ac['point_masses'] = point_mass_values(aircraft, values)
        try:
            weight = Main.run_weight(ac)
        except RuntimeError as err:
            raise ValueError(str(err)) from None
        return dict(weight, shapes=Main.drawing(ac))

    def whatif_changes(self, values):
        aircraft = self._run()
        if aircraft is None:
            return {}
        rows = point_mass_values(aircraft, values)
        return {('point_masses', i): row for i, row in enumerate(rows) if row != tuple(aircraft['point_masses'][i])}

    # --- drawing ----------------------------------------------------------------------
    def redraw(self):
        result = self.showing()
        shapes = (result or {}).get('shapes', self.shapes)
        draw_views(self.fig, self.ax_top, self.ax_side, shapes, result)
        ref = self.reference()                    # (the design, while values differ)
        if result is not None and ref is not None:
            CG = ref['CG']
            self.ax_top.plot(CG[1], CG[0], 'X', color=DESIGN, mec='k', ms=11, label='design CG', zorder=4)
            self.ax_side.plot(CG[0], CG[2], 'X', color=DESIGN, mec='k', ms=11, zorder=4)
            for leg in list(self.fig.legends):
                leg.remove()
            self.fig.legend(loc='outside right center', fontsize=8, title='CG of')
        if result is not None:
            W, CG = result['W'], result['CG']
            text = 'Total mass %.3f kg     CG = (%.4f, %.4f, %.4f) m' % (W, CG[0], CG[1], CG[2])
            if ref is not None:
                text += '   (design: %.3f kg, CG x %.4f m)' % (ref['W'], ref['CG'][0])
            I = result.get('inertia')
            if I:
                text += ('     |     Ixx %.4g   Iyy %.4g   Izz %.4g   Ixz %.3g kg m²%s'
                         % (I['Ixx'], I['Iyy'], I['Izz'], I['Ixz'],
                            ' (typed: %s)' % ', '.join(I['typed']) if I['typed'] else ''))
            self.summary.set(text)
        self.draw()


class MaterialsTab(ResultTab):
    '''
    Mass by material (Main.run_weight): the whole design, and every component
    split by the material of its parts. Rotors with their motors, motor
    mounts and point masses are "given mass".
    '''

    TITLE = 'Materials'

    def __init__(self, parent):
        super().__init__(parent, top=self._controls, figsize=(7, 5))
        self.ax_total, self.ax_parts = self.fig.subplots(1, 2)
        self.plots.name(('Mass by material', 'Components by material'), (self.ax_total, self.ax_parts))

    def _controls(self, parent):
        frame = ttk.Frame(parent)
        ttk.Label(frame, text='Mass by material').pack(side='left')
        hint(frame, 'Materials of the design: Design Parameters → Materials. Material of each part: '
                    'Components → the materials card of a structure, body or frame.')
        return frame

    def show(self, weight):
        self.weight = weight
        self.redraw()

    def redraw(self):
        '''the plots made anew (also when the look of the view changes)'''
        weight = getattr(self, 'weight', None)
        if weight is None:
            self.draw()
            return
        use, W = weight['materials'], weight['W']
        totals = use['totals']
        names = list(totals)
        colours = {m: 'C%d' % (i % 10) for i, m in enumerate(n for n in names if n != 'given mass')}
        colours['given mass'] = '0.65'
        y = np.arange(len(names))

        ax = self.ax_total
        ax.clear()
        ax.barh(y, [totals[n] for n in names], color=[colours[n] for n in names])
        for i, n in enumerate(names):
            ax.text(totals[n], i, '  %.2f kg (%.0f %%)' % (totals[n], 100.0 * totals[n] / W),
                    va='center', fontsize=8)
        ax.set_yticks(y, names, fontsize=8)
        ax.invert_yaxis()
        ax.set_xlim(0.0, 1.35 * max(totals.values()))
        ax.set(xlabel='mass [kg]', title='Mass by material')

        ax = self.ax_parts
        ax.clear()
        comps = list(dict.fromkeys(r['component'] for r in use['rows']))
        yc = np.arange(len(comps))
        left = np.zeros(len(comps))
        for n in names:
            m = np.array([sum(r['mass'] for r in use['rows'] if r['component'] == c and r['material'] == n)
                          for c in comps])
            if np.any(m > 0):
                ax.barh(yc, m, left=left, color=colours[n], label=n)
                left += m
        ax.set_yticks(yc, comps, fontsize=8)
        ax.invert_yaxis()
        ax.set(xlabel='mass [kg]', title='Components by the material of their parts')
        ax.legend(fontsize=7)
        for ax in (self.ax_total, self.ax_parts):
            ax.grid(True, lw=0.4, alpha=0.6, axis='x')

        self.summary.set('Total mass %.3f kg:   ' % W + '   '.join(
            '%s %.2f kg (%.0f %%)' % (n, totals[n], 100.0 * totals[n] / W) for n in names))
        lines = ['Mass of every part by material (mirror images included)',
                 '  %-18s %-20s %-30s %10s' % ('component', 'part', 'material', 'mass [kg]')]
        lines += ['  %-18s %-20s %-30s %10.4f' % (r['component'], r['part'], r['material'], r['mass'])
                  for r in use['rows']]
        lines += ['  %-18s %-20s %-30s %10.4f' % ('TOTAL', '', '', W), '', 'By material']
        lines += ['  %-30s %10.4f kg  %5.1f %%' % (n, totals[n], 100.0 * totals[n] / W) for n in names]
        self.set_text('\n'.join(lines))
        self.draw()

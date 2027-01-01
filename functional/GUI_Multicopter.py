'''
The Multicopter tab of the ADAPTS window (Main.run_frame; moved out of GUI_AIHELPHELPME.py and given values to try in
phase 4 of Docs/Results_Redesign_Plan.md): the hover thrust of every lift rotor from the CG balance, and for a
Quadcopter-type design the frame: arm bending stress, tip deflection, bending frequency against the rotor speed, mass
breakdown and drag area.

Values to try (the new look's left column), for a design with a multicopter frame: the arm length (an evenly spaced
layout), the arm's outer diameter and wall thickness, and the safety factor (Apply puts them into the frame). The
weight, the rotors and the frame are worked out again as they are typed (about a second); the design's stress and
deflection bars are drawn as grey outlines behind.

MulticopterTab(parent): show(result, shapes, weight)
'''
import copy
from tkinter import ttk

import numpy as np

import Main
from GUI_Column import Field
from GUI_Common import ResultTab, hint, draw_shapes

DESIGN = '0.6'
ARM_KEYS = ('arm_length', 'arm_d', 'arm_t', 'safety')


class MulticopterTab(ResultTab):
    '''See the module notes.'''

    TITLE = 'Multicopter'

    def __init__(self, parent):
        super().__init__(parent, top=self._controls, figsize=(7, 5.5))
        axes = self.fig.subplots(2, 3)
        (self.ax_top, self.ax_T, self.ax_mass), (self.ax_sig, self.ax_defl, self.ax_f) = axes
        self.plots.name(('Hover thrust from above', 'Hover and maximum thrust', 'Frame mass', 'Arm bending stress', 'Arm tip deflection',
                         'Arm vibration'), axes.ravel())
        self.result, self.shapes, self.weight = None, [], None

    def _controls(self, parent):
        frame = ttk.Frame(parent)
        ttk.Label(frame, text='Multicopter frame').pack(side='left')
        hint(frame, 'Frame inputs: Design type "Quadcopter" at the top, then Design Parameters → '
                    'Components → frame. Rotors: "Place at the frame arm tips" in a rotor group.')
        return frame

    def show(self, result, shapes, weight):
        self.result, self.shapes, self.weight = result, shapes, weight
        self.set_text(result['log'])
        self.refresh_values()
        self.redraw()

    # --- values to try ----------------------------------------------------------------
    def _run(self):
        '''(the design, the analysis settings) of the last Calculate, for a design with a multicopter frame; or None'''
        found = self.context() if self.context is not None else None
        if not found or found[0].get('design') != 'multicopter' or not found[0].get('frame'):
            return None
        return found

    def whatif_fields(self):
        found = self._run()
        if found is None:
            return []
        frame = found[0]['frame']
        A = 'Frame arms'
        out = []
        if frame.get('layout') == 'even':
            out.append(Field('arm_length', 'Arm length, hub to motor', 'm', 0.02, 20.0, section=A))
        out += [Field('arm_d', 'Arm outer diameter / side', 'm', 0.001, 1.0, section=A),
                Field('arm_t', 'Arm wall thickness', 'm', 0.0001, 0.2, section=A),
                Field('safety', 'Safety factor (ultimate)', '', 1.0, 10.0, section=A)]
        return out

    def whatif_design(self):
        found = self._run()
        if found is None:
            return {}
        frame = found[0]['frame']
        return {k: float(frame[k]) for k in ARM_KEYS}

    def whatif_compute(self, values):
        found = self._run()
        if found is None:
            raise ValueError('Press Calculate first')
        aircraft, an = found
        if values.get('arm_t', 0.0) * 2.0 >= values.get('arm_d', 1.0):
            raise ValueError('Arm wall thickness: must be less than half the outer diameter')
        ac = copy.deepcopy(aircraft)
        ac['frame'].update({k: values[k] for k in ARM_KEYS if k in values})
        try:
            weight = Main.run_weight(ac)
            rotor = Main.run_rotor(ac, an['flight'], an['rotor'], weight=weight)
            frame = Main.run_frame(ac, weight, rotor, an['flight'])
        except RuntimeError as err:
            raise ValueError(str(err)) from None
        return dict(frame, shapes=Main.drawing(ac), weight=weight)

    def whatif_changes(self, values):
        return {('frame', k): values[k] for k in ARM_KEYS if k in values}

    # --- drawing ----------------------------------------------------------------------
    def redraw(self):
        axes = (self.ax_top, self.ax_T, self.ax_mass, self.ax_sig, self.ax_defl, self.ax_f)
        for ax in axes:
            ax.clear()
            ax.set_axis_on()
        res = self.showing()
        if res is None:
            self.draw()
            return
        bal, fr = res['balance'], res['frame']
        shapes = res.get('shapes', self.shapes)
        ref = self.reference()                    # (the design, while values differ)
        ref_arms = (((ref or {}).get('frame') or {}).get('arms')) or None

        # top view with the hover thrust at every lift rotor
        draw_shapes(self.ax_top, shapes, 1, 0)
        if bal is not None:
            for r in bal['rotors']:
                self.ax_top.annotate('%.0f N' % r['T_hover'], (r['pos'][1], r['pos'][0]),
                                     ha='center', va='center', fontsize=7,
                                     bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.8))
            self.ax_top.plot(bal['CG'][1], bal['CG'][0], 'X', color='crimson', mec='k', ms=11)
        self.ax_top.invert_yaxis()
        self.ax_top.set_aspect('equal', adjustable='datalim')
        self.ax_top.set(xlabel='y (right) [m]', ylabel='x (aft) [m]',
                        title='Hover thrust per lift rotor (top view, nose up)')

        text = 'No lift rotors: nothing to balance in hover.'
        if bal is not None:
            names = [r['name'] for r in bal['rotors']]
            x = np.arange(len(names))
            hover = np.array([r['T_hover'] for r in bal['rotors']])
            t_max = np.array([r['T_max'] for r in bal['rotors']])
            self.ax_T.bar(x, t_max, color='0.88', ec='0.5', label='maximum (collective sweep)')
            self.ax_T.bar(x, hover, color=['crimson' if h < 0 or h > m else 'tab:blue'
                                           for h, m in zip(hover, t_max)], label='hover')
            self.ax_T.set_xticks(x, names, fontsize=7, rotation=30, ha='right')
            self.ax_T.set(ylabel='thrust [N]', title='Hover and maximum thrust')
            self.ax_T.legend(fontsize=7)
            throttle = 100.0 * hover / t_max
            text = ('Hover: %d lift rotors carry %.1f N, %.1f to %.1f N each (%.0f to %.0f %% of '
                    'their maximum)   thrust / weight = %.2f%s'
                    % (len(names), bal['W'], hover.min(), hover.max(), throttle.min(), throttle.max(),
                       bal['TW'], '' if bal['ok'] else '   NOT BALANCED: the CG lies outside the '
                                                       'lift rotors, or they are in one line'))
        else:
            self.ax_T.set_axis_off()

        if fr is None:
            for ax in (self.ax_mass, self.ax_sig, self.ax_defl, self.ax_f):
                ax.set_axis_off()
            self.ax_sig.text(0.5, 0.5, 'Frame checks need the design type "Quadcopter"\n'
                                       '(top of the window): the main body is then a\n'
                                       'multicopter frame with arms.',
                             transform=self.ax_sig.transAxes, ha='center', va='center', color='gray')
            text += '\nFrame checks: choose the design type "Quadcopter" at the top of the window.'
        else:
            arms = fr['arms']
            x = np.arange(len(arms))
            labels = ['arm %d' % (i + 1) for i in x]
            same = ref_arms is not None and len(ref_arms) == len(arms)

            rows = fr['rows']
            self.ax_mass.barh(np.arange(len(rows)), [m for _, m, _ in rows], color='tab:gray')
            self.ax_mass.set_yticks(np.arange(len(rows)), [n for n, _, _ in rows], fontsize=7)
            self.ax_mass.invert_yaxis()
            self.ax_mass.set(xlabel='mass [kg]', title='Frame %.3f kg, drag area %.4f m²'
                                                       % (fr['mass'], fr['drag_area']))

            sigma = np.array([c['sigma_ult'] for c in arms]) / 1e6
            self.ax_sig.bar(x, sigma, color=['crimson' if c['MS'] < 0 else 'tab:blue' for c in arms])
            if same:
                self.ax_sig.bar(x, [c['sigma_ult'] / 1e6 for c in ref_arms], fc='none', ec=DESIGN, lw=1.5, ls='--',
                                label='design', zorder=3)
            self.ax_sig.axhline(fr['sigma_allow'] / 1e6, color='crimson', ls=':', lw=1, label='allowable')
            self.ax_sig.set_xticks(x, labels, fontsize=7)
            self.ax_sig.set(ylabel='stress [MPa]',
                            title='Arm bending stress, %.2g × maximum thrust' % fr['safety'])
            self.ax_sig.legend(fontsize=7)

            self.ax_defl.bar(x - 0.2, [c['defl_hover'] * 1e3 for c in arms], width=0.4, label='hover')
            self.ax_defl.bar(x + 0.2, [c['defl_max'] * 1e3 for c in arms], width=0.4,
                             label='maximum thrust')
            if same:
                self.ax_defl.bar(x + 0.2, [c['defl_max'] * 1e3 for c in ref_arms], width=0.4, fc='none', ec=DESIGN, lw=1.5,
                                 ls='--', label='design (maximum)', zorder=3)
            self.ax_defl.set_xticks(x, labels, fontsize=7)
            self.ax_defl.set(ylabel='tip deflection [mm]', title='Arm tip deflection')
            self.ax_defl.legend(fontsize=7)

            f1 = np.array([c['f1'] for c in arms])
            self.ax_f.plot(x, f1, 'o', color='tab:blue', ms=8, label='arm, first bending')
            if same:
                self.ax_f.plot(x, [c['f1'] for c in ref_arms], 'o', mfc='none', mec=DESIGN, ms=9, label='design')
            ref_f = next((c for c in arms if np.isfinite(c['f_rev'])), None)
            if ref_f is not None:
                for f, col, lab in ((ref_f['f_rev'], 'tab:orange', '1 / rev'),
                                    (ref_f['f_bpf'], 'tab:red', 'blade pass')):
                    self.ax_f.axhline(f, color=col, lw=1.2, label='%s %.1f Hz' % (lab, f))
                    self.ax_f.axhspan(f * (1 - fr['band']), f * (1 + fr['band']), color=col, alpha=0.12, lw=0)
            self.ax_f.set_xticks(x, labels, fontsize=7)
            self.ax_f.set_xlim(-0.6, len(arms) - 0.4)
            self.ax_f.set_ylim(0, None)
            self.ax_f.set(ylabel='frequency [Hz]', title='Arm vibration against the rotor speed')
            self.ax_f.legend(fontsize=7)

            loaded = [c for c in arms if c['T_max'] > 0]
            if loaded:
                worst = min(loaded, key=lambda c: c['MS'])
                text += ('\nFrame %.3f kg, drag area %.4f m²   arms (%s): lowest margin of safety %+.2f '
                         '(%.0f of %.0f MPa), tip deflection up to %.1f mm, bending frequency %.1f Hz'
                         % (fr['mass'], fr['drag_area'], fr['arm_material'], worst['MS'],
                            worst['sigma_ult'] / 1e6, fr['sigma_allow'] / 1e6,
                            max(c['defl_max'] for c in arms) * 1e3, f1.min()))
                if ref_f is not None:
                    text += (' against 1/rev %.1f Hz and blade pass %.1f Hz: %s'
                             % (ref_f['f_rev'], ref_f['f_bpf'],
                                'RESONANCE RISK' if any(c['resonance'] for c in arms) else 'clear'))
            else:
                text += ('\nFrame %.3f kg, drag area %.4f m²   No lift rotor sits at an arm tip: use '
                         '"Place at the frame arm tips" in a rotor group.' % (fr['mass'], fr['drag_area']))
            if fr['unassigned']:
                text += '   |   not at an arm tip: ' + ', '.join(fr['unassigned'])
        for ax in axes:
            ax.grid(True, lw=0.4, alpha=0.6)
        self.summary.set(text)
        self.draw()

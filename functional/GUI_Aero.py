'''
Results -> Aerodynamics (Main.run_aero; moved out of GUI_AIHELPHELPME.py and given values to try in phase 4 of
Docs/Results_Redesign_Plan.md): one surface, or the whole aircraft build-up. The models are inputs of Design Parameters
-> Solvers, the speed, altitude and alpha sweep of Flight & analysis.

  Lift curve, Drag polar, Lift to drag      of the surface (or the aircraft), every model of the overlay dashed
  Spanwise cl (a surface) or Lift by surface (the aircraft)

Values to try (the new look's left column): the flight speed and altitude (Apply puts them into Flight & analysis), the
aerodynamics model of every surface (a setting of the tab; blank = each surface's own), and for a surface without
sections its span (one side), root chord, taper and leading-edge sweep (Apply puts them into the surface; the taper as
its tip chord). Worked out as they are typed; the design's curves are drawn thin and grey behind. The cursor follows
the angle of attack (or the y of the spanwise cl, chosen over the slider).

method_label(method, aircraft)   the name of a model; 'mixed' lists every surface's
AeroTab(parent): show(aircraft, aero, others)
'''
import copy
import tkinter as tk
from tkinter import ttk, messagebox

import numpy as np

import Main
from Aerodynamics import METHOD_LABELS
from GUI_Column import Field
from GUI_Common import ResultTab, hint
from GUI_Design import parse

DESIGN = '0.6'
PLANFORM = ('span', 'c_root', 'taper', 'sweep')   # values to try of the surface shown (taper = tip / root chord)


def method_label(method, aircraft=None):
    '''Label of an aerodynamics method; 'mixed' (each surface its own) lists them when given the results.'''
    if method != 'mixed':
        return METHOD_LABELS[method]
    if aircraft is None:
        return 'Mixed (per surface)'
    return 'per surface (%s)' % ', '.join('%s %s' % (n, METHOD_LABELS[p['method']])
                                          for n, p in aircraft['parts'].items())


class AeroTab(ResultTab):
    '''See the module notes.'''

    TITLE = 'Aerodynamics'
    TOTAL = 'Aircraft (total)'

    def __init__(self, parent):
        super().__init__(parent, top=self._controls, figsize=(7, 5.5))
        axes = self.fig.subplots(2, 2)
        self.ax_cl, self.ax_polar, self.ax_ld, self.ax_span = axes.ravel()
        self.plots.name(('Lift curve', 'Drag polar', 'Lift to drag', 'Spanwise cl, or lift by surface'), axes.ravel())
        self.aero, self.others, self.aircraft = None, {}, None
        self.result = None

    def _controls(self, parent):
        frame = ttk.Frame(parent)
        ttk.Label(frame, text='Show').pack(side='left')
        self.surface = tk.StringVar()
        self.surface_box = ttk.Combobox(frame, textvariable=self.surface, state='readonly', width=16)
        self.surface_box.pack(side='left', padx=(4, 12))
        self.surface_box.bind('<<ComboboxSelected>>', lambda e: (self.refresh_values(), self.redraw()))
        ttk.Label(frame, text='cl(y) at α [deg]').pack(side='left')
        self.alpha_show = tk.StringVar(value='4')
        entry = ttk.Entry(frame, textvariable=self.alpha_show, width=6)
        entry.pack(side='left', padx=(4, 0))
        entry.bind('<Return>', lambda e: self.redraw())
        entry.bind('<FocusOut>', lambda e: self.redraw())
        hint(frame, 'Models: Design Parameters → Solvers.  Speed, altitude and α sweep: → Flight & analysis')
        return frame

    def show(self, aircraft, aero, others):
        self.aircraft, self.aero, self.others = aircraft, aero, others
        self.result = aero
        surfaces = list(aero['surfaces'])
        names = surfaces + ([self.TOTAL] if aero.get('aircraft') else [])
        self.surface_box['values'] = names
        if self.surface.get() not in names:
            self.surface.set(names[0] if names else '')
        self.set_text(aero['log'])
        self.refresh_values()
        self.redraw()

    # --- values to try ----------------------------------------------------------------
    def _run(self):
        '''(the design, the analysis settings, the name and dict of the surface shown or None) of the last Calculate'''
        found = self.context() if self.context is not None else None
        if not found or 'flight' not in found[1]:
            return None
        aircraft, an = found
        name = self.surface.get()
        s = aircraft.get('surfaces', {}).get(name)
        return aircraft, an, (name if s is not None else None), s

    def whatif_fields(self):
        found = self._run()
        if found is None:
            return []
        _, _, name, s = found
        F, S = 'Flight condition', 'Setting of the tab'
        out = [Field('V', 'Flight speed', 'm/s', 0.5, 400.0, section=F), Field('h', 'Altitude', 'm', -500.0, 20000.0, section=F),
               Field('method', 'Model of every surface', '', 0.0, 0.0, kind='setting', section=S, choices=METHOD_LABELS,
                     blank="each surface's own (Solvers)", compare=True)]
        if s is not None and not s.get('sections'):
            P = 'Surface "%s"' % name
            out += [Field('span', 'Span, one side', 'm', 0.01, 100.0, section=P),
                    Field('c_root', 'Root chord', 'm', 0.005, 20.0, section=P),
                    Field('taper', 'Taper (tip / root chord)', '', 0.0, 3.0, section=P),
                    Field('sweep', 'Leading-edge sweep', 'deg', -60.0, 70.0, section=P)]
        return out

    def whatif_design(self):
        found = self._run()
        if found is None:
            return {}
        _, an, _, s = found
        out = dict(V=float(an['flight']['V']), h=float(an['flight']['h']), method=None)
        if s is not None and not s.get('sections'):
            out.update(span=float(s['span']), c_root=float(s['c_root']), taper=float(s['c_tip']) / float(s['c_root']),
                       sweep=float(s['sweep']))
        return out

    def whatif_compute(self, values):
        found = self._run()
        if found is None:
            raise ValueError('Press Calculate first')
        aircraft, an, name, _ = found
        ac = copy.deepcopy(aircraft)
        if name is not None and 'span' in values:
            ac['surfaces'][name].update(span=values['span'], c_root=values['c_root'], c_tip=values['taper'] * values['c_root'],
                                        sweep=values['sweep'])
        flight = dict(an['flight'], V=values['V'], h=values['h'])
        try:
            return Main.run_aero(ac, flight, method=values.get('method'))
        except (RuntimeError, ZeroDivisionError, FloatingPointError) as err:
            raise ValueError(str(err)) from None

    def whatif_changes(self, values):
        out = {('analysis', 'flight', k): values[k] for k in ('V', 'h') if k in values}
        name = self.surface.get()
        if 'span' in values:
            out.update({('surfaces', name, 'span'): values['span'], ('surfaces', name, 'c_root'): values['c_root'],
                        ('surfaces', name, 'c_tip'): values['taper'] * values['c_root'],
                        ('surfaces', name, 'sweep'): values['sweep']})
        return out

    # --- drawing ----------------------------------------------------------------------
    def redraw(self):
        axes = (self.ax_cl, self.ax_polar, self.ax_ld, self.ax_span)
        for ax in axes:
            ax.clear()
            ax.set_axis_on()
        name = self.surface.get()
        aero = self.showing()
        if aero is not None and name == self.TOTAL and aero.get('aircraft'):
            self._draw_aircraft(aero)
        elif aero is None or name not in aero['surfaces']:
            self.summary.set('No surface is included')
        else:
            self._draw_surface(aero, name)
        for ax in axes:
            ax.grid(True, lw=0.4, alpha=0.6)
        self.draw()

    def _others(self):
        '''the overlay of the other models: those of the design's Calculate, not drawn while values are tried'''
        return {} if self.tried is not None else self.others

    def _reference(self, key, name=None):
        '''the design's results of a surface (key 'surfaces') or of the aircraft ('aircraft') behind the values tried'''
        ref = self.reference()
        if not ref:
            return None
        return ref['surfaces'].get(name) if key == 'surfaces' else ref.get('aircraft')

    def _grey(self, ref):
        if ref is None:
            return
        kw = dict(color=DESIGN, lw=1.0, zorder=1)
        self.ax_cl.plot(ref['alpha'], ref['CL'], label='design', **kw)
        self.ax_polar.plot(ref['CD'], ref['CL'], label='design' if self.new_look() else None, **kw)
        self.ax_ld.plot(ref['alpha'], ref['L_D'], label='design' if self.new_look() else None, **kw)

    def _draw_surface(self, aero, name):
        try:
            a_show = parse(self.alpha_show.get(), float, 'cl(y) at α')
        except ValueError as err:
            messagebox.showerror('Aerodynamics', str(err))
            return
        R = aero['surfaces'][name]
        new = self.new_look()
        self._grey(self._reference('surfaces', name))
        runs = [(R, '-', 2.0)] + [(o['surfaces'][name], '--', 1.0) for o in self._others().values()
                                  if o['surfaces'][name]['method'] != R['method']]
        a_span, clipped = a_show, False
        for res, ls, lw in runs:
            label = METHOD_LABELS[res['method']]
            self.ax_cl.plot(res['alpha'], res['CL'], ls=ls, lw=lw, label=label)
            self.ax_polar.plot(res['CD'], res['CL'], ls=ls, lw=lw, label=label if new else None)
            self.ax_ld.plot(res['alpha'], res['L_D'], ls=ls, lw=lw, label=label if new else None)
            if res.get('nonlinear'):              # the solved cl(y), only within the computed angles
                a = float(np.clip(a_show, res['alpha'][0], res['alpha'][-1]))
                if a != a_show:
                    a_span, clipped = a, True
                cl = np.array([np.interp(a, res['alpha'], res['cl'][:, j])
                               for j in range(res['cl'].shape[1])])
            else:
                cl = res['cl0'] + np.deg2rad(a_show) * res['cla']
            self.ax_span.plot(res['y'], cl, ls=ls, lw=lw, label=label if new else None)

        self.ax_cl.plot(R['alpha_stall'], R['CL_max'], 'o', color='crimson',
                        label='CL_max' if R.get('nonlinear') else 'CL_max (est.)')
        # (the Cl_max of a tabulated airfoil changes along the span with the Reynolds number)
        self.ax_span.plot(R['y'], R['Cl_max'], color='crimson', ls=':', lw=1.2, label='airfoil Cl_max')
        i = int(np.argmax(R['L_D']))
        self.ax_ld.plot(R['alpha'][i], R['L_D'][i], 'o', color='crimson')

        self.ax_cl.set(xlabel='α [deg]', ylabel='CL', title='Lift curve')
        self.ax_polar.set(xlabel='CD', ylabel='CL', title='Drag polar')
        self.ax_ld.set(xlabel='α [deg]', ylabel='L/D', title='Lift to drag')
        self.ax_span.set(xlabel='y [m]', ylabel='local cl',
                         title='Spanwise cl at α = %g°' % a_show if not clipped else
                         'Spanwise cl at α = %g° (nonlinear: the end of the α sweep)' % a_span)
        self.ax_cl.legend(fontsize=8)
        self.ax_span.legend(fontsize=8, loc='lower left')
        if new:                                   # (names at the curve ends)
            self.ax_polar.legend(fontsize=8)
            self.ax_ld.legend(fontsize=8)
        self.summary.set(
            '%s%s, %s:  S = %.3f m²   CLα = %.3f /rad   α_L0 = %.2f°   e = %.3f   CD0 = %.4f   '
            'CL_max ≈ %.2f at %.1f°   (L/D)max = %.1f at %.1f°   |   M = %.3f   Re = %.2e\n'
            'Airfoil: %s   |   profile drag from %s'
            % (name, '' if R.get('pair', True) else ' (single panel, reflection plane at its root)',
               METHOD_LABELS[R['method']], R.get('area', R['S']), R['CL_alpha'], R['alpha_L0'], R['e'],
               R['CD0'], R['CL_max'], R['alpha_stall'], R['L_D'][i], R['alpha'][i],
               R['M'], R['Re'], R['airfoil'],
               'its polars, strip by strip (CD0 is the value at zero lift)'
               if R['drag_model'] == 'airfoil polar' else 'the skin friction estimate'))

    def _draw_aircraft(self, aero):
        A = aero['aircraft']
        new = self.new_look()
        areas = ', '.join('%s %.4f m²' % kv for kv in A['drag_areas'].items()) or 'none'
        if not A['parts']:                        # a multicopter without any wing-like surface
            for ax in (self.ax_cl, self.ax_polar, self.ax_ld, self.ax_span):
                ax.set_axis_off()
            self.ax_cl.text(0.5, 0.5, 'No wing-like surface is included: the airframe has drag only.\n'
                                      'Zero-lift drag areas: %s\n\nThe mission uses this drag for the '
                                      'rotor-borne forward flight.' % areas,
                            transform=self.ax_cl.transAxes, ha='center', va='center', color='gray')
            self.summary.set('Aircraft: no wing-like surface   |   zero-lift drag areas: %s' % areas)
            return
        self._grey(self._reference('aircraft'))
        runs = [(A, '-', 2.0)] + [(o['aircraft'], '--', 1.0) for o in self._others().values()
                                  if o.get('aircraft') and o['aircraft']['method'] != A['method']]
        for res, ls, lw in runs:
            label = method_label(res['method'])
            self.ax_cl.plot(res['alpha'], res['CL'], ls=ls, lw=lw, label=label)
            self.ax_polar.plot(res['CD'], res['CL'], ls=ls, lw=lw, label=label if new else None)
            self.ax_ld.plot(res['alpha'], res['L_D'], ls=ls, lw=lw, label=label if new else None)
        if np.isfinite(A['CL_max']):
            self.ax_cl.plot(A['alpha_stall'], A['CL_max'], 'o', color='crimson', label='CL_max (est.)')
        i = int(np.nanargmax(A['L_D'])) if np.any(np.isfinite(A['L_D'])) else 0
        self.ax_ld.plot(A['alpha'][i], A['L_D'][i], 'o', color='crimson')
        for name, part in A['parts'].items():
            self.ax_span.plot(A['alpha'], part['CL'], label=name)
        self.ax_cl.set(xlabel='α [deg]', ylabel='CL', title='Aircraft lift curve')
        self.ax_polar.set(xlabel='CD', ylabel='CL', title='Aircraft drag polar')
        self.ax_ld.set(xlabel='α [deg]', ylabel='L/D', title='Aircraft lift to drag')
        self.ax_span.set(xlabel='α [deg]', ylabel='CL on the reference area', title='Lift by surface')
        self.ax_cl.legend(fontsize=8)
        if A['parts']:
            self.ax_span.legend(fontsize=8)
        if new:
            self.ax_polar.legend(fontsize=8)
            self.ax_ld.legend(fontsize=8)
        stall = ('CL_max ≈ %.2f at %.1f°   ' % (A['CL_max'], A['alpha_stall'])
                 if np.isfinite(A['CL_max']) else '')
        self.summary.set(
            'Aircraft, %s:  reference area %.3f m² (%s)   %s(L/D)max = %.1f at %.1f°   |   '
            'zero-lift drag areas: %s\nEvery surface at its own angle of attack, tails in the wing '
            'downwash, bodies add drag only; no trim.'
            % (method_label(A['method'], A), A['S_ref'], ', '.join(A['reference']) or 'no surface', stall,
               A['L_D'][i], A['alpha'][i],
               ', '.join('%s %.4f m²' % kv for kv in A['drag_areas'].items())))

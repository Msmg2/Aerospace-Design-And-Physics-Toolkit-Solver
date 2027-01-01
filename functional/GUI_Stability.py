'''
Results -> Stability of the ADAPTS GUI. A switch picks the flight condition:
Wing-borne (Main.run_stability; Stages 1 and 2 of Docs/Stability_Plan.md), below,
Hover (Main.run_hover; Stage 3), whose views are in GUI_Hover.py, or Transition / forward
flight (Main.run_forward; Stage 4), whose views are in GUI_Forward.py. A condition the design
cannot fly is greyed out. The last one has its own Run button and a speed slider. The
wing-borne views:

  Static               Cm and CL against alpha for several elevator angles
                       (the trim marked), the trim against speed, and CY, Cl,
                       Cn against sideslip for several rudder angles
  Derivatives          the main stability derivatives split by component group
                       (the table of every derivative is in the log below)
  CG sweep             the side view with the neutral and manoeuvre points, the
                       CG and the loading cases; the static and manoeuvre
                       margins, the elevator to trim, Cm_alpha and Cn_beta, and
                       every mode's root (real part and frequency) against the CG
  Modes & timescales   the pole map (with the poles' paths over the speed and
                       CG sweeps) and a zoom on the slow modes, the shape of a
                       chosen mode as phasors, every mode's time constant and
                       period beside the AE341 timescales T1, T2, T3, and the
                       longitudinal and lateral responses to a chosen input

The mode table (eigenvalues, damping, frequency, periods, times to half or
double, Nelson's approximations, MIL-F-8785C levels) is in the log below.

Values to try (the new look's left column; phase 3 of Docs/Results_Redesign_Plan.md), for the condition shown: the CG
position along x (a setting of the tab; blank = the weight estimate's), the flight speed (wing-borne only) and the
altitude (Apply puts both into Flight & analysis). They are worked out on the button Recalculate (the tick "Work out as
I type" starts off): the weight with the CG moved (Main.with_cg), then the aerodynamics, rotors and wake as Calculate
does, and run_stability, run_hover or run_forward (wing-borne about 4 s, hover 4 to 8 s, forward flight 10 to 20 s).
The views draw the result for the values tried in place of the design's; the wing-borne Trim against speed and
Margins draw the design's curves thin and grey behind.
'''
import tkinter as tk
from tkinter import ttk

import numpy as np
from matplotlib.lines import Line2D

import Main
from GUI_Column import Field
from GUI_Common import Hint, ResultTab, hint, draw_shapes

DESIGN = '0.6'
from GUI_Hover import HoverViews, VIEWS as HOVER_VIEWS
from GUI_Forward import ForwardViews, VIEWS as FORWARD_VIEWS

STB = Main.STB
# one colour per mode name in every plot (Modes.name_longitudinal / name_lateral names)
MODE_COLOURS = {'short period': 'tab:blue', 'phugoid': 'tab:orange', 'pitch subsidence': 'tab:green',
                'pitch divergence': 'tab:red', 'speed subsidence': 'tab:purple', 'speed divergence': 'tab:brown',
                'Dutch roll': 'tab:olive', 'roll': 'tab:cyan', 'spiral': 'tab:pink',
                'roll-spiral oscillation': 'tab:gray', 'directional subsidence': 'darkslategray',
                'directional divergence': 'black'}


def mode_style(name):
    '''(colour, alpha) of a mode; a repeated name ("pitch subsidence 2") is drawn paler'''
    base = name.rstrip('0123456789 ')
    return MODE_COLOURS.get(base, 'tab:gray'), (1.0 if base == name else 0.5)


def _level_tag(level):
    return {1: ' (L1)', 2: ' (L2)', 3: ' (L3)', STB.WORSE: ' (<L3)'}.get(level, '')


def _mode_label(m):
    '''short text of a mode: its root and its numbers'''
    if m['pair']:
        nums = 'ζ %.2f, ωn %.3g rad/s' % (m['zeta'], m['omega_n'])
    elif m['sigma'] < 0:
        nums = 'τ %.3g s' % m['tau']
    else:
        nums = 'doubles in %.3g s' % m['t_double']
    return '%s: %s (%s)' % (m['name'], Main._root_text(m['lam']), nums)


class StabilityTab(ResultTab):
    '''See the module notes.'''

    TITLE = 'Stability'
    VIEWS = ('Static', 'Derivatives', 'CG sweep', 'Modes & timescales')
    CONDITIONS = {'wing': 'Wing-borne', 'hover': 'Hover', 'forward': 'Transition / forward flight'}
    ALL_VIEWS = {'wing': VIEWS, 'hover': HOVER_VIEWS, 'forward': FORWARD_VIEWS}
    MODE_VIEW = 'Modes & timescales'              # (the view the three drop-downs belong to)
    HINTS = {'wing': 'Controls and η: Components → each surface.  Inertia, loading cases: Point masses.  '
                     'Sweeps, H: Flight & analysis.  Downwash, class, flight phase: Solvers.',
             'hover': 'Turning direction, control, blade flapping: Components → each lift rotor group.  '
                      'Stabiliser, download, sweeps: Flight & analysis.',
             'forward': 'How it is flown, sweeps, flight in time: Flight & analysis → Forward flight and transition.  '
                        'Stabiliser: Stability in hover.'}
    KEY = ('Cm_alpha', 'CL_alpha', 'Cm_q', 'Cm_de', 'Cn_beta', 'Cl_beta', 'Cl_p', 'Cn_r')
    SYMBOL = {'Cm_alpha': 'Cm_α', 'CL_alpha': 'CL_α', 'Cm_q': 'Cm_q', 'Cm_de': 'Cm_δe', 'Cn_beta': 'Cn_β',
              'Cl_beta': 'Cl_β', 'Cl_p': 'Cl_p', 'Cn_r': 'Cn_r'}
    COLOURS = {'wing': 'tab:blue', 'htail': 'tab:orange', 'vtail': 'tab:green', 'other': 'tab:olive',
               'body': '0.55', 'power': 'tab:purple'}

    WHATIF_BUTTON, WHATIF_LIVE = True, False      # (slow: worked out on Recalculate)

    def __init__(self, parent, run=None):
        self.result, self.shapes = None, None     # of the wing-borne condition
        self.hover, self.forward = HoverViews(self), ForwardViews(self)
        self.can_hover = False                    # (what the last Calculate said)
        self._redraw_job = None
        self._design_ref = None                   # (the design's wing-borne result drawn behind the values tried)
        self.run = run                            # called by the Run button of the forward condition
        super().__init__(parent, top=self._controls, figsize=(7, 5.5))

    # --- values to try ----------------------------------------------------------------
    def _own(self, now):
        '''the result of the last Calculate (or Run) of a condition'''
        return {'wing': self.result, 'hover': self.hover.result, 'forward': self.forward.result}[now]

    def showing(self):
        now = self.condition.get()
        t = self.tried
        return t['result'] if t and t.get('condition') == now else self._own(now)

    def reference(self):
        now = self.condition.get()
        t = self.tried
        if not (t and t.get('condition') == now) or not self._differs or not self.column.reference.get() or not self.new_look():
            return None
        b = self._base
        return b['result'] if b and b.get('condition') == now else self._own(now)

    def _run(self):
        found = self.context() if self.context is not None else None
        return found if found and 'stability' in found[1] else None

    def whatif_fields(self):
        if self._run() is None:
            return []
        now = self.condition.get()
        S, A = 'Setting of the tab', 'Flight condition (%s)' % self.CONDITIONS[now].lower()
        out = [Field('cg', 'CG position along x', 'm', -100.0, 100.0, kind='setting', section=S, blank="the weight estimate's",
                     compare=True)]
        if now == 'wing':
            out.append(Field('V', 'Flight speed', 'm/s', 0.5, 400.0, section=A))
        out.append(Field('h', 'Altitude', 'm', -500.0, 20000.0, section=A))
        return out

    def whatif_design(self):
        found = self._run()
        if found is None:
            return {}
        flight = found[1]['flight']
        return dict(cg=None, V=float(flight['V']), h=float(flight['h']))

    def whatif_compute(self, values):
        found = self._run()
        if found is None:
            raise ValueError('Press Calculate first')
        aircraft, an = found
        now = self.condition.get()
        flight = dict(an['flight'], **{k: values[k] for k in ('V', 'h') if values.get(k) is not None})
        try:
            weight = Main.with_cg(aircraft, Main.run_weight(aircraft), values.get('cg'))
            rotor = Main.run_rotor(aircraft, flight, an['rotor'], weight=weight)
            if now == 'hover':
                r = Main.run_hover(aircraft, flight, an['hover'], an['rotor'], weight=weight, rotor=rotor)
            else:
                aero = Main.run_aero(aircraft, flight)
                wake = Main.run_wake(aircraft, flight, an['wake'], rotor=rotor)
                if now == 'wing':
                    r = Main.run_stability(aircraft, flight, an['stability'], weight=weight, aero=aero, wake=wake)
                else:
                    r = Main.run_forward(aircraft, flight, an['forward'], an['hover'], an['rotor'], weight=weight, aero=aero,
                                         wake=wake)
        except (RuntimeError, NotImplementedError) as err:
            raise ValueError(str(err)) from None
        if not r.get('ok'):
            raise ValueError(r.get('note') or 'the analysis cannot be flown with these values')
        return dict(condition=now, result=r)

    def whatif_changes(self, values):
        return {('analysis', 'flight', k): values[k] for k in ('V', 'h') if k in values}

    def _controls(self, parent):
        frame = ttk.Frame(parent)
        row = ttk.Frame(frame)
        row.pack(anchor='w')
        ttk.Label(row, text='Condition').pack(side='left')
        self.condition = tk.StringVar(value='wing')
        self.condition_buttons = {}
        for key, label in self.CONDITIONS.items():
            b = ttk.Radiobutton(row, text=label, value=key, variable=self.condition, command=self._condition_changed)
            b.pack(side='left', padx=(6, 0))
            self.condition_buttons[key] = b
        self.hint_text = tk.StringVar(value=self.HINTS['wing'])
        Hint(row, textvariable=self.hint_text)
        # the views of each condition, in one row: only the chosen condition's are shown
        self.views = {key: tk.StringVar(value=names[0]) for key, names in self.ALL_VIEWS.items()}
        self.view = self.views['wing']            # (the wing-borne view)
        row = ttk.Frame(frame)
        row.pack(anchor='w', pady=(3, 0))
        self.view_rows = {}
        for key, names in self.ALL_VIEWS.items():
            line = ttk.Frame(row)
            ttk.Label(line, text='View').pack(side='left')
            for v in names:
                ttk.Radiobutton(line, text=v, value=v, variable=self.views[key], command=self.redraw).pack(
                    side='left', padx=(6, 0))
            self.view_rows[key] = line
        self.view_rows['wing'].pack(anchor='w')
        # the forward condition only: its Run button, how old its results are, and the speed of the detailed views
        self.forward_row = ttk.Frame(frame)
        self.run_button = ttk.Button(self.forward_row, text='Run forward flight', command=lambda: self.run and self.run())
        self.run_button.pack(side='left')
        self.forward_note = tk.StringVar(value='Not run yet.')
        self.forward_label = ttk.Label(self.forward_row, textvariable=self.forward_note, foreground='gray')
        self.forward_label.pack(side='left', padx=(8, 16))
        ttk.Label(self.forward_row, text='Speed').pack(side='left')
        self.slider = ttk.Scale(self.forward_row, from_=0, to=1, length=260, command=self._slide)
        self.slider.pack(side='left', padx=(6, 6))
        self.speed_text = tk.StringVar(value='-')
        ttk.Label(self.forward_row, textvariable=self.speed_text, width=10).pack(side='left')
        self.slider.state(['disabled'])
        self.last_row = row = ttk.Frame(frame)
        row.pack(anchor='w', pady=(3, 0))
        self.mode, self.long_input, self.lat_input = tk.StringVar(), tk.StringVar(), tk.StringVar()
        self.boxes = []
        for label, var, width in (('Mode shape', self.mode, 22), ('Longitudinal input', self.long_input, 34),
                                  ('Lateral input', self.lat_input, 38)):
            ttk.Label(row, text=label).pack(side='left', padx=(0 if not self.boxes else 12, 4))
            box = ttk.Combobox(row, textvariable=var, state='readonly', width=width)
            box.pack(side='left')
            box.bind('<<ComboboxSelected>>', lambda e: self.redraw())
            self.boxes.append(box)
        hint(row, '(Modes & timescales view)')
        return frame

    def open_view(self):
        now = self.condition.get()
        return '%s / %s / %s' % (self.TITLE, self.CONDITIONS[now], self.views[now].get())

    def show(self, result, shapes, hover=None):
        '''result: Main.run_stability's; hover: Main.run_hover's (either may be ok = False)'''
        self.result, self.shapes = result, shapes
        self.tried = self._base = None            # (values tried before belong to the results before)
        self.hover.show(hover, shapes)
        ok = {'wing': bool(result.get('ok')), 'hover': bool(hover and hover.get('ok'))}
        self.can_hover = ok['forward'] = ok['hover']      # (forward flight starts from hover)
        for key, button in self.condition_buttons.items():
            # (a condition the design cannot fly is greyed out while another one can be shown)
            button.state(['!disabled'] if ok[key] or not any(ok.values()) else ['disabled'])
        if not ok[self.condition.get()] and any(ok.values()):
            self.condition.set('wing' if ok['wing'] else 'hover')
        self._condition_changed()

    # --- the forward condition -------------------------------------------------------
    def show_forward(self, result, shapes):
        '''result: Main.run_forward's (or dict(ok=False, note))'''
        self.forward.show(result, shapes)
        if self.tried and self.tried.get('condition') == 'forward':
            self.tried = self._base = None        # (values tried before belong to the run before)
        V = self.forward.speeds()
        if len(V):
            self.slider.state(['!disabled'])
            self.slider.configure(to=len(V) - 1)
            self.slider.set(self.forward.index)
            self.speed_text.set('%.2f m/s' % V[self.forward.index])
        else:
            self.slider.state(['disabled'])
            self.speed_text.set('-')
        self._condition_changed()

    def set_forward_note(self, text, colour='gray'):
        self.forward_note.set(text)
        self.forward_label.configure(foreground=colour)

    def _slide(self, value):
        '''the slider: snap to the speeds of the analysis, draw a moment later'''
        V = self.forward.speeds()
        if not len(V):
            return
        i = int(np.clip(round(float(value)), 0, len(V) - 1))
        self.speed_text.set('%.2f m/s' % V[i])
        if i == self.forward.index:
            return
        self.forward.index = i
        if self._redraw_job is not None:
            self.after_cancel(self._redraw_job)
        self._redraw_job = self.after(120, self._slid)

    def _slid(self):
        self._redraw_job = None
        if self.condition.get() == 'forward':
            self._fill_boxes(self.forward.choices())
            self.redraw()

    def _fill_boxes(self, choices):
        '''the drop-downs: modes, longitudinal and lateral inputs'''
        for box, var, names in zip(self.boxes, (self.mode, self.long_input, self.lat_input), choices):
            box['values'] = names
            if var.get() not in names:
                # (an input whose size is in its name changes with the speed: keep its kind)
                same = [n for n in names if n.split(',')[0].split('(')[0] == var.get().split(',')[0].split('(')[0]]
                var.set((same or names or [''])[0])

    def _condition_changed(self):
        '''Show the views, the drop-down choices and the log of the chosen condition.'''
        now = self.condition.get()
        self.hint_text.set(self.HINTS[now])
        for key, line in self.view_rows.items():
            line.pack_forget()
        self.view_rows[now].pack(anchor='w')
        if now == 'forward':
            self.forward_row.pack(anchor='w', pady=(3, 0), before=self.last_row)
        else:
            self.forward_row.pack_forget()
        r = {'wing': self.result, 'hover': self.hover.result, 'forward': self.forward.result}[now]
        self.set_text((r or {}).get('log', ''))
        self.refresh_values()                     # (the fields of this condition)
        self.redraw()

    def _choices(self, now):
        '''the names of the drop-downs (modes, inputs) of the result of a condition that is in place'''
        if now != 'wing':
            return getattr(self, now).choices()
        dyn = (self.result or {}).get('dynamics')
        return (([m['name'] for m in dyn['long']['modes'] + dyn['lat']['modes']],
                 list(dyn['responses']['long']), list(dyn['responses']['lat'])) if dyn else ([], [], []))

    def redraw(self):
        '''the views of the condition, for the values tried (put in place of its result while drawing) or the design'''
        now = self.condition.get()
        holder = self if now == 'wing' else getattr(self, now)
        own, shown = holder.result, self.showing()
        self._design_ref = self.reference() if now == 'wing' else None
        holder.result = shown
        try:
            if now == 'forward' and shown is not own and shown is not None:
                self.forward.index = min(self.forward.index, max(len(self.forward.speeds()) - 1, 0))
            self._fill_boxes(self._choices(now))
            self._redraw_shown()
        finally:
            holder.result = own

    def _redraw_shown(self):
        self.clear_figure()
        now = self.condition.get()
        other = {'hover': self.hover, 'forward': self.forward}.get(now)      # (its views are in their own file)
        view = self.views[now].get()
        for box in self.boxes:
            box.state(['!disabled'] if view == self.MODE_VIEW else ['disabled'])
        r = other.result if other else self.result
        if r is None:
            self.summary.set('Press Run forward flight (it takes about 10 to 20 s)' if now == 'forward' else 'Press Calculate')
        elif not r.get('ok'):
            ax = self.fig.add_subplot(1, 1, 1)
            ax.set_axis_off()
            ax.text(0.5, 0.5, r.get('note', ''), ha='center', va='center', color='gray', wrap=True,
                    transform=ax.transAxes)
            self.summary.set('Stability: %s' % r.get('note', ''))
        elif other:
            other.draw(view)
            self.summary.set(other.summary(view))
        else:
            {'Static': self._static, 'Derivatives': self._derivatives, 'CG sweep': self._cg_sweep,
             'Modes & timescales': self._modes}[self.view.get()]()
            self.summary.set(self._modes_summary() if self.view.get() == self.VIEWS[3] else self._summary_text())
        self.draw()

    def _summary_text(self):
        r = self.result
        res, tr = r['static'], r['static']['trim']
        d = res['derivatives']
        stable = res['SM'] > 0
        elev = '%.2f°' % np.degrees(tr['de']) if tr['elevator'] else 'none (Cm %+.3f left over)' % tr['Cm']
        text = ('Static margin %+.1f %% MAC (%s): neutral point h = %.3f (x = %.3f m), CG h = %.3f (x = %.3f m); '
                'manoeuvre margin %+.1f %%   |   trim at %.1f m/s: α = %.2f°, elevator %s, thrust %.1f N'
                % (100 * res['SM'], 'stable' if stable else 'UNSTABLE', res['h_n'], res['x_np'], res['h_cg'],
                   res['cg'][0], 100 * res['MM'], r['V'], np.degrees(tr['alpha']), elev, tr['T']))
        text += ('\nCn_β = %+.4f /rad (%s)   Cl_β = %+.4f /rad (%s)   Cm_q = %.2f   Cl_p = %.3f   Cn_r = %.4f'
                 % (d['Cn_beta']['total'], 'stable' if d['Cn_beta']['total'] > 0 else 'UNSTABLE',
                    d['Cl_beta']['total'], 'stable' if d['Cl_beta']['total'] < 0 else 'UNSTABLE',
                    d['Cm_q']['total'], d['Cl_p']['total'], d['Cn_r']['total']))
        if r['notes']:
            text += '   |   %d note%s in the log' % (len(r['notes']), '' if len(r['notes']) == 1 else 's')
        return text

    def _modes_summary(self):
        dyn = self.result.get('dynamics')
        if not dyn:
            return 'Modes: not computed'
        parts = []
        for m in dyn['long']['modes'] + dyn['lat']['modes']:
            parts.append('%s [%s]' % (_mode_label(m), STB.level_text(m['rating']['level'])))
        ts = dyn['timescales']
        return ('   '.join(parts[:len(dyn['long']['modes'])]) + '\n' + '   '.join(parts[len(dyn['long']['modes']):])
                + '   |   T1 %.3g s, T2 %.3g s, T3 %.3g s; %s, flight phase %s'
                % (ts['T1'], ts['T2'], ts['T3'], STB.CLASSES[dyn['fq_class']].split(':')[0], dyn['fq_category']))

    # --- views -------------------------------------------------------------------
    def _static(self):
        res = self.result['static']
        cv, sp = res['curves'], self.result['speed']
        axes = ax_cm, ax_cl, ax_v, ax_n, ax_l, ax_y = self.fig.subplots(2, 3).ravel()
        self.plots.name(('Pitching moment', 'Lift', 'Trim against speed', 'Yawing moment', 'Rolling moment', 'Side force'), axes)
        trim_de = cv['de_trim'] if res['trim']['elevator'] else None
        for de in cv['de']:
            main = trim_de is not None and abs(de - trim_de) < 1e-6
            kw = dict(lw=2.2 if main else 1.0, label='δe %+.1f°%s' % (de, ' (trim)' if main else ''))
            ax_cm.plot(cv['alpha'], cv['Cm'][de], **kw)
            ax_cl.plot(cv['alpha'], cv['CL'][de], **kw)
        ax_cm.plot(cv['alpha_trim'], res['trim']['Cm'], 'o', color='crimson', label='trim')
        ax_cl.plot(cv['alpha_trim'], cv['CL_trim'], 'o', color='crimson')
        ax_cm.axhline(0.0, color='k', lw=0.6)
        ax_cm.set(xlabel='α [deg]', ylabel='Cm about the CG', title='Pitching moment (thrust at trim)')
        ax_cl.set(xlabel='α [deg]', ylabel='CL', title='Lift')
        ax_cm.legend(fontsize=7)
        ref = self._design_ref                    # (the design behind the values tried)
        if ref is not None and ref.get('ok'):
            ax_v.plot(ref['speed']['V'], ref['speed']['de'], color=DESIGN, lw=1.0, label='design: δe', zorder=1)
            ax_v.plot(ref['speed']['V'], ref['speed']['alpha'], color=DESIGN, lw=1.0, ls='--', label='design: α', zorder=1)
        ax_v.plot(sp['V'], sp['de'], label='elevator δe')
        ax_v.plot(sp['V'], sp['alpha'], label='angle of attack α')
        ax_v.axvline(self.result['V'], color='crimson', lw=0.8, ls='--', label='flight speed')
        ax_v.set(xlabel='V [m/s]', ylabel='[deg]', title='Trim against speed')
        ax_v.legend(fontsize=7)
        for ax, key, title in ((ax_n, 'Cn', 'Yawing moment'), (ax_l, 'Cl', 'Rolling moment'),
                               (ax_y, 'CY', 'Side force')):
            for dr in cv['dr']:
                ax.plot(cv['beta'], cv[key][dr], lw=2.0 if dr == 0 else 1.0, label='δr %+.1f°' % dr)
            ax.axhline(0.0, color='k', lw=0.6)
            ax.set(xlabel='β [deg]', ylabel=key, title='%s with sideslip' % title)
        ax_n.legend(fontsize=7)
        for ax in (ax_cm, ax_cl, ax_v, ax_n, ax_l, ax_y):
            ax.grid(True, lw=0.4, alpha=0.6)

    def _derivatives(self):
        r = self.result
        d, groups = r['static']['derivatives'], r['groups']
        order = [g for g in ('wing', 'htail', 'vtail', 'other', 'body', 'power') if g in set(groups.values())]
        axes = [self.fig.add_subplot(2, 4, k + 1) for k in range(len(self.KEY))]
        self.plots.name([self.SYMBOL[name] for name in self.KEY], axes, same_y=True)
        for ax, name in zip(axes, self.KEY):
            by = STB.by_group(r['model'], d[name]['parts'])
            vals = [by.get(g, 0.0) for g in order]
            y = np.arange(len(order))
            ax.barh(y, vals, color=[self.COLOURS[g] for g in order])
            total = d[name]['total']
            ax.axvline(total, color='k', lw=1.6, label='total')
            ax.axvline(0.0, color='0.3', lw=0.6)
            lo, hi = min(vals + [0.0, total]), max(vals + [0.0, total])
            pad = 0.08 * (hi - lo) if hi > lo else 1e-3
            ax.set_xlim(lo - pad, hi + pad)               # the total line clear of the frame
            ax.set_yticks(y, [STB.GROUP_LABELS[g] for g in order], fontsize=8)
            ax.invert_yaxis()
            sign = STB.STABLE_SIGN.get(name)
            ok = sign is None or abs(total) < 1e-9 or np.sign(total) == sign
            ax.set_title('%s = %+.4g /rad\n%s' % (self.SYMBOL[name], total, STB.MEANING[name]),
                         fontsize=8.5, color='black' if ok else 'crimson')
            ax.tick_params(axis='x', labelsize=7)
            ax.grid(True, lw=0.4, alpha=0.6, axis='x')

    def _cg_sweep(self):
        r = self.result
        res, sw, ref = r['static'], r['sweep'], r['ref']
        axes = ax_view, ax_sm, ax_de, ax_cm, ax_re, ax_im = self.fig.subplots(2, 3).ravel()
        self.plots.name(('Side view', 'Margins', 'Elevator to trim', 'Pitch and weathercock stiffness', 'Mode roots: decay or growth',
                         'Mode roots: frequency'), axes)
        x = sw['x']
        cases = sw['cases']

        if self.shapes is not None:
            draw_shapes(ax_view, self.shapes, 0, 2)
        ax_view.axvspan(x[0], x[-1], color='tab:green', alpha=0.12, label='CG sweep')
        ax_view.axvline(res['x_np'], color='tab:blue', lw=1.6, label='neutral point')
        ax_view.axvline(res['x_mp'], color='tab:purple', lw=1.2, ls='--', label='manoeuvre point')
        ax_view.plot(res['cg'][0], res['cg'][2], 'X', color='crimson', mec='k', ms=11, label='CG')
        for i, c in enumerate(cases):
            ax_view.plot(c['cg'][0], c['cg'][2], 'o', color='C%d' % (i + 3), mec='k', ms=7, label=c['name'])
        ax_view.set_aspect('equal', adjustable='datalim')
        ax_view.set(xlabel='x (aft) [m]', ylabel='z (up) [m]', title='Side view')
        ax_view.legend(fontsize=7, loc='upper right')

        def h_axis(ax):
            sec = ax.secondary_xaxis('top', functions=(lambda v: (v - ref['x_mac']) / ref['c'],
                                                       lambda h: ref['x_mac'] + h * ref['c']))
            sec.set_xlabel('h (fraction of MAC)', fontsize=8)
            sec.tick_params(labelsize=7)

        def marks(ax, key, scale=1.0):
            ax.plot(res['cg'][0], scale * {'SM': res['SM'], 'MM': res['MM'], 'de': np.degrees(res['trim']['de']),
                                            'Cm_alpha': res['derivatives']['Cm_alpha']['total']}[key],
                    'X', color='crimson', mec='k', ms=10, label='CG')
            for i, c in enumerate(cases):
                ax.plot(c['cg'][0], scale * c[key], 'o', color='C%d' % (i + 3), mec='k', ms=7, label=c['name'])

        d = self._design_ref                      # (the design behind the values tried)
        if d is not None and d.get('ok'):
            ax_sm.plot(d['sweep']['x'], 100 * d['sweep']['SM'], color=DESIGN, lw=1.0, label='design: static margin', zorder=1)
        ax_sm.plot(x, 100 * sw['SM'], label='static margin')
        ax_sm.plot(x, 100 * sw['MM'], ls='--', label='manoeuvre margin')
        ax_sm.axhline(0.0, color='k', lw=0.6)
        marks(ax_sm, 'SM', 100.0)
        ax_sm.set(xlabel='CG x [m]', ylabel='[% MAC]', title='Margins (stable above 0)')
        ax_sm.legend(fontsize=7)
        h_axis(ax_sm)

        ax_de.plot(x, sw['de'], label='elevator to trim')
        lim = STB.control_limit(r['model'], 'elevator')
        if lim:
            for v in (-lim, lim):
                ax_de.axhline(v, color='crimson', lw=0.8, ls=':')
        marks(ax_de, 'de')
        ax_de.set(xlabel='CG x [m]', ylabel='δe [deg]', title='Elevator to trim at %.1f m/s' % r['V'])
        h_axis(ax_de)

        ax_cm.plot(x, sw['Cm_alpha'], label='Cm_α')
        ax_cm.axhline(0.0, color='k', lw=0.6)
        marks(ax_cm, 'Cm_alpha')
        ax_n = ax_cm.twinx()
        self.plots.follow(ax_n, ax_cm)
        ax_n.plot(x, sw['Cn_beta'], color='tab:green', label='Cn_β (right)')
        ax_n.set_ylabel('Cn_β [/rad]', color='tab:green')
        ax_cm.set(xlabel='CG x [m]', ylabel='Cm_α [/rad]', title='Pitch and weathercock stiffness')
        lines = ax_cm.get_lines()[:1] + ax_n.get_lines()
        ax_cm.legend(lines, [l.get_label() for l in lines], fontsize=7)
        h_axis(ax_cm)

        # every mode's root against the CG: real part (stable below 0) and damped frequency; a mode can
        # come and go (the short period splits into two real roots near the neutral point)
        tracks = r.get('tracks')
        if tracks:
            handles = []
            for part, ls in (('long', '-'), ('lat', '--')):
                for name, arr in tracks['cg'][part].items():
                    colour, alpha = mode_style(name)
                    line, = ax_re.plot(x, arr.real, ls=ls, color=colour, alpha=alpha, label=name)
                    handles.append(line)
                    if np.any(np.abs(np.nan_to_num(arr.imag)) > 0):
                        ax_im.plot(x, np.abs(arr.imag), ls=ls, color=colour, alpha=alpha)
            ax_re.axhline(0.0, color='k', lw=0.8)
            for ax in (ax_re, ax_im):
                ax.axvline(res['cg'][0], color='crimson', lw=0.8, ls=':')
                ax.axvline(res['x_np'], color='tab:blue', lw=0.8, ls=':')
                h_axis(ax)
            ax_re.set_yscale('symlog', linthresh=0.1)
            ax_re.set(xlabel='CG x [m]', ylabel='real part σ [1/s] (symlog)',
                      title='Mode roots: decay (below 0) or growth')
            ax_im.set(xlabel='CG x [m]', ylabel='damped frequency ωd [rad/s]',
                      title='Mode roots: frequency of the oscillations')
            self.fig.legend(handles=handles, loc='outside lower center', ncol=min(len(handles), 7), fontsize=7,
                            title='Mode roots (— longitudinal, -- lateral; dotted lines: the CG and the neutral '
                                  'point)', title_fontsize=7.5)
        for ax in (ax_view, ax_sm, ax_de, ax_cm, ax_re, ax_im):
            ax.grid(True, lw=0.4, alpha=0.6)

    def _modes(self):
        r = self.result
        dyn = r.get('dynamics')
        if not dyn:
            ax = self.fig.add_subplot(1, 1, 1)
            ax.set_axis_off()
            ax.text(0.5, 0.5, 'No modes: the dynamics were not computed (see the log).', ha='center',
                    va='center', color='gray', transform=ax.transAxes)
            return
        ax_poles = self.fig.add_subplot(2, 3, 1)
        ax_zoom = self.fig.add_subplot(2, 3, 2)
        ax_shape = self.fig.add_subplot(2, 3, 3, projection='polar')
        ax_time = self.fig.add_subplot(2, 3, 4)
        ax_lon = self.fig.add_subplot(2, 3, 5)
        ax_lat = self.fig.add_subplot(2, 3, 6)
        self.plots.name(('Poles', 'The slow modes', 'Mode shape', 'Timescales', 'Longitudinal response', 'Lateral response'),
                        (ax_poles, ax_zoom, ax_shape, ax_time, ax_lon, ax_lat))
        modes = dyn['long']['modes'] + dyn['lat']['modes']
        lams = [m['lam'] for m in modes]

        # pole maps: the trim's poles (x), their paths over the speed sweep (solid) and the CG sweep (dotted)
        tracks = r['tracks']
        for ax in (ax_poles, ax_zoom):
            for part in ('long', 'lat'):
                for key, ls in (('speed', '-'), ('cg', ':')):
                    for name, arr in tracks[key][part].items():
                        colour, alpha = mode_style(name)
                        for sign in (1.0, -1.0):
                            ax.plot(arr.real, sign * arr.imag, ls=ls, color=colour, lw=1.0, alpha=0.7 * alpha)
            for m in modes:
                ys = [m['lam'].imag, -m['lam'].imag] if m['pair'] else [0.0]
                ax.plot([m['lam'].real] * len(ys), ys, 'x', color=mode_style(m['name'])[0], ms=9, mew=2.2)
            ax.axvline(0.0, color='k', lw=0.8)
            ax.axhline(0.0, color='k', lw=0.5)
            ax.set(xlabel='real part σ [1/s]', ylabel='imaginary part [rad/s]')
            ax.grid(True, lw=0.4, alpha=0.6)
        ax_poles.set_title('Poles at the trim (stable left of 0)', fontsize=9)
        # the key above the figure: the trim's modes, the names met only along the sweeps, the path styles
        names = [m['name'] for m in modes]
        extra = []
        for part in ('long', 'lat'):
            for key in ('speed', 'cg'):
                extra += [n for n in tracks[key][part] if n not in names and n not in extra]
        entries = [Line2D([], [], ls='none', marker='x', ms=8, mew=2.2, color=mode_style(n)[0], label=n)
                   for n in names]
        entries += [Line2D([], [], color=mode_style(n)[0], alpha=mode_style(n)[1], label='%s (sweeps only)' % n)
                    for n in extra]
        entries += [Line2D([], [], color='0.35', ls='-', label='path over the speed sweep'),
                    Line2D([], [], color='0.35', ls=':', label='path over the CG sweep')]
        self.fig.legend(handles=entries, loc='outside upper center', ncol=min(len(entries), 8), fontsize=7)
        mags = np.array([abs(l) for l in lams])
        slow = [l for l in lams if abs(l) <= np.sqrt(max(mags.min(), 1e-3) * mags.max())]
        if slow:
            span_r = max(max(abs(l.real) for l in slow), 0.02)
            span_i = max(max(abs(l.imag) for l in slow), 0.05)
            ax_zoom.set_xlim(-1.6 * span_r, 1.6 * span_r)
            ax_zoom.set_ylim(-1.4 * span_i, 1.4 * span_i)
        ax_zoom.set_title('The slow modes (zoom)', fontsize=9)
        lim_r = 1.15 * max(mags.max(), 1e-3)
        ax_poles.set_xlim(-lim_r, max(0.25 * lim_r, 1.15 * max([l.real for l in lams] + [0.0])))
        ax_poles.set_ylim(-0.8 * lim_r, 0.8 * lim_r)

        # the shape of the chosen mode, as phasors (angle states, largest = 1)
        m = next((md for md in modes if md['name'] == self.mode.get()), modes[0])
        for k, (label, z) in enumerate(m['shape'].items()):
            colour = 'C%d' % k
            ax_shape.annotate('', xy=(np.angle(z), abs(z)), xytext=(0.0, 0.0),
                              arrowprops=dict(arrowstyle='->', color=colour, lw=2.0))
            ax_shape.plot([], [], color=colour, lw=2.0, label='%s  %.2f ∠ %.0f°' % (label, abs(z),
                                                                                  np.degrees(np.angle(z))))
        ax_shape.set_rmax(1.1)
        ax_shape.set_rticks([0.5, 1.0])
        ax_shape.tick_params(labelsize=7)
        ax_shape.set_title('Mode shape: %s (largest = 1)' % m['name'], fontsize=9)
        ax_shape.legend(fontsize=7.5, loc='center left', bbox_to_anchor=(1.25, 0.5))

        # timescales: every mode's time constant (o) and period (s) beside T1, T2, T3 (log time); the
        # mode names carry their flying-qualities level
        times = dyn['mode_times']
        level = {md['name']: md['rating']['level'] for md in modes}
        n = len(times)
        for k, mt in enumerate(times):
            ax_time.plot(mt['tau'], k, 'o', color='tab:blue' if mt['stable'] else 'crimson', ms=7)
            if np.isfinite(mt['period']):
                ax_time.plot(mt['period'], k, 's', color='0.35', ms=6)
        ts = dyn['timescales']
        ticks = []
        for name, colour in (('T1', 'tab:green'), ('T2', 'tab:purple'), ('T3', 'tab:brown')):
            if np.isfinite(ts[name]):
                ax_time.axvline(ts[name], color=colour, lw=1.4, ls='--')
                ticks.append((ts[name], name))
        ax_time.plot([], [], 'o', color='tab:blue', label='time constant 1/|σ|, decay')
        ax_time.plot([], [], 'o', color='crimson', label='time constant, growth')
        ax_time.plot([], [], 's', color='0.35', label='period')
        ax_time.set_xscale('log')
        ax_time.set_yticks(np.arange(n), [mt['name'] + _level_tag(level.get(mt['name'])) for mt in times],
                           fontsize=7.5)
        ax_time.set_ylim(-0.6, n + 0.6)                   # a free band at the top for the key
        ax_time.legend(fontsize=6.5, loc='upper center', ncol=3, handletextpad=0.2, columnspacing=1.0)
        if ticks:
            top = ax_time.secondary_xaxis('top')
            top.set_xticks([t for t, _ in ticks], [nm for _, nm in ticks])
            top.tick_params(which='minor', length=0)
            top.tick_params(labelsize=8)
        ax_time.set_xlabel('time [s] (log)')
        ax_time.set_title('Timescales: T1 = √(Iyy/qSc) %.3g s, T2 = V/g %.3g s, T3 = H/V %.3g s'
                          % (ts['T1'], ts['T2'], ts['T3']), fontsize=9)
        ax_time.grid(True, which='both', lw=0.3, alpha=0.5, axis='x')

        # responses to the chosen inputs
        for ax, part, var, labels in ((ax_lon, 'long', self.long_input, STB.LONG_OUTPUTS),
                                      (ax_lat, 'lat', self.lat_input, STB.LAT_OUTPUTS)):
            resp = dyn['responses'][part].get(var.get())
            if resp is None:
                continue
            for j, lab in enumerate(labels):
                ax.plot(resp['t'], resp['y'][:, j], label=lab)
            ax.axhline(0.0, color='k', lw=0.5)
            ax.set(xlabel='t [s]', title=('Longitudinal' if part == 'long' else 'Lateral') + ': ' + var.get())
            ax.title.set_fontsize(9)
            ax.legend(fontsize=7)
            ax.grid(True, lw=0.4, alpha=0.6)

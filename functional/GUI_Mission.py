'''
Results -> Mission (Main.run_mission; moved out of GUI_AIHELPHELPME.py and given values to try in phase 3 of
Docs/Results_Redesign_Plan.md): the mission profile, the power, the battery's state of charge, the energy of every
segment, the power curve and the flight profile. The segments, the battery and the powertrain are inputs of Design
Parameters -> Mission.

  Altitude            against time, with the segment numbers
  Power               electrical (total), lift rotors (shaft) and propeller (shaft), steps per segment
  Battery             state of charge, with the reserve
  Energy per segment  bars
  Power curve         level flight at the main cruise altitude, best endurance and best range, the mission's points
  Flight profile      altitude against distance

Cursor: time (or distance, or speed, chosen over the slider); its table gives, at that moment, the segment, the
altitude, the speed, the distance, the powers, the state of charge and the note of the segment, for the values tried
and, while they differ, for the design.

Values to try (the new look's left column): the battery and the powertrain (battery mass, specific energy, reserve,
motor and ESC efficiencies, avionics and payload power; Apply puts them into Design Parameters -> Mission) and two
settings of the tab: one speed for every cruise and loiter segment, and one cruise altitude (the climbs that end
highest end there instead). The mission is flown again at once (about half a second).

segment_numbers(ax, segs, short)  the segment numbers at the bottom of a plot against time
mission_settings(mission, values) the mission settings with the values tried (the segments copied)
state_at(result, t)               dict of the mission at the time t [min]: segment, h, V, x, powers, charge, note
MissionTab(parent): show(result)
'''
import copy
import tkinter as tk
from tkinter import ttk

import numpy as np

import Main
from GUI_Column import Field
from GUI_Common import ResultTab, hint

SHORT_SEGMENT = 0.04       # share of the mission time too short for a segment's own number
POWER_KEYS = ('battery_mass', 'e_spec', 'reserve', 'eta_motor', 'eta_esc', 'P_aux')
TIME = 'time [min]'
DESIGN = '0.6'


def segment_numbers(ax, segs, short=SHORT_SEGMENT):
    '''
    The segment numbers at the bottom of the plot ax, centred on their time
    span [min]. The height is in axes coordinates, so the numbers show
    whatever the altitudes are, and the lower limit of the plot moves down
    by 12 % of its range: the numbers get a band of their own below the
    curve (call it after plotting the altitudes). Consecutive segments
    shorter than the share short of the mission time (hovers, transitions,
    vertical climbs) share one label, "1–3", so that their numbers do not
    run together.
    '''
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo - 0.12 * (hi - lo), hi)
    limit = short * (segs[-1]['t1'] - segs[0]['t0'])
    runs = []                                     # (first, last, brief) of every label
    for i, s in enumerate(segs):
        brief = s['t1'] - s['t0'] < limit
        if brief and runs and runs[-1][2]:
            runs[-1] = (runs[-1][0], i, True)
        else:
            runs.append((i, i, brief))
    for first, last, _ in runs:
        label = str(first + 1) if first == last else '%d–%d' % (first + 1, last + 1)
        ax.text(0.5 * (segs[first]['t0'] + segs[last]['t1']) / 60.0, 0.02, label, ha='center',
                va='bottom', fontsize=7, color='0.3', transform=ax.get_xaxis_transform())


def mission_settings(mission, values):
    '''
    See the module notes. values: those of POWER_KEYS replace the settings; V_cruise (not None) becomes the speed of
    every cruise and loiter segment; h_cruise (not None) the end altitude of the climbs and vertical climbs that end
    highest.
    '''
    out = copy.deepcopy(mission)
    out.update({k: values[k] for k in POWER_KEYS if k in values})
    segs = out['segments']
    if values.get('V_cruise') is not None:
        for s in segs:
            if s['kind'] in ('cruise', 'loiter'):
                s['V'] = float(values['V_cruise'])
    if values.get('h_cruise') is not None:
        climbs = [s for s in segs if s['kind'] in ('climb', 'vclimb') and s.get('h') is not None]
        if not climbs:
            raise ValueError('Cruise altitude: the mission has no climb')
        top = max(s['h'] for s in climbs)
        for s in climbs:
            if s['h'] == top:
                s['h'] = float(values['h_cruise'])
    return out


def state_at(result, t):
    '''See the module notes. t in minutes; the altitude, the distance and the charge straight within a segment.'''
    segs = result['segments']
    sec = float(np.clip(60.0 * t, segs[0]['t0'], segs[-1]['t1']))
    i = next((k for k, s in enumerate(segs) if s['t0'] <= sec <= s['t1']), len(segs) - 1)
    s = segs[i]
    w = (sec - s['t0']) / (s['t1'] - s['t0']) if s['t1'] > s['t0'] else 1.0
    return dict(segment=i + 1, name=s['name'], h=s['h0'] + w * (s['h1'] - s['h0']), V=s['V'],
                x=(s['x0'] + w * (s['x1'] - s['x0'])) / 1000.0, P_elec=s['P_elec'], P_lift=s['P_lift'],
                P_prop=s['P_prop'], soc=s['soc0'] + w * (s['soc1'] - s['soc0']), note=s['note'])


class MissionTab(ResultTab):
    '''See the module notes.'''

    TITLE = 'Mission'

    def __init__(self, parent):
        super().__init__(parent, top=self._controls, figsize=(7, 5.5))
        axes = self.fig.subplots(2, 3)
        (self.ax_alt, self.ax_pow, self.ax_soc), (self.ax_E, self.ax_curve, self.ax_prof) = axes
        self.plots.name(('Altitude', 'Power', 'Battery', 'Energy per segment', 'Power curve', 'Flight profile'), axes.ravel())
        self.result = None
        self.cursor.rows = self._cursor_rows

    def _controls(self, parent):
        frame = ttk.Frame(parent)
        ttk.Label(frame, text='Mission').pack(side='left')
        hint(frame, 'Segments, battery and powertrain: Design Parameters → Mission. '
                    'Rotor and aerodynamics models: Solvers.')
        return frame

    def show(self, result):
        self.result = result
        self.set_text(result.get('log', result.get('error', '')))
        self.refresh_values()
        self.redraw()

    # --- values to try ----------------------------------------------------------------
    def _run(self):
        '''(the design, the analysis settings) of the last Calculate, or None'''
        found = self.context() if self.context is not None else None
        return found if found and 'mission' in found[1] else None

    def whatif_fields(self):
        if self._run() is None:
            return []
        P, S = 'Battery and powertrain', 'Flight (settings of the tab)'
        return [Field('battery_mass', 'Battery mass', 'kg', 0.001, 1000.0, section=P, blank='the point mass "battery"'),
                Field('e_spec', 'Pack specific energy', 'Wh/kg', 1.0, 2000.0, section=P),
                Field('reserve', 'Reserve at landing (0 to 1)', '', 0.0, 0.95, section=P),
                Field('eta_motor', 'Motor efficiency', '', 0.05, 1.0, section=P),
                Field('eta_esc', 'ESC efficiency', '', 0.05, 1.0, section=P),
                Field('P_aux', 'Avionics + payload power', 'W', 0.0, 1e6, section=P),
                Field('V_cruise', 'Speed of every cruise and loiter', 'm/s', 0.5, 400.0, kind='setting', section=S,
                      blank="each segment's own (or its best speed)", compare=True),
                Field('h_cruise', 'Cruise altitude', 'm', 0.0, 20000.0, kind='setting', section=S,
                      blank='the end altitude of the climbs that end highest', compare=True)]

    def whatif_design(self):
        found = self._run()
        if found is None:
            return {}
        m = found[1]['mission']
        out = {k: (None if m.get(k) is None else float(m[k])) for k in POWER_KEYS}
        out.update(V_cruise=None, h_cruise=None)
        return out

    def whatif_compute(self, values):
        found = self._run()
        if found is None:
            raise ValueError('Press Calculate first')
        aircraft, an = found
        mission = mission_settings(an['mission'], values)
        try:
            return Main.run_mission(aircraft, mission, weight=Main.run_weight(aircraft), transition=an.get('forward'))
        except RuntimeError as err:
            raise ValueError(str(err)) from None

    def whatif_changes(self, values):
        return {('analysis', 'mission', k): values[k] for k in POWER_KEYS if k in values}

    # --- the cursor's table -----------------------------------------------------------
    def _cursor_rows(self, label, x):
        '''at the time x [min]: one row for the mission shown, and one for the design while values differ'''
        res = self.showing()
        if label != TIME or not res or 'error' in res:
            return None
        rows = []
        ref = self.reference()
        for name, r in ((('values tried' if self.tried is not None else 'design'), res), ('design', ref)):
            if not r or 'error' in r:
                continue
            s = state_at(r, x)
            rows.append((name, '%d %s' % (s['segment'], s['name']), '%.1f' % s['h'], '%.1f' % s['V'], '%.2f' % s['x'],
                         '%.3f' % (s['P_elec'] / 1e3), '%.3f' % (s['P_lift'] / 1e3), '%.3f' % (s['P_prop'] / 1e3),
                         '%.1f' % (100.0 * s['soc']), s['note']))
        columns = [('Mission', 95), ('Segment', 150), ('Altitude [m]', 85), ('Speed [m/s]', 80), ('Distance [km]', 90),
                   ('P electric [kW]', 100), ('P lift [kW]', 80), ('P prop [kW]', 80), ('Charge [%]', 75), ('Note', 300)]
        return columns, rows

    # --- drawing ----------------------------------------------------------------------
    def _new(self, name):
        '''a curve's name in the new look (names at the ends); none in Classic, whose legends stay as they were'''
        return name if self.new_look() else None

    def redraw(self):
        axes = (self.ax_alt, self.ax_pow, self.ax_soc, self.ax_E, self.ax_curve, self.ax_prof)
        for ax in axes:
            ax.clear()
        res = self.showing()
        if res is None or 'error' in res:
            self.summary.set('Mission not flown: %s' % (res or {}).get('error', 'press Calculate'))
            for ax in axes:
                ax.set_axis_off()
            self.draw()
            return
        for ax in axes:
            ax.set_axis_on()
        segs = res['segments']
        winged = res.get('mode', 'wing') == 'wing'
        t = np.array([s['t0'] for s in segs] + [segs[-1]['t1']]) / 60.0
        colours = ['C%d' % (i % 10) for i in range(len(segs))]
        ref = self.reference()                    # (the design, while values of the design differ)
        ref = ref if ref and 'error' not in ref else None

        def steps(r, key, scale=1e-3):
            return np.repeat([s[key] * scale for s in r['segments']], 2)

        def times(r):
            return np.array([s['t0'] for s in r['segments']] + [r['segments'][-1]['t1']]) / 60.0

        # altitude and segment bands
        if ref is not None:
            self.ax_alt.plot(times(ref), [s['h0'] for s in ref['segments']] + [ref['segments'][-1]['h1']], color=DESIGN, lw=1.0,
                             label='design', zorder=1)
        self.ax_alt.plot(t, [s['h0'] for s in segs] + [segs[-1]['h1']], color='k', lw=1.5, label=self._new('altitude'))
        for i, s in enumerate(segs):
            for ax in (self.ax_alt, self.ax_pow, self.ax_soc):
                ax.axvspan(s['t0'] / 60.0, s['t1'] / 60.0, color=colours[i], alpha=0.08, lw=0)
        segment_numbers(self.ax_alt, segs)
        self.ax_alt.set(xlabel=TIME, ylabel='altitude [m]', title='Altitude (segment numbers)')
        if ref is not None:
            self.ax_alt.legend(fontsize=7)

        # power (steps): total electrical, lift and propeller shaft
        tt = np.repeat(t, 2)[1:-1]
        if ref is not None:
            self.ax_pow.plot(np.repeat(times(ref), 2)[1:-1], steps(ref, 'P_elec'), color=DESIGN, lw=1.0, label='design: electrical',
                             zorder=1)
        self.ax_pow.plot(tt, steps(res, 'P_elec'), color='k', lw=1.5, label='electrical (total)')
        labels = res.get('labels') or {}               # (what lifts and what pushes: rotors, fans or both)
        self.ax_pow.plot(tt, steps(res, 'P_lift'), color='tab:purple', lw=1, ls='--',
                         label='%s (shaft)' % labels.get('lift', 'lift rotors'))
        self.ax_pow.plot(tt, steps(res, 'P_prop'), color='tab:brown', lw=1, ls='--',
                         label='%s (shaft)' % labels.get('prop', 'propeller'))
        self.ax_pow.set(xlabel=TIME, ylabel='power [kW]', title='Power')
        self.ax_pow.legend(fontsize=7)

        # state of charge
        soc = 100.0 * np.array([s['soc0'] for s in segs] + [segs[-1]['soc1']])
        ok = res['feasible']
        if ref is not None:
            self.ax_soc.plot(times(ref), 100.0 * np.array([s['soc0'] for s in ref['segments']] + [ref['segments'][-1]['soc1']]),
                             color=DESIGN, lw=1.0, label='design', zorder=1)
        self.ax_soc.plot(t, soc, color='tab:green' if ok else 'crimson', lw=1.8, label=self._new('state of charge'))
        self.ax_soc.axhline(100.0 * res['reserve'], color='crimson', ls=':', lw=1, label='reserve')
        if np.min(soc) < 0:
            self.ax_soc.axhline(0.0, color='k', lw=1)
        self.ax_soc.set(xlabel=TIME, ylabel='state of charge [%]',
                        ylim=(min(0.0, np.min(soc) - 5.0), 102),
                        title='Battery (%.0f Wh)' % res['E_batt'])
        self.ax_soc.legend(fontsize=7, loc='upper right')

        # energy per segment
        names = ['%d %s' % (i + 1, s['name']) for i, s in enumerate(segs)]
        y = np.arange(len(segs))
        self.ax_E.barh(y, [s['E'] for s in segs], color=colours)
        self.ax_E.set_yticks(y, names, fontsize=7)
        self.ax_E.invert_yaxis()
        self.ax_E.set(xlabel='energy [Wh]', title='Energy per segment (total %.0f Wh)' % res['E_used'])

        # power curve
        c = res['curve']
        if c is not None:
            self.ax_curve.plot(c['V'], c['P_elec'] / 1000.0, color='k', lw=1.5, label=self._new('electrical power'))
            if ref is not None and ref.get('curve') is not None:
                self.ax_curve.plot(ref['curve']['V'], ref['curve']['P_elec'] / 1000.0, color=DESIGN, lw=1.0, label='design',
                                   zorder=1)
            if np.isfinite(c['V_stall']):
                self.ax_curve.axvline(c['V_stall'], color='crimson', ls=':', lw=1, label='stall')
            self.ax_curve.plot(c['V_end'], c['P_end'] / 1000.0, 'o', color='tab:blue',
                               label='best endurance %.1f m/s' % c['V_end'])
            self.ax_curve.plot(c['V_range'], c['P_range'] / 1000.0, 's', color='tab:orange',
                               label='best range %.1f m/s' % c['V_range'])
            # best range: the line from the origin that touches the power curve
            v = c['V'][[0, -1]]
            self.ax_curve.plot(v, c['P_range'] / c['V_range'] * v / 1000.0, color='tab:orange',
                               lw=0.8, ls='--', label='tangent from origin')
            for s in segs:
                if s['kind'] in ('cruise', 'loiter'):
                    self.ax_curve.plot(s['V'], s['P_elec'] / 1000.0, 'x', color='k', ms=7)
            self.ax_curve.set_ylim(0, np.max(c['P_elec']) / 1000.0 * 1.15)
            self.ax_curve.set(xlabel='speed [m/s]', ylabel='electrical power [kW]',
                              title='%s level flight at %.0f m (× = mission)'
                                    % ('Wing-borne' if winged else 'Rotor-borne', c['h']))
            self.ax_curve.legend(fontsize=7)
        else:
            self.ax_curve.set_axis_off()

        # flight profile: altitude against distance
        x = np.array([s['x0'] for s in segs] + [segs[-1]['x1']]) / 1000.0
        if ref is not None:
            self.ax_prof.plot(np.array([s['x0'] for s in ref['segments']] + [ref['segments'][-1]['x1']]) / 1000.0,
                              [s['h0'] for s in ref['segments']] + [ref['segments'][-1]['h1']], color=DESIGN, lw=1.0,
                              label='design', zorder=1)
            self.ax_prof.legend(fontsize=7)
        self.ax_prof.plot(x, [s['h0'] for s in segs] + [segs[-1]['h1']], color='k', lw=1.5, marker='.', label=self._new('altitude'))
        self.ax_prof.set(xlabel='distance [km]', ylabel='altitude [m]', title='Flight profile')
        for ax in axes:
            ax.grid(True, lw=0.4, alpha=0.6)

        text = ('%s   %.1f min, %.2f km, %.0f of %.0f Wh used, state of charge at landing %.1f %% '
                '(reserve %.0f %%)   |   peak %.2f kW = %.1f C   |   range margin %+.1f km'
                % ('FEASIBLE' if ok else 'NOT FEASIBLE', res['t_total'] / 60.0, res['dist'],
                   res['E_used'], res['E_batt'], 100.0 * res['soc_end'], 100.0 * res['reserve'],
                   res['P_max'] / 1000.0, res['C_max'], res['range_margin']))
        if c is not None:
            text += ('\n%s at %.0f m: %sbest endurance %.1f m/s (%.0f W), '
                     'best range %.1f m/s (%.0f W, %.1f Wh/km)   |   mass %.2f kg, battery %.2f kg'
                     % ('Wing-borne' if winged else 'Rotor-borne (no main wing)', c['h'],
                        'stall %.1f m/s, ' % c['V_stall'] if np.isfinite(c['V_stall']) else '',
                        c['V_end'], c['P_end'], c['V_range'], c['P_range'],
                        c['P_range'] / c['V_range'] / 3.6, res['mass'], res['battery']['mass']))
        if res['empty_at']:
            text += ('   |   BATTERY EMPTY in segment %d (%s)'
                     % (res['empty_at'], segs[res['empty_at'] - 1]['name']))
        elif res['reserve_at']:
            text += ('   |   below the reserve from segment %d (%s)'
                     % (res['reserve_at'], segs[res['reserve_at'] - 1]['name']))
        stalled = [str(i + 1) for i, s in enumerate(segs) if 'STALLED' in s['note']]
        if stalled:
            text += '   |   WING STALLED in segment ' + ', '.join(stalled)
        for note in res.get('notes') or []:       # (more than the motors' largest shaft power)
            text += '\n' + note[:1].upper() + note[1:]
        self.summary.set(text)
        self.draw()

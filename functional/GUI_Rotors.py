'''
Results -> Rotors and Results -> Rotor Wake (Main.run_rotor, Main.run_wake; moved out of GUI_AIHELPHELPME.py and given
values to try in phase 3 of Docs/Results_Redesign_Plan.md).

Rotors: the design-mode curves of one rotor group over the collective, its blade angle of attack, and the simulator's
disk angle of attack and blade flapping.
  Thrust, Power, Figure of merit or efficiency   against the collective theta0
  Blade angle of attack                          against the radius, at the operating point
  Disk angle of attack, Blade flapping           of the simulator (when it ran for this group)
Rotor Wake: the crude prescribed wake of one rotor group, and the wakes on the airframe.
  Tip vortices, Tip vortex path (against the wake age), Disk inflow (against r/R), Inflow over the disk,
  Blade-vortex crossings, Wakes on the airframe

The cursor follows the collective on Rotors (the radius or the azimuth can be chosen over the slider), the wake age on
Rotor Wake (or r/R). Values to try, for the rotor group chosen: its speed [rpm] and collective (Apply puts them into the
group), the climb speed of the lift rotors or the flight speed of a propeller (Apply puts it into Flight & analysis),
and the rotor model (a setting of the tab, for every group; blank = the design's). Rotors are worked out again at once
(about a second); the wake too (about two seconds), with a button Recalculate beside.

rotor_selector(owner, parent), set_rotors(owner, names)   the drop-down of the rotor group
rotor_fields(tab), rotor_design(tab), rotor_values(tab, values), rotor_changes(tab, values)
                                                          the values to try, shared by the two tabs
RotorTab(parent): show(aircraft, result);  WakeTab(parent): show(aircraft, result, shapes)
'''
import copy
import tkinter as tk
from tkinter import ttk

import numpy as np

import Main
from BEM import DESIGN_MODELS, INFLOW_MODELS
from RotorWake import WAKE_MODELS
from GUI_Column import Field
from GUI_Common import ResultTab, hint, draw_shapes, shape_points

DESIGN = '0.6'


def rotor_selector(owner, parent):
    '''"Show rotor [name]" drop-down that redraws owner (and its values to try); sets owner.rotor and owner.rotor_box'''
    ttk.Label(parent, text='Show rotor').pack(side='left')
    owner.rotor = tk.StringVar()
    owner.rotor_box = ttk.Combobox(parent, textvariable=owner.rotor, state='readonly', width=12)
    owner.rotor_box.pack(side='left', padx=(4, 0))
    owner.rotor_box.bind('<<ComboboxSelected>>', lambda e: (owner.refresh_values(), owner.redraw()))


def set_rotors(owner, names):
    '''Fill the rotor drop-down of rotor_selector with the rotor groups of a result.'''
    owner.rotor_box['values'] = names
    if owner.rotor.get() not in names:
        owner.rotor.set(names[0] if names else '')


# --- values to try, shared by the two tabs ------------------------------------------------
def _group(tab):
    '''(the design, the analysis settings, the name and the dict of the rotor group chosen) of the last Calculate'''
    found = tab.context() if tab.context is not None else None
    if not found or not tab.rotor.get():
        return None
    aircraft, an = found
    rot = aircraft.get('rotors', {}).get(tab.rotor.get())
    return None if rot is None or 'rotor' not in an else (aircraft, an, tab.rotor.get(), rot)


def rotor_fields(tab):
    found = _group(tab)
    if found is None:
        return []
    aircraft, an, name, rot = found
    G, S = 'Rotor group "%s"' % name, 'Operating point'
    lift = rot['role'] == 'lift'
    trimmed = lift and an['rotor'].get('trim')
    out = [Field('rpm', 'Rotor speed', 'rpm', 10.0, 200000.0, section=G),
           Field('theta', 'Collective θ0' + (' (used when not trimmed)' if trimmed else ''), 'deg', -20.0, 60.0, section=G)]
    if lift:
        out.append(Field('climb', 'Climb speed of the lift rotors', 'm/s', -50.0, 100.0, section=S))
    else:
        out.append(Field('V', 'Flight speed (axial)', 'm/s', 0.0, 400.0, section=S))
    out.append(Field('model', 'Rotor model (every group)', '', 0.0, 0.0, kind='setting', section=S, choices=DESIGN_MODELS,
                     blank="the design's (Solvers)", compare=True))
    return out


def rotor_design(tab):
    found = _group(tab)
    if found is None:
        return {}
    aircraft, an, name, rot = found
    return dict(rpm=float(rot['rpm']), theta=float(rot['theta']), climb=float(an['rotor']['climb']),
                V=float(an['flight']['V']), model=None)


def rotor_values(tab, values):
    '''(the design, the flight condition, the rotor settings) with the values tried'''
    found = _group(tab)
    if found is None:
        raise ValueError('Press Calculate first')
    aircraft, an, name, _ = found
    ac = copy.deepcopy(aircraft)
    ac['rotors'][name].update({k: values[k] for k in ('rpm', 'theta') if k in values})
    flight, rotor = dict(an['flight']), dict(an['rotor'])
    if values.get('V') is not None:
        flight['V'] = values['V']
    if values.get('climb') is not None:
        rotor['climb'] = values['climb']
    if values.get('model') is not None:
        rotor['model'] = values['model']
    return ac, flight, rotor


def rotor_changes(tab, values):
    name = tab.rotor.get()
    out = {('rotors', name, k): values[k] for k in ('rpm', 'theta') if k in values}
    if 'climb' in values:
        out[('analysis', 'rotor', 'climb')] = values['climb']
    if 'V' in values:
        out[('analysis', 'flight', 'V')] = values['V']
    return out


def _run(compute):
    try:
        return compute()
    except (RuntimeError, ZeroDivisionError, FloatingPointError) as err:
        raise ValueError(str(err)) from None


class RotorTab(ResultTab):
    '''See the module notes.'''

    TITLE = 'Rotors'

    def __init__(self, parent):
        super().__init__(parent, top=self._controls, figsize=(7, 5.5))
        self.ax_T = self.fig.add_subplot(2, 3, 1)
        self.ax_P = self.fig.add_subplot(2, 3, 2)
        self.ax_eff = self.fig.add_subplot(2, 3, 3)
        self.ax_alpha = self.fig.add_subplot(2, 3, 4)
        self.ax_disk = self.fig.add_subplot(2, 3, 5, projection='polar')
        self.ax_beta = self.fig.add_subplot(2, 3, 6)
        self.plots.name(('Thrust', 'Power', 'Figure of merit or efficiency', 'Blade angle of attack', 'Disk angle of attack', 'Blade flapping'),
                        (self.ax_T, self.ax_P, self.ax_eff, self.ax_alpha, self.ax_disk, self.ax_beta))
        self.cbar = None
        self.result, self.aircraft = None, None

    def _controls(self, parent):
        frame = ttk.Frame(parent)
        rotor_selector(self, frame)
        hint(frame, 'Models: Design Parameters → Solvers.  Trim, sweep and simulator: → Flight & analysis')
        return frame

    def show(self, aircraft, result):
        self.aircraft, self.result = aircraft, result
        set_rotors(self, list(result['rotors']))
        self.set_text(result['log'])
        self.refresh_values()
        self.redraw()

    # --- values to try ----------------------------------------------------------------
    def whatif_fields(self):
        return rotor_fields(self)

    def whatif_design(self):
        return rotor_design(self)

    def whatif_compute(self, values):
        ac, flight, rotor = rotor_values(self, values)
        return _run(lambda: Main.run_rotor(ac, flight, rotor, weight=Main.run_weight(ac)))

    def whatif_changes(self, values):
        return rotor_changes(self, values)

    # --- drawing ----------------------------------------------------------------------
    def redraw(self):
        if self.cbar is not None:                 # before clearing its axes
            self.plots.unfollow()
            self.cbar.remove()
            self.cbar = None
        axes = (self.ax_T, self.ax_P, self.ax_eff, self.ax_alpha, self.ax_disk, self.ax_beta)
        for ax in axes:
            ax.clear()
        name = self.rotor.get()
        shown = self.showing()
        res = shown['rotors'].get(name) if shown else None
        if res is None:
            self.summary.set('No rotor group is included' if not name
                             else 'Rotor "%s" is not included' % name)
            self.draw()
            return

        op, sw = res['op'], res['sweep']
        lift = res['axis'] == 'up'
        mark = dict(marker='o', color='crimson', ls='')
        key, label = ('FM', 'Figure of merit') if lift else ('eta', 'Efficiency η')
        new = self.new_look()
        ref = ((self.reference() or {}).get('rotors') or {}).get(name)   # (the design, while values differ)
        if ref is not None:
            rs = ref['sweep']
            self.ax_T.plot(rs['theta'], rs['T'], color=DESIGN, lw=1.0, label='design', zorder=1)
            self.ax_P.plot(rs['theta'], rs['P'] / 1000.0, color=DESIGN, lw=1.0, label='design', zorder=1)
            self.ax_eff.plot(rs['theta'], rs[key], color=DESIGN, lw=1.0, label='design', zorder=1)
            self.ax_alpha.plot(ref['op']['r'], ref['op']['alpha_r'], color=DESIGN, lw=1.0, label='design', zorder=1)
        self.ax_T.plot(sw['theta'], sw['T'], label='thrust' if new else None)
        self.ax_T.plot(op['theta'], op['T'], **mark)
        if res['T_req'] is not None:
            self.ax_T.axhline(res['T_req'], color='crimson', ls=':', lw=1, label='weight share' if new else None)
        self.ax_P.plot(sw['theta'], sw['P'] / 1000.0, label='power' if new else None)
        self.ax_P.plot(op['theta'], op['P'] / 1000.0, **mark)
        self.ax_eff.plot(sw['theta'], sw[key], label=label.lower() if new else None)
        self.ax_eff.plot(op['theta'], op[key], **mark)
        self.ax_alpha.plot(op['r'], op['alpha_r'], label='α' if new else None)
        self.ax_alpha.axhline(res['alpha_stall'], color='crimson', ls=':', lw=1, label='stall')
        self.ax_alpha.legend(fontsize=8)
        self.ax_T.set(xlabel='θ0 [deg]', ylabel='T per rotor [N]', title='Thrust')
        self.ax_P.set(xlabel='θ0 [deg]', ylabel='P per rotor [kW]', title='Power')
        self.ax_eff.set(xlabel='θ0 [deg]', ylabel=label, title=label)
        self.ax_alpha.set(xlabel='r [m]', ylabel='α [deg]', title='Blade α at operating point')
        for ax in (self.ax_T, self.ax_P, self.ax_eff, self.ax_alpha, self.ax_beta):
            ax.grid(True, lw=0.4, alpha=0.6)
        if new:                                   # (names at the curve ends)
            for ax in (self.ax_T, self.ax_P, self.ax_eff):
                ax.legend(fontsize=8)

        text = ('%s: %d x %s, %s:   θ0 = %.2f° (θ.75 = %.2f°)   T = %.2f N each (%.1f N total)   '
                'P = %.0f W each (%.2f kW total)   %s   CT/σ = %.3f   M_tip = %.2f   |   '
                'airfoil: %s, Re = %.2e at 0.75 R'
                % (name, res['count'], 'lift rotor' if lift else 'propeller',
                   DESIGN_MODELS[op['method']], op['theta'], op['theta_75'], op['T'],
                   res['T_total'], op['P'], res['P_total'] / 1000.0,
                   'FM = %.3f' % op['FM'] if lift else 'η = %.3f at J = %.3f' % (op['eta'], op['J']),
                   op['CT_sigma'], op['M_tip'], res['airfoil'], op['Re_75']))

        sim = shown['sim']
        if sim is not None and sim.get('rotor') == name:
            self.ax_disk.set_axis_on()
            self.ax_beta.set_axis_on()
            psi = np.radians(np.append(sim['psi'], 360.0))
            amap = np.vstack([sim['alpha_map'], sim['alpha_map'][:1]])
            TH, RR = np.meshgrid(psi, sim['r'])
            lo, hi = np.percentile(amap, [1, 99])
            mesh = self.ax_disk.pcolormesh(TH, RR, amap.T, shading='gouraud', cmap='viridis',
                                           vmin=lo, vmax=hi)
            self.ax_disk.set_theta_zero_location('S')      # psi = 0 aft, nose up
            self.ax_disk.set_theta_direction(1)            # counter-clockwise
            self.ax_disk.set_yticklabels([])
            self.ax_disk.set_xticks(np.radians([0, 90, 180, 270]),
                                    ['ψ=0 aft', '90', 'nose', '270'], fontsize=7)
            self.ax_disk.set_title('Disk α [deg], advancing side right', fontsize=9)
            self.cbar = self.fig.colorbar(mesh, ax=self.ax_disk, shrink=0.9, pad=0.12)
            self.plots.follow(self.cbar.ax, self.ax_disk)
            self.ax_beta.plot(sim['psi'], sim['beta'])
            self.ax_beta.set(xlabel='ψ [deg]', ylabel='β [deg]', title='Blade flapping',
                             xticks=[0, 90, 180, 270, 360])
            text += ('\nSimulator (%s inflow)  V = %.1f m/s, μ = %.3f:   T = %.1f N   H = %.2f N   '
                     'Y = %.2f N   P = %.0f W   β0 = %.2f°   β1c = %.2f°   β1s = %.2f°   roll = %.2f N m   '
                     'pitch = %.2f N m'
                     % (INFLOW_MODELS[sim['inflow']], sim['V'], sim['mu'], sim['T'], sim['H'], sim['Y'],
                        sim['P'], sim['beta0'], sim['beta1c'], sim['beta1s'], sim['roll'], sim['pitch']))
        else:
            for ax in (self.ax_disk, self.ax_beta):
                ax.set_axis_off()
                ax.text(0.5, 0.5, 'Simulator not run for this rotor\n'
                                  '(Flight & analysis → Simulate rotor)',
                        transform=ax.transAxes, ha='center', va='center', color='gray', fontsize=8)
        self.summary.set(text)
        self.draw()


class WakeTab(ResultTab):
    '''See the module notes.'''

    TITLE = 'Rotor Wake'
    WHATIF_BUTTON = True                          # (the rotors and the wake: about two seconds)

    def __init__(self, parent):
        super().__init__(parent, top=self._controls, figsize=(7, 5.5))
        self.ax_3d = self.fig.add_subplot(2, 3, 1, projection='3d')
        self.ax_path = self.fig.add_subplot(2, 3, 2)
        self.ax_lam = self.fig.add_subplot(2, 3, 3)
        self.ax_map = self.fig.add_subplot(2, 3, 4, projection='polar')
        self.ax_bvi = self.fig.add_subplot(2, 3, 5, projection='polar')
        self.ax_side = self.fig.add_subplot(2, 3, 6)
        self.plots.name(('Tip vortices', 'Tip vortex path', 'Disk inflow', 'Inflow over the disk', 'Blade-vortex crossings', 'Wakes on the airframe'),
                        (self.ax_3d, self.ax_path, self.ax_lam, self.ax_map, self.ax_bvi, self.ax_side))
        self.cbars = []
        self.result, self.aircraft, self.shapes = None, None, []

    def _controls(self, parent):
        frame = ttk.Frame(parent)
        rotor_selector(self, frame)
        hint(frame, 'Wake model: Design Parameters → Solvers.  Wake settings: → Flight & analysis')
        return frame

    def show(self, aircraft, result, shapes):
        self.aircraft, self.result, self.shapes = aircraft, result, shapes
        set_rotors(self, list(result['rotors']))
        self.set_text(result['log'])
        self.refresh_values()
        self.redraw()

    # --- values to try ----------------------------------------------------------------
    def whatif_fields(self):
        return rotor_fields(self)

    def whatif_design(self):
        return rotor_design(self)

    def whatif_compute(self, values):
        ac, flight, rotor = rotor_values(self, values)
        an = self.context()[1]

        def both():
            rotors = Main.run_rotor(ac, flight, rotor, weight=Main.run_weight(ac))
            return Main.run_wake(ac, flight, an['wake'], rotor=rotors)
        return _run(both)

    def whatif_changes(self, values):
        return rotor_changes(self, values)

    # --- drawing ----------------------------------------------------------------------
    def redraw(self):
        self.plots.unfollow()
        for cb in self.cbars:                     # before clearing their axes
            cb.remove()
        self.cbars = []
        axes = (self.ax_3d, self.ax_path, self.ax_lam, self.ax_map, self.ax_bvi, self.ax_side)
        for ax in axes:
            ax.clear()
            ax.set_axis_on()
        name = self.rotor.get()
        shown = self.showing()
        res = shown['rotors'].get(name) if shown else None
        self.draw_side()
        if res is None:
            self.summary.set('No rotor group has a wake' if not name
                             else 'Rotor "%s" is not included or has no thrust' % name)
            for ax in axes[:-1]:
                ax.set_axis_off()
            self.draw()
            return
        wake, disk, bvi, op = res['wake'], res['disk'], res['bvi'], res['op']
        rot = self.aircraft['rotors'][name]
        R = rot['R']

        # 3D tip vortices of the first rotor, in its hub frame (R units)
        first = res['copies'][0]
        q = (first['filaments'] - np.asarray(first['hub'])) @ first['basis'] / R
        t = np.linspace(0.0, 2.0 * np.pi, 73)
        self.ax_3d.plot(np.cos(t), np.sin(t), 0 * t, color='0.4', lw=1.5)
        for k in range(len(q)):
            self.ax_3d.plot(q[k, :, 0], q[k, :, 1], q[k, :, 2], lw=0.9)
        span = np.ptp(q.reshape(-1, 3), axis=0)
        self.ax_3d.set_box_aspect(np.maximum(span, 0.3))
        self.ax_3d.set_xlabel('x/R (aft)', fontsize=7, labelpad=-6)
        self.ax_3d.set_ylabel('y/R', fontsize=7, labelpad=-6)
        self.ax_3d.set_zlabel('z/R', fontsize=7, labelpad=-6)
        self.ax_3d.tick_params(labelsize=6, pad=-2)
        self.ax_3d.set_title('Tip vortices (hub frame)', fontsize=9)

        # path against wake age
        age = np.degrees(wake['age'])
        self.ax_path.plot(age, wake['r'], label='r/R (contraction)')
        self.ax_path.plot(age, wake['z'], label='z/R (descent)')
        if wake['mu'] > 0:
            self.ax_path.plot(age, wake['xc'], label='xc/R (aft drift)')
        a_b = np.degrees(wake['miss_age'])
        self.ax_path.axvline(a_b, color='crimson', ls=':', lw=1, label='next blade')
        self.ax_path.plot(a_b, wake['miss_z'] / R, 'o', color='crimson')
        self.ax_path.set(xlabel='wake age ψw [deg]', ylabel='[R]', title='Tip vortex path')
        self.ax_path.legend(fontsize=7)

        # inflow: wake vs BEM vs momentum
        ref = ((self.reference() or {}).get('rotors') or {}).get(name)   # (the design, while values differ)
        if ref is not None:
            self.ax_lam.plot(ref['disk']['x'], ref['disk']['lam_r'], color=DESIGN, lw=1.0, label='design: wake (mean)', zorder=1)
        self.ax_lam.fill_between(disk['x'], disk['lam_min'], disk['lam_max'], alpha=0.2,
                                 label='wake (min-max over ψ)')
        self.ax_lam.plot(disk['x'], disk['lam_r'], label='wake (mean over ψ)')
        self.ax_lam.plot(op['x'], op['lam_r'] - op['lam_c'], '--', label='BEM (axial design)')
        self.ax_lam.axhline(wake['lam_i'], color='0.4', ls=':', lw=1, label='momentum')
        hi = max(np.percentile(disk['lam_max'], 95), np.max(op['lam_r'] - op['lam_c'])) * 1.3
        self.ax_lam.set_ylim(min(0.0, np.min(disk['lam_r'])) * 1.3, hi)
        self.ax_lam.set(xlabel='r/R', ylabel='induced inflow λi', title='Disk inflow')
        self.ax_lam.legend(fontsize=7)

        # disk inflow map (same orientation as the Rotors tab)
        psi = np.radians(np.append(disk['psi'], 360.0))
        lmap = np.vstack([disk['lam_map'], disk['lam_map'][:1]])
        TH, RR = np.meshgrid(psi, disk['x'])
        lo, hi = np.percentile(lmap, [2, 98])
        mesh = self.ax_map.pcolormesh(TH, RR, lmap.T, shading='gouraud', cmap='viridis',
                                      vmin=lo, vmax=hi)
        self.cbars.append(self.fig.colorbar(mesh, ax=self.ax_map, shrink=0.9, pad=0.12))
        self.plots.follow(self.cbars[-1].ax, self.ax_map)
        ticks = (['ψ=0 aft', '90', 'nose', '270'] if res['axis'] == 'up'
                 else ['ψ=0', '90', '180', '270'])
        for ax in (self.ax_map, self.ax_bvi):
            ax.set_theta_zero_location('S')       # psi = 0 aft, nose up
            ax.set_theta_direction(1)             # counter-clockwise
            ax.set_ylim(0.0, 1.0)
            ax.set_yticklabels([])
            ax.set_xticks(np.radians([0, 90, 180, 270]), ticks, fontsize=7)
        self.ax_map.set_title('Wake λi over the disk' + ('' if wake['mu'] > 0 else
                              '\n(one instant, blade 1 at ψ = 0)'), fontsize=9)

        # blade-vortex crossings
        if bvi['count']:
            close = np.clip(np.abs(bvi['miss_c']), 0.0, 3.0)
            size = 6.0 + 40.0 * np.cos(np.radians(bvi['angle'])) ** 2
            sc = self.ax_bvi.scatter(np.radians(bvi['psi']), bvi['r'], c=close, s=size,
                                     cmap='magma', vmin=0.0, vmax=3.0, ec='none')
            st = bvi['strong']
            if np.any(st):
                self.ax_bvi.scatter(np.radians(bvi['psi'][st]), bvi['r'][st], s=60,
                                    fc='none', ec='cyan', lw=1.2)
            self.cbars.append(self.fig.colorbar(sc, ax=self.ax_bvi, shrink=0.9, pad=0.12,
                                                label='|miss| / c_tip'))
            self.plots.follow(self.cbars[-1].ax, self.ax_bvi)
        self.ax_bvi.set_title('Blade-vortex crossings\n(big = parallel, ring = strong)', fontsize=9)

        text = ('%s, %s wake: Γ = %.3f m²/s   χ = %.1f°   μ = %.3f   λi: momentum %.4f, wake %.4f (×%.2f)   '
                'first passage %.1f mm %s (%.2f c) at r/R = %.2f, core %.1f mm'
                % (name, WAKE_MODELS[wake.get('model', 'landgrebe')].split(' (')[0], wake['Gamma'],
                   wake['chi'], wake['mu'], wake['lam_i'], disk['lam_mean'],
                   disk['ratio'], abs(wake['miss_z']) * 1e3,
                   'below' if wake['miss_z'] < 0 else 'above', abs(wake['miss_c']),
                   wake['miss_r'], wake['rc_miss'] * 1e3))
        c = bvi['closest']
        text += '\nBVI: %d crossings, %d strong' % (bvi['count'], bvi['n_strong'])
        if c is not None:
            text += ('   closest %.2f c at ψ = %.0f°, r/R = %.2f, %.0f° from parallel'
                     % (abs(c['miss_c']), c['psi'], c['r'], c['angle']))
        hits = [i for i in shown['interactions'] if i['source'].split(' #')[0] == name]
        if hits:
            text += '   |   wake hits: ' + ', '.join(sorted({i['target'] for i in hits}))
        self.summary.set(text)
        self.draw()

    def draw_side(self):
        '''Side view of the airframe with every rotor wake (tip vortices, tube edges).'''
        ax = self.ax_side
        if not self.shapes:
            return
        draw_shapes(ax, self.shapes, 0, 2)
        P = shape_points(self.shapes)
        shown = self.showing()
        for i, (name, res) in enumerate(shown['rotors'].items() if shown else ()):
            col = 'C%d' % (i % 10)
            for j, copy_ in enumerate(res['copies']):
                F = copy_['filaments']
                for k in range(len(F)):
                    ax.plot(F[k, :, 0], F[k, :, 2], color=col, lw=0.5, alpha=0.6)
                for e in copy_['edges']:
                    ax.plot(e[:, 0], e[:, 2], color=col, ls='--', lw=0.9,
                            label=name if (j == 0 and e is copy_['edges'][0]) else None)
        ax.set_xlim(P[:, 0].min() - 0.6, P[:, 0].max() + 0.8)
        ax.set_ylim(P[:, 2].min() - 0.9, P[:, 2].max() + 0.4)
        ax.set_aspect('equal', adjustable='box')
        ax.set(xlabel='x (aft) [m]', ylabel='z (up) [m]', title='Wakes on the airframe (side)')
        ax.grid(True, lw=0.4, alpha=0.6)
        if shown and shown['rotors']:
            ax.legend(fontsize=7, loc='lower left')

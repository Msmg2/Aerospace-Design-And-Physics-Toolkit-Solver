'''
GUI for the ADAPTS design code (Tkinter + matplotlib): the main window,
the previews and the result tabs of the Analyse mode. The Design Parameters
inputs are in GUI_Design.py, the Design mode in GUI_Inverse.py, the start screen
in GUI_Start.py.
Start it through the master file:  python Main.py  (python GUI_AIHELPHELPME.py
works too)
(the two earlier GUIs are kept in Legacy:  python Main.py --legacy-gui
 and  python Main.py --legacy-gui-v2)

What is on the screen can be chosen with the View list and the menu Show / hide at the
top right (GUI_ViewBar.py), and kept as presets (GUI_View.py): the parts of the result
tabs, whole tabs, the 3D view and the previews; the plots of the open view with the button
Plots (GUI_PlotList.py). The summary of the result tabs can stand beside the plots
(GUI_Summary.py). The dividers belong to the view.

The window has two modes, chosen on the start screen and with the two buttons at
the top left. Each has its own toolbar, design and inputs; F5, Undo and Redo act
on the open one:
    Analyse (A -> B)   geometry in, performance out: the layout below
    Design (B -> A)    requirements in, geometry out: GUI_Inverse.InverseMode
They meet in two places only: the Design mode can copy the design open in Analyse
as its baseline, and its button Open in Analyse puts the new design there
(open_from_design).

Layout of the Analyse mode
-> Toolbar: Design type (Fixed Wing / Quadcopter: it swaps
   the main body between the fuselage and the multicopter frame), Calculate
   (F5), Reset defaults, Undo / Redo (Ctrl+Z / Ctrl+Y), Save / Load inputs,
   New from template, Export results (every result table of the last
   Calculate to CSV files, Main.export_csv)
-> Design Parameters : three panels (drag the dividers to resize)
       top left     the inputs (GUI_Design.DesignPanel): the component list
                    with its Add drop-down and the parameters of the selected
                    component, plus the Point masses, Materials, Airfoils,
                    Mission, Flight & analysis and Solvers sub-tabs
       bottom left  3D model of the design (drag to rotate, standard views);
                    the selected component is highlighted
       right        live 2D preview: top / side view, mass and CG; while the
                    Airfoils sub-tab is open, the lift curve and drag polar
                    of the selected airfoil instead
   The previews update as you type.
-> Results : result sub-tabs; their top rows only change the view
       Weight & CG (with the moments of inertia; GUI_Weight.py), Aerodynamics (each
       surface and the whole aircraft; GUI_Aero.py), Stability (wing-borne flight: the
       Static, Derivatives, CG sweep and Modes & timescales views, in
       GUI_Stability.py; hover: the views of GUI_Hover.py; transition /
       forward flight: the views of GUI_Forward.py), Performance (speeds,
       climb, turns, take-off and landing, in GUI_Performance.py), Rotors and
       Rotor Wake (GUI_Rotors.py), Ducted fans (GUI_Fans.py), Mission
       (GUI_Mission.py), Materials (mass by material; GUI_Weight.py), AeroElasticity
       (placeholder; GUI_Placeholder.py).
       In the new look several tabs offer values to try (GUI_Column.py); Apply
       puts them into the design or the analysis settings (apply_values)
-> Multicopter : hover thrust of every lift rotor from the CG balance, and
   for a Quadcopter-type design the frame checks (arm stress, deflection,
   vibration against the rotor speed, mass and drag; GUI_Multicopter.py)

Calculate reads the aircraft dict and the analysis settings from the inputs
and calls Main.run_weight, run_aero, run_rotor, run_wake, run_frame, run_fans,
run_stability, run_hover, run_mission and run_performance (an error in one of the last four only blanks
its own tab), so the GUI never calls the analysis modules directly. Drawings use
Main.drawing. Main.run_forward has its own button (Results -> Stability ->
Transition / forward flight, run_forward below), because it takes 10 to 20 s.

Save inputs... / Load inputs... write and read a JSON file with the same
structure as Main.AIRCRAFT (the design's own materials and airfoils, polar
tables included, and its solvers) plus an 'analysis' entry with the Flight &
analysis and Mission settings, so a saved design can also be run from a
script: Main.run_weight(json.load(open('design.json'))). Designs saved by
the earlier GUIs still load (Main.upgrade converts them; their parts keep
their own densities and airfoil parameters, and the models they chose in
Flight & analysis become the global defaults of the Solvers tab).
The same two buttons write and read a parameter sheet (a CSV file, one row per
input; Design/ParameterSheet.py, Docs/Parameter_Sheet_Plan.md) when its name
ends in .csv (GUI_SheetDialog.py); New from template also writes a blank sheet
and opens the example sheets of Library/sheets. A sheet with a spec part is
worked out by the estimates of Design/Sheet: after the load a window lists every
estimate with its rule, and the Console tab keeps the list as the log
"Parameter sheet". App(open_file=...) opens a file at the start
(python Main.py --import FILE).
'''
import os
import sys
import json
import time
import types
import traceback
import tkinter as tk
from tkinter import ttk, messagebox, filedialog

import numpy as np
import matplotlib
matplotlib.use('TkAgg')
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from mpl_toolkits.mplot3d import proj3d
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

# Run on its own (python GUI_AIHELPHELPME.py) or imported by a script in this
# folder, only this folder is on the import path: add Main and its analysis
# folders when they are missing, as Main.py does.
_MAIN = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for _folder in ('', 'Aerodynamics', 'Structures', 'Controls', 'Design', 'Propulsion',
                'functional', 'existingdata'):
    _path = os.path.normpath(os.path.join(_MAIN, _folder))
    if _path not in sys.path:
        sys.path.insert(0, _path)

import Main
import Aerodynamics as AE
import AirfoilLibrary as AFL
from Geometry import convex_hull
from Aerodynamics import METHOD_LABELS
from BEM import DESIGN_MODELS, INFLOW_MODELS
from RotorWake import WAKE_MODELS
from GUI_Design import DesignPanel, parse, fmt
import GUI_Help as HELP
import GUI_SheetDialog as SHEET
# shared by the result tabs (GUI_Common.py); the Stability tab is in GUI_Stability.py
from GUI_Common import (SELECTED, FAN_EDGE, embed_figure, draw_shapes, draw_views, ResultTab, hint, Divider, put_values,
                        split_changes, shape_points)
from GUI_Stability import StabilityTab
from GUI_Performance import PerformanceTab
from GUI_Fans import FanTab
from GUI_Mission import MissionTab, segment_numbers, SHORT_SEGMENT
from GUI_Rotors import RotorTab, WakeTab
from GUI_Aero import AeroTab, method_label
from GUI_Weight import WeightTab, MaterialsTab
from GUI_Multicopter import MulticopterTab
from GUI_Placeholder import PlaceholderTab, PLACEHOLDERS
from GUI_ConsoleTab import ConsoleTab
from GUI_Inverse import InverseMode
from GUI_Start import ModeSwitch, StartScreen
from GUI_View import DIVIDERS, Presets, TEXT_SIZES, tab_key
from GUI_ViewBar import ViewBar


# ------------------------------------------------------------------------------
# Drawing helpers
# ------------------------------------------------------------------------------
class PreviewPanel(ttk.Frame):
    '''
    Live geometry preview of the Design Parameters: top and side view, mass and CG, or the selected
    airfoil while the Airfoils tab is open.
    '''

    def __init__(self, parent):
        super().__init__(parent, padding=(10, 8, 6, 6))
        self.columnconfigure(0, weight=1)
        self.rowconfigure(2, weight=1)
        self.heading = tk.StringVar(value='Geometry preview')
        ttk.Label(self, textvariable=self.heading, font=('Segoe UI', 11, 'bold')).grid(
            row=0, column=0, sticky='w')
        self.info = tk.StringVar(value='')
        self.info_label = ttk.Label(self, textvariable=self.info, wraplength=500, justify='left')
        self.info_label.grid(row=1, column=0, sticky='w', pady=(2, 6))
        self.bind('<Configure>', lambda e: self.info_label.configure(wraplength=max(250, e.width - 30)))
        self.fig = Figure(figsize=(4, 4), layout='constrained')
        self.top = self.fig.add_subplot(2, 1, 1)
        self.side = self.fig.add_subplot(2, 1, 2)
        self.canvas = embed_figure(self.fig, self, size=(300, 300))
        self.canvas.get_tk_widget().grid(row=2, column=0, sticky='nsew')
        toolbar_frame = ttk.Frame(self)
        toolbar_frame.grid(row=3, column=0, sticky='ew')
        NavigationToolbar2Tk(self.canvas, toolbar_frame).update()

    def show(self, shapes, weight, selected=None):
        self.heading.set('Geometry preview')
        for ax in (self.top, self.side):
            ax.set_axis_on()
        draw_views(self.fig, self.top, self.side, shapes, weight, selected)
        CG = weight['CG']
        self.info.set('Total mass %.3f kg     CG = (%.3f, %.3f, %.3f) m\n'
                      'Updates as you type; press Calculate (F5) for the analyses.'
                      % (weight['W'], CG[0], CG[1], CG[2]))
        self.info_label.configure(foreground='')
        self.canvas.draw_idle()

    def show_error(self, message):
        self.info.set('Preview not updated: %s' % message)
        self.info_label.configure(foreground='crimson')

    def show_airfoil(self, name, definition, used=''):
        '''
        Plot an airfoil of the design instead of the geometry (while the
        Airfoils tab is open): lift curve and drag polar, one line per
        Reynolds number of a tabulated airfoil, with the straight line the
        wing solvers fit to each polar and its Cl_max.
        '''
        top, side = self.top, self.side
        for ax in (top, side):
            ax.clear()
            ax.set_aspect('auto')
        for leg in self.fig.legends:
            leg.remove()
        self.info_label.configure(foreground='')
        self.heading.set('Airfoil preview')
        if definition is None:
            self.info.set('Select an airfoil of this design to plot it here.')
            top.set_axis_off()
            side.set_axis_off()
            self.canvas.draw_idle()
            return
        try:
            foil = AFL.build(definition, name)
        except (ValueError, KeyError, TypeError) as err:
            self.show_error(str(err))
            self.canvas.draw_idle()
            return
        top.set_axis_on()
        side.set_axis_on()
        if foil['kind'] == 'table':
            cd_show = 0.0
            for i, p in enumerate(foil['polars']):
                col, fit = 'C%d' % (i % 10), p['fit']
                top.plot(np.degrees(p['alpha']), p['Cl'], color=col, lw=1.5, label='Re = %.3g' % p['Re'])
                a = np.array([fit['aL0'] - np.deg2rad(2.0), fit['a_stall']])
                top.plot(np.degrees(a), fit['a0'] * (a - fit['aL0']), color=col, lw=0.8, ls='--')
                top.plot(np.degrees(fit['a_stall']), fit['Cl_max'], 'o', color=col, ms=5)
                side.plot(p['Cd'], p['Cl'], color=col, lw=1.5)
                cd_show = max(cd_show, 6.0 * fit['Cd_min'])
            side.set_xlim(0.0, cd_show)
            what = ('%s: %s\nDashed: the straight line the wing solvers use; dot: Cl_max. Beyond the '
                    'tabulated angles the curves are continued with a flat plate model; at an end '
                    'without a stall the lift first follows the slope of the dashed line up to an '
                    'estimated stall.' % (name, AFL.summary(definition)))
        else:
            a = np.linspace(-15.0, 25.0, 161)
            Cl, Cd, _ = AE.SectionCoefficients(foil, np.deg2rad(a))
            top.plot(a, Cl, color='C0', lw=1.5, label='simple model')
            side.plot(Cd, Cl, color='C0', lw=1.5)
            what = ('%s: %s\nSimple model: a straight lift curve up to Cl_max. Its drag polynomial is '
                    'used by rotors; wings use a skin friction estimate.' % (name, AFL.summary(definition)))
        top.set(xlabel='α [deg]', ylabel='Cl')
        top.set_title('Lift curve', fontsize=10)
        side.set(xlabel='Cd', ylabel='Cl')
        side.set_title('Drag polar', fontsize=10)
        for ax in (top, side):
            ax.grid(True, lw=0.4, alpha=0.6)
        top.legend(fontsize=8)
        self.info.set(what + ('\n' + used if used else ''))
        self.canvas.draw_idle()


class View3DPanel(ttk.Frame):
    '''
    3D model of the design (parallel projection): drag to rotate, right-drag
    to zoom, and buttons for the standard views. The three axes have the same
    scale; the selected component is drawn in orange. The rotation is kept
    when the model is redrawn, and the model is fitted to the panel again
    after every rotation.
    '''

    # (name, elevation, azimuth): Top has the nose up, Side the nose to the left
    VIEWS = (('Iso', 25, -125), ('Top', 90, 0), ('Side', 0, -90), ('Front', 0, 180))
    MARGIN = 0.55                                 # room for tick and axis labels [in]

    def __init__(self, parent):
        super().__init__(parent, padding=(10, 6, 6, 0))
        self.columnconfigure(0, weight=1)
        self.rowconfigure(1, weight=1)
        head = ttk.Frame(self)
        head.grid(row=0, column=0, sticky='ew')
        ttk.Label(head, text='3D view', font=('Segoe UI', 11, 'bold')).pack(side='left')
        ttk.Label(head, text='drag to rotate, right-drag to zoom',
                  foreground='gray').pack(side='left', padx=(10, 0))
        for name, elev, azim in reversed(self.VIEWS):
            ttk.Button(head, text=name, width=6,
                       command=lambda e=elev, a=azim: self.set_view(e, a)).pack(side='right', padx=(4, 0))
        self.fig = Figure(figsize=(4, 3))
        self.ax = self.fig.add_axes([0.0, 0.0, 1.0, 1.0], projection='3d', proj_type='ortho')
        self.canvas = embed_figure(self.fig, self, size=(300, 200))
        self.canvas.get_tk_widget().grid(row=1, column=0, sticky='nsew')
        self.canvas.mpl_connect('resize_event', lambda e: self.fit())
        self.canvas.mpl_connect('button_release_event', lambda e: self.refit())
        self.shapes, self.weight, self.selected = [], None, None
        self._size = np.ones(3)
        self.ax.view_init(*self.VIEWS[0][1:])
        self.draw()

    def set_view(self, elev, azim):
        self.ax.view_init(elev=elev, azim=azim)
        self.refit()

    def show(self, shapes, weight=None, selected=None):
        '''Draw the shapes of Main.drawing, the CG of a run_weight result, and highlight a component.'''
        self.shapes, self.weight, self.selected = shapes, weight, selected
        self.draw()

    def refit(self):
        self.fit()
        self.canvas.draw_idle()

    def fit(self):
        '''
        Zoom so that the model fills the panel at the current rotation.
        matplotlib draws a 3D plot inside a centred square as high as the
        panel, which wastes a wide panel; here the zoom is set from the
        outline of the axis box as seen on the screen, leaving MARGIN for
        the tick and axis labels.
        '''
        ax = self.ax
        w, h = self.fig.get_size_inches() * self.fig.dpi
        margin = self.MARGIN * self.fig.dpi
        if min(w, h) <= 2.5 * margin:
            return                                # not laid out yet
        ax.set_box_aspect(self._size, zoom=1.0)
        lims = (ax.get_xlim3d(), ax.get_ylim3d(), ax.get_zlim3d())
        corners = np.array([[x, y, z] for x in lims[0] for y in lims[1] for z in lims[2]])
        xs, ys, _ = proj3d.proj_transform(corners[:, 0], corners[:, 1], corners[:, 2], ax.get_proj())
        scale = min(w, h) / ax.viewLim.width      # projected units -> pixels at zoom 1
        zoom = min((w - 2 * margin) / max(np.ptp(xs) * scale, 1.0),
                   (h - 2 * margin) / max(np.ptp(ys) * scale, 1.0))
        zoom = float(np.clip(zoom, 0.3, 8.0))
        ax.set_box_aspect(self._size, zoom=zoom)
        # an axis seen end-on (the standard views): its tick labels would pile
        # up on one point, so leave them out
        for axis, k in ((ax.xaxis, 4), (ax.yaxis, 2), (ax.zaxis, 1)):
            length = np.hypot(xs[k] - xs[0], ys[k] - ys[0]) * scale * zoom
            axis.set_tick_params(label1On=bool(length > 0.4 * margin))
            axis.label.set_visible(bool(length > 0.4 * margin))

    def draw(self):
        ax = self.ax
        elev, azim = ax.elev, ax.azim
        ax.clear()
        free = dict(clip_on=False)                # the model may be wider than the square 3D axes
        for item in self.shapes:
            sel = item['name'] == self.selected
            if item['type'] == 'body':
                for g in item['grids']:
                    ax.plot_surface(g[..., 0], g[..., 1], g[..., 2], color=SELECTED if sel else '0.8',
                                    alpha=0.85, linewidth=0, rstride=2, cstride=2, shade=True, **free)
            elif item['type'] == 'surface':
                ax.add_collection3d(Poly3DCollection(
                    item['polys'], facecolor=(1.0, 0.5, 0.05, 0.6) if sel else (0.12, 0.47, 0.71, 0.45),
                    edgecolor=SELECTED if sel else 'tab:blue', linewidths=1.0, **free))
            elif item['type'] == 'rotor':
                ax.add_collection3d(Poly3DCollection(
                    item['polys'], facecolor=(1.0, 0.5, 0.05, 0.4) if sel else (0.58, 0.40, 0.74, 0.25),
                    edgecolor=SELECTED if sel else 'tab:purple', linewidths=1.0, **free))
            elif item['type'] == 'fan':           # the duct, and the hub disc inside it
                for g in item['grids']:
                    ax.plot_surface(g[..., 0], g[..., 1], g[..., 2], color=SELECTED if sel else FAN_EDGE,
                                    alpha=0.6, linewidth=0, shade=True, **free)
                if item['polys']:
                    ax.add_collection3d(Poly3DCollection(item['polys'], facecolor=(0.3, 0.3, 0.3, 0.7),
                                                         edgecolor='0.3', linewidths=0.5, **free))
            elif item['type'] == 'frame':
                ax.add_collection3d(Poly3DCollection(
                    item['polys'], facecolor=(1.0, 0.5, 0.05, 0.6) if sel else (0.6, 0.6, 0.6, 0.7),
                    edgecolor='0.3', linewidths=0.8, **free))
                for a, b, _ in item['lines']:
                    ax.plot([a[0], b[0]], [a[1], b[1]], [a[2], b[2]], color=SELECTED if sel else '0.25',
                            lw=3.0, solid_capstyle='round', **free)
            elif item['type'] == 'mass':
                P = np.array(item['points'])
                ax.scatter(P[:, 0], P[:, 1], P[:, 2], color='k', s=14, depthshade=False, **free)
        if self.weight is not None:
            CG = self.weight['CG']
            ax.scatter([CG[0]], [CG[1]], [CG[2]], color='crimson', marker='X', s=90,
                       edgecolors='k', depthshade=False, **free)

        # the same scale on the three axes, with a box that is never paper thin
        P = shape_points(self.shapes)
        lo, hi = P.min(axis=0), P.max(axis=0)
        size = np.maximum(hi - lo, 0.18 * np.max(hi - lo))
        size = np.maximum(size, 0.2)
        centre = 0.5 * (lo + hi)
        ax.set_xlim(centre[0] - 0.52 * size[0], centre[0] + 0.52 * size[0])
        ax.set_ylim(centre[1] - 0.52 * size[1], centre[1] + 0.52 * size[1])
        ax.set_zlim(centre[2] - 0.52 * size[2], centre[2] + 0.52 * size[2])
        self._size = size
        ax.set_xlabel('x aft [m]', fontsize=8)
        ax.set_ylabel('y right [m]', fontsize=8)
        ax.set_zlabel('z up [m]', fontsize=8)
        ax.tick_params(labelsize=7)
        ax.locator_params(nbins=4)
        ax.view_init(elev=elev, azim=azim)        # keep the user's rotation
        ax.set_box_aspect(size)
        self.refit()


# ------------------------------------------------------------------------------
# Main window (the result tabs are in their own files: GUI_Weight, GUI_Aero, GUI_Stability, GUI_Performance,
# GUI_Rotors, GUI_Fans, GUI_Mission, GUI_Multicopter, GUI_Placeholder; ResultTab and hint in GUI_Common)
# ------------------------------------------------------------------------------
class App(tk.Tk):
    '''The window. mode: 'analyse' or 'design' opens that mode at once, None shows the start screen;
    open_file: a design file or a parameter sheet the Analyse mode opens at the start.'''

    def __init__(self, mode=None, open_file=None):
        super().__init__()
        self.title('ADAPTS')
        self.geometry('1500x920')
        self.minsize(1100, 700)
        self.columnconfigure(0, weight=1)
        self.rowconfigure(2, weight=1)
        self._preview_job = None
        self._calculated, self._stale = False, False
        self._shapes, self._weight = None, None

        style = ttk.Style(self)
        style.configure('Accent.TButton', font=('Segoe UI', 10, 'bold'), padding=(10, 3))
        style.configure('Main.TNotebook.Tab', font=('Segoe UI', 10, 'bold'), padding=(16, 5))

        # the modes and the status line, visible in both modes
        self.mode = None
        top = self.top_bar = ttk.Frame(self, padding=(6, 6, 6, 0))
        top.grid(row=0, column=0, sticky='ew')
        self.switch = ModeSwitch(top, self.show_mode)
        self.switch.pack(side='left')
        ttk.Button(top, text='Start screen', command=self.show_start).pack(side='left', padx=(4, 0))
        # (at the right end, and before the status line: a long message does not push it out)
        self.view_bar = ViewBar(top, Presets(), self.apply_view, self.view_tabs, self.view_here, self.set_status)
        self.view_bar.pack(side='right')
        self.status = tk.StringVar(value='')
        self.status_label = ttk.Label(top, textvariable=self.status)
        self.status_label.pack(side='left', padx=14)

        # the toolbar of the Analyse mode
        bar = self.analyse_bar = ttk.Frame(self, padding=(6, 6, 6, 0))
        ttk.Label(bar, text='Design type', font=('Segoe UI', 10, 'bold')).pack(side='left')
        self.design_type = tk.StringVar(value=Main.DESIGNS['fixed_wing'])
        box = ttk.Combobox(bar, textvariable=self.design_type, values=list(Main.DESIGNS.values()),
                           state='readonly', width=24)
        box.pack(side='left', padx=(6, 0))
        box.bind('<<ComboboxSelected>>', lambda e: self.set_design())
        HELP.info(bar, 'Design type').pack(side='left', padx=(3, 0))
        ttk.Separator(bar, orient='vertical').pack(side='left', fill='y', padx=10)
        ttk.Button(bar, text='▶  Calculate  (F5)', style='Accent.TButton',
                   command=self.calculate_and_show).pack(side='left')
        ttk.Button(bar, text='Reset defaults', command=self.reset).pack(side='left', padx=(6, 0))
        ttk.Separator(bar, orient='vertical').pack(side='left', fill='y', padx=10)
        self.undo_button = ttk.Button(bar, text='↶ Undo', width=8, command=self.undo, state='disabled')
        self.undo_button.pack(side='left')
        self.redo_button = ttk.Button(bar, text='↷ Redo', width=8, command=self.redo, state='disabled')
        self.redo_button.pack(side='left', padx=(6, 0))
        ttk.Separator(bar, orient='vertical').pack(side='left', fill='y', padx=10)
        ttk.Button(bar, text='Save inputs...', command=self.save_inputs).pack(side='left')
        ttk.Button(bar, text='Load inputs...', command=self.load_inputs).pack(side='left', padx=(6, 0))
        menu_button = ttk.Menubutton(bar, text='New from template')
        menu = tk.Menu(menu_button, tearoff=False)
        for key, label in Main.TEMPLATES.items():
            menu.add_command(label=label, command=lambda k=key: self.new_from_template(k))
        menu.add_separator()                      # (a blank parameter sheet, and the examples of Library/sheets)
        menu.add_command(label='Blank parameter sheet...', command=self.blank_sheet)
        for label, path in SHEET.examples().items():
            menu.add_command(label=label, command=lambda p=path: self.open_example(p))
        menu_button['menu'] = menu
        menu_button.pack(side='left', padx=(6, 0))
        ttk.Button(bar, text='Export results...', command=self.export_results).pack(side='left', padx=(6, 0))

        self.main = ttk.Notebook(self, style='Main.TNotebook')

        # Design Parameters, three panels (drag the dividers to resize):
        #   inputs (top left) | 2D preview (right)
        #   3D view (bottom left)
        design = ttk.Frame(self.main)
        pane = ttk.PanedWindow(design, orient='horizontal')
        pane.pack(fill='both', expand=True, pady=(6, 0))
        left = ttk.PanedWindow(pane, orient='vertical')
        self._reynolds = {}                       # {component: (Reynolds number, where)} of the last Calculate
        self._results = None                      # the last calculated results (for the CSV export)
        self.design = DesignPanel(left, on_change=self.on_edit, on_select=self.on_select,
                                  on_view=self.on_view, on_note=self.set_status,
                                  on_history=self.history_changed)
        self.view3d = View3DPanel(left)
        self.preview = PreviewPanel(pane)
        self.dividers = dict(inputs_height=Divider(left, ((self.design, 3), (self.view3d, 2)), DIVIDERS['inputs_height']),
                             inputs_width=Divider(pane, ((left, 3), (self.preview, 2)), DIVIDERS['inputs_width']))

        # Results: one sub-tab per analysis
        results = ttk.Frame(self.main)
        self.results = ttk.Notebook(results)
        self.results.pack(fill='both', expand=True, pady=(6, 0))
        self.weight_tab = WeightTab(self.results)
        self.aero_tab = AeroTab(self.results)
        self.stability_tab = StabilityTab(self.results, run=self.run_forward)
        self.performance_tab = PerformanceTab(self.results)
        self.rotor_tab = RotorTab(self.results)
        self.wake_tab = WakeTab(self.results)
        self.fan_tab = FanTab(self.results)
        self.mission_tab = MissionTab(self.results)
        self.materials_tab = MaterialsTab(self.results)
        self.result_tabs = {tab.TITLE: tab for tab in (self.weight_tab, self.aero_tab, self.stability_tab, self.performance_tab, self.rotor_tab,
                                                       self.wake_tab, self.fan_tab, self.mission_tab, self.materials_tab)}
        for title, module, note in PLACEHOLDERS:
            self.result_tabs[title] = PlaceholderTab(self.results, title, module, note)
        for title, tab in self.result_tabs.items():
            self.results.add(tab, text='  %s  ' % title)
        # the new look's log of every analysis (the Classic look has it under the plots of each tab)
        self.console_tab = ConsoleTab(self.results, self._log_sources)
        self.results.add(self.console_tab, text='  %s  ' % ConsoleTab.TITLE)
        self.results.bind('<<NotebookTabChanged>>', lambda e: self._result_tab_changed(), add='+')
        self._last_run = None                     # (aircraft, analysis settings) of the last Calculate

        # Multicopter: hover balance and frame checks
        self.frame_tab = MulticopterTab(self.main)

        self.main.add(design, text='   Design Parameters   ')
        self.main.add(results, text='   Results   ')
        self.main.add(self.frame_tab, text='   Multicopter   ')

        # the Design mode (B -> A)
        self.design_bar = ttk.Frame(self, padding=(6, 6, 6, 0))
        self.inverse = InverseMode(self, self.design_bar, self.set_status, self.open_design_file, self.open_from_design)
        self.dividers['steps_width'] = self.inverse.divider
        self.start = StartScreen(self, self.show_mode)
        self.bind('<F5>', lambda e: self._f5())
        for key in ('<Control-z>', '<Control-Z>'):
            self.bind_all(key, self._undo_key)
        for key in ('<Control-y>', '<Control-Y>', '<Control-Shift-Z>'):
            self.bind_all(key, self._redo_key)
        try:
            self.state('zoomed')                  # start maximised (Windows)
        except tk.TclError:
            pass

        # a divider dragged by the user belongs to the view; those of the console and the summary are the same in every tab
        for key, divider in self.dividers.items():
            divider.moved = lambda share, k=key: self.view_bar.moved(k, share)
        for tab in self._figure_tabs():
            tab.divider.moved = lambda share: self.view_bar.moved('console', share)
            tab.side.moved = lambda share: self.view_bar.moved('summary', share)
            tab.left.moved = lambda share: self.view_bar.moved('column', share)
            # (the new look: the column's plot ticks, a curve's style, a family's shades, Apply of the values tried)
            tab.on_plot, tab.on_all = self.view_bar.show_plot, self.view_bar.show_every_plot
            tab.on_style, tab.on_shade, tab.on_apply = self.view_bar.set_style, self.view_bar.set_shade, self.apply_values
            tab.context = lambda: self._last_run  # (the design and settings of the last Calculate, for values to try)
        self.main.bind('<<NotebookTabChanged>>', lambda e: self._result_tab_changed(), add='+')
        self.view_bar.start()                     # the view used last
        self.protocol('WM_DELETE_WINDOW', self.close)

        self.refresh_preview()
        self.history_changed()                    # nothing to undo yet
        if open_file:
            self.show_mode('analyse', calculate=False)
            self.after(100, lambda: self.load_inputs(open_file) or self.calculate())
        elif mode is None:
            self.show_start()
        else:
            self.show_mode(mode)

    # --- the two modes ---------------------------------------------------------
    def _parts(self):
        '''{mode: (its toolbar, its panel)}'''
        return dict(analyse=(self.analyse_bar, self.main), design=(self.design_bar, self.inverse))

    def _clear(self):
        '''take the open mode, or the start screen, out of the window'''
        for bar, panel in self._parts().values():
            bar.grid_remove()
            panel.grid_remove()
        self.top_bar.grid_remove()
        self.start.grid_remove()

    def show_start(self):
        '''the start screen; both modes keep their inputs and results'''
        self._clear()
        self.inverse.activate(False)
        self.mode = None
        self.start.grid(row=0, column=0, rowspan=3, sticky='nsew')

    def show_mode(self, mode, calculate=True):
        '''open a mode; the Analyse mode calculates its design the first time (calculate=False: the caller does)'''
        self.switch.show(mode)
        if mode == self.mode:
            return
        self._clear()
        self.mode = mode
        bar, panel = self._parts()[mode]
        self.top_bar.grid()
        bar.grid(row=1, column=0, sticky='ew')
        panel.grid(row=2, column=0, sticky='nsew', padx=6, pady=6)
        self.set_status('')
        self.inverse.activate(mode == 'design')
        if mode == 'analyse':
            if self._calculated and self._stale:
                self.set_status('Inputs changed since the last Calculate', 'darkorange')
            elif not self._calculated and calculate:
                self.update_idletasks()
                self.calculate()

    def _f5(self):
        if self.mode == 'analyse':
            self.calculate_and_show()
        elif self.mode == 'design':
            self.inverse.size()

    def open_design_file(self):
        '''the design of the Analyse mode in the format of a design file (ValueError while an input cannot be read)'''
        analysis = self.design.analysis()
        settings = self.results_settings()
        if settings:                              # (the values to try of the result tabs: GUI_Column.py)
            analysis['results'] = settings
        return dict(self.design.read(), analysis=analysis)

    def open_from_design(self, data):
        '''a new design of the Design mode takes the place of the open one (one step of undo) and is calculated'''
        self.show_mode('analyse', calculate=False)
        self.design.record()                      # (an edit not yet in the undo list)
        self.design.load(data)
        self.design.record()
        self.use_results_settings(data)
        self._sync_design_type()
        self.main.select(0)
        self.calculate()

    # --- what is shown (GUI_View.py, the menu in GUI_ViewBar.py) ----------------
    def _figure_tabs(self):
        return [tab for tab in self.result_tabs.values() if isinstance(tab, ResultTab)] + [self.frame_tab]

    def view_tabs(self):
        '''(titles of the result sub-tabs, titles of the main tabs) that can be hidden'''
        return list(self.result_tabs), [self.frame_tab.TITLE]

    def view_here(self):
        '''the result tab in front, or None'''
        if self.mode != 'analyse':
            return None
        tab = {1: lambda: self.nametowidget(self.results.select()), 2: lambda: self.frame_tab}.get(self.main.index('current'), lambda: None)()
        return tab if isinstance(tab, ResultTab) else None

    def apply_view(self, view):
        '''show and hide everything a view says (GUI_View.py); the inputs and the results are not touched'''
        hidden = set(view['hidden'])
        for tab in self._figure_tabs():
            tab.apply_view(view)
        shown = [title for title in self.result_tabs if tab_key(title) not in hidden]
        for title, tab in self.result_tabs.items():      # (one tab has to stay)
            self.results.tab(tab, state='normal' if title in shown or not shown else 'hidden')
        self.main.tab(self.frame_tab, state='hidden' if tab_key(self.frame_tab.TITLE) in hidden else 'normal')
        for key, panel in (('inputs_height', 'view3d'), ('inputs_width', 'preview'), ('steps_width', 'design_preview')):
            self.dividers[key].show(True, panel not in hidden)      # (the inputs always stay)
        for key, divider in self.dividers.items():
            divider.place(view['layout'][key])
        # the Console tab: the new look's, unless the console is switched off
        console = view['look'] == 'new' and 'console' not in hidden
        if not console and str(self.results.select()) == str(self.console_tab):
            self.results.select(next(t for t in self.result_tabs.values() if self.results.tab(t, 'state') != 'hidden'))
        self.results.tab(self.console_tab, state='normal' if console else 'hidden')
        # the Design mode's preview: the look and the text size (the chart's names, its cursor)
        preview = getattr(getattr(self, 'inverse', None), 'preview', None)
        if preview is not None and (preview.look, preview.factor) != (view['look'], TEXT_SIZES[view['text']][1]):
            preview.apply_view(view)
            self.inverse.draw()

    # --- the Console tab -------------------------------------------------------------
    SHEET_LOG = 'Parameter sheet'

    def _log_sources(self):
        '''{title: tab} of the tabs that keep a log, and the log of the last parameter sheet read (it holds the
        notes and the estimates of the reading)'''
        out = {title: tab for title, tab in self.result_tabs.items() if isinstance(tab, ResultTab)}
        out[self.frame_tab.TITLE] = self.frame_tab
        if getattr(self, '_sheet_log', None) is not None and self._sheet_log.get('1.0', 'end-1c'):
            out[self.SHEET_LOG] = types.SimpleNamespace(text=self._sheet_log)
        return out

    def _log_sheet(self, path, data, notes):
        '''keep what reading a file gave for the Console tab (a file without notes or estimates leaves nothing)'''
        if getattr(self, '_sheet_log', None) is None:
            self._sheet_log = tk.Text(self)       # (never shown: the Console tab reads it)
        self._sheet_log.delete('1.0', 'end')
        if notes or data.get('estimated'):
            heading, lines = SHEET.report_lines(path, data, notes)
            self._sheet_log.insert('1.0', '\n'.join([heading, ''] + lines))
            if hasattr(self, 'console_tab'):
                self.console_tab.follow(self.SHEET_LOG)       # (the Console tab shows it until another tab is looked at)

    def _result_tab_changed(self):
        '''a result tab (or the Multicopter tab) came to the front: the Console tab shows its log next'''
        if not hasattr(self, 'console_tab'):
            return
        if self.main.index('current') == 2:
            self.console_tab.follow(self.frame_tab.TITLE)
            return
        try:
            tab = self.nametowidget(self.results.select())
        except (KeyError, tk.TclError):
            return
        if isinstance(tab, ResultTab):
            self.console_tab.follow(tab.TITLE)
        elif tab is self.console_tab:
            self.console_tab.show()               # (a Calculate since it was last shown)

    # --- values tried in a result tab, put into the design (one step of undo) ------------------
    def apply_values(self, tab, changes):
        '''changes: {path in the aircraft dict (a tuple): value}; a path ('analysis', group, key) is a setting of
        Flight & analysis or Mission (GUI_Common.split_changes)'''
        state = self.design.state()
        plane, other = split_changes(changes)
        state['aircraft'] = put_values(state['aircraft'], plane)
        groups = self.design.ANALYSIS_GROUPS
        for (group, key), value in other.items():
            state['fields'][groups.index(group)][key] = fmt(value)
        self.design.record()
        self.design.restore(state)
        self.design.record()
        self.history_changed()
        self.set_status('%s: the values tried are in the design now (Ctrl+Z to undo); press Calculate (F5)' % tab.TITLE,
                        'darkorange')

    def results_settings(self):
        '''{tab title: its settings of values to try} for the design file'''
        return {tab.TITLE: tab.whatif_settings() for tab in self._figure_tabs() if tab.whatif_settings()}

    def use_results_settings(self, data):
        '''the settings of values to try of a design file (none: every tab's go)'''
        found = ((data or {}).get('analysis') or {}).get('results') or {}
        for tab in self._figure_tabs():
            tab.set_whatif_settings(found.get(tab.TITLE) if isinstance(found, dict) else None)

    def close(self):
        '''the window is closed by the user: the next one opens with this view'''
        self.view_bar.remember()
        self.destroy()

    # --- status and preview --------------------------------------------------
    def set_status(self, text, colour=''):
        self.status.set(text)
        self.status_label.configure(foreground=colour)

    def on_edit(self):
        '''Any input changed: refresh the preview a moment later, flag the results.'''
        if self._calculated:
            self.set_status('Inputs changed since the last Calculate', 'darkorange')
            self._stale = True
        if self._preview_job is not None:
            self.after_cancel(self._preview_job)
        self._preview_job = self.after(400, self.refresh_preview)
        if hasattr(self, 'undo_button'):
            self.undo_button.configure(state='normal')    # an edit can always be undone

    # --- undo / redo ---------------------------------------------------------
    def history_changed(self):
        '''The undo list changed: enable or disable the buttons.'''
        if hasattr(self, 'undo_button'):
            self.undo_button.configure(state='normal' if self.design.can_undo() else 'disabled')
            self.redo_button.configure(state='normal' if self.design.can_redo() else 'disabled')

    def undo(self):
        if self.design.undo():
            self._sync_design_type()
            self.set_status('Undone (Ctrl+Y to redo)', 'gray')
        self.history_changed()

    def redo(self):
        if self.design.redo():
            self._sync_design_type()
            self.set_status('Redone', 'gray')
        self.history_changed()

    def _undo_key(self, event):
        if isinstance(event.widget, tk.Text):     # (a text box has its own undo)
            return None
        if self.mode is not None:
            (self if self.mode == 'analyse' else self.inverse).undo()
        return 'break'

    def _redo_key(self, event):
        if isinstance(event.widget, tk.Text):
            return None
        if self.mode is not None:
            (self if self.mode == 'analyse' else self.inverse).redo()
        return 'break'

    def on_select(self):
        '''Another component was selected: highlight it in the previews.'''
        if self._shapes is None or self._preview_job is not None:
            return                                # a refresh is already on its way
        self._draw_preview()
        self.view3d.show(self._shapes, self._weight, self.design.selected_name())

    def refresh_preview(self):
        self._preview_job = None
        if getattr(self, '_forward_of', None) is not None:
            self.forward_age()                    # (an edit can also bring the inputs back to what they were)
        airfoil = self.design.view()[0] == 'airfoil'
        if airfoil:                               # the airfoil being edited, even while it is half typed
            self._draw_preview()
        try:
            aircraft = self.design.read()
            weight = Main.run_weight(aircraft)
            shapes = Main.drawing(aircraft)
        except Exception as err:                 # half-typed inputs are normal here
            if not airfoil:
                self.preview.show_error(str(err))
            return
        self._shapes, self._weight = shapes, weight
        if not airfoil:
            self._draw_preview()
        self.view3d.show(shapes, weight, self.design.selected_name())

    def _draw_preview(self):
        '''The 2D preview: the geometry, or the selected airfoil (Airfoils tab).'''
        kind, name = self.design.view()
        if kind == 'airfoil':
            airfoils = self.design.aircraft['airfoils']
            self.preview.show_airfoil(name, airfoils.get(name) if name else None, self._airfoil_use(name))
        elif self._shapes is not None:
            self.preview.show(self._shapes, self._weight, self.design.selected_name())

    def _airfoil_use(self, name):
        '''Text: the components that use an airfoil, with their Reynolds number at the last Calculate.'''
        if not name:
            return ''
        use = Main.airfoil_use(self.design.aircraft).get(name, [])
        if not use:
            return 'Not used by any component yet.'
        return 'Used by: ' + ', '.join(
            '%s (Re ≈ %.2g %s)' % ((comp,) + self._reynolds[comp]) if comp in self._reynolds else comp
            for comp in use)

    def on_view(self):
        '''The Design tab switched between the geometry and an airfoil (or to another airfoil).'''
        if hasattr(self, 'preview'):              # not while the window is being built
            self._draw_preview()

    # --- the design --------------------------------------------------------------
    def set_design(self):
        '''The design type drop-down: swap the main body (fuselage or multicopter frame).'''
        key = {label: k for k, label in Main.DESIGNS.items()}[self.design_type.get()]
        self.design.set_design(key)

    def _sync_design_type(self):
        self.design_type.set(Main.DESIGNS[self.design.aircraft['design']])

    def new_from_template(self, key):
        if not messagebox.askyesno('New from template', 'Replace the current design with the template '
                                   '"%s"?\nThe mission segments are replaced too; the other analysis '
                                   'settings are kept.' % Main.TEMPLATES[key]):
            return
        self.design.set_aircraft(Main.template(key))
        self.design.segments.load(Main.template_mission(key))
        self._sync_design_type()
        self.calculate()

    def blank_sheet(self, path=None):
        '''New from template -> Blank parameter sheet...: the spec rows to fill in, saved where the user picks'''
        path = SHEET.save_blank(self, path)
        if path:
            self.set_status('Blank parameter sheet written to %s: fill in its spec rows, then Load inputs...' % path)
        return path

    def open_example(self, path):
        '''New from template -> an example parameter sheet: it replaces the design and every setting'''
        name = os.path.splitext(os.path.basename(path))[0].replace('_', ' ')
        if not messagebox.askyesno('New from template', 'Replace the current design with the example "%s"?\n'
                                   'Every analysis setting is replaced too (Ctrl+Z brings the old design back).' % name):
            return False
        return self.load_inputs(path)

    # --- analyses ------------------------------------------------------------
    def calculate(self):
        '''
        Read every input, run the analyses through Main, show the results.
        Every error ends with a message and the status line says so: the
        expected ones (inputs the analyses cannot use) as they are, anything
        else with its type and its traceback in the console.
        '''
        start = time.perf_counter()
        self.set_status('Calculating...', 'gray')
        self.update_idletasks()
        try:
            return self._calculate(start)
        except Exception as err:                  # never leave the status at 'Calculating...'
            traceback.print_exc()
            what = '%s: %s' % (type(err).__name__, err)
            self.set_status('Calculation failed (unexpected error, details in the console): %s' % what,
                            'crimson')
            messagebox.showerror('Cannot calculate', 'Unexpected error\n\n%s\n\nThe details are printed '
                                 'in the console.' % what)
            return False

    def _calculate(self, start):
        '''calculate() without its handling of unexpected errors'''
        try:
            aircraft = self.design.read()
            an = self.design.analysis()
            flight = an['flight']
            shapes = Main.drawing(aircraft)
            weight = Main.run_weight(aircraft)
            aero = Main.run_aero(aircraft, flight)             # each surface with its own model
            others = {m: Main.run_aero(aircraft, flight, method=m)
                      for m in METHOD_LABELS if aircraft['solvers']['overlay'] and m != aero['method']}
            rotor = Main.run_rotor(aircraft, flight, an['rotor'], weight=weight)
            wake = Main.run_wake(aircraft, flight, an['wake'], rotor=rotor)
            frame = Main.run_frame(aircraft, weight, rotor, flight)
            fans = Main.run_fans(aircraft, flight, rotor_settings=an['rotor'], mission=an['mission'])
            self._last_run = (aircraft, an)
        except (ValueError, NotImplementedError, RuntimeError) as err:
            self.set_status('Calculation failed: %s' % err, 'crimson')
            messagebox.showerror('Cannot calculate', str(err))
            return False
        # the stability and the mission run on their own, so that a failure there
        # does not hide the other results
        try:
            stability = Main.run_stability(aircraft, flight, an['stability'], weight=weight, aero=aero, wake=wake)
        except (ValueError, RuntimeError) as err:
            stability = dict(ok=False, error=str(err), note='The stability analysis failed: %s' % err, log='')
        except Exception as err:                  # unexpected: its type too, the details in the console
            traceback.print_exc()
            what = 'unexpected %s: %s' % (type(err).__name__, err)
            stability = dict(ok=False, error=what, note='The stability analysis failed (%s; details in the '
                                                        'console)' % what, log='')
        try:
            hover = Main.run_hover(aircraft, flight, an['hover'], an['rotor'], weight=weight, rotor=rotor)
        except (ValueError, RuntimeError) as err:
            hover = dict(ok=False, error=str(err), note='The hover analysis failed: %s' % err, log='')
        except Exception as err:                  # unexpected: its type too, the details in the console
            traceback.print_exc()
            what = 'unexpected %s: %s' % (type(err).__name__, err)
            hover = dict(ok=False, error=what, note='The hover analysis failed (%s; details in the console)' % what,
                         log='')
        try:
            mission = Main.run_mission(aircraft, an['mission'], weight=weight, transition=an['forward'])
        except (ValueError, RuntimeError) as err:
            mission = dict(error=str(err))
        except Exception as err:                  # unexpected: its type too, the details in the console
            traceback.print_exc()
            mission = dict(error='unexpected %s: %s' % (type(err).__name__, err))
        try:
            performance = Main.run_performance(aircraft, flight, an['performance'], weight=weight, mission=an['mission'],
                                               rotor_settings=an['rotor'])
        except (ValueError, RuntimeError) as err:
            performance = dict(ok=False, error=str(err), note='The performance analysis failed: %s' % err, log='')
        except Exception as err:                  # unexpected: its type too, the details in the console
            traceback.print_exc()
            what = 'unexpected %s: %s' % (type(err).__name__, err)
            performance = dict(ok=False, error=what, note='The performance analysis failed (%s; details in the console)' % what,
                               log='')
        self.weight_tab.show(shapes, weight)
        self.performance_tab.show(performance)
        self.aero_tab.show(aircraft, aero, others)
        self.stability_tab.show(stability, shapes, hover)
        self.rotor_tab.show(aircraft, rotor)
        self.wake_tab.show(aircraft, wake, shapes)
        self.fan_tab.show(fans, mission=None if 'error' in mission else mission)
        self.mission_tab.show(mission)
        self.materials_tab.show(weight)
        self.frame_tab.show(frame, shapes, weight)
        self.console_tab.show()
        self._reynolds = {name: (r['Re'], 'at the mean chord') for name, r in aero['surfaces'].items()}
        self._reynolds.update({name: (r['op']['Re_75'], 'at 0.75 R') for name, r in rotor['rotors'].items()})
        self._results = dict(weight=weight, aero=aero, rotor=rotor, wake=wake, frame=frame, fans=fans,
                             mission=None if 'error' in mission else mission,
                             stability=stability if stability.get('ok') else None,
                             hover=hover if hover.get('ok') else None,
                             performance=performance if performance.get('ok') else None)
        self._calculated, self._stale = True, False
        self.forward_age()
        took = time.perf_counter() - start
        if 'error' in stability:
            self.set_status('Results up to date (%.1f s), but the stability analysis failed (see Results → '
                            'Stability): %s' % (took, stability['error']), 'crimson')
        elif 'error' in hover:
            self.set_status('Results up to date (%.1f s), but the hover analysis failed (see Results → '
                            'Stability → Hover): %s' % (took, hover['error']), 'crimson')
        elif 'error' in performance:
            self.set_status('Results up to date (%.1f s), but the performance analysis failed (see Results → '
                            'Performance): %s' % (took, performance['error']), 'crimson')
        elif 'error' in mission:
            self.set_status('Results up to date (%.1f s), but the mission failed (see Results → '
                            'Mission): %s' % (took, mission['error']), 'crimson')
        elif not mission['feasible']:
            k = mission['empty_at']
            why = ('the battery is empty in segment %d (%s)' % (k, mission['segments'][k - 1]['name'])
                   if k else 'landing at %.0f %% charge, below the %.0f %% reserve'
                   % (100 * mission['soc_end'], 100 * mission['reserve']))
            self.set_status('Results up to date (%.1f s); mission NOT feasible: %s' % (took, why),
                            'darkorange')
        else:
            self.set_status('Results up to date (calculated in %.1f s)' % took, 'darkgreen')
        return True

    def run_forward(self):
        '''
        The Run button of Results -> Stability -> Transition / forward flight: Main.run_forward on
        the present inputs. The weight, aerodynamics and wake of the last Calculate are used when
        nothing changed since, otherwise they are run again for it (the other tabs stay as they are).
        '''
        start = time.perf_counter()
        tab = self.stability_tab
        self.set_status('Running the forward flight...', 'gray')
        tab.run_button.state(['disabled'])
        self.config(cursor='watch')
        self.update_idletasks()

        def tell(text):
            tab.set_forward_note('Running: %s...' % text)
            self.update_idletasks()
        try:
            aircraft, an = self.design.read(), self.design.analysis()
            flight = an['flight']
            res = self._results
            if res is None or getattr(self, '_stale', True):
                tell('weight, aerodynamics and wake')
                weight = Main.run_weight(aircraft)
                rotor = Main.run_rotor(aircraft, flight, an['rotor'], weight=weight)
                res = dict(weight=weight, aero=Main.run_aero(aircraft, flight),
                           wake=Main.run_wake(aircraft, flight, an['wake'], rotor=rotor))
            result = Main.run_forward(aircraft, flight, an['forward'], an['hover'], an['rotor'], weight=res['weight'],
                                      aero=res['aero'], wake=res['wake'], progress=tell)
        except (ValueError, NotImplementedError, RuntimeError) as err:
            result = dict(ok=False, error=str(err), note='The forward-flight analysis failed: %s' % err, log='')
        except Exception as err:                  # unexpected: its type too, the details in the console
            traceback.print_exc()
            what = 'unexpected %s: %s' % (type(err).__name__, err)
            result = dict(ok=False, error=what, note='The forward-flight analysis failed (%s; details in the console)' % what,
                          log='')
        finally:
            self.config(cursor='')
            tab.run_button.state(['!disabled'])
        took = time.perf_counter() - start
        self._forward = result if result.get('ok') else None
        self._forward_of = self._inputs() if 'error' not in result else None
        tab.show_forward(result, Main.drawing(aircraft) if result.get('ok') else None)
        self.forward_age()
        if 'error' in result:
            self.set_status('Forward flight failed: %s' % result['error'], 'crimson')
        elif not result['ok']:
            self.set_status('Forward flight: %s' % result['note'], 'darkorange')
        else:
            self.set_status('Forward flight run in %.1f s' % took, 'darkgreen')
        return bool(result.get('ok'))

    def _inputs(self):
        '''the inputs as text, to tell whether results still belong to them (None: they cannot be read)'''
        try:
            data = self.design.read()
            data['analysis'] = self.design.analysis()
            return json.dumps(data, sort_keys=True, default=str)
        except (ValueError, TypeError):
            return None

    def forward_age(self):
        '''the note beside the Run button: whether the forward-flight results belong to the present inputs'''
        made_of = getattr(self, '_forward_of', None)
        if made_of is None:
            self.stability_tab.set_forward_note('Not run yet.')
        elif made_of == self._inputs():
            self.stability_tab.set_forward_note('Up to date.', 'darkgreen')
        else:
            self.stability_tab.set_forward_note('Older than the inputs: run it again.', 'darkorange')

    def calculate_and_show(self):
        if self.calculate() and self.main.index('current') == 0:
            self.main.select(1)

    def reset(self):
        self.design.reset()
        self._sync_design_type()
        self.calculate()

    # --- files ---------------------------------------------------------------
    def export_results(self, folder=None):
        '''
        Write every result table of the last Calculate to CSV files, in a new
        dated folder inside the folder the user picks (Main.export_csv).
        Offers to calculate first when the inputs changed since.
        '''
        if self._results is None or getattr(self, '_stale', False):
            question = ('There are no results yet. Calculate now?' if self._results is None else
                        'The inputs changed since the last Calculate. Calculate again before exporting?\n\n'
                        '(No exports the results of the last Calculate.)')
            answer = messagebox.askyesnocancel('Export results', question)
            if answer is None or (answer is False and self._results is None):
                return
            if answer and not self.calculate():
                return
        if folder is None:
            folder = filedialog.askdirectory(title='Folder for the results (a new dated folder is made in it)')
        if not folder:
            return
        results = dict(self._results)
        if getattr(self, '_forward', None) and self._forward_of == self._inputs():
            results['forward'] = self._forward    # (only when it belongs to the same inputs)
        try:
            path, files = Main.export_csv(results, folder)
        except OSError as err:
            messagebox.showerror('Export results', 'Cannot write the files:\n%s' % err)
            return
        self.set_status('Exported %d CSV files to %s' % (len(files), path), 'darkgreen')
        return path

    def save_inputs(self, path=None):
        '''Write every input (aircraft + Flight & analysis + Mission) to a design file (.json) or a parameter
        sheet (.csv, chosen by the file type or the name); True when it was written.'''
        try:
            data = self.open_design_file()
        except ValueError as err:
            messagebox.showerror('Cannot save', str(err))
            return False
        path = path or SHEET.ask_save(self)
        if not path:
            return False                             # the user pressed Cancel
        try:
            SHEET.write(data, path)
        except (OSError, TypeError, ValueError) as err:
            self.set_status('Not saved: %s' % err, 'crimson')
            messagebox.showerror('Cannot save', 'The inputs were not saved to\n%s\n\n%s' % (path, err))
            return False
        self.set_status('Saved %s' % path)
        return True

    def load_inputs(self, path=None):
        '''Fill the inputs from a design file (.json) or a parameter sheet (.csv) the user picks, then
        recalculate; True when it was loaded. A sheet with problems lists them all and changes nothing.'''
        path = path or SHEET.ask_open(self)
        if not path:
            return False
        try:
            data, notes = SHEET.read(path)
            self.design.load(data)
            self.use_results_settings(data)
        except (OSError, ValueError, KeyError, TypeError, IndexError, AttributeError) as err:
            self._sync_design_type()
            self.set_status('Not loaded: %s' % os.path.basename(path), 'crimson')
            SHEET.cannot_read(self, 'Cannot load', path, err)
            return False
        self._sync_design_type()
        self.calculate()
        self._log_sheet(path, data, notes)
        SHEET.show_read(self, 'Load inputs', path, data, notes)
        if Main.SZ.active((data.get('analysis') or {}).get('sizing') or {}):
            messagebox.showinfo('Load inputs', 'This file also has requirements for the Design mode (B → A). They are not used '
                                               'here, and a file saved from here does not have them.')
        return True


def main(open_file=None):
    '''open the window; open_file: a design file or a parameter sheet to open in the Analyse mode at once'''
    try:
        # sharp text on high-DPI Windows screens
        import ctypes
        ctypes.windll.shcore.SetProcessDpiAwareness(1)
    except Exception:
        pass
    App(open_file=open_file).mainloop()


if __name__ == '__main__':
    main()

'''
Stage 2 in ADAPTS, through its own functions (nothing is copied here).

planform(case)                area, span and MAC (Geometry.surface_totals)
wing_wetted(case, tc)         wetted area as the drag build-up takes it
friction(Re, M, lam)          friction coefficient (Aerodynamics.ParasiteDrag)
wing_drag, body_drag          the parasite drag of the build-up, with its form factor
wing_factor, body_factor      the form factor alone
body_area(b)                  wetted area and its centroid (Geometry)
wing_skin, body_skin          mass and CG of the skin (WeightEstimate)
wing_inertia, body_inertia    moments of inertia per kg about the own CG (Inertia)
apart()                       mass, CG and inertia of ShapeCases.APART (Main.run_weight)
template_area()               wetted area of the lift + cruise template, part by part

Overview in VSPValidation.py.
'''
import os
import sys

import numpy as np

import VspSettings as SET

sys.path.insert(0, SET.MAIN)
import Main                                                # noqa: E402  (puts the folders of ADAPTS on the path)
import Aerodynamics as AE                                  # noqa: E402
import Geometry as GEO                                     # noqa: E402
import Inertia as INR                                      # noqa: E402
import WeightEstimate as WE                                # noqa: E402
import ShapeCases as CASES                                 # noqa: E402

NOTHING = 1e-9                                             # [kg/m^3] a density that leaves a part out


def planform(case):
    return GEO.surface_totals(CASES.surface(case))


def wing_wetted(case, tc):
    '''Both sides: S (1.977 + 0.52 t/c), found from the drag it gives.'''
    S, mac = planform(case)['S'], planform(case)['MAC']
    with_own = AE.ParasiteDrag(S, mac, tc, 0.3, 1e6)
    return with_own / AE.ParasiteDrag(S, mac, tc, 0.3, 1e6, Swet=S) * S


def friction(Re, M=0.0, lam=0.0):
    '''The friction coefficient: a plate of no thickness (form factor 1) with a wetted area equal to its reference area.'''
    return AE.ParasiteDrag(1.0, 1.0, 0.0, 0.3, Re, M=M, k_lam=lam, Swet=1.0)


def wing_factor(tc, sweep_m=0.0, Re=1e6):
    return AE.ParasiteDrag(1.0, 1.0, tc, 0.3, Re, sweep_m=sweep_m, Swet=1.0) / friction(Re)


def wing_drag(case, tc, V, h):
    '''dict(CD0, Re, FF) of a wing at a speed and altitude, as SurfaceAero gives it.'''
    p = AE.Planform(case['y'], case['c'], case['x_le'], case['z'], case['twist'])
    r = AE.SurfaceAero(p, 0.0, V, h, airfoil=AE.Airfoil(tc=tc, x_tc=0.3), method='semi_empirical')
    return dict(CD0=float(r['CD0']), Re=float(r['Re']), S=float(p['S']),
                FF=wing_factor(tc, np.degrees(np.arctan(p['tan_sweep'](0.3)))))


def body_factor(b):
    return AE.BodyDrag(b['L'], b['D'], 1.0, 20.0) / friction(_reynolds(b['L'], 20.0, 0.0), 20.0 / AE.ISA(0.0)[4])


def _reynolds(L, V, h):
    _, _, rho, mu, _ = AE.ISA(h)
    return rho * V * L / mu


def body_drag(b, V, h):
    '''dict(f [m^2], Re, FF) of a body'''
    return dict(f=float(AE.BodyDrag(b['L'], b['D'], GEO.body_wetted_area(b), V, h)), Re=float(_reynolds(b['L'], V, h)),
                FF=float(body_factor(b)))


def body_area(b):
    A, centre = GEO.body_wetted_centroid(b)
    return A, float(centre[0])


def wing_skin(case, code):
    '''(mass [kg], CG [m]) of the skin of one side, with the true perimeter of the section (a code of NacaSections.py).'''
    s = CASES.surface(case)
    skin = dict(rho_sk=CASES.SKIN / 0.001, t=0.001, Pc=CASES.perimeter(code), rho_rib=NOTHING, t_rib=0.002, rho_s=NOTHING,
                t_strut=0.005, rho_beam=NOTHING, Ac=0.001)
    return Main.surface_weight(s, skin)


def body_skin(b):
    W, CG = WE.Fuselage(b['L'], b['D'], b['Ln'], b['Lt'], N=0, rho_sk=CASES.SKIN / 0.001, t=0.001, rho_fr=1.0, t_fr=1.0,
                        h_fr=1.0, rho_l=1.0, A_l=1.0, lmb_t=b['lmb_t'], nose=b['nose'], n_long=0)
    return W, CG


def _own(points, weights):
    m = weights / np.sum(weights)
    return INR._nelson(INR._tensor(points, m, m @ points))


def wing_inertia(case):
    '''A wing (both sides) as the thin plate of Inertia.plate_cloud.'''
    pts, w = INR.plate_cloud(CASES.surface(case))
    return _own(np.vstack([pts, GEO.mirror(pts)]), np.concatenate([w, w]))


def body_inertia(b):
    return _own(*INR.shell_cloud(b))


def apart():
    '''The aircraft of ShapeCases.APART through Main.run_weight, with the areal density model.'''
    a = CASES.APART
    ac = Main.upgrade(Main.template('lift_cruise'))
    ac['solvers'].update(weight='areal', areal_surface=a['areal_surface'], areal_body=a['areal_body'], scope='global')
    for r in ac['rotors'].values():
        r['include'] = False
    ac['fuselage'].update({k: v for k, v in a['bodies']['fuselage'].items() if k != 'label'})
    ac['surfaces'] = {n: CASES.surface(s['case'], s['x'], 0.0, s['z'], s['rx'], s['role']) for n, s in a['surfaces'].items()}
    pod = Main.new_component('bodies')
    pod.update({k: v for k, v in a['bodies']['pod'].items() if k != 'label'}, include=True, symmetric=True)
    ac['bodies'] = {'pod': pod}
    ac['point_masses'] = list(a['points'])
    w = Main.run_weight(ac)
    return dict(W=float(w['W']), CG=np.asarray(w['CG']).tolist(), **{k: float(w['inertia'][k]) for k in INR.KEYS})


def template_parts():
    '''The lift + cruise template: its surfaces as cases with their places and thickness, and its fuselage.'''
    ac = Main.upgrade(Main.template('lift_cruise'))
    out = {}
    for n, s in ac['surfaces'].items():
        p = GEO.planform(s)
        out[n] = dict(case=dict(name=n, y=p['y'].tolist(), c=p['c'].tolist(), x_le=p['x_le'].tolist(), z=p['z'].tolist(),
                                twist=[0.0] * p['y'].size, mach=0.0, airfoil=None),
                      x=s['x'], z=s['z'], rx=s['rx'], tc=Main.surface_airfoil(ac, n)['tc'],
                      pair=GEO.surface_pair(s, GEO.transforms(ac)[n]))
    return out, ac['fuselage']


def template_area():
    '''Wetted area of the template as the drag build-up counts it: every part whole.'''
    parts, fus = template_parts()
    return sum(wing_wetted(p['case'], p['tc']) * (1.0 if p['pair'] else 0.5) for p in parts.values()) + GEO.body_wetted_area(fus)


assert os.path.isfile(os.path.join(SET.MAIN, 'Main.py'))

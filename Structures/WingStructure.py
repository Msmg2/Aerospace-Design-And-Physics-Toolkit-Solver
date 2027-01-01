'''
Wing structure assessment for the ADAPTS design code (Structures folder).

wing_structure() sizes the spar (beam) of the main wing, and
mass_sensitivity() shows how the total mass changes with the structure choices.
Validation.py prints both after the verification checks.

The wing beam from the weight model is treated as a two-flange spar at the
airfoil thickness and loaded by
* flight: the lifting line additional-lift distribution carrying n_limit x
  the weight on the wing alone (no inertia relief, conservative)
* hover: the lift rotors, mounted on the wing at their hub y positions,
  each giving n_hover x its share of the weight (no wing weight relief)
Ultimate load = safety factor x limit load. All assumptions are arguments.
'''

import copy

import numpy as np

import Aerodynamics as AE
import Main

_trapz = getattr(np, "trapezoid", None) or np.trapz   # np.trapz was removed in NumPy 2.4


# ------------------------------------------------------------------------------
# Structure assessment
# ------------------------------------------------------------------------------
def wing_structure(aircraft=None, n_limit=3.8, n_hover=2.0, safety=1.5,
                   sigma_allow=None, E=None, h_frac=0.9, defl_limit=0.10, n=201):
    '''
    Wing beam (spar) check for the aircraft (default Main.AIRCRAFT).

    n_limit     : flight limit load factor (3.8 = FAR 23 normal category)
    n_hover     : hover limit factor on the lift rotor thrust (control margin)
    safety      : ultimate / limit load factor
    sigma_allow : allowable beam stress [Pa]; None: the strength of the beam
                  material of the design, or aluminium 6061-T6 yield (276 MPa)
                  when the beam has no material or the material no strength
    E           : beam Young's modulus [Pa]; None: of the beam material, or
                  aluminium (68.9 GPa)
    h_frac      : spar depth / airfoil thickness
    defl_limit  : allowed tip deflection at limit load / semi-span (stiffness)
    '''
    ac = Main.upgrade(aircraft or Main.AIRCRAFT)
    # the main wing (first surface with the role 'wing'), as one trapezoid:
    # area and span of both sides, taper = tip / root chord
    name = next(n for n, v in ac['surfaces'].items() if v['include'] and v['role'] == 'wing')
    s = ac['surfaces'][name]
    st, made_of = Main.surface_structure(ac, name)       # densities of its materials filled in
    beam = ac['materials'].get(made_of['beam'], {})
    sigma_allow = sigma_allow or beam.get('sigma') or 276e6
    E = E or beam.get('E') or 68.9e9
    foil = Main.surface_airfoil(ac, name)
    tot = Main.surface_summary(ac, name)
    S, b, lmb = tot['S'], tot['b'], tot['taper']
    half = b / 2
    tc = foil.get('tc', 0.12)
    weight = Main.run_weight(ac)
    W = weight['W'] * Main.G

    cr = 2 * S / (b * (1 + lmb))
    y = np.linspace(0.0, half, n)
    c = cr * (1 - (1 - lmb) * y / half)
    A = st['Ac'] * c ** 2                            # beam material area (weight model)
    h = h_frac * tc * c
    I = A * h ** 2 / 4                               # two flanges at +-h/2

    def moments(load):                               # load per span [N/m] -> bending moment
        shear = np.concatenate([[0.0], np.cumsum(0.5 * (load[1:] + load[:-1])[::-1] * np.diff(y)[::-1])])[::-1]
        return np.concatenate([[0.0], np.cumsum(0.5 * (shear[1:] + shear[:-1])[::-1] * np.diff(y)[::-1])])[::-1]

    # flight: lifting line additional lift shape, wing carries n W
    R = AE.WingAero(S, b, lmb, alpha=[0.0], V=Main.FLIGHT['V'], h=Main.FLIGHT['h'],
                    airfoil=foil, method='lifting_line')
    shape = np.interp(y, np.append(R['y'], half), np.append(R['cla'] * R['c'], 0.0))
    L_flight = shape / _trapz(shape, y) * n_limit * W / 2
    M_flight = moments(L_flight)

    # hover: lift rotors on the wing at their hub y positions (right side)
    lift = Main.rotor_positions(ac, role='lift')         # mirror images included
    n_lift = sum(len(p) for p in lift.values())
    M_hover = np.zeros_like(y)
    rotor_y = []
    if n_lift:
        T_each = n_hover * W / n_lift
        for positions in lift.values():
            for (_, yr, _) in positions:
                if yr > 0:
                    rotor_y.append(yr)
                    M_hover += np.where(y < yr, T_each * (yr - y), 0.0)

    def assess(M):
        sigma_u = safety * M * (h / 2) / I
        kappa = M / (E * I)
        slope = np.concatenate([[0.0], np.cumsum(0.5 * (kappa[1:] + kappa[:-1]) * np.diff(y))])
        defl = np.concatenate([[0.0], np.cumsum(0.5 * (slope[1:] + slope[:-1]) * np.diff(y))])
        return sigma_u, defl

    sig_f, defl_f = assess(M_flight)
    sig_h, defl_h = assess(M_hover)
    sig_max = max(sig_f.max(), sig_h.max())
    tip = max(defl_f[-1], defl_h[-1])
    Ac_strength = st['Ac'] * sig_max / sigma_allow
    Ac_stiff = st['Ac'] * tip / (defl_limit * half)
    Ac_design = max(Ac_strength, Ac_stiff)
    beam_mass = lambda Ac: 2 * st['rho_beam'] * Ac * _trapz(c ** 2, y)   # both sides

    return dict(y=y, chord=c, M_flight=M_flight, M_hover=M_hover, L_flight=L_flight,
                sigma_flight=sig_f, sigma_hover=sig_h, defl_flight=defl_f, defl_hover=defl_h,
                rotor_y=rotor_y, mass=weight['W'], n_limit=n_limit, n_hover=n_hover,
                safety=safety, sigma_allow=sigma_allow, E=E, h_frac=h_frac, defl_limit=defl_limit,
                MS=sigma_allow / sig_max - 1, critical='flight' if sig_f.max() >= sig_h.max() else 'hover',
                root_M_flight=M_flight[0], root_M_hover=M_hover[0],
                tip_defl=tip, tip_defl_ratio=tip / half,
                Ac=st['Ac'], Ac_strength=Ac_strength, Ac_stiff=Ac_stiff, Ac_design=Ac_design,
                beam_mass=beam_mass(st['Ac']), beam_mass_design=beam_mass(Ac_design),
                root_area_cm2=A[0] * 1e4, root_depth_mm=h[0] * 1e3)


def mass_sensitivity(Ac_design):
    '''Total mass for the baseline and a few structure changes.'''
    cases = [('Baseline (Main.AIRCRAFT)', {}),
             ('Beam sized by the structure check', dict(Ac=Ac_design)),
             ('Skin 0.5 mm instead of 1.0 mm', dict(t=0.0005)),
             ('Both changes', dict(Ac=Ac_design, t=0.0005))]
    out = []
    for label, change in cases:
        ac = copy.deepcopy(Main.AIRCRAFT)
        ac['structure'].update(change)
        r = Main.run_weight(ac)
        parts = {}
        for name, m, _ in r['rows']:
            key = name.replace(' (R)', '').replace(' (L)', '').split(' #')[0]
            parts[key] = parts.get(key, 0.0) + m
        out.append(dict(case=label, total=r['W'], parts=parts, CG=r['CG'].tolist()))
    return out

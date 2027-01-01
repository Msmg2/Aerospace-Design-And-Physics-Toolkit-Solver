'''
Checks the ADAPTS models against independent reference values, and
assesses the wing structure of the aircraft in Main.AIRCRAFT.

Run:
    python Validation.py                       PASS / FAIL for every check,
                                               plus the structure summary
    python Validation.py --json results.json   also writes everything to a
                                               JSON file (used for the report)

Kinds of reference
    exact     : closed-form solution of the same equations (hand calculation)
    published : value from a textbook or a standard table
    cross     : independent methods or limiting cases that must agree
These are verification checks: they show the code solves its equations
correctly. Validation against measured data (wind tunnel, propeller tests,
real part weights) is not included yet, but for one rotor in hover.

The last group compares ADAPTS with OpenVSP. OpenVSP is not needed for it: its
results are stored in VSPValidation/results (guide: VSPValidation.py). A check
"within 1 %" fails when a value that agreed with OpenVSP no longer does. A check "as in
the report" fails when a difference is no longer the one in the Validation
Report, also after a wanted change of ADAPTS: then the stage it names has to be run
again (python VSPValidation.py --stage N, with OpenVSP) and the report built.

Wing structure (Structures/WingStructure.py) is sized after the checks;
its assumptions are documented in that file.
'''
import io
import os
import sys
import json
import copy
import argparse
import warnings

import numpy as np

# The analysis modules sit in the folders below this one; make them importable by plain name.
_HERE = os.path.dirname(os.path.abspath(__file__))
for _folder in ('Aerodynamics', 'Structures', 'Controls', 'Design', 'Propulsion',
                'functional', 'existingdata'):
    sys.path.insert(0, os.path.join(_HERE, _folder))

import WeightEstimate as WE
import Aerodynamics as AE
import MomentumCode as MC
import BEM
import Geometry as GEO
import MulticopterFrame as MF
import MissionPlanner as MP
import EDF
import Main
from WingStructure import wing_structure, mass_sensitivity

_trapz = getattr(np, "trapezoid", None) or np.trapz   # np.trapz was removed in NumPy 2.4

CHECKS = []


def check(group, name, value, reference, tol, kind, source, unit=''):
    '''Record a check that value matches reference within the relative tol.'''
    err = abs(value - reference) / abs(reference) if reference != 0 else abs(value)
    CHECKS.append(dict(group=group, name=name, value=float(value), reference=float(reference),
                       error=float(err), tol=float(tol), passed=bool(err <= tol),
                       kind=kind, source=source, unit=unit))


def check_true(group, name, condition, detail, kind, source):
    '''Record a check that a condition holds (detail explains the numbers).'''
    CHECKS.append(dict(group=group, name=name, value=None, reference=None, error=None,
                       tol=None, passed=bool(condition), kind=kind, source=source,
                       unit='', detail=detail))


# ------------------------------------------------------------------------------
# Weight and CG
# ------------------------------------------------------------------------------
def weight_checks():
    G = 'Weight & CG'
    S, b, lmb = 3.0, 5.0, 0.5
    kw = dict(N=17, rho_sk=1600.0, t=0.0015, Pc=2.1, rho_rib=1600.0, t_rib=0.003,
              rho_s=2700.0, t_strut=0.008, rho_beam=2700.0, Ac=0.015)
    cr = 2 * S / (b * (1 + lmb))
    W, _ = WE.Wing(S, b, lmb, **kw)
    y_r = np.linspace(0, b, 17)
    c_r = cr * (1 - (1 - lmb) * y_r / b)
    W_hand = (1600 * 0.0015 * 2.1 * S + 2700 * 0.015 * cr ** 2 * b * (1 + lmb + lmb ** 2) / 3
              + 2700 * 0.008 ** 2 * b + 1600 * 0.003 * 0.08 * np.sum(c_r ** 2))
    check(G, 'Wing total mass (skin + beam + strut + ribs)', W, W_hand, 1e-5, 'exact',
          'Hand integration of the trapezoidal panel', 'kg')

    tiny = dict(kw, rho_rib=1e-9, rho_s=1e-9, rho_beam=1e-9)     # skin only
    _, CG = WE.Wing(S, b, lmb, **tiny)
    check(G, 'Wing skin spanwise CG', CG[1], b / 3 * (1 + 2 * lmb) / (1 + lmb), 1e-5, 'exact',
          'Trapezoid area centroid b/3 (1+2λ)/(1+λ)', 'm')
    check(G, 'Wing skin chordwise CG', CG[0], cr ** 2 * b * (1 + lmb + lmb ** 2) / (6 * S), 1e-5,
          'exact', 'Mid-chord of each strip, area weighted', 'm')

    L, D, Ln, Lt = 2.5, 0.3, 0.4, 0.9
    R = D / 2
    base = dict(rho_sk=1600.0, t=0.0008, rho_fr=1600.0, t_fr=0.003, h_fr=0.02,
                rho_l=1600.0, A_l=4e-5)
    W, CG = WE.Fuselage(L, D, Ln, Lt, N=0, n_long=0, nose='conical', **base)
    A_n, A_c, A_t = np.pi * R * np.hypot(R, Ln), 2 * np.pi * R * (L - Ln - Lt), np.pi * R * np.hypot(R, Lt)
    A = A_n + A_c + A_t
    check(G, 'Fuselage skin mass (cone + cylinder + cone)', W, 1600 * 0.0008 * A, 1e-4, 'exact',
          'Lateral area of a cone π R √(R²+h²)', 'kg')
    x_hand = (A_n * 2 / 3 * Ln + A_c * (Ln + (L - Ln - Lt) / 2) + A_t * (L - 2 / 3 * Lt)) / A
    check(G, 'Fuselage skin CG', CG[0], x_hand, 1e-4, 'exact',
          'Cone surface centroid at 2/3 of the height from the apex', 'm')
    Wa, _ = WE.Fuselage(L, D, Ln, Lt, N=1, n_long=0, **dict(base, h_fr=1.0))
    Wb, _ = WE.Fuselage(L, D, Ln, Lt, N=0, n_long=0, **dict(base, h_fr=1.0))
    check(G, 'Full bulkhead mass', Wa - Wb, 1600 * 0.003 * np.pi * R ** 2, 1e-9, 'exact',
          'Solid disc ρ t π R²', 'kg')

    comps = {'a': (2.0, (1.0, 0.0, 0.0)), 'b': dict(mass=1.0, cg=(0.2, 0.5, 0.0), offset=(1.0, 0, 0.1), mirror=True),
             'c': dict(mass=0.5, cg=(0.1, 0.3, 0.0), offset=(2.0, 0, 0), rotation=WE.VERTICAL)}
    W, CG = WE.Assemble(comps)
    pts = [(2.0, (1.0, 0, 0)), (1.0, (1.2, 0.5, 0.1)), (1.0, (1.2, -0.5, 0.1)), (0.5, (2.1, 0, 0.3))]
    Wh = sum(m for m, _ in pts)
    CGh = sum(m * np.array(p) for m, p in pts) / Wh
    check(G, 'Assembly CG x (offset, mirror, fin rotation)', CG[0], CGh[0], 1e-12, 'exact',
          'Hand sum of mass moments', 'm')
    check(G, 'Assembly CG z', CG[2], CGh[2], 1e-12, 'exact', 'Hand sum of mass moments', 'm')
    check_true(G, 'Mirrored pairs give CG y = 0', abs(CG[1]) < 1e-12, 'CG y = %.1e m' % CG[1],
               'exact', 'Symmetry')

    ac = copy.deepcopy(Main.AIRCRAFT)
    plain = [r for r in Main.run_weight(ac)['rows'] if r[0] == 'wing (R)'][0][2]
    ac['surfaces']['wing']['sweep'] = 25.0
    swept = [r for r in Main.run_weight(ac)['rows'] if r[0] == 'wing (R)'][0][2]
    check(G, 'Swept wing CG shift (25° LE sweep)', swept[0] - plain[0], plain[1] * np.tan(np.radians(25.0)),
          1e-9, 'exact', 'Sheared planform: Δx = y_cg tan Λ', 'm')


# ------------------------------------------------------------------------------
# Aerodynamics
# ------------------------------------------------------------------------------
def aero_checks():
    G = 'Aerodynamics'
    T, p, rho, mu, a = AE.ISA(0.0)
    check(G, 'ISA sea level density', rho, 1.225, 1e-4, 'published', 'ICAO standard atmosphere', 'kg/m³')
    check(G, 'ISA sea level speed of sound', a, 340.294, 1e-4, 'published', 'ICAO standard atmosphere', 'm/s')
    T, p, rho, mu, a = AE.ISA(11000.0)
    check(G, 'ISA 11 km pressure', p, 22632.06, 1e-4, 'published', 'ICAO standard atmosphere (geopotential)', 'Pa')
    check(G, 'ISA 11 km temperature', T, 216.65, 1e-6, 'published', 'ICAO standard atmosphere', 'K')

    foil = AE.Airfoil()
    s = AE.VortexLattice(5.0, 5.0, 1.0, sweep=45.0, n_span=4, n_chord=1, spacing='uniform', airfoil=foil)
    check(G, 'VLM, swept wing AR 5, Λ 45°, 4 × 1 panels', s['CLa'], 3.443, 5e-3, 'published',
          'Bertin & Cummings, Aerodynamics for Engineers, VLM worked example', '/rad')

    s = AE.LiftingLine(6.0, 6.0, 1.0, airfoil=foil, n=60)
    check(G, 'Lifting line, rectangular AR 6, induced drag factor δ', 1 / s['e'] - 1, 0.05, 0.25,
          'published', 'Anderson, Fundamentals of Aerodynamics, Fig. 5.20 (read from chart, ≈0.05)', '')
    s = AE.LiftingLine(1000.0, 1000.0, 1.0, airfoil=foil, n=60)
    check(G, 'Lifting line, AR → ∞ gives the 2D slope 2π', s['CLa'], 2 * np.pi, 1e-2, 'cross',
          'Limit of thin airfoil theory', '/rad')
    r = AE.LiftingLine(1000.0, 1000.0, 1.0, airfoil=foil, n=60, M=0.6)['CLa'] / s['CLa']
    check(G, 'Prandtl–Glauert, AR → ∞ at M 0.6', r, 1 / np.sqrt(1 - 0.36), 1e-2, 'exact',
          'Compressible 2D slope ratio 1/√(1−M²)', '')

    c10 = AE.VortexLattice(3.0, 5.0, 0.5, n_span=10, n_chord=4, airfoil=foil)['CLa']
    c40 = AE.VortexLattice(3.0, 5.0, 0.5, n_span=40, n_chord=10, airfoil=foil)['CLa']
    check(G, 'VLM mesh convergence (10×4 vs 40×10 panels)', c10, c40, 5e-3, 'cross',
          'Converged solution', '/rad')
    ll = AE.LiftingLine(40.0, 40.0, 1.0, airfoil=foil, n=60)['CLa']
    vl = AE.VortexLattice(40.0, 40.0, 1.0, n_span=30, n_chord=4, airfoil=foil)['CLa']
    check(G, 'VLM vs lifting line at AR 40', vl, ll, 2e-2, 'cross',
          'Both theories coincide for slender wings', '/rad')
    hel = 2 * np.pi * 6 / (2 + np.sqrt(6 ** 2 + 4))
    check(G, 'Semi-empirical vs Helmbold, rectangular AR 6',
          AE.SemiEmpirical(6.0, 6.0, 1.0, airfoil=foil)['CLa'], hel, 1e-6, 'exact',
          'Helmbold equation 2πA / (2 + √(A²+4))', '/rad')

    ratios = {}
    for m in ('vlm', 'semi_empirical'):
        ratios[m] = (AE.METHODS[m](3.0, 5.0, 0.5, M=0.6, airfoil=foil)['CLa']
                     / AE.METHODS[m](3.0, 5.0, 0.5, airfoil=foil)['CLa'])
    check(G, 'Compressibility M 0.6: VLM (Göthert) vs DATCOM', ratios['vlm'], ratios['semi_empirical'],
          1e-2, 'cross', 'Independent compressibility corrections', '')
    shift = {m: np.degrees(-s['CL0'] / s['CLa']) for m, s in
             ((m, AE.METHODS[m](3.0, 5.0, 0.5, twist=-3.0, airfoil=foil)) for m in ('lifting_line', 'vlm'))}
    check(G, 'Washout −3°: zero-lift angle, VLM vs lifting line', shift['vlm'], shift['lifting_line'],
          1e-2, 'cross', 'Independent lift theories', 'deg')
    for m in ('vlm', 'semi_empirical'):
        ratios[m] = (AE.METHODS[m](3.0, 5.0, 0.5, dihedral=10.0, airfoil=foil)['CLa']
                     / AE.METHODS[m](3.0, 5.0, 0.5, airfoil=foil)['CLa'])
    check(G, 'Dihedral 10°: lift slope ratio, VLM vs semi-empirical', ratios['vlm'],
          ratios['semi_empirical'], 1e-2, 'cross', 'Independent methods', '')
    e = AE.VortexLattice(3.0, 5.0, 0.5, airfoil=foil)['e']
    check_true(G, 'VLM span efficiency e ≤ 1', e <= 1.0, 'e = %.4f' % e, 'exact',
               'An elliptic load is the minimum induced drag')


# ------------------------------------------------------------------------------
# Rotors
# ------------------------------------------------------------------------------
def rotor_checks():
    G = 'Rotors'
    CT = 0.008
    lh = MC.HoverInflow(CT)
    check(G, 'Momentum theory, climb at V_c = v_h', (MC.AxialInflow(CT, lh) - lh) / lh,
          (np.sqrt(5) - 1) / 2, 1e-9, 'exact', 'v_i/v_h = (√5 − 1)/2', '')
    check(G, 'Momentum theory, windmill brake at V_c = −3 v_h', (MC.AxialInflow(CT, -3 * lh) + 3 * lh) / lh,
          1.5 - np.sqrt(1.25), 1e-9, 'exact', 'v_i/v_h = 3/2 − √(5/4)', '')
    check(G, 'Glauert inflow at μ = 0.3', MC.ForwardInflow(CT, 0.3), CT / 0.6, 5e-3, 'cross',
          'High speed limit λ_i → C_T / 2μ', '')

    trapz = _trapz
    a0, th = 5.73, np.radians(8.0)
    lin = AE.Airfoil(a0=a0, Cl_max=50.0, Cd0=0.0, Cd2=0.0)
    geo = dict(n=400, N=4, airfoil=lin, c=0.05, twist=0.0, tap=1.0, R=1.0, rcut=1e-4)
    sig = 4 * 0.05 / np.pi
    xs = np.linspace(1e-4, 1, 4000)
    lam_cf = sig * a0 / 16 * (np.sqrt(1 + 32 * th * xs / (sig * a0)) - 1)
    CT_cf = trapz(sig * a0 / 2 * (th * xs ** 2 - lam_cf * xs), xs)
    check(G, 'BEMT hover thrust vs closed form', BEM.NonUniformInflow(100.0, 8.0, param=1, **geo)['CT'],
          CT_cf, 1e-2, 'exact', 'Leishman, closed-form BEMT λ(r) for linear lift (small angles)', '')
    lam = 0.05
    for _ in range(200):
        lam = np.sqrt(sig * a0 / 2 * (th / 3 - lam / 2) / 2)
    check(G, 'Uniform inflow hover thrust vs closed form', BEM.UniformInflow(100.0, 8.0, **geo)['CT'],
          sig * a0 / 2 * (th / 3 - lam / 2), 1e-2, 'exact',
          'C_T = σa/2 (θ/3 − λ/2), λ = √(C_T/2)', '')
    t2 = BEM.NonUniformInflow(100.0, 8.0, param=2, **geo)['CT']
    t1 = BEM.NonUniformInflow(100.0, 8.0, param=1, **geo)['CT']
    check_true(G, 'Prandtl tip loss lowers the thrust', t2 < t1,
               'C_T %.5f with tip loss vs %.5f without' % (t2, t1), 'exact', 'Tip loss theory')

    foil = AE.Airfoil(a0=5.73, alpha_L0=-2.0, Cl_max=1.3, Cd0=0.011, Cd2=0.6)
    W = 3500 * 2 * np.pi / 60
    rot = dict(n=50, N=2, airfoil=foil, c=0.055, twist=-15.0, tap=0.6, R=0.38, rcut=0.06)
    sim = BEM.Simulation(W, (12.0, 0, 0), V=5.0, alpha_s=-90.0, inflow='uniform', **rot)
    des = BEM.UniformInflow(W, 12.0, V=5.0, **rot)
    check(G, 'Simulator in axial flow vs design mode (thrust)', sim['T'], des['T'], 2e-3, 'cross',
          'Same physics, two independent codes', 'N')
    tr = BEM.DesignTrim(80.0, 'bemt_tip', W, **rot)
    check(G, 'Collective trim reaches the required thrust', tr['T'], 80.0, 1e-6, 'exact',
          'Target value', 'N')
    check_true(G, 'Figure of merit of a real rotor below 1', 0.5 < tr['FM'] < 0.85,
               'FM = %.3f (typical rotors 0.6–0.8)' % tr['FM'], 'published', 'Leishman, typical hover FM')

    geo6 = dict(n=200, N=4, airfoil=lin, c=0.05, twist=-8.0, tap=1.0, R=1.0, rcut=1e-4)
    mu, gam = 0.2, 8.0
    s = BEM.Simulation(100.0, (8.0, 0, 0), V=mu * 100.0, alpha_s=0.0, inflow='uniform', gamma=gam, **geo6)
    t0, tw, lm = np.radians(8.0), np.radians(-8.0), s['lam']
    b0 = gam / 8 * (t0 * (1 + mu ** 2) + 0.8 * tw * (1 + 5 / 6 * mu ** 2) - 4 / 3 * lm)
    b1c = -8 / 3 * mu * (t0 - 0.75 * lm + 0.75 * tw) / (1 - mu ** 2 / 2)
    b1s = -4 / 3 * mu * b0 / (1 + mu ** 2 / 2)
    src = 'Classic articulated-rotor flapping solution (Johnson / Leishman), μ = 0.2'
    check(G, 'Flapping: coning β0', s['beta0'], np.degrees(b0), 1e-2, 'published', src, 'deg')
    check(G, 'Flapping: longitudinal β1c (blowback)', s['beta1c'], np.degrees(b1c), 2e-2, 'published', src, 'deg')
    check(G, 'Flapping: lateral β1s', s['beta1s'], np.degrees(b1s), 3e-2, 'published', src, 'deg')

    s1 = BEM.Simulation(W, (12.0, 0, 0), V=15.0, alpha_s=-5.0, **rot)
    s2 = BEM.Simulation(W, (12.0, -3.0, 0), V=15.0, alpha_s=-5.0, **rot)
    check(G, 'Cyclic θ1s = −3° tilts the disk by +3°', s2['beta1c'] - s1['beta1c'], 3.0, 5e-2, 'published',
          'Equivalence of flapping and feathering', 'deg')
    check_true(G, 'Articulated rotor has no hub moments', abs(s1['roll']) + abs(s1['pitch']) < 1e-9,
               'roll %.1e, pitch %.1e N m' % (s1['roll'], s1['pitch']), 'exact', 'Hinge at the shaft')

    prop = dict(n=50, N=2, airfoil=foil, c=0.04, twist=-28.0, tap=0.6, R=0.25, rcut=0.05)
    Wp = 5000 * 2 * np.pi / 60
    worst = []
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        for V in (5.0, 10.0, 20.0, 30.0):
            r = BEM.Design('bemt_tip', Wp, 40.0, V=V, **prop)
            worst.append((r['eta'], MC.FroudeEfficiency(r['T'], V, 1.225, 0.25), r['J']))
    ok = all(e < f for e, f, _ in worst)
    check_true(G, 'Propeller efficiency below the ideal (Froude) limit', ok,
               '; '.join('J %.2f: η %.3f < %.3f' % (j, e, f) for e, f, j in worst), 'exact',
               'Momentum theory upper bound')


# ------------------------------------------------------------------------------
# Electric ducted fan (Propulsion/EDF.py)
# ------------------------------------------------------------------------------
def edf_checks():
    G = 'Electric ducted fan'

    # Course problem C1, a datasheet at rest (EDF_Course/source/tex/practice.tex): fan 93 mm across with
    # hub ratio 0.5, round exit 78 mm across, 45.0 N for 3.05 kW from the battery at 88 %, 30 500 rpm, K = 0.22.
    # The references below are its solution worked by hand, without EDF.py.
    rho, K, h, n, T = 1.225, 0.22, 0.5, 30500.0, 45.0
    Ps = 0.88 * 3050.0
    A = np.pi / 4 * 0.093 ** 2 * (1 - h ** 2)                      # annulus
    Ae = np.pi / 4 * 0.078 ** 2
    eps = Ae / A
    kappa = 1 + K * eps ** 2
    Ve = np.sqrt(T / (rho * Ae))                                   # static jet: T = rho Ae Ve^2
    FMe = 0.5 * T * Ve / Ps                                        # jet power over shaft power
    FMo = T ** 1.5 / np.sqrt(2 * rho * A) / Ps                     # against an open rotor of area A
    U = n * np.pi / 30 * 0.093 / 2 * np.sqrt((1 + h ** 2) / 2)      # at the rms radius
    phi, psi = eps * Ve / U, Ps / (rho * Ae * Ve * U ** 2)
    src = 'EDF course, problem C1, worked by hand'
    r = EDF.ReverseDesign(T, Ps, K, eps, h, n, rho, FMe=FMe)
    check(G, 'C1 at rest, from FM_e: exit area', r['Ae'], Ae, 1e-12, 'exact', src, 'm²')
    check(G, 'C1: jet speed √(T / ρ A_e)', r['Ve'], Ve, 1e-12, 'exact', src, 'm/s')
    check(G, 'C1: FM_o = T^1.5 / √(2 ρ A) / P_s', r['FMo'], FMo, 1e-12, 'exact', src)
    check(G, 'C1: rotor efficiency η_f = κ FM_e', r['eta_f'], kappa * FMe, 1e-12, 'exact', src)
    check(G, 'C1: flow coefficient φ = ε V_e / U (rms radius)', r['phi'], phi, 1e-12, 'exact', src)
    check(G, 'C1: loading ψ = P_s / (ṁ U²)', r['psi'], psi, 1e-12, 'exact', src)
    check(G, 'C1: β1 = atan(1 / φ)', r['b1'], np.degrees(np.arctan(1 / phi)), 1e-12, 'exact', src, '°')
    check(G, 'C1: β2 = atan((1 - ψ) / φ)', r['b2'], np.degrees(np.arctan((1 - psi) / phi)), 1e-12, 'exact', src, '°')
    check(G, 'C1: α2 = atan(ψ / φ)', r['a2'], np.degrees(np.arctan(psi / phi)), 1e-12, 'exact', src, '°')
    check(G, 'C1: share of lip, duct and hub δ = 1 - κ / 2ε', r['delta'], 1 - kappa / (2 * eps), 1e-12, 'exact', src)
    again = [EDF.ReverseDesign(T, Ps, K, eps, h, n, rho, FMo=FMo), EDF.ReverseDesign(T, Ps, K, eps, h, n, rho, eta_f=kappa * FMe)]
    worst = max(abs(s['A'] / A - 1) for s in again + [r])
    back = max(abs(r['T'] / T - 1), abs(r['Ps'] / Ps - 1))
    check_true(G, 'C1: the same fan from FM_o and from η_f, and T, P_s come back', worst < 1e-12 and back < 1e-12,
               'largest error: area %.1e, T and P_s %.1e' % (worst, back), 'exact', 'FM_o = √(2ε) FM_e = √(2ε) η_f / κ')
    # the solution as the course prints it, to its last digit
    printed = dict(A=(r['A'] * 1e4, 50.9, 1), Ae=(r['Ae'] * 1e4, 47.8, 1), Ve=(r['Ve'], 87.7, 1), mdot=(r['mdot'], 0.513, 3),
                   FMe=(r['FMe'], 0.735, 3), FMo=(r['FMo'], 1.007, 3), kappa=(r['kappa'], 1.194, 3), eta_f=(r['eta_f'], 0.877, 3),
                   U=(r['U'], 117.4, 1), phi=(r['phi'], 0.700, 3), psi=(r['psi'], 0.379, 3), b1=(r['b1'], 55.0, 1),
                   b2=(r['b2'], 41.5, 1), a2=(r['a2'], 28.4, 1), delta=(100 * r['delta'], 36.0, 0))
    off = [k for k, (v, p, d) in printed.items() if round(v, d) != p]
    check_true(G, 'C1: every number of the printed solution, to its last digit', not off, 'differ: ' + (', '.join(off) or 'none'),
               'published', 'EDF course, practice set solutions, C1')

    # In flight: a fixed blade where its fan line meets the throttle line of the duct (course part 3).
    A2, h2, rho2, K2, eps2, ef, beta2, U2, V2 = 0.012, 0.4, 1.1, 0.17, 0.9, 0.8, 35.0, 150.0, 30.0
    rm2 = np.sqrt(A2 / (np.pi * (1 - h2 ** 2))) * np.sqrt((1 + h2 ** 2) / 2)
    t, a, j = np.tan(np.radians(beta2)), 1 / eps2 ** 2 + K2, V2 / U2
    phi2 = (-ef * t + np.sqrt((ef * t) ** 2 + a * (2 * ef + j ** 2))) / a
    psi2 = 1 - phi2 * t
    rpm2 = U2 / rm2 * 30 / np.pi
    b = EDF.BasicEDF(K2, A2, eps2 * A2, rpm2, V2, h2, phi2, psi2, rho2)
    lines = 'ψ = 1 - φ tan β2 meets 2 η_f ψ = φ² (1/ε² + K) - (V/U)²'
    check(G, 'In flight (V/U = 0.2): η_f of the operating point', b['eta_f'], ef, 1e-12, 'cross', lines)
    check(G, '...: β2 of the operating point', b['b2'], beta2, 1e-12, 'cross', lines, '°')
    rr = EDF.ReverseDesign(b['T'], b['Ps'], K2, eps2, h2, rpm2, rho2, V=V2, eta_f=ef)
    check(G, '...: ReverseDesign from T, P_s, η_f gives the fan back (A)', rr['A'], A2, 1e-10, 'cross', 'BasicEDF, then ReverseDesign', 'm²')
    check(G, '...: and its φ', rr['phi'], phi2, 1e-10, 'cross', 'BasicEDF, then ReverseDesign')

    # the most thrust a power can give in flight: the best jet speed ratio (course part 2)
    K3, eps3, V3, ef3, Ps3 = 0.2, 1.0, 50.0, 0.8, 5000.0
    kap3 = 1 + K3 * eps3 ** 2
    r_best = 1 + np.sqrt(1 - 1 / kap3)
    T_max = ef3 * Ps3 / (V3 * kap3 * r_best)
    edge = EDF.ReverseDesign(T_max, Ps3, K3, eps3, 0.3, 30000.0, 1.225, V=V3, eta_f=ef3)
    check(G, 'Largest thrust for the power: V_e / V = 1 + √(1 - 1/κ)', edge['Ve'] / V3, r_best, 1e-6, 'exact',
          'd(T V / P_air)/dV_e = 0')
    try:
        EDF.ReverseDesign(1.001 * T_max, Ps3, K3, eps3, 0.3, 30000.0, 1.225, V=V3, eta_f=ef3)
        refused = 'not refused'
    except ValueError as err:
        refused = str(err)
    check_true(G, '...: 0.1 % more thrust is refused', refused != 'not refused', refused, 'exact', 'T V / (η_f P_s) ≤ 1 / (κ r*)')

    # the ideal duct at rest, and what the code refuses or warns about
    ideal = EDF.BasicEDF(0.0, 0.01, 0.01, 20000.0, 0.0, 0.3, 0.6, 0.4, 1.225)
    check(G, 'Ideal duct (K = 0, ε = 1) at rest: half the thrust on the lip', ideal['delta'], 0.5, 1e-12, 'exact', 'δ = 1 - 1 / 2ε')
    check(G, '...: FM_o / FM_e = √2', ideal['FMo'] / ideal['FMe'], np.sqrt(2), 1e-12, 'exact', 'FM_o = √(2ε) FM_e')
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        EDF.BasicEDF(0.2, 0.01, 0.01, 30000.0, 0.0, 0.4, 0.8, 0.1, 1.225)
    said = [str(w.message) for w in caught if 'eta_f' in str(w.message)]
    check_true(G, 'φ and ψ that no fan has (η_f > 1) give a warning', bool(said), said[0] if said else 'no warning', 'exact',
               'η_f = (κ V_e² - V²) / (2 ψ U²)')
    wrong = []
    for kw in (dict(FMe=0.7, V=10.0), dict(FMe=0.7, eta_f=0.8), dict(FMe=0.9), dict()):
        try:
            EDF.ReverseDesign(45.0, 2684.0, 0.22, 0.94, 0.5, 30500.0, 1.225, **kw)
            wrong.append(str(kw))
        except ValueError:
            pass
    check_true(G, 'ReverseDesign refuses FM in flight, two inputs, η_f > 1, none', not wrong,
               'accepted: ' + (', '.join(wrong) or 'none'), 'exact', 'ReverseDesign')


# ------------------------------------------------------------------------------
# Ducted fans in the design (Main.py fans, run_fans; Stage 1 of Docs/EDF_Integration_Plan.md)
# ------------------------------------------------------------------------------
def fan_design_checks():
    G = 'Ducted fans in the design (EDF Stage 1)'
    import tempfile
    import GUI_Design
    import GUI_Help

    # a fan group given by its role only is filled with the starting fan; values no fan can have are refused
    ac = Main.upgrade(dict(Main.template('fixed_wing'), fans={'f': dict(role='propulsion')}))
    f = ac['fans']['f']
    check_true(G, 'upgrade fills a fan group with the starting fan', all(f[k] == Main.FAN[k] for k in Main.FAN)
               and f['ry'] == -90.0 and isinstance(f['positions'][0], tuple), ', '.join('%s %s' % (k, f[k]) for k in Main.FAN),
               'exact', 'Main.new_component, Main.upgrade')
    refused = []
    for bad in (dict(hub=1.0), dict(psi=0.2), dict(D=0.0), dict(K=-0.1), dict(role='tail')):
        try:
            Main.upgrade(dict(ac, fans={'f': dict(f, **bad)}))
        except ValueError as err:
            refused.append(str(err))
    check_true(G, 'upgrade refuses hub ratio 1, η_f > 1, D = 0, K < 0, an unknown role', len(refused) == 5,
               '; '.join(refused), 'exact', 'EDF.check, Main.upgrade')
    old = {k: v for k, v in Main.AIRCRAFT.items() if k != 'fans'}
    check(G, 'A design from before the fans weighs the same', Main.run_weight(old)['W'], Main.run_weight(Main.AIRCRAFT)['W'],
          1e-12, 'exact', 'upgrade adds fans = {}', 'kg')

    # the fan line: through the typed point at rest, and on both lines anywhere
    rest = EDF.point(f, 0.0, 1.225)
    check(G, 'At rest and its rpm the fan runs at its typed φ', rest['phi'], f['phi'], 1e-12, 'exact', 'EDF.blade, EDF.operating_point')
    check(G, '...: and its typed ψ', rest['psi'], f['psi'], 1e-12, 'exact', 'EDF.blade, EDF.operating_point')
    b = EDF.blade_of(f)
    p = EDF.point(f, 25.0, 1.1, rpm=26000.0)
    j = p['V'] / p['U']
    fan_line = p['psi'] - (1.0 - p['phi'] * b['t'])
    throttle = 2.0 * b['eta_f'] * p['psi'] - (p['phi'] ** 2 * (1.0 / f['eps'] ** 2 + f['K']) - j ** 2)
    check_true(G, 'At 25 m/s and 26 000 rpm the point lies on both lines', abs(fan_line) < 1e-12 and abs(throttle) < 1e-12
               and abs(p['eta_f'] / b['eta_f'] - 1.0) < 1e-12, 'misses: fan line %.1e, throttle line %.1e' % (fan_line, throttle),
               'exact', 'ψ = 1 - φ tan β2, 2 η_f ψ = φ²(1/ε² + K) - j²')
    sw = EDF.sweep(f, 1.1, n=21)
    check(G, 'The curves end where the thrust is zero', sw['T'][-1], 0.0, 1e-9, 'exact',
          'K ε² j² + 2 η_f tan β2 ε j - 2 η_f = 0', 'N')

    # weight: the fan units at their mirrored positions
    plain = Main.template('fixed_wing')
    fanned = dict(plain, fans={'f': dict(f, positions=[(1.8, 0.21, 0.05)], mass=0.5)})
    w0, w1 = Main.run_weight(plain), Main.run_weight(fanned)
    check(G, 'Two fan units of 0.5 kg add 1 kg', w1['W'] - w0['W'], 1.0, 1e-12, 'exact', 'Hand sum of masses', 'kg')
    cg_x = (w0['W'] * w0['CG'][0] + 1.0 * 1.8) / (w0['W'] + 1.0)
    check(G, '...: and move the CG to the hand sum of moments', w1['CG'][0], cg_x, 1e-12, 'exact', 'Hand sum of mass moments', 'm')
    check(G, '...: the pair leaves the CG on the centre plane', w1['CG'][1], 0.0, 1e-12, 'exact', 'Symmetry', 'm')

    # placement and drawing
    on_wing = dict(fanned, fans={'f': dict(fanned['fans']['f'], parent='wing',
                                           positions=Main.reparent_positions(fanned, 'f', 'wing'))})
    T_on = Main.GEO.transforms(Main.upgrade(on_wing))['f']
    T_off = Main.GEO.transforms(Main.upgrade(fanned))['f']
    p_on = T_on['tp'] + T_on['Rp'] @ np.array(on_wing['fans']['f']['positions'][0])
    p_off = T_off['tp'] + T_off['Rp'] @ np.array(fanned['fans']['f']['positions'][0])
    check_true(G, 'A fan group put on the wing stays where it was', np.max(np.abs(p_on - p_off)) < 1e-9,
               'moved %.1e m' % np.max(np.abs(p_on - p_off)), 'exact', 'Main.reparent_positions')
    duct = [d for d in Main.drawing(fanned) if d['type'] == 'fan']
    radii = [np.linalg.norm(g[1] - np.array(c), axis=-1) for d in duct for g, c in zip(d['grids'], d['points'])]
    check_true(G, 'The drawing has both ducts, of the tip radius around their fans',
               len(duct) == 1 and len(duct[0]['grids']) == 2 and all(np.allclose(r, 0.5 * f['D']) for r in radii),
               '%d ducts' % sum(len(d['grids']) for d in duct), 'exact', 'Geometry.duct_grid')

    # run_fans: the operating point of EDF at the flight condition, the lift fans at the climb speed
    jet = Main.template('edf_jet')
    res = Main.run_fans(jet, Main.FLIGHT)
    g = res['fans']['fan']
    rho = AE.ISA(Main.FLIGHT['h'])[2]
    check(G, 'EDF jet: run_fans gives the thrust of EDF.point at V and ρ', g['point']['T'],
          EDF.point(jet['fans']['fan'], Main.FLIGHT['V'], rho)['T'], 1e-12, 'exact', 'EDF.point', 'N')
    check(G, '...: and the group the thrust of its two fans', g['T_total'], 2.0 * g['point']['T'], 1e-12, 'exact', 'Hand sum', 'N')
    lifted = dict(jet, fans={'up': Main.new_component('fans', 'lift')})
    up = Main.run_fans(lifted, Main.FLIGHT, rotor_settings=dict(Main.ROTOR, climb=3.0))['fans']['up']
    check_true(G, 'A lift fan runs at the climb speed of the rotor settings', up['V'] == 3.0 and up['role'] == 'lift',
               'V = %g m/s' % up['V'], 'exact', 'Main.run_fans')

    # the whole chain on the template, the CSV tables, the explanations of the inputs
    out = Main.run_all(jet, mission=dict(Main.MISSION, segments=Main.template_mission('edf_jet')), verbose=False)
    check_true(G, 'EDF jet: every analysis runs, its mission on the fans included', out['mission'] is not None
               and out['fans']['fans'] and out['weight']['W'] > 0, 'mission %s, %d fan groups' % (
                   'left out' if out['mission'] is None else 'flown', len(out['fans']['fans'])), 'exact', 'Main.run_all')
    with tempfile.TemporaryDirectory() as folder:
        _, files = Main.export_csv(dict(fans=res), folder, stamp=False)
    check_true(G, 'The CSV export writes the curves of every fan group', 'fans_fan_speed.csv' in files and 'summary.csv' in files,
               ', '.join(files), 'exact', 'Main.export_csv')
    missing = GUI_Help.missing(GUI_Design.FAN_FIELDS) + [k for k in ('Fan positions',) if k not in GUI_Help.HELP]
    missing += [] if 'fans' in GUI_Help.ROLE_HELP else ['role']
    check_true(G, 'Every input of a fan group has an explanation', not missing, ', '.join(missing) or 'none is missing',
               'exact', 'GUI_Help.missing')


# ------------------------------------------------------------------------------
# Ducted fans in the mission and the performance (Stage 2 of Docs/EDF_Integration_Plan.md)
# ------------------------------------------------------------------------------
def fan_mission_checks():
    G = 'Ducted fans in the mission and performance (EDF Stage 2)'
    import GUI_Design
    import GUI_Help

    # one fan: the rpm for a thrust, full throttle with P_max, the duct drag
    fan = dict(Main.FAN)
    _, _, rho, mu, a = AE.ISA(500.0)
    r = EDF.trim(fan, 15.0, 20.0, rho, a)
    check(G, 'The rpm trimmed for 15 N gives 15 N', r['T'], 15.0, 1e-9, 'exact', 'EDF.trim (Brent on the rpm)', 'N')
    lim = EDF.full(dict(fan, P_max=1500.0), 20.0, rho, a)
    check(G, 'Full throttle with P_max = 1500 W takes 1500 W', lim['Ps'], 1500.0, 1e-9, 'exact', 'EDF.full', 'W')
    try:
        EDF.trim(fan, 1.001 * EDF.full(fan, 20.0, rho, a)['T'], 20.0, rho, a)
        refused = 'not refused'
    except ValueError as err:
        refused = str(err)
    check_true(G, 'A thrust 0.1 % above full throttle is refused', refused != 'not refused', refused, 'exact', 'EDF.trim')
    Re = rho * 20.0 * fan['L'] / mu
    Cf = 0.455 / (np.log10(Re) ** 2.58 * (1.0 + 0.144 * (20.0 / a) ** 2) ** 0.65)
    check(G, 'Duct drag area: smooth nacelle, by hand', EDF.duct_area(fan, 20.0, rho, mu, a),
          Cf * (1.0 + 0.35 * fan['D'] / fan['L']) * np.pi * fan['D'] * fan['L'], 1e-12, 'exact',
          'f = Cf (1 + 0.35 D/L) π D L (Raymer, nacelle)', 'm²')
    check(G, '...: a typed drag area replaces it', EDF.duct_area(dict(fan, f_duct=0.001), 20.0, rho, mu, a), 0.001, 1e-15,
          'exact', 'EDF.duct_area', 'm²')
    jet = Main.template('edf_jet')
    ae = Main.run_aero(jet, Main.FLIGHT)
    _, _, rho_f, mu_f, a_f = AE.ISA(Main.FLIGHT['h'])
    check(G, 'EDF jet: the build-up holds the drag area of both ducts', ae['aircraft']['drag_areas']['fan'],
          2.0 * EDF.duct_area(jet['fans']['fan'], Main.FLIGHT['V'], rho_f, mu_f, a_f), 1e-12, 'exact', 'Main._duct_areas', 'm²')

    # the mission of the EDF jet: the fans' rpm trimmed to the thrust, the battery power through the motors
    m = Main.run_mission(jet, dict(Main.MISSION, segments=Main.template_mission('edf_jet')))
    cruise = [s for s in m['segments'] if s['kind'] == 'cruise'][0]
    _, _, rho_c, _, a_c = AE.ISA(cruise['h0'])
    P_hand = 2.0 * EDF.trim(jet['fans']['fan'], cruise['T_prop'] / 2.0, cruise['V'], rho_c, a_c)['Ps']
    check(G, 'EDF jet cruise: shaft power of the two fans at the thrust', cruise['P_prop'], P_hand, 1e-9, 'cross',
          'EDF.trim at half the thrust, times 2', 'W')
    check(G, '...: battery power = shaft power / (η motor η ESC) + P aux', cruise['P_elec'],
          cruise['P_prop'] / (Main.MISSION['eta_motor'] * Main.MISSION['eta_esc']) + Main.MISSION['P_aux'], 1e-12, 'exact',
          'MissionPlanner._electric', 'W')
    check_true(G, 'EDF jet: the fixed-wing mission is flown', m['feasible'] and 'fans' in cruise['note'],
               'charge at landing %.1f %%; %s' % (100.0 * m['soc_end'], cruise['note']), 'exact', 'MissionPlanner.FlyMission')

    # lift fans: beside lift rotors in hover, refused in forward flight without a wing and in the trimmed transition
    lc = Main.template('lift_cruise')
    lc['fans'] = {'lf': dict(Main.new_component('fans', 'lift'), positions=[(1.2, 0.5, 0.2)])}
    w = Main.run_weight(lc)
    mac, _ = Main.mission_aircraft(lc, Main.MISSION, w)
    P, ops = MP.GroupPower(mac['lift'], w['W'] * MP.G, 0.0, 0.0, 'bemt_tip')
    rot, lf = mac['lift']
    shares = [o['T'] * g['count'] / (g['count'] * MP._full_thrust(g, 0.0, 0.0, 'bemt_tip')) for o, g in zip(ops, (rot, lf))]
    check(G, 'Hover with lift rotors and lift fans: the same share of full thrust', shares[1], shares[0], 1e-3, 'cross',
          'MissionPlanner.GroupPower (rotor trim to 1e-4)')
    quad = Main.template('quadcopter')
    quad['fans'] = {'lf': dict(Main.new_component('fans', 'lift'), parent='body', symmetric=False, rpm=45000.0,
                               positions=list(quad['rotors']['lift']['positions']))}
    quad['rotors'] = {}
    refused = []
    for design, mission in ((quad, dict(Main.MISSION, segments=Main.template_mission('quadcopter'))),
                            (lc, dict(Main.MISSION, transition='trim'))):
        try:
            Main.run_mission(design, mission, weight=w if design is lc else None)
        except ValueError as err:
            refused.append(str(err))
    check_true(G, 'Refused: forward flight on lift fans without a wing, the trimmed transition with fans', len(refused) == 2,
               '; '.join(refused) or 'none refused', 'exact', 'MissionPlanner._no_lift_fans, Main.run_mission')
    ac_lc = Main.upgrade(lc)
    T_lc = Main.GEO.transforms(ac_lc)
    lt, lr = Main.lift_thrust(ac_lc, T_lc, 0.0), Main.lift_thrust(Main.upgrade(Main.template('lift_cruise')),
                                                                  Main.GEO.transforms(Main.upgrade(Main.template('lift_cruise'))), 0.0)
    check(G, 'Hover thrust: the lift rotors plus both lift fans at full throttle', lt['T'],
          lr['T'] + 2.0 * EDF.full(lc['fans']['lf'], 0.0, AE.ISA(0.0)[2], AE.ISA(0.0)[4])['T'], 1e-12, 'exact', 'Main.lift_thrust', 'N')

    # the performance: the fans' thrust at full throttle, alone and with the propeller
    rho0, a0 = AE.ISA(0.0)[2], AE.ISA(0.0)[4]
    pj = Main.run_performance(jet)
    check(G, 'EDF jet: static thrust of the performance = two fans at full throttle', pj['T_static'],
          2.0 * EDF.full(jet['fans']['fan'], 0.0, rho0, a0)['T'], 1e-12, 'exact', 'EDF.FanMap, SZ.Propulsion', 'N')
    capped = Main.template('edf_jet')
    capped['fans']['fan']['P_max'] = 1500.0
    check(G, '...: with P_max = 1500 W, two fans at 1500 W', Main.run_performance(capped)['T_static'],
          2.0 * EDF.full(capped['fans']['fan'], 0.0, rho0, a0)['T'], 1e-12, 'exact', 'EDF.full', 'N')
    both = Main.template('fixed_wing')
    both['fans'] = {'fan': Main.new_component('fans', 'propulsion')}
    pb, pp = Main.run_performance(both), Main.run_performance(Main.template('fixed_wing'))
    check(G, 'Propeller and fans: static thrust of both together', pb['T_static'], pp['T_static'] + pj['T_static'], 1e-9,
          'exact', 'SZ.CombinedMap', 'N')
    Main._POLAR_KNOTS.clear()                    # (a regression: the polars kept were shared with and without fans)
    fresh = Main.run_performance(Main.template('fixed_wing'))
    check(G, 'The drag of a design after the same one with fans is its own', pp['parabola']['CD0'],
          fresh['parabola']['CD0'], 1e-12, 'exact', 'Main.performance_airplane (the polars kept, by geometry and fans)')
    ub = Main.upgrade(both)
    prop = Main.propulsion_of(ub, Main.GEO.transforms(ub))
    pmap, fmap = prop.map.maps
    Tp, Tf = pmap.full(20.0, prop.limits)[0], fmap.full(20.0, prop.limits)[0]
    check(G, '...: at half their full thrust, each at half of its own', prop.needed(0.5 * (Tp + Tf), 20.0),
          pmap.power(0.5 * Tp, 20.0) + fmap.power(0.5 * Tf, 20.0), 1e-12, 'exact', 'SZ.CombinedMap.power', 'W')

    # the resizing keeps the fans; the new inputs are explained
    rs = Main.run_resize(jet, resize=dict(Main.RESIZE, battery='mission'), sizing=dict(Main.SIZING, V_cruise=20.0),
                         mission=dict(Main.MISSION, segments=Main.template_mission('edf_jet')))
    said = [n for n in rs['notes'] if 'fans keep their size' in n]
    check_true(G, 'The resizing keeps the fans and says what they give', rs['aircraft'] is not None and
               rs['aircraft']['fans'] == jet['fans'] and bool(said), said[0] if said else 'no note', 'exact', 'Main._fan_resize_notes')
    missing = GUI_Help.missing(GUI_Design.FAN_FIELDS)
    check_true(G, 'The new inputs of a fan group have an explanation', not missing, ', '.join(missing) or 'none is missing',
               'exact', 'GUI_Help.missing')
    # the root finder of the rpm (ADAPTS's own Brent's method: the executables leave SciPy out)
    from DuctedFan.FanPower import _brent
    check(G, "Brent's method of FanPower: the root of x^3 - 2x - 5", _brent(lambda x: x ** 3 - 2.0 * x - 5.0, 2.0, 3.0, 1e-14),
          2.0945514815423265, 1e-12, 'published', "Wallis's equation, the classic test of root finders")

    # the Mission tab draws the EDF jet's mission (a regression: its legend read a name the method does not have, and every
    # Calculate failed); drawn on figures off the screen, with the method of the tab on a stand-in for it
    import types
    import GUI_AIHELPHELPME as GUI
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    fig = Figure(figsize=(7.0, 5.5))
    FigureCanvasAgg(fig)
    tab = types.SimpleNamespace(result=m, summary=types.SimpleNamespace(set=lambda text: None), draw=lambda: None,
                                showing=lambda: m, reference=lambda: None, tried=None, _new=lambda name: None)
    (tab.ax_alt, tab.ax_pow, tab.ax_soc), (tab.ax_E, tab.ax_curve, tab.ax_prof) = fig.subplots(2, 3)
    try:
        GUI.MissionTab.redraw(tab)
        drawn = [t.get_text() for t in tab.ax_pow.get_legend().get_texts()]
    except Exception as err:
        drawn = ['%s: %s' % (type(err).__name__, err)]
    check_true(G, 'The Mission tab draws the mission on the fans, its legend naming them', 'propulsion fans (shaft)' in drawn,
               ', '.join(drawn), 'exact', 'GUI_Mission.MissionTab.redraw')


# ------------------------------------------------------------------------------
# Components, placement and the multicopter frame
# ------------------------------------------------------------------------------
def component_checks():
    G = 'Components & frame'
    R = GEO.rotation(20.0, -35.0, 110.0)
    back = np.array(GEO.angles(R))
    check_true(G, 'Rotation matrix orthonormal, angles round trip',
               np.allclose(R @ R.T, np.eye(3), atol=1e-12) and np.allclose(back, (20.0, -35.0, 110.0), atol=1e-9),
               'angles back: %.6f, %.6f, %.6f deg' % tuple(back), 'exact', 'R Rᵀ = I, inverse of R = Rz Ry Rx')

    ac = Main.upgrade(Main.AIRCRAFT)
    ac['bodies']['boom'] = dict(Main.new_component('bodies'), x=0.4, y=0.9, z=0.15, rz=10.0)
    ac['surfaces']['fin'].update(parent='boom', x=1.0, y=0.0, z=0.0)
    t = GEO.transforms(ac)['fin']['t']
    src = 'p = t_parent + R_parent p_child'
    check(G, 'Child on a yawed parent: x', t[0], 0.4 + np.cos(np.radians(10.0)), 1e-12, 'exact', src, 'm')
    check(G, 'Child on a yawed parent: y', t[1], 0.9 + np.sin(np.radians(10.0)), 1e-12, 'exact', src, 'm')
    names = [r[0] for r in Main.run_weight(ac)['rows']]
    check_true(G, 'Symmetric components off the centre plane are doubled',
               all(n in names for n in ('boom (R)', 'boom (L)', 'fin (R)', 'fin (L)', 'fuselage')),
               'the boom and the fin on it become pairs; the fuselage on the centre plane stays single',
               'exact', 'Mirror image about y = 0')

    base = Main.upgrade(Main.AIRCRAFT)
    fin = base['surfaces']['fin']
    _, cg = Main.surface_weight(fin, base['structure'])
    z_fin = [r for r in Main.run_weight(base)['rows'] if r[0] == 'fin'][0][2][2]
    check(G, 'Fin (rx = 90°): spanwise CG becomes height', z_fin, fin['z'] + cg[1], 1e-12, 'exact',
          'Rotation of the panel CG about x', 'm')

    two = copy.deepcopy(base)
    two['surfaces']['wing'].update(span=1.25, c_tip=0.6, N=5, sections=[
        dict(span=1.25, c_tip=0.4, sweep=0.0, dihedral=0.0, twist=0.0, N=5)])
    m1 = [r for r in Main.run_weight(base)['rows'] if r[0] == 'wing (R)'][0][1]
    m2 = [r for r in Main.run_weight(two)['rows'] if r[0] == 'wing (R)'][0][1]
    check(G, 'Wing split into two sections: same mass (joint rib once)', m2, m1, 1e-6, 'cross',
          'One trapezoid = two half trapezoids', 'kg')
    foil = AE.Airfoil()
    t10, t4 = np.tan(np.radians(10.0)), np.tan(np.radians(4.0))
    one_p = AE.Trapezoid(3.0, 5.0, 0.5, sweep=10.0, dihedral=4.0, twist=-3.0)
    two_p = AE.Planform([0.0, 1.25, 2.5], [0.8, 0.6, 0.4], [0.0, 1.25 * t10, 2.5 * t10],
                        [0.0, 1.25 * t4, 2.5 * t4], [0.0, -1.5, -3.0])
    check(G, 'Two-section planform: lifting line lift slope', AE._lifting_line(two_p, airfoil=foil)['CLa'],
          AE._lifting_line(one_p, airfoil=foil)['CLa'], 1e-9, 'cross', 'Same chord and twist distribution', '/rad')
    check(G, 'Two-section planform: VLM lift slope', AE._vortex_lattice(two_p, airfoil=foil)['CLa'],
          AE._vortex_lattice(one_p, airfoil=foil)['CLa'], 1e-3, 'cross',
          'Same surface, the joint added as a strip edge', '/rad')
    crank = AE.Planform([0.0, 1.5, 2.5], [0.8, 0.8, 0.3])
    check(G, 'Cranked planform: area', crank['S'], 2 * (1.5 * 0.8 + 1.0 * 0.55), 1e-12, 'exact',
          'Sum of the trapezoids', 'm²')
    check(G, 'Cranked planform: mean aerodynamic chord', crank['MAC'],
          2 / 3.5 * (1.5 * 0.64 + (0.64 + 0.24 + 0.09) / 3), 1e-12, 'exact', '2/S ∫ c² dy by hand', 'm')

    only = Main.upgrade(Main.AIRCRAFT)
    for n in ('h-tail', 'fin'):
        only['surfaces'][n]['include'] = False
    alpha = np.array([0.0, 4.0, 8.0])
    pol = Main.aircraft_polar(only, 20.0, 500.0, 'lifting_line', alpha)
    wing = AE.WingAero(3.0, 5.0, 0.5, alpha, 20.0, 500.0, airfoil=AE.Airfoil(**only['surfaces']['wing']['airfoil']))
    check(G, 'Aircraft build-up, wing only: lift equals the wing alone', pol['CL'][1], wing['CL'][1], 1e-12,
          'exact', 'One surface, reference area = its area', '')
    check(G, 'Aircraft build-up, wing only: drag = wing + fuselage', pol['CD'][1],
          wing['CD'][1] + pol['drag_areas']['fuselage'] / 3.0, 1e-12, 'exact', 'CD = CD_wing + f / S', '')

    fr = dict(Main.FRAME, layout='even', n_arms=4, angle0=45.0, arm_length=0.6, hub_d=0.25, arm_d=0.025,
              arm_t=0.0015, plate_t=0.002, stack_h=0.04, n_standoff=8, standoff_d=0.006, mount_mass=0.03)
    A_t = np.pi / 4 * (0.025 ** 2 - 0.022 ** 2)
    hand = (4 * fr['rho_arm'] * A_t * (0.6 - 0.25 / 4) + 2 * fr['rho_plate'] * 0.002 * np.pi * 0.25 ** 2 / 4
            + 8 * fr['rho_standoff'] * np.pi * 0.006 ** 2 / 4 * 0.04 + 4 * 0.03)
    check(G, 'Frame mass (arms + plates + standoffs + mounts)', MF.Weight(fr)[0], hand, 1e-12, 'exact',
          'Hand sum of the parts', 'kg')
    d, t = 0.04, 0.0004
    check(G, 'Round tube second moment vs thin wall π r³ t', MF.TubeSection('round', d, t)[1],
          np.pi * ((d - t) / 2) ** 3 * t, 1e-3, 'cross', 'Thin-wall limit', 'm⁴')
    check(G, 'Square tube second moment vs thin wall ⅔ a³ t', MF.TubeSection('square', d, t)[1],
          2 / 3 * (d - t) ** 3 * t, 1e-3, 'cross', 'Thin-wall limit', 'm⁴')
    a, Wq, dx = 0.6 * np.cos(np.radians(45.0)), 60.0, 0.03
    T, _ = MF.HoverBalance(MF.RotorPositions(fr), (dx, 0.0, 0.0), Wq)
    check(G, 'Hover balance, quad-X with the CG 30 mm aft: rear rotor', max(T), Wq / 4 * (1 + dx / a), 1e-12,
          'exact', 'Moment balance: T = W/4 (1 ± Δx / a)', 'N')
    A_arm, I_arm, _ = MF.TubeSection(fr['arm_section'], fr['arm_d'], fr['arm_t'])
    c = MF.ArmChecks(fr, [dict(T_hover=0.0, T_max=0.0, m_tip=0.0, rpm=None, blades=None)] * 4)[0]
    exact = 1.8751 ** 2 / (2 * np.pi) * np.sqrt(fr['E_arm'] * I_arm / (fr['rho_arm'] * A_arm * c['free'] ** 4))
    check(G, 'Arm bending frequency (no tip mass) vs exact cantilever', c['f1'], exact, 2e-2, 'published',
          'Euler–Bernoulli beam, β₁L = 1.8751 (the Rayleigh estimate is 1.5 % high)', 'Hz')
    c = MF.ArmChecks(fr, [dict(T_hover=20.0, T_max=40.0, m_tip=0.3, rpm=5000.0, blades=2)] * 4)[0]
    check(G, 'Arm tip deflection at the maximum thrust', c['defl_max'],
          40.0 * c['free'] ** 3 / (3 * fr['E_arm'] * I_arm), 1e-12, 'exact', 'Cantilever, δ = F L³ / (3 E I)', 'm')

    foil_r = AE.Airfoil(a0=5.73, alpha_L0=-2.0, Cl_max=1.3, Cd0=0.011, Cd2=0.6)
    quad = dict(mass=20.0, eta=1.0, P_aux=0.0, wing=False, prop=None, drag=MP.DragModel(f_extra=0.08),
                lift=MP.Rotor(3500, 4, N=2, airfoil=foil_r, c=0.055, twist=-15, tap=0.6, R=0.38, rcut=0.06))
    hover = MP.GroupPower(quad['lift'], 20.0 * MP.G, 0.0, 0.0)[0]
    check(G, 'Rotor-borne power at zero speed equals the BEM hover power',
          MP.RotorBornePower(quad, 0.0, 0.0)['P_shaft'], hover, 1e-9, 'cross',
          'Momentum model scaled to the BEM hover point', 'W')
    p12 = MP.RotorBornePower(quad, 12.0, 0.0)['P_shaft']
    check_true(G, 'Rotor-borne power drops from hover to moderate speed', p12 < hover,
               '%.0f W at 12 m/s vs %.0f W in hover' % (p12, hover), 'published',
               'Power bucket of a rotor in forward flight (Leishman)')


# ------------------------------------------------------------------------------
# Materials and airfoils of the design
# ------------------------------------------------------------------------------
def library_checks():
    G = 'Materials & airfoils'
    base = Main.run_weight(Main.AIRCRAFT)
    use = base['materials']
    check(G, 'Mass by material adds up to the total mass', sum(use['totals'].values()), base['W'], 1e-12,
          'exact', 'Every part belongs to one material', 'kg')
    st = Main.AIRCRAFT['structure']
    skin = [r['mass'] for r in use['rows'] if r['component'] == 'wing' and r['part'] == 'skin'][0]
    rho = Main.AIRCRAFT['materials'][st['mat_sk']]['rho']
    check(G, 'Wing skin mass from its material', skin, rho * st['t'] * st['Pc'] * 3.0, 1e-9, 'exact',
          'ρ t (perimeter / chord) S with the density of the material', 'kg')
    heavy = copy.deepcopy(Main.AIRCRAFT)
    heavy['materials'][Main.CARBON]['rho'] *= 2.0
    check(G, 'Doubling a material density adds the mass of its parts', Main.run_weight(heavy)['W'] - base['W'],
          use['totals'][Main.CARBON], 1e-9, 'cross', 'Part mass is proportional to the density', 'kg')
    quad = Main.template('quadcopter')
    quad['materials'][Main.ALUMINIUM] = dict(Main.MATERIALS[Main.ALUMINIUM])
    d_c = Main.run_frame(quad)['frame']['arms'][0]['defl_max']
    quad['frame']['mat_arm'] = Main.ALUMINIUM
    d_a = Main.run_frame(quad)['frame']['arms'][0]['defl_max']
    E_c, E_a = Main.MATERIALS[Main.CARBON]['E'], Main.MATERIALS[Main.ALUMINIUM]['E']
    check(G, 'Arm deflection follows the modulus of the arm material', d_a / d_c, E_c / E_a, 1e-9, 'exact',
          'δ = F L³ / (3 E I), same load and section', '')

    # a polar table sampled from the simple airfoil model must give it back
    simple = AE.Airfoil(a0=2 * np.pi, alpha_L0=-2.0, Cm0=-0.05, Cl_max=1.4, Cd0=0.01, Cd2=0.5)
    alpha = np.arange(-12.0, 20.01, 0.5)
    Cl, Cd, Cm = AE.SectionCoefficients(simple, np.radians(alpha))
    table = AE.AirfoilTable(alpha, [2e5, 1e6], [0.8 * Cl, Cl], [2.0 * Cd, Cd], [Cm, Cm])
    a0, aL0, _, Cl_max = AE._section(table, 1e6)
    check(G, 'Line fitted to a polar: lift slope', a0, 2 * np.pi, 1e-9, 'exact', 'Polar sampled from a0 = 2π', '/rad')
    check(G, 'Line fitted to a polar: zero-lift angle', np.degrees(aL0), -2.0, 1e-9, 'exact',
          'Polar sampled from α_L0 = −2°', 'deg')
    check(G, 'Cl_max of a polar', Cl_max, 1.4, 1e-12, 'exact', 'Highest tabulated Cl', '')
    lo = AE.SectionCoefficients(table, np.radians(4.0), 2e5)
    hi = AE.SectionCoefficients(table, np.radians(4.0), 1e6)
    mid = AE.SectionCoefficients(table, np.radians(4.0), np.sqrt(2e5 * 1e6))
    check(G, 'Between two polars: linear in log(Re)', float(mid[1]), 0.5 * float(lo[1] + hi[1]), 1e-12, 'exact',
          'Geometric mean Reynolds number = arithmetic mean of the polars', '')
    edge = np.radians(20.0)
    near = AE.SectionCoefficients(table, np.array([edge - 1e-7, edge + 1e-7]), 1e6)
    check_true(G, 'Post-stall extension joins the table without a step',
               abs(near[0][1] - near[0][0]) < 1e-5 and abs(near[1][1] - near[1][0]) < 1e-5,
               'ΔCl = %.1e, ΔCd = %.1e across the last tabulated angle'
               % (near[0][1] - near[0][0], near[1][1] - near[1][0]), 'exact', 'Viterna–Corrigan constants')
    flat = AE.SectionCoefficients(table, np.radians(90.0), 1e6)
    check(G, 'Post-stall extension at 90°: drag of a flat plate', float(flat[1]), 2.0, 1e-12, 'published',
          'Viterna & Corrigan (1982) with Cd,max = 2; Cl = 0 there', '')

    # wing and rotor on that table against the simple airfoil
    kw = dict(alpha=np.arange(-4.0, 12.1, 2.0), V=20.0, h=500.0)
    same = AE.AirfoilTable(alpha, [1e5, 1e6], [Cl, Cl], [Cd, Cd], [Cm, Cm])
    ws = AE.WingAero(3.0, 5.0, 0.5, airfoil=simple, **kw)
    wt = AE.WingAero(3.0, 5.0, 0.5, airfoil=same, **kw)
    check(G, 'Wing on the sampled polars: same lift slope', wt['CL_alpha'], ws['CL_alpha'], 1e-9, 'cross',
          'Lifting line with the fitted line against the simple airfoil', '/rad')
    check(G, 'Wing on the sampled polars: same CL_max', wt['CL_max'], ws['CL_max'], 1e-9, 'cross',
          'Critical section method with the tabulated Cl_max', '')
    const = AE.AirfoilTable(alpha, [1e6], [Cl], [np.full_like(Cl, 0.0123)], [Cm])
    wc = AE.WingAero(3.0, 5.0, 0.5, airfoil=const, **kw)
    check(G, 'Strip integration of a constant section drag', float(wc['CDp'][3]), 0.0123, 1e-12, 'exact',
          'CDp = ∫ cd c dy / ∫ c dy', '')
    blade = dict(n=40, N=2, c=0.055, twist=-15.0, tap=0.6, R=0.38, rcut=0.06)
    W = 3500 * 2 * np.pi / 60
    rs, rt = (BEM.Design('bemt_tip', W, 18.0, airfoil=f, **blade) for f in (simple, same))
    check(G, 'Rotor on the sampled polars: same thrust', rt['T'], rs['T'], 5e-3, 'cross',
          'BEMT with table look-up against the simple model', 'N')
    check(G, 'Rotor on the sampled polars: same power', rt['P'], rs['P'], 5e-3, 'cross',
          'BEMT with table look-up against the simple model', 'W')
    tip = 1.225 * W * 0.38 * np.sqrt(1.0 + rt['lam_r'][-1] ** 2) * 0.055 * 0.6 / BEM.MU_AIR
    check(G, 'Blade Reynolds number at the tip', rt['Re_r'][-1], tip, 1e-12, 'exact', 'ρ U c / μ by hand', '')

    # polar file: written in the XFOIL layout and read back
    import os
    import tempfile
    rows = ['   alpha    CL        CD       CDp       CM     Top_Xtr  Bot_Xtr',
            '  ------ -------- --------- --------- -------- -------- --------']
    rows += ['  %6.3f %8.4f %9.5f %9.5f %8.4f %8.4f %8.4f' % (a, l, d, 0.5 * d, m, 1.0, 1.0)
             for a, l, d, m in zip(alpha, Cl, Cd, Cm)]
    text = '\n'.join(['', '       XFOIL         Version 6.99', '', ' Calculated polar for: CHECK 2412', '',
                      ' 1 1 Reynolds number fixed          Mach number fixed', '',
                      ' xtrf =   1.000 (top)        1.000 (bottom)  ',
                      ' Mach =   0.000     Re =     0.350 e 6     Ncrit =   9.000', ''] + rows) + '\n'
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, 'check.txt')
        with open(path, 'w') as f:
            f.write(text)
        polar = AE.LoadPolar(path)[0]
    check_true(G, 'XFOIL polar file read back', polar['Re'] == 350000.0 and polar['name'] == 'CHECK 2412'
               and np.allclose(polar['Cl'], np.round(Cl, 4)) and np.allclose(polar['Cd'], np.round(Cd, 5))
               and np.allclose(polar['alpha'], alpha),
               'Re = %.0f, "%s", %d rows' % (polar['Re'], polar['name'], len(polar['alpha'])), 'exact',
               'Same numbers as written')


# ------------------------------------------------------------------------------
# Polars made with NeuralFoil: outlines, their fit, the network, the tables
# ------------------------------------------------------------------------------
# What the Python package neuralfoil 0.3.2 (size xlarge) gives for the same outlines:
# (shape, settings, alpha [deg], Re, (Cl, Cd, Cm, top_xtr, bot_xtr, confidence))
NEURALFOIL_PACKAGE = (
    (dict(kind='naca', code='2412'), {}, 4.0, 3e5,
     (0.70435812, 0.00972739841, -0.0535528847, 0.511117763, 1.0, 0.983448282)),
    (dict(kind='naca', code='23012'), {}, 12.0, 1e6,
     (1.39709586, 0.0169030175, -7.80497318e-05, 0.0511701794, 1.0, 0.979222737)),
    (dict(kind='library', name='e387'), dict(n_crit=5.0, xtr_upper=0.3, xtr_lower=0.6), 4.0, 3e5,
     (0.816454374, 0.011388198, -0.0754123989, 0.313548468, 0.583161728, 0.982410529)),
)


def neuralfoil_checks():
    import tempfile
    import AirfoilLibrary as AFL
    import GUI_Help
    import GUI_NeuralFoil as GNF
    from Airfoil.AirfoilShapes import _mean_line
    G = 'Polars from NeuralFoil'

    # the outlines
    p = AE.ShapeProperties(AE.NacaShape('2412'))
    check(G, 'NACA 2412: thickness', p['tc'], 0.12, 1e-3, 'published', 'The code says 12 % of the chord', '')
    check(G, 'NACA 2412: camber', p['camber'], 0.02, 1e-3, 'published', 'The code says 2 % of the chord', '')

    def thin(code, n=20000):
        '''A1, A2 of thin airfoil theory for a mean line'''
        th = (np.arange(n) + 0.5) * np.pi / n
        s = _mean_line(code, 0.5 * (1.0 - np.cos(th)))[1]
        return [2.0 * np.mean(s * np.cos(k * th)) for k in (0, 1, 2)]
    A = thin('23012')
    check(G, 'NACA 230 mean line: design lift coefficient', np.pi * A[1], 0.3, 0.02, 'published',
          'First digit 2 = 0.3 (thin airfoil theory, π A1)', '')
    plain, reflex = ([-0.25 * np.pi * (a1 - a2) for _, a1, a2 in (thin('2%d%s12' % (k, last)) for k in (2, 3, 4, 5))]
                     for last in '01')
    check_true(G, 'NACA 221 to 251 mean lines (reflex): hardly any pitching moment', max(np.abs(reflex)) < 1.5e-3 < 5e-3 < min(np.abs(plain)),
               'Cm %s; without reflex %s' % tuple(', '.join('%.4f' % v for v in row) for row in (reflex, plain)), 'published',
               'Meant to be 0, with constants rounded to 3 or 4 digits; Cm = −π (A1 − A2) / 4')
    xy = AE.NacaShape('4412')
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, 'check.dat')
        rows = ['%.7f %.7f' % tuple(v) for v in xy]
        with open(path, 'w') as f:                # Lednicer: both surfaces from the nose
            f.write('\n'.join(['CHECK 4412', '101. 101.', ''] + rows[100::-1] + [''] + rows[100:]))
        name, led = AE.ReadShape(path)
        with open(path, 'w') as f:                # Selig, lower surface first, 200 mm chord, moved
            f.write('\n'.join(['CHECK 4412'] + ['%.5f, %.5f' % tuple(200.0 * v + 7.0) for v in xy[::-1]]))
        sel = (AE.ReadShape(path)[1] - 7.0) / 200.0
    gap = max(np.abs(led - xy).max(), np.abs(sel - xy).max())
    check_true(G, 'Coordinate files in both orders read back', name == 'CHECK 4412' and gap < 1e-6,
               '"%s", largest difference %.1e of the chord' % (name, gap), 'exact', 'Same outline as written')

    # the 18 numbers
    w = AE.KulfanFit(AE.NormaliseShape(xy)['xy'])
    gap = np.abs(AE.KulfanFit(AE.KulfanShape(w)) - w).max()
    check_true(G, 'Fit of an outline made from 18 numbers gives them back', gap < 1e-8, 'largest difference %.1e' % gap,
               'exact', 'Linear least squares')
    names = AE.ShapeNames()
    some = list(names)[::60]
    fits = [AE.NormaliseShape(AE.LibraryShape(n))['xy'] for n in some]
    worst = max(AE.FitError(s, AE.KulfanFit(s)) for s in fits)
    check_true(G, 'Shape database: read, and matched by the fit', len(names) > 2000 and worst < 0.01,
               '%d shapes; %d of them tried, worst fit %.2f %% of the chord' % (len(names), len(some), 100.0 * worst),
               'cross', 'Limit of Data/build_data.py')

    # the network
    others = []
    for shape, settings, alpha, Re, ref in NEURALFOIL_PACKAGE:
        s = AE.NormaliseShape(AFL.shape_points(shape))
        r = AE.NeuralFoil(AE.KulfanFit(s['xy']), alpha + s['rotation'], Re, **settings)
        label = '%s, %g°, Re %.0e%s' % (AFL.shape_name(shape), alpha, Re, ', tripped' if settings else '')
        for key, value in zip(('Cl', 'Cd'), ref):
            check(G, '%s: %s' % (label, key), r[key][0], value, 1e-6, 'cross', 'Python package neuralfoil 0.3.2, xlarge', '')
        others += [abs(r[k][0] - v) for k, v in zip(('Cm', 'top_xtr', 'bot_xtr', 'confidence'), ref[2:])]
    check_true(G, 'The same cases: Cm, transition points, confidence', max(others) < 1e-6,
               'largest difference %.1e' % max(others), 'cross', 'Python package neuralfoil 0.3.2, xlarge')
    a = np.arange(-15.0, 15.1, 1.0)
    up = AE.NeuralFoil(w, a, 3e5, xtr_upper=0.2)
    down = AE.NeuralFoil(np.concatenate([-w[8:16], -w[:8], [-w[16], w[17]]]), -a, 3e5, xtr_lower=0.2)
    gap = max(np.abs(up['Cl'] + down['Cl']).max(), np.abs(up['Cd'] - down['Cd']).max(), np.abs(up['Cm'] + down['Cm']).max(),
              np.abs(up['top_xtr'] - down['bot_xtr']).max())
    check_true(G, 'Section upside down at −α: −Cl, Cd, −Cm', gap < 1e-12, 'largest difference %.1e' % gap, 'exact', 'Symmetry')

    # the tables
    foil = AE.AirfoilTable(polars=AE.NeuralPolars(AE.NacaShape('2412'), 3e6)[0])
    A = thin('2412')
    check(G, 'NACA 2412: zero-lift angle', np.degrees(AE._section(foil, 3e6)[1]), np.degrees(0.5 * (A[0] - A[1])), 0.12, 'cross',
          'Thin airfoil theory (no thickness, no boundary layer)', 'deg')
    plate = AE.NacaShape('0009')
    a = np.arange(-15.0, 25.1, 0.5)
    raw = AE.NeuralFoil(AE.KulfanFit(AE.NormaliseShape(plate)['xy']), a, 1e5)['Cl']
    foil = AE.AirfoilTable(polars=AE.NeuralPolars(plate, 1e5, alpha=(-15.0, 25.0, 0.5), conf_min=0.0)[0])
    stall = np.degrees(foil['polars'][0]['fit']['a_stall'])
    check_true(G, 'Thin section at a low Re: Cl_max is the first stall', stall < 12.0 and raw[-1] > foil['polars'][0]['fit']['Cl_max'],
               'stall at %.1f° with Cl %.2f; the lift at 25° is %.2f' % (stall, foil['polars'][0]['fit']['Cl_max'], raw[-1]),
               'cross', 'NACA 0009, Re = 1e5; the table ends before the lift is back')
    cut, _ = AE.NeuralPolars(plate, 1e5)
    kept, notes = AE.NeuralPolars(plate, 5e4)
    try:
        AE.NeuralPolars(plate, 1e5, conf_min=0.9999)
        refused = False
    except ValueError:
        refused = True
    check_true(G, 'Confidence: ends cut, a dip inside kept with a note', min(cut[0]['confidence'][[0, -1]]) >= AE.CONF_MIN
               and cut[0]['alpha'][0] > -15.0 and min(kept[0]['confidence']) < AE.CONF_MIN and len(notes) == 1 and refused,
               'Re 1e5: %g to %g°; Re 5e4: %s' % (cut[0]['alpha'][0], cut[0]['alpha'][-1], '; '.join(notes) or 'no note'),
               'exact', 'Limit %g; a polar without enough angles is refused' % AE.CONF_MIN)

    # in a design
    d, _ = AFL.FromNeuralFoil(dict(kind='file', name='CHECK 4412', points=xy.tolist()), [2e5, 1e6], xtr_upper=0.1)
    ac = copy.deepcopy(Main.AIRCRAFT)
    ac['airfoils']['made'] = d
    ac['surfaces']['wing']['airfoil_name'] = 'made'
    back = Main.upgrade(json.loads(json.dumps(ac)))['airfoils']['made']
    recipe = back['neuralfoil']
    again, _ = AFL.FromNeuralFoil(recipe['shape'], [q['Re'] for q in back['polars']], **{k: v for k, v in recipe.items() if k != 'shape'})
    check_true(G, 'Table made again from what a design file keeps', again == AFL.normalise(back) == d,
               '%d polars, note "%s"' % (len(again['polars']), again['note']), 'exact', 'Same table')
    flight = dict(Main.FLIGHT)
    low, high = Main.airfoil_reynolds(ac, flight, 'made')['wing']
    _, _, rho, mu, _ = AE.ISA(flight['h'])
    check(G, 'Reynolds number of the wing root for the suggestion', high, rho * flight['V'] * ac['surfaces']['wing']['c_root'] / mu,
          1e-12, 'exact', 'ρ V c / μ by hand', '')
    r = AE.SuggestReynolds(low, high)
    check_true(G, 'Suggested Reynolds numbers cover the range', r[0] <= low and r[-1] >= high and r[1] > low and r[-2] < high,
               '%s for %.3g to %.3g' % (GNF.show_reynolds(r), low, high), 'exact', '1, 2, 5 × powers of ten')
    text = GNF.show_reynolds([950.0, 5e4, 1.5e6, 123456.0])
    missing = GUI_Help.missing(GNF.POLAR_FIELDS, GNF.LAYER_FIELDS) + [k for _, k in GNF.SOURCES if k not in GUI_Help.HELP]
    check_true(G, 'Dialog: Reynolds numbers read as written, every input explained',
               GNF.read_reynolds(text) == [950.0, 5e4, 123456.0, 1.5e6] and GNF.read_reynolds('2e5 50k;1.5M') == [5e4, 2e5, 1.5e6]
               and not missing, '"%s"; %s' % (text, ', '.join(missing) or 'no explanation is missing'), 'exact',
               'GUI_NeuralFoil.read_reynolds, GUI_Help.missing')


# ------------------------------------------------------------------------------
# Stage 3 models: rotor and inflow models, wakes, nonlinear lifting line,
# statistical weight, solver scope
# ------------------------------------------------------------------------------
def solver_checks():
    G = 'Solvers (Stage 3 models)'
    import RotorWake as RW
    foil = AE.Airfoil()                           # a0 = 2 pi, no camber, Cd0 + Cd2 a^2
    blade = dict(n=40, N=3, airfoil=foil, c=0.05, twist=-8.0, tap=0.7, R=0.4, rcut=0.06)
    W = 300.0
    r = BEM.Design('momentum', W, 12.0, **blade)
    b = BEM._blade(40, 3, 0.05, 0.7, -8.0, 0.4, 0.06)
    x, sr = b['x'], b['sigma_r']
    th = np.deg2rad(12.0) + b['twist']
    C1, C2 = _trapz(0.5 * sr * 2 * np.pi * th * x ** 2, x), _trapz(0.5 * sr * 2 * np.pi * x, x)
    lam = (-C2 + np.sqrt(C2 ** 2 + 8 * C1)) / 4               # CT = C1 - C2 lam = 2 lam^2
    CT = C1 - C2 * lam
    check(G, 'Momentum + profile power: hover thrust', r['CT'], CT, 1e-9, 'exact',
          'Linear blade elements + momentum, quadratic solved by hand', '')
    Cd = foil['Cd0'] + foil['Cd2'] * (6 * CT / b['sigma'] / (2 * np.pi)) ** 2
    CP = BEM.KAPPA * CT * lam + Cd * _trapz(0.5 * sr * x ** 3, x)
    check(G, 'Momentum + profile power: hover power', r['CP'], CP, 1e-9, 'exact',
          'κ CT λi + ∫ σ Cd x³ / 2 dx by hand (κ = 1.15)', '')
    c = BEM.Design('momentum', W, 14.0, V=5.0, **blade)
    li = c['lam_mean'] - c['lam_c']
    check(G, 'Momentum + profile power in climb: CT = 2 λi (λc + λi)', c['CT'], 2 * li * c['lam_mean'], 1e-9,
          'exact', 'Momentum theory in climb', '')
    wip = BEM.Design('wip', W, 12.0, **blade)
    check_true(G, 'Work-in-progress slot runs momentum + profile power', wip['P'] == r['P'] and
               wip['method'] == 'wip', 'P = %.3f W (momentum %.3f W)' % (wip['P'], r['P']), 'exact',
               'Same function until the slot is written')

    # Pitt-Peters (static)
    CTf, mu, lam_fs = 0.006, 0.2, -0.01
    v0 = MC.ForwardInflow(CTf, mu, lam_fs) - lam_fs
    chi = np.arctan2(mu, lam_fs + v0)
    v0_, vs, vc = BEM.PittPeters(CTf, 0.0, 0.0, mu, lam_fs, v0)
    check(G, 'Pitt-Peters, thrust only: fore-aft gradient vc / v0', vc / v0_, 15 * np.pi / 32 * np.tan(chi / 2),
          1e-12, 'published', 'Chen, NASA TM 102219 (1989), eq. 13 and Table 2: (15π/32) tan(χ/2)', '')
    check(G, 'Pitt-Peters, thrust only: no lateral gradient', abs(vs) + 1.0, 1.0, 1e-15, 'published',
          'Chen 1989, Table 2 (Ks = 0)', '')
    vh = np.sqrt(CTf / 2)
    _, vs_h, vc_h = BEM.PittPeters(CTf, 1e-4, 1e-4, 0.0, 0.0, vh)
    check(G, 'Pitt-Peters in hover: roll moment gain', vs_h / 1e-4, -1.0 / vh, 1e-12, 'published',
          'Chen 1989, eq. 15: L22 = −1 / v0', '/unit Cl')
    check(G, 'Pitt-Peters in hover: pitch moment gain', vc_h / 1e-4, -1.0 / vh, 1e-12, 'published',
          'Chen 1989, eq. 15: L33 = −1 / v0', '/unit Cm')

    # Mangler-Squire
    xx = np.linspace(0.0, 1.0, 4001)
    psi = np.linspace(0.0, 2 * np.pi, 721)[:-1]
    mean = 2 * _trapz(BEM.ManglerSquireShape(BEM.ManglerSquire(xx, np.radians(75.0)), psi).mean(axis=0) * xx, xx)
    check(G, 'Mangler-Squire: disk mean of the inflow = λ0', mean, 1.0, 1e-3, 'published',
          'Mangler & Squire, ARC R&M 2642 (1950), eq. 17', '')
    c1 = BEM.ManglerSquire(np.array([0.5]), np.pi / 2, type_I=1.0)[1][0]
    check(G, 'Mangler-Squire, elliptic load, χ = 90°: first harmonic', c1 / 0.5, -3 * np.pi / 16, 1e-12,
          'published', 'R&M 2642, eq. 10: a11 = −(3π/16) √(1−μ0²) at i = 0', '/x')
    axial = BEM.ManglerSquireShape(BEM.ManglerSquire(xx, 0.0), psi)
    check_true(G, 'Mangler-Squire in axial flow: no azimuth variation', np.ptp(axial, axis=0).max() < 1e-12,
               'largest variation %.1e' % np.ptp(axial, axis=0).max(), 'exact', 'tan(χ/2) = 0 removes every harmonic')
    rear = BEM.ManglerSquireShape(BEM.ManglerSquire(np.array([0.75]), np.radians(45.0), type_I=1.0), 0.0)[0]
    front = BEM.ManglerSquireShape(BEM.ManglerSquire(np.array([0.75]), np.radians(45.0), type_I=1.0), np.pi)[0]
    check_true(G, 'Mangler-Squire: more inflow at the rear of the disk', rear > front,
               'ψ = 0 (aft) %.3f, ψ = 180° (front) %.3f' % (rear, front), 'published',
               'Downwash grows from the leading to the trailing edge (R&M 2642, Chen 1989)')

    # wakes
    CTk, Nk, twk = 0.005, 3, -8.0
    B, C = -0.000729 * twk, -2.3 + 0.206 * twk
    m, n = 1 - 0.25 * np.exp(0.04 * twk), 0.5 - 0.0172 * twk
    k1 = B + C * CTk ** m / Nk ** n
    k2 = -np.sqrt(CTk - Nk ** n * (-B / C) ** (1 / m))
    _, z = RW.KocurekTanglerHover(np.array([5.0]), CTk, 0.08, twk, Nk)
    check(G, 'Kocurek-Tangler hover wake: descent after 5 rad', z[0],
          k1 * 2 * np.pi / Nk + k2 * (5.0 - 2 * np.pi / Nk), 1e-12, 'exact',
          'Kocurek & Tangler (1977) constants by hand', 'R')
    xs = np.linspace(0.2, 1.0, 20)
    wk = RW.PrescribedWake(CTk, 0.08, xs, 0.05 * xs, 3, 0.4, 0.03, twk, 300.0, model='helix')
    r_far, z1, _ = RW.WakePath(wk, 3000.0)
    z0 = RW.WakePath(wk, 2999.0)[1]
    check(G, 'Momentum helix, hover: far wake radius', r_far, 1 / np.sqrt(2), 1e-4, 'published',
          'Momentum theory: slipstream contracts to R / √2', 'R')
    check(G, 'Momentum helix, hover: far wake descent per radian', z0 - z1, 2 * wk['lam_i'], 1e-4, 'published',
          'Momentum theory: 2 v_i far below the disk', 'R')

    # nonlinear lifting line
    p = AE.Trapezoid(3.0, 5.0, 0.5, twist=-3.0)
    al = np.arange(-4.0, 16.0, 2.0)
    straight = AE.Airfoil(alpha_L0=-2.0, Cl_max=50.0)
    lin = AE.SurfaceAero(p, al, 20.0, 500.0, airfoil=straight, method='lifting_line', n=40)
    nl = AE.SurfaceAero(p, al, 20.0, 500.0, airfoil=straight, method='nonlinear_ll', n=40, peak=False)
    check(G, 'Nonlinear lifting line, straight-line airfoil = linear', nl['CL'][-1], lin['CL'][-1], 1e-9,
          'cross', 'Same stations, no stall: the nonlinear solution is the linear one', '')
    flat = AE.SurfaceAero(p, al, 20.0, 500.0, airfoil=AE.Airfoil(alpha_L0=-2.0, Cl_max=1.4), method='nonlinear_ll')
    check_true(G, 'Nonlinear lifting line: wing CL_max below the section Cl_max', flat['CL_max'] <= 1.4 + 1e-9,
               'CL_max %.4f, section Cl_max 1.4 (Cl stays flat past the stall)' % flat['CL_max'], 'exact',
               'cl ≤ Cl_max at every station, so their chord-weighted mean is too')

    # statistical weight and the empty-weight fraction
    ac = Main.upgrade(Main.AIRCRAFT)
    ac['solvers']['weight'] = 'areal'
    rows = {nm: m for nm, m, _ in Main.run_weight(ac)['rows']}
    S_side = GEO.planform(ac['surfaces']['wing'])['area']
    check(G, 'Areal density: wing mass (one side)', rows['wing (R)'], ac['solvers']['areal_surface'] * S_side,
          1e-12, 'exact', 'ρA × planform area', 'kg')
    A, cg = GEO.planform_centroid(ac['surfaces']['wing'])
    check(G, 'Planform centroid of a trapezoid, spanwise', cg[1], 2.5 * (1 + 2 * 0.5) / (3 * (1 + 0.5)), 1e-12,
          'exact', 'b (1 + 2λ) / (3 (1 + λ))', 'm')
    ac = Main.upgrade(Main.AIRCRAFT)
    ac['solvers'].update(fraction=True, empty_fraction=0.65)
    wf = Main.run_weight(ac)
    useful = sum(pm[1] for pm in ac['point_masses'] if pm[3])
    check(G, 'Empty-weight fraction: take-off mass', wf['W'], useful / (1 - 0.65), 1e-12, 'exact',
          'W_TO = useful load / (1 − f)', 'kg')
    check(G, 'Empty-weight fraction: mass by material still adds up', sum(wf['materials']['totals'].values()),
          wf['W'], 1e-12, 'exact', 'Sum of the scaled parts', 'kg')

    # scope
    ac = Main.upgrade(Main.AIRCRAFT)
    ac['surfaces']['wing']['aero_model'] = 'vlm'
    used = {}
    for scope in Main.SCOPES:
        ac['solvers']['scope'] = scope
        used[scope] = (Main.model_of(ac, 'aero', ac['surfaces']['wing']),
                       Main.model_of(ac, 'aero', ac['surfaces']['fin']))
    check_true(G, 'Scope: override / global / per component', used == dict(
        override=('vlm', 'lifting_line'), **{'global': ('lifting_line', 'lifting_line')},
        component=('vlm', 'lifting_line')), str(used), 'exact', 'The rules of Main.model_of')


# ------------------------------------------------------------------------------
# Fixed bugs: one or more checks for every fixed item of Docs/Bug_Tracker.md,
# so that it cannot come back unnoticed (the name starts with its ID)
# ------------------------------------------------------------------------------
def regression_checks():
    G = 'Fixed bugs (Docs/Bug_Tracker.md)'
    import tempfile
    import RotorWake as RW

    def raises(f):
        try:
            f()
        except ValueError as err:
            return str(err)
        return None

    def notes(f):
        '''result of f() and the text of the warnings it raised'''
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            res = f()
        return res, [str(w.message) for w in caught]

    # AIR-1: a polar table that ends before the stall (an XFOIL sweep from 0 deg)
    simple = AE.Airfoil(a0=5.73, alpha_L0=-2.0, Cl_max=1.3, Cd0=0.011, Cd2=0.6)
    a = np.arange(0.0, 15.01, 0.5)
    cl, cd, cm = AE.SectionCoefficients(simple, np.radians(a))
    sweep = AE.AirfoilTable(polars=[dict(Re=2e5, alpha=a, Cl=cl, Cd=cd, Cm=cm)], name='0..15')
    s4 = AE.SectionCoefficients(simple, np.radians(-4.0))
    t4 = AE.SectionCoefficients(sweep, np.radians(-4.0), 2e5)
    check(G, 'AIR-1: table from 0°, Cl at −4° (continued along its lift line)', float(t4[0]), float(s4[0]),
          1e-9, 'exact', 'The airfoil the table was sampled from (was −0.093 vs −0.200)', '')
    check(G, 'AIR-1: table from 0°, Cd at −4° (continued along its drag trend)', float(t4[1]), float(s4[1]),
          1e-9, 'exact', 'The airfoil the table was sampled from (was 0.0989 vs 0.0139)', '')
    W = 3500.0 * 2.0 * np.pi / 60.0
    geo = dict(n=50, N=2, c=0.055, tap=0.6, R=0.38, rcut=0.06)
    ref = BEM.Design('bemt_tip', W, 12.0, airfoil=simple, twist=-15.0, **geo)
    run, said = notes(lambda: BEM.Design('bemt_tip', W, 12.0, airfoil=sweep, twist=-15.0, **geo))
    check(G, 'AIR-1: rotor on a table from 0°, power (tips at −2°)', run['P'], ref['P'], 1e-3, 'cross',
          'BEMT on the airfoil the table was sampled from (was +246 %)', 'W')
    check_true(G, 'AIR-1: the log says when angles below such a table are used',
               any('without a stall' in n for n in said), '%d note(s)' % len(said), 'exact',
               'SectionLookup.ExtensionNote')

    # AIR-2: Reynolds number from the file name, or None (the GUI then asks)
    names = {'naca2412_Re200k.csv': 2e5, 'naca2412_Re_500k.dat': 5e5, 'clarky_re3e5.txt': 3e5,
             'foil_Re2M.csv': 2e6, 'NACA 2412_T1_Re0.200_M0.00_N9.0.txt': 2e5,
             'xf-n2412-il-200000.txt': 2e5, 'sd7037_Re100000.txt': 1e5, 'foil_Re200.csv': None}
    got = {n: AE._reynolds_from_name(n) for n in names}
    check_true(G, 'AIR-2: Reynolds number read from file names', got == names,
               ', '.join('%s → %s' % (n.split('.')[0], '%.3g' % v if v else 'ask') for n, v in got.items()),
               'exact', 'k, M, exponent, XFLR5 millions, airfoiltools; "Re200" is ambiguous')

    # AIR-3: a transposed rectangular table is refused
    al = np.arange(-4.0, 16.0, 1.0)
    cl2 = np.vstack([0.1 * al + 0.2, 0.11 * al + 0.2])
    msg = raises(lambda: AE.AirfoilTable(al, [2e5, 1e6], cl2.T, np.full_like(cl2.T, 0.01)))
    check_true(G, 'AIR-3: a transposed Cl / Cd table is refused', msg is not None and 'shape' in msg,
               msg or 'accepted', 'exact', 'Shape (n_Re, n_alpha) checked')

    # AIR-4, AIR-5: polar files
    with tempfile.TemporaryDirectory() as folder:
        plain = os.path.join(folder, 'plain.csv')
        with open(plain, 'w') as f:
            f.write('alpha,cl,cd\n' + ''.join('%g,%g,0.01\n' % (v, 0.1 * v + 0.2) for v in al))
        check(G, 'AIR-4: LoadPolars with one Reynolds number for every file',
              AE.LoadPolars([plain], Re=2.5e5)['Re'][0], 2.5e5, 1e-12, 'exact', 'Re given as a number', '')
        units = os.path.join(folder, 'units.csv')
        with open(units, 'w') as f:
            f.write('Alpha (rad),Cl (-),Cd [-]\n'
                    + ''.join('%.9f,%g,0.01\n' % (np.radians(v), 0.1 * v + 0.2) for v in al))
        back = AE.LoadPolar(units, 3e5)[0]
        check_true(G, 'AIR-5: headers with units; alpha in radians converted',
                   np.allclose(back['alpha'], al, atol=1e-6),
                   'alpha %.3f to %.3f deg read back' % (back['alpha'][0], back['alpha'][-1]), 'exact',
                   'Same numbers as written')

    # AIR-6: no angles at all
    empty = AE.SectionCoefficients(sweep, np.zeros(0), np.zeros(0))
    check_true(G, 'AIR-6: a tabulated airfoil at no angles gives empty arrays',
               all(v.shape == (0,) for v in empty), str([v.shape for v in empty]), 'exact', 'Shape of the input')

    # ROT-1: Drees with the air flowing up through the disk (shaft tilted far aft)
    up = BEM.Simulation(W, (2.0, 0.0, 0.0), V=8.0, alpha_s=75.0, inflow='drees', airfoil=simple,
                        twist=-15.0, **geo)
    chi = np.radians(up['chi'])
    check(G, 'ROT-1: Drees gradient with net upflow (χ = %.0f°)' % up['chi'], up['kx'],
          4.0 / 3.0 * (1.0 - np.cos(chi) - 1.8 * up['mu'] ** 2) / np.sin(chi), 1e-9, 'published',
          'Drees: kx = 4/3 (1 − cos χ − 1.8 μ²) / sin χ, χ = atan(μ / |λ|) (was 11.3)', '')

    # ROT-2: Mangler-Squire with the load type fitted to the blade
    xx = np.linspace(0.0, 1.0, 2001)
    nu = np.sqrt(1.0 - xx ** 2)
    blend = xx * (0.7 * 3.75 * xx ** 2 * nu + 0.3 * 1.5 * nu)         # per unit radius
    check(G, 'ROT-2: load type fit recovers a 30 % type I load', BEM.ManglerSquireLoadType(xx, blend), 0.3,
          1e-5, 'exact', 'Least squares of the two load shapes over the disk (trapezoid rule, '
          'steep at the rim)', '')
    ms = BEM.Simulation(W, (12.0, 0.0, 0.0), V=10.0, alpha_s=-5.0, inflow='mangler_squire', airfoil=simple,
                        twist=-15.0, **geo)
    check_true(G, 'ROT-2: Mangler-Squire induced power not below the ideal T v_i', ms['kappa'] >= 1.0,
               'κ = %.3f with type I share %.2f (type III alone gave 0.41)' % (ms['kappa'], ms['type_I']),
               'cross', 'Momentum theory: uniform inflow needs the least induced power')

    # ROT-3: DesignTrim scans the upper bound, and says when the thrust is below the range
    blade = dict(n=40, N=2, airfoil=AE.Airfoil(), c=0.055, twist=-15.0, tap=0.6, R=0.38, rcut=0.06)
    T125 = BEM.Design('bemt_tip', W, 12.5, **blade)['T']
    tr = BEM.DesignTrim(T125, 'bemt_tip', W, theta_bounds=(-10.0, 13.0), **blade)
    check(G, 'ROT-3: trim that is only reachable next to the upper bound', tr['theta'], 12.5, 1e-6, 'exact',
          'Thrust of 12.5° asked, bounds −10 to 13° (the scan stopped at 12°)', 'deg')
    T_low = BEM.Design('bemt_tip', W, -10.0, **blade)['T']
    msg = raises(lambda: BEM.DesignTrim(T_low - 1.0, 'bemt_tip', W, **blade))
    check_true(G, 'ROT-3: thrust below the lowest collective gets its own message',
               msg is not None and 'lowest collective' in msg, msg or 'no error', 'exact',
               'Not "cannot produce"')

    # WING-1: the nonlinear lifting line keeps Cl_max at higher Mach numbers
    p = AE.Trapezoid(3.0, 5.0, 0.5)
    foil = AE.Airfoil(alpha_L0=-2.0, Cm0=-0.05, Cl_max=1.4)
    slow = AE.SurfaceAero(p, [4.0], 20.0, 0.0, airfoil=foil, method='nonlinear_ll')
    fast = AE.SurfaceAero(p, [4.0], 150.0, 0.0, airfoil=foil, method='nonlinear_ll')
    check(G, 'WING-1: nonlinear lifting line CL_max at M 0.44 = at M 0.06', fast['CL_max'], slow['CL_max'],
          1e-3, 'cross', 'Prandtl–Glauert scales the lift slope, not Cl_max (was 1.547 vs 1.392)', '')

    # WING-2: Planform arrays must have one value per station
    msg = raises(lambda: AE.Planform([0.0, 1.0, 2.5], [1.0, 0.8, 0.5], x_le=[0.0, 0.5]))
    check_true(G, 'WING-2: Planform refuses an x_le with too few values', msg is not None, msg or 'accepted',
               'exact', 'One value per station')

    # WAKE-1: velocity in the wake tube of a propeller and of a climbing rotor
    xs = np.linspace(0.2, 1.0, 30)
    prop = RW.PrescribedWake(0.006, 0.08, xs, 0.05 * xs, 3, 0.4, 0.03, -8.0, 300.0, lam_fs=0.2)
    check(G, 'WAKE-1: propeller wake, far downstream: 2 v_i', RW.TubeVelocity(prop, 5000.0),
          2.0 * prop['lam_i'] * prop['WR'], 1e-5, 'published',
          'Momentum theory: 2 v_i in the far slipstream (was −46 %)', 'm/s')
    climb = RW.PrescribedWake(0.006, 0.08, xs, 0.05 * xs, 3, 0.4, 0.03, -8.0, 300.0, lam_fs=0.0387,
                              model='helix')
    age = 20.0
    r_t, z_t, _ = RW.WakePath(climb, age)
    cont = ((climb['lam_fs'] + climb['lam_i']) / r_t ** 2 - climb['lam_fs']) * climb['WR']
    check(G, 'WAKE-1: momentum helix in climb: continuity on the whole flow', RW.TubeVelocity(climb, age),
          cont, 1e-9, 'exact', 'Flow through the tube conserved, %.2f R below the disk' % -z_t, 'm/s')

    def error_of(f):
        '''text of the error f() raises (any kind, with its type), or None'''
        try:
            f()
        except Exception as err:
            return '%s: %s' % (type(err).__name__, err)
        return None

    # TOP-1, TOP-2: axial momentum inflow in descent, at and near V_c = -2 v_h
    CT_d, lam_h = 0.008, MC.HoverInflow(0.008)

    def induced(x):
        return (MC.AxialInflow(CT_d, x * lam_h) - x * lam_h) / lam_h

    check(G, 'TOP-1: AxialInflow at exactly V_c = −2 v_h', induced(-2.0), 1.0, 1e-12, 'exact',
          'Windmill brake root where it starts: λi = λh (was NaN)', 'λh')
    check(G, 'TOP-2: vortex ring fit ends on the windmill brake branch', induced(-2.0 + 1e-9), 1.0, 1e-6,
          'exact', 'Its x⁴ term bent to meet the branch (was 1.026)', 'λh')
    check(G, 'TOP-2: the fit is still Leishman\'s at V_c = −v_h', induced(-1.0), 1.816, 2e-3, 'published',
          'Leishman\'s vortex ring fit with κ = 1: 1.816 at x = −1', 'λh')

    # TOP-3, DES-2, GUI-4: the notes at the top of a module are its docstring
    import ast
    modules = ('Aerodynamics/MomentumCode.py', 'Design/WeightEstimate.py', 'Design/Geometry.py',
               'Design/MissionPlanner.py', 'Design/MulticopterFrame.py', 'existingdata/Material_Properties.py',
               'existingdata/AirfoilLibrary.py', 'functional/GUI_Help.py', 'functional/GUI_Design.py',
               'functional/GUI_AIHELPHELPME.py')
    def has_docstring(rel):
        with open(os.path.join(_HERE, rel), encoding='utf-8') as f:
            return bool(ast.get_docstring(ast.parse(f.read())))

    missing = [rel for rel in modules if not has_docstring(rel)]
    check_true(G, 'TOP-3, DES-2, GUI-4: the notes of 10 modules are their docstrings', not missing,
               'no docstring: ' + ', '.join(missing) if missing else 'all 10 have one', 'exact',
               'ast.get_docstring of each file')
    missing = [rel for rel in ('Main.py', 'Validation.py') if not has_docstring(rel)]
    check_true(G, 'OUT-2: the notes of Main.py and Validation.py are their docstrings', not missing,
               'no docstring: ' + ', '.join(missing) if missing else 'both have one', 'exact',
               'ast.get_docstring of each file')

    # OUT-1: the blade drag of the mission comes from the section model of the rotor code
    sigma = 0.06
    check(G, 'OUT-1: mission blade drag = SectionDrag (cambered airfoil)', MP._blade_cd(simple, 0.5 * sigma / 6.0, sigma),
          float(AE.SectionDrag(simple, 0.5)), 1e-12, 'exact', 'Mean Cl 0.5 (was 0.0156 against 0.0126)', '')

    # DES-1: these modules find the other folders with only their own folder on the import path
    import subprocess
    failed = []
    for folder, module in (('Design', 'MissionPlanner'), ('existingdata', 'AirfoilLibrary'),
                           ('functional', 'GUI_AIHELPHELPME')):
        run_ = subprocess.run([sys.executable, '-E', '-B', '-c', 'import %s' % module],
                              cwd=os.path.join(_HERE, folder), capture_output=True, text=True)
        if run_.returncode != 0:
            failed.append('%s: %s' % (module, (run_.stderr.strip().splitlines() or ['?'])[-1]))
    check_true(G, 'DES-1: MissionPlanner, AirfoilLibrary, GUI_AIHELPHELPME import on their own', not failed,
               '; '.join(failed) or 'all three import with only their own folder on the path', 'exact',
               'A fresh Python started in the folder of each')

    # DATA-1, DATA-2: the airfoil library (in a scratch folder, never the real one)
    import AirfoilLibrary as AFL
    user_dir = AFL.USER_DIR
    with tempfile.TemporaryDirectory() as folder:
        AFL.USER_DIR = os.path.join(folder, 'airfoils')
        try:
            AFL.save_user('NACA 2412 xfoil', AFL.Simple(a0=6.0))
            AFL.save_user('naca 2412 xfoil', AFL.Simple(a0=5.0))
            both = {n: d['a0'] for n, d in AFL.user_library().items()}
            AFL.delete_user('naca 2412 xfoil')
            left = sorted(AFL.user_library())
        finally:
            AFL.USER_DIR = user_dir
        plain = os.path.join(folder, 'plain.csv')
        with open(plain, 'w') as f:
            f.write('alpha,cl,cd\n' + ''.join('%g,%g,0.01\n' % (v, 0.1 * v + 0.2) for v in al))
        _, definition = AFL.FromFiles([plain], Re=2.5e5)
    check_true(G, 'DATA-1: two airfoils whose names share a file name are both kept',
               both == {'NACA 2412 xfoil': 6.0, 'naca 2412 xfoil': 5.0} and left == ['NACA 2412 xfoil'],
               'saved %s; after deleting the second: %s' % (both, left), 'exact', 'Numbered file name')
    check(G, 'DATA-2: FromFiles with one Reynolds number for every file', definition['polars'][0]['Re'],
          2.5e5, 1e-12, 'exact', 'Re given as a number', '')

    # GUI-1: a rotor at rest is refused with a clear message
    ac = Main.template('lift_cruise')
    lift = next(n for n, r in ac['rotors'].items() if r['role'] == 'lift')
    ac['rotors'][lift]['rpm'] = 0.0
    msg = error_of(lambda: Main.run_rotor(ac, Main.FLIGHT, Main.ROTOR))
    check_true(G, 'GUI-1: a rotor group at 0 rpm is refused, naming the group',
               msg is not None and msg.startswith('ValueError') and ('rotor %s' % lift) in msg, msg or 'no error',
               'exact', 'Main._rotor_speed (was ZeroDivisionError)')
    msg = error_of(lambda: BEM.Design('bemt_tip', 0.0, 10.0, **blade))
    check_true(G, 'GUI-1: the rotor functions refuse a rotor at rest',
               msg is not None and msg.startswith('ValueError') and 'positive' in msg, msg or 'no error', 'exact',
               'BladeElements._check_speed')

    # GUI-2, GUI-3: the help text, and the segment numbers of the Mission tab
    import GUI_Help
    import GUI_AIHELPHELPME as GUI
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    help_text = GUI_Help.HELP['Dihedral [deg]']
    check_true(G, 'GUI-2: the Dihedral help names the semi-empirical method too',
               'semi-empirical' in help_text and 'vortex lattice' in help_text, help_text.split('\n\n')[-1],
               'exact', 'Wing/SemiEmpirical.py unfolds the dihedral')
    fig = Figure(figsize=(4.0, 3.0))
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(1, 1, 1)
    ax.plot([0.0, 1.0, 4.0, 5.0], [1500.0, 1600.0, 1600.0, 1550.0])      # a mission flown at 1500 m and up
    GUI.segment_numbers(ax, [dict(t0=0.0, t1=60.0), dict(t0=60.0, t1=240.0), dict(t0=240.0, t1=300.0)])
    fig.canvas.draw()
    box = ax.get_window_extent()
    inside = [box.x0 <= b.x0 and b.x1 <= box.x1 and box.y0 <= b.y0 and b.y1 <= box.y1
              for b in (t.get_window_extent() for t in ax.texts)]
    check_true(G, 'GUI-3: Mission tab segment numbers inside the plot (altitudes 1500 to 1600 m)',
               len(inside) == 3 and all(inside), '%d of %d numbers inside' % (sum(inside), len(inside)), 'exact',
               'Placed in axes coordinates (were at 0 m)')

    # GUI-5: the short segments of the default mission share a label, and no labels touch
    durations = (30.0, 15.0, 15.0, 60.0, 464.0, 180.0, 464.0, 60.0, 15.0, 30.0, 30.0)   # [s]
    starts = np.concatenate([[0.0], np.cumsum(durations)[:-1]])
    fig = Figure(figsize=(4.5, 3.0))
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(1, 1, 1)
    ax.plot([0.0, 1.0, 21.0, 22.7], [0.0, 150.0, 150.0, 0.0])
    GUI.segment_numbers(ax, [dict(t0=a, t1=a + d) for a, d in zip(starts, durations)])
    fig.canvas.draw()
    labels = [t.get_text() for t in ax.texts]
    boxes = [t.get_window_extent() for t in ax.texts]
    apart = all(boxes[k].x1 < boxes[k + 1].x0 for k in range(len(boxes) - 1))
    ground = ax.transData.transform((0.0, 0.0))[1]                      # the curve's lowest point [px]
    clear = all(b.y1 < ground for b in boxes)
    check_true(G, 'GUI-5: short mission segments share a label; labels apart and below the curve',
               labels == ['1–3', '4', '5', '6', '7', '8', '9–11'] and apart and clear,
               '%s; %s, %s' % ('  '.join(labels), 'apart' if apart else 'TOUCHING',
                               'below the curve' if clear else 'ON THE CURVE'), 'exact',
               'Default mission: hovers, transitions and vertical segments of 15 to 30 s (were "123", "91011")')

    # OUT-3: the console run writes Greek letters to another program, also without encoding settings (-E)
    code = "import Main; Main.run_all = lambda *a, **k: print('\\u03b1 \\u03b6'); Main.main(['--cli'])"
    run_ = subprocess.run([sys.executable, '-E', '-B', '-c', code], cwd=_HERE, capture_output=True)
    last = (run_.stderr.decode('utf-8', 'replace').strip().splitlines() or ['no error'])[-1]
    check_true(G, 'OUT-3: the console run can write Greek letters to a file',
               run_.returncode == 0 and run_.stdout.decode('utf-8', 'replace').strip() == '\u03b1 \u03b6', last, 'exact',
               'Main.main in a fresh Python, its output read as UTF-8 (was UnicodeEncodeError)')

    # OUT-4: the same for the list of this file, printed to its end for one made-up check
    code = ("import sys, Validation as V; V.run_all_checks = lambda: [dict(group='\\u039b', name='\\u03b1 \\u03b6', "
            "passed=True, value=None, detail='')]; sys.exit(V.main([]))")
    run_ = subprocess.run([sys.executable, '-E', '-B', '-c', code], cwd=_HERE, capture_output=True)
    text = run_.stdout.decode('utf-8', 'replace')
    last = (run_.stderr.decode('utf-8', 'replace').strip().splitlines() or ['no error'])[-1]
    check_true(G, 'OUT-4: the list of the checks can be written to a file',
               run_.returncode == 0 and all(t in text for t in ('\u039b', '\u03b1 \u03b6', '1 of 1 checks passed')), last, 'exact',
               'Validation.main in a fresh Python, its output read as UTF-8 (was UnicodeEncodeError)')

    # OUT-5: when no battery size closes the design, the reason of the solver is given
    res = Main.run_resize(Main.template('lift_cruise'), Main.FLIGHT, Main.RESIZE,
                          dict(Main.SIZING, V_cruise=22.0, roc=2.5, V_stall=14.0, s_to=120.0, WS=85.0, TW=0.3), Main.PERFORMANCE,
                          mission=dict(Main.MISSION, segments=Main.template_mission('lift_cruise')))
    check_true(G, 'OUT-5: a design that closes with no battery size gets the reason of the solver',
               res['aircraft'] is None and len(res['reasons']) == 1 and res['note'].startswith('No design: no mass closes at W/S = 85.0')
               and res['reasons'][0].endswith('(not even with the battery for the typed mission without its cruise and loiter)'),
               res['note'], 'exact', 'Lift + cruise template, chosen W/S 85 N/m^2, battery for the mission (was "No design: " with no reason)')

    # STAB-6: the yaw of the ailerons, through the whole stability model, against lifting-line theory
    import AircraftStability as STB
    st = Main.run_stability(Main.template('lift_cruise'), Main.FLIGHT)
    d, w = st['static']['derivatives'], max(st['model']['wings'], key=lambda w: w['S'])
    CLw = w['a'] * (st['static']['trim']['alpha'] + w['incidence'] - w['alpha0'])
    check(G, 'STAB-6: yaw over roll of the ailerons at a lift coefficient of 1', d['Cn_da']['total'] / d['Cl_da']['total'] / CLw, -0.134, 0.08,
          'published', 'NACA TN 589 (1937), Table IX: aspect ratio 8, taper 0.5, ailerons from 55 % of the span (was -0.276: the 2 in '
          'Cn_da = 2 K CL Cl_da)', '')

    # STAB-7: Nelson's charts at points between those of the tables, measured on the printed pages (300 dots per inch)
    tau = {0.12: 0.285, 0.18: 0.376, 0.22: 0.426, 0.28: 0.495, 0.33: 0.543, 0.45: 0.643, 0.55: 0.715, 0.65: 0.772}
    yaw = {(4, 0.4): -0.2426, (4, 0.7): -0.2535, (6, 0.4): -0.1694, (6, 0.7): -0.1836, (8, 0.65): -0.1320, (8, 0.7): -0.1351}
    gam = {(1.0, 5.5): -211.2, (0.5, 4.5): -174.5, (0.5, 6.5): -220.2, (0.5, 7.5): -236.4, (0.0, 4.5): -147.6, (0.0, 6.5): -180.0}
    for name, off, was in (
            ('flap effectiveness, Fig. 2.21', [STB.flap_effectiveness(r) / v - 1 for r, v in tau.items()], 4),
            ('yaw factor of the ailerons, Fig. 3.12', [STB.aileron_yaw_factor(A, e) / v - 1 for (A, e), v in yaw.items()], 9),
            ('dihedral effect, Fig. 3.11', [STB.dihedral_effect(A, t) / np.degrees(1.0) ** 2 * 1e6 / v - 1 for (t, A), v in gam.items()], 8)):
        worst = max(np.abs(off))
        check_true(G, 'STAB-7: %s, as printed' % name, worst < 0.01, 'largest difference %.1f %% at %d points' % (100 * worst, len(off)), 'published',
                   'Nelson, measured on the page between the points of the table (was up to %d %% off)' % was)


# ------------------------------------------------------------------------------
# Stability, Stage 1 (Controls/AircraftStability.py, Design/Inertia.py)
# ------------------------------------------------------------------------------
def _panel(name, group, S, a, r, n=(0.0, 0.0, 1.0), alpha0=0.0, CD0=0.0, kd=0.0, eta=1.0, rates=True, eps=(),
           sidewash=0.0, control=None, Cm_ac=0.0, MAC=1.0):
    '''a lifting panel of the stability model, for the hand-built test aircraft'''
    return dict(name=name, group=group, side='', S=S, a=a, alpha0=alpha0, r=np.asarray(r, dtype=float),
                n=np.asarray(n, dtype=float), c=np.array([1.0, 0.0, 0.0]), couple_axis=np.array([0.0, 1.0, 0.0]),
                MAC=MAC, Cm_ac=Cm_ac, CD0=CD0, kd=kd, eta=eta, rates=rates, sidewash=sidewash, eps=list(eps),
                control=control)


def _test_aircraft(S, c, b, rho, wing, panels, bodies=(), props=()):
    '''a stability model from hand-made parts (wing: the main wing panel, with lateral terms)'''
    wing = dict(wing, lateral=dict(S=S, b=b, Cl_beta=0.0, Cl_p=0.0, Cn_r=0.0, sweep_factor=0.0),
                alpha_stall=20.0, incidence=0.0)
    return dict(ref=dict(S=S, c=c, b=b, x_mac=0.0, rho=rho), panels=[wing] + list(panels), wings=[wing],
                bodies=list(bodies), props=list(props), slipstream=[])


def nelson_example_31():
    '''
    Nelson's Example 3.1 (STOL transport) as a stability model: wing CL_a
    5.2 /rad with its aerodynamic centre at 0.25 MAC, CG at 0.40 MAC, tail
    CL_a 3.5 /rad, S_t / S = 233 / 965 at l_t = 46 ft (V_H = 1.1, c = 10.1 ft),
    d eps / d alpha 0.34, eta 1, tau 0.55, fuselage and power Cm_alpha 0.93,
    CL 0.77, CD 0.057 (e 0.75, AR 9.75), propeller at constant power
    (CT_u = -CD). The trim is put at alpha = 0 with the tail unloaded, as
    Nelson's formulas assume (wing zero-lift angle -CL / CL_a, tail at the
    downwash angle; the fuselage Cm0, which the example does not give, set
    to balance the wing).
    Returns (model, cg, W, V) in feet and slugs.
    '''
    c, S, St, lt, AR = 10.1, 965.0, 233.0, 46.0, 9.75
    b, rho, V = np.sqrt(AR * S), 0.00238, 215.0
    W = 0.77 * 0.5 * rho * V ** 2 * S
    a0 = -0.77 / 5.2
    kd = 1.0 / (np.pi * 0.75 * AR)
    x_ac, x_cg = 0.25 * c, 0.40 * c
    wing = _panel('wing', 'wing', S, 5.2, (x_ac, 0.0, 0.0), alpha0=a0, CD0=0.057 - 0.77 ** 2 * kd, kd=kd,
                  rates=False, MAC=c)
    tail = _panel('h-tail', 'htail', St, 3.5, (x_cg + lt, 0.0, 0.0), alpha0=0.34 * a0,
                  eps=[dict(wing='wing', a_w=5.2, deda=0.34, k=0.34 / 5.2)],
                  control=dict(kind='elevator', tau=0.55, Kb=1.0, sign=1.0, d_max=25.0))
    body = dict(name='fuselage', group='body', Cm0=-(0.77 * 0.15 - 0.93 * a0), Cm_alpha=0.93, Cn_beta=0.0,
                Cl_beta=0.0, f=0.0, r=np.array([x_cg, 0.0, 0.0]))
    prop = dict(name='prop #1', group_name='prop', group='power', r=np.array([x_cg, 0.0, 0.0]),
                axis=np.array([-1.0, 0.0, 0.0]), R=1.0, D=2.0, A=np.pi, blades=0, n=20.0, SFF=100.0,
                upwash=1.0, dTdV=None)
    return _test_aircraft(S, c, b, rho, wing, [tail], [body], [prop]), np.array([x_cg, 0.0, 0.0]), W, V


def stability_checks():
    G = 'Stability, Stage 1 (static, fixed wing)'
    import Inertia as INR
    import AircraftStability as STB

    # --- moments of inertia of simple shapes (Design/Inertia.py) --------------
    shell = dict(L=2.0, D=0.4, Ln=1e-6, Lt=1e-6, lmb_t=1.0, nose='conical')
    pts, w = INR.shell_cloud(shell, 200, 36)
    m = w / w.sum() * 3.0
    J = INR._tensor(pts, m, m @ pts / 3.0)
    check(G, 'Inertia: thin cylinder shell about its axis, m r²', J[0, 0], 3.0 * 0.2 ** 2, 1e-3, 'exact',
          'Thin-walled cylinder', 'kg m²')
    check(G, 'Inertia: thin cylinder shell about a diameter', J[1, 1], 3.0 * (0.2 ** 2 / 2 + 2.0 ** 2 / 12), 1e-3,
          'exact', 'm (r²/2 + L²/12)', 'kg m²')
    plate = dict(span=1.5, c_root=0.4, c_tip=0.4, sweep=0.0, dihedral=0.0, twist=0.0, N=2, sections=[])
    pts, w = INR.plate_cloud(plate, 60, 20)
    m = w / w.sum() * 2.0
    J = INR._tensor(pts, m, m @ pts / 2.0)
    check(G, 'Inertia: thin rectangular plate about its chordwise axis', J[0, 0], 2.0 * 1.5 ** 2 / 12, 1e-3,
          'exact', 'm b²/12', 'kg m²')
    check(G, 'Inertia: thin rectangular plate about its spanwise axis', J[1, 1], 2.0 * 0.4 ** 2 / 12, 1e-3,
          'exact', 'm c²/12', 'kg m²')
    ac = Main.template('lift_cruise')
    wt = Main.run_weight(ac)
    I = wt['inertia']
    check(G, 'Inertia: the components add up to the aircraft (Izz)', sum(p['Izz'] for p in I['parts']), I['Izz'],
          1e-12, 'exact', 'Parallel axes about the aircraft CG', 'kg m²')
    ac['inertia']['Iyy'] = 12.5
    check(G, 'Inertia: a typed value replaces the computed one', Main.run_weight(ac)['inertia']['Iyy'], 12.5, 0.0,
          'exact', 'Point masses tab, Moments of inertia', 'kg m²')

    # --- charts and formulas --------------------------------------------------
    check(G, 'Apparent mass k2 - k1 at L/D = 4 (Lamb)', STB.lamb_k2_k1(4.0), 0.778, 1.5e-2, 'published',
          'Nelson Fig. 2.12', '')
    check(G, 'Apparent mass k2 - k1 at L/D = 5.46 (Lamb)', STB.lamb_k2_k1(5.46), 0.857, 1e-2, 'published',
          'Gudmundsson eq. 24-103 (Example 24-3)', '')
    check(G, 'Flap effectiveness τ at 0.35', STB.flap_effectiveness(0.35), 0.55, 5e-2, 'published',
          'Nelson Fig. 2.21, as he reads it by eye in Example 3.1 (measured on the page: see STAB-7)', '')
    check(G, 'Flap effectiveness τ at 0.18', STB.flap_effectiveness(0.18), 0.36, 5e-2, 'published',
          'Nelson Fig. 2.21, as he reads it by eye in Example 2.4 (measured on the page: see STAB-7)', '')
    navion = STB.aileron_power(4.44, 0.36, [0.0, 16.7], [7.2, 3.9], 11.1, 16.0, 184.0,
                               33.4)
    check(G, 'Aileron power Cl_δa, Navion (Example 2.4)', navion, 0.155, 2e-2, 'published',
          'Nelson Example 2.4 (b/2 16.7 ft, aileron 11.1 to 16 ft, τ 0.36 as he reads it)', '/rad')
    lam = 0.5
    check(G, 'Roll damping by strip theory, tapered wing', STB.roll_damping(4.5, [0.0, 5.0], [2.0, 1.0], 15.0, 10.0),
          -(4.5 / 12) * (1 + 3 * lam) / (1 + lam), 1e-4, 'exact', 'Nelson Table 3.4: -(CL_α/12)(1+3λ)/(1+λ)', '/rad')
    check(G, 'Downwash, simple model = 2 CL_α / (π AR)', STB.downwash_gradient('simple', 4.8, 8.0, 0.5, 0.0, 5.0, 2.0, 0.1),
          2 * 4.8 / (np.pi * 8.0), 1e-12, 'exact', 'Momentum theory, elliptic wing', '')
    near = STB.downwash_gradient('datcom', 4.8, 8.0, 0.5, 0.0, 5.0, 1.0, 0.0)
    far = STB.downwash_gradient('datcom', 4.8, 8.0, 0.5, 0.0, 5.0, 4.0, 0.0)
    high = STB.downwash_gradient('datcom', 4.8, 8.0, 0.5, 0.0, 5.0, 1.0, 1.0)
    check_true(G, 'Downwash, DATCOM: less further behind and above the wing', far < near and high < near,
               'l_H 1 m: %.3f, 4 m: %.3f, 1 m and 1 m up: %.3f' % (near, far, high), 'exact', 'DATCOM 4.4.1 (K_H)')

    # Gudmundsson Example 24-3: the SR22 fuselage (feet); stations from the wing leading edge, aft positive
    edges = [-7.57, -5.66, -3.76, -1.90, 0.00, 5.20, 6.69, 8.29, 9.89, 11.21, 12.58, 14.07, 15.30]
    widths = [1.62, 3.48, 3.83, 4.01, 4.08, 3.48, 2.84, 2.06, 1.42, 1.02, 0.75, 0.62]
    angles = [5.9, 0.9, -1.5, -2.0, -2.0, 2.3, 3.8, 5.0, 5.4, 4.9, 3.3, 0.1]
    sr22 = STB.multhopp_moment(edges, widths, 0.0, 5.20, 5.20, 14.37, 0.333, 0.857, angles, 144.9, 3.783)
    check(G, 'Multhopp Cm0 of the SR22 fuselage', sr22['Cm0'], -0.003381, 5e-2, 'published',
          'Gudmundsson Example 24-3 (its printed angles are rounded: row 2 shows 0.9 deg, its product needs '
          '0.857)', '')
    check(G, 'Multhopp Cm_α of the SR22 fuselage (Nelson\'s upwash charts)', sr22['Cm_alpha_deg'], 0.008671, 5e-2,
          'published', 'Gudmundsson Example 24-3 (his own curve fits, aft distances from the leading edge)',
          '/deg')

    # --- Nelson Example 3.1 ---------------------------------------------------
    model, cg, W, V = nelson_example_31()
    res = STB.static_analysis(model, cg, W, V, curves=False)
    d = res['derivatives']
    src = 'Nelson Example 3.1 (STOL transport)'
    for name, ref in (('CX_u', -0.171), ('CZ_u', -1.54), ('CZ_alphadot', -2.62), ('CZ_q', -7.7), ('CZ_de', -0.46),
                      ('Cm_alpha', -0.83), ('Cm_alphadot', -11.92), ('Cm_q', -35.0), ('Cm_de', -2.09)):
        check(G, 'Example 3.1: %s' % name, d[name]['total'], ref, 2e-2, 'published', src, '/rad')
    check(G, 'Example 3.1: CX_alpha of the wing (Nelson: the wing\'s lift only)', d['CX_alpha']['parts']['wing'],
          0.42, 2e-2, 'published', src, '/rad')
    check(G, 'Example 3.1: Cm_u', d['Cm_u']['total'], 0.0, 1e-6, 'published', src + ' (low speed: 0)', '/rad')
    check(G, 'CZ_alpha = -(CL_alpha + CD0)', d['CZ_alpha']['total'], -(d['CL_alpha']['total'] + res['trim']['CD']),
          1e-6, 'exact', 'Nelson Table 3.3 (the tail\'s lift included; Nelson\'s example uses the wing alone)', '/rad')

    # --- neutral point: wing + tail, closed form ---------------------------------
    S, c, St, a_w, a_t, deda = 10.0, 1.0, 2.0, 5.0, 4.0, 0.4
    wing = _panel('wing', 'wing', S, a_w, (0.25, 0.0, 0.0), alpha0=-0.08, rates=False)
    tail = _panel('h-tail', 'htail', St, a_t, (3.25, 0.0, 0.0), alpha0=-deda * 0.08, eta=0.9,
                  eps=[dict(wing='wing', a_w=a_w, deda=deda, k=deda / a_w)],
                  control=dict(kind='elevator', tau=0.5, Kb=1.0, sign=1.0, d_max=25.0))
    m2 = _test_aircraft(S, c, 8.0, 1.225, wing, [tail])
    q = 0.5 * 1.225 * 30.0 ** 2
    r2 = STB.static_analysis(m2, np.array([0.30, 0.0, 0.0]), 0.4 * q * S, 30.0, curves=False)
    at = 0.9 * St / S * a_t * (1 - deda)
    check(G, 'Neutral point, wing + tail (no drag)', r2['h_n'], (a_w * 0.25 + at * 3.25) / (a_w + at), 1e-3, 'exact',
          'h_n = (a_w h_w + η S_t/S a_t (1 - dε/dα) h_t) / (a_w + η S_t/S a_t (1 - dε/dα)); small-angle form '
          '(the tail lift tilts with the downwash)', '')
    # manoeuvre point: where a steady pull-up needs no more elevator than level flight
    def per_g(x):
        cgx = np.array([x, 0.0, 0.0])
        return (STB.trim(m2, cgx, 0.4 * q * S, 30.0, n=1.3)['de'] - STB.trim(m2, cgx, 0.4 * q * S, 30.0)['de']) / 0.3
    x1, x2 = r2['x_mp'] - 0.02, r2['x_mp'] + 0.02
    g1, g2 = per_g(x1), per_g(x2)
    x0 = x1 - g1 * (x2 - x1) / (g2 - g1)
    r3 = STB.static_analysis(m2, np.array([x0, 0.0, 0.0]), 0.4 * q * S, 30.0, curves=False)
    check(G, 'Manoeuvre point = where the elevator per g is zero', r3['h_m'], x0 / c, 2e-3, 'cross',
          'Pull-up trims at n = 1 and 1.3 (pitch rate g (n-1)/V) vs h_n - Cm_q / (2 μ - CL_q)', '')

    # --- a fin: the panel terms against Nelson's Table 3.4 ---------------------
    Sv, a_v, eta_v, sw, lv, zv, b = 1.5, 3.0, 0.9, 0.2, 4.0, 0.6, 8.0
    fin = _panel('fin', 'vtail', Sv, a_v, (0.30 + lv, 0.0, zv), n=(0.0, -1.0, 0.0), eta=eta_v, sidewash=sw,
                 control=dict(kind='rudder', tau=0.5, Kb=1.0, sign=-1.0, d_max=25.0))
    m4 = _test_aircraft(S, c, b, 1.225, wing, [tail, fin])
    r4 = STB.static_analysis(m4, np.array([0.30, 0.0, 0.0]), 0.4 * q * S, 30.0, curves=False)
    d4, a4 = r4['derivatives'], r4['trim']['alpha']
    Vv = Sv * lv / (S * b)
    src = 'Nelson Table 3.4 (vertical tail)'
    check(G, 'Fin: CY_β = -η S_v/S a_v (1 + dσ/dβ)', d4['CY_beta']['parts']['fin'], -eta_v * Sv / S * a_v * (1 + sw),
          5e-3, 'exact', src, '/rad')
    check(G, 'Fin: Cn_β = η V_v a_v (1 + dσ/dβ)', d4['Cn_beta']['parts']['fin'], eta_v * Vv * a_v * (1 + sw), 5e-3,
          'exact', src, '/rad')
    check(G, 'Fin: Cn_r = -2 η V_v (l_v/b) a_v', d4['Cn_r']['parts']['fin'], -2 * eta_v * Vv * lv / b * a_v, 5e-3,
          'exact', src, '/rad')
    check(G, 'Fin: Cl_β = CY_β z / b', d4['Cl_beta']['parts']['fin'],
          d4['CY_beta']['parts']['fin'] * (zv * np.cos(a4) - lv * np.sin(a4)) / b, 1e-3, 'exact',
          'Fin side force above the CG; its height in stability axes z_v cos α - l_v sin α', '/rad')
    check(G, 'Fin: Cn_δr = -η V_v a_v τ', d4['Cn_dr']['total'], -eta_v * Vv * a_v * 0.5, 5e-3, 'exact', src, '/rad')

    # --- the aircraft build-up keeps its old numbers with the old model ---------
    ac = Main.template('lift_cruise')
    ac['solvers']['downwash'] = 'simple'
    for s in ac['surfaces'].values():
        s['eta'] = 1.0
    pol = Main.aircraft_polar(ac, 20.0, 500.0, alpha=np.array([0.0, 4.0, 8.0]))
    old_CL, old_CD = [0.16879476, 0.53842825, 0.90806174], [0.01800168, 0.0276638, 0.04759596]
    check_true(G, 'Aircraft build-up, simple downwash and η = 1: same as before the stability module',
               np.allclose(pol['CL'], old_CL, rtol=1e-7) and np.allclose(pol['CD'], old_CD, rtol=1e-6),
               'CL %s, CD %s' % (np.round(pol['CL'], 6), np.round(pol['CD'], 6)), 'exact',
               'Main/Legacy/before_stability_stage1, lift + cruise template at 20 m/s, 500 m')


# ------------------------------------------------------------------------------
# Stability, Stage 2 (Controls/DynamicAnalysis): modes, approximations, levels
# ------------------------------------------------------------------------------
def nelson_examples_43_53():
    '''
    Nelson's general aviation airplane (Navion) at 176 ft/s, feet and slugs:
    Example 4.3 builds the longitudinal derivatives from the coefficients
    (CD0 0.05, CL0 0.41, CD_alpha 0.33, CL_alpha 4.44, Cm_alpha -0.683,
    Cm_alphadot -4.36, Cm_q -9.96; the speed derivatives 0, Z_q and Z_wdot
    neglected); Example 5.3 starts from the lateral dimensional derivatives
    of Table 5.2. The lateral control derivatives (not in the example) are
    made up, for the response checks only.
    Returns (state_models-like dict, dimensional derivatives).
    '''
    import AircraftStability as STB
    u0, rho, S, c, b, g = 176.0, 0.002378, 184.0, 5.7, 33.4, 32.2
    m = 2750.0 / g
    Q = 0.5 * rho * u0 ** 2
    I = dict(Ix=1048.0, Iy=3000.0, Iz=3530.0, Ixz=0.0)
    der = dict(CX_u=-2 * 0.05, CX_alpha=-(0.33 - 0.41), CZ_u=-2 * 0.41, CZ_alpha=-(4.44 + 0.05),
               Cm_alpha=-0.683, Cm_alphadot=-4.36, Cm_q=-9.96)
    d = STB.dimensional(der, Q, S, c, b, m, u0, I)
    d.update(Y_beta=-45.72, Y_p=0.0, Y_r=0.0, L_beta=-16.02, L_p=-8.4, L_r=2.19, N_beta=4.49, N_p=-0.35,
             N_r=-0.76, Y_da=0.0, Y_dr=0.0, L_da=2.0, L_dr=0.3, N_da=-0.1, N_dr=-1.5)
    A_lon, B_lon = STB.longitudinal_matrices(d, u0, g)
    A_lat, B_lat = STB.lateral_matrices(d, u0, g, I)
    return dict(u0=u0, g=g, I=I, long=dict(A=A_lon, B=B_lon), lat=dict(A=A_lat, B=B_lat)), d


def dynamics_checks():
    G = 'Stability, Stage 2 (modes, fixed wing)'
    import AircraftStability as STB

    def mode(modes, name):
        return next(m for m in modes if m['name'] == name)

    sm, d = nelson_examples_43_53()
    u0, g = sm['u0'], sm['g']
    lon, lat, dec_lon, dec_lat = STB.named_modes(sm)

    # --- Nelson Example 4.3: longitudinal modes ---------------------------------
    src = 'Nelson Example 4.3 (general aviation airplane, 176 ft/s)'
    for key, ref, tol in (('X_u', -0.045, 2e-2), ('Z_u', -0.369, 2e-2), ('X_w', 0.036, 2e-2), ('Z_w', -2.02, 2e-2),
                          ('M_w', -0.05, 2e-2), ('M_wdot', -0.0051, 2e-2), ('M_q', -2.05, 2e-2)):
        check(G, 'Example 4.3: %s from the coefficients' % key, d[key], ref, tol, 'published',
              src + ' (Table 4.2; Nelson rounds c/2u0 in M_q)', '1/s' if key in ('X_u', 'Z_u', 'X_w', 'Z_w')
              else '')
    for k, ref in enumerate((5.05, 13.2, 0.67, 0.59), 1):
        check(G, 'Example 4.3: characteristic equation, coefficient of λ^%d' % (4 - k), np.poly(sm['long']['A'])[k].real,
              ref, 1.5e-2, 'published', src + ' (printed to 2 or 3 figures)', '')
    sp, ph = mode(lon, 'short period'), mode(lon, 'phugoid')
    for m, ref in ((sp, complex(-2.5, 2.59)), (ph, complex(-0.0171, 0.213))):
        check(G, 'Example 4.3: %s root, real part' % m['name'], m['lam'].real, ref.real, 1e-2, 'published', src, '1/s')
        check(G, 'Example 4.3: %s root, frequency' % m['name'], m['lam'].imag, ref.imag, 1e-2, 'published', src,
              'rad/s')
    for m, key, ref, tol in ((sp, 't_half', 0.28, 2e-2), (sp, 'period', 2.42, 2e-2), (sp, 'N_half', 0.11, 5e-2),
                             (ph, 't_half', 40.3, 2e-2), (ph, 'period', 29.5, 2e-2), (ph, 'N_half', 1.37, 2e-2)):
        check(G, 'Example 4.3: %s %s' % (m['name'], {'t_half': 'time to half', 'period': 'period',
                                                     'N_half': 'cycles to half'}[key]),
              m[key], ref, tol, 'published', src + (' (printed to 2 figures)' if tol > 2e-2 else ''),
              '' if key == 'N_half' else 's')
    ap = STB.phugoid(d, u0, g)[0]
    asp = STB.short_period(d, u0)[0]
    for name, root, wn, zeta, eq in (('phugoid', ap, 0.26, 0.087, 'eq. 4.67, 4.68'),
                                     ('short period', asp, 3.6, 0.69, 'eq. 4.78 to 4.81')):
        check(G, 'Example 4.3: %s approximation, ωn' % name, abs(root), wn, 2e-2, 'published',
              'Nelson Example 4.3, %s' % eq, 'rad/s')
        check(G, 'Example 4.3: %s approximation, ζ' % name, -root.real / abs(root), zeta, 2e-2, 'published',
              'Nelson Example 4.3, %s' % eq, '')
    levels = [STB.rate(m, 'I', 'B')['level'] for m in (sp, ph)]
    check_true(G, 'Example 4.3: short period and phugoid rated Level 1 (Class I, Category B)', levels == [1, 1],
               'levels %s; ζ_sp %.3f within 0.30 to 2.0, ζ_ph %.3f > 0.04' % (levels, sp['zeta'], ph['zeta']),
               'exact', 'Nelson Table 4.10')

    # --- Nelson Example 5.3: lateral modes --------------------------------------
    src = 'Nelson Example 5.3 (Table 5.2 derivatives)'
    for k, ref, tol, note in ((1, 9.417, 1e-2, ''), (2, 13.982, 1e-2, ''), (3, 48.102, 1e-2, ''),
                              (4, 0.4205, 2.5e-2, '; g/u0 (L_β N_r - N_β L_r) from the same table is 0.4285')):
        check(G, 'Example 5.3: characteristic equation, coefficient of λ^%d' % (4 - k), np.poly(sm['lat']['A'])[k].real,
              ref, tol, 'published', src + (' (his A uses Y_v = -0.254, Y_β/u0 = -0.260)' if k < 4 else '') + note,
              '')
    dr, rl, spl = mode(lat, 'Dutch roll'), mode(lat, 'roll'), mode(lat, 'spiral')
    for name, value, ref, unit in (('Dutch roll root, real part', dr['lam'].real, -0.487, '1/s'),
                                   ('Dutch roll root, frequency', dr['lam'].imag, 2.335, 'rad/s'),
                                   ('roll root', rl['lam'].real, -8.435, '1/s'),
                                   ('spiral root', spl['lam'].real, -0.00877, '1/s')):
        check(G, 'Example 5.3: %s' % name, value, ref, 2e-2, 'published', src, unit)
    src = 'Nelson Table 5.3 (Example 5.3)'
    for name, value, ref in (('spiral time to half', spl['t_half'], 78.7), ('roll time to half', rl['t_half'], 0.082),
                             ('Dutch roll time to half', dr['t_half'], 1.42), ('Dutch roll period', dr['period'], 2.69)):
        check(G, 'Example 5.3: %s' % name, value, ref, 2e-2, 'published', src, 's')
    a_sp, a_rl, a_dr = STB.spiral(sm['lat']['A'])[0], STB.roll(sm['lat']['A'])[0], STB.dutch_roll(d, u0)[0]
    for name, value, ref in (('spiral approximation, time to half', np.log(2) / -a_sp.real, 4.79),
                             ('roll approximation, time to half', np.log(2) / -a_rl.real, 0.082),
                             ('Dutch roll approximation, time to half', np.log(2) / -a_dr.real, 1.35),
                             ('Dutch roll approximation, period', 2 * np.pi / a_dr.imag, 2.98)):
        check(G, 'Example 5.3: %s' % name, value, ref, 2e-2, 'published', src + ' (eq. 5.41, 5.44, 5.46 to 5.48)', 's')
    levels = [STB.rate(m, 'I', 'B')['level'] for m in (spl, rl, dr)]
    check_true(G, 'Example 5.3: spiral, roll and Dutch roll rated Level 1 (Class I, Category B)', levels == [1, 1, 1],
               'levels %s; roll τ %.3f s, Dutch roll ζ %.3f, ωn %.2f rad/s' % (levels, rl['tau'], dr['zeta'],
                                                                             dr['omega_n']),
               'published', 'Nelson Example 5.3 and Tables 5.4 to 5.6')

    # --- the modal decomposition, the responses, the inertias -------------------
    A, B = sm['lat']['A'], sm['lat']['B']
    t = 3.0
    E = STB.expm(A * t)
    modal = np.real(sum(np.exp(l * t) * R for l, R in zip(dec_lat['lam'], dec_lat['R'])))
    check_true(G, 'Modal residues add up to the identity (Example 5.3)',
               np.abs(sum(dec_lat['R']) - np.eye(4)).max() < 1e-10,
               'max |Σ R_k - I| = %.1e' % np.abs(sum(dec_lat['R']) - np.eye(4)).max(), 'exact',
               'e^(A t) = Σ e^(λ_k t) V_k W_k at t = 0 (AE695 modal_decomposition.m)')
    check_true(G, 'Matrix exponential = sum of the modes (Example 5.3, t = 3 s)',
               np.abs(E - modal).max() < 1e-10 * np.abs(E).max(),
               'max difference %.1e of %.3g' % (np.abs(E - modal).max(), np.abs(E).max()), 'exact',
               'Scaling and squaring vs the eigenvectors')
    x0 = np.array([np.radians(2.0), 0.0, 0.0, 0.0])
    free = STB.response(A, B, 'initial', 0, x0[0], t, n=300)['x'][-1]
    check_true(G, 'Response to an initial sideslip = e^(A t) x0 (zero-order hold)',
               np.abs(free - E @ x0).max() < 1e-9 * np.abs(E @ x0).max(),
               'max difference %.1e' % np.abs(free - E @ x0).max(), 'exact', 'Free response, modal form')
    step = STB.response(A, B, 'step', 1, np.radians(1.0), t, n=300)['x'][-1]
    exact = np.linalg.solve(A, (E - np.eye(4)) @ B[:, 1] * np.radians(1.0))
    check_true(G, 'Response to a rudder step = A⁻¹ (e^(A t) - I) B u (zero-order hold)',
               np.abs(step - exact).max() < 1e-9 * np.abs(exact).max(),
               'max difference %.1e of %.3g' % (np.abs(step - exact).max(), np.abs(exact).max()), 'exact',
               'Forced response, closed form')
    Ixz = dict(Ix=1048.0, Iz=3530.0, Ixz=250.0)
    A_c, _ = STB.lateral_matrices(d, u0, g, Ixz)
    M = np.array([[1.0, -Ixz['Ixz'] / Ixz['Ix']], [-Ixz['Ixz'] / Ixz['Iz'], 1.0]])
    rows = np.linalg.solve(M, np.array([[d['L_beta'], d['L_p'], d['L_r']], [d['N_beta'], d['N_p'], d['N_r']]]))
    check_true(G, 'Roll and yaw rows with Ixz: starred derivatives = solving the coupled equations',
               np.allclose(A_c[1:3, :3], rows, rtol=1e-12, atol=1e-12),
               'Ixz 250 slug ft²: max difference %.1e' % np.abs(A_c[1:3, :3] - rows).max(), 'exact',
               'Nelson eq. 5.27 to 5.35 vs p\' - Ixz/Ix r\' = L x, r\' - Ixz/Iz p\' = N x')
    rng = np.random.default_rng(3)
    P = rng.normal(size=(400, 3)) * [3.0, 2.0, 0.7] + [0.3, 0.0, 0.2]
    w = rng.uniform(0.5, 2.0, 400)
    P = P - (w @ P) / w.sum()

    def inertia(P):
        x, y, z = P.T
        return dict(Ix=w @ (y ** 2 + z ** 2), Iy=w @ (x ** 2 + z ** 2), Iz=w @ (x ** 2 + y ** 2), Ixz=w @ (x * z))
    a = np.radians(12.0)
    body = inertia(P)
    direct = inertia(np.column_stack([P[:, 0] * np.cos(a) + P[:, 2] * np.sin(a), P[:, 1],
                                      -P[:, 0] * np.sin(a) + P[:, 2] * np.cos(a)]))
    formula = STB.stability_inertia(body['Ix'], body['Iy'], body['Iz'], body['Ixz'], a)
    for key in ('Ix', 'Iz', 'Ixz'):
        check(G, 'Stability-axis inertia %s at α = 12° (point cloud turned)' % key, formula[key], direct[key], 1e-10,
              'exact', 'Rotation of the inertia tensor about y', '')

    # --- flying-qualities tables ------------------------------------------------
    def rated(name, lam, cls, cat):
        md = dict(STB.mode_numbers(complex(lam)), name=name)
        return STB.rate(md, cls, cat)['level']

    def oscillation(zeta, wn):
        return complex(-zeta * wn, wn * np.sqrt(1.0 - zeta ** 2))

    W = STB.WORSE
    cases = {
        'phugoid (Table 4.10)': [(oscillation(0.05, 0.3), 'I', 'B', 1), (oscillation(0.02, 0.3), 'I', 'B', 2),
                                 (complex(np.log(2) / 60.0, 0.3), 'I', 'B', 3),
                                 (complex(np.log(2) / 40.0, 0.3), 'I', 'B', W)],
        'short period (Table 4.10)': [(oscillation(0.5, 4.0), 'I', 'B', 1), (oscillation(0.25, 4.0), 'I', 'B', 2),
                                      (oscillation(0.32, 4.0), 'I', 'A', 2), (oscillation(0.32, 4.0), 'I', 'B', 1),
                                      (oscillation(0.10, 4.0), 'I', 'C', W)],
        'roll (Table 5.5)': [(-1 / 1.2, 'I', 'A', 2), (-1 / 1.2, 'II-L', 'A', 1), (-1 / 1.2, 'I', 'B', 1),
                             (-1 / 3.5, 'I', 'B', 3), (-1 / 12.0, 'IV', 'C', W)],
        'spiral (Table 5.4)': [(np.log(2) / 15.0, 'I', 'A', 1), (np.log(2) / 15.0, 'I', 'B', 2),
                               (np.log(2) / 15.0, 'III', 'A', 2), (np.log(2) / 8.0, 'I', 'B', 3),
                               (np.log(2) / 3.0, 'I', 'B', W), (-0.01, 'I', 'B', 1)],
        'Dutch roll (Table 5.6)': [(oscillation(0.1, 1.0), 'I', 'B', 2), (oscillation(0.2, 1.0), 'I', 'B', 1),
                                   (oscillation(0.2, 2.0), 'IV', 'A', 1), (oscillation(0.2, 0.8), 'IV', 'A', 2),
                                   (oscillation(0.2, 0.8), 'III', 'A', 2), (oscillation(0.2, 2.0), 'II-L', 'C', 1),
                                   (oscillation(0.01, 2.0), 'I', 'B', W)],
    }
    for title, rows_ in cases.items():
        name = title.split(' (')[0]
        got = [rated(name, lam, cls, cat) for lam, cls, cat, _ in rows_]
        want = [lvl for _, _, _, lvl in rows_]
        check_true(G, 'Flying-qualities levels, %s' % title, got == want,
                   'levels %s, expected %s' % (got, want), 'published', 'MIL-F-8785C as Nelson tabulates it')

    # --- the phugoid: Lanchester and the full model ----------------------------
    model, cg, Wt, V = nelson_example_31()
    for pr in model['props']:
        pr['dTdV'] = 0.0                          # constant thrust
    res = STB.static_analysis(model, cg, Wt, V, curves=False)
    der = {k: v['total'] for k, v in res['derivatives'].items()}
    ref, g_ft = model['ref'], 32.174
    m = Wt / g_ft
    mu = 2.0 * m / (ref['rho'] * ref['S'] * ref['c'])
    d31 = STB.dimensional(der, 0.5 * ref['rho'] * V ** 2, ref['S'], ref['c'], ref['b'], m, V,
                          dict(Ix=m * 15.0 ** 2, Iy=m * 12.0 ** 2, Iz=m * 20.0 ** 2, Ixz=0.0))
    A31, _ = STB.longitudinal_matrices(d31, V, g_ft)
    lon31, _ = STB.modes(A31, lambda v, lam: {'Δu/u0': v[0] / V, 'Δα': v[1] / V, 'Δθ': v[3]})
    STB.name_longitudinal(lon31, 'Δα', 'Δu/u0')
    ph31 = mode(lon31, 'phugoid')
    lan = STB.lanchester(V, g_ft, res['trim']['CL'] / res['trim']['CD'])[0]
    check(G, 'Lanchester phugoid = Nelson\'s approximation at constant thrust', abs(STB.phugoid(d31, V, g_ft)[0]),
          abs(lan), 1e-9, 'exact', 'Nelson eq. 4.67 to 4.70 (CX_u = -2 CD, CZ_u = -2 CL)', 'rad/s')
    stiff = 1.0 + der['CZ_q'] / (2 * mu) - der['CZ_alpha'] * der['Cm_q'] / (2 * mu * der['Cm_alpha'])
    w_q = abs(lan) / np.sqrt(stiff)
    check(G, 'Phugoid ωn, full model vs Lanchester with quasi-steady pitch', ph31['omega_n'], w_q, 2e-2, 'cross',
          'Example 3.1 transport at constant thrust, k_y 12 ft: ωn² = ωL² / (1 + CZ_q/2μ - CZ_α Cm_q / (2μ Cm_α)); '
          'Lanchester alone is %.0f %% high, its pitch damping being larger than its stiffness'
          % (100 * (abs(lan) / ph31['omega_n'] - 1)), 'rad/s')
    check(G, 'Phugoid ζ, full model vs Lanchester with quasi-steady pitch', ph31['zeta'], -d31['X_u'] / (2 * w_q), 0.2,
          'cross', 'ζ = -X_u / (2 ωn) with the ωn above (the pitch inertia, left out, moves it by about 15 %)', '')

    # --- the aircraft of the template: the whole chain --------------------------
    out = Main.run_stability(Main.template('lift_cruise'), Main.FLIGHT)
    dyn = out['dynamics']
    worst = 0.0
    for part in ('long', 'lat'):
        A, dec = dyn[part]['A'], dyn[part]['decomposition']
        E = STB.expm(A * 1.5)
        x0 = np.eye(4)[0]
        r = STB.response(A, dyn[part]['B'], 'initial', 0, 1.0, 1.5, n=150)['x'][-1]
        worst = max(worst, np.abs(sum(dec['R']) - np.eye(4)).max(), np.abs(r - E @ x0).max() / np.abs(E @ x0).max())
    names = [m['name'] for m in dyn['long']['modes'] + dyn['lat']['modes']]
    check_true(G, 'Lift + cruise template: modes found, named, decomposed and simulated',
               worst < 1e-10 and {'phugoid', 'Dutch roll', 'roll', 'spiral'} <= set(names),
               'modes %s; largest residue / response error %.1e' % (', '.join(names), worst), 'exact',
               'Main.run_stability (the template is statically unstable: its short period splits)')


# ------------------------------------------------------------------------------
# Stability, Stage 3 (Controls/HoverAnalysis): rotorcraft in hover
# ------------------------------------------------------------------------------
# Padfield, Helicopter Flight Dynamics (2nd ed.): Tables 4B.1 to 4B.3 (rotor and mass) and Tables 4.4, 4.5
# (derivatives, frequency and approximate root of the uncoupled hover pitching motion)
PADFIELD = {
    'Lynx':  dict(a0=6.0, c=0.391, R=6.4, N=4, W=35.63, m=4313.7, tw=-0.14, d0=0.009, d2=37.983,
                  Xu=-0.02, Mu=0.047, Mq=-1.9, freq=0.474, approx=0.054 + 0.489j, Zw=-0.311),
    'Bo105': dict(a0=6.113, c=0.27, R=4.91, N=4, W=44.4, m=2200.0, tw=-0.14, d0=0.0074, d2=38.66,
                  Xu=-0.021, Mu=0.105, Mq=-3.75, freq=0.515, approx=0.026 + 0.524j, Zw=-0.322),
    'Puma':  dict(a0=5.73, c=0.5401, R=7.5, N=4, W=27.0, m=5805.0, tw=-0.14, d0=0.008, d2=9.5,
                  Xu=-0.0176, Mu=0.0113, Mq=-0.451, freq=0.382, approx=0.264 + 0.42j, Zw=-0.32)}

# his Lynx in hover (Appendix 4B.3), states u w q theta v p phi r
LYNX_A = np.array([[-0.0199, 0.0215, 0.6674, -9.7837, -0.0205, -0.1600, 0.0, 0.0],
                   [0.0237, -0.3108, 0.0134, -0.7215, -0.0028, -0.0054, 0.5208, 0.0],
                   [0.0468, 0.0055, -1.8954, 0.0, 0.0588, 0.4562, 0.0, 0.0],
                   [0.0, 0.0, 0.9985, 0.0, 0.0, 0.0, 0.0, 0.0532],
                   [0.0207, 0.0002, -0.1609, 0.0380, -0.0351, -0.6840, 9.7697, 0.0995],
                   [0.3397, 0.0236, -2.6449, 0.0, -0.2715, -10.9759, 0.0, -0.0203],
                   [0.0, 0.0, -0.0039, 0.0, 0.0, 1.0, 0.0, 0.0737],
                   [0.0609, 0.0089, -0.4766, 0.0, -0.0137, -1.9367, 0.0, -0.2743]])
LYNX_ROOTS = {'pitch oscillation': 0.0556 + 0.4743j, 'heave subsidence': -0.3127, 'pitch subsidence': -2.0247,
              'roll oscillation': -0.0414 + 0.4715j, 'yaw subsidence': -0.1843, 'roll subsidence': -11.0182}
LYNX_COUPLED = (0.2394 + 0.5337j, -0.1703 + 0.6027j, -0.2451, -0.3110, -2.2194, -10.8741)


def hover_design(name='quadcopter', **changes):
    '''(rotors, groups, weight, air) of a template for the hover model, its lift group changed as given'''
    ac = Main.template(name)
    ac['rotors']['lift'].update(changes)
    ac = Main.upgrade(ac)
    T, weight = GEO.transforms(ac), Main.run_weight(ac)
    _, _, rho, mu_air, a_sound = AE.ISA(0.0)
    rot = ac['rotors']['lift']
    blade = dict(n=ac['solvers']['resolution']['blade_n'], N=rot['N'], airfoil=Main.rotor_airfoil(ac, 'lift'), c=rot['c'],
                 twist=rot['twist'], tap=rot['tap'], R=rot['R'], rcut=rot['rcut'])
    g = Main.STB.HoverRotor('lift', rot['rpm'] * np.pi / 30.0, rot['theta'], rot['hover_control'], blade, 'bemt_tip',
                            'drees', nu_beta=rot['nu_beta'] or 1.0, rpm_max=rot['rpm_max'])
    rotors = [dict(name='lift #%d' % (i + 1), group='lift', hub=h, axis=a, spin=s) for i, ((h, a), s) in
              enumerate(zip(GEO.rotor_hubs(rot, T['lift']), Main.rotor_spins(ac)['lift']))]
    return rotors, {'lift': g}, weight, (rho, a_sound, mu_air)


def hover_checks():
    G = 'Stability, Stage 3 (hover)'
    STB, g = Main.STB, 9.80665
    P = 'Padfield, Helicopter Flight Dynamics'

    # --- Padfield's three helicopters ----------------------------------------------
    rho = 1.225
    for name, h in PADFIELD.items():
        blade = dict(n=80, N=h['N'], airfoil=AE.Airfoil(a0=h['a0'], alpha_L0=0.0, Cl_max=3.0, Cd0=h['d0'], Cd1=0.0,
                                                        Cd2=h['d2'] / h['a0'] ** 2),
                     c=h['c'], twist=np.degrees(h['tw']), tap=1.0, R=h['R'], rcut=0.0)
        rotor = STB.HoverRotor(name, h['W'], 0.0, 'collective', blade, 'uniform', 'uniform')
        T = h['m'] * g
        theta, W = rotor.setting(T, (rho, 340.3, 1.789e-5))
        s = rotor.slopes(theta, W, (rho, 340.3, 1.789e-5))
        A, Ab, sig = np.pi * h['R'] ** 2, h['N'] * h['c'] * h['R'], h['N'] * h['c'] / (np.pi * h['R'])
        lam = np.sqrt(T / (rho * A * (W * h['R']) ** 2) / 2.0)
        Zw = -2.0 * h['a0'] * Ab * rho * W * h['R'] * lam / ((16.0 * lam + h['a0'] * sig) * h['m'])
        check(G, '%s heave damping vs the momentum formula' % name, s['T_V'] / h['m'], Zw, 0.03, 'published',
              P + ' eq. 2.61 (small angles, constant chord, uniform inflow)', '1/s')
        check(G, '%s heave damping vs the published value' % name, s['T_V'] / h['m'], h['Zw'], 0.06, 'published',
              P + ' Tables 4.5 and 4B.1 to 4B.3 (his full model)', '1/s')
        M = np.zeros((8, 8))
        M[0, 0], M[0, 7], M[4, 0], M[4, 4], M[7, 4], M[6, 3] = h['Xu'], -g, h['Mu'], h['Mq'], 1.0, 1.0
        M[2, 2], M[5, 5], M[1, 1], M[3, 3], M[1, 6] = h['Zw'], -0.1, -0.02, -5.0, g
        osc = next(m for m in STB.hover_modes(M, 10.0) if m['name'] == 'pitch oscillation')
        check(G, '%s hover phugoid: frequency' % name, osc['lam'].imag, h['freq'], 0.01, 'published',
              P + ' Table 4.4 (his has the small derivatives as well)', 'rad/s')
        ap = STB.hover_approximations(M)['pitch oscillation'][0]
        check(G, '%s hover phugoid, approximation' % name, abs(ap - h['approx']) / abs(h['approx']) + 1.0, 1.0, 0.02,
              'published', P + ' eq. 4.130 against Table 4.4, distance in the plane', '')

    order = [0, 4, 1, 5, 2, 7, 6, 3]              # his states -> u v w p q r phi theta
    full = LYNX_A[np.ix_(order, order)]
    alone = full.copy()
    lon = [0, 2, 4, 7]
    lat = [1, 3, 5, 6]
    alone[np.ix_(lon, lat)] = alone[np.ix_(lat, lon)] = 0.0
    found = {m['name']: m['lam'] for m in STB.hover_modes(alone, 10.0)}
    gap = {n: abs(found.get(n, np.nan) - r) / abs(r) for n, r in LYNX_ROOTS.items()}
    check_true(G, 'Lynx, full hover matrix: every mode named, with its root', set(found) == set(LYNX_ROOTS)
               and max(gap.values()) < 2e-3, ', '.join('%s %s' % (n, Main._root_text(l)) for n, l in found.items())
               + '; largest difference %.1e' % max(gap.values()), 'published',
               P + ' Appendix 4B.3, eigenvalues (decoupled)')
    both = [m['lam'] for m in STB.hover_modes(full, 10.0)]
    gap = max(min(abs(l - r) / abs(r) for l in both) for r in LYNX_COUPLED)
    check_true(G, 'Lynx, pitch and roll coupled: the published roots', len(both) == 6 and gap < 3e-3,
               'largest difference %.1e' % gap, 'published', P + ' Appendix 4B.3, eigenvalues (coupled)')

    # --- a rotor near hover -----------------------------------------------------------
    foil = AE.Airfoil(a0=5.73, alpha_L0=0.0, Cl_max=3.0, Cd0=0.01, Cd1=0.0, Cd2=0.0)
    s = BEM.Simulation(100.0, (8.0, 0.0, 0.0), n=80, N=2, airfoil=foil, c=0.1, twist=0.0, tap=1.0, R=2.0, rcut=0.0, V=1.0,
                       inflow='uniform')
    check(G, 'Flapping back with speed at hover', -np.radians(s['beta1c']) / s['mu'],
          8.0 / 3.0 * np.radians(8.0) - 2.0 * s['lam'], 0.02, 'published',
          P + ' eq. 4.134: d beta_1c / d mu = 8/3 theta_0 - 2 lambda_0 (the simulator, uniform inflow)', '')
    rotors, groups, weight, air = hover_design(hover_control='rpm')
    tr = STB.hover_trim(rotors, groups, weight['W'], weight['CG'], air)
    c = tr['rotors'][0]['c']
    check(G, 'Speed control: T grows with the square of the speed', c['T_c'] * c['rpm'], 2.0 * c['T'], 1e-4, 'exact',
          'an airfoil without Reynolds number effects at hover: T ~ rpm^2', 'N')
    I = BEM.Simulation(c['W'], (c['theta'], 0.0, 0.0), V=0.0, rho=air[0], a_sound=air[1], mu_air=air[2],
                       **groups['lift'].blade)['I_rotor']
    check(G, 'Inertia of the spinning blades, as in the simulator', c['I_rotor'], I, 1e-6, 'cross',
          'Lock number 8: BEM.Simulation', 'kg m^2')

    # --- trim ---------------------------------------------------------------------------
    rotors, groups, weight, air = hover_design()
    cg = weight['CG'] + np.array([0.12, 0.0, 0.03])
    tr = STB.hover_trim(rotors, groups, weight['W'], cg, air)
    ref, _ = MF.HoverBalance([r['hub'] for r in rotors], cg, weight['W'] * g)
    check_true(G, 'Quadcopter trim with the CG 0.12 m aft', tr['ok'] and np.max(np.abs(tr['T'] - ref)) < 1e-6 * weight['W'] * g,
               'thrusts %s N; hover balance %s N' % (np.round(tr['T'], 3), np.round(ref, 3)), 'cross',
               'MulticopterFrame.HoverBalance (the torques cancel in pairs here)')
    level = STB.hover_trim(rotors, groups, weight['W'], weight['CG'], air)
    ro = Main.run_rotor(Main.template('quadcopter'), dict(Main.FLIGHT, h=0.0), dict(Main.ROTOR, simulate=None), weight=weight)
    check(G, 'Hover collective, hover trim vs Main.run_rotor', level['rotors'][0]['c']['theta'],
          ro['rotors']['lift']['op']['theta'], 1e-6, 'cross', 'the same design-mode model and thrust', 'deg')
    loaded = [dict(r, download=[(0.1, r['hub'])]) for r in rotors]
    check(G, 'Download of 10 % of every thrust', np.sum(STB.hover_trim(loaded, groups, weight['W'], weight['CG'], air)['T']),
          weight['W'] * g / 0.9, 1e-7, 'exact', 'thrust = weight / (1 - 0.1)', 'N')
    out = STB.hover_trim(rotors, groups, weight['W'], weight['CG'] + np.array([2.0, 0.0, 0.0]), air)
    two = STB.hover_trim(rotors[:2], groups, 0.5 * weight['W'], weight['CG'], air)
    flat = STB.hover_trim([dict(r, download=[(1.1, r['hub'])]) for r in rotors], groups, weight['W'], weight['CG'], air)
    check_true(G, 'Trims that are not possible say why', not (out['ok'] or two['ok'] or flat['ok']) and out['reason']
               and two['reason'] and 'download' in flat['reason'], '"%s"; "%s"; "%s"' % (out['reason'], two['reason'], flat['reason']),
               'exact', 'CG far outside the rotors; two rotors; a download above the thrust')

    ac = Main.template('lift_cruise')             # a wide flat plate under every rotor: the whole wake lands on it
    ac['surfaces'] = {'plate': dict(Main.new_component('surfaces', 'other'), span=3.0, c_root=3.0, c_tip=3.0, x=-0.3, y=0.0,
                                    z=-1.8, airfoil_name='Tail airfoil')}
    wt = Main.run_weight(Main.template('lift_cruise'))
    T, notes = GEO.transforms(Main.upgrade(ac)), []
    _, _, rho_h, mu_h, _ = AE.ISA(0.0)
    ro = Main.run_rotor(ac, dict(Main.FLIGHT, h=0.0), dict(Main.ROTOR, simulate=None), weight=wt)
    k = Main._hover_download(Main.upgrade(ac), T, ro, rho_h, mu_h, 2.0, notes)[('lift', 0)][0][0]
    wk = Main.run_wake(ac, dict(Main.FLIGHT, h=0.0), dict(Main.WAKE, V=0.0, interactions=False), rotor=ro)['rotors']['lift']['wake']
    inside = Main.RW.WakePath(wk, np.arange(0.0, 400.0, 0.02))
    j = int(np.argmin(np.abs(inside[1] * wk['R'] + 2.0)))       # the plate is 2 m below the hubs
    w = float(Main.RW.TubeVelocity(wk, np.array([np.arange(0.0, 400.0, 0.02)[j]]))[0])
    check(G, 'Download on a plate that catches a whole wake', k,
          0.5 * rho_h * w ** 2 * 2.0 * np.pi * (inside[0][j] * wk['R']) ** 2 / ro['rotors']['lift']['op']['T'], 0.02, 'exact',
          'rho / 2 w^2 Cd pi r^2 / T at the depth of the plate', '')

    # --- directions of rotation -----------------------------------------------------------
    ring = lambda n, z=0.0: [(-np.cos(t), np.sin(t), z) for t in np.pi / n + 2.0 * np.pi * np.arange(n) / n]
    X8 = ring(4, 0.1) + ring(4, -0.1)
    got = [STB.spin_directions(p)[0].tolist() for p in (ring(4), ring(6), X8)]
    typed = STB.spin_directions(ring(4), [None, 1, None, None])[0].tolist()
    lc = Main.template('lift_cruise')
    lc['rotors']['lift']['spin'] = [-1, None]
    check_true(G, 'Directions of rotation: automatic, typed, mirrored',
               got == [[1, -1, 1, -1], [1, -1, 1, -1, 1, -1], [1, -1, 1, -1, -1, 1, -1, 1]] and typed == [1, 1, 1, -1]
               and Main.rotor_spins(Main.template('lift_cruise'))['lift'] == [1, -1, -1, 1]
               and Main.rotor_spins(lc)['lift'] == [-1, 1, -1, 1],
               'quad %s, hexa %s, X8 %s, one typed %s' % (*got, typed), 'exact',
               'neighbours alternate from the nose clockwise, coaxial pairs and mirror images turn opposite ways')

    # --- the linear model against closed forms ------------------------------------------------
    rotors, groups, weight, air = hover_design(nu_beta=1.15)         # stiff blades: hub moments as well
    tr = STB.hover_trim(rotors, groups, weight['W'], weight['CG'], air)
    lin = STB.linearise(tr, weight['inertia'])
    A, m, c = lin['A'], weight['W'], tr['rotors'][0]['c']
    x = rotors[1]['hub'][0] - weight['CG'][0]                        # arm along x (and y): the rotors sit on an X
    z = rotors[0]['hub'][2] - weight['CG'][2]                        # rotors above the CG
    Ix, Iy, Iz = (weight['inertia'][k] for k in ('Ixx', 'Iyy', 'Izz'))
    closed = dict(Xu=-4 * c['H_U'] / m, Zw=4 * c['T_V'] / m, Mu=4 * (c['H_U'] * z + c['m_U']) / Iy,
                  Mq=4 * (c['T_V'] * x ** 2 - c['H_U'] * z ** 2 - c['m_U'] * z) / Iy,
                  Lp=4 * (c['T_V'] * x ** 2 - c['H_U'] * z ** 2 - c['m_U'] * z) / Ix,
                  Nr=-4 * (c['H_U'] * 2 * x ** 2 + c['Q_W']) / Iz, Xq=4 * c['H_U'] * z / m)
    d = STB.named_derivatives(lin)
    worst = max(closed, key=lambda k: abs(d[k]['total'] / closed[k] - 1.0))
    check_true(G, 'Numerical Jacobian = closed forms of a square quadcopter', abs(d[worst]['total'] / closed[worst] - 1) < 1e-7,
               '%s; largest difference %.1e (%s)' % (', '.join('%s %.4g' % kv for kv in closed.items()),
                                                     abs(d[worst]['total'] / closed[worst] - 1), worst), 'exact',
               'four rotors at (x, x, z) from the CG, by hand')
    check_true(G, 'Breakdown adds up, the trim is an equilibrium', np.abs(sum(lin['parts'].values()) - A).max() < 1e-9
               and lin['residual'] < 1e-8, 'largest gap %.1e; |dx/dt| at the trim %.1e'
               % (np.abs(sum(lin['parts'].values()) - A).max(), lin['residual']), 'exact', 'linearise')

    rotors, groups, weight, air = hover_design('lift_cruise', nu_beta=1.15)
    tr = STB.hover_trim(rotors, groups, weight['W'], weight['CG'], air)
    lin = STB.linearise(tr, weight['inertia'])
    J, J_inv = lin['J'], lin['J_inv']
    x0 = np.concatenate([tr['v0'], np.zeros(3), [tr['phi'], tr['theta']]])
    dx = 1e-3 * np.array([1.0, -1.0, 0.5, 0.2, 0.3, -0.2, 0.1, -0.1])
    y, dt, zero = x0 + dx, 0.01, np.zeros(4)
    f = lambda v: STB.equations(v, zero, tr, J, J_inv)
    for _ in range(300):
        k1 = f(y)
        k2 = f(y + 0.5 * dt * k1)
        k3 = f(y + 0.5 * dt * k2)
        y = y + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + f(y + dt * k3))
    want = STB.expm(lin['A'] * 3.0) @ dx
    check(G, 'Small motion for 3 s, nonlinear equations vs the linear model', np.linalg.norm(y - x0 - want) / np.linalg.norm(want)
          + 1.0, 1.0, 1e-3, 'cross', 'lift + cruise template, RK4 against expm(A t)', '')
    om = np.array([0.0, 0.3, 0.0])
    r = dict(tr['rotors'][0], T=0.0)
    _, M1 = STB.rotor_wrench(r, np.zeros(3), om, effects=('gyro',))
    _, M0 = STB.rotor_wrench(r, np.zeros(3), om, effects=())
    check(G, 'Moment of a spinning rotor turned in pitch', (M1 - M0)[0],
          BEM.GyroscopicMoment(r['c']['I_rotor'], r['spin'] * r['c']['W'], om, r['a'])[0], 1e-9, 'cross',
          'BEM.GyroscopicMoment', 'N m')
    turned = [dict(q, spin=s) for q, s in zip(rotors, (1, 1, -1, -1))]      # front pair one way, rear pair the other:
    roots = []                                                               # reversed, it is its own mirror image
    for way in (1, -1):
        both = [dict(q, spin=way * q['spin']) for q in turned]
        A = STB.linearise(STB.hover_trim(both, groups, weight['W'], weight['CG'], air), weight['inertia'])['A']
        roots.append(np.sort_complex(np.linalg.eigvals(A)))
    check(G, 'A design and its mirror image: the same roots', np.abs(roots[0] - roots[1]).max() + 1.0, 1.0, 1e-7, 'exact',
          'lift + cruise template with both front rotors turning one way and both rear rotors the other', '')

    # --- commands and stabiliser ---------------------------------------------------------------
    set_ = dict(Main.HOVER, controller='suggested')
    an = STB.hover_analysis(rotors, groups, weight['W'], weight['CG'], weight['inertia'], air, set_)
    E, P4 = an['mixer']['E'], an['mixer']['P']
    dT = P4[:, 2] * an['authority']['pitch']['max'] * np.array([r['c']['T_c'] for r in an['trim']['rotors']])
    T = an['trim']['T']
    top = np.array([r['T_max'] for r in an['trim']['rotors']])
    left = min(np.min(np.minimum(top - (T + s * dT), T + s * dT)) for s in (1.0, -1.0))
    check_true(G, 'Commands: one axis at a time, up to a rotor limit', np.abs(E @ P4 - np.eye(4)).max() < 1e-9
               and abs(left) < 1e-6 * T[0], 'E P - 1: %.1e; thrust left at the largest pitch command %.1e N'
               % (np.abs(E @ P4 - np.eye(4)).max(), left), 'exact', 'mixer, authority')
    K = an['stabiliser']['A']
    att = np.linalg.eigvals(np.array([[K[4, 4], K[4, 7]], [1.0, 0.0]]))[0]
    check(G, 'Suggested gains: attitude frequency', abs(att), set_['wn'], 1e-9, 'exact', 'pitch alone: q and theta', 'rad/s')
    check(G, 'Suggested gains: attitude damping', -att.real / abs(att), set_['zeta'], 1e-9, 'exact', 'pitch alone', '')
    check(G, 'Suggested gains: yaw time constant', -1.0 / K[5, 5], set_['tau_yaw'], 1e-9, 'exact', 'yaw rate alone', 's')

    # --- levels ----------------------------------------------------------------------------------
    def rated(sigma, omega, family='pitch'):
        lam = complex(sigma, omega)
        return STB.rate_hover(dict(STB.mode_numbers(lam), lam=lam, pair=omega > 0, family=family, name=family))['level']
    rows = [((-0.8, 2.0), 1), ((-0.5, 2.0), 2), ((0.05, 0.4), 1), ((0.12, 0.45), 2), ((0.05, 0.6), 2), ((0.13, 0.9), 2),
            ((0.15, 0.9), 3), ((0.05, 1.1), 3), ((-0.1, 3.0), 2)]
    got = [rated(*p) for p, _ in rows]
    heave = [rated(s, 0.0, 'heave') for s in (-0.21, -0.19, 0.01)]
    climb = [STB.climb_rating(-0.3, e)['level'] for e in (0.08, 0.03, 0.018, 0.005)]
    check_true(G, 'ADS-33 levels at their boundaries', got == [w for _, w in rows] and heave == [1, 2, STB.WORSE]
               and climb == [1, 2, 3, STB.WORSE], 'oscillations %s, heave %s, climb %s' % (got, heave, climb), 'published',
               P + ' Fig. 2.39 (read off the figure), Tables 6.4 and 6.5')
    check(G, 'Thrust margin for the Level 1 climb rate without damping', 0.81 / (g * 1.5), 0.055, 0.02, 'published',
          P + ' section 6.5: 5.5 % for 0.81 m/s after 1.5 s', '')

    # --- the whole chain --------------------------------------------------------------------------
    quick = dict(Main.HOVER, cg_n=3, z_n=3, h_n=3, climb_n=3)
    out = Main.run_hover(Main.template('quadcopter'), Main.FLIGHT, quick)
    names = [m['name'] for m in out['modes']]
    lam = {m['name']: m['lam'] for m in out['modes']}
    check_true(G, 'Quadcopter template: modes named, pitch and roll alike',
               names == ['heave subsidence', 'pitch subsidence', 'pitch oscillation', 'roll subsidence', 'roll oscillation',
                         'yaw subsidence'] and abs(lam['pitch oscillation'] - lam['roll oscillation']) < 1e-6
               and all(s['ok'].all() for k, s in out['sweeps'].items()),
               ', '.join('%s %s' % (n, Main._root_text(lam[n])) for n in names), 'exact', 'Main.run_hover (a square frame)')
    mid = out['sweeps']['cg']
    k = int(np.argmin(np.abs(mid['x'])))
    direct = STB.hover_analysis([dict(name=r['name'], group=r['group'], hub=r['hub'], axis=r['axis'], spin=r['spin'])
                                 for r in out['trim']['rotors']], hover_design()[1], out['trim']['mass'],
                                np.array([mid['x'][0], *out['trim']['cg'][1:]]), out['inertia'],
                                tuple(AE.ISA(Main.FLIGHT['h'])[i] for i in (2, 4, 3)), Main.HOVER)
    check(G, 'Sweep point (interpolated slopes) vs the direct analysis', mid['Mq'][0], direct['derivatives']['Mq']['total'],
          0.02, 'cross', 'pitch damping at the forward end of the CG sweep', '1/s')
    wing = Main.run_hover(Main.template('fixed_wing'), Main.FLIGHT, quick)
    old = Main.template('lift_cruise')
    for key in Main.HOVER_ROTOR:
        old['rotors']['lift'].pop(key)
    check_true(G, 'Designs without lift rotors, designs from before Stage 3', not wing['ok'] and 'No lift rotors' in wing['note']
               and Main.upgrade(old) == Main.upgrade(Main.template('lift_cruise')), wing['note'], 'exact', 'Main')


# ------------------------------------------------------------------------------
# Stability, Stage 4 (Controls/TransitionAnalysis): forward flight and transition
# ------------------------------------------------------------------------------
# Padfield, Appendix 4B.3: his Lynx at 80 and 120 knots, states u w q theta v p phi r, and its decoupled roots.
# At 80 knots the book gives Zu (row 2, first entry) as -0.0010; -0.0100 is used: with it every published root
# comes out within the rounding of the table, and it fits the values at the other speeds. No other entry does.
LYNX_80 = np.array([[-0.0322, 0.0403, -0.2262, -9.8081, -0.0021, -0.1086, 0.0, 0.0],
                    [-0.0100, -0.8018, 41.0936, -0.2113, -0.0194, -0.4512, 0.3223, 0.0],
                    [0.0271, 0.0288, -2.3350, 0.0, 0.0104, 0.4102, 0.0, 0.0],
                    [0.0, 0.0, 0.9995, 0.0, 0.0, 0.0, 0.0, 0.0329],
                    [0.0032, 0.0143, -0.1287, 0.0069, -0.1535, 0.2134, 9.8028, -40.7844],
                    [-0.0371, 0.2344, -1.9959, 0.0, -0.1659, -10.5388, 0.0, -0.2668],
                    [0.0, 0.0, -0.0007, 0.0, 0.0, 1.0, 0.0, 0.0215],
                    [-0.0227, 0.0025, -0.0877, 0.0, 0.0662, -1.8331, 0.0, -1.0840]])
LYNX_120 = np.array([[-0.0460, 0.0385, 2.7192, -9.8052, -0.0001, -0.0916, 0.0, 0.0],
                     [0.0221, -0.9008, 61.5464, 0.3205, -0.0236, -0.7219, 0.4681, 0.0],
                     [0.0299, 0.0380, -2.5919, 0.0, 0.0058, 0.4225, 0.0, 0.0],
                     [0.0, 0.0, 0.9989, 0.0, 0.0, 0.0, 0.0, 0.0477],
                     [0.0043, 0.0129, -0.1283, -0.0152, -0.2142, -2.7024, 9.7940, -61.2455],
                     [-0.0320, 0.2281, -1.8534, 0.0, -0.1847, -10.2992, 0.0, -0.3827],
                     [0.0, 0.0, 0.0016, 0.0, 0.0, 1.0, 0.0, -0.0327],
                     [-0.0237, 0.0187, 0.0877, 0.0, 0.0811, -1.7721, 0.0, -1.3896]])
LYNX_FORWARD = {80: (LYNX_80, {'phugoid': 0.1037 + 0.3832j, 'spiral': -0.0396, 'pitch subsidence 2': -0.4582,
                               'Dutch roll': -0.5095 + 1.9513j, 'pitch subsidence': -2.9182, 'roll': -10.7176}),
                120: (LYNX_120, {'phugoid': 0.2010 + 0.3787j, 'spiral': -0.0429, 'pitch subsidence 2': -0.4184,
                                 'Dutch roll': -0.6164 + 2.5713j, 'pitch subsidence': -3.5222, 'roll': -10.6271})}


def forward_design(name, flight=None, **changes):
    '''(aircraft, placement, weight, forward_vehicle result) of a template, its lift group changed as given'''
    ac = Main.template(name)
    ac['rotors']['lift'].update(changes)
    ac = Main.upgrade(ac)
    T, weight = GEO.transforms(ac), Main.run_weight(ac)
    return ac, T, weight, Main.forward_vehicle(ac, T, flight or Main.FLIGHT, weight, Main.ROTOR)


def transition_checks():
    G = 'Stability, Stage 4 (forward flight and transition)'
    STB, g, zero = Main.STB, 9.80665, np.zeros(3)
    P = 'Padfield, Helicopter Flight Dynamics'
    from Rotor.SimulationBatch import SimulationBatch, BATCH_KEYS
    from TransitionAnalysis.Allocation import Allocation
    from StaticAnalysis.Loads import stalled_section

    # --- Padfield's helicopters in forward flight -----------------------------------------
    rho, V = 1.225, 80.0 * 0.514444
    for name, full in (('Lynx', -0.8018), ('Puma', -0.8162)):
        h = PADFIELD[name]
        blade = dict(n=60, N=h['N'], airfoil=AE.Airfoil(a0=h['a0'], alpha_L0=0.0, Cl_max=3.0, Cd0=h['d0'], Cd1=0.0,
                                                        Cd2=h['d2'] / h['a0'] ** 2),
                     c=h['c'], twist=np.degrees(h['tw']), tap=1.0, R=h['R'], rcut=0.0)
        WR, A = h['W'] * h['R'], np.pi * h['R'] ** 2
        f, mu, lam = rho * A * WR ** 2, V / WR, 0.0
        th = np.linspace(4.0, 20.0, 9)
        CT = SimulationBatch(th, mu, lam, inflow='uniform', **blade)['CT']
        theta = float(np.interp(h['m'] * g / f, CT, th))
        up, down = SimulationBatch(theta, mu, np.array([0.002, -0.002]), inflow='uniform', **blade)['CT']
        Zw = (up - down) / 0.004 * f / WR / h['m']
        Ab, sig = h['N'] * h['c'] * h['R'], h['N'] * h['c'] / (np.pi * h['R'])
        check(G, '%s at 80 kt: heave damping vs the closed formula' % name, Zw,
              -rho * h['a0'] * V * Ab / (2.0 * h['m']) * 4.0 / (8.0 * mu + h['a0'] * sig), 0.06, 'published',
              P + ' eq. 2.67 (small angles, uniform inflow)', '1/s')
        check(G, '%s at 80 kt: heave damping vs the published value' % name, Zw, full, 0.12, 'published',
              P + ' Appendix 4B.3 (his full model; its fuselage and tail add up to about 10 %)', '1/s')
    order = [0, 4, 1, 5, 2, 7, 6, 3]
    for kt, (A, roots) in LYNX_FORWARD.items():
        A = A[np.ix_(order, order)].copy()
        lon, lat = [0, 2, 4, 7], [1, 3, 5, 6]
        A[np.ix_(lon, lat)] = A[np.ix_(lat, lon)] = 0.0
        found = {m['name']: m['lam'] for m in STB.forward_modes(A, kt * 0.514444, 10.0, 0.0, 0.0)}
        gap = max(min(abs(l - r) / abs(r) for l in found.values()) for r in roots.values())
        # (at 120 kt the slow oscillation has more angle of attack than speed in it, so it is called short period)
        check_true(G, 'Lynx at %d kt: the published roots%s' % (kt, ', every mode named' if kt == 80 else ''),
                   len(found) == 6 and gap < 2e-3 and (kt != 80 or set(found) == set(roots)),
                   ', '.join('%s %s' % (n, Main._root_text(l)) for n, l in found.items()) + '; largest difference %.1e' % gap,
                   'published', P + ' Appendix 4B.3, eigenvalues (decoupled)')

    # --- the rotor: many points at once, and the map -----------------------------------------
    ac, T, weight, fv = forward_design('lift_cruise')
    veh = fv['vehicle']
    m, hr, air = veh.rotors.maps['lift'], veh.rotors.groups['lift'], veh.air
    th, mu, lam = np.array([10.0, 16.0, 22.0, 13.0]), np.array([0.03, 0.08, 0.14, 0.2]), np.array([0.0, 0.02, -0.01, 0.04])
    worst = {}
    for inflow, nu in (('uniform', 1.0), ('drees', 1.1), ('pitt_peters', 1.1)):
        b = SimulationBatch(th, mu, lam, inflow=inflow, nu_beta=nu, **hr.blade)
        for i in range(th.size):
            U, Vz = mu[i] * 139.0, lam[i] * 139.0
            r = BEM.Simulation(139.0 / hr.R, (th[i], 0.0, 0.0), V=np.hypot(U, Vz), alpha_s=-np.degrees(np.arctan2(Vz, U)),
                               inflow=inflow, nu_beta=nu, n_psi=72, **hr.blade)
            for k, scale in zip(BATCH_KEYS, (r['CT'], mu[i] * r['CT'], mu[i] * r['CT'], abs(r['CQ']), mu[i] * r['CT'], mu[i] * r['CT'])):
                worst[k] = max(worst.get(k, 0.0), abs(b[k][i] - r[k]) / scale)
    check_true(G, 'Simulator for many points at once vs BEM.Simulation', max(worst.values()) < 4e-3,
               'largest differences ' + ', '.join('%s %.1e' % kv for kv in worst.items()), 'cross',
               'three inflow models, 24 azimuths against 72 (relative to the thrust, times mu for the side forces and moments)')
    c = hr.coefficients(79.0, air)
    e = 1e-3

    def at(k, theta=c['theta'], W=c['W'], U=1e-6, Vz=0.0):
        return m.loads(theta, W, U, Vz, veh.rho)[k][0]
    got = dict(T=at('T'), Q=at('Q'), T_V=(at('T', Vz=e) - at('T', Vz=-e)) / (2 * e), Q_V=(at('Q', Vz=e) - at('Q', Vz=-e)) / (2 * e),
               T_c=(at('T', c['theta'] + e) - at('T', c['theta'] - e)) / (2 * e), H_U=at('H'), Y_U=at('Y'),
               T_W=(at('T', W=c['W'] + e) - at('T', W=c['W'] - e)) / (2 * e))
    far = max(got, key=lambda k: abs(got[k] / c[k] - 1.0))
    check_true(G, 'Rotor map at zero speed = the hover analysis', abs(got[far] / c[far] - 1.0) < 1e-3,
               '%s; largest difference %.1e (%s)' % (', '.join('%s %.4g' % kv for kv in got.items()), abs(got[far] / c[far] - 1.0), far),
               'cross', 'thrust, torque and slopes of HoverRotor.coefficients')
    q = np.array([[15.3, 17.6, 20.4, 18.7], [0.031, 0.067, 0.113, 0.139], [0.013, -0.006, 0.004, 0.027]])
    direct = m._simulate(*q)
    i0 = np.floor(q[0]).astype(int) - int(m.theta[0])
    J = m._joins(np.concatenate([i0, i0 + 1]))
    J = J[:4] + (J[4:] - J[:4]) * (q[0] - np.floor(q[0]))[:, None]
    check(G, 'Rotor map between its nodes vs the simulator: thrust', np.max(np.abs(
          m.coefficients(*q)[:, 0] / (direct[:, 0] + J[:, 0] + J[:, 1] * q[2]) - 1.0)) + 1.0, 1.0, 3e-3, 'cross',
          'largest difference at four points', '')

    # --- the ends of the transition are the earlier stages --------------------------------------
    rules, _, hov = Main.forward_rules(fv, Main.TRANSITION, 25.0)
    A0 = STB.linearise_forward(veh, hov)['A']
    hover = Main.run_hover(ac, Main.FLIGHT, dict(Main.HOVER, sweeps=False), weight=weight)
    r0, r3 = (np.sort_complex(np.linalg.eigvals(A)) for A in (A0, hover['A']))
    check(G, 'Lift + cruise at 0 m/s: the roots of the hover analysis', np.max(np.abs(r0 - r3)) / np.max(np.abs(r3)) + 1.0, 1.0,
          2e-3, 'cross', 'largest distance / largest root (Main.run_hover, Stage 3)', '')
    st = Main.run_stability(ac, Main.FLIGHT, weight=weight)
    tr2, cruise = st['static']['trim'], STB.trim_at(veh, rules, 20.0)
    check_true(G, 'Lift rotors stopped, 20 m/s: the trim of the wing-borne analysis', cruise['mode'] == 'wing' and max(
        abs(cruise['alpha'] - tr2['alpha']), abs(cruise['surf'][1] - tr2['de']), abs(cruise['T_prop'] / tr2['T'] - 1)) < 1e-6,
        'alpha %.4f deg, elevator %.4f deg, thrust %.4f N' % (np.degrees(cruise['alpha']), np.degrees(cruise['surf'][1]),
                                                              cruise['T_prop']), 'cross', 'Main.run_stability (Stage 1)')
    lin = STB.linearise_forward(veh, cruise)
    A2 = np.concatenate([np.linalg.eigvals(st['dynamics'][k]['A']) for k in ('long', 'lat')])
    r4, r2 = np.sort_complex(np.linalg.eigvals(lin['A'])), np.sort_complex(A2)
    check(G, 'Lift rotors stopped, 20 m/s: the roots of the wing-borne analysis', np.max(np.abs(r4 - r2)) / np.max(np.abs(r2))
          + 1.0, 1.0, 1e-3, 'cross', "Nelson's matrices of Stage 2, the late downwash included", '')

    # --- the trims in between ----------------------------------------------------------------------
    V_stop = rules.V_stop
    wing = STB.trim_at(veh, rules, V_stop, on=False)
    check(G, 'The lift rotors stop where the wing carries the weight', np.degrees(wing['alpha']), Main.TRANSITION['alpha'], 1e-3,
          'exact', 'the angle of attack held, found again by the wing alone at that speed', 'deg')
    start, points = hov, []
    for V in (4.0, 8.0, 12.0):
        start = STB.trim_at(veh, rules, V, start=start)
        points.append((start, STB.linearise_forward(veh, start)))
    worst = max(l['residual'] for _, l in points)
    gap = max(np.abs(sum(l['parts'].values()) - l['A']).max() for _, l in points)
    check_true(G, 'Trims at 4, 8 and 12 m/s are equilibria, the breakdown adds up', all(t['ok'] for t, _ in points)
               and worst < 1e-6 and gap < 1e-9, '|dx/dt| at most %.1e; gap %.1e; weight on the lift rotors %s' % (
                   worst, gap, ', '.join('%.0f %%' % (100 * t['share']) for t, _ in points)), 'exact', 'linearise_forward')
    ok = []
    for rule in STB.CONTROL_RULES:
        al = Allocation(veh.rotors, veh.airframe, rule, 5.0, 15.0, veh.W / 4)
        L, want, power = 0.7 * veh.W, np.array([3.0, -8.0, 0.5]), points[1][0]['power_of']
        thrust, surf = al.split(L, want, 9.0, power)
        made = sum(np.cross(veh.rotors.r[i], veh.rotors.a[i]) * thrust[i] for i in range(4))[:2] + (surf * power)[:2]
        ok.append(max(abs(-(thrust @ veh.rotors.a)[2] - L) / L, np.max(np.abs(made - want[:2])) / 8.0))
        ok.append(0.0 if {'rotors': np.all(surf == 0), 'surfaces': surf[1] != 0, 'blend': surf[1] != 0}[rule] else 1.0)
    check(G, 'Lift and moments asked for = made, under every control rule', max(ok) + 1.0, 1.0, 1e-9, 'exact',
          'thrusts and surfaces of Allocation.split, summed by hand', '')
    tr, lin = points[1]
    x0 = np.concatenate([tr['v'], zero, [tr['phi'], tr['theta']]])
    slope = (tr['alpha'], tr['V'], veh.props.slope(tr['T_prop'], tr['V'], veh.rho))

    def change(x):
        adot = 0.0
        for _ in range(4):                        # (alpha-dot is part of the answer)
            parts, _ = STB.forces(veh, x[:3], x[3:6], tr['c'], tr['surf'], tr['T_prop'], True, adot, None, None, slope)
            F, M = (sum(f[k] for f in parts.values()) for k in (0, 1))
            d = STB.rates_of_change(veh, F, M, x[:3], x[3:6], x[6], x[7])
            adot = (x[0] * d[2] - x[2] * d[0]) / (x[0] ** 2 + x[2] ** 2)
        return d
    dx = 1e-3 * np.array([1.0, -1.0, 0.5, 0.2, 0.3, -0.2, 0.1, -0.1])
    y, dt = x0 + dx, 0.02
    for _ in range(50):
        k1 = change(y)
        k2 = change(y + 0.5 * dt * k1)
        k3 = change(y + 0.5 * dt * k2)
        y = y + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + change(y + dt * k3))
    want = STB.expm(lin['A']) @ dx
    check(G, 'Small motion for 1 s at 8 m/s, nonlinear equations vs the linear model', np.linalg.norm(y - x0 - want)
          / np.linalg.norm(want) + 1.0, 1.0, 3e-3, 'cross', 'lift + cruise template, RK4 against expm(A t)', '')
    gains = STB.forward_gains(lin, 4.0, 0.7, 0.5)
    A, Ji = lin['A'], lin['J_inv'][1, 1]
    K = np.array([[A[2, 2], A[2, 4], 0.0], [A[4, 2], A[4, 4] - Ji * gains['K_q'], -Ji * gains['K_theta']], [0.0, 1.0, 0.0]])
    pair = max(np.linalg.eigvals(K), key=lambda l: l.imag)
    check(G, 'Suggested gains in forward flight: the pitch mode where it was asked for', abs(pair - complex(-2.8, 4.0 * np.sqrt(0.51)))
          + 1.0, 1.0, 1e-9, 'exact', 'w, q and theta together at 8 m/s: 4 rad/s with a damping of 0.7', '')

    # --- parts of the model -------------------------------------------------------------------------
    stall = dict(CL_max=1.3, Cd_plate=2.0)
    low, flat = stalled_section(0.1, 0.9, 5.0, stall, 0.01, 0.05), stalled_section(0.5 * np.pi, 7.0, 5.0, stall, 0.01, 0.05)
    level = stalled_section(np.radians(17.0), 1.15 * 1.3, 5.0, stall, 0.01, 0.05)
    check_true(G, 'Stall of a surface: unchanged below, level at CL_max, a plate at 90 deg', low == (0.9, 0.01 + 0.05 * 0.81)
               and abs(level[0] - 1.3) < 1e-9 and abs(flat[0]) < 1e-9 and abs(flat[1] - 2.01) < 1e-9,
               'CL %.3f at 0.69 CL_max; %.3f at 1.15; CL %.3f, CD %.3f at 90 deg' % (low[0], level[0], *flat), 'exact', 'stalled_section')
    rot = ac['rotors']['prop']
    blade = veh.props.groups[0]['blade']
    W = rot['rpm'] * np.pi / 30.0
    op = BEM.DesignTrim(18.0, 'bemt_tip', W, V=20.0, rho=air[0], a_sound=air[1], mu_air=air[2], **blade)
    own = Main._thrust_slope(ac, *air, [])(18.0, 20.0)['prop']
    check(G, 'Propeller map: shaft power at 20 m/s and 18 N', veh.props.power(18.0, 20.0), op['P'], 3e-3, 'cross', 'BEM.DesignTrim', 'W')
    check(G, 'Propeller map: change of the thrust with the speed', veh.props.slope(18.0, 20.0), own, 0.02, 'cross',
          'the slope of the wing-borne analysis', 'N s/m')

    # --- a multicopter --------------------------------------------------------------------------------
    qac, qT, qw, qf = forward_design('quadcopter')
    q4, r4 = qf['vehicle'], STB.Rules(attitude='level')
    q0 = STB.trim_at(q4, r4, 0.0)
    fast = STB.trim_at(q4, r4, 15.0, start=q0)
    F, _, L = q4.rotors.wrench(fast['c'], fast['v'], zero)
    D = 0.5 * q4.rho * 225.0 * sum(f for _, _, f, _ in q4.airframe.items)
    ca, sa = np.cos(fast['alpha']), np.sin(fast['alpha'])
    along = F.sum(axis=0) @ np.array([ca, 0.0, sa])
    check(G, 'Quadcopter at 15 m/s: rotor force along the path = drag of the airframe', along, D, 1e-6, 'exact',
          'q f of the frame, added up by hand', 'N')
    check(G, 'Quadcopter at 15 m/s: rotor force across the path = weight', F.sum(axis=0) @ np.array([sa, 0.0, -ca]), q4.W, 1e-6,
          'exact', 'm g', 'N')
    ref = Main.mission_aircraft(qac, dict(Main.MISSION, f_extra=0.0), qw)[0]
    check(G, 'Quadcopter at 15 m/s: shaft power vs the momentum model of the mission', fast['P_lift'],
          Main.MP.RotorBornePower(ref, 15.0, Main.FLIGHT['h'])['P_shaft'], 0.35, 'cross',
          'MissionPlanner.RotorBornePower: uniform inflow, a mean blade drag, no in-plane force', 'W')
    wk = Main._forward_wakes(qac, qT, q4, air[2] / air[0])
    v = wk.velocities(q4, fast)['hubs'][:, 2]
    front = np.array([r['hub'][0] < 0 for r in q4.rotors.rotors])
    check_true(G, 'Rotor wakes: the rear rotors fly in downwash, left and right alike', v[~front].min() > 0.3
               and np.abs(v[front]).max() < 0.3 * v[~front].min() + 0.2 and np.ptp(v[~front]) < 1e-6 and np.ptp(v[front]) < 1e-6,
               'downwash through the disks %s m/s' % np.round(v, 3), 'cross', 'Biot-Savart velocity of the tip vortices at 15 m/s')

    # --- the whole chain ---------------------------------------------------------------------------------
    quick = dict(Main.TRANSITION, V_n=8, cg_n=3, h_n=3, gamma_n=3, alpha_n=3, sim_hold=6.0)
    out = Main.run_forward(ac, Main.FLIGHT, quick, dict(Main.HOVER, controller='suggested'), weight=weight)
    fl = out['flight']
    k = max(np.nonzero(fl['phase'] == 'cruise')[0], default=-1)
    check_true(G, 'Lift + cruise: flown out and back in time', fl['ok'] and [w for _, w in fl['stops']] == ['stop', 'start']
               and abs(fl['V'][-1]) < 0.3 and abs(fl['h'][-1]) < 0.3, '%.0f s, %.0f m; %s' % (fl['t'][-1], fl['x'][-1], '; '.join(fl['notes'])),
               'cross', 'Main.run_forward: from hover to 20 m/s, back in hover at the start height')
    check(G, 'Cruise in the flight in time: the elevator of the trim', fl['surf'][k, 1], np.degrees(cruise['surf'][1]), 0.02, 'cross',
          'the end of the cruise phase', 'deg')
    grow = [n for n, a in out['held'].items() if np.nanmax(a.real) > 1e-6]
    names = {m['name'] for p in out['points'] for m in p['modes']}
    check_true(G, 'Lift + cruise: with the suggested stabiliser every mode decays', not grow and {'phugoid', 'pitch oscillation'} <= names
               and all(p['ok'] for p in out['points']), 'growing: %s; %d speeds' % (', '.join(grow) or 'none', len(out['points'])),
               'exact', 'the bare airframe is statically unstable on the wing')
    seg = [Main.segment('transition', V=20.0, time=15.0)]
    ms = [Main.run_mission(ac, dict(Main.MISSION, segments=seg, transition=kind), weight=weight) for kind in ('hover', 'trim')]
    old = {k: v for k, v in Main.MISSION.items() if k != 'transition'}
    was = Main.run_mission(ac, dict(old, segments=seg), weight=weight)
    P_h, P_t = (m['segments'][0]['P_lift'] for m in ms)
    check_true(G, 'Mission: transition power from the trims, off by default', was['E_used'] == ms[0]['E_used'] and 0.2 * P_h < P_t < P_h,
               'lift rotors %.0f W at hover power, %.0f W from the trims' % (P_h, P_t), 'cross', 'Main.run_mission, 0 to 20 m/s in 15 s')
    none = Main.run_forward(Main.template('fixed_wing'), Main.FLIGHT)
    early = Main.run_forward(ac, Main.FLIGHT, dict(quick, V_stop=12.0, sweeps=False), weight=weight)
    check_true(G, 'No lift rotors, and lift rotors that stop too early, say why', not none['ok'] and 'No lift rotors' in none['note']
               and not early['flight']['ok'] and early['flight']['reason'] != '', '"%s"; "%s"' % (none['note'], early['flight']['reason']),
               'exact', 'Main.run_forward')


# ------------------------------------------------------------------------------
# Performance and the T/W against W/S chart (inverse design, Stage 5a)
# ------------------------------------------------------------------------------
FT, LBF, KT = 0.3048, 4.4482216152605, 1.68781    # [m], [N], [ft/s per knot]
GUD = 'Gudmundsson, General Aviation Aircraft Design (2nd ed.)'
PERKINS = 'Perkins & Hage, Airplane Performance Stability and Control'


class PlainPush:
    '''A propulsion for Airplane given as a formula: T(V, rho) [N]; the shaft power is T V / 0.8'''
    any_limit, rated = False, None

    def __init__(self, T):
        self.T = T

    def full(self, V, rho=1.225):
        T = float(self.T(V, rho))
        return dict(T=T, P=T * V / 0.8, limited=False)

    def static(self):
        return self.full(0.0)['T']

    def needed(self, T, V, rho=1.225):
        return T * V / 0.8

    def table(self, V_to, rho):
        V = np.linspace(0.0, V_to + 1.0, 400)
        T = np.array([self.full(v, rho)['T'] for v in V])
        return V, T, T * V / 0.8


def plain_plane(W, S, CD0, k, CL_max, T=None, AR=8.0, f_other=0.0):
    '''An Airplane [N, m^2] with the polar CD0 + k CL^2 and the thrust T(V, rho)'''
    CL = np.linspace(0.0, CL_max, 1501)
    pol = dict(alpha=np.linspace(0.0, 15.0, CL.size), CL=CL, CD=CD0 + k * CL ** 2, S_ref=S, CL_max=CL_max, f_other=f_other)
    return Main.SZ.Airplane(W / Main.G, lambda V, h: pol, PlainPush(T) if T else None, AR=AR)


def performance_checks():
    G, SZ, g = 'Performance (inverse design, Stage 5a)', Main.SZ, Main.G
    s0 = dict(Main.PERFORMANCE, h_runway=0.0, h=0.0)

    # --- Gudmundsson's examples ----------------------------------------------------------
    for name, W, S, CLm, CL, CD, mu, T, V_LOF, run in (('18-5', 21500, 311.6, 1.65, 0.90, 0.045, 0.02, 7000, 206.7, 2246),
                                                      ('18-6', 3400, 144.9, 1.69, 0.50, 0.0417, 0.04, 1014, 118.9, 877)):
        p = plain_plane(W * LBF, S * FT ** 2, CD - 0.03 * CL ** 2, 0.03, CLm, lambda V, rho, T=T: T * LBF)
        out = SZ.take_off(p, dict(s0, mu_roll=mu, CL_ground=CL, method='formula'))
        check(G, 'Example %s: lift-off speed' % name, out['V_LOF'] / FT, V_LOF, 2e-3, 'published', GUD + ', chapter 18', 'ft/s')
        check(G, 'Example %s: ground run by the formula' % name, out['s_run'] / FT, run, 5e-3, 'published', GUD + ', chapter 18', 'ft')
    up = SZ.climb_out(108.0, np.radians(9.285), 50.0, 32.174)
    for key, name, value in (('R', 'transition radius', 2515), ('s_transition', 'transition distance', 406),
                             ('h_transition', 'transition height', 32.9), ('s_climb', 'climb distance', 104)):
        check(G, 'Example 18-8: ' + name, float(up[key]), value, 5e-3, 'published', GUD + ', chapter 18', 'ft')
    down = SZ.air_part(59.0 * KT, 1.3, np.radians(3.0), 50.0, 32.174)
    for key, name, value in (('s_approach', 'approach distance', 914), ('s_flare', 'flare distance', 78.5)):
        check(G, 'Example 23-1: ' + name, float(down[key]), value, 5e-3, 'published', GUD + ', chapter 23', 'ft')
    slug = LBF / FT ** 4                          # (slug/ft^3 in kg/m^3)
    jet = plain_plane(20000 * LBF, 311.6 * FT ** 2, 0.0234, 0.05236, 1.6, lambda V, rho: 2000 * LBF)
    lim = SZ.speed_limits(jet, 30000 * FT)
    check(G, 'Example 20-1: highest level speed', lim['V_max'] / FT, 727.0, 2e-3, 'published', GUD + ', chapter 20 (density of the ISA)', 'ft/s')
    lim_low = SZ.speed_limits(plain_plane(20000 * LBF, 311.6 * FT ** 2, 0.0234, 0.05236, 6.0, lambda V, rho: 2000 * LBF), 30000 * FT)
    check(G, 'Example 20-1: lowest level speed, when the wing does not stall first', lim_low['V_min'] / FT, 296.9, 2e-3, 'published',
          GUD + ', chapter 20 (CL_max set high)', 'ft/s')
    light = plain_plane(1320 * LBF, 120 * FT ** 2, 0.0333, 0.04909, 1.8,
                        lambda V, rho: (0.001073 * (V / FT) ** 2 - 1.2354 * V / FT + 360.4) * LBF)
    c = SZ.climb_curve(light, 8000 * FT, 41)
    check(G, 'Example 19-3: speed of the best rate of climb', c['V_Y'] / FT, 120.4, 1e-2, 'published', GUD + ', chapter 19 (T = A V^2 + B V + C)',
          'ft/s')
    check(G, 'Example 19-3: best rate of climb', c['rate_max'] / FT * 60.0, 659.0, 1.5e-2, 'published',
          GUD + ', chapter 19 (it takes L = W, here L = W cos(gamma))', 'ft/min')

    # --- closed formulas -----------------------------------------------------------------
    W, S, CD0, k, CLm, T = 300.0, 3.0, 0.03, 0.045, 1.5, 70.0
    p = plain_plane(W, S, CD0, k, CLm, lambda V, rho: T)
    rho, WS = p.rho(0.0), W / S
    lv = SZ.level_curve(p, 0.0, 121)
    V_LD = np.sqrt(2.0 * WS / rho * np.sqrt(k / CD0))
    check(G, 'Best lift to drag ratio', lv['LD'], 0.5 / np.sqrt(CD0 * k), 1e-4, 'exact', '1 / (2 sqrt(CD0 k))')
    check(G, 'Speed of the best lift to drag ratio', lv['V_LD'], V_LD, 2e-3, 'exact', 'CL = sqrt(CD0 / k)', 'm/s')
    slow = SZ.level_curve(plain_plane(W, S, CD0, k, 2.5, lambda V, rho: T), 0.0, 121)
    check(G, 'Speed of the least power', slow['V_P'], V_LD / 3.0 ** 0.25, 2e-3, 'exact', 'CL = sqrt(3 CD0 / k)', 'm/s')
    x = T / S
    V_max = np.sqrt((x + np.sqrt(x ** 2 - 4.0 * CD0 * k * WS ** 2)) / (rho * CD0))
    check(G, 'Highest speed at a constant thrust', lv['limits']['V_max'], V_max, 1e-5, 'exact', 'T = D is a quadratic in V^2', 'm/s')
    V = 20.0
    q = 0.5 * rho * V ** 2
    a, b, e = k * WS / q, 1.0, k * WS / q + q * CD0 / WS - T / W      # a s^2 - s - e = 0 with L = W cos(gamma)
    check(G, 'Climb angle with the lift W cos(gamma)', np.sin(SZ.climb_at(p, V, 0.0)['gamma']), (b - np.sqrt(b ** 2 + 4.0 * a * e)) / (2.0 * a), 1e-6,
          'exact', 'a quadratic in sin(gamma)')
    n = np.sqrt(q / (k * WS) * (T / W - q * CD0 / WS))
    lf = SZ.load_factor(p, V, 0.0)
    check(G, 'Load factor of a sustained turn', min(lf['n_thrust'], 9.0), min(n, CLm * q / WS), 1e-4, 'exact', 'n^2 = q / (k W/S) (T/W - q CD0 / (W/S)), up to the stall')
    fast = plain_plane(W, S, CD0, k, 4.0, lambda V, rho: T)
    turn = SZ.turn_curve(fast, 0.0, 201)
    check(G, 'Fastest sustained turn', turn['rate'][turn['fastest']], np.degrees(g / V_LD * np.sqrt(T / W / np.sqrt(k * CD0) - 2.0)), 2e-3, 'exact',
          'constant thrust: at the speed of the best L/D, n^2 = T / (W sqrt(k CD0)) - 1', 'deg/s')
    out = SZ.take_off(p, dict(s0, CL_ground=0.4, mu_roll=0.04, method='steps'))
    CD_g, half = CD0 + k * 0.4 ** 2, 0.5 * rho * S / W
    A, B = g * (T / W - 0.04), g * half * (CD_g - 0.04 * 0.4)
    check(G, 'Take-off run step by step, constant thrust', out['s_run'], np.log(A / (A - B * out['V_LOF'] ** 2)) / (2.0 * B), 1e-6, 'exact',
          'integral of V dV / (A - B V^2)', 'm')
    land = SZ.landing(p, dict(s0, CL_ground=0.4, mu_brake=0.3, idle=0.0, method='steps'))
    A, B = g * 0.3, g * half * (CD_g - 0.3 * 0.4)
    check(G, 'Braking step by step', land['s_brake'], np.log((A + B * land['V_TD'] ** 2) / A) / (2.0 * B), 1e-6, 'exact',
          'integral of V dV / (A + B V^2)', 'm')
    thin = plain_plane(W, S, CD0, k, 2.2, lambda V, rho: T * rho / 1.225)
    prof = SZ.climb_profile(thin, 0.0, 0.5)
    sigma = 2.0 * W * np.sqrt(CD0 * k) / T
    check(G, 'Absolute ceiling: density left', thin.rho(prof['absolute']) / 1.225, sigma, 2e-3, 'exact', 'thrust with the density: T_0 sigma = least drag')

    # --- Perkins and Hage, in their units (lb, ft, mph) -------------------------------------------
    W, S, b, f, e, sg, mph = 3000.0, 180.0, 36.0, 5.0, 0.8, 1.0, 5280.0 / 3600.0 * FT
    p = plain_plane(W * LBF, S * FT ** 2, f / S, S / (np.pi * e * b ** 2), 2.5, lambda V, rho: 800 * LBF)
    lv = SZ.level_curve(p, 0.0, 161)
    V = 120.0
    for name, value, book, tol, eq, unit in (
            ('drag at 120 mph', p.drag(V * mph, 0.0) / LBF, sg * f * V ** 2 / 391.0 + 124.5 / (sg * e) * (W / b) ** 2 / V ** 2, 4e-3, '4-2', 'lb'),
            ('best lift to drag ratio', lv['LD'], 0.886 * b * np.sqrt(e / f), 2e-3, '4-13', ''),
            ('speed of the best L/D', lv['V_LD'] / mph, 14.85 / (f * e) ** 0.25 * np.sqrt(W / (sg * b)), 5e-3, '4-14', 'mph'),
            ('least drag', np.min(lv['D']) / LBF, 1.132 * W / b * np.sqrt(f / e), 4e-3, '4-15', 'lb'),
            ('speed of the least power', lv['V_P'] / mph, 11.28 / (f * e) ** 0.25 * np.sqrt(W / (sg * b)), 5e-3, '4-18', 'mph'),
            ('power to turn at 60 deg bank, 120 mph', p.drag(V * mph, 0.0, 2.0 * W * LBF) * V * mph / 745.7,
             sg * f * V ** 3 / 146600.0 + 0.332 / (sg * e) * (W / b) ** 2 / (V * np.cos(np.radians(60.0)) ** 2), 4e-3, '4-61', 'hp'),
            ('stall speed at 60 deg bank', p.stall_speed(0.0, n=2.0) / p.stall_speed(0.0), 1.0 / np.sqrt(np.cos(np.radians(60.0))), 1e-9, '4-58', ''),
            ('ground run', SZ.average_run(100.0, 32.174 * 500.0 / W), W * 100.0 ** 2 / (64.0 * 500.0), 7e-3, '4-48', 'ft')):
        check(G, 'Perkins and Hage: ' + name, value, book, tol, 'published', '%s, eq. %s' % (PERKINS, eq), unit)

    # --- the propellers at full power ---------------------------------------------------------
    ac = Main.template('fixed_wing')
    weight = Main.run_weight(ac)
    perf = Main.run_performance(ac, Main.FLIGHT, weight=weight)
    lim = Main.template('fixed_wing')
    lim['rotors']['prop']['P_max'] = 900.0
    held = Main.run_performance(lim, Main.FLIGHT, weight=weight)
    up = Main.upgrade(lim)
    push = Main.propulsion_of(up, GEO.transforms(up))
    at = push.full(20.0, 1.225)
    check(G, 'With a largest shaft power: the thrust that takes just that', push.needed(at['T'], 20.0, 1.225), 900.0, 2e-3, 'cross',
          'PropellerMap.full against PropellerMap.power, 20 m/s', 'W')
    check_true(G, 'A largest shaft power lowers the speed, the climb and the take-off, not the stall',
               at['limited'] and held['level']['limits']['V_max'] < perf['level']['limits']['V_max'] and held['level']['limits']['limited']
               and held['climb']['rate_max'] < perf['climb']['rate_max'] and held['take_off']['ground'] > perf['take_off']['ground']
               and held['CL_max'] == perf['CL_max'], 'V_max %.1f and %.1f m/s, climb %.2f and %.2f m/s'
               % (perf['level']['limits']['V_max'], held['level']['limits']['V_max'], perf['climb']['rate_max'], held['climb']['rate_max']),
               'cross', 'fixed wing template, 900 W and no limit')
    seg = [Main.segment('cruise', V=20.0, dist=1000.0)]
    mission = dict(Main.MISSION, segments=seg, h0=300.0)
    m = Main.run_mission(ac, mission, weight=weight)
    lv = Main.run_performance(ac, dict(Main.FLIGHT, h=300.0), weight=weight, mission=mission)['level']
    check(G, 'Shaft power in level flight vs the mission', np.interp(20.0, lv['V'], lv['P_need']), m['segments'][0]['P_prop'], 3e-3, 'cross',
          'MissionPlanner cruise at 20 m/s, 300 m', 'W')
    two = [SZ.take_off(plain_plane(300.0, 3.0, 0.03, 0.045, 1.5, lambda V, rho: 70.0 - 1.2 * V), dict(s0, method=x))['s_run'] for x in ('steps', 'formula')]
    check(G, 'Take-off run: step by step vs the formula', two[0], two[1], 0.03, 'cross', 'thrust falling with the speed', 'm')

    # --- the lift rotors, the notes, designs without a wing or propellers -------------------------------
    vtol = Main.template('lift_cruise')
    w2 = Main.run_weight(vtol)
    free = Main.run_performance(vtol, Main.FLIGHT, weight=w2)
    vtol['rotors']['lift']['P_max'], vtol['rotors']['prop']['P_max'] = 700.0, 900.0
    tied = Main.run_performance(vtol, Main.FLIGHT, weight=w2)
    ms = [Main.run_mission(x, dict(Main.MISSION, segments=Main.template_mission('lift_cruise')), weight=w2) for x in (Main.template('lift_cruise'), vtol)]
    hv = Main.run_hover(vtol, Main.FLIGHT, weight=w2)
    check_true(G, 'Lift rotors: a largest shaft power lowers the hover thrust', tied['hover']['limited'] and tied['hover']['TW'] < free['hover']['TW'],
               'T/W %.2f, with 700 W each %.2f' % (free['hover']['TW'], tied['hover']['TW']), 'cross', 'lift + cruise template')
    check_true(G, 'Mission and hover say where they need more power, and stay as they are', ms[0]['E_used'] == ms[1]['E_used'] and not ms[0]['notes']
               and len(ms[1]['notes']) == 2 and any('shaft power' in x for x in hv['notes']), '; '.join(ms[1]['notes'])[:150], 'cross',
               'Main.run_mission, Main.run_hover')
    for r in vtol['rotors'].values():
        r.pop('P_max')
    check_true(G, 'A design file from before Stage 5a loads: no power limit', all(r['P_max'] is None for r in Main.upgrade(vtol)['rotors'].values()),
               'rotors without P_max', 'exact', 'Main.upgrade')
    none = Main.run_performance(Main.template('quadcopter'), Main.FLIGHT)
    bare = Main.template('fixed_wing')
    bare['rotors']['prop']['include'] = False
    glider = Main.run_performance(bare, Main.FLIGHT)
    check_true(G, 'No main wing, no propellers: said, and what is left is found', not none['ok'] and 'No main wing' in none['note'] and glider['ok']
               and glider['landing']['ok'] and not glider['take_off']['ok'] and glider['level']['LD'] > 1 and glider['climb'] is None,
               '"%s"' % glider['take_off']['reason'], 'exact', 'quadcopter; fixed wing without its propeller')


def sizing_checks():
    G, SZ = 'T/W against W/S (inverse design, Stage 5a)', Main.SZ
    from SizingChart import Curves as CV

    # --- Gudmundsson, example 3-1 (lbf, ft, slug) -------------------------------------------------------
    WS, CD0, k, rho, g = 10.0, 0.0333, 0.04909, 0.002378, 32.174
    V_c, V_t = 66.04 * KT, 108.0 * KT
    q_c, q_t = 0.5 * rho * V_c ** 2, 0.5 * 0.001869 * V_t ** 2
    for name, value, book, tol in (
            ('take-off run of 640 ft', CV.thrust_run(WS, 640.0, rho, 1.756, 0.5, 0.038, 0.04, g), 0.1869, 5e-3),
            ('climb of 880 ft/min', CV.thrust_level(WS, q_c, CD0, k, sin_gamma=880.0 / 60.0 / V_c), 0.2140, 5e-3),
            ('turn at the load factor 1.155', CV.thrust_level(WS, q_t, CD0, k, n=1.155), 0.1245, 5e-3),
            ('cruise at 108 KTAS', CV.thrust_level(WS, q_t, CD0, k), 0.1192, 5e-3),
            ('service ceiling', CV.thrust_level(WS, 14.78, CD0, k, sin_gamma=100.0 / 60.0 / 140.5), 0.09429, 5e-3)):
        check(G, 'Example 3-1: T/W for the ' + name, float(value), book, tol, 'published', GUD + ', chapter 3')
    f = lambda x: float(CV.landing_total(x, rho, 2.029, 0.5, 0.3, 50.0, 1.3, np.radians(3.0), 1.0, 0.07, 0.0, g=g)[1])
    check(G, 'Example 3-1: largest W/S for a landing in 1369 ft', CV.wing_loading_landing(1369.0, f), 11.37, 1e-2, 'published', GUD + ', chapter 3', 'lbf/ft^2')

    # --- closed formulas and inverses ----------------------------------------------------------------------
    x = np.linspace(20.0, 400.0, 20001)
    y = CV.thrust_level(x, 300.0, 0.03, 0.045)
    check(G, 'Lowest T/W of a level-flight curve', y.min(), 2.0 * np.sqrt(0.03 * 0.045), 1e-6, 'exact', '2 sqrt(CD0 k), the inverse of the best L/D')
    check(G, 'W/S of that point', x[np.argmin(y)], 300.0 * np.sqrt(0.03 / 0.045), 1e-3, 'exact', 'q sqrt(CD0 / k)', 'N/m^2')
    check(G, 'Largest W/S for a stall speed of 12 m/s', CV.wing_loading_stall(12.0, 1.225, 1.5), 132.3, 1e-9, 'exact', 'rho V^2 CL_max / 2', 'N/m^2')
    kw = dict(rho=1.225, CL_max=1.5, CL=0.4, mu=0.04, h_obst=15.0, t_rotate=1.0, CD0=0.03, k=0.045, f_W=1e-4, ratio=0.9)
    WS = np.array([60.0, 100.0, 180.0])
    s = CV.take_off_total(WS, 0.25, **kw)[1]
    check(G, 'T/W for a take-off distance gives that distance back', max(abs(float(CV.thrust_total(np.array([a]), b, **kw)[0]) - 0.25) for a, b in zip(WS, s)) + 0.25,
          0.25, 1e-9, 'exact', 'thrust_total against take_off_total, three wing loadings')

    # --- the chart passes through the design it is made from ------------------------------------------------
    for name in ('fixed_wing', 'lift_cruise'):
        ac, label = Main.template(name), name.replace('_', ' ')
        weight = Main.run_weight(ac)
        perf = Main.run_performance(ac, Main.FLIGHT, weight=weight)
        need = Main.requirements_of(perf, aircraft=ac, weight=weight)
        ch = Main.run_sizing(ac, need, weight=weight)
        d = ch['design']
        far = {key: v / d['value'] - 1.0 for key, v in d['needs'].items()}
        check_true(G, '%s: every curve passes through the point of the design' % label, len(far) >= 5 and max(abs(v) for v in far.values()) < 1.5e-3,
                   'T/W %.4f; ' % d['value'] + ', '.join('%s %+.2f%%' % (a, 100 * b) for a, b in far.items()), 'cross',
                   'the requirements are its own performance (rounded to 4 digits)')
        check(G, '%s: the stall and landing lines too' % label, ch['WS_limit'], d['WS'], 1.5e-3, 'cross', 'Main.requirements_of', 'N/m^2')
        check_true(G, '%s: the design meets its own performance' % label, all(r['met_now'] for r in ch['rows']), '%d requirements' % len(ch['rows']),
                   'cross', 'met by this design')

    # --- the suggested and the chosen point ------------------------------------------------------------------
    ask = dict(V_stall=12.0, V_cruise=25.0, s_to=160.0, roc=3.0, n_turn=1.5, ceiling=4000.0)
    ch = Main.run_sizing(ac, dict(ask, TW_hover=1.5), weight=weight)
    sg, ok = ch['suggested'], ch['WS'] <= ch['WS_limit']
    check_true(G, 'The suggested point is the lowest that meets everything', sg['value'] <= np.nanmin(ch['envelope'][ok]) * (1 + 1e-9)
               and sg['WS'] <= ch['WS_limit'] * (1 + 1e-9) and all(v <= sg['value'] * (1 + 1e-9) for v in sg['needs'].values())
               and all(r['met'] for r in ch['rows']) and ch['hover']['ok'],
               'W/S %.1f N/m^2, T/W %.4f; lowest on the chart %.4f' % (sg['WS'], sg['value'], np.nanmin(ch['envelope'][ok])), 'cross',
               '%d wing loadings' % ch['WS'].size)
    pick = Main.run_sizing(ac, dict(ask, WS=80.0, TW=0.15), weight=weight)
    line = Main.run_sizing(ac, dict(ask, WS=80.0), weight=weight)
    check_true(G, 'A chosen point: missed requirements are found, a blank T/W is the lowest allowed', any(not r['met'] for r in pick['rows'])
               and pick['chosen']['value'] == 0.15 and abs(line['chosen']['value'] - max(line['chosen']['needs'].values())) < 1e-12
               and all(r['met'] for r in line['rows']), 'missed at T/W 0.15: %s' % ', '.join(r['key'] for r in pick['rows'] if not r['met']), 'exact',
               'W/S 80 N/m^2')
    only = [Main.run_sizing(ac, dict(z, axis=axis), weight=weight) for z in (dict(V_stall=12.0), dict(s_ldg=400.0, WS=60.0)) for axis in ('TW', 'PW')]
    check_true(G, 'Only a stall speed or a landing distance: the largest W/S is suggested, without a T/W', all(r['ok'] and not r['curves']
               and r['suggested']['value'] is None and abs(r['suggested']['WS'] / r['WS_limit'] - 1) < 1e-12 and r['rows'][0]['met']
               and 'needs thrust' in r['reason'] and r['log'] for r in only), 'W/S %.1f and %.1f N/m^2' % (only[0]['suggested']['WS'], only[2]['suggested']['WS']),
               'exact', 'V_stall 12 m/s; landing in 400 m with W/S 60 N/m^2 chosen')
    never = Main.run_sizing(ac, dict(V_cruise=200.0, V_stall=12.0, WS=60.0), weight=weight)
    check_true(G, 'A speed the propeller cannot give: no suggestion, and a chosen point misses it', not never['ok'] and never['suggested'] is None
               and [r['met'] for r in never['rows']] == [True, False], '"%s"' % never['note'], 'exact', 'cruise at 200 m/s, W/S 60 N/m^2 chosen')
    pw = Main.run_sizing(ac, dict(V_cruise=25.0, share_cruise=1.0, axis='PW', eta_prop=0.8), weight=weight)
    c = pw['curves']['V_cruise']
    check(G, 'P/W with a typed efficiency', c['PW'][40], c['TW'][40] * 25.0 / 0.8, 1e-9, 'exact', 'T/W x V / efficiency', 'W/N')
    own = Main.run_sizing(ac, dict(V_max=30.0, basis='own'), weight=weight)
    up = Main.upgrade(ac)
    push = Main.propulsion_of(up, GEO.transforms(up))
    left = push.full(30.0, 1.225)['T'] / push.static()
    c = own['curves']['V_max']
    check(G, 'Static thrust and thrust at 30 m/s: the share the propeller has left', c['TW'][40] / c['TW_static'][40], left, 1e-3, 'cross', 'Propulsion.full')
    WS_0 = ch['design']['WS']
    drag = [Main.run_sizing(ac, dict(V_max=30.0, drag_rule=rule, WS=x), weight=weight)['chosen']['value']
            for rule in ('size', 'constant') for x in (WS_0, 0.5 * WS_0)]
    check_true(G, 'Drag rules: the same at the wing of the design, less drag for a larger wing when parts keep their size', abs(drag[0] / drag[2] - 1) < 1e-9
               and drag[1] < drag[3], 'twice the wing: T/W %.4f and %.4f' % (drag[1], drag[3]), 'exact', 'V_max 30 m/s')

    # --- the wing shape --------------------------------------------------------------------------------------
    surf = copy.deepcopy(ac['surfaces']['wing'])
    surf['sections'] = [dict(span=0.6, c_tip=0.25, sweep=8.0, dihedral=3.0)]
    old = SZ.wing_numbers(surf)
    new = SZ.wing_numbers(SZ.reshape(surf, S=4.0, AR=11.0, taper=0.45, sweep=old['sweep'] + 5.0))
    check_true(G, 'A wing of two sections with another area, aspect ratio, taper and sweep', max(abs(new['S'] / 4.0 - 1), abs(new['AR'] / 11.0 - 1),
               abs(new['taper'] / 0.45 - 1), abs(new['sweep'] - old['sweep'] - 5.0)) < 1e-9 and SZ.wing_numbers(surf) == old,
               'S %.3f m^2, AR %.3f, taper %.3f, sweep %.1f deg' % (new['S'], new['AR'], new['taper'], new['sweep']), 'exact', 'SizingChart/WingShape.py')
    slim = Main.run_sizing(ac, dict(V_cruise=15.0, AR=12.0), weight=weight)
    wide = Main.run_sizing(ac, dict(V_cruise=15.0), weight=weight)
    a, b = (x['design']['needs']['V_cruise'] for x in (slim, wide))
    check_true(G, 'A larger aspect ratio needs less thrust in slow cruise', abs(slim['AR'] - 12.0) < 1e-9 and slim['design']['span'] > wide['design']['span']
               and a < b and any('typed aspect ratio' in x for x in slim['notes']) and not wide['notes'], 'T/W %.4f at an aspect ratio of 12, %.4f at %.2f' % (a, b, wide['AR']), 'cross', '15 m/s at the wing loading of the design')

    # --- presets and entries that make no sense -------------------------------------------------------------------
    good = [SZ.preset(name) for name in SZ.PRESETS]
    check_true(G, 'Presets fill known settings only; the hover T/W only with lift rotors', all(set(a) <= set(Main.PERFORMANCE) and set(b) <= set(Main.SIZING)
               for a, b in good) and SZ.preset('Small UAV', False)[1] == {}, ', '.join(SZ.PRESETS), 'exact', 'SizingChart/Requirements.py')
    said = []
    for bad in (dict(V_cruise=-5.0), dict(n_turn=0.8, V_cruise=20.0), dict(n_turn=2.0), dict(V_cruise=20.0, share_cruise=1.5), dict(s_ldg=100.0),
                dict(V_cruise=20.0, WS_min=100.0, WS_max=50.0)):
        try:
            Main.run_sizing(ac, bad, weight=weight)
        except ValueError as err:
            said.append(str(err))
    check_true(G, 'Entries that make no sense, and a landing no wing can make, are refused', len(said) == 6 and all(x.startswith('Sizing: ') for x in said),
               '"%s"' % said[4] if len(said) > 4 else '%d refused' % len(said), 'exact', 'Main.run_sizing')
    blank, quad = Main.run_sizing(ac, {}, weight=weight), Main.run_sizing(Main.template('quadcopter'), dict(V_cruise=10.0))
    check_true(G, 'Nothing asked, no main wing: said', blank['keys'] == [] and blank['suggested'] is None and not quad['ok'] and 'No main wing' in quad['note'],
               '"%s"' % quad['note'], 'exact', 'Main.run_sizing')


def flat_wing(S, c, tail, fin, x_tail, x_fin):
    '''
    A bare design in any units: a straight rectangular main wing (area S, chord c, root at x = 10) and rectangular tails,
    tail and fin = (area, aspect ratio), with their quarter chords at x_tail and x_fin.
    '''
    a = Main.template('fixed_wing')
    a['rotors'], a['point_masses'], a['loading_cases'] = {}, [('battery', 1.0, (5.0, 0.0, 0.0), True)], []
    a['fuselage'].update(L=60.0, D=3.0, Ln=5.0, Lt=10.0)
    c_t, c_f = np.sqrt(tail[0] / tail[1]), np.sqrt(fin[0] / fin[1])
    a['surfaces']['wing'].update(span=0.5 * S / c, c_root=c, c_tip=c, x=10.0)
    a['surfaces']['h-tail'].update(span=0.5 * tail[0] / c_t, c_root=c_t, c_tip=c_t, x=x_tail - 0.25 * c_t)
    a['surfaces']['fin'].update(span=fin[0] / c_f, c_root=c_f, c_tip=c_f, x=x_fin - 0.25 * c_f)
    return Main.upgrade(a)


def resizing_checks():
    G, SZ = 'Resizing (inverse design, Stage 5b)', Main.SZ
    CG = np.array([11.0, 0.0, 0.0])

    # --- Gudmundsson, examples 11-1 and 11-2: the Cessna 172 (ft) ---------------------------------------------
    S, c, b, V_H, V_V = 174.0, 4.83, 36.0, 0.761, 0.0419
    check(G, 'Example 11-1: horizontal tail area', SZ.tail_area(V_H, 12.76, S, c), 50.1, 2e-3, 'published', GUD + ', chapter 11', 'ft^2')
    check(G, 'Example 11-2: vertical tail area', SZ.tail_area(V_V, 8.18, S, b), 32.1, 2e-3, 'published', GUD + ', chapter 11', 'ft^2')
    x4 = 10.0 + 0.25 * c
    plane = flat_wing(S, c, (30.0, 3.0), (15.0, 1.35), x4 + 12.76, x4 + 8.18)
    fixed = dict(weigh=lambda ac: (100.0, CG, None), margin=lambda ac, w, full: dict(SM=0.0))
    p = SZ.Resizer(plane, dict(Main.RESIZE, V_H=V_H, V_V=V_V), **fixed).solve(None)['point']
    check(G, 'Example 11-1 as a design: tail area', p['geo']['tails']['V_H']['S'], 50.1, 2e-3, 'published', GUD + ', chapter 11', 'ft^2')
    check(G, 'Example 11-1 as a design: tail span', p['geo']['tails']['V_H']['b'], 12.26, 2e-3, 'published', GUD + ', chapter 11', 'ft')
    check(G, 'Example 11-2 as a design: fin area', p['geo']['tails']['V_V']['S'], 32.1, 5e-3, 'published', GUD + ', chapter 11', 'ft^2')
    real = flat_wing(S, c, (41.4, 3.0), (20.2, 1.35), x4 + 10.0, x4 + 10.0)
    p = SZ.Resizer(real, dict(Main.RESIZE, V_H=V_H, htail='arm'), **fixed).solve(None)['point']
    check(G, 'Cessna 172: tail arm for its real tail area', p['geo']['tails']['V_H']['arm'], 15.0, 4e-2, 'published', GUD + ', example 11-1 (actual arm)', 'ft')

    # --- the solver on designs with a closed solution ------------------------------------------------------------
    a, m2 = 20.0, 5.0                             # mass = a + m2 x wing area
    grows = dict(weigh=lambda ac: (a + m2 * SZ.measure(ac, 0.0)['S'], CG, None), margin=lambda ac, w, full: dict(SM=0.0))
    small = flat_wing(3.0, 0.6, (0.4, 3.0), (0.2, 1.5), 13.0, 13.0)
    p = SZ.Resizer(small, dict(Main.RESIZE), **grows).solve(100.0)['point']
    check(G, 'Wing area for W/S when the wing adds mass', p['geo']['S'], a * Main.G / (100.0 - m2 * Main.G), 1e-5, 'exact', 'a g / (W/S - m g)', 'm^2')
    r = SZ.Resizer(small, dict(Main.RESIZE), **grows).solve(48.0)
    check_true(G, 'Below the weight of the wing itself no mass closes', r['point'] is None and 'no mass closes' in r['reasons'][0],
               'W/S 48 N/m^2, wing 49 N/m^2: %s' % r['reasons'][0][:40], 'exact', 'the wing weighs m g = 49 N per m^2')
    k1, k2, SM_0 = 0.8, 2.0, -0.15                # margin = SM_0 + k1 x (shift of the wing) - k2 x (growth of the tail)

    def linear(ac, w, full):
        g = SZ.measure(ac, 0.0)
        return dict(SM=SM_0 + k1 * (g['x_LE'] - 10.0) - k2 * (g['tails']['V_H']['S'] / 0.4 - 1.0))
    model = dict(weigh=lambda ac: (30.0, CG, None), margin=linear)
    p = SZ.Resizer(small, dict(Main.RESIZE, SM=0.10), **model).solve(None)['point']
    check(G, 'Shift of the wing for a margin that grows with it', p['m'], (0.10 - SM_0) / k1, 1e-4, 'exact', '(SM - SM_0) / k', 'm')
    l_0, S_t, m_max = 13.0 - 10.15, 0.4, 0.5
    wanted = 0.6 * 3.0 * 0.6 / (l_0 - m_max)      # the tail area for V_H = 0.6 at the limit
    r = SZ.Resizer(small, dict(Main.RESIZE, SM=0.10, V_H=0.6, x_wing_max=10.0 + m_max), **model).solve(None)
    check(G, 'Conflict: the share the tail can go', r['share'], (SM_0 + k1 * m_max - 0.10) / k2 / (wanted / S_t - 1.0), 2e-2, 'exact',
          'the margin at the limit of the wing, solved for the tail area')
    check_true(G, 'Conflict: the margin is met, at the limit', not r['ok'] and abs(r['point']['SM'] - 0.10) < 1e-3 and abs(r['point']['m'] - m_max) < 0.02,
               'margin %.4f, shift %.3f m' % (r['point']['SM'], r['point']['m']), 'exact', 'the tail volumes give way')

    # --- there and back: the ordinary analyses of the resized design give the targets ------------------------------
    F, stay = Main.FLIGHT, dict(battery='keep', propulsion='none')          # (battery and rotors: powertrain_checks)

    def back(res):
        ac = res['aircraft']
        w = Main.run_weight(ac)
        wake = Main.run_wake(ac, F, rotor=Main.run_rotor(ac, F, dict(Main.ROTOR, simulate=None), weight=w))
        return w, Main.run_stability(ac, F, weight=w, wake=wake)
    ac = Main.template('lift_cruise')
    kept = copy.deepcopy(ac)
    res = Main.run_resize(ac, F, dict(stay, SM=0.08, V_H=0.35, V_V=0.02, move='both'), dict(V_stall=13.0, V_cruise=25.0))
    w, st = back(res)
    ref = st['ref']
    check(G, 'Lift + cruise resized: static margin', st['static']['SM'], 0.08, 5e-3, 'cross', 'run_stability of the new design')
    chart = Main.run_sizing(res['aircraft'], dict(V_stall=13.0, V_cruise=25.0), weight=w)
    check(G, '...: W/S', w['W'] * Main.G / ref['S'], chart['suggested']['WS'], 3e-3, 'cross', 'the suggested point of the chart of the new design', 'N/m^2')
    T = Main.GEO.transforms(res['aircraft'])
    c4 = {n: Main.STB.quarter_chords(s, T[n])[1][0] for n, s in res['aircraft']['surfaces'].items()}
    area = {n: Main.surface_summary(res['aircraft'], n)['S'] for n in c4}
    check(G, '...: V_H', area['h-tail'] * (c4['h-tail'] - c4['wing']) / (ref['S'] * ref['c']), 0.35, 2e-3, 'cross', 'S_H l_H / (S c) of the new design')
    check(G, '...: V_V', area['fin'] * (c4['fin'] - c4['wing']) / (ref['S'] * ref['b']), 0.02, 2e-3, 'cross', 'S_V l_V / (S b) of the new design')
    lift = Main.run_frame(res['aircraft'], w)['balance']
    share = [x['T_hover'] for x in lift['rotors']]
    check(G, '...: the lift rotors share the hover', max(share), min(share), 2e-3, 'cross', 'run_frame: their centre is at the CG', 'N')
    check_true(G, 'The design that is given stays as it is', ac == kept, 'compared with a copy', 'exact', 'run_resize')
    res = Main.run_resize(Main.template('lift_cruise'), F, dict(stay, SM=-0.06, move='mass'))
    w, st = back(res)
    check(G, 'Moving the battery: static margin', st['static']['SM'], -0.06, 5e-3, 'cross', 'run_stability of the new design')
    check_true(G, '...: only the battery has moved', res['aircraft']['surfaces'] == Main.upgrade(kept)['surfaces'],
               'battery at x = %.3f m' % res['aircraft']['point_masses'][1][2][0], 'cross', 'the surfaces are the same')
    res = Main.run_resize(Main.template('fixed_wing'), F, dict(stay, SM=0.05, V_H=0.4, V_V=0.015, margin_at='cases', arm='cg', htail='arm', vtail='arm',
                                                               fuselage='stretch'))
    w, st = back(res)
    check(G, 'Most aft loading case: static margin', min([st['static']['SM']] + [p['SM'] for p in st['sweep']['case_points']]), 0.05, 5e-3, 'cross',
          'the loading cases of run_stability')
    check(G, '...: the fuselage ends under the quarter chord of the tail', res['aircraft']['fuselage']['L'],
          max(s['x'] + 0.25 * s['c_root'] for n, s in res['aircraft']['surfaces'].items() if n != 'wing'), 1e-3, 'cross', 'rule stretch', 'm')

    # --- conflicts -------------------------------------------------------------------------------------------------
    targets = dict(stay, SM=0.10, V_H=0.5, V_V=0.04)
    res = Main.run_resize(Main.template('lift_cruise'), F, targets)
    v = res['after']['geo']['tails']['V_H']['V']
    check_true(G, 'Too much tail for the margin: margin met, tails short, not usable', not res['ok'] and not res['applies'] and v < 0.5
               and abs(res['after']['SM'] - 0.10) < 5e-3, 'margin %.3f, V_H %.3f, share %.2f' % (res['after']['SM'], v, res['share']), 'cross', "gives 'tails'")
    res = Main.run_resize(Main.template('lift_cruise'), F, dict(targets, gives='margin', conflict='warn'))
    t = res['after']['geo']['tails']
    check_true(G, '...: the other way round tails met, margin short, usable', not res['ok'] and res['applies'] and abs(t['V_H']['V'] - 0.5) < 2e-3
               and abs(t['V_V']['V'] - 0.04) < 2e-4 and res['after']['SM'] < 0.05, 'margin %.3f, V_H %.3f' % (res['after']['SM'], t['V_H']['V']), 'cross', "gives 'margin'")
    res = Main.run_resize(Main.template('lift_cruise'), F, dict(targets, conflict='stop'))
    check_true(G, '...: or a message only', res['aircraft'] is None and res['note'].startswith('The targets exclude each other'), res['note'][:60], 'cross', "conflict 'stop'")

    # --- parts that hang from others, and settings ----------------------------------------------------------------------
    ac = Main.upgrade(Main.template('fixed_wing'))
    ac['surfaces']['h-tail'].update(parent='fin', x=0.1, y=0.4, z=0.0, rx=-90.0)
    new = SZ.build(ac, dict(SZ.start_changes(), k=dict(htail=1.0, vtail=2.25)), Main.RESIZE)['surfaces']
    check(G, 'A tail on the fin stays on its tip when the fin grows', new['h-tail']['y'], new['fin']['span'], 1e-9, 'exact', 'its place is a share of the span', 'm')
    check(G, '...: 2.25 times the area is 1.5 times the span', new['fin']['span'], 1.5 * ac['surfaces']['fin']['span'], 1e-9, 'exact', 'the shape is kept', 'm')

    def refused(**bad):
        try:
            Main.run_resize(Main.template('fixed_wing'), F, dict(stay, **bad))
        except ValueError:
            return True
        return False
    check_true(G, 'Settings that make no sense are refused', refused(SM=10.0) and refused(V_H=-1.0) and refused(move='tail') and refused(x_wing_min=2.0, x_wing_max=1.0),
               'a margin of 10, a negative volume, an unknown choice, an empty range', 'exact', 'Resizing/Targets.py')
    bare = Main.template('quadcopter')
    bare['rotors'] = {}
    res = Main.run_resize(bare, F, targets)
    check_true(G, 'Without a main wing and lift rotors there is a note', not res['ok'] and 'main wing' in res['note'], res['note'][:50], 'exact', 'quadcopter without rotors')
    known = all(set(v) <= set(Main.RESIZE) for v in SZ.FILLS.values())
    check_true(G, 'The fills use known targets only', known, '%d fills' % len(SZ.FILLS), 'exact', 'Resizing/Targets.py')


def powertrain_checks():
    G, SZ, F = 'Resizing (battery and rotors, Stage 5c)', Main.SZ, Main.FLIGHT

    # --- closed solutions ----------------------------------------------------------------------------------------------
    m, by = SZ.battery_mass(100.0, 500.0, 200.0, 0.2, 5.0)
    check(G, 'Battery for an energy', m, 100.0 / 0.8 / 200.0, 1e-12, 'exact', 'E / (1 - reserve) / e', 'kg')
    m2, by2 = SZ.battery_mass(100.0, 1000.0, 200.0, 0.2, 5.0)
    check(G, 'Battery for a peak power', m2, 1000.0 / 5.0 / 200.0, 1e-12, 'exact', 'P / C / e', 'kg')
    check_true(G, '...: the larger one counts, and is named', (by, by2) == ('energy', 'power'), '%s, %s' % (by, by2), 'exact', 'Resizing/Energy.py')
    plane = flat_wing(3.0, 0.6, (0.4, 3.0), (0.2, 1.5), 13.0, 13.0)
    s = dict(Main.RESIZE, propulsion='none')
    power = SZ.Powertrain(plane, s)
    power.battery = SZ.Line(10.0, 10.0 * 0.3)
    fixed = 14.0
    p = SZ.Resizer(plane, s, lambda ac: (fixed + ac['point_masses'][0][1], np.array([11.0, 0.0, 0.0]), None), lambda ac, w, full: dict(SM=0.0),
                   power=power).solve(None)['point']
    check(G, 'Mass of a design with 30 % battery', p['mass'], fixed / (1.0 - 0.3), 1e-5, 'exact', 'everything else / (1 - battery share)', 'kg')
    f = SZ.Similar(*SZ.factors('radius', 0.25))
    check(G, 'Half the diameter at the same tip speed: power', f.P, 0.25, 1e-12, 'exact', 'f_R^5 f_W^3, as the thrust')
    check(G, '...: torque', f.Q, 0.125, 1e-12, 'exact', 'f_R^5 f_W^2')

    # --- similarity against the blade element solution of the new rotor ---------------------------------------------------
    quad = Main.upgrade(Main.template('quadcopter'))
    T, name = Main.GEO.transforms(quad), next(iter(quad['rotors']))
    first = Main.lift_thrust(quad, T, 0.0)['T']
    for rule, k in (('radius', 0.6), ('rpm', 1.5)):
        new = SZ.resized(quad['rotors'][name], SZ.Similar(*SZ.factors(rule, k)), Main.RESIZE)
        check(G, 'Lift rotor for %.1f times the thrust, rule %s' % (k, rule), Main.lift_thrust(dict(quad, rotors={name: new}), T, 0.0)['T'] / first, k, 2e-2,
              'cross', 'blade element solution of the new rotor')
    cruiser = Main.upgrade(Main.template('lift_cruise'))
    T, prop = Main.GEO.transforms(cruiser), Main.propulsion_of(cruiser, Main.GEO.transforms(cruiser))
    ask = dict(T=1.3 * prop.full(20.0, 1.1)['T'], V=20.0, rho=1.1, top=None)
    for rule in ('radius', 'rpm'):
        k = SZ.thrust_factor(prop, [ask], rule)
        new = {n: SZ.resized(r, SZ.Similar(*SZ.factors(rule, k)), Main.RESIZE) if r['role'] == 'propulsion' else r for n, r in cruiser['rotors'].items()}
        check(G, 'Propeller for 1.3 times the thrust at 20 m/s, rule %s' % rule, Main.propulsion_of(dict(cruiser, rotors=new), T).full(20.0, 1.1)['T'], ask['T'], 2e-2,
              'cross', 'blade element solution of the new propeller', 'N')
    free, what = SZ.room(quad)
    hubs = np.array([hub for hub, _ in Main.GEO.rotor_hubs(quad['rotors'][name], Main.GEO.transforms(quad)[name])])
    near = min(np.hypot(*(a - b)[:2]) for i, a in enumerate(hubs) for b in hubs[i + 1:])
    check(G, 'Room of the lift rotors of the quadcopter', free * quad['rotors'][name]['R'], 0.5 * near, 1e-9, 'exact', 'half the distance of two neighbours', 'm')

    # --- there and back: the ordinary analyses of the resized design --------------------------------------------------------
    def fly(name, res):
        w = Main.run_weight(res['aircraft'])
        plan = dict(Main.MISSION, segments=res['segments'] or Main.template_mission(name))
        return w, Main.run_mission(res['aircraft'], plan, weight=w)

    def sized(name, resize, sizing):
        return Main.run_resize(Main.template(name), F, resize, sizing, mission=dict(Main.MISSION, segments=Main.template_mission(name)))
    reserve = Main.MISSION['reserve']
    Z = dict(V_stall=13.0, V_cruise=25.0, TW_hover=1.5)
    res = sized('lift_cruise', dict(SM=0.08, V_H=0.35, V_V=0.02, move='both', battery='range', range=50.0, motors=True, motor_reserve=0.2), Z)
    w, trip = fly('lift_cruise', res)
    check_true(G, 'Lift + cruise for 50 km: every target met', res['ok'], '%d passes, %.2f kg' % (res['passes'], w['W']), 'cross', 'run_resize')
    check(G, '...: range of the whole flight', trip['dist'], 50.0, 1e-3, 'cross', 'run_mission of the new design', 'km')
    check(G, '...: charge at landing', trip['soc_end'], reserve, 5e-3, 'cross', 'run_mission of the new design')
    perf = Main.run_performance(res['aircraft'], F, weight=w)
    check(G, '...: hover thrust to weight', perf['hover']['TW'], 1.5, 5e-3, 'cross', 'run_performance of the new design')
    wake = Main.run_wake(res['aircraft'], F, rotor=Main.run_rotor(res['aircraft'], F, dict(Main.ROTOR, simulate=None), weight=w))
    check(G, '...: static margin', Main.run_stability(res['aircraft'], F, weight=w, wake=wake)['static']['SM'], 0.08, 1e-2, 'cross', 'run_stability of the new design')
    chart = Main.run_sizing(res['aircraft'], Z, weight=w)
    check_true(G, '...: the propellers meet the chart', perf['T_static'] / (w['W'] * Main.G) >= chart['at']['value'], 'T/W %.3f, needed %.3f'
               % (perf['T_static'] / (w['W'] * Main.G), chart['at']['value']), 'cross', 'run_performance and run_sizing')
    motors = {r['role']: r['P_max'] for r in res['aircraft']['rotors'].values()}
    used = {role: max(x[key] for x in trip['segments']) / n for role, key, n in (('propulsion', 'P_prop', 1), ('lift', 'P_lift', 4))}
    check_true(G, '...: the motors have the power the mission needs, with 20 % reserve', all(motors[k] >= 1.2 * used[k] for k in used),
               ', '.join('%s %.0f of %.0f W' % (k, used[k], motors[k]) for k in used), 'cross', 'P_max against the segments of run_mission')

    res = sized('fixed_wing', dict(payload=4.0, prop_by='rpm', rotor_mass='torque'), dict(V_stall=13.0, roc=3.0))
    w, trip = fly('fixed_wing', res)
    chart, perf = Main.run_sizing(res['aircraft'], dict(V_stall=13.0, roc=3.0), weight=w), Main.run_performance(res['aircraft'], F, weight=w)
    check(G, 'Fixed wing, payload 4 kg, rule rpm: T/W', perf['T_static'] / (w['W'] * Main.G), chart['at']['value'], 1e-2, 'cross', 'the rate of climb of run_sizing sets it')
    check(G, '...: charge at landing', trip['soc_end'], reserve, 5e-3, 'cross', 'run_mission of the new design')
    old = Main.template('fixed_wing')['rotors']
    check_true(G, '...: the diameter and the payload are as asked', all(r['R'] == old[n]['R'] for n, r in res['aircraft']['rotors'].items())
               and dict((n, m) for n, m, _, _ in res['aircraft']['point_masses'])['payload'] == 4.0, 'only the rpm has changed', 'cross', 'the new design')

    slow = dict(roc=2.0)                          # (without a stall speed the lowest point lies on a flat curve that moves with the design)
    res = sized('fixed_wing', dict(battery='endurance', endurance=60.0), slow)
    w, trip = fly('fixed_wing', res)
    chart, perf = Main.run_sizing(res['aircraft'], slow, weight=w), Main.run_performance(res['aircraft'], F, weight=w)
    own = chart['design']['needs']['roc']
    check_true(G, 'Fixed wing for 60 min, a climb alone: settles', res['ok'] and not any('changing' in x or 'moving' in x for x in res['notes']),
               '%d passes, W/S %.0f, lowest point %.0f N/m^2' % (res['passes'], chart['design']['WS'], chart['at']['WS']), 'cross', 'run_resize')
    check(G, '...: thrust at its wing loading against the least of the chart', own, chart['at']['value'], 5e-3, 'cross', 'run_sizing of the new design')
    check(G, '...: T/W of the propellers', perf['T_static'] / (w['W'] * Main.G), own, 1e-2, 'cross', 'run_performance and run_sizing')
    check(G, '...: flight time', trip['t_total'] / 60.0, 60.0, 1e-3, 'cross', 'run_mission of the new design', 'min')

    plan = dict(battery='endurance', endurance=20.0)
    res = sized('quadcopter', plan, dict(TW_hover=1.8))
    w, trip = fly('quadcopter', res)
    check(G, 'Quadcopter for 20 min: flight time', trip['t_total'] / 60.0, 20.0, 1e-3, 'cross', 'run_mission of the new design', 'min')
    check(G, '...: charge at landing', trip['soc_end'], reserve, 5e-3, 'cross', 'run_mission of the new design')
    check(G, '...: hover thrust to weight', Main.lift_thrust(res['aircraft'], Main.GEO.transforms(res['aircraft']), 0.0)['T'] / (w['W'] * Main.G), 1.8, 5e-3, 'cross',
          'lift_thrust of the new design')
    light = w['W']
    res = sized('quadcopter', dict(plan, C_max=2.0), dict(TW_hover=1.8))
    w, trip = fly('quadcopter', res)
    check(G, '...: at most 2 C', trip['C_max'], 2.0, 5e-3, 'cross', 'run_mission of the new design', '1/h')
    check_true(G, '...: the peak power then sets a heavier battery', w['W'] > light and trip['soc_end'] > reserve, '%.2f instead of %.2f kg' % (w['W'], light), 'cross',
               'the charge at landing is above the reserve')
    res = sized('quadcopter', dict(plan, rotor_rule='grow'), dict(TW_hover=1.8))
    check_true(G, 'Only grow: strong rotors stay', res['ok'] and res['aircraft']['rotors'] == quad['rotors'] and res['after']['hover']['TW'] > 1.8,
               'T/W %.2f' % res['after']['hover']['TW'], 'cross', 'the rotors are the same')

    small = 0.8 * quad['rotors'][name]['R']
    res = sized('quadcopter', dict(plan, rotor_rule='grow', R_lift_max=small), dict(TW_hover=1.8))
    check_true(G, '...: a typed largest radius below the present one that is strong enough is no conflict', res['ok']
               and abs(res['aircraft']['rotors'][name]['R'] - small) < 2e-4 and res['after']['hover']['TW'] > 1.8,
               'radius %.3f m, T/W %.2f' % (res['aircraft']['rotors'][name]['R'], res['after']['hover']['TW']), 'cross', 'the rotors shrink to it')

    # --- conflicts and settings -----------------------------------------------------------------------------------------------
    res = sized('quadcopter', dict(plan, endurance=5000.0), dict(TW_hover=1.8))
    check_true(G, 'Too long a flight: refused, with what is possible', not res['ok'] and not res['applies'] and 'cannot be carried' in res['note'],
               res['reasons'][0][-60:], 'cross', 'run_resize')
    res = sized('quadcopter', plan, dict(TW_hover=9.0))
    check_true(G, 'Too much hover thrust: the discs touch', not res['ok'] and any('each other' in x for x in res['reasons'])
               and res['aircraft']['rotors'][name]['R'] <= 0.5 * near + 1e-4, res['reasons'][0][:60], 'cross', 'room of the lift rotors')

    def refused(name='quadcopter', plan=None, **bad):
        try:
            Main.run_resize(Main.template(name), F, bad, mission=dict(Main.MISSION, segments=Main.template_mission(name), **(plan or {})))
        except ValueError:
            return True
        return False
    check_true(G, 'Settings that make no sense are refused', refused(battery='range') and refused(battery='endurance', endurance=0.5)
               and refused(battery='mission', plan=dict(battery_mass=2.0)) and refused(rotor_mass='specific') and refused(C_max=-1.0),
               'no range, less than the other segments, a typed battery mass, no W per kg, a negative rate', 'exact', 'Resizing/Targets.py, Energy.py')


# ------------------------------------------------------------------------------
# The two modes of the window (functional/GUI_Inverse.py, GUI_Design.py)
# ------------------------------------------------------------------------------
def mode_checks():
    G = 'Design mode of the window (B -> A)'
    import subprocess
    import GUI_Help
    import GUI_Design
    import GUI_Inverse as INV
    import GUI_Performance
    import GUI_Resize
    import GUI_Sizing

    # the new design as a file: what the Analyse mode opens flies what was asked for
    an = {k: copy.deepcopy(v) for k, v in GUI_Design.DEFAULT_ANALYSIS.items()}
    an['mission'].update(segments=Main.template_mission('quadcopter'), e_spec=180.0)
    an['resize'] = dict(Main.RESIZE, battery='endurance', endurance=15.0)
    an['sizing'] = dict(Main.SIZING, TW_hover=1.8)
    kept = copy.deepcopy(an)
    res = Main.run_resize(Main.template('quadcopter'), an['flight'], an['resize'], an['sizing'], an['performance'], mission=an['mission'])
    data = json.loads(json.dumps(INV.design_file(res, an)))
    settings = data.pop('analysis')
    trip = Main.run_mission(data, settings['mission'])
    check(G, 'New design opened in Analyse: flight time asked for', trip['t_total'] / 60.0, 15.0, 1e-3, 'cross',
          'design_file through JSON, then run_mission', 'min')
    check(G, '...: charge at landing', trip['soc_end'], Main.MISSION['reserve'], 5e-3, 'cross', 'the same flight, with the pack energy it was sized with')
    check_true(G, '...: the file has no requirements or targets, and the inputs of the mode stay', not {'sizing', 'resize'} & set(settings)
               and set(settings) == set(an) - {'sizing', 'resize'} and an == kept, ', '.join(settings), 'exact', 'GUI_Inverse.design_file')

    # the Analyse inputs do not depend on the Design mode
    code = 'import sys, GUI_Design; print(sorted(m for m in ("GUI_Sizing", "GUI_Resize", "GUI_Inverse") if m in sys.modules))'
    paths = os.pathsep.join(os.path.join(_HERE, f) for f in ('', 'functional', 'Aerodynamics', 'Structures', 'Controls', 'Design', 'Propulsion', 'existingdata'))
    out = subprocess.run([sys.executable, '-B', '-c', code], env=dict(os.environ, PYTHONPATH=paths), capture_output=True, text=True)
    check_true(G, 'The inputs of the Analyse mode load without those of the Design mode', out.stdout.strip() == '[]',
               out.stdout.strip() or (out.stderr.strip().splitlines() or ['?'])[-1], 'exact', 'a fresh Python imports GUI_Design')
    missing = GUI_Help.missing(GUI_Performance.RUNWAY_FIELDS, GUI_Sizing.REQUIREMENT_FIELDS, GUI_Sizing.HOVER_FIELDS, GUI_Sizing.CHART_FIELDS,
                               GUI_Sizing.WING_FIELDS, GUI_Resize.TARGET_FIELDS, GUI_Resize.CHANGE_FIELDS, GUI_Resize.POWER_FIELDS,
                               GUI_Resize.LIMIT_FIELDS, GUI_Design.MISSION_FIELDS, GUI_Design.FLIGHT_FIELDS)
    check_true(G, 'Every input of the Design mode has an explanation', not missing, ', '.join(missing) or 'none is missing', 'exact', 'GUI_Help.missing')


# ------------------------------------------------------------------------------
# What the window shows, and its presets (functional/GUI_View.py, GUI_PlotLayout.py)
# ------------------------------------------------------------------------------
def view_checks():
    G = 'Views of the window and their presets'
    import tempfile
    import GUI_View as VW
    from GUI_PlotLayout import PlotSet
    from GUI_Summary import blocks
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    # the presets, in a scratch folder, never in the real library
    view = VW.complete(dict(hidden=['console', VW.tab_key('Rotors')], plots={'Mission': ['Power']}, summary='right', layout=dict(console=0.6)))
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, 'Library', 'views.json')
        first = VW.Presets(path)
        clean = first.last == ('Everything', VW.complete()) and not os.path.exists(path)
        first.save('My view', view)
        first.remember('My view', dict(view, hidden=['hints']))
        again = VW.Presets(path)
        check_true(G, 'A saved preset and the last view come back from the file', clean and again.get('My view') == view
                   and again.last == ('My view', dict(view, hidden=['hints'])), ', '.join(again.names()), 'exact', 'GUI_View.Presets')
        refused = []
        for name in ('Everything', ' '):
            try:
                again.save(name, view)
            except ValueError as err:
                refused.append(str(err))
        again.rename('My view', 'Other')
        moved = again.last[0]
        again.delete('Other')
        check_true(G, 'Built-in and empty names are refused; rename and delete', len(refused) == 2
                   and moved == 'Other' and VW.Presets(path).names() == list(VW.BUILT_IN) and VW.Presets(path).last[0] is None, '; '.join(refused) or 'no error',
                   'exact', 'GUI_View.Presets')
        with open(path, 'w', encoding='utf-8') as f:
            f.write('{"presets": {"mine": ')
        broken = VW.Presets(path)
        broken.save('New', view)
        with open(path + '.unreadable', encoding='utf-8') as f:
            kept = f.read()
        check_true(G, 'A file that cannot be read is put aside, not lost', broken.last[0] == 'Everything' and kept.endswith('"mine": ')
                   and VW.Presets(path).get('New') == view, os.path.basename(path) + '.unreadable', 'exact', 'GUI_View.Presets')
    odd = VW.complete(dict(hidden=['console', 3, None], plots={'Mission': 'Power', 'Rotors': [1]}, summary='below', layout=dict(console='x', inputs_width=7.0, other=0.5)))
    check_true(G, 'Entries that cannot be used are left out', odd == VW.complete(dict(hidden=['console'])), str(odd['hidden']), 'exact', 'GUI_View.complete')
    known = set(VW.RESULT_PARTS) | set(VW.PANELS)
    check_true(G, 'The built-in presets hide known parts only', all(set(v['hidden']) <= known and not v['plots'] for v in VW.BUILT_IN.values()),
               ', '.join(VW.BUILT_IN), 'exact', 'GUI_View.BUILT_IN')

    # the summary as a list beside the plots
    text = ('Static margin +5.2 % MAC (stable): neutral point h = 0.359 (x = 1.115 m), CG h = 0.306; manoeuvre margin +12.4 %   |   '
            'trim at 20.0 m/s: α = 3.77°, elevator -3.15°\nCn_β = +0.0245 /rad (stable)   Cm_q = -5.26   |   1 note in the log')
    want = [('Static margin +5.2 % MAC (stable)', [('neutral point h', '0.359 (x = 1.115 m)'), ('CG h', '0.306'), ('manoeuvre margin', '+12.4 %')]),
            ('trim at 20.0 m/s', [('α', '3.77°'), ('elevator', '-3.15°')]),
            ('', [('Cn_β', '+0.0245 /rad (stable)'), ('Cm_q', '-5.26'), ('', '1 note in the log')])]
    check_true(G, 'Summary list: headings, names and values', blocks(text) == want, '%d headings, %d values' % (
        sum(bool(h) for h, _ in blocks(text)), sum(len(e) for _, e in blocks(text))), 'exact', 'GUI_Summary.blocks')
    texts = [text, 'FEASIBLE   23.0 min, 21.0 km, charge 39.5 % (reserve 20 %)   |   peak 5.26 kW = 8.8 C\nBVI: 172 crossings   closest 0.85 c at ψ = 90°, r/R = 0.87',
             'lift: 4 x lift rotor, BEMT:   θ0 = 21.08° (θ.75 = 10.53°)   |   airfoil: Blade airfoil, Re = 2.7e+05\nphugoid: -0.13 ± 0.74i (ζ 0.17, ωn 0.75 rad/s) [Level 1]',
             'No main wing (a surface with the role "Main wing"): the performance of a multicopter is in Hover, Forward flight and Mission.', '']
    marks = str.maketrans('', '', ' \n|:;,=')
    lost = [s for s in texts if ''.join(h + ''.join(n + v for n, v in e) for h, e in blocks(s)).translate(marks) != s.translate(marks)]
    check_true(G, 'Summary list: no word and no number is lost or moved', not lost, '%d texts' % len(texts), 'exact', 'GUI_Summary.blocks')

    # plots that share their axes: hide one, then two, then none
    fig = Figure(figsize=(12.0, 7.0), layout='constrained')
    FigureCanvasAgg(fig)
    axes = fig.subplots(2, 3, sharex=True).ravel()
    for ax in axes[3:]:
        ax.set_xlabel('t')
    plots = PlotSet(fig)
    plots.name('abcdef', axes)

    def boxes():
        fig.canvas.draw()
        return [ax.get_position() for ax in axes if ax.get_visible()]
    start = boxes()
    plots.arrange('a')
    five = boxes()
    apart = all(p.x1 < q.x0 or q.x1 < p.x0 or p.y1 < q.y0 or q.y1 < p.y0 for i, p in enumerate(five) for q in five[:i])
    grown = sum(p.width * p.height for p in five) / sum(p.width * p.height for p in start)
    check_true(G, 'One of six plots hidden: the others fill its space, none overlap', len(five) == 5 and apart and grown > 0.9,
               '%.0f %% of the area of the six' % (100 * grown), 'exact', 'GUI_PlotLayout.fit')
    plots.arrange('def')
    boxes()
    labels = [ax.get_xlabel() for ax in axes[:3]], [ax.xaxis.get_tick_params()['labelbottom'] for ax in axes[:3]]
    check_true(G, 'The lower row hidden: the upper one gets its numbers and labels', labels == (['t'] * 3, [True] * 3), str(labels[0]), 'exact',
               'GUI_PlotLayout.PlotSet')
    plots.arrange()
    shift = max(abs(a - b) for p, q in zip(start, boxes()) for a, b in zip(p.bounds, q.bounds))
    check_true(G, 'Every plot shown again: each as it was', len(axes) == len(start) and shift < 1e-3
               and [ax.xaxis.get_tick_params()['labelbottom'] for ax in axes] == [False] * 3 + [True] * 3
               and [ax.get_xlabel() for ax in axes] == [''] * 3 + ['t'] * 3, 'largest shift %.1e of the figure' % shift, 'exact',
               'GUI_PlotLayout.PlotSet')


# ------------------------------------------------------------------------------
# The Results tab, phase 1 of Docs/Results_Redesign_Plan.md: the framework
# ------------------------------------------------------------------------------
def results_frame_checks():
    '''the new look of the result tabs, worked out off the screen (Agg figures; the tabs' methods on stand-ins)'''
    G = 'Results tab: the framework (redesign phase 1)'
    import tempfile
    import types
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.colors import to_hex, to_rgb
    from matplotlib.figure import Figure
    import GUI_Column as COL
    import GUI_Common as COM
    import GUI_Cursor as CUR
    import GUI_CurveNames as NAMES
    import GUI_Design
    import GUI_Fans
    import GUI_Style as STY
    import GUI_View as VW

    def figure(*shape):
        fig = Figure(figsize=(8.0, 5.0), layout='constrained')
        FigureCanvasAgg(fig)
        return fig, fig.subplots(*shape) if shape else fig.add_subplot(1, 1, 1)

    # views: the Classic preset, the new keys in the file, a view from before
    classic, every = VW.BUILT_IN['Classic'], VW.BUILT_IN['Everything']
    check_true(G, 'The preset Classic is the window as it was; the others are of the new look',
               classic == dict(VW.complete(), look='classic') and every['look'] == 'new' and VW.FIRST == 'Everything'
               and all(v['look'] == 'new' for n, v in VW.BUILT_IN.items() if n != 'Classic'), ', '.join(VW.BUILT_IN), 'exact',
               'GUI_View.BUILT_IN')
    view = VW.complete(dict(look='classic', text='large', styles={'Mission|Power|electrical (total)': dict(color='#AA0000', ls='--', lw=2.5)},
                            shades={'Ducted fans|Thrust|fan': 0.4}))
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, 'Library', 'views.json')
        VW.Presets(path).save('Mine', view)
        back = VW.Presets(path).get('Mine')
    check_true(G, 'Look, text size, colours, line styles and shades go to the file and come back', back == view
               and back['styles']['Mission|Power|electrical (total)'] == dict(color='#aa0000', ls='--', lw=2.5),
               str(back['styles']), 'exact', 'GUI_View.complete, Presets')
    old = VW.complete(dict(hidden=['console'], summary='left'))
    odd = VW.complete(dict(look='modern', text=3, styles={'a': dict(color='red'), 'b': dict(color='#123456', lw=99.0, ls='x')},
                           shades={'c': 1.5, 'd': 0.25}))
    check_true(G, 'A view saved before opens in the new look; what cannot be used is left out',
               old['look'] == 'new' and old['text'] == 'normal' and odd['look'] == 'new' and odd['text'] == 'normal'
               and odd['styles'] == {'b': dict(color='#123456')} and odd['shades'] == {'d': 0.25}, str(odd['styles']), 'exact',
               'GUI_View.complete')

    # colours: the palette in place of matplotlib's cycle, the shades of a family
    fig, ax = figure()
    a, = ax.plot([0, 1], [0, 1], color='C0')
    b, = ax.plot([0, 1], [1, 0], color='tab:red')
    c, = ax.plot([0, 1], [0.5, 0.5], color='k')
    bars = ax.bar([0.2, 0.6], [0.3, 0.4], color='C2')
    STY.remap(fig)
    check_true(G, 'The cycle becomes the palette; black stays',
               (to_hex(a.get_color()), to_hex(b.get_color()), to_hex(c.get_color()), to_hex(bars[0].get_facecolor()))
               == (STY.PALETTE[0], STY.PALETTE[3], '#000000', STY.PALETTE[2]),
               '%s, %s, %s' % (to_hex(a.get_color()), to_hex(b.get_color()), to_hex(bars[0].get_facecolor())), 'exact', 'GUI_Style.remap')
    family = STY.shades('#0072b2', 4, 0.7)
    rgb = to_rgb('#0072b2')
    check(G, 'Shades: the lightest 56 % of the way to white at strength 0.7', family[0][0], rgb[0] + (1.0 - rgb[0]) * 0.56, 1e-12,
          'exact', 'GUI_Style.shades: c + (1 - c) 0.8 s')
    lightness = [sum(f) for f in family]
    check_true(G, '...: darker with the value, the last one the colour itself', all(p > q for p, q in zip(lightness, lightness[1:]))
               and family[-1] == rgb, ' > '.join('%.3f' % x for x in lightness), 'exact', 'GUI_Style.shades')

    # text size
    fig, ax = figure()
    ax.set_title('title', fontsize=10.0)
    t = ax.text(0.5, 0.5, 'note', fontsize=8.0)
    STY.scale_text(fig, 1.3)
    STY.scale_text(fig, 1.3)
    large = t.get_fontsize(), ax.title.get_fontsize()
    STY.scale_text(fig, 1.0)
    check_true(G, 'Text size Large: 1.3 times the size made, also when applied twice; Normal: back', large == (8.0 * 1.3, 10.0 * 1.3)
               and (t.get_fontsize(), ax.title.get_fontsize()) == (8.0, 10.0), 'large %.1f, %.1f' % large, 'exact', 'GUI_Style.scale_text')

    # names at the curve ends
    heights = NAMES.place([0.5, 0.5, 0.52, 0.99], 0.05)
    ordered = sorted(heights)
    check_true(G, 'Names pushed apart: at least the gap between them, inside the plot',
               all(q - p >= 0.05 - 1e-12 for p, q in zip(ordered, ordered[1:])) and 0.0 <= min(heights) and max(heights) <= 1.0,
               ', '.join('%.3f' % h for h in heights), 'exact', 'GUI_CurveNames.place')
    fig, ax = figure()
    x = np.linspace(0.0, 10.0, 21)
    ax.plot(x, x, label='rising')
    ax.plot(x, 10.0 - x, label='falling')
    ax.axvline(4.0, ls=':', label='a line across')
    ax.plot([2.0], [3.0], 'o', label='a point')
    ax.legend(fontsize=7)
    named = NAMES.name_ends(ax)
    rest = [t.get_text() for t in ax.get_legend().get_texts()] if ax.get_legend() else []
    check_true(G, 'Two curves named at their ends; the line across and the point stay in a legend',
               sorted(t.get_text() for t in named) == ['falling', 'rising'] and rest == ['a line across', 'a point']
               and all(t.get_color() == t.curve.get_color() for t in named), 'legend: %s' % ', '.join(rest), 'exact',
               'GUI_CurveNames.name_ends')

    # the cursor: the plots that share x, the values at x
    fig, (p, q, r) = figure(1, 3)
    p.plot(x, x ** 2, label='square')
    p.set_xlabel('speed [m/s]')
    q.plot(x, 3.0 * x + 1.0)
    q.set_xlabel('speed [m/s]')
    q.set_ylabel('force [N]')
    theta = np.linspace(0.0, 6.0, 50)
    r.plot(np.cos(theta), np.sin(theta))          # (a circle: no curve the cursor can follow)
    r.set_xlabel('x [m]')
    found = CUR.group([(p, 'P'), (q, 'Q'), (r, 'R')])
    check_true(G, 'The cursor follows the plots that share the x quantity, not the circle',
               [n for _, n in found] == ['P', 'Q'] and not CUR.followable(r), ', '.join(n for _, n in found), 'exact', 'GUI_Cursor.group')
    check(G, '...: the value of a curve at the cursor', CUR.value_at(q.get_lines()[0], 3.7), 3.0 * 3.7 + 1.0, 1e-12, 'exact',
          'GUI_Cursor.value_at (straight between points)')
    check_true(G, '...: an unnamed curve is called by its quantity, the unit read from the label',
               CUR.curve_label(q, q.get_lines()[0]) == 'force' and CUR.unit('force [N]') == 'N' and CUR.unit('no unit') == '',
               CUR.curve_label(q, q.get_lines()[0]), 'exact', 'GUI_Cursor.curve_label, unit')

    # the decoration of a tab in both looks (ResultTab._decorate on a stand-in)
    def stand_in(look):
        fig, ax = figure()
        line, = ax.plot(x, x, color='C0', label='curve')
        ax.plot(x, 2 * x, color='C1', label='other')
        ax.legend()
        tab = types.SimpleNamespace(fig=fig, _view=VW.complete(dict(look=look, styles={'T|Plot|curve': dict(ls=':', lw=3.0)})),
                                    _families=[], END_NAMES=True, MOST_NAMES=6, open_view=lambda: 'T',
                                    cursor=types.SimpleNamespace(attach=lambda axes: None, detach=lambda: None))
        tab.new_look = lambda: tab._view['look'] == 'new'
        tab._shown = lambda: [(ax, 'Plot')]
        tab.curve_key = lambda plot, line: COM.ResultTab.curve_key(tab, plot, line)
        COM.ResultTab._decorate(tab)
        return ax, line, tab
    ax, line, _ = stand_in('classic')
    check_true(G, 'Classic: colours, legend and line styles stay as the tab drew them', to_hex(line.get_color()) == '#1f77b4'
               and ax.get_legend() is not None and line.get_linestyle() == '-', to_hex(line.get_color()), 'exact', 'GUI_Common.ResultTab._decorate')
    ax, line, tab = stand_in('new')
    check_true(G, 'New look: the palette, the user\'s line style, names at the ends instead of the legend',
               to_hex(line.get_color()) == STY.PALETTE[0] and line.get_linestyle() == ':' and line.get_linewidth() == 3.0
               and ax.get_legend() is None and len(tab._named) == 2, '%s, %s' % (to_hex(line.get_color()), line.get_linestyle()), 'exact',
               'GUI_Common.ResultTab._decorate')

    # values to try: the fields, the Ducted fans tab, Apply
    f = COL.Field('rpm', 'Fan speed', 'rpm', 1000.0, 300000.0)
    s = COL.Field('V', 'Speed', 'm/s', 0.0, 400.0, kind='setting', blank='the flight condition')
    refused = []
    for field, text in ((f, ''), (f, 'x'), (f, '500')):
        try:
            field.read(text)
        except ValueError as err:
            refused.append(str(err))
    check_true(G, 'A field reads "24000" and "24000,5" (a decimal comma); refuses empty, not a number, out of range; a setting '
                  'may be empty',
               f.read('24000') == 24000.0 and f.read('24000,5') == 24000.5 and s.read(' ') is None and len(refused) == 3,
               '; '.join(refused), 'exact', 'GUI_Column.Field.read')
    jet = Main.template('edf_jet')
    an = dict(flight=dict(Main.FLIGHT), rotor=dict(Main.ROTOR))
    before = json.dumps(jet, sort_keys=True, default=str)
    fan_tab = types.SimpleNamespace(group=types.SimpleNamespace(get=lambda: 'fan'), context=lambda: (jet, an))
    fan_tab._fan = lambda: GUI_Fans.FanTab._fan(fan_tab)
    tried = GUI_Fans.FanTab.whatif_compute(fan_tab, dict(rpm=24000.0, phi=0.7, psi=0.4, D=0.09, V=25.0))
    hand = Main.run_fans(dict(jet, fans={'fan': dict(jet['fans']['fan'], rpm=24000.0)}), dict(Main.FLIGHT, V=25.0),
                         rotor_settings=dict(Main.ROTOR, climb=25.0))
    check(G, 'Ducted fans, values tried: the thrust of the fan at 24 000 rpm and 25 m/s', tried['fans']['fan']['point']['T'],
          hand['fans']['fan']['point']['T'], 1e-12, 'exact', 'Main.run_fans of the changed design', 'N')
    changes = GUI_Fans.FanTab.whatif_changes(fan_tab, dict(rpm=24000.0, phi=0.7, psi=0.4, D=0.09, V=25.0))
    applied = COM.put_values(jet, changes)
    check_true(G, '...: the design is left alone; Apply puts the fan values in, not the speed of the point',
               json.dumps(jet, sort_keys=True, default=str) == before and applied['fans']['fan']['rpm'] == 24000.0
               and sorted(k[-1] for k in changes) == ['D', 'phi', 'psi', 'rpm'], ', '.join('/'.join(k) for k in changes), 'exact',
               'GUI_Fans.FanTab.whatif_changes, GUI_Common.put_values')
    keep = types.SimpleNamespace(_settings={})
    COM.ResultTab.set_whatif_settings(keep, {'V': 25, 'bad': 'x', 'flag': True})
    data = dict(analysis=dict(GUI_Design.DEFAULT_ANALYSIS, results={'Ducted fans': {'V': 25.0}}))
    GUI_Design.analysis_groups(data['analysis'])
    check_true(G, 'The settings of values to try: numbers and names (of a choice), not a flag; a design file with them still loads',
               COM.ResultTab.whatif_settings(keep) == {'V': 25.0, 'bad': 'x'}, str(COM.ResultTab.whatif_settings(keep)), 'exact',
               'GUI_Common.ResultTab.set_whatif_settings, GUI_Design.analysis_groups')


# ------------------------------------------------------------------------------
# The Results tab, phase 2 of Docs/Results_Redesign_Plan.md: the Ducted fans tab
# ------------------------------------------------------------------------------
def results_fans_checks():
    '''the fan at a battery power, the curves of the tab, the mission's points per group, the cursor's table'''
    G = 'Results tab: Ducted fans (redesign phase 2)'
    import csv
    import tempfile
    import types
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    import GUI_Column as COL
    import GUI_Common as COM
    import GUI_Cursor as CUR
    import GUI_Fans
    import GUI_PlotLayout as LAY
    import GUI_View as VW
    from matplotlib.gridspec import GridSpec

    fan = dict(Main.FAN)
    _, _, rho, mu, a = AE.ISA(500.0)

    # the fan at a shaft power
    p = EDF.at_power(fan, 800.0, 20.0, rho, a)
    check(G, 'At a shaft power of 800 W: the rpm found takes 800 W', EDF.point(fan, 20.0, rho, a, rpm=p['rpm'])['Ps'], 800.0,
          1e-9, 'exact', 'EDF.at_power (Brent on the rpm)', 'W')
    own = EDF.point(fan, 20.0, rho, a)
    check(G, '...: the shaft power at the typed rpm gives the typed rpm back', EDF.at_power(fan, own['Ps'], 20.0, rho, a)['rpm'],
          fan['rpm'], 1e-9, 'exact', 'EDF.at_power, EDF.point', 'rpm')
    limited = dict(fan, P_max=600.0)
    capped, free = EDF.at_power(limited, 900.0, 20.0, rho, a), EDF.at_power(limited, 900.0, 20.0, rho, a, cap=False)
    check_true(G, '...: above P_max: at most full throttle (cap), or the point at the power, marked over',
               capped['over'] and abs(capped['Ps'] - 600.0) < 1e-6 and free['over'] and abs(free['Ps'] - 900.0) < 1e-6,
               'capped %.3f W, free %.3f W' % (capped['Ps'], free['Ps']), 'exact', 'EDF.at_power')
    fast = 1.1 * EDF.sweep(fan, rho, a, n=3)['V_zero']
    try:
        EDF.at_power(fan, 1.0, fast, rho, a)
        refused = 'not refused'
    except ValueError as err:
        refused = str(err)
    check_true(G, '...: 1 W above the speed of no thrust is refused (too fast for the power)', refused != 'not refused',
               refused, 'exact', 'EDF.rpm_for')

    # the curves of one fan
    eta = Main.MISSION['eta_motor'] * Main.MISSION['eta_esc']
    V = np.linspace(0.0, 60.0, 13)
    curve = EDF.power_curves(fan, [900.0], V, rho, a, eta)[0]
    k = 6
    hand = EDF.point(fan, V[k], rho, a, rpm=curve['rpm'][k])
    check(G, 'Battery power 900 W: the shaft power is η 900 W', curve['Ps'][k], eta * 900.0, 1e-9, 'exact',
          'FanCurves.power_curves: P_s = η P', 'W')
    check(G, '...: T V / battery power by hand', curve['overall'][k], hand['T'] * V[k] / 900.0, 1e-9, 'exact',
          'EDF.point at the rpm of the curve', '')
    thrusts = EDF.thrust_curves(fan, [12.0], V, rho, a)[0]
    inside = [i for i in range(len(V)) if not thrusts['over'][i]]
    check_true(G, 'Thrust 12 N: the rpm of the curve is that of EDF.trim at every speed below full throttle',
               inside and max(abs(thrusts['rpm'][i] - EDF.trim(fan, 12.0, V[i], rho, a)['rpm']) for i in inside) < 1e-6 * fan['rpm'],
               '%d speeds' % len(inside), 'exact', 'FanCurves.thrust_curves, EDF.trim')
    st = EDF.static(fan, rho, a, n=41)
    check(G, 'At rest: the thrust at half the rpm is a quarter (T ~ rpm²)', st['T'][20], st['T'][40] / 4.0, 1e-9, 'exact',
          'phi, psi fixed at rest: T = mdot (Ve - 0), mdot and Ve ~ U', 'N')
    check(G, '...: the shaft power at half the rpm is an eighth (P_s ~ rpm³)', st['Ps'][20], st['Ps'][40] / 8.0, 1e-9, 'exact',
          'P_s = mdot psi U²', 'W')
    rest = EDF.point(fan, 0.0, rho, a)
    check_true(G, '...: FM_e and FM_o the same at every rpm, those of EDF.point at rest',
               np.max(np.abs(st['FMe'][1:] - rest['FMe'])) < 1e-9 and np.max(np.abs(st['FMo'][1:] - rest['FMo'])) < 1e-9,
               'FM_e %.6f, FM_o %.6f' % (st['FMe'][-1], st['FMo'][-1]), 'exact', 'FanCurves.static')
    tip = EDF.tip_mach(fan, a)
    check(G, 'Tip Mach number 0.7 at the rpm found: π/30 rpm R / a', tip['rpm_limit'] * np.pi / 30.0 * 0.5 * fan['D'] / a,
          EDF.M_TIP, 1e-12, 'exact', 'FanCurves.tip_mach', '')
    check(G, 'Duct drag at 30 m/s: ½ ρ V² f', EDF.duct_drag(fan, [30.0], rho, mu, a)[0],
          0.5 * rho * 30.0 ** 2 * EDF.duct_area(fan, 30.0, rho, mu, a), 1e-12, 'exact', 'FanCurves.duct_drag', 'N')
    powers = EDF.default_powers(fan, rho, a, eta)
    check(G, 'The battery powers at first: the last that of full throttle at rest', powers[-1],
          EDF.full(fan, 0.0, rho, a)['Ps'] / eta, 1e-12, 'exact', 'FanCurves.default_powers', 'W')

    # in the results of run_fans: the mission's efficiencies, the settings
    jet = Main.template('edf_jet')
    res = Main.run_fans(jet, Main.FLIGHT, dict(powers=[1500.0, 500.0]), mission=dict(Main.MISSION, eta_motor=0.8))
    C = res['fans']['fan']['curves']
    check_true(G, 'Main.run_fans: η from the mission\'s motor and ESC; the battery powers given, in rising order',
               abs(res['eta'] - 0.8 * Main.MISSION['eta_esc']) < 1e-15 and [q['P'] for q in C['powers']] == [500.0, 1500.0],
               'η %.4f, powers %s W' % (res['eta'], [q['P'] for q in C['powers']]), 'exact', 'Main.run_fans, EDF.curves')
    refused = []
    for settings in (dict(powers=[0.0]), dict(eta=1.2), dict(V_max=-1.0)):
        try:
            Main.run_fans(jet, Main.FLIGHT, settings)
        except ValueError as err:
            refused.append(str(err))
    check_true(G, '...: a battery power of 0, η above 1 and a negative last speed are refused', len(refused) == 3,
               '; '.join(refused), 'exact', 'Main.run_fans')

    # the mission keeps the operating point of every group per segment
    m = Main.run_mission(jet, dict(Main.MISSION, segments=Main.template_mission('edf_jet')))
    cruise = [s for s in m['segments'] if s['kind'] == 'cruise'][0]
    pt = cruise['points'][0]
    _, _, rho_c, _, a_c = AE.ISA(cruise['h0'])
    check(G, 'EDF jet cruise: the point of the fans times their number is the thrust of the segment', pt['count'] * pt['T'],
          cruise['T_prop'], 1e-9, 'exact', 'MissionPlanner.OperatingPoint', 'N')
    check(G, '...: its rpm is that of EDF.trim for the thrust of one fan', pt['rpm'],
          EDF.trim(jet['fans']['fan'], cruise['T_prop'] / pt['count'], cruise['V'], rho_c, a_c)['rpm'], 1e-9, 'exact',
          'EDF.trim', 'rpm')
    lc = Main.template('lift_cruise')
    w = Main.run_weight(lc)
    hover = Main.run_mission(lc, Main.MISSION, weight=w)['segments'][0]
    lift = hover['points'][0]
    check(G, 'Lift-cruise hover: the lift rotors\' points carry the weight', lift['count'] * lift['T'], w['W'] * MP.G, 1e-3,
          'cross', 'MissionPlanner.OperatingPoint (rotor trim to 1e-4)', 'N')
    with tempfile.TemporaryDirectory() as folder:
        Main.export_csv(dict(mission=m), folder, stamp=False)
        found = [f for f in os.listdir(folder) if f.startswith('mission_operating_points')]
        rows = list(csv.DictReader(open(os.path.join(folder, found[0]), encoding='utf-8-sig'))) if found else []
    check_true(G, 'The CSV export writes the points: one row per group and segment',
               len(rows) == sum(len(s['points']) for s in m['segments']) and rows and rows[0]['group'] == 'fan',
               '%d rows' % len(rows), 'exact', 'Main.export_csv (mission_operating_points)')

    # the tab: the cursor's table against the plots, the design's families for other fan values
    an = dict(flight=dict(Main.FLIGHT), rotor=dict(Main.ROTOR), mission=dict(Main.MISSION))
    design = Main.run_fans(jet, an['flight'], rotor_settings=an['rotor'], mission=an['mission'])
    tab = types.SimpleNamespace(group=types.SimpleNamespace(get=lambda: 'fan'), context=lambda: (jet, an), result=design,
                                tried=None, showing=lambda: design, whatif_values=lambda: {}, family=lambda *a, **k: None,
                                _dress=GUI_Fans.FanTab._dress)
    tab._fan = lambda: GUI_Fans.FanTab._fan(tab)
    fig = Figure(figsize=(6.0, 4.0))
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(1, 1, 1)
    GUI_Fans.FanTab._thrust(tab, ax, 'fan', design['fans']['fan'], None)
    x = 23.7
    rows = GUI_Fans.FanTab._cursor_rows(tab, GUI_Fans.SPEED, x)[1]
    P = design['fans']['fan']['curves']['powers'][1]
    drawn = [line for line in ax.get_lines() if line.get_label().lstrip('_') == GUI_Fans.kw(P['P'])]
    y = [CUR.value_at(line, x) for line in drawn]
    y = [v for v in y if np.isfinite(v)]
    row = [r for r in rows if r[0] == GUI_Fans.kw(P['P']) + ' battery'][0]
    check_true(G, 'The cursor\'s table: the thrust at %g m/s of a battery power is that of its curve' % x,
               y and abs(float(row[1]) - y[0]) <= 0.005, 'table %s N, curve %.4f N' % (row[1], y[0] if y else float('nan')), 'exact',
               'GUI_Fans.FanTab._cursor_rows, GUI_Cursor.value_at')
    tried = GUI_Fans.FanTab.whatif_compute(tab, dict(rpm=26000.0, powers=None, thrusts=None))
    check_true(G, 'Values tried with blank battery powers and thrusts: those of the design\'s curves',
               [q['P'] for q in tried['fans']['fan']['curves']['powers']] == [q['P'] for q in design['fans']['fan']['curves']['powers']]
               and [t['T'] for t in tried['fans']['fan']['curves']['thrusts']] == [t['T'] for t in design['fans']['fan']['curves']['thrusts']],
               ', '.join('%.4g' % q['P'] for q in tried['fans']['fan']['curves']['powers']), 'exact', 'GUI_Fans.FanTab.whatif_compute')

    # the column's lists, the settings with lists, the plots hidden at first, the layout of many plots
    many = COL.Field('powers', 'Battery powers', 'kW', 1e-3, 1e4, kind='setting', blank='default', many=True)
    refused = []
    for text in ('1, 2, x', '1 ' * 13, '0'):
        try:
            many.read(text)
        except ValueError as err:
            refused.append(str(err))
    check_true(G, 'A list field reads "0.5, 1; 1.5 2"; refuses a word, 13 numbers and one out of range',
               many.read('0.5, 1; 1.5 2') == (0.5, 1.0, 1.5, 2.0) and COL.show_number((0.5, 1.0)) == '0.5, 1' and len(refused) == 3,
               '; '.join(refused), 'exact', 'GUI_Column.Field.read, show_number')
    keep = types.SimpleNamespace(_settings={})
    COM.ResultTab.set_whatif_settings(keep, {'powers': [0.5, 1], 'V': 20, 'odd': [1, 'x']})
    check_true(G, 'Settings with a list go to the design file and come back', COM.ResultTab.whatif_settings(keep)
               == {'powers': [0.5, 1.0], 'V': 20.0}, str(COM.ResultTab.whatif_settings(keep)), 'exact',
               'GUI_Common.ResultTab.set_whatif_settings, whatif_settings')
    first = types.SimpleNamespace(_off={}, open_view=lambda: 'Ducted fans', DEFAULT_OFF=GUI_Fans.FanTab.DEFAULT_OFF)
    shown = types.SimpleNamespace(_off=VW.complete(dict(plots={'Ducted fans': []}))['plots'], open_view=lambda: 'Ducted fans',
                                  DEFAULT_OFF=GUI_Fans.FanTab.DEFAULT_OFF)
    check_true(G, 'Six plots hidden at first; "Show all" (an empty list, kept by the view) shows the twelve',
               COM.ResultTab.hidden_plots(first) == list(GUI_Fans.FanTab.DEFAULT_OFF) and len(GUI_Fans.FanTab.DEFAULT_OFF) == 6
               and COM.ResultTab.hidden_plots(shown) == [] and len(GUI_Fans.PLOTS) == 12,
               '%d hidden at first' % len(GUI_Fans.FanTab.DEFAULT_OFF), 'exact', 'GUI_Common.ResultTab.hidden_plots, GUI_View.complete')
    fig = Figure()
    grid = GridSpec(3, 4, figure=fig)
    made = [grid[i // 4, i % 4] for i in range(12)]
    counts = {}
    for n in (5, 9, 10):
        places = LAY.fit(made[:1] + made[2:n + 1], fig)   # (the second plot hidden: gaps stay)
        counts[n] = [sum(1 for s in places if s.get_gridspec() is g) for g in dict.fromkeys(s.get_gridspec() for s in places)]
    check_true(G, 'Plots left after hiding: rows of at most four from nine on (5: 3 + 2 as before)',
               counts == {5: [3, 2], 9: [3, 3, 3], 10: [4, 3, 3]}, str(counts), 'exact', 'GUI_PlotLayout.fit')


# ------------------------------------------------------------------------------
# The Results tab, phase 3 of Docs/Results_Redesign_Plan.md: Mission, Performance, Rotors, Stability
# ------------------------------------------------------------------------------
def results_tabs_checks():
    '''the values to try of the four tabs against the analyses they call, the shared pieces of phase 3'''
    G = 'Results tab: Mission, Performance, Rotors, Stability (redesign phase 3)'
    import types
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    import Inertia as INR
    import GUI_Column as COL
    import GUI_Common as COM
    import GUI_Cursor as CUR
    import GUI_Design
    import GUI_Mission as MIS
    import GUI_Performance as PER
    import GUI_Rotors as ROT
    import GUI_Stability as STA

    # the shared pieces: a drop-down field, settings compared with the design, Apply into the analysis settings
    model = COL.Field('model', 'Rotor model', '', 0.0, 0.0, kind='setting', choices={'bemt': 'BEMT', 'momentum': 'Momentum'},
                      blank='the design', compare=True)
    refused = []
    try:
        model.read('Vortex')
    except ValueError as err:
        refused.append(str(err))
    keep = types.SimpleNamespace(_settings={})
    COM.ResultTab.set_whatif_settings(keep, {'model': 'momentum'})
    check_true(G, 'A drop-down field reads a choice by its name, empty as None, shows the name, refuses another; the choice is kept '
                  'in the design file',
               model.read('Momentum') == 'momentum' and model.read('') is None and model.show('bemt') == 'BEMT' and len(refused) == 1
               and COM.ResultTab.whatif_settings(keep) == {'model': 'momentum'},
               '; '.join(refused), 'exact', 'GUI_Column.Field.read, show; GUI_Common.ResultTab.set_whatif_settings')
    check_true(G, 'A value of the design is compared with the design; a setting only when it says so',
               COL.Field('V', 'V', 'm/s', 0, 1).compare and not COL.Field('p', 'p', 'kW', 0, 1, kind='setting').compare and model.compare,
               'design, setting, setting with compare', 'exact', 'GUI_Column.Field')
    plane, other = COM.split_changes({('rotors', 'lift', 'rpm'): 4000.0, ('analysis', 'mission', 'P_aux'): 50.0,
                                      ('analysis', 'flight', 'V'): 20.0})
    check_true(G, 'Apply: the changes of the design and of the analysis settings apart',
               plane == {('rotors', 'lift', 'rpm'): 4000.0} and other == {('mission', 'P_aux'): 50.0, ('flight', 'V'): 20.0}
               and GUI_Design.DesignPanel.ANALYSIS_GROUPS == ('flight', 'rotor', 'sim', 'wake', 'mission', 'stability', 'hover',
                                                              'forward', 'performance'),
               str(other), 'exact', 'GUI_Common.split_changes, GUI_Design.DesignPanel.ANALYSIS_GROUPS')

    # the cursor's choice of the x quantity
    fig = Figure(figsize=(8.0, 4.0))
    FigureCanvasAgg(fig)
    p, q, r = fig.subplots(1, 3)
    x = np.linspace(0.0, 10.0, 11)
    for ax, label in ((p, 'θ0 [deg]'), (q, 'θ0 [deg]'), (r, 'r [m]')):
        ax.plot(x, x ** 2)
        ax.set_xlabel(label)
    axes = [(p, 'T'), (q, 'P'), (r, 'alpha')]
    check_true(G, 'The cursor: the quantities along x, that of most plots first; another can be chosen',
               CUR.labels(axes) == ['θ0 [deg]', 'r [m]'] and [n for _, n in CUR.group(axes)] == ['T', 'P']
               and [n for _, n in CUR.group(axes, 'r [m]')] == ['alpha'] and [n for _, n in CUR.group(axes, 'nothing')] == ['T', 'P'],
               ', '.join(CUR.labels(axes)), 'exact', 'GUI_Cursor.labels, group')

    # a slow tab: values wait for Recalculate
    calls, notes = [], []
    field = COL.Field('cg', 'CG', 'm', -10.0, 10.0, kind='setting', blank='design', compare=True)
    column = types.SimpleNamespace(texts=lambda: {'cg': '1.3'}, live=types.SimpleNamespace(get=lambda: False),
                                   reference=types.SimpleNamespace(get=lambda: True), tell=lambda text, colour='': notes.append(text),
                                   buttons=lambda a, b: None, _job=None)
    slow = types.SimpleNamespace(column=column, _settings={}, tried=None, filled=False, whatif_fields=lambda: [field],
                                 whatif_design=lambda: {'cg': None}, whatif_compute=lambda v: calls.append(v) or {'ok': True})
    COM.ResultTab._read_values(slow)
    waited = list(calls)
    COM.ResultTab._read_values(slow, force=True)
    check_true(G, 'A slow tab works the values out on Recalculate only, and draws the design behind a CG tried',
               not waited and len(calls) == 1 and slow.tried == {'ok': True} and slow._differs and 'Recalculate' in notes[0],
               notes[0], 'exact', 'GUI_Common.ResultTab._read_values')

    # Mission: the settings with the values tried, the state at a time, the tab against run_mission
    lc = Main.template('lift_cruise')
    an = dict(flight=dict(Main.FLIGHT), rotor=dict(Main.ROTOR), wake=dict(Main.WAKE), stability=dict(Main.STABILITY),
              hover=dict(Main.HOVER), forward=dict(Main.TRANSITION), performance=dict(Main.PERFORMANCE),
              mission=dict(Main.MISSION, segments=Main.template_mission('lift_cruise')))
    before = [dict(s) for s in an['mission']['segments']]
    tried = MIS.mission_settings(an['mission'], dict(e_spec=250.0, V_cruise=21.0, h_cruise=200.0))
    segs = tried['segments']
    top = max(s['h'] for s in before if s['kind'] in ('climb', 'vclimb') and s.get('h') is not None)
    check_true(G, 'Mission: one speed for every cruise and loiter, the climbs that end highest end at the cruise altitude',
               tried['e_spec'] == 250.0 and all(s['V'] == 21.0 for s in segs if s['kind'] in ('cruise', 'loiter'))
               and all((s['h'] == 200.0) == (o['kind'] in ('climb', 'vclimb') and o.get('h') == top)
                       for s, o in zip(segs, before) if s.get('h') is not None)
               and an['mission']['segments'] == before, 'top climb %g m, the settings given left as they were' % top, 'exact',
               'GUI_Mission.mission_settings')
    tab = types.SimpleNamespace(context=lambda: (lc, an))
    tab._run = lambda: MIS.MissionTab._run(tab)
    flown = MIS.MissionTab.whatif_compute(tab, dict(e_spec=250.0, P_aux=60.0, V_cruise=None, h_cruise=None))
    hand = Main.run_mission(lc, dict(an['mission'], e_spec=250.0, P_aux=60.0), weight=Main.run_weight(lc), transition=an['forward'])
    check(G, 'Mission tab, values tried: the energy used is that of run_mission with those settings', flown['E_used'], hand['E_used'],
          1e-12, 'exact', 'GUI_Mission.MissionTab.whatif_compute, Main.run_mission', 'Wh')
    s = hand['segments'][4]
    mid = MIS.state_at(hand, 0.5 * (s['t0'] + s['t1']) / 60.0)
    check_true(G, 'Mission cursor: halfway through a segment, its altitude and charge halfway',
               mid['segment'] == 5 and abs(mid['h'] - 0.5 * (s['h0'] + s['h1'])) < 1e-9 and abs(mid['soc'] - 0.5 * (s['soc0'] + s['soc1'])) < 1e-12,
               'segment %d, h %.3f m' % (mid['segment'], mid['h']), 'exact', 'GUI_Mission.state_at')
    changes = MIS.MissionTab.whatif_changes(tab, dict(e_spec=250.0, P_aux=60.0, V_cruise=21.0, h_cruise=None, battery_mass=None,
                                                      reserve=0.2, eta_motor=0.9, eta_esc=0.97))
    check_true(G, '...: Apply puts the battery and powertrain into Mission, not the speed and altitude of the tab',
               all(k[:2] == ('analysis', 'mission') for k in changes) and ('analysis', 'mission', 'V_cruise') not in changes
               and len(changes) == 6, ', '.join(k[2] for k in changes), 'exact', 'GUI_Mission.MissionTab.whatif_changes')

    # Performance: the mass and the drag tried, against run_performance
    weight = Main.run_weight(lc)
    perf = types.SimpleNamespace(context=lambda: (lc, an), result={'ok': True})
    perf._run = lambda: PER.PerformanceTab._run(perf)
    got = PER.PerformanceTab.whatif_compute(perf, dict(h=None, h_runway=0.0, mu_roll=0.04, f_extra=0.05, mass=1.1 * weight['W']))
    hand = Main.run_performance(lc, an['flight'], an['performance'], weight=dict(weight, W=1.1 * weight['W']),
                                mission=dict(an['mission'], f_extra=0.05), rotor_settings=an['rotor'])
    check(G, 'Performance tab, values tried: the stall speed of run_performance at 1.1 times the mass and the drag tried',
          got['level']['limits']['V_stall'], hand['level']['limits']['V_stall'], 1e-12, 'exact',
          'GUI_Performance.PerformanceTab.whatif_compute, Main.run_performance', 'm/s')
    props = [n for n, g in lc['rotors'].items() if g['include'] and g['role'] == 'propulsion']
    changes = PER.PerformanceTab.whatif_changes(perf, dict(h=500.0, h_runway=0.0, mu_roll=0.05, f_extra=0.03, P_max=900.0, mass=None))
    check_true(G, '...: Apply puts the settings into Performance and Mission, the largest power into every propeller group',
               changes.get(('analysis', 'performance', 'mu_roll')) == 0.05 and changes.get(('analysis', 'mission', 'f_extra')) == 0.03
               and all(changes.get(('rotors', n, 'P_max')) == 900.0 for n in props) and not any(k[-1] == 'mass' for k in changes),
               ', '.join('/'.join(k[1:]) for k in changes), 'exact', 'GUI_Performance.PerformanceTab.whatif_changes')

    # Rotors: the speed tried, against run_rotor
    rot = types.SimpleNamespace(context=lambda: (lc, an), rotor=types.SimpleNamespace(get=lambda: 'prop'))
    ac2, flight2, rotor2 = ROT.rotor_values(rot, dict(rpm=5500.0, theta=30.0, V=22.0, model=None))
    got = Main.run_rotor(ac2, flight2, rotor2, weight=Main.run_weight(ac2))['rotors']['prop']['op']['T']
    ac3 = dict(lc, rotors=dict(lc['rotors'], prop=dict(lc['rotors']['prop'], rpm=5500.0, theta=30.0)))
    hand = Main.run_rotor(ac3, dict(an['flight'], V=22.0), an['rotor'], weight=Main.run_weight(ac3))['rotors']['prop']['op']['T']
    check(G, 'Rotors tab, values tried: the propeller thrust at 5500 rpm, 30 deg and 22 m/s', got, hand, 1e-12, 'exact',
          'GUI_Rotors.rotor_values, Main.run_rotor', 'N')
    changes = ROT.rotor_changes(rot, dict(rpm=5500.0, theta=30.0, V=22.0, model='momentum'))
    check_true(G, '...: Apply puts speed and collective into the group, the flight speed into Flight, not the model',
               changes == {('rotors', 'prop', 'rpm'): 5500.0, ('rotors', 'prop', 'theta'): 30.0, ('analysis', 'flight', 'V'): 22.0},
               str(changes), 'exact', 'GUI_Rotors.rotor_changes')

    # Stability: the CG moved, and the tab against run_stability
    moved = Main.with_cg(lc, weight, weight['CG'][0] + 0.05)
    I = INR.Inertia(lc, GEO.transforms(Main.upgrade(lc)), dict(W=weight['W'], CG=moved['CG'], rows=weight['rows']))
    check_true(G, 'Main.with_cg: the CG along x moved, the mass and y, z kept, the inertia about the new CG',
               abs(moved['CG'][0] - weight['CG'][0] - 0.05) < 1e-12 and moved['W'] == weight['W']
               and np.allclose(moved['CG'][1:], weight['CG'][1:]) and abs(moved['inertia']['Iyy'] - I['Iyy']) < 1e-12
               and Main.with_cg(lc, weight) is weight, 'Iyy %.4f kg m^2' % moved['inertia']['Iyy'], 'exact', 'Main.with_cg')
    sta = types.SimpleNamespace(context=lambda: (lc, an), condition=types.SimpleNamespace(get=lambda: 'wing'))
    sta._run = lambda: STA.StabilityTab._run(sta)
    got = STA.StabilityTab.whatif_compute(sta, dict(cg=weight['CG'][0] + 0.05, V=an['flight']['V'], h=an['flight']['h']))
    rotor = Main.run_rotor(lc, an['flight'], an['rotor'], weight=moved)
    hand = Main.run_stability(lc, an['flight'], an['stability'], weight=moved, aero=Main.run_aero(lc, an['flight']),
                              wake=Main.run_wake(lc, an['flight'], an['wake'], rotor=rotor))
    check(G, 'Stability tab, wing-borne, CG tried 5 cm aft: the static margin of run_stability', got['result']['static']['SM'],
          hand['static']['SM'], 1e-12, 'exact', 'GUI_Stability.StabilityTab.whatif_compute, Main.run_stability', '')


# ------------------------------------------------------------------------------
# The Results tab, phase 4 of Docs/Results_Redesign_Plan.md: Aerodynamics, Weight & CG, Multicopter, Design mode
# ------------------------------------------------------------------------------
def results_rest_checks():
    '''the values to try of the last tabs against the analyses they call, the placeholder tab, the Design mode chart'''
    G = 'Results tab: Aerodynamics, Weight, Multicopter, Design mode (redesign phase 4)'
    import types
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    import GUI_Aero as AER
    import GUI_Common as COM
    import GUI_CurveNames as NAMES
    import GUI_Multicopter as MUL
    import GUI_Placeholder as PLA
    import GUI_Sizing as SIZ
    import GUI_Weight as WEI

    lc = Main.template('lift_cruise')
    an = dict(flight=dict(Main.FLIGHT), rotor=dict(Main.ROTOR), mission=dict(Main.MISSION))
    wing = [n for n, s in lc['surfaces'].items() if s['role'] == 'wing'][0]

    # Aerodynamics: the planform, the speed and the model tried, against run_aero
    tab = types.SimpleNamespace(context=lambda: (lc, an), surface=types.SimpleNamespace(get=lambda: wing))
    tab._run = lambda: AER.AeroTab._run(tab)
    values = dict(V=25.0, h=300.0, method='vlm', span=1.2, c_root=0.6, taper=0.5, sweep=5.0)
    got = AER.AeroTab.whatif_compute(tab, values)['surfaces'][wing]
    by_hand = dict(lc, surfaces=dict(lc['surfaces'], **{wing: dict(lc['surfaces'][wing], span=1.2, c_root=0.6, c_tip=0.3, sweep=5.0)}))
    hand = Main.run_aero(by_hand, dict(Main.FLIGHT, V=25.0, h=300.0), method='vlm')['surfaces'][wing]
    check(G, 'Aerodynamics tab, values tried: the lift slope of the wing changed by hand, with the vortex lattice',
          got['CL_alpha'], hand['CL_alpha'], 1e-12, 'exact', 'GUI_Aero.AeroTab.whatif_compute, Main.run_aero', '/rad')
    changes = AER.AeroTab.whatif_changes(tab, values)
    check_true(G, '...: Apply puts the taper in as the tip chord, the speed and altitude into Flight, not the model',
               changes[('surfaces', wing, 'c_tip')] == 0.3 and changes[('analysis', 'flight', 'V')] == 25.0
               and not any(k[-1] == 'method' for k in changes), ', '.join('/'.join(k[1:]) for k in changes), 'exact',
               'GUI_Aero.AeroTab.whatif_changes')

    # Weight & CG: a point mass moved and made heavier
    weight = Main.run_weight(lc)
    i = [pm[0] for pm in lc['point_masses']].index('battery')
    old = lc['point_masses'][i]
    rows = WEI.point_mass_values(lc, {'m%d' % i: old[1] + 0.6, 'x%d' % i: old[2][0] + 0.25})
    got = Main.run_weight(dict(lc, point_masses=rows))
    W = weight['W'] + 0.6
    x_hand = (weight['W'] * weight['CG'][0] - old[1] * old[2][0] + (old[1] + 0.6) * (old[2][0] + 0.25)) / W
    check(G, 'Weight & CG tab, the battery 0.6 kg heavier and 0.25 m aft: the CG by the moments', got['CG'][0], x_hand, 1e-12,
          'exact', 'GUI_Weight.point_mass_values, Main.run_weight', 'm')
    wtab = types.SimpleNamespace(context=lambda: (lc, an))
    wtab._run = lambda: WEI.WeightTab._run(wtab)
    changes = WEI.WeightTab.whatif_changes(wtab, {'m%d' % i: old[1] + 0.6, 'x%d' % i: old[2][0]})
    applied = COM.put_values(lc, changes)
    check_true(G, '...: Apply puts in the row that changed, and only it', list(changes) == [('point_masses', i)]
               and applied['point_masses'][i][1] == old[1] + 0.6 and applied['point_masses'][i][0] == 'battery',
               str(changes), 'exact', 'GUI_Weight.WeightTab.whatif_changes, GUI_Common.put_values')

    # Multicopter: thinner arms, against run_frame
    quad = Main.template('quadcopter')
    mtab = types.SimpleNamespace(context=lambda: (quad, an))
    mtab._run = lambda: MUL.MulticopterTab._run(mtab)
    got = MUL.MulticopterTab.whatif_compute(mtab, dict(arm_length=quad['frame']['arm_length'], arm_d=0.024, arm_t=0.0012,
                                                       safety=quad['frame']['safety']))
    thin = dict(quad, frame=dict(quad['frame'], arm_d=0.024, arm_t=0.0012))
    w = Main.run_weight(thin)
    hand = Main.run_frame(thin, w, Main.run_rotor(thin, an['flight'], an['rotor'], weight=w), an['flight'])
    check(G, 'Multicopter tab, arms of 24 mm and 1.2 mm: the bending stress of arm 1 of run_frame',
          got['frame']['arms'][0]['sigma_ult'], hand['frame']['arms'][0]['sigma_ult'], 1e-12, 'exact',
          'GUI_Multicopter.MulticopterTab.whatif_compute, Main.run_frame', 'Pa')
    try:
        MUL.MulticopterTab.whatif_compute(mtab, dict(arm_d=0.02, arm_t=0.01))
        refused = 'not refused'
    except ValueError as err:
        refused = str(err)
    check_true(G, '...: a wall half the diameter thick is refused; a design without a frame offers no values',
               refused != 'not refused' and MUL.MulticopterTab.whatif_fields(types.SimpleNamespace(
                   _run=lambda: MUL.MulticopterTab._run(types.SimpleNamespace(context=lambda: (lc, an))))) == [],
               refused, 'exact', 'GUI_Multicopter.MulticopterTab')

    # the placeholder tab and the chart of the Design mode, on figures off the screen
    fig = Figure(figsize=(6.0, 4.0))
    FigureCanvasAgg(fig)
    holder = types.SimpleNamespace(fig=fig, TITLE='AeroElasticity', note='Aeroelastic analysis.', module='AeroElasticity.py',
                                   clear_figure=fig.clear, draw=lambda: None)
    PLA.PlaceholderTab.redraw(holder)
    texts = [t.get_text() for t in fig.axes[0].texts]
    check_true(G, 'The AeroElasticity placeholder draws its title and note in the plot area',
               texts[:2] == ['AeroElasticity', 'Aeroelastic analysis.'] and PLA.PLACEHOLDERS[0][0] == 'AeroElasticity',
               ' | '.join(texts), 'exact', 'GUI_Placeholder.PlaceholderTab.redraw')
    chart = Main.run_sizing(lc, dict(Main.SIZING, V_cruise=22.0, roc=2.5, V_stall=14.0), Main.PERFORMANCE, mission=an['mission'],
                            rotor_settings=an['rotor'])
    fig = Figure(figsize=(6.0, 4.5), layout='constrained')
    FigureCanvasAgg(fig)
    ax = SIZ.draw_chart(fig, chart)
    below = [t.get_text() for t in fig.legends[0].get_texts()]
    ax.legend()
    named = sorted(t.get_text() for t in NAMES.name_ends(ax, 12))
    check_true(G, 'Design mode chart: the requirement curves carry their names (the legend below as before); named at their ends',
               named == sorted(Main.SZ.REQUIREMENTS[k][0] for k in chart['curves']) and all(n in below for n in named)
               and 'Stall speed (W/S at most)' in below, ', '.join(named), 'exact', 'GUI_Sizing.draw_chart, GUI_CurveNames.name_ends')

    # whole-window pass: a long title at Large text made smaller to fit its plot, a short one left alone
    import GUI_Style as STY
    fig = Figure(figsize=(10.0, 3.0))
    FigureCanvasAgg(fig)
    left, right = fig.subplots(1, 2)
    left.set_title('Energy per segment (total 363 Wh)', fontsize=12.0)
    right.set_title('Power', fontsize=12.0)
    STY.scale_text(fig, 1.3)
    renderer = fig.canvas.get_renderer()
    room, wide = left.get_window_extent(renderer).width, left.title.get_window_extent(renderer).width
    sizes = left.title.get_fontsize(), right.title.get_fontsize()
    check_true(G, 'Text size Large: a title wider than its plot is made smaller until it fits, a short one is 1.3 times its size',
               wide <= room * 1.001 and 0.7 * 15.6 < sizes[0] < 15.6 and abs(sizes[1] - 15.6) < 1e-9,
               'long %.2f pt (%.0f of %.0f px), short %.2f pt' % (sizes[0], wide, room, sizes[1]), 'exact', 'GUI_Style.fit_titles')


# ------------------------------------------------------------------------------
# OpenVSP
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# Parameter sheets (Design/ParameterSheet.py, Stage 1 of Docs/Parameter_Sheet_Plan.md)
# ------------------------------------------------------------------------------
def sheet_checks():
    G = 'Parameter sheets (CSV)'
    import tempfile
    import subprocess
    import AirfoilLibrary as AFL
    import ParameterSheet as PS
    import GUI_Design
    import GUI_Performance
    import GUI_Sizing
    import GUI_Resize
    import GUI_SheetDialog

    def norm(d):
        return json.loads(json.dumps(d))

    def same(data, back):
        '''the design file data (upgraded) and what came back from its sheet'''
        want = dict(Main.upgrade({k: v for k, v in data.items() if k != 'analysis'}))
        if data.get('analysis') is not None:
            want['analysis'] = data['analysis']
        got = dict(back)
        if 'analysis' not in want:
            got.pop('analysis', None)
        return norm(want) == norm(got)

    def analysis_of(name):
        return {k: copy.deepcopy(v) for k, v in dict(GUI_Design.DEFAULT_ANALYSIS, mission=dict(
            Main.MISSION, segments=Main.template_mission(name))).items()}

    with tempfile.TemporaryDirectory() as folder:
        def trip(data, name='sheet.csv'):
            path = os.path.join(folder, name)
            Main.write_sheet(data, path)
            notes = []
            return Main.read_sheet(path, notes), notes

        # every template, with and without the settings
        bad = []
        for name in Main.TEMPLATES:
            for data in (dict(Main.template(name), analysis=analysis_of(name)), Main.template(name)):
                back, notes = trip(norm(data))
                if not same(norm(data), back) or notes:
                    bad.append(name)
        check_true(G, 'Every template, written as a sheet and read back, is the same design', not bad,
                   ', '.join(bad) or '%d templates, with and without the settings' % len(Main.TEMPLATES), 'exact',
                   'Main.write_sheet, Main.read_sheet')

        # a design with everything a sheet has to carry
        a = Main.template('lift_cruise')
        a['fans'] = {'fan': Main.new_component('fans', 'propulsion')}
        a['frame'].update(layout='custom', arms=[(30.0, 0.5), (150.0, 0.6), (270.0, 0.55)])
        a['rotors']['lift']['spin'] = [1, None]
        a['surfaces']['h-tail']['structure'] = dict(Main.STRUCTURE, t=0.0005)
        a['surfaces']['fin']['control'] = None
        a['surfaces']['tail: left'] = copy.deepcopy(a['surfaces']['h-tail'])
        alpha = [float(v) for v in range(-8, 13)]
        polars = [dict(Re=Re, alpha=alpha, Cl=[0.1 * v + 0.2 for v in alpha], Cd=[0.01 + 1e-4 * v * v for v in alpha],
                       Cm=[-0.05] * len(alpha)) for Re in (1e5, 3e5)]
        a['airfoils']['Table foil'] = AFL.Table(polars, 0.12, 0.3, 'polars, "quoted", 5°', dict(shape=dict(kind='naca', code='2412')))
        a['airfoils']['File foil'] = AFL.Table(polars[:1], 0.1, 0.3, '', dict(shape=dict(kind='file', name='mine', points=[
            [1.0, 0.0], [0.5, 0.05], [0.0, 0.0], [0.5, -0.03], [1.0, 0.0]])))
        a['surfaces']['wing']['airfoil_name'] = 'Table foil'
        a['point_masses'].append(('camera, gimbal', 0.3, (0.4, 0.0, -0.1), True))
        a['loading_cases'].append(Main.loading_case('No camera', 'camera, gimbal', present=False))
        a['notes_extra'] = {'who': 'a check', 'n': 3}
        an = analysis_of('lift_cruise')
        an['mission']['segments'] = []
        an['sizing'].update(V_cruise=20.0, to_kind='ground')
        an['resize'].update(SM=0.1)
        an['results'] = {'Mission': {'V': 18.0, 'masses': [1.0, 2.0]}, 'Rotors': {'model': 'uniform', 'one': [5.0]}}
        full = norm(dict(Main.upgrade(a), analysis=an))
        back, notes = trip(full, 'full.csv')
        check_true(G, '... and a design with fans, polar tables, NeuralFoil shapes, a custom frame, turning directions, '
                      'an own structure, no control surface, names with commas and colons, no segments, values to try',
                   same(full, back) and not notes, 'the same design' if same(full, back) else 'differs', 'exact', 'Sheet/Rows.py, Sheet/Build.py')

        # the example: this morning's Talon Pro VTOL
        talon = Main.read_sheet(os.path.join(_HERE, 'Library', 'sheets', 'Talon_Pro_VTOL.csv'))
        w = Main.run_weight(talon)
        check(G, 'Example Talon Pro VTOL: mass', w['W'], 2.328, 1e-3, 'cross', 'the inputs worked out by hand on 2026-12-29', 'kg')
        check(G, 'Example Talon Pro VTOL: CG x', w['CG'][0], 0.340, 1e-3, 'cross', 'the same: 60 mm behind the wing root leading edge', 'm')

        # units
        text = ('part,parameter,value,unit,source\nfuselage,L,828,mm,\nfuselage,Ln,0.16,,\nfuselage,Lt,0.42,,\n'
                'surface: wing,role,wing,,\nsurface: wing,span,45,in,\nsurface: wing,sweep,0.1,rad,\n'
                'surface: wing,airfoil.a0,0.1,1/deg,\nsurface: wing,control.cf,22,%,\nsurface: wing,airfoil_name,Wing airfoil,,\n'
                'rotor: lift,role,lift,,\nrotor: lift,positions,"75, 270, 85; 605, 270, 85",mm,\nrotor: lift,rpm,150,rps,\n'
                'rotor: lift,airfoil_name,NACA 0012,,\n'
                'point mass: battery,mass,750,g,\npoint mass: battery,position,"231, 0, -10",mm,\n'
                'segment 1,kind,cruise,,\nsegment 1,V,54,km/h,\nsegment 1,dist,5000,m,\nmission,reserve,20,%,\n')
        d, notes = PS.read(text)
        w_, r_ = d['surfaces']['wing'], d['rotors']['lift']
        got = [d['fuselage']['L'], w_['span'], w_['sweep'], w_['airfoil']['a0'], w_['control']['cf'], r_['positions'][1][0],
               r_['rpm'], d['point_masses'][0][1], d['point_masses'][0][2][2], d['analysis']['mission']['segments'][0]['V'],
               d['analysis']['mission']['segments'][0]['dist'], d['analysis']['mission']['reserve']]
        want = [0.828, 1.143, 0.1 * 180 / np.pi, 0.1 * 180 / np.pi, 0.22, 0.605, 9000.0, 0.75, -0.01, 15.0, 5.0, 0.2]
        check_true(G, 'Units: mm, in, rad, 1/deg, %, rps, g, km/h and m are turned into the units of ADAPTS',
                   all(abs(g - v) <= 1e-9 * max(1.0, abs(v)) for g, v in zip(got, want)), ', '.join('%.6g' % g for g in got), 'exact',
                   'Sheet/Units.py')
        check_true(G, 'A material and an airfoil named but not in the sheet come from the template and the library, with a note',
                   set(d['materials']) == set(Main.MATERIALS) and set(d['airfoils']) == {'Wing airfoil', 'NACA 0012'}
                   and len(notes) == 4,
                   '; '.join(notes), 'exact', 'Sheet/Build._library')

        # every bad row is listed, with its line, and nothing is read
        text = ('part,parameter,value,unit\nfuselage,L,0.8,m\nfuselage,Lenght,1,\nfuselage,D,thin,\n'
                'surface: wing,c_root,0.3,kg\nwing,x,1,\nrotor: lift,N,3.5,\nrotor: lift,hover_control,throttle,\n'
                'point mass: battery,mass,0.7,\nsegment 2,kind,cruise,\nfuselage,L,0.9,\n'
                'rotor: lift,positions,"1, 2",m\n')
        try:
            PS.read(text)
            lines = None
        except PS.SheetError as err:
            lines = [p.line for p in err.problems]
        check_true(G, 'A sheet with problems: every one is listed with its line, and nothing is read',
                   lines == [3, 4, 5, 6, 7, 8, 9, 11, 12, 0], str(lines), 'exact', 'Sheet/Build.SheetError')

        # a semicolon file in the character set of Windows reads like the comma file in UTF-8
        rows = 'part;parameter;value;unit\r\nmaterial: Foam °;rho;30;kg/m³\r\nmaterial: Foam °;note;EPO, white;\r\n'
        d1, _ = PS.read(rows.encode('cp1252'))
        d2, _ = PS.read(rows.replace(';', ',').replace('EPO, white', '"EPO, white"').encode('utf-8-sig'))
        check_true(G, 'Semicolons and the Windows character set read like commas and UTF-8', norm(d1) == norm(d2)
                   and d1['materials']['Foam °']['note'] == 'EPO, white', str(d1['materials']), 'exact', 'Sheet/CsvFile.read')

        # the command line and the window's read and write
        js, cs = os.path.join(folder, 'talon.json'), os.path.join(folder, 'talon.csv')
        out = subprocess.run([sys.executable, os.path.join(_HERE, 'Main.py'), '--convert',
                              os.path.join(_HERE, 'Library', 'sheets', 'Talon_Pro_VTOL.csv'), js],
                             capture_output=True, text=True, encoding='utf-8', errors='replace')
        ok = out.returncode == 0 and os.path.isfile(js)
        if ok:
            GUI_SheetDialog.write(GUI_SheetDialog.read(js)[0], cs)
            ok = norm(GUI_SheetDialog.read(cs)[0]) == norm(talon) == norm(GUI_SheetDialog.read(js)[0])
        check_true(G, 'Main.py --convert writes the sheet as a design file; the window reads both alike', ok,
                   (out.stdout.strip().splitlines() or out.stderr.strip().splitlines() or ['?'])[-1], 'exact',
                   'Main._convert, GUI_SheetDialog.read and write')

    # every input of a design has a label, and the labels agree with the window's fields
    data = norm(dict(Main.template('lift_cruise'), fans={'fan': Main.new_component('fans')}, analysis=analysis_of('lift_cruise')))
    unlabelled = [(r.part, r.param) for r in PS.to_rows(data) if not r.part.startswith('#') and not r.description]
    check_true(G, 'Every input of a design has a description in the sheet (Sheet/Labels.py)', not unlabelled,
               ', '.join('%s %s' % u for u in unlabelled) or 'none is missing', 'exact', 'Sheet/Labels.LABELS')
    D = GUI_Design
    lists = {'fuselage': D.FUSELAGE_GEOMETRY + D.FUSELAGE_FRAMES + D.FUSELAGE_SKIN + D.PLACEMENT_FIELDS,
             'frame': D.FRAME_LAYOUT + D.FRAME_ARMS + D.FRAME_HUB + D.FRAME_CHECKS, 'structure': D.STRUCTURE_FIELDS,
             'surface': D.SURFACE_PLANFORM + D.ETA_FIELDS + D.PLACEMENT_FIELDS, 'control': D.CONTROL_FIELDS,
             'section': [(k, l, t) for k, l, _, t in D.SECTION_COLUMNS], 'rotor': D.ROTOR_FIELDS + D.HOVER_ROTOR_FIELDS,
             'rotor airfoil': D.ROTOR_AIRFOIL_FIELDS, 'fan': D.FAN_FIELDS, 'inertia': D.INERTIA_FIELDS,
             'solvers': D.SOLVER_GLOBAL_FIELDS + D.FRACTION_FIELDS, 'resolution': D.RESOLUTION_FIELDS,
             'airfoil': D.SIMPLE_AIRFOIL_FIELDS, 'sim': [f for f in D.sim_fields() if f[0] != 'simulate'],
             'wake': D.WAKE_FIELDS, 'mission': D.MISSION_FIELDS, 'stability': D.STABILITY_FIELDS, 'hover': D.HOVER_FIELDS,
             'forward': D.FORWARD_FIELDS, 'performance': GUI_Performance.RUNWAY_FIELDS,
             'sizing': GUI_Sizing.REQUIREMENT_FIELDS + GUI_Sizing.HOVER_FIELDS + GUI_Sizing.WING_FIELDS + GUI_Sizing.CHART_FIELDS,
             'resize': GUI_Resize.TARGET_FIELDS + GUI_Resize.CHANGE_FIELDS + GUI_Resize.POWER_FIELDS + GUI_Resize.LIMIT_FIELDS}
    plain = {'turns': '', 'fraction of MAC': '', 'fraction of the MAC': '', 'kg/m² of planform': 'kg/m²', 'kg/m² of wetted area': 'kg/m²'}

    def kind(t):
        if t in (float, int, bool, str):
            return {float: 'number', int: 'int', bool: 'bool', str: 'text'}[t]
        if t is D.optional_float or getattr(t, '__name__', '') == 'optional_float':
            return 'optional number'
        return 'choice'
    names = {('resize', 'mass')}                  # (a drop-down of the design's point masses: any name in a sheet)
    differ = []
    for group, fields in lists.items():
        for f in fields:
            key, text, t = f[0], f[1], f[-1]
            unit = text.split('[', 1)[1].split(']', 1)[0] if '[' in text else ''
            found = PS.label(group, key)
            if found is None or found[1] != plain.get(unit, unit) or found[2] != ('text' if (group, key) in names else kind(t)):
                differ.append('%s %s' % (group, key))
    check_true(G, 'The unit and kind of every input agree with the field of the window', not differ,
               ', '.join(differ) or '%d fields' % sum(len(f) for f in lists.values()), 'exact', 'Sheet/Labels.py and the GUI field lists')


# ------------------------------------------------------------------------------
# Parameter sheets: the spec part (Design/Sheet/Estimate.py, Stage 2 of Docs/Parameter_Sheet_Plan.md)
# ------------------------------------------------------------------------------
def spec_checks():
    G = 'Parameter sheets: the spec part'
    import math
    import ParameterSheet as PS
    from Sheet import Typical as TY, SpecParse as SP, SpecProps as PR, SpecGeometry as GE

    def norm(d):
        return json.loads(json.dumps(d))
    lib = os.path.join(_HERE, 'Library', 'sheets')

    # the Talon Pro VTOL from its spec part against the design worked out by hand on 2026-12-29
    est, notes = PS.read(os.path.join(lib, 'Talon_Pro_VTOL_spec_only.csv'))
    hand = Main.read_sheet(os.path.join(lib, 'Talon_Pro_VTOL.csv'))
    w = Main.run_weight(est)
    st = Main.run_stability(est, est['analysis']['flight'], weight=w)
    check(G, 'Talon Pro VTOL from its spec: mass', w['W'], Main.run_weight(hand)['W'], 0.05, 'cross',
          'the design worked out by hand on 2026-12-29 (2.33 kg)', 'kg')
    x_cg = est['surfaces']['wing']['x'] + 0.065
    check(G, '...: CG x where the spec puts it (65 mm behind the wing root leading edge)', w['CG'][0], x_cg, 1e-3, 'exact',
          'SpecMasses.place_cg moves the battery', 'm')
    check(G, '...: static margin', 100 * st['static']['SM'], 12.0, 0.10, 'cross', 'the hand-worked design: 12.0 %', '%')
    lift, prop = est['rotors']['lift'], est['rotors']['prop']
    check(G, '...: collective of the 8x4.5 lift propellers', lift['theta'], 25.2, 0.01, 'cross',
          'the hand-worked fit of the helix angle: 25.2 deg', 'deg')
    check(G, '...: their twist', lift['twist'], -15.8, 0.02, 'cross', 'the same: -15.8 deg', 'deg')
    check(G, '...: collective of the 15x5.5 propeller', prop['theta'], 17.0, 0.03, 'cross', 'the same: 17.0 deg', 'deg')
    check(G, '...: hover rpm', lift['rpm'], hand['rotors']['lift']['rpm'], 0.05, 'cross', 'the hand-worked design: 8900 rpm', 'rpm')
    mis = Main.run_mission(est, est['analysis']['mission'], weight=w)
    check_true(G, '...: the estimated mission can be flown', mis['ok'] if 'ok' in mis else 'FEASIBLE' in mis['log'],
               mis['log'].strip().splitlines()[-1].strip(), 'cross', 'Main.run_mission')
    a = Main.read_sheet(os.path.join(lib, 'Talon_Pro_VTOL.csv'))
    check_true(G, 'Talon Pro VTOL: the spec part and every value typed give the hand-worked design, with nothing marked',
               not a.get('estimated') and abs(Main.run_weight(a)['W'] - 2.3282) < 1e-3, '%d marks' % len(a.get('estimated') or {}),
               'exact', 'Sheet/Build._build_spec: typed rows win')

    # the rules one by one
    R, P = 0.1016, 4.5 * 0.0254
    th, tw = PR.helix(R, 0.14 * R, P)
    rs = np.linspace(0.5 * R, R, 21)
    res = th + tw * (rs - 0.14 * R) / (0.86 * R) - np.degrees(np.arctan(P / (2 * np.pi * rs)))
    check_true(G, 'Blade angles: a least-squares line through the helix angle over the outer half (residuals of mean 0 '
                  'and of no slope)', abs(res.mean()) < 1e-9 and abs(np.polyfit(rs, res, 1)[0]) < 1e-6,
               'mean residual %.1e deg, largest %.2f deg' % (res.mean(), abs(res).max()), 'exact', 'SpecProps.helix')
    got = [round(1000 * TY.motor_mass(28, 7)), round(1000 * TY.motor_mass(40, 8)), round(1000 * TY.motor_mass(35, 36)),
           round(TY.battery_mass(6, 5000)[1], 6), round(TY.battery_mass(6, 5000)[0], 3)]
    check_true(G, 'Typical masses: 2807 46 g, 4008 99 g, 3536 (can) 100 g; 6S 5000 mAh 111 Wh, 0.75 kg', got == [46, 99, 100, 111.0, 0.75],
               str(got), 'exact', 'Sheet/Typical.py')
    texts = [SP.prop('8x4.5'), SP.prop('8045'), SP.prop('203x114', 'mm'), SP.motor('2807 1300KV'), SP.motor('1300kv'),
             SP.battery('6S 5000mAh'), SP.battery('4s5.2Ah')]
    want = [(0.2032, 0.1143), (0.2032, 0.1143), (0.203, 0.114), (28.0, 7.0, 1300.0), (None, None, 1300.0), (6, 5000.0), (4, 5200.0)]
    same = all((tuple(round(v, 4) if isinstance(v, float) else v for v in g) == tuple(round(v, 4) if isinstance(v, float) else v for v in x))
               for g, x in zip(texts, want))
    check_true(G, 'Spec texts: 8x4.5, 8045, 203x114 mm, 2807 1300KV, 1300kv, 6S 5000mAh, 4s5.2Ah', same, str(texts), 'exact',
               'Sheet/SpecParse.py')
    areas = []
    for extra, S in (('spec,wing_area,0.5,m2\n', 0.5), ('spec,mean_chord,25,cm\n', 0.5), ('spec,aspect_ratio,8,\n', 0.5),
                     ('', 4.0 / 7.5)):
        d, _ = PS.read('part,parameter,value,unit\nspec,layout,fixed_wing,\nspec,span,2,m\nspec,length,1.2,m\n' + extra)
        areas.append(round(Main.surface_summary(d, 'wing')['S'] / S, 5))
    check_true(G, 'Wing area from wing_area, mean_chord, aspect_ratio, else the aspect ratio 7.5 (chords to 0.1 mm)',
               all(abs(x - 1.0) < 1e-3 for x in areas), str(areas), 'exact', 'SpecGeometry.wing')
    fw, fw_notes = PS.read('part,parameter,value,unit\nspec,layout,fixed_wing,\nspec,span,2.0,m\nspec,length,1.2,m\n'
                           'spec,tail,conventional,\nspec,prop,11x7,in\nspec,prop_motor,3536 1000KV,\nspec,battery,4S 4000mAh,\n'
                           'spec,cruise_speed,18,m/s\nspec,range,30,km\n')
    ref = Main.surface_summary(fw, 'wing')
    c_w, _, _ = GE.mac(fw['surfaces']['wing']['c_root'], fw['surfaces']['wing']['c_tip'] / fw['surfaces']['wing']['c_root'],
                       fw['surfaces']['wing']['span'], 0.0)
    x_w = fw['surfaces']['wing']['x'] + 0.25 * c_w

    def volume(name, vertical):
        s = fw['surfaces'][name]
        c, _, dx = GE.mac(s['c_root'], s['c_tip'] / s['c_root'], s['span'], s['sweep'])
        area = s['span'] * (s['c_root'] + s['c_tip']) / (1 if vertical else 1)
        arm = s['x'] + dx + 0.25 * c - x_w
        return area * arm / (ref['S'] * (ref['b'] if vertical else ref['MAC']))
    vols = (round(volume('h-tail', False), 4), round(volume('fin', True) / 2, 4))
    check_true(G, 'Fixed wing, conventional tail: the tail volumes are 0.45 and 0.035', abs(vols[0] - TY.V_H) < 2e-3
               and abs(vols[1] - TY.V_V) < 2e-3, 'V_H %.4f, V_V %.4f' % vols, 'exact', 'SpecGeometry.tails')
    st = Main.run_stability(fw, fw['analysis']['flight'])
    check(G, 'Fixed wing without a CG in the spec: static margin', 100 * st['static']['SM'], 10.0, 0.02, 'exact',
          'SpecMasses.place_cg: 10 % of the MAC ahead of the neutral point', '%')
    up = Main.upgrade({k: v for k, v in est.items() if k != 'analysis'})
    T_hover = PR.thrust(up, 'lift', lift['rpm'], 0.0, est['analysis']['flight']['h'])
    check(G, 'Lift rotors at the rpm found carry the weight in hover', 4 * T_hover, w['W'] * Main.G, 0.01, 'exact',
          'SpecProps.speeds: BEM.Design at the blade angles of the pitch', 'N')

    # the marks, re-reading and the typed rows
    text = PS.text(est)
    again, n2 = PS.read(text)
    check_true(G, 'An estimate written as a sheet and read back: the same design and marks, no note of a change',
               norm(again) == norm(est) and not [n for n in n2 if 'differ' in n], '%d marks' % len(est['estimated']), 'exact',
               'Sheet/Rows.to_rows, Sheet/Build._build_spec')
    changed, n3 = PS.read(text.replace('spec,lift_prop,8x4.5,in', 'spec,lift_prop,8x5,in'))
    th5, _ = PR.helix(R, round(0.14 * R, 4), 5 * 0.0254)
    check_true(G, 'A changed pitch in the spec part: the estimated rows follow it, with one note',
               changed['rotors']['lift']['theta'] == round(th5, 1) and len([n for n in n3 if 'differ' in n]) == 1,
               'collective %.1f deg' % changed['rotors']['lift']['theta'], 'exact', 'Sheet/Build._build_spec')
    lines = [(l.replace(',0.2909,m,estimated,', ',0.33,m,typed,') if l.startswith('surface: wing,c_root,') else l)
             for l in text.splitlines()]
    typed, _ = PS.read('\n'.join(lines))
    check_true(G, 'A typed row is kept, and the estimates after it follow it (the tail of a larger wing grows)',
               typed['surfaces']['wing']['c_root'] == 0.33 and typed['surfaces']['v-tail']['span'] > est['surfaces']['v-tail']['span']
               and 'surface: wing|c_root' not in typed['estimated'], 'tail span %.4f m' % typed['surfaces']['v-tail']['span'],
               'exact', 'Sheet/Estimate.Est.put')
    e = copy.deepcopy(est)

    def source():
        return next(r.source for r in PS.to_rows(e) if (r.part, r.param) == ('surface: wing', 'c_tip'))
    first = source()
    e['surfaces']['wing']['c_tip'] = 0.2
    edited = source()
    e['surfaces']['wing']['c_tip'] = est['surfaces']['wing']['c_tip']
    check_true(G, 'A value changed after the import is typed in a sheet; put back, it is estimated again',
               (first, edited, source()) == ('estimated', 'typed', 'estimated'), '%s, %s, %s' % (first, edited, source()),
               'exact', 'Sheet/Rows.to_rows')
    try:
        PS.read('part,parameter,value,unit\nspec,layout,multicopter,\nspec,lift_prop,eight,in\nspec,battery,6 cells,\n'
                'spec,colour,red,\nspec,length,-1,m\nfuselage,D,thin,\n')
        lines_bad = None
    except PS.SheetError as err:
        lines_bad = [p.line for p in err.problems]
    check_true(G, 'Problems of the spec part (no span, a layout of Stage 3, unreadable texts, an unknown row, a negative '
                  'length) are listed with those of the detailed part', lines_bad == [2, 2, 3, 4, 5, 6, 7], str(lines_bad),
               'exact', 'Sheet/SpecParse.read_spec, Sheet/Build._build_spec')
    blank = PS.blank_text()
    check_true(G, 'The blank sheet has every spec row, without a value', all(',%s,,' % k in blank for k in PS.LABELS['spec']),
               '%d rows' % len(PS.LABELS['spec']), 'exact', 'ParameterSheet.blank_text')


def openvsp_checks():
    '''ADAPTS as it is now against the stored results of OpenVSP (VSPValidation/StoredCheck.py).'''
    G = 'OpenVSP (stored results)'
    folder = os.path.join(_HERE, 'VSPValidation')
    if folder not in sys.path:
        sys.path.append(folder)                            # (last: none of its names may hide one of ADAPTS)
    import StoredCheck
    missing = StoredCheck.missing()
    if missing:
        check_true(G, 'The stored results are there', False, 'not in VSPValidation/results: ' + ', '.join(missing), 'cross', 'VSPValidation.py --stage N writes them')
        return
    for g in StoredCheck.groups():
        for c in StoredCheck.checks(g):
            check_true(G, c['name'], c['passed'], c['detail'], g['kind'], g['source'])


def run_all_checks():
    CHECKS.clear()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        weight_checks()
        aero_checks()
        rotor_checks()
        edf_checks()
        fan_design_checks()
        fan_mission_checks()
        component_checks()
        library_checks()
        neuralfoil_checks()
        solver_checks()
        regression_checks()
        stability_checks()
        dynamics_checks()
        hover_checks()
        transition_checks()
        performance_checks()
        sizing_checks()
        resizing_checks()
        powertrain_checks()
        mode_checks()
        sheet_checks()
        spec_checks()
        view_checks()
        results_frame_checks()
        results_fans_checks()
        results_tabs_checks()
        results_rest_checks()
        openvsp_checks()
    return list(CHECKS)


def _jsonable(obj):
    if isinstance(obj, dict):
        return {k: _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.generic):
        return obj.item()
    return obj


def main(argv=None):
    parser = argparse.ArgumentParser(description='ADAPTS verification checks')
    parser.add_argument('--json', help='write all results to this JSON file')
    args = parser.parse_args(argv)
    # the names of the checks have Greek letters; the character set Windows uses for a file or another program has none
    if isinstance(sys.stdout, io.TextIOWrapper):
        sys.stdout.reconfigure(encoding='utf-8')

    checks = run_all_checks()
    group = None
    for c in checks:
        if c['group'] != group:
            group = c['group']
            print('\n' + group)
        status = 'PASS' if c['passed'] else 'FAIL'
        if c['value'] is None:
            print('  %s  %-58s %s' % (status, c['name'], c['detail']))
        else:
            print('  %s  %-58s %12.6g vs %12.6g  (%.2g%%, tol %.2g%%)'
                  % (status, c['name'], c['value'], c['reference'], 100 * c['error'], 100 * c['tol']))
    n_pass = sum(c['passed'] for c in checks)
    print('\n%d of %d checks passed' % (n_pass, len(checks)))

    st = wing_structure()
    print('\nWing structure (beam only, ultimate = %.1f x limit)' % st['safety'])
    print('  root bending moment, limit: flight %.1f N m, hover %.1f N m'
          % (st['root_M_flight'], st['root_M_hover']))
    print('  margin of safety %.2f (critical case: %s), tip deflection %.1f %% of semi-span'
          % (st['MS'], st['critical'], 100 * st['tip_defl_ratio']))
    print('  beam area / chord^2: now %.2e, strength needs %.2e, stiffness needs %.2e'
          % (st['Ac'], st['Ac_strength'], st['Ac_stiff']))
    print('  beam mass both sides: now %.2f kg, sized %.2f kg' % (st['beam_mass'], st['beam_mass_design']))
    sens = mass_sensitivity(st['Ac_design'])

    if args.json:
        with open(args.json, 'w', encoding='utf-8') as f:
            json.dump(_jsonable(dict(checks=checks, structure=st, sensitivity=sens,
                                     weight=Main.run_weight(Main.AIRCRAFT))), f, indent=1)
        print('\nresults written to %s' % args.json)
    return 0 if n_pass == len(checks) else 1


if __name__ == '__main__':
    sys.exit(main())

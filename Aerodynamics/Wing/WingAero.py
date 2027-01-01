'''
Wing aerodynamics, the main wing routine. It works out the flight condition,
lift and induced drag by the chosen method, parasite or profile drag, CL_max,
and the forces at every angle of attack.

WingAero     single-trapezoid wing (S, b, taper, sweep, dihedral, twist)
SurfaceAero  any planform (Planform.py); WingAero calls it
_span_mean   chord-weighted spanwise mean (profile drag of a polar airfoil)

Method lists (register a new wing method here; Main.py and the GUI read
their choices from them):
METHODS           single trapezoid:  f(S, b, lmb, ...)
PLANFORM_METHODS  any planform:      f(Planform(...), ...)
METHOD_LABELS     every method with the name shown to the user
NONLINEAR         methods solved angle by angle (not linear in alpha)

Overview in Aerodynamics.py, section 4.
'''
import warnings
import numpy as np

from Common.Atmosphere import ISA
from Common.Numerics import _trapz
from Airfoil.AirfoilModels import Airfoil
from Airfoil.SectionLookup import _section, SectionDrag, SectionCoefficients, ExtensionNote
from Wing.Planform import Trapezoid
from Wing.ParasiteDrag import ParasiteDrag
from Wing.LiftingLine import _lifting_line, LiftingLine
from Wing.SemiEmpirical import _semi_empirical, SemiEmpirical
from Wing.VortexLattice import _vortex_lattice, VortexLattice
from Wing.NonlinearLiftingLine import _nonlinear_lifting_line, _curve_peak


# ------------------------------------------------------------------------------
# Wing methods
#
# Every method returns the same "linear solution" dict:
#   CL0, CLa          CL = CL0 + CLa * alpha            (alpha in rad)
#   CDi_coef          CDi = c0 + c1 * alpha + c2 * alpha^2
#   e                 span efficiency CLa^2 / (pi AR c2)
#   x_ac, Cm_ac       aerodynamic centre from root LE [m], Cm about it (ref MAC)
#   y, c              spanwise stations on the right half [m] and local chord
#   cl0, cla          local cl = cl0 + cla * alpha at those stations
# ------------------------------------------------------------------------------
# single trapezoid:  f(S, b, lmb, sweep=, dihedral=, twist=, airfoil=, M=, Re=, ...)
METHODS = {'lifting_line': LiftingLine,
           'semi_empirical': SemiEmpirical,
           'vlm': VortexLattice}
# any planform:  f(Planform(...), airfoil=, M=, Re=, ...)
PLANFORM_METHODS = {'lifting_line': _lifting_line,
                    'semi_empirical': _semi_empirical,
                    'vlm': _vortex_lattice}
METHOD_LABELS = {'lifting_line': 'Lifting line',
                 'semi_empirical': 'Semi-empirical',
                 'vlm': 'Vortex lattice',
                 'nonlinear_ll': 'Nonlinear lifting line (stall)'}
# methods that solve every angle of attack on its own (not linear in alpha)
NONLINEAR = ('nonlinear_ll',)


def _span_mean(y, c, f, half):
    '''
    Chord-weighted mean of f over one side of the wing, INT f c dy / INT c dy,
    from its values f (..., n_y) at the stations y (ascending, 0 to half);
    the end values are held to the root and to the tip.
    '''
    f = np.asarray(f, dtype=float)
    if y[0] > 0.0:
        y, c, f = np.append(0.0, y), np.append(c[0], c), np.concatenate([f[..., :1], f], axis=-1)
    if y[-1] < half:
        y, c, f = np.append(y, half), np.append(c, c[-1]), np.concatenate([f, f[..., -1:]], axis=-1)
    return _trapz(f * c, y) / _trapz(c, y)


def WingAero(S, b, lmb, alpha, V, h=0.0, sweep=0.0, dihedral=0.0, twist=0.0,
             airfoil=None, method='lifting_line', Q=1.0, k_lam=0.0,
             verbose=False, **method_options):
    '''
    Basic aerodynamics of a wing-like body (both sides, symmetric flight).

    Implementation of the pseudo code:
        1) flight condition: ISA, Mach, Reynolds (MAC), dynamic pressure
        2) planform: AR, chords, MAC, sweep lines
        3) lift and induced drag with the chosen method (linear in alpha)
        4) parasite drag (skin friction build-up)
        5) CL_max / stall angle (critical section)
        6) coefficients and forces for every alpha
        7) return results dict

    Parameters (SI units, angles in degrees)
    ----------------------------------------
    S, b, lmb : area (both sides), span (tip to tip), taper ratio
    alpha     : angle(s) of attack of the root chord [deg], scalar or array
    V, h      : flight speed [m/s] and altitude [m]
    sweep     : leading edge sweep [deg];  dihedral [deg]
    twist     : tip twist relative to root [deg] (negative = washout)
    airfoil   : Airfoil(...) dict (default: Airfoil(), thin symmetric section)
    method    : 'lifting_line', 'semi_empirical' or 'vlm'
    Q, k_lam  : interference factor and laminar fraction for ParasiteDrag
    verbose   : print a summary and the alpha table when True
    method_options : passed to the method, e.g. n=80 (lifting_line),
                     n_span=30, n_chord=8, spacing='uniform' (vlm)

    Model assumptions
    -----------------
    * isolated wing (no fuselage, no downwash on a tail)
    * linear lift curve; results past alpha_stall are not physical
    * CD = CD0 + CDi (profile drag change with CL not included yet; it will
      come with tabulated airfoil data)

    Example
    -------
    R = WingAero(S=3.0, b=5.0, lmb=0.5, alpha=np.arange(-4, 13), V=20.0,
                 h=500.0, airfoil=Airfoil(alpha_L0=-2.0, Cm0=-0.05),
                 method='vlm', verbose=True)

    Returns
    -------
    dict with (arrays have one value per alpha)
        method, alpha [deg], CL, CDi, CD0, CD, L_D, L [N], D [N]
        CL_alpha [1/rad], alpha_L0 [deg], e, CL_max, alpha_stall [deg]
        Cm_ac, x_ac [m] (from root LE), MAC [m], AR, c_root, c_tip [m]
        M, Re (MAC), q [Pa], rho [kg/m^3]
        y [m], c [m], cl0, cla [1/rad]: spanwise cl = cl0 + cla * alpha (right half)
        cl : local cl at every alpha, shape (n_alpha, n_y)
    '''
    if S <= 0 or b <= 0:
        raise ValueError('WingAero: S and b must be positive')
    if lmb <= 0:
        raise ValueError('WingAero: taper ratio lmb must be positive')
    return SurfaceAero(Trapezoid(S, b, lmb, sweep, dihedral, twist), alpha, V, h, airfoil=airfoil,
                       method=method, Q=Q, k_lam=k_lam, verbose=verbose, **method_options)


def SurfaceAero(p, alpha, V, h=0.0, airfoil=None, method='lifting_line', Q=1.0, k_lam=0.0,
                verbose=False, **method_options):
    '''
    WingAero for any planform p = Planform(...), with one or more sections:
    the same steps, assumptions and results (see WingAero), plus S, b (both
    sides) and the number of sections in the results.
    '''
    # ---------------------------- 0) input checks ---------------------------
    if V <= 0:
        raise ValueError('WingAero: V must be positive')
    if method not in METHOD_LABELS:
        raise ValueError('WingAero: method must be one of %s' % sorted(METHOD_LABELS))
    if airfoil is None:
        airfoil = Airfoil()
    S, b, lmb = p['S'], p['b'], p['lmb']
    nonlinear = method in NONLINEAR
    opts = dict(method_options)
    if nonlinear:                                 # n, max_iter, peak (search the stall beyond alpha)
        n_nl, max_iter = int(opts.pop('n', 40)), int(opts.pop('max_iter', 60))
        peak = bool(opts.pop('peak', True))

    # ------------------- 1) flight condition --------------------------------
    T, p_atm, rho, mu, a_sound = ISA(h)
    M = V / a_sound
    if M >= 1.0:
        raise ValueError('WingAero: supersonic flight (M = %.2f) is not supported' % M)
    if M > 0.7:
        warnings.warn('WingAero: M = %.2f, linear compressibility corrections are '
                      'not reliable above about 0.7' % M)
    q = 0.5 * rho * V ** 2

    # ------------------- 2) planform ----------------------------------------
    Re = rho * V * p['MAC'] / mu

    # ------------------- 3) lift and induced drag ---------------------------
    # (the nonlinear method takes CL_alpha, alpha_L0, e and the aerodynamic
    # centre from the linear lifting line on the same stations)
    sol = (_lifting_line(p, airfoil=airfoil, M=M, Re=Re, n=n_nl) if nonlinear
           else PLANFORM_METHODS[method](p, airfoil=airfoil, M=M, Re=Re, **opts))
    alpha_deg = np.atleast_1d(np.asarray(alpha, dtype=float))
    a = np.deg2rad(alpha_deg)
    if nonlinear:
        nl = _nonlinear_lifting_line(p, a, airfoil, M, Re, n_nl, max_iter)
        CL, CDi = nl['CL'], nl['CDi']
        ExtensionNote(airfoil, nl['alpha_2d'], Re * nl['c'] / p['MAC'], 'Wing, nonlinear lifting line: ')
    else:
        CL = sol['CL0'] + sol['CLa'] * a
        c0, c1, c2 = sol['CDi_coef']
        CDi = c0 + c1 * a + c2 * a ** 2

    # ------------------- 4) parasite drag -----------------------------------
    tabulated = airfoil['kind'] == 'table'
    Re_y = Re * sol['c'] / p['MAC']               # Reynolds number of every spanwise station
    if tabulated and nonlinear:
        # profile drag from the polars at the effective angle of every strip
        # (past the stall too; read where the lift is read, see alpha_2d)
        def profile_nl(res):
            cd = SectionCoefficients(airfoil, res['alpha_2d'], Re_y)[1]
            return Q * _span_mean(sol['y'], sol['c'], cd, 0.5 * b)
        CDp = profile_nl(nl)
        CD0 = float(profile_nl(_nonlinear_lifting_line(p, [-sol['CL0'] / sol['CLa']], airfoil, M, Re,
                                                       n_nl, max_iter))[0])
    elif tabulated:
        # profile drag from the polars, strip by strip at the local cl and Re
        def profile(angle):
            cl_y = sol['cl0'] + np.multiply.outer(angle, sol['cla'])
            return Q * _span_mean(sol['y'], sol['c'], SectionDrag(airfoil, cl_y, Re_y), 0.5 * b)
        CDp = profile(a)
        CD0 = float(profile(-sol['CL0'] / sol['CLa']))        # at zero lift
    else:
        sweep_m = np.degrees(np.arctan(p['tan_sweep'](airfoil['x_tc'])))
        CD0 = ParasiteDrag(S, p['MAC'], airfoil['tc'], airfoil['x_tc'], Re, M=M,
                           sweep_m=sweep_m, Q=Q, k_lam=k_lam)
        CDp = np.full_like(a, CD0)
    CD = CDp + CDi

    # ------------------- 5) CL_max ------------------------------------------
    # (a tabulated airfoil has its own Cl_max at the Reynolds number of each station)
    Cl_max = _section(airfoil, Re_y if tabulated else Re)[3] * np.ones_like(sol['c'])
    stall_found = True
    if nonlinear:
        # the highest lift of the nonlinear curve (searched up to 30 deg, or
        # within the given angles only when peak is False)
        if peak:
            a_L0 = -sol['CL0'] / sol['CLa']
            grid = np.deg2rad(np.arange(np.floor(min(np.degrees(a_L0), alpha_deg.min())) - 1.0,
                                        max(30.0, alpha_deg.max()) + 0.01, 0.5))
            CL_max, a_stall, stall_found = _curve_peak(
                grid, _nonlinear_lifting_line(p, grid, airfoil, M, Re, n_nl, max_iter)['CL'])
        else:
            CL_max, a_stall, stall_found = _curve_peak(a, CL)
    else:
        # critical section: the wing stalls when the first section reaches Cl_max
        pos = sol['cla'] > 0
        a_stall = np.min((Cl_max[pos] - sol['cl0'][pos]) / sol['cla'][pos])
        CL_max = sol['CL0'] + sol['CLa'] * a_stall

    # ------------------- 6) results -----------------------------------------
    R = dict(method=method, alpha=alpha_deg, CL=CL, CDi=CDi, CD0=CD0, CDp=CDp, CD=CD,
             drag_model='airfoil polar' if tabulated else 'skin friction',
             airfoil=airfoil.get('name', ''), Cl_max=Cl_max, Re_y=Re_y,
             L_D=CL / CD, L=q * S * CL, D=q * S * CD, S=S, b=b, sections=p['sections'],
             CL_alpha=sol['CLa'], alpha_L0=np.degrees(-sol['CL0'] / sol['CLa']),
             e=sol['e'], CL_max=CL_max, alpha_stall=np.degrees(a_stall), stall_found=stall_found,
             Cm_ac=sol['Cm_ac'], x_ac=sol['x_ac'], MAC=p['MAC'], AR=p['AR'],
             c_root=p['c_root'], c_tip=p['c_tip'],
             M=M, Re=Re, q=q, rho=rho, nonlinear=nonlinear,
             y=sol['y'], c=sol['c'], cl0=sol['cl0'], cla=sol['cla'],
             cl=nl['cl'] if nonlinear else sol['cl0'][None, :] + np.outer(a, sol['cla']),
             converged=nl['converged'] if nonlinear else np.ones(a.size, dtype=bool))

    # ------------------- 7) return ------------------------------------------
    if verbose:
        print('Wing aerodynamics, %s (origin: leading edge of root chord)'
              % METHOD_LABELS[method])
        print('  S = %.4f m^2   b = %.4f m   AR = %.3f   lmb = %.3f   MAC = %.4f m'
              % (S, b, p['AR'], lmb, p['MAC']))
        print('  V = %.2f m/s   h = %.0f m   M = %.3f   Re_MAC = %.3e   q = %.2f Pa'
              % (V, h, M, Re, q))
        print('  CL_alpha = %.4f /rad (%.5f /deg)   alpha_L0 = %.3f deg   e = %.4f'
              % (R['CL_alpha'], np.deg2rad(R['CL_alpha']), R['alpha_L0'], R['e']))
        print('  CD0 = %.5f   Cm_ac = %.4f   x_ac = %.4f m   CL_max = %.3f at alpha = %.2f deg'
              % (CD0, R['Cm_ac'], R['x_ac'], CL_max, R['alpha_stall']))
        if nonlinear:
            print('  nonlinear lifting line: section lift curve of the airfoil (stall), %d stations, '
                  'Newton iterations per angle %d to %d; CL_max is the highest lift%s'
                  % (n_nl, nl['iterations'].min(), nl['iterations'].max(),
                     '' if stall_found else ' (no clear peak, the lift levels off: the stall angle is '
                                            'where it comes within 0.5 % of the highest value)'))
            if not np.all(nl['converged']):
                print('  NOTE: not converged at alpha = %s deg (past the stall the solution may '
                      'not be unique)' % ', '.join('%g' % v for v in alpha_deg[~nl['converged']]))
            print('  CL_alpha, alpha_L0, e and x_ac above are of the linear lifting line')
        if tabulated:
            print('  airfoil "%s": tabulated polars at Re = %s; profile drag from the polars, strip '
                  'by strip (CD0 above is its value at zero lift)'
                  % (airfoil['name'], ', '.join('%.3g' % v for v in airfoil['Re'])))
            if Re_y.min() < airfoil['Re'][0] * 0.999 or Re_y.max() > airfoil['Re'][-1] * 1.001:
                print('  NOTE: the wing flies at Re = %.3g to %.3g, outside the tabulated range; the '
                      'nearest polar is used there' % (Re_y.min(), Re_y.max()))
        print('  %7s %8s %9s %9s %8s %9s %9s' % ('alpha', 'CL', 'CDi', 'CD', 'L/D', 'L [N]', 'D [N]'))
        for i in range(alpha_deg.size):
            flag = '  past stall' if alpha_deg[i] > R['alpha_stall'] else ''
            print('  %7.2f %8.4f %9.5f %9.5f %8.3f %9.2f %9.3f%s'
                  % (alpha_deg[i], CL[i], CDi[i], CD[i], R['L_D'][i], R['L'][i], R['D'][i], flag))

    return R

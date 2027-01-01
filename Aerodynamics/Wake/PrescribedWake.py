'''
The prescribed tip vortex wake of one rotor.

PrescribedWake  path, strength and core of the tip vortex, by one of the
                WAKE_MODELS: the Landgrebe or Kocurek-Tangler fit scaled by
                the momentum inflow, or the momentum helix
Filaments       the tip vortex polylines of every blade at one instant
WAKE_MODELS     model key -> name shown to the user (register a new wake
                model here and in _path)
_path           r, z and aft drift of the tip vortex at any wake age
_helix_table    depth against wake age of the momentum helix

Overview in Aerodynamics.py, section 6.
'''
import numpy as np

from MomentumCode import ForwardInflow, HoverInflow
from Wake.TipVortex import NU_AIR, TipVortexStrength, CoreRadius
from Wake.HoverFits import LandgrebeHover, KocurekTanglerHover


# ------------------------------------------------------------------------------
# Prescribed tip vortex path
# ------------------------------------------------------------------------------
WAKE_MODELS = {'landgrebe': 'Landgrebe (hover fit, scaled)',
               'kocurek_tangler': 'Kocurek-Tangler (hover fit, scaled)',
               'helix': 'Momentum helix (ideal slipstream)'}


def _helix_table(lam_fs, lam_i):
    '''
    Depth s = -z/R of the momentum helix against wake age. The vortex rides on
    the edge of the ideal (actuator disk) slipstream and moves with its speed
        w(s) = lam_fs + lam_i (1 + s / sqrt(1 + s^2))
    (lam_i at the disk, 2 lam_i far below it: the speed on the axis of a
    uniformly loaded disk), so age(s) = INT ds / w. Returns (age, s) tables.
    '''
    s = np.concatenate([np.linspace(0.0, 5.0, 2001), np.geomspace(5.0, 1.0e4, 400)[1:]])
    g = 1.0 / (lam_fs + lam_i * (1.0 + s / np.sqrt(1.0 + s ** 2)))
    age = np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(s))])
    return age, s


def _path(p, age):
    '''(r/R, z/R, xc/R) of the tip vortex at wake age age, for the parameters p'''
    if p.get('model') == 'helix':
        age = np.asarray(age, dtype=float)
        a, b = p['lam_fs'] + p['lam_i'], p['lam_i']
        t_age, t_s = p['helix']
        s = np.where(age > t_age[-1], t_s[-1] + (a + b) * (age - t_age[-1]),
                     np.interp(age, t_age, t_s))
        return np.sqrt(a / (a + b * s / np.sqrt(1.0 + s ** 2))), -s, p['mu'] * age
    fit = KocurekTanglerHover if p.get('model') == 'kocurek_tangler' else LandgrebeHover
    rL, zL = fit(age, p['CT'], p['sigma'], p['twist'], p['N'])
    s = p['scale']
    r = 1.0 - (1.0 - rL) * s
    z = zL * s - p['lam_fs'] * np.asarray(age, dtype=float)
    return r, z, p['mu'] * np.asarray(age, dtype=float)


def PrescribedWake(CT, sigma, x, dCT, N, R, c_tip, twist, W, mu=0.0, lam_fs=0.0,
                   turns=6.0, dpsi=10.0, rc0_c=0.05, nu=NU_AIR, a1=2e-4, verbose=False,
                   model='landgrebe'):
    '''
    Prescribed tip vortex wake of one rotor.

    Parameters
    ----------
    CT, sigma : thrust coefficient and solidity (BEM design results)
    x, dCT    : radial stations x = r/R and thrust distribution dCT/dx (BEM)
    N, R      : blades, radius [m];  c_tip: tip chord [m];  twist [deg]
    W         : rotor speed [rad/s]
    mu        : edgewise advance ratio V cos(alpha_s) / (W R)
    lam_fs    : freestream inflow through the disk (positive down): climb
                speed / (W R) for an axial rotor or propeller, plus
                -V sin(alpha_s) / (W R) in edgewise flight
    turns     : wake length kept for the Biot-Savart calculation [revolutions]
    dpsi      : wake age step [deg]
    rc0_c     : core radius at release / tip chord;  nu, a1: see CoreRadius
    model     : the path of the tip vortex (WAKE_MODELS)

    'landgrebe', 'kocurek_tangler': the hover fit (LandgrebeHover,
    KocurekTanglerHover) with the induced part scaled by s = lam_i / lam_h
    (momentum theory, Glauert in edgewise flight): in hover s = 1 (the fit
    exactly); in climb and forward flight the induced velocity drops, so the
    wake contracts less and descends less, and the freestream carries it
    down (lam_fs) and aft (mu).
    'helix': the momentum helix. No fit: the vortex rides on the edge of the
    ideal slipstream of momentum theory and moves with its speed, lam_fs +
    lam_i at the disk growing to lam_fs + 2 lam_i about one radius below it,
    while the radius follows from continuity (R / sqrt 2 far below a hovering
    rotor); the freestream carries it aft (mu). Needs flow down through the
    disk (lam_fs + lam_i > 0).

    Returns
    -------
    dict with the inputs, momentum inflow (lam, lam_i, lam_h, scale), wake skew
    angle chi [deg], tip vortex Gamma_hat, Gamma [m^2/s], bound circulation
    gamma_r(x), the path arrays age [rad], r, z, xc (R units) and core rc
    (R units), and the first blade passage (age 2 pi / N): miss_z [m]
    (negative = below the disk), miss_c (in tip chords), miss_r (r/R),
    rc_miss [m]
    '''
    if CT <= 0:
        raise ValueError('PrescribedWake: the rotor has no thrust (CT <= 0), so no tip vortex wake')
    if turns <= 0 or dpsi <= 0:
        raise ValueError('PrescribedWake: need turns > 0 and dpsi > 0')
    if not W > 0:
        raise ValueError('PrescribedWake: the rotor speed must be positive (it is %g rpm)'
                         % (W * 60.0 / (2.0 * np.pi)))
    if model not in WAKE_MODELS:
        raise ValueError('PrescribedWake: model must be one of %s' % sorted(WAKE_MODELS))
    N = int(N)
    lam_h = HoverInflow(CT)
    try:
        lam = ForwardInflow(CT, mu, lam_fs)
    except RuntimeError:
        raise ValueError('PrescribedWake: momentum inflow did not converge (vortex ring state?)')
    lam_i = lam - lam_fs
    p = dict(CT=float(CT), sigma=float(sigma), twist=float(twist), N=N, mu=float(mu),
             lam_fs=float(lam_fs), scale=lam_i / lam_h)
    if model != 'landgrebe':
        p['model'] = model
    if model == 'helix':
        if lam <= 0 or lam_i <= 0:
            raise ValueError('PrescribedWake: the momentum helix needs flow down through the '
                             'disk (lam = %.4f); use one of the fitted wakes here' % lam)
        p['lam_i'] = float(lam_i)
        p['helix'] = _helix_table(float(lam_fs), float(lam_i))

    gamma_r, G_hat, x_peak = TipVortexStrength(x, dCT, N)
    WR = W * R
    Gamma = G_hat * W * R ** 2
    age = np.arange(0.0, 2.0 * np.pi * turns + 1e-9, np.deg2rad(dpsi))
    r, z, xc = _path(p, age)
    rc0 = rc0_c * c_tip
    rc = CoreRadius(age, Gamma, W, rc0, nu, a1)
    a_b = 2.0 * np.pi / N
    r_b, z_b, _ = _path(p, a_b)
    rc_b = float(CoreRadius(a_b, Gamma, W, rc0, nu, a1))

    wake = dict(params=p, model=model, CT=CT, sigma=sigma, N=N, R=R, W=W, WR=WR, c_tip=c_tip,
                twist=twist, mu=mu, lam_fs=lam_fs, lam=lam, lam_i=lam_i, lam_h=lam_h,
                scale=p['scale'], chi=np.degrees(np.arctan2(mu, lam)),
                x=np.asarray(x, dtype=float), x0=float(np.min(x)), gamma_r=gamma_r,
                Gamma_hat=G_hat, Gamma=Gamma, x_peak=x_peak, turns=turns, dpsi=dpsi,
                age=age, r=r, z=z, xc=xc, rc=rc / R, rc0=rc0, nu=nu, a1=a1,
                miss_age=a_b, miss_z=float(z_b) * R, miss_c=float(z_b) * R / c_tip,
                miss_r=float(r_b), rc_miss=rc_b)

    if verbose:
        far = _path(p, 200.0)
        if model == 'helix':
            print('  Prescribed wake: momentum helix (the tip vortex rides on the ideal slipstream)')
        else:
            print('  Prescribed wake: %s hover tip vortex, induced part scaled by '
                  'lam_i/lam_h = %.3f' % ('Landgrebe' if model == 'landgrebe' else 'Kocurek-Tangler',
                                          p['scale']))
        print('  mu = %.4f   lam = %.5f (freestream %.5f, induced %.5f)   lam_h = %.5f   '
              'wake skew chi = %.1f deg' % (mu, lam, lam_fs, lam_i, lam_h, wake['chi']))
        print('  tip vortex Gamma = %.4f m^2/s (Gamma/(W R^2) = %.5f, peak bound '
              'circulation at r/R = %.2f)' % (Gamma, G_hat, x_peak))
        print('  core radius: %.2f mm at release, %.2f mm at the first blade passage, '
              '%.2f mm after %g turns' % (rc0 * 1e3, rc_b * 1e3, rc[-1] * 1e3, turns))
        print('  first blade passage (age %.0f deg): vortex %.1f mm %s the disk (%.2f tip chords) '
              'at r/R = %.3f' % (np.degrees(a_b), abs(z_b) * R * 1e3,
                                 'below' if z_b < 0 else 'above', abs(wake['miss_c']), r_b))
        print('  far wake: r/R -> %.3f, descent %.4f R per rad, aft drift %.4f R per rad'
              % (far[0], -(far[1] - _path(p, 199.0)[1]), mu))
    return wake


def Filaments(wake, psi0=0.0):
    '''
    Tip vortex polylines of all blades at the instant blade 0 is at azimuth
    psi0 [rad] (blade k at psi0 + 2 pi k / N). A vortex point of age a left
    blade k when it was at psi_k - a:
        x = r(a) cos(psi_k - a) + xc(a),  y = r(a) sin(psi_k - a),  z = z(a)
    Returns an array (N, n_age, 3) in R units, hub frame.
    '''
    N = wake['N']
    psi_k = psi0 + 2.0 * np.pi * np.arange(N) / N
    rel = psi_k[:, None] - wake['age'][None, :]
    r, z, xc = wake['r'], wake['z'], wake['xc']
    return np.stack([r * np.cos(rel) + xc, r * np.sin(rel),
                     np.broadcast_to(z, rel.shape)], axis=-1)

'''
Blade-vortex interaction (BVI): where a blade passes over an older tip
vortex during one revolution, the miss distance and the crossing angle.

BVIMap  every crossing, the closest one and the strong ones

Overview in Aerodynamics.py, section 6.
'''
import numpy as np

from Wake.PrescribedWake import Filaments


# ------------------------------------------------------------------------------
# Blade-vortex interaction
# ------------------------------------------------------------------------------
def BVIMap(wake, n_psi=72, max_turns=2.0, verbose=False):
    '''
    Blade-vortex crossings over one revolution. For each azimuth of blade 0
    the tip vortices (up to max_turns old) are projected on the disk plane;
    where one crosses the blade (r between the root cutout and the tip) the
    crossing is recorded with:
        miss   = height of the vortex above the blade [m] (negative = below)
        angle  = angle between vortex and blade in the disk plane [deg]
                 (0 = parallel, the strongest, most impulsive interaction)
    Strong BVI: |miss| < 1 tip chord and angle < 30 deg.

    Returns dict of arrays psi [deg], r (r/R), miss [m], miss_c [tip chords],
    angle [deg], age [deg], blade; plus count, n_strong and the closest one.
    '''
    N, x0 = wake['N'], wake['x0']
    keep = wake['age'] <= 2.0 * np.pi * max_turns + 1e-9
    age = wake['age'][keep]
    out = {k: [] for k in ('psi', 'r', 'miss', 'angle', 'age', 'blade')}
    for psi_b in np.arange(int(n_psi)) * 2.0 * np.pi / int(n_psi):
        F = Filaments(wake, psi_b)[:, keep]
        e = np.array([np.cos(psi_b), np.sin(psi_b), 0.0])
        n = np.array([-np.sin(psi_b), np.cos(psi_b), 0.0])
        d = F @ n
        P0, P1, d0, d1 = F[:, :-1], F[:, 1:], d[:, :-1], d[:, 1:]
        cross = (d0 * d1 <= 0.0) & (d0 != d1)
        cross[0, age[1:] < 0.5] = False          # blade 0's own fresh vortex
        k, j = np.nonzero(cross)
        t = d0[k, j] / (d0[k, j] - d1[k, j])
        pt = P0[k, j] + t[:, None] * (P1[k, j] - P0[k, j])
        along = pt @ e
        ok = (along >= x0) & (along <= 1.0)
        seg = (P1[k, j] - P0[k, j])[:, :2]
        cosang = np.abs(seg @ e[:2]) / np.maximum(np.linalg.norm(seg, axis=1), 1e-12)
        out['psi'].append(np.full(ok.sum(), np.degrees(psi_b)))
        out['r'].append(along[ok])
        out['miss'].append(pt[ok, 2] * wake['R'])
        out['angle'].append(np.degrees(np.arccos(np.clip(cosang[ok], 0.0, 1.0))))
        out['age'].append(np.degrees(age[j[ok]] + t[ok] * (age[j[ok] + 1] - age[j[ok]])))
        out['blade'].append(k[ok])
    res = {key: np.concatenate(v) if v else np.empty(0) for key, v in out.items()}
    res['miss_c'] = res['miss'] / wake['c_tip']
    strong = (np.abs(res['miss_c']) < 1.0) & (res['angle'] < 30.0)
    res['strong'] = strong
    res['count'], res['n_strong'] = int(len(res['psi'])), int(strong.sum())
    if res['count']:
        i = int(np.argmin(np.abs(res['miss'])))
        res['closest'] = dict(psi=res['psi'][i], r=res['r'][i], miss=res['miss'][i],
                              miss_c=res['miss_c'][i], angle=res['angle'][i])
    else:
        res['closest'] = None
    if verbose:
        print('  blade-vortex crossings (vortices up to %g turns old, %d blade positions): %d'
              % (max_turns, n_psi, res['count']))
        c = res['closest']
        if c is not None:
            print('  closest: %.1f mm (%.2f tip chords) %s the blade at psi = %.0f deg, r/R = %.2f, '
                  'crossing angle %.0f deg' % (abs(c['miss']) * 1e3, abs(c['miss_c']),
                                               'below' if c['miss'] < 0 else 'above',
                                               c['psi'], c['r'], c['angle']))
        if res['n_strong']:
            ps = res['psi'][strong]
            print('  strong BVI (|miss| < 1 c, within 30 deg of parallel): %d crossings, '
                  'psi %.0f to %.0f deg' % (res['n_strong'], ps.min(), ps.max()))
        else:
            print('  strong BVI (|miss| < 1 c, within 30 deg of parallel): none')
    return res

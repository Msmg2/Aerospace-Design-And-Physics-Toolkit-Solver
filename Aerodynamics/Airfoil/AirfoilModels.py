'''
The two ways to define an airfoil (section data).

Airfoil       simple parameters: linear lift curve up to Cl_max, drag
              polynomial Cd0 + Cd1 alpha + Cd2 alpha^2
AirfoilTable  tabulated polars: Cl, Cd, Cm against alpha at one or more
              Reynolds numbers (PolarFiles.py reads them from XFOIL, XFLR5
              or CSV files)
_polar_fit    the straight line fitted to the lift curve of one polar (lift
              slope, zero-lift angle, Cm0, Cl_max), for the linear wing
              methods, and how an end of the table without a stall is
              continued (_extensions)

Both return a plain dict ('kind' = 'simple' or 'table'). The coefficients are
looked up from it in SectionLookup.py.

Part of the Aerodynamics folder; overview in Aerodynamics.py, section 3.
'''
import numpy as np


# ------------------------------------------------------------------------------
# Airfoil (section) data
# ------------------------------------------------------------------------------
def Airfoil(a0=2.0 * np.pi, alpha_L0=0.0, Cm0=0.0, Cl_max=1.4,
            tc=0.12, x_tc=0.3, Cd0=0.01, Cd1=0.0, Cd2=0.5, name='simple'):
    '''
    Section data from simple parameters (linear lift curve).

    Parameters
    ----------
    a0       : section lift slope [1/rad] (thin airfoil theory: 2 pi)
    alpha_L0 : zero-lift angle [deg] (negative for positive camber)
    Cm0      : pitching moment coefficient about the quarter chord
    Cl_max   : maximum section lift coefficient
    tc       : thickness / chord
    x_tc     : chordwise position of max thickness / chord
    Cd0, Cd1, Cd2 : section drag polynomial Cd = Cd0 + Cd1 alpha + Cd2 alpha^2
               (alpha in rad); used by the rotor code (BEM.py), the wing
               methods use a skin friction build-up instead
    name     : label only

    Returns
    -------
    dict with kind = 'simple' and the parameters above
    '''
    for key, val in (('a0', a0), ('Cl_max', Cl_max), ('tc', tc)):
        if val <= 0:
            raise ValueError('Airfoil: %s must be positive' % key)
    if not (0.0 < x_tc < 1.0):
        raise ValueError('Airfoil: x_tc must be in (0, 1)')
    if Cd0 < 0 or Cd2 < 0:
        raise ValueError('Airfoil: Cd0 and Cd2 must be >= 0')
    return dict(kind='simple', name=name, a0=float(a0), alpha_L0=float(alpha_L0),
                Cm0=float(Cm0), Cl_max=float(Cl_max), tc=float(tc), x_tc=float(x_tc),
                Cd0=float(Cd0), Cd1=float(Cd1), Cd2=float(Cd2))


def _extensions(alpha, Cl, Cd, i_min, i_max, a0):
    '''
    How each end of one polar (alpha [rad] ascending) is continued past the
    table when the polar does not stall at that end (SectionLookup._polar_eval):
    Cl along the fitted lift slope a0 from the last point, Cd along a parabola
    in alpha fitted to the attached branch (shifted to meet the last point),
    up to an estimated stall where |Cl| equals the largest |Cl| of the other
    end (the mirror image about zero lift). Past that, the post-stall model
    starts as it does at a stalled end.

    Returns (low, high): None for an end that stalls in the table, or whose
    |Cl| the other end does not exceed (then the stall is put at that end);
    else dict(slope=a0, drag=parabola coefficients (np.polyval, alpha in
    rad), a_x [rad], cl_x, cd_x: the estimated stall).
    '''
    a_br, cd_br = alpha[i_min:i_max + 1], Cd[i_min:i_max + 1]
    drag = np.zeros(3)                            # no usable trend: Cd stays at its end value
    if a_br.size >= 3:
        fit = np.polyfit(a_br, cd_br, 2)
        if fit[0] > 0.0:
            drag = fit

    def end(i, target):
        a_e, cl_e, cd_e = alpha[i], Cl[i], Cd[i]
        a_x = a_e + (target - cl_e) / a0
        cd_x = max(cd_e + np.polyval(drag, a_x) - np.polyval(drag, a_e), float(np.min(Cd)))
        return dict(slope=float(a0), drag=drag, a_x=float(a_x), cl_x=float(target), cd_x=float(cd_x))

    low = end(0, -Cl[i_max]) if (i_min == 0 and -Cl[i_max] < Cl[0] - 1e-9) else None
    high = end(alpha.size - 1, -Cl[i_min]) if (i_max == alpha.size - 1 and -Cl[i_min] > Cl[-1] + 1e-9) \
        else None
    return low, high


def _polar_fit(alpha, Cl, Cd, Cm):
    '''
    Linear properties of one polar (alpha [rad] ascending): the attached
    branch runs from the lowest Cl below the stall to the highest Cl.
        a0, aL0 : least squares line through the points from 3 deg below to
                  7 deg above the zero-lift angle
        Cm0     : Cm at the zero-lift angle;  Cl_max, a_stall: highest Cl
        stalled, stalled_low : the polar stalls in the table at its high
                  (low) end
        ext_low, ext_high    : how an end without a stall is continued past
                  the table (_extensions)
    '''
    near = np.abs(alpha) <= np.deg2rad(30.0)      # not the second lift peak of the stalled plate
    if np.sum(near) < 3:
        near = np.ones(alpha.size, dtype=bool)
    i_max = int(np.argmax(np.where(near, Cl, -np.inf)))
    i_min = int(np.argmin(np.where(near, Cl, np.inf)[:i_max + 1]))
    a, cl = alpha[i_min:i_max + 1], Cl[i_min:i_max + 1]
    if a.size < 3:
        raise ValueError('polar: the lift does not rise with the angle of attack')
    rising = np.maximum.accumulate(cl) + 1e-9 * np.arange(a.size)
    if cl[0] <= 0.0 <= cl[-1]:
        aL0 = float(np.interp(0.0, rising, a))
    else:                                         # no zero crossing: extend the first points
        k = min(5, a.size)
        slope, icpt = np.polyfit(a[:k], cl[:k], 1)
        aL0 = -icpt / slope if slope > 0 else a[0]
    use = (a >= aL0 - np.deg2rad(3.0)) & (a <= aL0 + np.deg2rad(7.0))
    if np.sum(use) < 3:
        use = cl <= cl[0] + 0.6 * (cl[-1] - cl[0])
    if np.sum(use) < 3:
        use = np.ones(a.size, dtype=bool)
    slope, icpt = np.polyfit(a[use], cl[use], 1)
    if slope <= 0:
        raise ValueError('polar: the lift does not rise with the angle of attack')
    aL0 = -icpt / slope
    ext_low, ext_high = _extensions(alpha, Cl, Cd, i_min, i_max, slope)
    return dict(a0=float(slope), aL0=float(aL0), Cm0=float(np.interp(aL0, alpha, Cm)),
                Cl_max=float(Cl[i_max]), a_stall=float(alpha[i_max]), Cl_min=float(Cl[i_min]),
                Cd_min=float(np.min(Cd)), stalled=bool(i_max < alpha.size - 1),
                stalled_low=bool(i_min > 0), ext_low=ext_low, ext_high=ext_high,
                cl_branch=rising, cd_branch=Cd[i_min:i_max + 1].copy())


def AirfoilTable(alpha=None, Re=None, Cl=None, Cd=None, Cm=None, tc=0.12, x_tc=0.3,
                 name='table', polars=None):
    '''
    Section data from tabulated polars: Cl, Cd and Cm against the angle of
    attack at one or more Reynolds numbers.

    Give either a rectangular table
        alpha        : angles of attack [deg], shape (n_alpha,)
        Re           : Reynolds numbers, shape (n_Re,)
        Cl, Cd, Cm   : coefficients, shape (n_Re, n_alpha) (Cm may be None;
                       with a single Reynolds number shape (n_alpha,) is
                       accepted too)
    or  polars = [dict(Re=..., alpha=[deg], Cl=[...], Cd=[...], Cm=[...])],
    where every polar has its own angles (the way XFOIL writes them, see
    LoadPolar; 'Cm' may be missing).
    tc, x_tc : thickness / chord and its chordwise position

    How the table is used
    ---------------------
    * between Reynolds numbers: linear in log(Re); outside the tabulated
      Reynolds numbers the nearest polar is used. Without a Reynolds number
      the polar with the highest one is used.
    * outside the tabulated angles: past an end where the polar stalls in
      the table, continued to +-90 deg with the Viterna-Corrigan flat plate
      model (continuous at the last tabulated point, Cd = CD_FLAT at 90 deg),
      and with the flat plate Cl = sin(2 a), Cd = 2 sin^2(a) in reverse flow
      (rotor blades). Past an end that has no stall (a sweep that starts at
      0 deg, say) the attached flow is continued first: Cl along the fitted
      lift slope and Cd along the table's drag trend, up to an estimated
      stall where |Cl| reaches the largest |Cl| of the other end; the
      post-stall model starts there (_extensions). The solvers add a note to
      their log when they use angles in such a continuation
      (SectionLookup.ExtensionNote).
    * wing methods (linear in alpha): every polar gets a straight line fitted
      to its lift curve (_polar_fit): a0, alpha_L0, Cm0, and Cl_max = its
      highest Cl. A polar that ends before the stall therefore gives a low
      Cl_max ('stalled' False in its fit).

    Returns
    -------
    dict with kind = 'table', name, tc, x_tc, Re (ascending array) and
    polars = [dict(Re, alpha [rad], Cl, Cd, Cm, fit)]
    '''
    if polars is None:
        alpha = np.asarray(alpha, dtype=float)
        Re = np.atleast_1d(np.asarray(Re, dtype=float))
        shape = (Re.size, alpha.size)
        tables = {}
        for key, arr in (('Cl', Cl), ('Cd', Cd), ('Cm', np.zeros(shape) if Cm is None else Cm)):
            arr = np.asarray(arr, dtype=float)
            if arr.shape != shape and not (Re.size == 1 and arr.shape == (alpha.size,)):
                raise ValueError('AirfoilTable: %s must have shape (n_Re, n_alpha) = %s, not %s'
                                 % (key, shape, arr.shape))
            tables[key] = arr.reshape(shape)
        polars = [dict(Re=Re[i], alpha=alpha, Cl=tables['Cl'][i], Cd=tables['Cd'][i],
                       Cm=tables['Cm'][i]) for i in range(Re.size)]
    if not polars:
        raise ValueError('AirfoilTable: at least one polar is needed')
    out = []
    for p in sorted(polars, key=lambda p: float(p['Re'])):
        re_p = float(p['Re'])
        a = np.asarray(p['alpha'], dtype=float).ravel()
        cl = np.asarray(p['Cl'], dtype=float).ravel()
        cd = np.asarray(p['Cd'], dtype=float).ravel()
        cm = np.zeros_like(a) if p.get('Cm') is None else np.asarray(p['Cm'], dtype=float).ravel()
        where = 'AirfoilTable %s, Re = %.3g' % (name, re_p)
        if re_p <= 0:
            raise ValueError('%s: the Reynolds number must be positive' % where)
        if not (a.size == cl.size == cd.size == cm.size):
            raise ValueError('%s: alpha, Cl, Cd and Cm must have the same length' % where)
        a, first = np.unique(a, return_index=True)            # sorted, duplicates dropped
        cl, cd, cm = cl[first], cd[first], cm[first]
        if a.size < 4:
            raise ValueError('%s: at least 4 angles of attack are needed' % where)
        if np.any(cd <= 0) or not np.all(np.isfinite(np.concatenate([a, cl, cd, cm]))):
            raise ValueError('%s: Cd must be positive and every value a number' % where)
        if out and np.isclose(re_p, out[-1]['Re'], rtol=1e-6):
            raise ValueError('%s: this Reynolds number is given twice' % where)
        try:
            fit = _polar_fit(np.deg2rad(a), cl, cd, cm)
        except ValueError as err:
            raise ValueError('%s: %s' % (where, str(err).replace('polar: ', '')))
        out.append(dict(Re=re_p, alpha=np.deg2rad(a), Cl=cl, Cd=cd, Cm=cm, fit=fit))
    return dict(kind='table', name=name, tc=float(tc), x_tc=float(x_tc), polars=out,
                Re=np.array([p['Re'] for p in out]))

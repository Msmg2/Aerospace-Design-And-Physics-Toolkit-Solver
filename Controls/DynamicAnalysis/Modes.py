'''
The modes of a linear model: modal decomposition (the AE695 project's
pattern), the mode numbers, and the names of the aircraft modes.

modal_decomposition(A, scale, knorm)
    Eigen-decomposition in a fixed order: complex pairs first (the upper
    half-plane member, then its conjugate; larger frequency first), then the
    real eigenvalues in ascending order. Every right eigenvector is scaled so
    that its component knorm (default: its largest, after dividing every state
    by scale) is 1. Returns dict(lam, V, W, Vr, Ar, R):
        V, W   right eigenvectors (columns) and left eigenvectors (rows of W),
               W = V^-1, so that W A V = diag(lam)
        Vr, Ar real modal form A = Vr Ar Vr^-1, with 2x2 blocks
               [sigma omega; -omega sigma] for the complex pairs
        R      residues R_k = V_k W_k, so that expm(A t) = SUM exp(lam_k t) R_k
mode_numbers(lam)
    sigma, omega_d, omega_n, zeta, period, time to half (stable) or to double
    (unstable), time constant, cycles to half amplitude (Nelson Example 4.3:
    t_1/2 = ln 2 / |sigma|, P = 2 pi / omega_d, N_1/2 = t_1/2 / P)
modes(A, display)
    One mode per complex pair or real eigenvalue, with its numbers and its
    shape: the eigenvector in display states (angles), scaled so the largest
    is 1 at phase 0
name_longitudinal(modes), name_lateral(modes)
    The usual names when the roots have the usual layout; otherwise named by
    what moves:
        longitudinal  the angle-of-attack share |alpha| / (|alpha| + |u/u0|)
                      sorts a mode into the short-period family (above 0.5)
                      or the phugoid family. An oscillatory mode is "short
                      period" or "phugoid"; a real one "pitch subsidence /
                      divergence" or "speed subsidence / divergence"
        lateral       a complex pair is the "Dutch roll" (of two pairs, the one
                      with more sideslip; the other is the "roll-spiral
                      oscillation"); of the real roots the fastest is "roll",
                      the slowest "spiral", any others "directional
                      subsidence / divergence"

Overview in AircraftStability.py.
'''
import numpy as np

LN2 = float(np.log(2.0))


def modal_decomposition(A, scale=None, knorm=None):
    '''See the module notes.'''
    A = np.asarray(A, dtype=float)
    n = A.shape[0]
    lam0, V0 = np.linalg.eig(A)
    size = max(1.0, float(np.max(np.abs(lam0))))
    is_c = np.abs(lam0.imag) > 1e-10 * size
    cp = sorted([i for i in range(n) if is_c[i] and lam0[i].imag > 0], key=lambda i: -lam0[i].imag)
    rl = sorted([i for i in range(n) if not is_c[i]], key=lambda i: lam0[i].real)
    s = np.ones(n) if scale is None else np.asarray(scale, dtype=float)

    def norm(v):
        k = knorm if knorm is not None else int(np.argmax(np.abs(v / s)))
        return v / v[k]
    lam, cols = [], []
    for i in cp:
        v = norm(V0[:, i])
        lam += [lam0[i], np.conj(lam0[i])]
        cols += [v, np.conj(v)]
    for i in rl:
        lam.append(complex(lam0[i].real, 0.0))
        cols.append(np.real(norm(V0[:, i])) + 0j)
    lam = np.array(lam)
    V = np.column_stack(cols)
    W = np.linalg.inv(V)
    Vr, Ar = np.zeros((n, n)), np.zeros((n, n))
    i = 0
    while i < n:
        if abs(lam[i].imag) > 0:
            Vr[:, i], Vr[:, i + 1] = V[:, i].real, V[:, i].imag
            Ar[i:i + 2, i:i + 2] = [[lam[i].real, lam[i].imag], [-lam[i].imag, lam[i].real]]
            i += 2
        else:
            Vr[:, i] = V[:, i].real
            Ar[i, i] = lam[i].real
            i += 1
    return dict(lam=lam, V=V, W=W, Vr=Vr, Ar=Ar, R=[np.outer(V[:, k], W[k, :]) for k in range(n)])


def mode_numbers(lam):
    '''
    dict(sigma, omega_d [rad/s], omega_n [rad/s], zeta, period [s], t_half,
    t_double, tau [s], N_half) of an eigenvalue; nan where it does not apply.
    '''
    sigma, wd = float(np.real(lam)), abs(float(np.imag(lam)))
    wn = float(abs(lam))
    nan = float('nan')
    t_half = LN2 / -sigma if sigma < 0 else nan
    period = 2.0 * np.pi / wd if wd > 0 else nan
    return dict(sigma=sigma, omega_d=wd, omega_n=wn, zeta=-sigma / wn if wn > 0 else nan, period=period,
                t_half=t_half, t_double=LN2 / sigma if sigma > 0 else nan, tau=-1.0 / sigma if sigma < 0 else nan,
                N_half=t_half / period if (wd > 0 and sigma < 0) else nan)


def modes(A, display):
    '''
    The modes of A: [dict(lam (the upper half-plane member of a pair), pair
    (bool), index (column of the decomposition), vector (the right
    eigenvector), shape {label: complex}, numbers...)] in the decomposition's
    order, plus the decomposition itself: (modes, decomposition).

    display(vector, lam) -> {label: complex}: the eigenvector in display
    states (for example u/u0, alpha, theta), any scale; the shape is it scaled
    so that its largest entry is 1 at phase 0.
    '''
    dec = modal_decomposition(A)
    out, k = [], 0
    lam = dec['lam']
    while k < len(lam):
        pair = abs(lam[k].imag) > 0
        v = dec['V'][:, k]
        shape = display(v, lam[k])
        labels = list(shape)
        vals = np.array([shape[l] for l in labels])
        big = vals[int(np.argmax(np.abs(vals)))]
        shape = {l: complex(x / big) if abs(big) > 0 else complex(x) for l, x in zip(labels, vals)}
        out.append(dict(lam=complex(lam[k]), pair=pair, index=k, vector=v, shape=shape, **mode_numbers(lam[k])))
        k += 2 if pair else 1
    return out, dec


def _share(shape, keys):
    total = sum(abs(x) for x in shape.values())
    return sum(abs(shape[k]) for k in keys) / total if total > 0 else 0.0


def _number(names):
    '''repeated names get a number: "x", "x 2", ...'''
    seen = {}
    out = []
    for n in names:
        seen[n] = seen.get(n, 0) + 1
        out.append(n if seen[n] == 1 else '%s %d' % (n, seen[n]))
    return out


def name_longitudinal(modes, alpha_key, speed_key):
    '''Name the longitudinal modes in place (see the module notes); returns modes.'''
    for m in modes:
        a, u = abs(m['shape'][alpha_key]), abs(m['shape'][speed_key])
        m['alpha_share'] = a / (a + u) if a + u > 0 else 0.0
    names = []
    for m in modes:
        sp = m['alpha_share'] > 0.5
        if m['pair']:
            names.append('short period' if sp else 'phugoid')
        else:
            stable = m['sigma'] < 0
            names.append(('pitch ' if sp else 'speed ') + ('subsidence' if stable else 'divergence'))
    # of two oscillatory modes in one family, the faster keeps the plain name
    order = sorted(range(len(modes)), key=lambda i: -modes[i]['omega_n'])
    renamed = dict(zip(order, _number([names[i] for i in order])))
    for i, m in enumerate(modes):
        m['name'] = renamed[i]
    return modes


def name_lateral(modes, beta_key):
    '''Name the lateral modes in place (see the module notes); returns modes.'''
    pairs = [m for m in modes if m['pair']]
    reals = sorted([m for m in modes if not m['pair']], key=lambda m: -abs(m['lam']))
    for m in modes:
        m['beta_share'] = _share(m['shape'], [beta_key])
    if len(pairs) == 1:
        pairs[0]['name'] = 'Dutch roll'
    elif len(pairs) >= 2:
        ranked = sorted(pairs, key=lambda m: -m['beta_share'])
        ranked[0]['name'] = 'Dutch roll'
        for m in ranked[1:]:
            m['name'] = 'roll-spiral oscillation'
    if reals:
        reals[0]['name'] = 'roll'
    if len(reals) >= 2:
        reals[-1]['name'] = 'spiral'
    for m in reals[1:-1]:
        m['name'] = 'directional ' + ('subsidence' if m['sigma'] < 0 else 'divergence')
    names = _number([m['name'] for m in modes])
    for m, n in zip(modes, names):
        m['name'] = n
    return modes

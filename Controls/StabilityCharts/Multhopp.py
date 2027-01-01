'''
Pitching moment of a body of revolution in the flow around the wing
(Multhopp's strip method).

upwash_gradient   d(local flow angle) / d(alpha) ahead of the wing, Nelson
                  Fig. 2.13 curves (a) and (b)
lamb_k2_k1        apparent mass factor k2 - k1 of a body (Nelson Fig. 2.12,
                  here Lamb's exact prolate spheroid)
multhopp_moment   Cm0 and Cm_alpha of a body (Nelson eqs. 2.29 and 2.31,
                  Gudmundsson eqs. 24-107 and 24-108)

Overview in AircraftStability.py.
'''
import numpy as np

# Nelson Fig. 2.13, read off the printed chart; x measured from the wing
# leading edge to the centre of a body segment, divided by the wing root chord:
#   (a) segments ahead of the wing,  (b) the segment next to the leading edge
UPWASH_A_X = (0.05, 0.10, 0.20, 0.30, 0.50, 0.75, 1.00, 1.50, 2.00, 4.00)
UPWASH_A = (2.05, 1.85, 1.60, 1.45, 1.30, 1.18, 1.12, 1.05, 1.02, 1.00)
UPWASH_B_X = (0.05, 0.10, 0.20, 0.30, 0.40, 0.60, 0.80, 1.00)
UPWASH_B = (4.00, 3.60, 3.05, 2.70, 2.48, 2.20, 2.05, 1.95)


def upwash_gradient(x_over_c, next_to_wing=False):
    '''
    d(local flow angle) / d(alpha) = 1 + d(upwash) / d(alpha) at a distance
    x ahead of the wing leading edge, x_over_c = x / root chord (Nelson
    Fig. 2.13): curve (b) for the segment next to the leading edge, curve (a)
    elsewhere. Far ahead it tends to 1; outside the chart the end value is
    held.
    '''
    if next_to_wing:
        return float(np.interp(x_over_c, UPWASH_B_X, UPWASH_B))
    return float(np.interp(x_over_c, UPWASH_A_X, UPWASH_A))


def lamb_k2_k1(fineness):
    '''
    Apparent mass factor k2 - k1 of a body of fineness ratio L / D (Nelson
    Fig. 2.12), from Lamb's exact result for a prolate spheroid (0.778 at
    L / D = 4, 0.94 at 10; Gudmundsson's fit gives 0.857 at 5.46, this 0.854).
    '''
    f = float(fineness)
    if f <= 1.0:
        return 0.0
    e = np.sqrt(1.0 - 1.0 / f ** 2)
    L = np.log((1.0 + e) / (1.0 - e))
    a0 = 2.0 * (1.0 - e ** 2) / e ** 3 * (0.5 * L - e)
    b0 = 1.0 / e ** 2 - (1.0 - e ** 2) / (2.0 * e ** 3) * L
    return float(b0 / (2.0 - b0) - a0 / (2.0 - a0))


def multhopp_moment(edges, widths, x_le, x_te, c_root, l_h, deps, k2_k1, angle0, S, c):
    '''
    Pitching moment of a body in the flow around the wing, Multhopp's strip
    method (Nelson eqs. 2.29 and 2.31; Gudmundsson eqs. 24-107, 24-108):
        Cm0      = (k2 - k1) / (36.5 S c) SUM w^2 (alpha_0w + i_f) dx
        Cm_alpha = 1 / (36.5 S c) SUM w^2 (d beta / d alpha) dx   [per deg]
    The body is cut into segments between the stations edges [m] (measured
    along the flight direction, aft positive, ascending); w = mean width of
    a segment: widths holds the width at every edge (the mean of the two is
    used) or one width per segment. d beta / d alpha is
        upwash_gradient, curve (a), ahead of the wing, curve (b) for the
        segment next to the leading edge, 0 under the wing, and
        x / l_h (1 - d eps / d alpha) behind it, x from the trailing edge.

    x_le, x_te : the wing's leading and trailing edge at the body [m]; None
                 when the body is outside the wing's span (no upwash or
                 downwash: d beta / d alpha = 1 along the whole body)
    c_root     : wing (root) chord [m];  l_h: trailing edge to the tail's
                 aerodynamic centre [m] (no tail: the end of the body)
    deps       : d eps / d alpha at the tail
    angle0     : alpha_0w + i_f [deg] of every segment: the body's local
                 angle when the wing gives no lift (array or number)
    S, c       : reference area and chord

    Returns dict(Cm0, Cm_alpha (per rad), Cm_alpha_deg, rows) with rows =
    [dict(x, dx, w, region, gradient)] for the log.
    '''
    edges = np.asarray(edges, dtype=float)
    widths = np.asarray(widths, dtype=float)
    dx = np.diff(edges)
    xc = 0.5 * (edges[1:] + edges[:-1])
    w = widths if widths.size == dx.size else 0.5 * (widths[1:] + widths[:-1])
    angle0 = np.broadcast_to(np.asarray(angle0, dtype=float), xc.shape)
    grad, region = np.zeros_like(xc), []
    ahead = np.where(edges[1:] <= x_le + 1e-9)[0] if x_le is not None else np.zeros(0, dtype=int)
    last = ahead[-1] if ahead.size else None
    for i, x in enumerate(xc):
        if x_le is None:
            grad[i] = 1.0
            region.append('no wing')
        elif x < x_le:
            grad[i] = upwash_gradient((x_le - x) / c_root, next_to_wing=(i == last))
            region.append('next to the wing' if i == last else 'ahead')
        elif x <= x_te:
            region.append('under the wing')
        else:
            grad[i] = (x - x_te) / max(l_h, 1e-9) * (1.0 - deps)
            region.append('behind')
    k = 1.0 / (36.5 * S * c)
    Cm0 = k2_k1 * k * float(np.sum(w ** 2 * angle0 * dx))
    Cma_deg = k * float(np.sum(w ** 2 * grad * dx))
    return dict(Cm0=Cm0, Cm_alpha=float(np.degrees(Cma_deg)), Cm_alpha_deg=Cma_deg,
                rows=[dict(x=float(a), dx=float(b), w=float(d), region=r, gradient=float(g))
                      for a, b, d, r, g in zip(xc, dx, w, region, grad)])

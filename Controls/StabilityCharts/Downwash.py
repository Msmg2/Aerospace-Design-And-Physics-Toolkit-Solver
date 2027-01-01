'''
Downwash at a horizontal tail and sidewash at a vertical tail.

downwash_gradient   d eps / d alpha: DATCOM 4.4.1 or the simple 2 CL_a / (pi AR)
fin_sidewash        eta_v (1 + d sigma / d beta) of a fin (Nelson Section 2.6,
                    from DATCOM)

The DATCOM downwash formula is the form quoted by Roskam (Airplane Design
VI) and Nicolai; it is not in the books of Books/Past, so it was not checked
against a page here.

Overview in AircraftStability.py.
'''
import numpy as np

DOWNWASH_MODELS = {'datcom': 'DATCOM (tail position)', 'simple': 'Simple 2 CL / (π AR)'}


def downwash_gradient(model, CL_alpha, AR, taper, sweep_c4, b, l_H, h_H):
    '''
    d eps / d alpha at a horizontal tail behind a wing.

    'simple' : 2 CL_alpha / (pi AR) (elliptic wing, far behind it)
    'datcom' : DATCOM 4.4.1 (low speed):
        d eps / d alpha = 4.44 [K_A K_lambda K_H sqrt(cos sweep_c4)]^1.19
        K_A = 1 / AR - 1 / (1 + AR^1.7),  K_lambda = (10 - 3 taper) / 7,
        K_H = (1 - |h_H / b|) / (2 l_H / b)^(1/3)
    l_H = distance from the wing root quarter chord to the tail's quarter
    MAC point along x, h_H = its height above the wing root chord plane [m];
    b = wing span; sweep_c4 [rad]. A tail ahead of the wing (l_H <= 0) sees
    no downwash.
    '''
    if l_H <= 0:
        return 0.0
    if model == 'simple':
        return 2.0 * CL_alpha / (np.pi * AR)
    if model != 'datcom':
        raise ValueError('downwash model must be one of %s' % ', '.join(DOWNWASH_MODELS))
    K_A = 1.0 / AR - 1.0 / (1.0 + AR ** 1.7)
    K_l = (10.0 - 3.0 * taper) / 7.0
    K_H = max(1.0 - abs(h_H / b), 0.0) / (2.0 * l_H / b) ** (1.0 / 3.0)
    return float(4.44 * (K_A * K_l * K_H * np.sqrt(max(np.cos(sweep_c4), 0.0))) ** 1.19)


def fin_sidewash(S_v, S, sweep_c4, z_w, d, AR):
    '''
    eta_v (1 + d sigma / d beta) of a vertical tail (Nelson Section 2.6,
    from DATCOM):
        0.724 + 3.06 (S_v / S) / (1 + cos sweep_c4) + 0.4 z_w / d + 0.009 AR
    z_w = height of the wing root quarter chord below the fuselage axis [m]
    (positive down), d = fuselage depth [m], sweep_c4 [rad] and AR of the wing.
    '''
    return 0.724 + 3.06 * (S_v / S) / (1.0 + np.cos(sweep_c4)) + 0.4 * z_w / d + 0.009 * AR

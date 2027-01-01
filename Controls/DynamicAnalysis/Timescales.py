'''
The three timescales of the aircraft dynamics (the AE341 notes), to set
beside every mode's own time constant and period:

    T1 = sqrt(Iyy / (q S c))   pitch rotation          (order 1 s)
    T2 = V / g                 speed and flight path   (order 10 s)
    T3 = H / V                 climb (H: the ceiling or the cruise altitude)
                               (order 100 s)

timescales(Iyy, q, S, c, V, H, g) -> dict(T1, T2, T3, H)
mode_times(modes) -> [dict(name, tau (1 / |sigma|), period)] for the chart

Overview in AircraftStability.py.
'''
import numpy as np


def timescales(Iyy, q, S, c, V, H, g):
    '''the AE341 timescales [s]; T3 is nan when H is not positive'''
    return dict(T1=float(np.sqrt(Iyy / (q * S * c))), T2=float(V / g),
                T3=float(H / V) if H and H > 0 else float('nan'), H=float(H or 0.0))


def mode_times(modes):
    '''every mode's time constant 1 / |sigma| (growth or decay) and period [s] (nan if not oscillatory)'''
    return [dict(name=m['name'], tau=1.0 / abs(m['sigma']) if m['sigma'] != 0 else float('inf'),
                 period=m['period'], stable=m['sigma'] < 0) for m in modes]

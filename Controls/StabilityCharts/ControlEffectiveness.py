'''
Effectiveness of a plain control surface (elevator, rudder, aileron).

flap_effectiveness   tau = d(alpha) / d(delta), Nelson Fig. 2.21

Overview in AircraftStability.py.
'''
import numpy as np

# Nelson Fig. 2.21: control surface area / lifting surface area -> tau, measured
# in pixels on the printed chart at 300 dots per inch (about 0.5 %). The chart ends
# at 0.7; the points above it rise to 1 for an all-moving surface.
TAU_RATIO = (0.0, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00)
TAU_VALUE = (0.0, 0.070, 0.151, 0.254, 0.333, 0.401, 0.464, 0.515, 0.561, 0.604, 0.678, 0.745, 0.800, 0.86, 0.93, 1.00)


def flap_effectiveness(ratio):
    '''
    tau = d(alpha) / d(delta) of a plain flap, from the ratio of the control
    surface's chord (or area) to the lifting surface's (Nelson Fig. 2.21).
    Gives 0.56 at 0.35 and 0.37 at 0.18, where Nelson reads 0.55 and 0.36
    by eye in Examples 3.1 and 2.4.
    '''
    return float(np.interp(np.clip(ratio, 0.0, 1.0), TAU_RATIO, TAU_VALUE))

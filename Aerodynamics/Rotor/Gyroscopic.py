'''
Gyroscopic moment of a spinning rotor on a rotating airframe.

Overview in Aerodynamics.py, section 5.
'''
import numpy as np


# ------------------------------------------------------------------------------
# Simulator mode (edgewise forward flight)     (WHAT IS THE SOURCE OF THIS)
# ------------------------------------------------------------------------------
def GyroscopicMoment(I_rotor, W, omega_body, axis=(0.0, 0.0, 1.0)):
    '''
    Gyroscopic moment of a spinning rotor on the airframe [N m].

    I_rotor    : polar moment of inertia of the rotor [kg m^2]
    W          : rotor speed [rad/s], positive counter-clockwise about axis
    omega_body : airframe angular velocity [rad/s] (same frame as axis)
    The rotor angular momentum is H = I_rotor W axis; turning it with the
    airframe needs dH/dt = omega x H, so the moment on the airframe is
    -omega x H.
    '''
    axis = np.asarray(axis, dtype=float)
    H = I_rotor * W * axis / np.linalg.norm(axis)
    return -np.cross(np.asarray(omega_body, dtype=float), H)

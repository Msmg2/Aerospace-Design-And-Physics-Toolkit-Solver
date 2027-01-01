'''
BEM.py: entry file for the rotor and propeller code (blade element
(momentum) theory). It holds no calculation code. The functions sit in the
Rotor/ folder and are imported below under their old names, so BEM.Design,
BEM.Simulation, BEM.DESIGN_MODELS, ... work as before.

The notes on this code (the plan, what is implemented, terminology,
coefficients and the shaft frame) are in Aerodynamics.py, section 5, and the
map of the Rotor/ files is in its section 1.

python BEM.py runs the example: a small lift rotor in every design model,
a trim and a simulator case.
'''
import numpy as np

# names the old BEM.py imported from Aerodynamics.py and MomentumCode.py
from Common.Numerics import _trapz
from Airfoil.AirfoilModels import Airfoil
from Airfoil.SectionLookup import SectionCoefficients, LiftSlope, SectionDrag, _section
from MomentumCode import AxialInflow, ForwardInflow, FigureOfMerit

# Rotor/, in reading order
from Rotor.BladeElements import _check_speed, _blade, MU_AIR, _reynolds, _axial_section, _tip_loss
from Rotor.DesignResults import _design_results
from Rotor.UniformInflow import UniformInflow
from Rotor.BEMT import NonUniformInflow
from Rotor.MomentumProfile import KAPPA, MomentumProfile
from Rotor.WorkInProgress import WorkInProgress
from Rotor.ModelNames import DESIGN_MODELS
from Rotor.DesignMode import Design, DesignTrim
from Rotor.InflowModels import (INFLOW_MODELS, MS_HARMONICS, ManglerSquire, ManglerSquireShape,
                                ManglerSquireLoadType, PittPeters)
from Rotor.Simulation import Simulation
from Rotor.Gyroscopic import GyroscopicMoment


if __name__ == '__main__':
    # Example: a 0.38 m two-bladed lift rotor at 3500 rpm, sea level
    foil = Airfoil(a0=5.73, alpha_L0=-2.0, Cl_max=1.3, Cd0=0.011, Cd2=0.6)
    W = 3500.0 * 2.0 * np.pi / 60.0
    blade = dict(n=50, N=2, airfoil=foil, c=0.055, twist=-15.0, tap=0.6, R=0.38, rcut=0.06)
    for model in DESIGN_MODELS:
        Design(model, W, 15.0, verbose=True, **blade)
        print()
    DesignTrim(80.0, 'bemt_tip', W, verbose=True, **blade)
    print()
    Simulation(W, (15.0, 0.0, 0.0), V=15.0, alpha_s=-5.0, verbose=True, **blade)

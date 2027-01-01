'''
RotorWake.py: entry file for the rotor wake code (a prescribed tip vortex
wake). It holds no calculation code. The functions sit in the Wake/ folder
and are imported below under their old names, so RW.PrescribedWake,
RW.DiskInflow, RW.WAKE_MODELS, ... work as before.

The notes on this code (what is implemented, why it is crude, units and
frames) are in Aerodynamics.py, section 6, and the map of the Wake/ files is
in its section 1.

python RotorWake.py runs the example: the BEM example lift rotor in hover and
at 10 m/s edgewise.
'''
import numpy as np

# names the old RotorWake.py imported from MomentumCode.py
from Common.Numerics import _trapz
from MomentumCode import ForwardInflow, HoverInflow

# Wake/, in reading order
from Wake.TipVortex import ALPHA_L, NU_AIR, TipVortexStrength, CoreRadius
from Wake.HoverFits import LandgrebeHover, KocurekTanglerHover
from Wake.PrescribedWake import WAKE_MODELS, _helix_table, _path, PrescribedWake, Filaments
from Wake.InducedVelocity import BiotSavart, _segments, WakeVelocity, DiskInflow
from Wake.BVI import BVIMap
from Wake.WakeTube import WakePath, InWake, TubeVelocity


if __name__ == '__main__':
    # Example: the BEM example lift rotor (0.38 m, 2 blades, 3500 rpm) in
    # hover and at 10 m/s edgewise
    from Aerodynamics import Airfoil
    import BEM
    foil = Airfoil(a0=5.73, alpha_L0=-2.0, Cl_max=1.3, Cd0=0.011, Cd2=0.6)
    W = 3500.0 * 2.0 * np.pi / 60.0
    blade = dict(n=40, N=2, airfoil=foil, c=0.055, twist=-15.0, tap=0.6, R=0.38, rcut=0.06)
    op = BEM.DesignTrim(80.0, 'bemt_tip', W, **blade)
    for V in (0.0, 10.0):
        print('V = %g m/s edgewise' % V)
        wake = PrescribedWake(op['CT'], op['sigma'], op['x'], op['dCT'], 2, 0.38, 0.055 * 0.6,
                              -15.0, W, mu=V / (W * 0.38), verbose=True)
        DiskInflow(wake, op['x'][op['x'] <= 0.98], verbose=True)
        BVIMap(wake, verbose=True)
        print()

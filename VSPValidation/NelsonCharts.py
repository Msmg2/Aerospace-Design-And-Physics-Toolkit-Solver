'''
The charts ADAPTS reads its control numbers from, measured again on the printed page.

compare()                 every measured point against ADAPTS's function: the items of Stage 4
yaw_theory(AR, eta)       Cn / (CL Cl) of ailerons by lifting-line theory

ADAPTS keeps three charts of Nelson's book as tables: the flap effectiveness (Fig. 2.21), the yaw
factor of the ailerons (Fig. 3.12) and the dihedral effect (Fig. 3.11, used in Stage 3). For
this file the pages were rendered at 300 dots per inch, and the middle of every curve was measured in
pixels between the lines of the frame (2026-12-23). A line of the drawing is 5 pixels thick:
the values are good to about 0.5 %, those at a flap ratio of 0.05, where the curve is steep, to
2 %. The book is not needed to run this. The tables of ADAPTS had been read by eye and were up to 19 % off; since
the correction of STAB-7 they come from the same measurement, so this check now guards them.

The yaw factor. Nelson's Table 3.4 has Cn_da = 2 K CL Cl_da, and so had ADAPTS before the correction
of STAB-6. But the K of the chart is the whole ratio Cn / (CL Cl), as lifting-line theory gives it (Pearson, NACA
Technical Note 589, 1937, equation 41 and Table IX: 3 / (pi AR) for an elliptical wing, with the
rolling moment of both ailerons). The factor 2 counted it twice.

Overview in VSPValidation.py.
'''
import numpy as np

import AdaptsAircraft                                      # noqa: F401  (puts the folders of ADAPTS on the path)
from StabilityCharts.ControlEffectiveness import flap_effectiveness
from StabilityCharts.WingLateral import aileron_yaw_factor, dihedral_effect

# Fig. 2.21: control area / surface area -> tau
FLAP = {0.05: 0.151, 0.10: 0.255, 0.15: 0.334, 0.20: 0.402, 0.25: 0.465, 0.30: 0.515, 0.35: 0.561, 0.40: 0.604, 0.50: 0.678, 0.60: 0.745, 0.65: 0.772}
# Fig. 3.12: (aspect ratio, inboard edge of the aileron) -> K
YAW = {(4, 0.02): -0.2389, (4, 0.25): -0.2403, (4, 0.50): -0.2451, (4, 0.75): -0.2570, (4, 0.90): -0.2747,
       (6, 0.02): -0.1650, (6, 0.25): -0.1667, (6, 0.50): -0.1726, (6, 0.75): -0.1882, (6, 0.85): -0.2046,
       (8, 0.02): -0.1207, (8, 0.25): -0.1212, (8, 0.50): -0.1260, (8, 0.75): -0.1393, (8, 0.90): -0.1643}
# Fig. 3.11: (taper, aspect ratio) -> Cl_beta / dihedral [1/deg^2]
DIHEDRAL = {(1.0, 4.0): -168.6e-6, (1.0, 6.0): -222.6e-6, (1.0, 7.8): -256.2e-6, (0.5, 4.0): -161.1e-6, (0.5, 6.0): -210.4e-6, (0.5, 7.8): -240.4e-6,
            (0.0, 4.0): -137.4e-6, (0.0, 6.0): -173.7e-6, (0.0, 7.8): -186.7e-6}

# NACA TN 589, Table IX, taper 0.5: yawing over rolling moment at CL = 1, ailerons from eta to the tip
THEORY_ETA = (0.2, 0.4, 0.6, 0.8)
THEORY = {4: (0.246, 0.249, 0.258, 0.286), 6: (0.166, 0.169, 0.177, 0.204), 8: (0.126, 0.128, 0.136, 0.162)}


def compare():
    '''[dict(what 'chart', case: the figure, airfoil None, label, quantity, adapts, vsp: the printed value, diff)]'''
    out = []

    def add(figure, label, ours, printed):
        out.append(dict(what='chart', case=figure, airfoil=None, label=label, quantity='Fig. %s' % figure, adapts=float(ours), vsp=float(printed), diff=float(ours / printed - 1.0)))
    for r, v in FLAP.items():
        add('2.21', 'Flap effectiveness, ratio %.2f' % r, flap_effectiveness(r), v)
    for (AR, eta), v in YAW.items():
        add('3.12', 'Yaw factor, aspect ratio %d, from %.0f %% span' % (AR, 100 * eta), aileron_yaw_factor(AR, eta), v)
    for (taper, AR), v in DIHEDRAL.items():
        add('3.11', 'Dihedral effect, taper %g, aspect ratio %g' % (taper, AR), dihedral_effect(AR, taper) / np.degrees(1.0) ** 2, v)
    return out


def yaw_theory(AR, eta):
    '''Cn / (CL Cl), negative (adverse); in 1 / AR between the aspect ratios of the table, and beyond them.'''
    v = [np.interp(eta, THEORY_ETA, THEORY[a]) * a for a in (4, 6, 8)]
    return -float(np.interp(AR, (4, 6, 8), v) / AR)

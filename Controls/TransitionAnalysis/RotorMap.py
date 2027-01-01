'''
A lift rotor in forward flight: its forces and moments at any collective,
speed, in-plane flow and axial flow, quickly.

RotorMap(hover, air)          hover: the group's HoverAnalysis.HoverRotor
    .loads(theta, W, U, Vz, rho)   T, Q, H, Y, roll, pitch of rotors at these
                              conditions (arrays, one entry per rotor)
    .thrust_limit(...)        the largest thrust there

How it works
------------
The loads come from the simulator (Rotor.SimulationBatch, without cyclic pitch)
at the nodes of a grid over the collective (1 deg), the advance ratio mu = U / (W R)
(0.02) and the axial flow lam = Vz / (W R) (0.01, positive in climb), and are
interpolated with a cubic in each direction. A node is computed the first time
it is needed and kept: without Reynolds number effects the coefficients depend on
nothing else, so one map serves every altitude and rotor speed. (A tabulated
airfoil keeps the Reynolds number of the design's rotor speed and altitude.)
H, Y and the hub moments grow in proportion to mu, so they are kept per unit of
mu; T and Q are even in mu.

Joined to the hover analysis (Stage 3)
--------------------------------------
Stage 3 takes thrust, torque and their slopes with the climb speed from the
design-mode model, which has a tip loss; the simulator has none and gives a few per
cent more thrust. So that both analyses agree at zero speed, every node gets
    CT = CT_sim + D(theta) + E(theta) lam       (the same for CQ)
with D, E the difference between the two models at mu = 0, in value and in slope
(climb side), and the side forces and hub moments are scaled by the ratio of the
two thrusts, as in Stage 3. The tip loss found in hover is thus kept at every
speed. Close to zero thrust the two models differ for other reasons (part of the
blade pushes up and part of it down) and an unloaded rotor in fast flight has
none of that, so the correction fades out between 15 % and 5 % of the rotor's largest
hover thrust. (Deep in stall, where the simulator finds no periodic solution at
mu = 0, there is no correction either.)

Overview in AircraftStability.py.
'''
import numpy as np

from Rotor.SimulationBatch import SimulationBatch, BATCH_INFLOW

KEYS = ('T', 'Q', 'H', 'Y', 'roll', 'pitch')
THETA = np.arange(-10.0, 45.1, 1.0)               # collectives of the grid [deg]
D_MU, D_LAM = 0.02, 0.01
MU_0 = 0.005                                      # the first node stands for mu = 0 (as Stage 3's edgewise slopes)
N_MU, K_ZERO, N_LAM = 27, 14, 47                  # mu up to 0.52; lam from -0.14 to 0.32 (node K_ZERO is lam = 0)
MU_MAX = (N_MU - 3) * D_MU                        # the largest advance ratio used
LIMIT_STEP = 2                                    # the largest thrust is searched on every second collective


def _lagrange(t):
    '''weights (n, 4) of the cubic through the nodes -1, 0, 1, 2 at t (0 to 1 between the middle two)'''
    return np.stack([-t * (t - 1.0) * (t - 2.0) / 6.0, (t + 1.0) * (t - 1.0) * (t - 2.0) / 2.0,
                     -(t + 1.0) * t * (t - 2.0) / 2.0, (t + 1.0) * t * (t - 1.0) / 6.0], axis=-1)


class RotorMap:
    '''See the module notes.'''

    def __init__(self, hover, air):
        self.hover, self.air = hover, tuple(air)
        self.R, self.A = hover.R, hover.A
        self.inflow = hover.inflow if hover.inflow in BATCH_INFLOW else 'drees'
        # a rotor controlled by its speed keeps its collective: the grid is moved so that it is a node
        self.theta = THETA if hover.control == 'collective' else THETA + (hover.theta - np.round(hover.theta))
        shape = (self.theta.size, N_MU, N_LAM)
        self.table = np.full(shape + (len(KEYS),), np.nan)
        self.have = np.zeros(shape, dtype=bool)
        self._join, self._limit = {}, {}
        self.nodes, self.marched = 0, 0
        lo, hi = hover.sweep.min() - 1e-9, hover.sweep.max() + 1e-9
        self.searched = np.nonzero((self.theta >= lo) & (self.theta <= hi))[0][::LIMIT_STEP]
        c = hover.blade
        c_75 = c['c'] * (1.0 - (1.0 - c['tap']) * (0.75 * self.R - c['rcut']) / (self.R - c['rcut']))
        # the polar moment of inertia of the rotor per unit of air density (from the Lock number, as Stage 3)
        self.I_rotor = c['N'] * air[0] * hover._lift_slope(hover.W, self.air, c_75) * c_75 * self.R ** 4 / hover.gamma

    # --- the nodes ----------------------------------------------------------------
    def _simulate(self, theta, mu, lam, march=True):
        h = self.hover
        r = SimulationBatch(theta, mu, lam, inflow=self.inflow, gamma=h.gamma, nu_beta=h.nu_beta, n_psi=h.STEPS, W=h.W,
                            rho=self.air[0], a_sound=self.air[1], mu_air=self.air[2], march=march, **h.blade)
        self.nodes += len(np.atleast_1d(theta))
        self.marched += r['marched']
        return np.stack([r['CT'], r['CQ'], r['CX'] / mu, r['CY'] / mu, r['CL'] / mu, r['CM'] / mu], axis=-1)

    def _joins(self, wanted):
        '''(D_T, E_T, D_Q, E_Q, ratio) of the collectives (indices) wanted, see the module notes'''
        new = [i for i in np.unique(wanted) if i not in self._join]
        if new:
            h, lam = self.hover, D_LAM * np.arange(-2, 3)
            T_top = h._collectives(self.air, 0.0)[2]
            sim = self._simulate(np.repeat(self.theta[new], 5), np.full(5 * len(new), MU_0), np.tile(lam, len(new)), march=False)
            sim = sim.reshape(len(new), 5, len(KEYS))
            WR = h.W * self.R
            f = self.air[0] * self.A * WR ** 2
            for i, s in zip(new, sim):
                th = self.theta[i]
                T0, Q0 = h.axial(th, h.W, self.air, 0.0)
                ok = np.isfinite(T0) and np.isfinite(Q0) and T0 > 0 and np.all(np.isfinite(s[:, :2]))
                if ok:
                    dV = 0.02 * float(np.sqrt(T0 / (2.0 * self.air[0] * self.A)))
                    (T1, Q1), (T2, Q2) = h.axial(th, h.W, self.air, dV), h.axial(th, h.W, self.air, 2.0 * dV)
                    slope = [(-3.0 * a + 4.0 * b - c) / (2.0 * dV) for a, b, c in ((T0, T1, T2), (Q0, Q1, Q2))]
                    ok = np.all(np.isfinite(slope))
                if not ok:
                    self._join[i] = None
                    continue
                own = (s[0, :2] - 8.0 * s[1, :2] + 8.0 * s[3, :2] - s[4, :2]) / (12.0 * D_LAM)
                T_s = s[2, 0] * f
                fade = min(max((min(T_s, T0) / T_top - 0.05) / 0.10, 0.0), 1.0)
                fade = fade * fade * (3.0 - 2.0 * fade)
                self._join[i] = (fade * (T0 / f - s[2, 0]), fade * (slope[0] * WR / f - own[0]),
                                 fade * (Q0 / (f * self.R) - s[2, 1]), fade * (slope[1] * WR / (f * self.R) - own[1]),
                                 1.0 + fade * (T0 / T_s - 1.0) if T_s > 0 else 1.0)
        out = []
        for i in wanted:                          # without thrust in the design mode: no tip loss to add
            j = self._join[i]
            out.append(j if j is not None else (0.0, 0.0, 0.0, 0.0, 1.0))
        return np.array(out)

    def need(self, i, j, k, march=True):
        '''compute the nodes (index arrays) that are not there yet (march: see SimulationBatch)'''
        flat = np.unique(np.ravel_multi_index((i.ravel(), j.ravel(), k.ravel()), self.have.shape))
        flat = flat[~self.have.ravel()[flat]]
        if flat.size == 0:
            return
        i, j, k = np.unravel_index(flat, self.have.shape)
        lam = (k - K_ZERO) * D_LAM
        v = self._simulate(self.theta[i], np.where(j == 0, MU_0, j * D_MU), lam, march)
        J = self._joins(i)
        v[:, 0] += J[:, 0] + J[:, 1] * lam
        v[:, 1] += J[:, 2] + J[:, 3] * lam
        v[:, 2:] *= J[:, 4:5]
        self.table[i, j, k] = v
        self.have[i, j, k] = march | np.isfinite(v[:, 0])

    def prepare(self, theta, mu, lam):
        '''compute the nodes of a box of (low, high) ranges in one go (quicker than one by one)'''
        i = np.nonzero((self.theta > theta[0] - 1.0) & (self.theta < theta[1] + 1.0))[0]
        j = np.arange(0, min(int(np.ceil(mu / D_MU)) + 2, N_MU))
        k = np.arange(max(int(np.floor(lam[0] / D_LAM)) + K_ZERO - 1, 0), min(int(np.ceil(lam[1] / D_LAM)) + K_ZERO + 2, N_LAM))
        self.need(*np.meshgrid(i, j, k, indexing='ij'))

    def _cell(self, pos, n):
        '''the four nodes and weights round the positions pos (in steps) of an axis of n nodes'''
        base = np.clip(np.floor(pos).astype(int), 1, n - 3)
        return base[:, None] + np.arange(-1, 3), _lagrange(pos - base)

    # --- the loads ------------------------------------------------------------------
    def coefficients(self, theta, mu, lam):
        '''(n, 6): CT, CQ and H, Y, roll, pitch per unit of mu, at arrays of n conditions'''
        x = np.asarray(theta, dtype=float) - self.theta[0]
        near = np.round(x)
        x = np.where(np.abs(x - near) < 1e-9, near, x)
        i, wi = self._cell(x, self.theta.size)
        mu = np.asarray(mu, dtype=float) / D_MU
        base = np.floor(mu).astype(int)
        j, wj = base[:, None] + np.arange(-1, 3), _lagrange(mu - base)
        j = np.abs(j)                             # (even in mu: the node before 0 is the one after it)
        k, wk = self._cell(np.asarray(lam, dtype=float) / D_LAM + K_ZERO, N_LAM)
        if self.hover.control == 'rpm':            # (one collective: only its own node is needed)
            i, wi = i[:, 1:2] + np.round(x - i[:, 1])[:, None].astype(int), np.ones((x.size, 1))
        I, J, K = i[:, :, None, None], j[:, None, :, None], k[:, None, None, :]
        if not np.all(self.have[I, J, K]):
            self.need(*np.broadcast_arrays(I, J, K))
        w = wi[:, :, None, None] * wj[:, None, :, None] * wk[:, None, None, :]
        return np.einsum('nijk,nijkq->nq', w, self.table[I, J, K])

    def loads(self, theta, W, U, Vz, rho):
        '''
        dict of KEYS (T, H, Y [N]; Q, roll, pitch [N m]) at the collectives theta
        [deg], speeds W [rad/s], in-plane and axial flow U, Vz [m/s] (arrays) and
        the density rho; H, Y, roll and pitch are given per m/s of U. mu: the
        advance ratios. ValueError outside the map.
        '''
        theta, W, U, Vz = (np.atleast_1d(np.asarray(v, dtype=float)) for v in np.broadcast_arrays(theta, W, U, Vz))
        WR = W * self.R
        mu, lam = U / WR, Vz / WR
        if np.any(mu > MU_MAX) or np.any(lam < (1 - K_ZERO) * D_LAM) or np.any(lam > (N_LAM - K_ZERO - 3) * D_LAM):
            raise ValueError('rotor %s: too much flow for its speed (advance ratio %.2f, axial flow ratio %.2f)'
                             % (self.hover.name, np.max(mu), lam[np.argmax(np.abs(lam))]))
        if np.any(theta < self.theta[1] - 1e-9) or np.any(theta > self.theta[-2]):
            raise ValueError('rotor %s: needs a collective of %.1f deg, outside %g to %g deg'
                             % (self.hover.name, theta[np.argmax(np.abs(theta - 17.0))], self.theta[1], self.theta[-2]))
        c = self.coefficients(theta, mu, lam)
        f = rho * self.A * WR ** 2
        return dict(T=c[:, 0] * f, Q=c[:, 1] * f * self.R, H=c[:, 2] * f / WR, Y=c[:, 3] * f / WR,
                    roll=c[:, 4] * f * self.R / WR, pitch=c[:, 5] * f * self.R / WR, mu=mu)

    def thrust_limit(self, U, Vz, rho, rpm_max=None):
        '''the largest thrust [N] of rotors in the flow U, Vz (arrays): over the collective sweep, or at rpm_max'''
        h = self.hover
        U, Vz = np.atleast_1d(U).astype(float), np.atleast_1d(Vz).astype(float)
        if h.control == 'rpm':
            if h.rpm_max is None:
                return np.full(U.shape, np.inf)
            return self.loads(np.full(U.shape, h.theta), np.full(U.shape, h.rpm_max * 2.0 * np.pi / 60.0), U, Vz, rho)['T']
        WR = h.W * self.R
        # the largest CT at the four corners of the cell of (mu, lam), kept, and linear between them
        x, y = np.minimum(U / WR, MU_MAX) / (2.0 * D_MU), Vz / WR / (2.0 * D_LAM)
        out = np.zeros(U.shape)
        for n in range(U.size):
            a, b = int(np.floor(x[n])), int(np.floor(y[n]))
            for da in (0, 1):
                for db in (0, 1):
                    w = (x[n] - a if da else a + 1 - x[n]) * (y[n] - b if db else b + 1 - y[n])
                    if w > 1e-12:
                        out[n] += w * self._highest(a + da, b + db)
        return out * rho * self.A * WR ** 2

    def _highest(self, a, b):
        if (a, b) not in self._limit:
            j, k = min(2 * a, N_MU - 1), int(np.clip(K_ZERO + 2 * b, 0, N_LAM - 1))
            i = self.searched
            self.need(i, np.full(i.size, j), np.full(i.size, k), march=False)
            self._limit[(a, b)] = float(np.nanmax(self.table[i, j, k, 0]))
        return self._limit[(a, b)]

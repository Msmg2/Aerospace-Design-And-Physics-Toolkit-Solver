'''
What flies in the performance analyses: the weight, the drag polar and the propulsion
of a design with a main wing.

Airplane(mass, polar, propulsion, ...)
    .CL_max(h, config), .stall_speed(h, config)
    .drag(V, h, L, config)       drag [N] while the surfaces carry the lift L [N]
    .parabola(V, h, config)      CD = CD0 + k CL^2 fitted to the polar, and the drag area
                                 of everything that is not the main wing
    .lift_at_drag(D, V, h)       the lift coefficient at which the drag is D
    .thrust(V, h)                thrust and shaft power of the propellers at full power
    .ground(h, config, CL)       lift and drag coefficients while rolling

The polar is the whole-aircraft build-up of Main.aircraft_polar. It is worked out at
sea level for a few speeds and interpolated in between; at another altitude the speed
with the same Reynolds number is used, so one set serves every speed and altitude (the
Mach number is then that of the sea-level speed).

Take-off and landing have their own CL_max and extra drag when they are typed; their
drag then comes from the parabola, because the polar stops at the clean stall.
'''
import numpy as np

import Aerodynamics as AE

G = 9.80665
CONFIGS = {'clean': 'Clean', 'take-off': 'Take-off', 'landing': 'Landing'}
KNOT = 1.15                                       # ratio between two speeds the polar is worked out at
FIT_TO = 0.8                                      # the parabola is fitted up to this share of CL_max


def _rising(pol):
    '''(CL, CD) of a polar up to its largest lift, the CL never falling (as in MissionPlanner.Drag)'''
    top = int(np.argmax(pol['CL'])) + 1
    return np.maximum.accumulate(pol['CL'][:top]), pol['CD'][:top]


class Airplane:
    '''
    mass       : [kg]
    polar      : function (V [m/s], h [m]) -> dict(alpha [deg], CL, CD (arrays), S_ref [m^2],
                 CL_max, f_other [m^2] = drag area of everything but the main wing)
    propulsion : Propulsion (Thrust.py), or None
    f_extra    : extra drag area [m^2] (the mission's: stopped rotors, gear)
    flaps      : {'take-off': (CL_max or None, extra CD), 'landing': the same}
    typed      : dict(CD0, k, CL_max) that replace the polar's; None = the polar's
    AR         : aspect ratio of the main wing (only for its span)
    knots      : dict that keeps the polars worked out, for another Airplane with the same polar
    '''

    def __init__(self, mass, polar, propulsion=None, f_extra=0.0, flaps=None, typed=None, AR=np.nan, knots=None):
        self.mass, self.W = float(mass), float(mass) * G
        self.propulsion, self.f_extra, self.AR = propulsion, float(f_extra), float(AR)
        self.flaps = {'clean': (None, 0.0), 'take-off': (None, 0.0), 'landing': (None, 0.0), **(flaps or {})}
        self.typed = {k: (typed or {}).get(k) for k in ('CD0', 'k', 'CL_max')}
        self._polar, self._knots, self._fits, self._stall = polar, {} if knots is None else knots, {}, {}
        self.S = float(self._knot(20)['S_ref'])

    # --- the air and the polar --------------------------------------------------------
    @staticmethod
    def air(h):
        '''(rho [kg/m^3], mu [Pa s])'''
        _, _, rho, mu, _ = AE.ISA(h)
        return rho, mu

    def rho(self, h):
        return self.air(h)[0]

    def _knot(self, i):
        '''the polar at sea level and the speed KNOT^i'''
        if i not in self._knots:
            self._knots[i] = self._polar(KNOT ** i, 0.0)
        return self._knots[i]

    def polar_at(self, V, h):
        '''the polar at V and h, interpolated over the logarithm of the speed'''
        i, w = (v.item() for v in self._place(V, h))
        a = self._knot(i)
        if w < 1e-9:
            return a
        b = self._knot(i + 1)
        return dict(alpha=a['alpha'], S_ref=a['S_ref'],
                    **{k: (1.0 - w) * a[k] + w * b[k] for k in ('CL', 'CD', 'CL_max', 'f_other')})

    def _place(self, V, h):
        '''(knot below, weight of the one above) of a speed or an array of speeds'''
        (rho, mu), (rho_0, mu_0) = self.air(h), self.air(0.0)
        x = np.log(np.maximum(np.asarray(V, dtype=float) * rho / mu * mu_0 / rho_0, 1.0)) / np.log(KNOT)
        i = np.floor(x + 1e-12).astype(int)
        return i, np.maximum(x - i, 0.0)

    def CD(self, CL, V, h):
        '''the drag coefficient (extra drag area included) at CL and V, numbers or arrays; past the stall: that at the stall'''
        CL, V = np.broadcast_arrays(np.asarray(CL, dtype=float), np.asarray(V, dtype=float))
        i, w = self._place(V, h)
        out = np.zeros(CL.shape)
        for j in np.unique(i):
            at = i == j
            a, b = (np.interp(CL[at], *_rising(self._knot(int(j) + n))) for n in (0, 1))
            out[at] = (1.0 - w[at]) * a + w[at] * b
        return out + self.f_extra / self.S

    # --- lift -----------------------------------------------------------------------
    def CL_max(self, h, config='clean'):
        '''the largest lift coefficient: typed for the configuration, or clean at the stall speed'''
        own = self.flaps[config][0]
        if own is not None:
            return float(own)
        if self.typed['CL_max'] is not None:
            return float(self.typed['CL_max'])
        key = round(h, 3)
        if key not in self._stall:
            V = 15.0
            for _ in range(4):                    # (CL_max hardly changes with the speed)
                top = float(self.polar_at(V, h)['CL_max'])
                if not top > 0:
                    raise ValueError('Performance: the main wing gives no largest lift coefficient')
                V = float(np.sqrt(2.0 * self.W / (self.rho(h) * self.S * top)))
            self._stall[key] = top
        return self._stall[key]

    def stall_speed(self, h, config='clean', n=1.0):
        '''[m/s] at the load factor n'''
        return float(np.sqrt(2.0 * n * self.W / (self.rho(h) * self.S * self.CL_max(h, config))))

    def parabolic(self, config='clean'):
        '''True when the drag comes from the parabola: typed CD0 or k, or flaps'''
        CL, CD = self.flaps[config]
        return CL is not None or CD != 0.0 or self.typed['CD0'] is not None or self.typed['k'] is not None

    # --- drag -----------------------------------------------------------------------
    def parabola(self, V, h, config='clean'):
        '''
        dict(CD0, k, f_other): CD = CD0 + k CL^2 of the whole aircraft on its wing area, the
        extra drag area and the flaps' drag included; f_other [m^2] is the part of
        CD0 S that does not belong to the main wing. Typed CD0 and k replace the fitted ones.
        '''
        key = (round(V, 6), round(h, 3))
        if key not in self._fits:
            pol = self.polar_at(V, h)
            CL = np.linspace(0.0, FIT_TO * pol['CL_max'], 41)
            k, CD0 = np.polyfit(CL ** 2, self.CD(CL, V, h), 1)
            self._fits[key] = float(CD0), float(k), float(pol['f_other']) + self.f_extra
        CD0, k, f_other = self._fits[key]
        if self.typed['CD0'] is not None:
            CD0 = float(self.typed['CD0'])
            f_other = min(f_other, CD0 * self.S)
        if self.typed['k'] is not None:
            k = float(self.typed['k'])
        return dict(CD0=CD0 + self.flaps[config][1], k=k, f_other=f_other)

    def drag(self, V, h, L=None, config='clean'):
        '''drag [N] at the lift L [N] (None: the weight)'''
        L = self.W if L is None else L
        qS = 0.5 * self.rho(h) * V ** 2 * self.S
        if self.parabolic(config):
            p = self.parabola(V, h, config)
            return float(p['CD0'] * qS + p['k'] * L ** 2 / qS)
        return float(self.CD(L / qS, V, h)) * qS

    def lift_at_drag(self, D, V, h):
        '''the lift coefficient (up to the stall) at which the drag is D [N]; nan when D is below the least drag'''
        qS = 0.5 * self.rho(h) * V ** 2 * self.S
        if self.typed['CD0'] is not None or self.typed['k'] is not None:
            p = self.parabola(V, h)
            left = (D / qS - p['CD0']) / p['k']
            return float(min(np.sqrt(left), self.CL_max(h))) if left >= 0 else np.nan
        CL = np.linspace(0.0, self.CL_max(h), 201)
        CD = self.CD(CL, V, h)
        low = int(np.argmin(CD))                  # (from the least drag up)
        rising = np.maximum.accumulate(CD[low:])
        return float(np.interp(D / qS, rising, CL[low:])) if D / qS >= rising[0] else np.nan

    def ground(self, V, h, config='clean', CL=None):
        '''(CL, CD) while rolling: CL typed, or that of the level aircraft (angle of attack 0)'''
        if CL is None:
            pol = self.polar_at(V, h)
            CL = float(np.interp(0.0, pol['alpha'], pol['CL']))
        p = self.parabola(V, h, config)
        return float(CL), float(p['CD0'] + p['k'] * CL ** 2)

    # --- thrust -----------------------------------------------------------------------
    def thrust(self, V, h):
        '''dict(T [N], P [W], limited (True: by the motors)) at full power; zeros without propellers'''
        if self.propulsion is None:
            return dict(T=0.0, P=0.0, limited=False)
        return self.propulsion.full(V, self.rho(h))

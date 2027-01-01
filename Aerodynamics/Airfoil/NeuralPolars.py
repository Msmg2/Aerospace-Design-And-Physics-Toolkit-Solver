'''
Polars of a section outline, made with NeuralFoil: what a polar file from XFOIL gives,
without running XFOIL.

NeuralPolars        shape + Reynolds numbers -> polars for AirfoilTable, and notes about them
SuggestReynolds     round Reynolds numbers that cover a range
_first_stall        where the lift, past the stall, is back at its highest value

The outline comes from AirfoilShapes.py, ShapeFit.py turns it into 18 numbers and
NeuralNetwork.py works out the coefficients.

Part of the Aerodynamics folder; overview in Aerodynamics.py, section 3.
'''
import numpy as np

from Airfoil.AirfoilShapes import NormaliseShape
from Airfoil.ShapeFit import KulfanFit, FitError
from Airfoil.NeuralNetwork import NeuralFoil

CONF_MIN = 0.8                                    # confidence below which the ends of a polar are cut
STALL_DROP = 0.05                                 # fall of Cl that makes a peak of the lift curve a stall
WORST_FIT = 0.005                                 # part of the chord: a note when the 18 numbers miss more


def SuggestReynolds(low, high):
    '''The Reynolds numbers 1, 2 and 5 times a power of ten that cover low to high.'''
    if not 0.0 < low <= high:
        raise ValueError('SuggestReynolds: need 0 < low <= high')
    steps = np.array([m * 10.0 ** e for e in range(2, 10) for m in (1.0, 2.0, 5.0)])
    first = max(int(np.searchsorted(steps, low * (1.0 + 1e-9), side='right')) - 1, 0)
    last = min(int(np.searchsorted(steps, high * (1.0 - 1e-9))), steps.size - 1)
    return [float(v) for v in steps[first:last + 1]]


def _first_stall(lift):
    '''
    How many points of a lift curve to keep, going outwards from zero lift: up to where the
    lift, after a stall (a fall of STALL_DROP below the highest value so far), is back at that
    value. A thin section at a low Reynolds number does this at 20 deg or so, as a stalled
    plate; AirfoilTable takes the highest Cl of a polar for its stall, which would be there.
    '''
    top, fallen = -np.inf, False
    for i, value in enumerate(lift):
        if fallen and value >= top:
            return i
        fallen = fallen or value < top - STALL_DROP
        top = max(top, value)
    return len(lift)


def NeuralPolars(xy, Re, alpha=(-15.0, 20.0, 0.5), n_crit=9.0, xtr_upper=1.0, xtr_lower=1.0,
                 conf_min=CONF_MIN):
    '''
    Polars of a shape at one or more Reynolds numbers.

    xy     : the outline (AirfoilShapes.NacaShape, ReadShape or LibraryShape), of any size and
             position. alpha is measured from the x axis of its coordinates, as in XFOIL, and
             Cm is taken about the quarter point of its chord line
    Re     : Reynolds numbers, with the chord as the length
    alpha  : (first, last, step) [deg]
    n_crit : amplification at which the flow turns turbulent (XFOIL's Ncrit): 9 for an average
             wind tunnel, 4 to 8 for disturbed air, 11 to 14 for a sailplane
    xtr_upper, xtr_lower : trip position on each surface, part of the chord (1: natural
             transition)
    conf_min : both ends of a polar are cut back to the first point that NeuralFoil is this
             confident of (0 to 1). A lower value between them is kept, with a note

    A polar also ends where the lift past a stall is back at its highest value (_first_stall).
    AirfoilTable continues the ends with its own models.

    Returns (polars, notes): polars = [dict(Re, alpha [deg], Cl, Cd, Cm, confidence, top_xtr,
    bot_xtr)] for AirfoilTable(polars=...), notes = a list of texts. A Reynolds number at
    which fewer than 4 angles are left has no polar and a note; ValueError when none has one.
    '''
    first, last, step = (float(v) for v in alpha)
    if not (step > 0.0 and first < last and -90.0 <= first and last <= 90.0):
        raise ValueError('NeuralFoil: the angles need first < last, a positive step and -90 to 90 deg')
    Re = sorted({float(v) for v in np.atleast_1d(Re)})
    if not Re or not np.all(np.isfinite(Re)) or Re[0] <= 0.0:
        raise ValueError('NeuralFoil: the Reynolds numbers must be positive')
    for name, value in (('upper', xtr_upper), ('lower', xtr_lower)):
        if not 0.0 <= value <= 1.0:
            raise ValueError('NeuralFoil: the trip position on the %s surface must be 0 to 1' % name)
    if not 0.0 <= conf_min < 1.0:
        raise ValueError('NeuralFoil: the lowest confidence must be 0 or more and below 1')
    if not np.isfinite(n_crit) or n_crit < 0.0:
        raise ValueError('NeuralFoil: Ncrit must be 0 or more')

    shape = NormaliseShape(xy)
    w = KulfanFit(shape['xy'])
    miss, notes, polars = FitError(shape['xy'], w), [], []
    if miss > WORST_FIT:
        notes.append('the shape NeuralFoil works with differs from the coordinates by up to %.1f %% of the chord'
                     % (100.0 * miss))
    a = first + step * np.arange(int(np.floor((last - first) / step + 1e-9)) + 1)
    for re_p in Re:
        r = NeuralFoil(w, a + shape['rotation'], re_p, n_crit, xtr_upper, xtr_lower)
        sure = np.flatnonzero(r['confidence'] >= conf_min)
        i, j = (sure[0], sure[-1] + 1) if sure.size else (0, 0)
        if j > i:
            zero = i + int(np.argmin(np.abs(r['Cl'][i:j])))
            j = zero + _first_stall(r['Cl'][zero:j])
            i = zero + 1 - _first_stall(-r['Cl'][i:zero + 1][::-1])
        if j - i < 4:
            notes.append('Re = %.3g left out: NeuralFoil is not confident of enough angles (confidence %.2f at '
                         'best, %g is asked for)' % (re_p, np.max(r['confidence']), conf_min))
            continue
        low = r['confidence'][i:j] < conf_min
        if np.any(low):
            at = a[i:j][low]
            notes.append('Re = %.3g: confidence down to %.2f between %g and %g deg'
                         % (re_p, np.min(r['confidence'][i:j]), at[0], at[-1]))
        polars.append(dict(Re=re_p, alpha=a[i:j], **{k: v[i:j] for k, v in r.items()}))
    if not polars:
        raise ValueError('NeuralFoil gives no polar for this shape:\n' + '\n'.join(notes))
    return polars, notes

'''
A main wing with another area, aspect ratio, taper or sweep.

wing_numbers(surf)            area, span, aspect ratio (both sides), taper (last tip / root chord) and
                              leading edge sweep of the first section
reshape(surf, S, AR, taper, sweep)
                              a copy of the surface with those values (None = kept)

Wings of several sections keep their proportions: every section's share of the span, and
the chords as a share of the root chord. Area and aspect ratio scale all spans by one
number and all chords by another. A new taper multiplies the chords with a factor that
changes in a straight line from 1 at the root to the tip, then the area and the aspect
ratio are set again. A new sweep turns every section by the same angle, so that the first
one gets the typed value. The surface format is that of Main.py (one side, root first).
'''
import copy

import numpy as np

import Geometry as GEO


def wing_numbers(surf):
    p, both = GEO.planform(surf), GEO.surface_totals(surf)
    return dict(S=both['S'], b=both['b'], AR=both['AR'], taper=both['taper'], MAC=both['MAC'],
                c_root=float(p['c'][0]), c_tip=float(p['c'][-1]), sweep=float(surf.get('sweep', 0.0)))


def _write(surf, spans, chords):
    '''put the spans of the sections and the chords at their ends (root first) into the surface'''
    surf['c_root'] = float(chords[0])
    for k, span, tip in zip([surf] + list(surf.get('sections') or []), spans, chords[1:]):
        k['span'], k['c_tip'] = float(span), float(tip)


def reshape(surf, S=None, AR=None, taper=None, sweep=None):
    new, old = copy.deepcopy(surf), wing_numbers(surf)
    p = GEO.planform(surf)
    y, c = p['y'], p['c']
    if taper is not None:
        c = c * (1.0 + (taper / old['taper'] - 1.0) * y / y[-1])
    if S is not None or AR is not None or taper is not None:
        S, AR = S or old['S'], AR or old['AR']
        half = float(np.sum(0.5 * (c[1:] + c[:-1]) * np.diff(y)))
        span = np.sqrt(S * AR) / (2.0 * y[-1])
        _write(new, np.diff(y) * span, c * (S / (2.0 * half * span)))
    if sweep is not None:
        turn = float(sweep) - old['sweep']
        for k in [new] + list(new.get('sections') or []):
            k['sweep'] = float(k.get('sweep', 0.0)) + turn
    return new

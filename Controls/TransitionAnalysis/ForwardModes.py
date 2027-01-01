'''
The modes in forward flight: their names and levels, from hover to the wing.

forward_modes(A, V, v_ref, alpha, share)
    The modes of the 8-state model (found block by block, as HoverModes) with two
    sets of names, changing over where the lift rotors carry half the weight (share):
        more than half   the hover names: heave, pitch, roll and yaw, oscillation,
                         subsidence or divergence (HoverModes.hover_modes)
        less than half   the aeroplane names: short period, phugoid, Dutch roll, roll,
                         spiral ... (Modes.name_longitudinal, name_lateral)
    The motion itself changes smoothly; only the name changes there.
    Shapes: speeds over V (over the induced velocity v_ref when that is larger),
    angles in rad; for the aeroplane names du/V along the path, the angle of attack and the
    sideslip.
rate_forward(mode, fq_class, fq_category)
    ADS-33 as Padfield gives it for the hover names (HoverQualities.rate_hover; its
    limits are for hover and low speed), MIL-F-8785C for the aeroplane names
    (FlyingQualities.rate). Neither was written for a transition.

Overview in AircraftStability.py.
'''
import numpy as np

from DynamicAnalysis.Modes import modes as find_modes, name_longitudinal, name_lateral
from DynamicAnalysis.FlyingQualities import rate
from HoverAnalysis.HoverModes import blocks, hover_modes, _participation
from HoverAnalysis.HoverQualities import rate_hover

LONG_STATES, LAT_STATES = (0, 2, 4, 7), (1, 3, 5, 6)
LONG_NAMES = ('short period', 'phugoid', 'pitch', 'speed', 'heave')


def is_longitudinal(name):
    '''whether a mode name (either set) belongs to pitch, speed and height'''
    return name.startswith(LONG_NAMES)


def _aeroplane_modes(A, V, alpha):
    '''the modes with the names of Stage 2'''
    ca, sa = np.cos(alpha), np.sin(alpha)
    found = []
    for index in blocks(A, np.array([V] * 3 + [1.0] * 5)):
        if len(index) == 1 and index[0] in (6, 7):
            continue

        def display(vec, lam, index=index):
            x = np.zeros(8, dtype=complex)
            x[index] = vec
            return {'Δu/V': (x[0] * ca + x[2] * sa) / V, 'Δα': (x[2] * ca - x[0] * sa) / V, 'Δθ': x[7], 'Δβ': x[1] / V,
                    'Δφ': x[6], 'Δψ': (x[5] / lam if abs(lam) > 1e-9 else x[5])}
        block, dec = find_modes(A[np.ix_(index, index)], display)
        for m in block:
            vec = np.zeros(8, dtype=complex)
            vec[index] = m['vector']
            share = _participation(dec, m['index'], index)
            m.update(vector=vec, states=index, share=share, long=share['heave'] + share['pitch'] > 0.5)
            found.append(m)
    lon, lat = [m for m in found if m['long']], [m for m in found if not m['long']]
    name_longitudinal(lon, 'Δα', 'Δu/V')
    name_lateral(lat, 'Δβ')
    for m in found:
        m['family'] = 'long' if m['long'] else 'lat'
        if all(i in LONG_STATES for i in m['states']) or all(i in LAT_STATES for i in m['states']):
            m['shape'] = {k: z for k, z in m['shape'].items() if (k in ('Δu/V', 'Δα', 'Δθ')) == m['long']}
    lon.sort(key=lambda m: -m['omega_n'])
    lat.sort(key=lambda m: -m['omega_n'])
    return lon + lat


def forward_modes(A, V, v_ref, alpha, share):
    '''See the module notes. Every mode also gets names = 'hover' or 'wing'.'''
    if share > 0.5 or V < 1.0:
        out = hover_modes(A, max(v_ref, V))
        for m in out:
            m['names'] = 'hover'
        return out
    out = _aeroplane_modes(A, V, alpha)
    for m in out:
        m['names'] = 'wing'
    return out


def rate_forward(mode, fq_class='I', fq_category='B'):
    '''dict(level, text), see the module notes'''
    return rate_hover(mode) if mode['names'] == 'hover' else rate(mode, fq_class, fq_category)

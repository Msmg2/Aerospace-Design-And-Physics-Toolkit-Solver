'''
Material library of the ADAPTS design code.

A material is a dict
    rho    density [kg/m^3]
    E      Young's modulus [Pa] (None: not given)
    sigma  design strength [Pa] (None: not given): the yield strength of a
           metal, a typical failure strength of a laminate, wood, foam or
           plastic. The checks that use it apply their own safety factor.
    kind   one of KINDS (only used to group the list)
    note   free text

How materials are used (see Main.py)
------------------------------------
A design keeps its own list of materials, aircraft['materials'] = {name:
material}, chosen from this library or typed in. Every part of a component
(wing skin, ribs, struts, beam; fuselage skin, frames, longerons; frame arms,
plates, standoffs) is then either given one of those materials, which sets
its density (and for the frame arms the modulus and the strength of the arm
checks), or left on "own density", where the number typed for that part is
used.

Where the materials come from
-----------------------------
LIBRARY        built-in list. TYPICAL HANDBOOK VALUES for a first estimate:
               laminates depend on the lay-up, the fibre content and the
               resin; woods on the moisture and the grain; printed plastics
               on the infill. Replace them with the data of your supplier.
personal file  Library/materials.json in the Main folder, written by
               save_user(); anything saved there is offered in every design.
library()      both together.
'''
import os
import json

KINDS = {'composite': 'Composite', 'metal': 'Metal', 'wood': 'Wood', 'foam': 'Foam',
         'plastic': 'Plastic', 'other': 'Other'}

USER_FILE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                         'Library', 'materials.json')


def Material(rho, E=None, sigma=None, kind='other', note=''):
    '''
    A checked material dict.

    rho   : density [kg/m^3] (> 0)
    E     : Young's modulus [Pa] or None
    sigma : design strength [Pa] or None
    kind  : one of KINDS;  note: free text
    '''
    rho = float(rho)
    if not rho > 0:
        raise ValueError('Material: the density must be positive')
    out = dict(rho=rho, E=None, sigma=None, kind=kind if kind in KINDS else 'other', note=str(note or ''))
    for key, value in (('E', E), ('sigma', sigma)):
        if value is not None and value != '':
            value = float(value)
            if not value > 0:
                raise ValueError('Material: %s must be positive (or left empty)'
                                 % ('the modulus' if key == 'E' else 'the strength'))
            out[key] = value
    return out


def _m(rho, E_GPa, sigma_MPa, kind, note=''):
    return Material(rho, None if E_GPa is None else E_GPa * 1e9,
                    None if sigma_MPa is None else sigma_MPa * 1e6, kind, note)


# name: density [kg/m^3], E [GPa], design strength [MPa], kind, note
LIBRARY = {
    'Carbon/epoxy woven':  _m(1600.0, 70.0, 600.0, 'composite', '0/90 fabric laminate, along the fibres'),
    'Carbon/epoxy UD':     _m(1600.0, 135.0, 1500.0, 'composite', 'unidirectional, along the fibres (rods, pultruded tubes, spar caps)'),
    'Glass/epoxy woven':   _m(1900.0, 25.0, 440.0, 'composite', 'E-glass 0/90 fabric laminate'),
    'Aramid/epoxy woven':  _m(1400.0, 30.0, 480.0, 'composite', '0/90 fabric laminate'),
    'G10 / FR4 sheet':     _m(1850.0, 22.0, 300.0, 'composite', 'glass/epoxy plate'),
    'Aluminium 6061-T6':   _m(2700.0, 68.9, 276.0, 'metal', 'strength = yield'),
    'Aluminium 7075-T6':   _m(2810.0, 71.7, 503.0, 'metal', 'strength = yield'),
    'Aluminium 2024-T3':   _m(2780.0, 73.1, 345.0, 'metal', 'strength = yield'),
    'Titanium Ti-6Al-4V':  _m(4430.0, 113.8, 880.0, 'metal', 'strength = yield'),
    'Steel 4130':          _m(7850.0, 205.0, 435.0, 'metal', 'normalised, strength = yield'),
    'Stainless steel 304': _m(8000.0, 193.0, 215.0, 'metal', 'strength = yield'),
    'Balsa':               _m(160.0, 3.4, 15.0, 'wood', 'medium density, along the grain'),
    'Spruce':              _m(430.0, 10.8, 38.0, 'wood', 'Sitka spruce, along the grain (compression)'),
    'Birch plywood':       _m(680.0, 10.0, 40.0, 'wood', 'along the face grain'),
    'XPS foam':            _m(33.0, 0.02, 0.3, 'foam', 'extruded polystyrene'),
    'EPP foam':            _m(30.0, None, None, 'foam', 'expanded polypropylene, 30 g/l'),
    'PMI foam 52':         _m(52.0, 0.07, 1.9, 'foam', 'sandwich core, 52 kg/m3 class'),
    'PVC foam 60':         _m(60.0, 0.075, 1.8, 'foam', 'sandwich core, 60 kg/m3 class'),
    'PLA':                 _m(1240.0, 3.5, 50.0, 'plastic', 'solid; a printed part is lighter and weaker'),
    'PETG':                _m(1270.0, 2.1, 50.0, 'plastic', 'solid; a printed part is lighter and weaker'),
    'ABS':                 _m(1040.0, 2.2, 40.0, 'plastic', 'solid; a printed part is lighter and weaker'),
    'Nylon PA12':          _m(1010.0, 1.7, 45.0, 'plastic', 'solid; a printed part is lighter and weaker'),
    'Polycarbonate':       _m(1200.0, 2.3, 60.0, 'plastic'),
}


def user_library():
    '''The personal materials {name: material} from Library/materials.json ({} when there is none).'''
    if not os.path.isfile(USER_FILE):
        return {}
    with open(USER_FILE, encoding='utf-8') as f:
        data = json.load(f)
    out = {}
    for name, m in data.items():
        out[str(name)] = Material(m['rho'], m.get('E'), m.get('sigma'), m.get('kind', 'other'), m.get('note', ''))
    return out


def _write_user(data):
    os.makedirs(os.path.dirname(USER_FILE), exist_ok=True)
    with open(USER_FILE, 'w', encoding='utf-8') as f:
        json.dump(data, f, indent=1, sort_keys=True)


def save_user(name, material):
    '''Add a material to the personal library (or replace the one with this name).'''
    name = str(name).strip()
    if not name:
        raise ValueError('The material needs a name')
    data = user_library()
    data[name] = Material(material['rho'], material.get('E'), material.get('sigma'),
                          material.get('kind', 'other'), material.get('note', ''))
    _write_user(data)


def delete_user(name):
    '''Remove a material from the personal library (built-in materials cannot be removed).'''
    data = user_library()
    if name not in data:
        raise ValueError('"%s" is not in the personal library' % name)
    del data[name]
    _write_user(data)


def library():
    '''
    Every material that can be chosen: {name: material + source}, source =
    'built-in' or 'personal'. A personal material replaces a built-in one of
    the same name. An unreadable personal file is ignored here (user_library
    raises the error).
    '''
    out = {name: dict(m, source='built-in') for name, m in LIBRARY.items()}
    try:
        personal = user_library()
    except (OSError, ValueError, KeyError, TypeError):
        personal = {}
    for name, m in personal.items():
        out[name] = dict(m, source='personal')
    return out


def describe(material):
    '''One line of text: density, modulus and strength of a material.'''
    text = '%g kg/m³' % material['rho']
    if material.get('E'):
        text += ',  E = %g GPa' % (material['E'] / 1e9)
    if material.get('sigma'):
        text += ',  strength %g MPa' % (material['sigma'] / 1e6)
    return text


if __name__ == '__main__':
    print('%-22s %10s %9s %10s  %s' % ('material', 'rho kg/m3', 'E GPa', 'sigma MPa', 'note'))
    for name, m in library().items():
        print('%-22s %10g %9s %10s  %s (%s)'
              % (name, m['rho'], '-' if m['E'] is None else '%g' % (m['E'] / 1e9),
                 '-' if m['sigma'] is None else '%g' % (m['sigma'] / 1e6), m['note'], m['source']))

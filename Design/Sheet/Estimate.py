'''
A design worked out from the spec part of a parameter sheet (Docs/Parameter_Sheet_Plan.md, Stage 2).

estimate(spec, ac, an, typed)  fills the aircraft dict ac and the settings an (both already holding the typed
                               rows of the sheet) with what the spec part gives and what the rules of the other
                               Spec*.py files estimate; a value whose row the sheet types is never changed.
                               Returns the Est context: marks {(part, parameter): (kind, rule)} of every value set
                               (kind 'spec': taken from a spec row; 'estimated': worked out) and notes.

The steps, in order (each a function of the file named):
    SpecGeometry.fuselage, wing          the fuselage and the wing from length, span and the wing size
    SpecProps.blades                     the lift rotors and the propeller from size x pitch
    SpecGeometry.lift_layout             booms and lift rotors around a first CG guess (quadplane)
    SpecGeometry.tails                   the tail from the volume coefficients
    SpecMasses.rotor_masses, point_masses, airframe   the parts of the weight; areal densities
    SpecMasses.place_cg                  the CG of the spec (or 10 % static margin): lift rotors centred on it,
                                         the battery moved to put it there
    SpecMission.flight_and_mission       cruise speed and altitude, the mission, the powertrain
    SpecProps.speeds                     the rpm at which each propeller's blade angle gives the thrust needed
    SpecMission.loading_cases
'''
import copy

import Main

from Sheet.Rows import part_of, group_of, resolve, SINGLE, NAMED
from Sheet.Build import _put
from Sheet.Typical import round_to


class Est:
    '''the design being worked out; see the module notes'''

    def __init__(self, spec, ac, an, typed):
        self.spec, self.ac, self.an, self.typed = spec, ac, an, set(typed)
        self.marks, self.notes = {}, []
        self.layout = spec.get('layout', 'fixed_wing')

    # --- where a value of a part lives ----------------------------------------------------------
    def _target(self, part, create_role=None):
        kind, name = part_of(part)
        if kind in SINGLE:
            where, key, _ = SINGLE[kind]
            base = self.ac if where == 'aircraft' else self.an
            return base if key is None else base[key]
        if kind in ('surface', 'body', 'rotor', 'fan'):
            return self.comp(NAMED[kind][0], name, create_role)
        if kind in ('airfoil', 'material'):
            return self.ac[NAMED[kind][0]].setdefault(name, {})
        if kind == 'segment':
            return self.an['mission']['segments'][name - 1]
        if kind == 'loading case':
            return self.ac['loading_cases'][name - 1]
        raise ValueError('no place for the part %s' % part)

    def comp(self, group, name, role=None):
        '''the component of the group (surfaces, bodies, rotors, fans), made with its role when it is not there'''
        comps = self.ac.setdefault(group, {})
        if name not in comps:
            comps[name] = Main.new_component(group, role)
        return comps[name]

    def typed_in(self, part):
        '''the sheet types a row of the part'''
        return any(p == part for p, _ in self.typed)

    def get(self, part, param):
        kind, _ = part_of(part)
        res = resolve(group_of(kind), param)
        d = self._target(part)
        for k in res[2]:
            d = d[k]
        return d

    def put(self, part, param, value, rule='', kind='estimated', role=None):
        '''set a value unless the sheet types it; returns the value the design has'''
        key = (part, param)
        if key in self.typed:
            return self.get(part, param)
        kind_of, _ = part_of(part)
        res = resolve(group_of(kind_of), param)
        if res is None:
            raise ValueError('%s has no parameter %s' % (part, param))
        _put(self._target(part, role), res[2], value)
        self.marks[key] = (kind, rule)
        return value

    def put_many(self, part, values, rule='', kind='estimated', role=None):
        for param, value in values.items():
            self.put(part, param, value, rule, kind, role)

    # --- point masses (tuples in the design) -------------------------------------------------------
    def mass(self, name, mass, position, useful, rule_mass='', rule_place='', kind_mass='estimated'):
        '''a point mass: its mass and place unless typed (an empty rule keeps the rule set before)'''
        part = 'point mass: %s' % name
        found = [i for i, pm in enumerate(self.ac['point_masses']) if pm[0] == name]
        pm = list(self.ac['point_masses'][found[0]]) if found else [name, mass, tuple(position), useful]
        for i, key, value, rule, kind in ((1, 'mass', mass, rule_mass, kind_mass),
                                          (2, 'position', tuple(position), rule_place, 'estimated'),
                                          (3, 'useful', useful, '', 'estimated')):
            if (part, key) not in self.typed:
                pm[i] = value
                if rule or (part, key) not in self.marks:
                    self.marks[(part, key)] = (kind, rule)
        if found:
            self.ac['point_masses'][found[0]] = tuple(pm)
        else:
            self.ac['point_masses'].append(tuple(pm))
        return tuple(pm)

    def point(self, name):
        '''(mass, position) of a point mass, or None'''
        for pm in self.ac['point_masses']:
            if pm[0] == name:
                return pm[1], tuple(pm[2])
        return None

    def note(self, text):
        self.notes.append(text)

    def design(self):
        '''the design as it is now, upgraded, with the materials and airfoils it names taken from the template or the
        library when it does not hold them yet (for the analyses; Build adds them to the design at the end)'''
        ac = copy.deepcopy(self.ac)
        _fill_library(ac)
        return Main.upgrade(ac)


def _fill_library(ac):
    import Material_Properties as MAT
    import AirfoilLibrary as AFL
    mats = set()
    for block in [ac.get('fuselage', {}), ac.get('frame', {}), ac.get('structure', {})] + list(ac.get('bodies', {}).values()):
        mats |= {v for k, v in block.items() if k.startswith('mat_') and v}
    foils = {c.get('airfoil_name') for g in ('surfaces', 'rotors') for c in ac.get(g, {}).values()} - {None}
    for names, own, template, library in ((mats, ac.setdefault('materials', {}), Main.MATERIALS, MAT.library),
                                          (foils, ac.setdefault('airfoils', {}), Main.AIRFOILS, AFL.library)):
        for name in names:
            if name not in own:
                found = template.get(name) or library().get(name)
                if found is not None:
                    own[name] = copy.deepcopy(found)


def estimate(spec, ac, an, typed):
    '''see the module notes'''
    from Sheet import SpecGeometry, SpecProps, SpecMasses, SpecMission
    e = Est(spec, ac, an, typed)
    e.put('aircraft', 'design', 'fixed_wing', '', 'spec')
    SpecGeometry.fuselage(e)
    SpecGeometry.wing(e)
    SpecProps.blades(e)
    SpecGeometry.lift_layout(e, None)
    SpecGeometry.tails(e)
    SpecMasses.rotor_masses(e)
    SpecMasses.point_masses(e)
    SpecMasses.airframe(e)
    SpecMission.first_flight(e)
    SpecMasses.place_cg(e)
    SpecMission.flight_and_mission(e)
    SpecProps.speeds(e)
    SpecMission.loading_cases(e)
    SpecMasses.compare_mtow(e)
    return e


def short(x, digits=4):
    return round_to(x, digits)

'''
ADAPTS parameter sheets: START HERE.

Guide and entry file of the parameter sheets (Docs/Parameter_Sheet_Plan.md). It holds no
calculation code: it imports the functions of the subfolder Sheet, so that
"import ParameterSheet" works wherever the folder Design is on the import path (Main.py,
Validation.py and the GUI put it there). Scripts use Main.read_sheet and Main.write_sheet.

A parameter sheet is a CSV file with one row per input of a design: part, parameter, value,
unit, source, description. Load inputs... and Save inputs... of both modes of the window
read and write it next to the JSON design file; the command line has --import and
--convert. Stage 1 (2026-12-29) reads and writes the detailed part, every input, losslessly:
writing a design and reading it back gives the same design. Stage 2 (2026-12-29) adds the spec
part for a quadplane and a fixed wing: what a seller publishes (span, length, propellers,
motors, battery, CG ...), from which everything the sheet does not type is estimated, each
estimate with its rule. Stage 3 (a multicopter, an EDF jet) is not built.

1. Folder map
-------------
Sheet/Units.py       lookup, factor, convert
                     the units a row may be given in, and their conversion to ADAPTS's
Sheet/Labels.py      LABELS, SPEC, label
                     description, ADAPTS unit and kind of every input, and of the spec rows
Sheet/Rows.py        to_rows, part_of, resolve, encode, decode, mark_key, live_marks
                     a design file as rows; the part and parameter columns; values as text;
                     the source of a row from the marks of the estimates
Sheet/CsvFile.py     read, write, text
                     the CSV file: header, separator, character set, line numbers
Sheet/Build.py       build, SheetError, report, defaults
                     a design file from the rows, with every problem of the sheet; with a spec
                     part: the typed rows, the estimate, the marks
Sheet/SpecParse.py   read_spec, prop, motor, battery
                     the spec rows into numbers ("8x4.5", "2807 1300KV", "6S 5000mAh")
Sheet/Typical.py     motor_mass, prop_mass, esc_mass, battery_mass, rpm_max, the typical values
Sheet/Estimate.py    estimate, Est
                     the order of the estimates; a value is set only where no row types it
Sheet/SpecGeometry.py  fuselage, wing, tails, lift_layout, mac
Sheet/SpecProps.py   helix, blades, thrust, solve_rpm, speeds
Sheet/SpecMasses.py  rotor_masses, point_masses, airframe, place_cg, compare_mtow
Sheet/SpecMission.py first_flight, flight_and_mission, loading_cases
Do not call a file in another ADAPTS folder Sheet: it would hide this one.

2. Functions here
-----------------
read(path)        (design file, notes); SheetError (a ValueError) lists every problem
write(data, path, comments)  writes a design file (the aircraft dict plus 'analysis') as a sheet,
                  with comment rows at the top
text(data, comments)         the same as a string
estimates(data)   the values of a design made from a spec part that are still estimates, with
                  their rules, one line for the values of a part that share a rule
blank_text()      a blank sheet: the spec rows without values

3. The example sheets
---------------------
Library/sheets/*.csv are offered under New from template in the window.
Talon_Pro_VTOL.csv            the X-UAV Talon Pro with the RC Hyderabad VTOL kit: the spec part,
                              and the design worked out by hand on 2026-12-29 with every value
                              typed (2.33 kg, CG x 0.340 m); Validation.py checks it
Talon_Pro_VTOL_spec_only.csv  the same spec part alone: what ADAPTS estimates from it
'''
from Sheet.CsvFile import read as _read_cells, write as _write_rows, text as _text, Problem
from Sheet.Rows import to_rows, part_of, resolve, encode, decode, comment, mark_key, live_marks, Row
from Sheet.Build import build, SheetError, report, defaults
from Sheet.Labels import LABELS, label
from Sheet.Units import lookup, factor, convert


def read(source):
    '''(design file, notes) of a sheet (a path, or the text of one); SheetError with every problem'''
    cells, problems = _read_cells(source)
    try:
        out = build(cells)
    except SheetError as err:
        raise SheetError(problems + err.problems)
    if problems:
        raise SheetError(problems)
    return out


def estimates(data):
    '''
    The values of a design made from a spec part that are still the estimate, as lines "part: parameter =
    value unit, parameter = value unit: rule", one line for the values of a part that share a rule. Left out:
    the values taken straight from spec rows, the conventions and defaults the estimate gives no rule for, and
    the values that are none.
    '''
    marks = data.get('estimated') or {}
    lines, order = {}, []
    for row in to_rows(data):
        m = marks.get(mark_key(row.part, row.param)) if row.source == 'estimated' else None
        if not m or not m.get('rule') or row.value == 'none':
            continue
        key = (row.part, m['rule'])
        if key not in lines:
            lines[key] = []
            order.append(key)
        lines[key].append('%s = %s%s' % (row.param, row.value, ' ' + row.unit if row.unit else ''))
    return ['%s: %s: %s' % (part, ', '.join(lines[(part, rule)]), rule) for part, rule in order]


BLANK = [
    'Blank parameter sheet. Fill in the value column of the spec rows below with what is published (and their unit '
    'column where it differs); layout and span are needed, every other row may stay blank and is then estimated.',
    'Rows of the detailed part (any input, as Save inputs writes them) may follow; a row with the source typed (or '
    'blank) wins over the estimate.',
]


def blank_text():
    '''the CSV text of a blank sheet: the spec rows without values'''
    rows = [comment(line) for line in BLANK]
    rows += [Row('spec', k, '', unit, 'spec', description) for k, (description, unit, kind) in LABELS['spec'].items()]
    return _text(rows)


def write(data, path, comments=()):
    '''write a design file (aircraft dict plus 'analysis', both complete: Main.upgrade) as a sheet;
    comments: lines written at the top as comment rows'''
    _write_rows(path, to_rows(data, comments=comments))


def text(data, comments=()):
    '''the CSV text of a design file'''
    return _text(to_rows(data, comments=comments))

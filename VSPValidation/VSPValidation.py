'''
Validation of ADAPTS against OpenVSP: START HERE.

The same shape with the same panels, speed and reference values is built in both
programs, both are run, and the results are compared, with six NACA airfoils
(NacaSections.py). The plan and its stages are
in Docs/VSP_Validation_Plan.md; the results, with every table and plot, are
collected in Documentation/pdf/ADAPTS_Validation_Report.pdf. Main/Validation.py compares
ADAPTS with the stored results every time it runs, without OpenVSP (Stage 7).

Run (needs OpenVSP 3.57.1, see VspSettings.py; Stage 7 and Validation.py do not need it):
    python VSPValidation.py                  runs the stages built so far, stores the results
                                             and writes the tables and plots of the report
    python VSPValidation.py --stage 2                only this stage; the others keep their stored results
    python VSPValidation.py --cases base sweep30     only these wings of Stage 1 (with every airfoil), printed, nothing stored
    python VSPValidation.py --report         no runs: the tables and plots from the stored results
    python VSPValidation.py --keep FOLDER    keeps OpenVSP's own files in FOLDER; runs that are in it
                                             already, with the same script, are not made again
then build the report: Documentation/tex/build.ps1 -Doc validation

Files, in reading order
    VSPValidation.py   this guide and the command line
    VspSettings.py     where OpenVSP is, how it is run, the limits
    VspGuard.py        keeps the computer usable: at most four runs at a time, and memory stays free
    VspRun.py          runs OpenVSP, reads VSPAERO's files, accepts or rejects a result
    NacaSections.py    the six airfoils, and what each program is given for them
  Stage 1, wings
    WingCases.py       the wing cases, one definition for both programs
    VspScript.py       a case as an OpenVSP script
    AdaptsRun.py       the same case in ADAPTS, through its own functions
    WingStage.py       runs the cases and compares them
    CamberCheck.py     lift and moment of the cambered wings at zero angle, with a lattice that shows
                       what ADAPTS's camber leaves out
  Stage 2, drag, geometry, atmosphere and mass
    ShapeCases.py      the cases: shapes, altitudes, Reynolds numbers, an aircraft
    VspShapes.py       shapes and measuring tools as OpenVSP scripts
    AdaptsShapes.py    the same in ADAPTS, through its own functions
    DragMassStage.py   runs the cases and compares them
  Stage 3, stability
    AircraftCases.py   the cases: wings, tails and fins, and how they are put together
    AircraftRun.py     a case as an OpenVSP script; its derivatives and the loads of every surface
    AdaptsAircraft.py  the same in ADAPTS, through its own stability model
    AngleSweep.py      VSPAERO at angles around the one that is asked for, where one angle is not enough
    StabilityStage.py  runs the cases, compares them, and finds where a gap comes from
  Stage 4, controls
    ControlCases.py    the controls (chord, span) and the aircraft they are on
    ControlRun.py      controls in OpenVSP; what VSPAERO leaves out at their ends, and how it is put back
    AdaptsControls.py  the same in ADAPTS, and the elevator angle for level flight
    ControlLattice.py  a second lattice with controls, which checks VSPAERO's
    NelsonCharts.py    the charts ADAPTS holds as tables, measured again on the printed page
    ControlStage.py    runs the cases, compares them, and finds where a gap comes from
  Stage 5, what the gaps do to the aircraft (needs the results of Stage 4)
    ModeCases.py       the aircraft, their mass, and the flight conditions
    ModeCheck.py       a second way to the modes, which checks ADAPTS's
    EffectStage.py     the modes, levels and control with ADAPTS's derivatives and with VSPAERO's, and
                       which derivative changes a level
    DihedralStudy.py   what VSPAERO's dihedral effect depends on: lift, camber and taper
    StabilityLattice.py the derivatives of Stages 3 and 5 by a second lattice, which shows whether VSPAERO or
                       ADAPTS's formulas are right: a run of its own without OpenVSP (python StabilityLattice.py),
                       two minutes; again when the trims of Stage 5 change
  Stage 6, propellers and rotors
    RotorCases.py      the propeller and the rotor of the template, and a rotor that was measured in hover
    RotorRun.py        a blade in OpenVSP, and VSPAERO's two ways to turn it
    AdaptsRotor.py     the same in ADAPTS, and its equations solved in another way
    RotorLattice.py    a second lattice with the wake of a rotor, which checks VSPAERO's
    RotorStage.py      runs the cases, compares them, and finds where a gap comes from
    RotorTrials.py     VSPAERO's turning blades: a trial of its own (python RotorTrials.py), half an hour
  Stage 7, the permanent checks (without OpenVSP)
    StoredCheck.py     ADAPTS as it is now against the stored results; called by Main/Validation.py
    StoredProof.py     mistakes built into ADAPTS for a moment, to see whether the checks notice
  The report
    VspReport.py       its tables and plot data, from the stored results
    AirfoilReport.py   those of the six airfoils in Stages 1 and 2
    DragMassReport.py  those of Stage 2
    StabilityReport.py those of Stage 3
    ControlReport.py   those of Stage 4
    EffectReport.py    those of Stage 5
    LatticeReport.py   those of StabilityLattice.py
    RotorReport.py     those of Stage 6
    StoredReport.py    those of Stage 7
    VspFailures.py     those of what did not pass, in every stage
    VspTables.py       how a table, a number and a case are written, shared by these
    results/           the stored results, one file per stage; and three records that no run
                       writes: trials.json (the first trial runs, and a result of AVL that Chapter 3 of the
                       report quotes), stage1_first_rules.json (what was above 1 % before
                       the rules for VSPAERO were complete) and before_corrections.json (ADAPTS
                       before STAB-6 and STAB-7 were corrected); stage6_turning.json comes from
                       RotorTrials.py, and stability_lattice.json from StabilityLattice.py

How a comparison is judged
    same method      ADAPTS's vortex lattice against VSPAERO's, on the same panels: within
                     1 % passes; above it is looked into as a possible coding error
    same airfoil     ADAPTS gets the zero-lift angle and Cm0 of the camber line OpenVSP uses,
                     and every wing is run around the zero-lift angle of its airfoil
    other method     ADAPTS's formulas and charts against VSPAERO: the difference is
                     reported, without pass or fail. Adding up VSPAERO's own loads of the
                     surfaces in ADAPTS's stability model has to be within 1 %, and so have the
                     area of a control, the charts against the printed page, the modes of ADAPTS
                     against the same modes by a second way, and its blade element method against the
                     same equations solved in another way and against a lattice with very narrow blades
    VSPAERO first    two rules decide whether a result of VSPAERO counts, without looking at
                     ADAPTS (VspSettings.py): its lift has to be the same at two model sizes,
                     and its loads are taken only where the surface and the wake give the
                     same lift (the strip at the tip is sometimes far off). Stability: what symmetry
                     makes zero has to be zero as well
    quarter panel    VSPAERO's lift acts a quarter of a panel ahead of ADAPTS's (ADAPTS puts
                     a panel's vortex at its quarter chord): c / (4 m) for m chordwise
                     panels, taken out of the aerodynamic centre and the moment
    controls         VSPAERO gives the strip at each inner end of a control half of its deflection;
                     the missing halves are added (ControlRun.py)
    measured shapes  Stage 2: a shape is measured with two meshes, which have to agree, and
                     the mass of a shell has to be its area times the mass per area
    induced drag     reported only: VSPAERO's own two values differ from each other by more
                     than 1 %

A new stage: its cases and its run_stage, verdict and show in files of their own, one
entry in STAGES below, its tables in a report file, its failures in VspFailures.py.
'''
import argparse
import json
import os
import shutil
import sys
import tempfile

import VspSettings as SET
import ControlStage
import DragMassStage
import EffectStage
import RotorStage
import StabilityStage
import StoredCheck
import VspReport
import WingStage

# results file: the module with run_stage(folder, names, say), verdict and show
STAGES = {'stage1_wings': WingStage, 'stage2_drag_mass': DragMassStage, 'stage3_stability': StabilityStage, 'stage4_controls': ControlStage,
          'stage5_effect': EffectStage, 'stage6_rotors': RotorStage, 'stage7_checks': StoredCheck}


def store(name, data):
    '''Write a stage's results to results/<name>.json.'''
    os.makedirs(SET.RESULTS, exist_ok=True)
    with open(os.path.join(SET.RESULTS, name + '.json'), 'w', encoding='utf-8') as f:
        json.dump(data, f, indent=1)


def load(name):
    '''The stored results of a stage, or None.'''
    path = os.path.join(SET.RESULTS, name + '.json')
    if not os.path.isfile(path):
        return None
    with open(path, encoding='utf-8') as f:
        return json.load(f)


def main(argv=None):
    ap = argparse.ArgumentParser(description='Validation of ADAPTS against OpenVSP')
    ap.add_argument('--stage', nargs='+', type=int, metavar='N', help='only these stages (built: %s)' % ', '.join(
        str(i + 1) for i in range(len(STAGES))))
    ap.add_argument('--cases', nargs='+', metavar='NAME', help='only these wings of Stage 1, printed, nothing stored')
    ap.add_argument('--report', action='store_true', help='no runs: write the report tables from the stored results')
    ap.add_argument('--keep', metavar='FOLDER', help="keep OpenVSP's files in this folder and use the runs it holds")
    a = ap.parse_args(argv)
    if not a.report:
        if a.cases:
            known = {c['name'] for c in WingStage.CASES}
            wrong = [c for c in a.cases if c not in known]
            if wrong:
                ap.error('unknown case %s; the cases are %s' % (', '.join(wrong), ', '.join(sorted(known))))
        if a.stage and not set(a.stage) <= set(range(1, len(STAGES) + 1)):
            ap.error('stage: the stages built so far are 1 to %d' % len(STAGES))
        chosen = [1] if a.cases else a.stage or range(1, len(STAGES) + 1)
        folder = os.path.abspath(a.keep) if a.keep else tempfile.mkdtemp(prefix='adapts_vsp_')
        try:
            for i, (name, module) in enumerate(STAGES.items(), 1):
                if i not in chosen:
                    continue
                print('%s:' % name)
                data = module.run_stage(os.path.join(folder, name), a.cases)
                module.show(data)
                if not a.cases:
                    store(name, data)
        except FileNotFoundError as e:                     # no OpenVSP
            print(e, file=sys.stderr)
            return 1
        finally:
            if not a.keep:
                shutil.rmtree(folder, ignore_errors=True)
        if a.cases:
            return 0
    VspReport.write({name: load(name) for name in list(STAGES) + ['trials', 'stage1_first_rules', 'before_corrections', 'stage6_turning', 'stability_lattice']})
    return 0


if __name__ == '__main__':
    sys.exit(main())

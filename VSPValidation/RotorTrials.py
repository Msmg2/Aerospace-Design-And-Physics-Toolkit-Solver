'''
Stage 6: do VSPAERO's turning blades settle? A trial of its own, because it takes about half an hour; the
stage itself uses the steady mode.

    python RotorTrials.py [--keep FOLDER]     runs TRIALS and writes results/stage6_turning.json

TRIALS   (case, steps per turn, turns). The propeller with ever smaller steps; the rotor of the
         template and the measured one in hover and in a slow climb of 1 m/s. The number of wake nodes
         has to be that of the steps or more (nodes_for): VSPAERO drops the older wake, and a short wake
         gives too much thrust (with 64 nodes and 80 steps a turn: 9 %)

What the results mean is said in RotorStage.py and in the report.

Overview in VSPValidation.py.
'''
import argparse
import datetime
import json
import math
import os
import shutil
import tempfile
from concurrent.futures import ThreadPoolExecutor

import VspRun
import VspSettings as SET
from RotorCases import BASE_SPEED, find
from RotorRun import one

NAME = 'stage6_turning'
SIZE, STRIPS, THREADS = 90.0, 12, 4                        # model diameter, strips of a blade, processors per run
CLIMB = 1.0                                                # [m/s]
PROPELLER, ROTOR, MEASURED = find('propeller', V=BASE_SPEED), find('rotor'), find('measured', pitch=8.0)
TRIALS = [(PROPELLER, 10, 6), (PROPELLER, 20, 4), (PROPELLER, 40, 3)] \
    + [(dict(c, V=V), 16, 8) for c in (ROTOR, MEASURED) for V in (0.0, CLIMB)]


def nodes_for(steps, turns):
    '''the wake nodes that keep the whole wake: a power of 2'''
    return 2 ** math.ceil(math.log2(steps * turns))


def run(folder, say=print):
    '''dict(date, openvsp, size, strips, trials: [dict(blade, V, steps, turns, thrust: kT of every step, power)])'''
    openvsp = VspRun.version(os.path.join(folder, 'version'))
    jobs = [dict(case=c, D=SIZE, strips=STRIPS, steps=s, turns=t, nodes=nodes_for(s, t), threads=THREADS, folder=os.path.join(folder, 'turning_%s_%g_%d_%d' % (c['blade'], c['V'], s, nodes_for(s, t)))) for c, s, t in TRIALS]
    with ThreadPoolExecutor(max(1, SET.WORKERS // THREADS)) as pool:
        out = []
        for (c, s, t), r in zip(TRIALS, pool.map(one, jobs)):
            if 'error' in r:
                raise RuntimeError('%s, %d steps: %s' % (c['name'], s, r['error']))
            out.append(dict(blade=c['blade'], airfoil=c['airfoil'], pitch=c['pitch'], V=c['V'], steps=s, turns=t, nodes=nodes_for(s, t), kT=[round(v, 7) for v in r['history'][0]], kP=[round(v, 7) for v in r['history'][1]]))
            say('  %s, V %g m/s, %d steps a turn: kT after every turn %s' % (c['blade'], c['V'], s, ' '.join('%.5f' % v for v in out[-1]['kT'][s - 1::s])))
    return dict(date=datetime.date.today().isoformat(), openvsp=openvsp, size=SIZE, strips=STRIPS, trials=out)


def main(argv=None):
    ap = argparse.ArgumentParser(description="Stage 6: VSPAERO's turning blades")
    ap.add_argument('--keep', metavar='FOLDER', help="keep OpenVSP's files in this folder and use the runs it holds")
    a = ap.parse_args(argv)
    folder = os.path.abspath(a.keep) if a.keep else tempfile.mkdtemp(prefix='adapts_vsp_')
    try:
        data = run(folder)
    finally:
        if not a.keep:
            shutil.rmtree(folder, ignore_errors=True)
    with open(os.path.join(SET.RESULTS, NAME + '.json'), 'w', encoding='utf-8') as f:
        json.dump(data, f, indent=1)


if __name__ == '__main__':
    main()

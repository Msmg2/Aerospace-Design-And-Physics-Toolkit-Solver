'''
VSPAERO's stability derivatives from several angles of attack around the one that is asked for.

around(cases, folder, say)   [(values, spread, runs)] of [(case, m)]: a line through the clean runs, read
                             at the angle of the case; the spread is the largest distance of a run from it
line(runs)                   that line; None with too few clean runs, or none on one side
one_by_one(runs, values)     the derivatives as each single run would give them: the line's value and
                             the distance of that run from it

At one angle VSPAERO's lateral derivatives can be wrong in two ways that another model size does not show:
  a false chordwise force on a strip of the wing with sideslip. AircraftRun.clean finds it (the
  induced drag changes, which symmetry forbids), but every size has it at the same angles;
  the middle vortex of the wing's wake lies in the plane of the fin and moves over its strips with the
  angle. The side force then goes up and down by some per cent.
Over a degree to each side the derivatives themselves are straight lines.

Overview in VSPValidation.py.
'''
import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import AircraftRun as RUN
import VspRun
import VspSettings as SET

STATE = ('CL', 'Cm')


def _one(job):
    case, m, step, span, folder = job
    here = dict(case, alpha=case['alpha'] + step)
    try:
        VspRun.run(RUN.script(here, m, span), folder, makes=('case.history',))
        return dict(RUN.derivatives(folder, here), span=span, step=step)
    except Exception as e:                                 # one failed run must not stop the others
        return dict(error='%s: %s' % (type(e).__name__, e), span=span, step=step)


def folder_of(folder, case, m, step, span):
    '''the folder of a run; at the case's own angle the one StabilityStage.py uses'''
    return os.path.join(folder, '%s%s_%d_%g' % (case['name'], '' if step == 0.0 else '_a%+g' % step, m, span))


def good(runs):
    return [r for r in runs if 'error' not in r and RUN.clean(r)]


def line(runs):
    '''(values, spread), or (None, None)'''
    ok = good(runs)
    x = np.array([r['step'] for r in ok])
    if len(ok) < SET.ANGLES_WANTED or not (x.min() < 0.0 < x.max()):
        return None, None
    values, spread = {}, {}
    for q in RUN.NAMES + STATE:
        y = np.array([r[q] for r in ok])
        slope, values[q] = (float(v) for v in np.polyfit(x, y, 1))
        spread[q] = float(np.abs(y - values[q] - slope * x).max())
    return values, spread


def one_by_one(runs, values):
    '''[{name: value}], one for every clean run'''
    ok = good(runs)
    x = np.array([r['step'] for r in ok])
    out = [{} for _ in ok]
    for q in RUN.NAMES + STATE:
        y = np.array([r[q] for r in ok])
        rest = y - np.polyval(np.polyfit(x, y, 1), x)
        for o, d in zip(out, rest):
            o[q] = float(values[q] + d)
    return out


def around(cases, folder, say):
    '''Every case at the angles of SET.ANGLE_RUNS, and at more where too few runs are clean.'''
    runs = [[] for _ in cases]
    for sizes in (SET.ANGLE_RUNS,) + SET.MORE_ANGLE_RUNS:
        todo = [(i, step, span) for i in range(len(cases)) if line(runs[i])[0] is None for step, span in sizes]
        if not todo:
            break
        with ThreadPoolExecutor(SET.WORKERS) as pool:
            jobs = [cases[i] + (step, span, folder_of(folder, cases[i][0], cases[i][1], step, span)) for i, step, span in todo]
            for (i, _, _), r in zip(todo, pool.map(_one, jobs)):
                runs[i].append(r)
        say('  %d stability runs at %d angles done' % (len(todo), len({s for s, _ in sizes})))
    return [line(r) + (r,) for r in runs]

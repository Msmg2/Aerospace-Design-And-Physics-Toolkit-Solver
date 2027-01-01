'''
Runs OpenVSP and reads what its flow solver VSPAERO writes.

version()                       the version OpenVSP reports
run(script, folder)             one script in its own folder
polar(folder), raw_strips(folder), strips(folder)
                                the .polar and .lod files as numbers
wing_numbers(folder, case, n, m, span)
                                a wing case: lift slope, lift at zero angle,
                                aerodynamic centre, moment, induced drag, strips
settle(runs)                    the run whose lift counts and the run whose loads count
                                (the rules are in VspSettings.py)
run_sizes(jobs, folder, say)    wing cases at two or more sizes, several runs at a time
run_spans(job, spans, folder)   one wing case at given sizes

Overview in VSPValidation.py.
'''
import os
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import VspGuard
import VspSettings as SET
from NacaSections import angles
from VspScript import wing_script


def _exe():
    exe = os.path.join(SET.OPENVSP, 'vspscript.exe')
    if not os.path.isfile(exe):
        raise FileNotFoundError('OpenVSP was not found at %s. Set the environment variable ADAPTS_OPENVSP to its '
                                'folder.' % SET.OPENVSP)
    return exe


def run(script, folder, makes=('case.polar', 'case.lod'), timeout=SET.TIMEOUT, memory=SET.MEMORY):
    '''
    Run the script in the folder and return what it prints (also kept in case.out).
    A folder that holds the results of the same script already (makes: the files it
    has to write) is left as it is (runs kept with --keep). Raises RuntimeError with
    OpenVSP's own message. timeout [s]; memory [GB]: what the run needs, it waits until
    that is there (VspGuard.py).
    '''
    os.makedirs(folder, exist_ok=True)
    path, log = os.path.join(folder, 'case.vspscript'), os.path.join(folder, 'case.out')
    out = [os.path.join(folder, f) for f in makes]
    if os.path.isfile(path) and all(os.path.isfile(f) for f in out + [log]):
        with open(path, encoding='ascii') as f, open(log, encoding='utf-8') as g:
            if f.read() == script:
                return g.read()
    for f in out:                                          # (of another script)
        if os.path.isfile(f):
            os.remove(f)
    with open(path, 'w', encoding='ascii') as f:
        f.write(script)
    exe = _exe()
    with VspGuard.room(memory):
        r = subprocess.run([exe, '-script', 'case.vspscript'], cwd=folder, capture_output=True, text=True, timeout=timeout,
                           **VspGuard.LOW)
    errors = [ln.strip() for ln in r.stdout.splitlines() if 'ERROR' in ln or 'Error Code' in ln]
    if errors or r.returncode:
        raise RuntimeError('OpenVSP: %s' % ('; '.join(errors) or 'exit code %d' % r.returncode))
    with open(log, 'w', encoding='utf-8') as f:
        f.write(r.stdout)
    return r.stdout


def version(folder):
    '''The version text of OpenVSP, e.g. "OpenVSP 3.57.1".'''
    out = run('void main() { Print( GetVSPVersion() ); }\n', folder, makes=())
    return re.search(r'OpenVSP\s+[\d.]+', out).group(0)


def _number(text):
    try:
        return float(text)
    except ValueError:                                     # "-nan(ind)": a ratio at zero lift
        return float('nan')


def polar(folder):
    '''The .polar file: one {column: value} per angle of attack.'''
    with open(os.path.join(folder, 'case.polar')) as f:
        rows = [ln.split() for ln in f if ln.strip()]
    i = [k for k, t in enumerate(rows) if t[0] == 'Beta'][0]
    return [dict(zip(rows[i], map(_number, t))) for t in rows[i + 1:]]


def raw_strips(folder):
    '''The strip loads of the .lod file at every angle of attack: {column: array}, every surface, in VSPAERO's order.'''
    cases, head = [], None
    with open(os.path.join(folder, 'case.lod')) as f:
        for t in (ln.split() for ln in f):
            if t[:2] == ['Iter', 'VortexSheet']:
                head = t
                cases.append([])
            elif head and len(t) == len(head) and t[0].isdigit():
                cases[-1].append([_number(v) for v in t])
    out = []
    for rows in cases:
        a = np.array(rows)
        a = a[a[:, 0] == a[:, 0].max()]                    # the last wake iteration
        out.append({k: a[:, i] for i, k in enumerate(head)})
    return out


def strips(folder):
    '''The strip loads of a wing at every angle of attack: {column: array}, right side, root to tip.'''
    out = []
    for q in raw_strips(folder):
        right = np.flatnonzero(q['Yavg'] > 0.0)
        order = right[np.argsort(q['Yavg'][right])]
        out.append({k: v[order] for k, v in q.items()})
    return out


def wing_numbers(folder, case, n, m, span):
    '''
    The numbers of a wing case from its files, in the terms of ADAPTS (lengths
    in metres of the case, moments about the root leading edge, per rad):
      CLa, CL0             lift from the wake;  CLa_surface: from the surface
      tip                  how far the two lift slopes differ (relative)
      x_ac [MAC], Cm_ac    aerodynamic centre and moment at zero lift, with the lift
                           of every strip moved aft by a quarter panel (offset [MAC],
                           see VSPValidation.py), and without the moment of the
                           chordwise forces on a wing with dihedral (height x force):
                           ADAPTS's small angles leave it out
      CDi_surface, CDi_wake  VSPAERO's two induced drags, at the second angle
      y, c, cl0, cla       the strips of the right side: cl = cl0 + cla alpha, across
                           the strip as ADAPTS gives it (VSPAERO's is the vertical
                           part, less by the cosine of the dihedral)
    '''
    k = span / (2.0 * case['y'][-1])
    p, s = polar(folder), strips(folder)
    a0, a1 = np.radians(angles(case['airfoil']))
    d = a1 - a0
    p0, p1, s0, s1 = p[0], p[-1], s[0], s[-1]
    if s1['Yavg'].size != n:
        raise RuntimeError('%s: VSPAERO made %d strips on a side, not %d' % (case['name'], s1['Yavg'].size, n))

    def line(v0, v1):                                      # value at zero angle and slope per rad
        slope = (v1 - v0) / d
        return v0 - a0 * slope, slope
    (CL0, CLa), (_, CLa_surface) = line(p0['CLiw'], p1['CLiw']), line(p0['CLi'], p1['CLi'])
    (Cm0, Cma), (Cz0, Cza) = line(p0['CMiy'], p1['CMiy']), line(p0['CFiz'], p1['CFiz'])
    cl0, cla = line(s0['Cli'], s1['Cli'])

    yy, cc, zz = (np.asarray(case[q], dtype=float) for q in ('y', 'c', 'z'))
    S = np.sum((cc[:-1] + cc[1:]) * np.diff(yy))
    mac = 2.0 / S * np.sum(np.diff(yy) * (cc[:-1] ** 2 + cc[:-1] * cc[1:] + cc[1:] ** 2) / 3.0)
    y, chord = s1['Yavg'] / k, s1['Chord'] / k
    area = 2.0 * s1['dArea'] / k ** 2 / (S * mac)          # both sides
    height = area * np.interp(y, yy, zz)
    x0, xa = line(np.sum(s0['Cxi'] * height), np.sum(s1['Cxi'] * height))
    Cm0, Cma = Cm0 - x0, Cma - xa
    arm = area * chord / (4.0 * m)                         # a quarter panel aft
    offset = float(np.sum(cla * arm) / Cza)
    x_ac = -Cma / Cza + offset
    part = np.clip(np.searchsorted(yy, y, side='right') - 1, 0, yy.size - 2)
    cos = 1.0 / np.hypot(1.0, (np.diff(zz) / np.diff(yy))[part])
    return dict(span=span, CLa=CLa, CL0=CL0, CLa_surface=CLa_surface, tip=CLa_surface / CLa - 1.0, x_ac=float(x_ac),
                offset=offset, Cm_ac=float(Cm0 - np.sum(cl0 * arm) + x_ac * Cz0), CDi_surface=p1['CDi'],
                CDi_wake=p1['CDiw'], y=y.tolist(), c=chord.tolist(), z=(s1['Zavg'] / k).tolist(),
                x_te=(s1['Xavg'] / k).tolist(), cl0=(cl0 / cos).tolist(), cla=(cla / cos).tolist())


def same_lift(a, b, limit):
    '''whether two runs have the same lift slope and lift at zero angle, within the relative limit'''
    return (abs(a['CLa'] - b['CLa']) <= limit * abs(b['CLa'])
            and abs(a['CL0'] - b['CL0']) <= max(limit * abs(b['CL0']), 1e-5))


def settle(runs):
    '''
    (lift, loads) of a case from its runs in the order they were made, by the
    rules in VspSettings.py. lift: the larger of the first two model sizes with
    the same lift. loads: of the runs with that lift and with the same lift from
    the surface as from the wake, the one where these two are closest. None where
    a rule is not met.
    '''
    lift = next((max(a, b, key=lambda r: r['span']) for j, b in enumerate(runs) for a in runs[:j]
                 if same_lift(a, b, SET.SETTLED)), None)
    if lift is None:
        return None, None
    clean = [r for r in runs if SET.CLEAN[0] <= r['tip'] <= SET.CLEAN[1] and same_lift(r, lift, SET.SAME)]
    return lift, min(clean, key=lambda r: abs(r['tip'])) if clean else None


def _one(job):
    case, n, m, span, folder = job
    try:
        run(wing_script(case, n, m, span), folder)
        return wing_numbers(folder, case, n, m, span)
    except Exception as e:                                 # one failed run must not stop the others
        return dict(error='%s: %s' % (type(e).__name__, e), span=span)


def run_sizes(jobs, folder, say=print):
    '''
    Wing cases at the spans of VspSettings: SPANS, then MORE_SPANS one by one
    where a rule is not met yet. jobs: [(case, n, m)]. Returns a list of
    (lift, loads, [every run]), see settle, in the order of jobs.
    '''
    runs = [[] for _ in jobs]

    def settled(i):
        return settle([r for r in runs[i] if 'error' not in r])

    def batch(which, spans):
        todo = [(i, s) for i in which for s in spans]
        work = [jobs[i] + (s, os.path.join(folder, '%s_%dx%d_%g' % (jobs[i][0]['name'], *jobs[i][1:], s)))
                for i, s in todo]
        with ThreadPoolExecutor(SET.WORKERS) as pool:
            for (i, _), r in zip(todo, pool.map(_one, work)):
                runs[i].append(r)
        say('  %d OpenVSP runs done' % len(work))

    batch(range(len(jobs)), SET.SPANS)
    for s in SET.MORE_SPANS:
        left = [i for i in range(len(jobs)) if None in settled(i)]
        if left:
            say('  %d not accepted yet, one more size (span %g)' % (len(left), s))
            batch(left, (s,))
    return [settled(i) + (runs[i],) for i in range(len(jobs))]


def run_spans(job, spans, folder):
    '''Every run (wing_numbers) of one job (case, n, m) at the given spans.'''
    case, n, m = job
    work = [(case, n, m, s, os.path.join(folder, '%s_%dx%d_%g' % (case['name'], n, m, s))) for s in spans]
    with ThreadPoolExecutor(SET.WORKERS) as pool:
        return list(pool.map(_one, work))


def short(runs):
    '''every run in a few numbers, for the stored results'''
    return [{q: r.get(q) for q in ('span', 'CLa', 'CLa_surface', 'CL0', 'x_ac', 'tip', 'error')} for r in runs]

'''
The tables of Stage 7 (the permanent checks) in the Validation Report.

write(s)    from the stored results of the stage (StoredCheck.py); returns the numbers the text quotes

Overview in VSPValidation.py; how a table is written: VspTables.py.
'''
from StoredCheck import size
from VspTables import NOT, table


def _tex(text):
    return text.replace('%', '\\%')


def write(s):
    rows, last = [], None
    for g in s['groups']:
        if last not in (None, g['stage']):
            rows.append('\\addlinespace')
        good = all(c['passed'] for c in g['checks'])
        rows.append(['%d' % g['stage'] if g['stage'] != last else '', _tex(g['name']), '%d' % g['n'], '%d' % g['inside'] if g['limited'] else NOT, '%d' % g['known'] if g['limited'] and g['known'] else NOT, _tex(size(g['unit'], g).replace('% of the mean chord', '% MAC')),
                     '%d' % len(g['checks']), 'Pass' if good else '\\textbf{Fail}'])
        last = g['stage']
    table('stored_groups', '@{}c>{\\raggedright\\arraybackslash}p{0.3\\linewidth}cccccl@{}', ['Stage', 'What is compared again', 'Values', 'Within 1\\,\\%', 'Known above', 'Typical diff.', 'Checks', 'Result'], rows,
          'The permanent checks. Within 1\\,\\% and known above: in this report, where the limit applies. Typical diff.: half of the differences of ADAPTS as it is now from the reference are smaller.', 'tab:val-stored-groups', long=True, size='footnotesize')

    rows = [[_tex(p['what']), '%d' % p['stage'], 'Yes' if p['real'] else 'No', '%d of %d' % (len(p['caught']), p['checks']), _tex(p['caught'][0].split(': ', 1)[1]) if p['caught'] else '\\textbf{not caught}'] for p in s['proof']]
    table('stored_proof', '@{}>{\\raggedright\\arraybackslash}p{0.33\\linewidth}ccc>{\\raggedright\\arraybackslash}p{0.33\\linewidth}@{}', ['Mistake', 'Stage', 'ADAPTS had it', 'Checks that fail', 'The first of them'], rows,
          'Mistakes that were built into ADAPTS for a moment, and the checks that noticed them.', 'tab:val-stored-proof', size='footnotesize')
    limited = [g for g in s['groups'] if g['limited']]
    return dict(valStoredDate=s['date'], valStoredGroups='%d' % len(s['groups']), valStoredChecks='%d' % sum(len(g['checks']) for g in s['groups']), valStoredValues='%d' % sum(g['n'] for g in s['groups']),
                valStoredInside='%d' % sum(g['inside'] for g in limited), valStoredKnown='%d' % sum(g['known'] for g in limited), valStoredFree='%d' % sum(g['n'] for g in s['groups'] if not g['limited']),
                valStoredHold='%g' % (100 * s['settings']['hold']), valStoredMistakes='%d' % len(s['proof']), valStoredCaught='%d' % sum(bool(p['caught']) for p in s['proof']))

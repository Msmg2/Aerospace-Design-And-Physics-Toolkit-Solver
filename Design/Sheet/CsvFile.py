'''
Reading and writing the CSV file of a parameter sheet (Docs/Parameter_Sheet_Plan.md, Stage 1).

read(path or text)  -> ([Cell], [Problem]): the rows that hold a value, with their line numbers
write(path, rows)   writes [Rows.Row] (UTF-8 with a byte-order mark, comma separated)
text(rows)          the same as a string

The header row names the columns, in any order: part, parameter, value (needed), unit, source,
description (and any other column, which is skipped). Before it only empty rows and comments
(a first cell starting with #) may stand. The separator is a comma, a semicolon or a tab (whatever
splits the header row into those names); the character set is UTF-8, else that of Windows.
'''
import io
import csv
from collections import namedtuple

Cell = namedtuple('Cell', 'line part param value unit source')
Problem = namedtuple('Problem', 'line part param text')
COLUMNS = ('part', 'parameter', 'value', 'unit', 'source', 'description')
NEEDED = ('part', 'parameter', 'value')


def _decode(data):
    for encoding in ('utf-8-sig', 'cp1252'):
        try:
            return data.decode(encoding)
        except UnicodeDecodeError:
            pass
    return data.decode('latin-1')


def _header(cells):
    names = [c.strip().lower() for c in cells]
    return names if all(n in names for n in NEEDED) else None


def read(source):
    '''([Cell], [Problem]) of a file (a path) or of a text (it has a line break, or source is bytes)'''
    if isinstance(source, bytes):
        text = _decode(source)
    elif '\n' in source:
        text = source
    else:
        with open(source, 'rb') as f:
            text = _decode(f.read())
    lines = text.splitlines()
    first = next((i for i, line in enumerate(lines) if line.strip() and not line.lstrip().startswith('#')), None)
    if first is None:
        return [], [Problem(0, '', '', 'The file has no rows: a parameter sheet starts with the header row '
                                       'part, parameter, value, unit, source, description')]
    delimiter = None
    for d in (',', ';', '\t'):
        if _header(next(csv.reader([lines[first]], delimiter=d))):
            delimiter = d
            break
    if delimiter is None:
        return [], [Problem(first + 1, '', '', 'This is not a parameter sheet: the first row must name the columns '
                                               'part, parameter and value (and may name unit, source, description)')]
    reader = csv.reader(io.StringIO(text), delimiter=delimiter)
    cells, problems, columns = [], [], None
    for record in reader:
        line = reader.line_num
        if not any(c.strip() for c in record) or record[0].lstrip().startswith('#'):
            continue
        if columns is None:
            columns = _header(record)
            continue

        def get(name):
            i = columns.index(name) if name in columns else None
            return record[i].strip() if i is not None and i < len(record) else ''
        if any(c.strip() for c in record[len(columns):]):
            what = {',': 'commas', ';': 'semicolons', '\t': 'tabs'}[delimiter]
            problems.append(Problem(line, get('part'), get('parameter'),
                                    'this row has more cells than the header: a value with %s in it must be in quotes '
                                    '(a spreadsheet program does that when it saves)' % what))
            continue
        cells.append(Cell(line, get('part'), get('parameter'), get('value'), get('unit'), get('source')))
    return cells, problems


def text(rows):
    '''the CSV text of [Rows.Row]: a header, then a row each (a comment row has only its first cell)'''
    out = io.StringIO()
    writer = csv.writer(out, lineterminator='\r\n')
    writer.writerow(COLUMNS)
    for r in rows:
        if r.part.startswith('#'):
            writer.writerow([r.part])
        else:
            writer.writerow([r.part, r.param, r.value, r.unit, r.source, r.description])
    return out.getvalue()


def write(path, rows):
    '''write the rows to a CSV file that Excel opens with its degree and square signs (UTF-8 with a BOM)'''
    content = text(rows)                          # (first, so a failure leaves no half-written file)
    with open(path, 'w', encoding='utf-8-sig', newline='') as f:
        f.write(content)

"""Small file helpers shared by the H030 extractor and offline analysis."""
import csv
import io
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'
PREV = HERE.parent / 'H029-kinome-negatives' / 'data'
CASES = ('A178', 'A117', 'A161')
GROUPS = ('all', 'S', 'S_band', 'protein')
N = 211888
K = 372


def check(cond, what):
    if not cond:
        raise ValueError(what)


def read(path):
    with path.open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f))


def cases():
    selected = {x['id'] for x in read(PREV / 'review.csv')
                if x['scope'] == 'signor' and x['evidence'] == 'direct'}
    check(selected == set(CASES), 'H029 review scope')
    changes = {x['id']: x for x in read(PREV / 'changes.csv')}
    return [changes[i] for i in CASES]


def save(path, rows, verify):
    buf = io.StringIO(newline='')
    out = csv.DictWriter(buf, fieldnames=rows[0], lineterminator='\n')
    out.writeheader()
    out.writerows(rows)
    if verify:
        check(buf.getvalue() == path.read_text(encoding='utf8'), f'Drift in {path.name}')
    else:
        path.parent.mkdir(exist_ok=True)
        path.write_text(buf.getvalue(), encoding='utf8', newline='')
    print(f'{path.name}: {len(rows)}')

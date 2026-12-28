"""Offline tabular helpers for the IKKβ evidence audit."""
import csv
import io
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA, RESULTS = HERE / 'data', HERE / 'results'
SITES = ('T8', 'S92', 'S180', 'S183')


def require(test, msg):
    if not test:
        raise ValueError(msg)


def read(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def save(path, rows, check):
    buf = io.StringIO(newline='')
    w = csv.DictWriter(buf, fieldnames=rows[0], lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
    if check:
        require(buf.getvalue() == path.read_text(encoding='utf-8'), f'Changed: {path}')
    else:
        path.parent.mkdir(exist_ok=True)
        path.write_text(buf.getvalue(), encoding='utf-8', newline='')
    print(f'{path.name}: {len(rows)}')

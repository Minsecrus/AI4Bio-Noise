"""Fetch or verify the H027 representatives. Raw files are kept outside version control."""
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import time
import urllib.request


HERE = Path(__file__).resolve().parent
P27 = HERE.parents[1] / 'H027-rare-states'
P28 = HERE.parents[1] / 'H028-conditions'
RAW = HERE.parents[2] / 'data/raw/tier1_fulltext/H032/observations'
GRAPH = 'https://data.rcsb.org/graphql'
QUERY = """query ($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    pdbx_related_exp_data_set {data_reference db_source data_set_type}
    rcsb_external_references {link type id}
  }
}"""


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def table(name, rows, check):
    buf = io.StringIO(newline='')
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    path = HERE / name
    if check:
        if path.read_text(encoding='utf-8') != buf.getvalue():
            raise ValueError(f'File differs: {name}')
    else:
        path.write_text(buf.getvalue(), encoding='utf-8', newline='')


def pull(name, url, ids, fetch, manifest):
    path = RAW / name
    if not path.exists() and fetch:
        path.parent.mkdir(parents=True, exist_ok=True)
        payload = json.dumps(dict(query=QUERY, variables=dict(ids=ids))).encode() if ids else None
        req = urllib.request.Request(url, data=payload, headers={'User-Agent': 'AI4Bio-Noise-public-metadata/1.0'})
        if ids:
            req.add_header('Content-Type', 'application/json')
        for i in range(4):
            try:
                with urllib.request.urlopen(req, timeout=55) as response:
                    b = response.read()
                if ids:
                    entries = json.loads(b)['data']['entries']
                    if sorted(e['rcsb_id'] for e in entries) != sorted(ids):
                        raise ValueError('Entries missing')
                elif b'_refln.index_h' not in gzip.decompress(b):
                    raise ValueError(f'Invalid reflection file for {name}')
                path.write_bytes(b)
                print(name, len(b), flush=True)
                break
            except (OSError, ValueError, KeyError, TypeError):
                if i == 3:
                    raise
                time.sleep(2 ** i)
    b = path.read_bytes()
    manifest.append(dict(file=name, bytes=len(b), sha256=hashlib.sha256(b).hexdigest(),
                         url=url, ids=' '.join(ids)))
    return b


def archive(fetch, check):
    ids = [r['pdb'] for r in read(P27 / 'results/density.csv')]
    assert len(set(ids)) == len(ids) == 20
    manifest = []
    pull('related.json', GRAPH, ids + ['5FBS'], fetch, manifest)
    for pdb in ids:
        name = f'{pdb.lower()}-sf.cif.gz'
        pull(name, 'https://files.rcsb.org/download/' + name, [], fetch, manifest)
    table('sources.csv', manifest, check)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fetch', action='store_true')
    parser.add_argument('--check', action='store_true')
    options = parser.parse_args()
    archive(options.fetch, options.check)

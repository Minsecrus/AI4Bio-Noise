"""Check the 20 public project URLs separately from the PDB link fields."""
import argparse
import hashlib
import re
import runpy
import time
import urllib.error
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
src = runpy.run_path(str(HERE / 'sources.py'))
RAW = src['RAW']


def project(pdb, fetch):
    url = f'https://www.proteindiffraction.org/project/{pdb.lower()}/'
    path = RAW / (pdb.lower() + '.html')
    if fetch and not path.exists():
        req = urllib.request.Request(url, headers={'User-Agent': 'AI4Bio-Noise-public-metadata/1.0'})
        for trial in range(4):
            try:
                with urllib.request.urlopen(req, timeout=30) as response:
                    body = response.read()
                path.write_bytes(body)
                break
            except urllib.error.HTTPError as e:
                if e.code == 404:
                    body = e.read()
                    if b'Page not found' in body and url.split('.org')[1].encode() in body:
                        path.write_bytes(body)
                        break
                if trial == 3:
                    raise
            except OSError:
                if trial == 3:
                    raise
            time.sleep(2 ** trial)
    body = path.read_bytes()
    text = body.decode()
    missing = 'Page not found' in text and url.split('.org')[1] in text
    doi = re.search(r'doi:(10\.18430/[a-zA-Z0-9]+)', text)
    if not (missing or doi):
        raise ValueError('Unresolved project page ' + pdb)
    return dict(pdb=pdb, url=url, file=path.name, bytes=len(body), sha256=hashlib.sha256(body).hexdigest(),
                outcome='page_not_found' if missing else 'listed', doi=doi[1] if doi else '')


def run(fetch=False, check=False):
    if fetch:
        RAW.mkdir(parents=True,exist_ok=True)
    projects = [project(r['pdb'],fetch) for r in src['read'](src['P27']/'results/density.csv')]
    src['table']('projects.csv', projects, check)
    print(len(projects),'project pages checked, found:',[r['pdb'] for r in projects if r['doi']])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    parser.add_argument('--fetch',action='store_true')
    options = parser.parse_args()
    run(options.fetch,options.check)

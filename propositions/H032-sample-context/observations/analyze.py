"""Reproduce a fixed H028 classifier from reflection headers, without coordinates."""
import argparse
import gzip
import json
import math
from pathlib import Path
import re
import runpy
from statistics import mean

HERE = Path(__file__).resolve().parent
src = runpy.run_path(str(HERE / 'sources.py'))
read, table, RAW, P27, P28 = (src[k] for k in ('read', 'table', 'RAW', 'P27', 'P28'))
model = runpy.run_path(str(P28 / 'analyze.py'))
CELL = model['CELL']


def link_rows():
    entries = json.loads((RAW / 'related.json').read_bytes())['data']['entries']
    for e in entries:
        data = e['pdbx_related_exp_data_set'] or []
        refs = e['rcsb_external_references'] or []
        image = {r['data_reference'] for r in data if r['data_set_type'] == 'diffraction image data'}
        ext = {r['id'] for r in refs if r['type'] == 'PROTEIN DIFFRACTION'}
        yield dict(pdb=e['rcsb_id'], datasets=len(data), external=len(refs),
                   image=' '.join(sorted(image)), protein_diffraction=' '.join(sorted(ext)),
                   other_data=' '.join(sorted({r['data_reference'] for r in data} - image)))


def block(pdb, text, i):
    """Strict parser for the observed layout only. One line per reflection."""
    head, loop = text.split('loop_')
    fields = {t[0]: t[1] for line in head.splitlines() if line.startswith('_')
              for t in [line.split()]}
    if fields['_entry.id'].upper() != pdb:
        raise ValueError('Unexpected entry')
    sg = fields['_symmetry.Int_Tables_number']
    cell = {k: float(fields['_cell.' + k]) for k in CELL}
    columns = {}
    n = f = fs = obs_i = free_f = 0
    keys = set()
    for line in loop.splitlines():
        if not line or line.startswith('#'):
            continue
        if line.startswith('_refln.') and n == 0:
            columns[line.strip()[7:]] = len(columns)
            continue
        parts = line.split()
        if len(parts) != len(columns):
            raise ValueError((pdb, 'Reflection row does not match header', line))
        n += 1
        keys.add(tuple(int(parts[columns['index_' + k]]) for k in 'hkl'))
        def numeric(k):
            return k in columns and parts[columns[k]] not in ('.','?') and math.isfinite(float(parts[columns[k]]))
        obs_i += numeric('intensity_meas')
        if numeric('F_meas_au'):
            f += 1
            fs += numeric('F_meas_sigma_au')
            free_f += parts[columns['status']] == 'f'
    if n == 0:
        raise ValueError('Empty reflection block')
    return dict(pdb=pdb, block=i, name=head.splitlines()[0].strip(), space_group=sg, **cell,
                rows=n, hkl=len(keys), F=f, F_sigma=fs, F_status_f=free_f, I=obs_i)


def archive_rows(ids):
    for pdb in ids:
        data = gzip.decompress((RAW / (pdb.lower()+'-sf.cif.gz')).read_bytes()).decode()
        parts = re.split('^data_', data, flags=re.M)
        if parts[0].strip() or len(parts) < 2:
            raise ValueError('Unsupported file header')
        for i, s in enumerate(parts[1:], 1):
            yield block(pdb, s, i)


def analyze(reps, reflections, links):
    group = model['grouped']
    by_id = group(reflections, 'pdb')
    positions = group(read(P27 / 'data/validation.csv'), 'pdb')
    train, test = model['split'](model['load_records'](), 2021)
    expected = {(r['pdb'], r['protein']): r for r in read(P28 / 'results/predictions.csv')}
    link = {e['pdb']: e for e in links}
    assert len(link) == 21 and link['5FBS']['protein_diffraction']
    details, forecast = [], {}
    for r in reps:
        pdb, acc = r['pdb'], r['protein']
        blocks = by_id[pdb]
        b = blocks[0]
        lattice = (b['space_group'], *(float(b[k]) for k in CELL))
        if not all((v['space_group'], *(float(v[k]) for k in CELL)) == lattice for v in blocks):
            raise ValueError(f'Discordant headers for {pdb}')
        if int(b['F']) == 0 or int(b['hkl']) != int(b['rows']):
            raise ValueError(f'Unexpected primary reflection block for {pdb}')
        row, = [item for item in test[acc] if item['pdb'] == pdb]
        old = train[acc]
        wt = model['weights'](old)
        prior = model['distribution'](old, wt)
        probs, mass = model['predict'](old, wt, prior, row | dict(lattice=lattice))
        base = expected[pdb, acc]
        deltas = {}
        for m in ('B','C'):
            deltas[m] = max(abs(v - float(base[m+'_'+k])) for v,k in zip(probs[m], model['STATES']))
        assert deltas['B'] <= 1e-8 and base['state'] == row['state']
        forecast[pdb] = (row, probs)
        local = positions[pdb]
        assert set(int(t['position']) for t in local) == {17,24,81,82}
        have = sum(bool(t['max_rsrz'] and t['min_rscc']) for t in local)
        flagged = sum(float(t['max_rsrz'])>2 for t in local if t['max_rsrz'])
        assert len(local) == 4 and flagged == int(r['above_two'])
        meta = link[pdb]
        details.append(dict(protein=acc, gene=r['gene'], group=r['group'], pdb=pdb,
                            state=row['state'], blocks=len(blocks), F=int(b['F']), I=int(b['I']),
                            image=int(bool(meta['image'] or meta['protein_diffraction'])),
                            same_lattice=int(lattice == row['lattice']),
                            max_edge_diff=f"{max(abs(x-y) for x,y in zip(lattice[1:4],row['lattice'][1:4])):.6f}",
                            max_angle_diff=f"{max(abs(x-y) for x,y in zip(lattice[4:],row['lattice'][4:])):.6f}",
                            lattice_mass=f"{mass['L']:.8f}", C_max_delta=f"{deltas['C']:.12f}",
                            matches_C=int(deltas['C']<=1e-8), coverage=have, flagged=flagged,
                            **{m+'_top':model['top'](probs[m]) for m in ('B','C')}))
    pairs = []
    for acc, rs in group(details, 'protein').items():
        a,b = sorted(rs,key=lambda t:t['group'])
        assert (a['group'],b['group']) == ('common','minor')
        x,p = forecast[a['pdb']]
        y,q = forecast[b['pdb']]
        assert x['state'] != y['state']
        clean = a['coverage'] + b['coverage'] == 8 and not (a['flagged'] + b['flagged'])
        out = dict(protein=acc, gene=a['gene'], common=a['pdb'], minor=b['pdb'],
                   same_paper=int(x['paper']==y['paper']), passes=int(clean))
        loss = model['loss']
        for m in ('B','C'):
            d = (loss(p[m],y['state']) + loss(q[m],x['state'])
                 - loss(p[m],x['state']) - loss(q[m],y['state']))
            out[m+'_swap_minus_observed'] = f'{d:.10f}'
            out[m+'_score'] = .5 if abs(d) <= 2e-12 else int(d>0)
        pairs.append(out)
    return details, pairs


def run(check=False, verify=False, fetch=False):
    reps = read(P27 / 'results/density.csv')
    ids = [r['pdb'] for r in reps]
    if verify or fetch:
        src['archive'](fetch, check)
        blocks = list(archive_rows(ids))
        links = list(link_rows())
        table('reflections.csv', blocks, check)
        table('links.csv', links, check)
    blocks, links = read(HERE/'reflections.csv'), read(HERE/'links.csv')
    if set(ids) != {r['pdb'] for r in blocks} or set(ids) | {'5FBS'} != {r['pdb'] for r in links}:
        raise ValueError('Representative mismatch')
    details, pairs = analyze(reps, blocks, links)
    table('entries.csv', details, check)
    table('pairs.csv', pairs, check)
    print('entries:',len(details),'blocks:',len(blocks))
    print({k:sum(r[k] for r in details) for k in ('F','I','image','same_lattice','matches_C','coverage','flagged')})
    summary = []
    for test in (False,True):
        pool = [r for r in pairs if r['passes'] or not test]
        for m in ('B','C'):
            items = [r for r in details if r['protein'] in {s['protein'] for s in pool}]
            scores = [r[m+'_score'] for r in pool]
            hits = [r['group'] for r in items if r[m+'_top'] == r['state']]
            summary.append(dict(subset='rsrz' if test else 'all', model=m, pairs=len(pool),
                                correct=scores.count(1), ties=scores.count(.5), reversed=scores.count(0),
                                pairing=f'{mean(scores):.8f}', common_top_hits=hits.count('common'),
                                minor_top_hits=hits.count('minor'), entries=len(items)))
    table('summary.csv', summary, check)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    parser.add_argument('--verify-local',action='store_true')
    parser.add_argument('--fetch',action='store_true')
    args = parser.parse_args()
    run(args.check, args.verify_local, args.fetch)

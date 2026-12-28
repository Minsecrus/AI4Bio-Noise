"""Reconstruct H030 counts from the pinned AFDB release and public records."""
import argparse
import csv
import hashlib
import json
from itertools import islice

import numpy as np

from archives import evidence
from common import CASES, DATA, GROUPS, HERE, K, N, PREV, cases, check, read, save

ROOT = HERE.parents[1] / 'data/raw/tier1_fulltext'
OLD, NEW = ROOT/'H029', ROOT/'H030'
MATRIX = OLD/'afk_human.csv'


def validate():
    files = read(DATA/'sources.csv')
    check(len({x['file'] for x in files}) == len(files), 'Duplicate archive')
    for x in files:
        path = ROOT/x['file']
        with path.open('rb') as f:
            check(path.stat().st_size == int(x['bytes'])
                  and hashlib.file_digest(f, 'sha256').hexdigest() == x['sha256'], str(path))
    print(f'{len(files)} source files verified')


def reference(acc, md5, position=None):
    doc = json.loads((NEW/(acc+'.json')).read_bytes())
    seq = doc['sequence']['value']
    audit = doc['entryAudit']
    check(doc['primaryAccession'] == acc and doc['organism']['taxonId'] == 9606, acc)
    check(hashlib.md5(seq.encode()).hexdigest() == md5 == doc['sequence']['md5'].lower(), acc)
    aa = seq[int(position)-1] if position else ''
    check(not position or aa == 'S', acc)
    return dict(accession=acc, gene=doc['genes'][0]['geneName']['value'],
                length=len(seq), sequence_version=audit['sequenceVersion'],
                last_sequence_update=audit['lastSequenceUpdateDate'],
                annotation_date=audit['lastAnnotationUpdateDate'], md5=md5,
                position=position or '', residue=aa)


def anchors(panel):
    wanted = {(x['substrate'], x['position'], x['residue']): x['id'] for x in cases()}
    keys = tuple(f'afk_1,{a}_human_'.encode() for a, _, _ in wanted)
    found = {}
    with MATRIX.open('rb') as f:
        fields = f.readline().decode().strip().split(',')
        for row in csv.DictReader((b.decode() for b in f if b.startswith(keys)), fieldnames=fields):
            key = (row['substrate_accession'], row['unp_residue_number'], row['unp_residue_name'])
            if key in wanted:
                check(wanted[key] not in found, 'Duplicate case')
                found[wanted[key]] = row
    check(set(found) == set(CASES), 'Missing case')
    sites, refs, scores = [], [], []
    for x in cases():
        i = x['id']
        q = found[i]
        raw = json.loads(q['kinase_scores'])
        check(raw.keys() == panel.keys(), 'Target panel')
        scores.append([raw[k] for k in panel])
        sites.append(dict(id=i, substrate=x['substrate'], position=x['position'],
                          residue=x['residue'], md5=q['substrate_sequence_checksum'],
                          band=q['confidence_classification'], etd=q['site_prediction_confidence']))
        refs.append(reference(x['substrate'], q['substrate_sequence_checksum'], x['position']))
        for k in [x['kinase'], *x['old'].split('|')]:
            refs.append(reference(k, panel[k]['kinase_sequence_checksum']))
    return sites, refs, np.asarray(scores)


def counts(arr, target):
    # Strictly above the 11th score iff worst tied rank <= 10.
    cut = np.partition(arr, -11, axis=1)[:, -11, None]
    return np.stack([(arr < target).sum(0), (arr == target).sum(0),
                     (arr > target).sum(0), (arr > cut).sum(0)], axis=1)


def cohort_targets(panel):
    additions = {x['id']: x for x in read(PREV/'changes.csv')}
    wanted = {}
    for q in read(PREV/'rank_inputs.csv'):
        if q['rank']:
            x = additions[q['id']]
            key = x['substrate'], x['position'], x['residue']
            pairs = wanted.setdefault(key, {})
            pairs[x['kinase']] = ('added', int(q['rank']))
            for k, rank in zip(x['old'].split('|'), q['old_ranks'].split('|'), strict=True):
                pairs[k] = ('old', int(rank))
    check(len(wanted) == 70, 'Cohort')
    found = {}
    with MATRIX.open('rb') as f:
        fields = f.readline().decode().strip().split(',')
        accessions = {a.encode() for a, _, _ in wanted}
        subset = (line.decode() for line in f if line.split(b',', 3)[2] in accessions)
        for row in csv.DictReader(subset, fieldnames=fields):
            key = (row['substrate_accession'], row['unp_residue_number'], row['unp_residue_name'])
            if key in wanted:
                scores = json.loads(row['kinase_scores'])
                found[key] = [scores[k] for k in panel]
    check(wanted.keys() == found.keys(), 'Cohort sites')
    return wanted, np.array([found[key] for key in wanted])


def accumulate(block, targets, totals):
    # Sorting each kinase within each block gives exact additive counts for many sites.
    if not len(block):
        return
    ordered = np.sort(block.T, axis=1)
    for j, column in enumerate(ordered):
        totals[:, j, 0] += np.searchsorted(column, targets[:, j], side='left')
        totals[:, j, 1] += np.searchsorted(column, targets[:, j], side='right')


def scaled_rows(panel, wanted, targets, hist, sizes):
    out = []
    keys = list(panel)
    for aa, (idx, counts_) in hist.items():
        for key_idx, freqs in zip(idx, counts_, strict=True):
            key, scores = list(wanted)[key_idx], targets[key_idx]
            mid = freqs.sum(axis=1)
            check(np.all(freqs[:, 1] > freqs[:, 0]), 'Target included')
            for k, (role, rank) in wanted[key].items():
                j = keys.index(k)
                check(int((scores >= scores[j]).sum()) == rank, 'Archive scores '+str(key))
                out.append(dict(site=f'{key[0]}_{aa}{key[1]}', role=role, kinase=k, sites=sizes[aa],
                                raw_rank=rank, lower=freqs[j, 0], equal=freqs[j, 1]-freqs[j, 0],
                                scaled_first=1+(mid > mid[j]).sum(), scaled_last=(mid >= mid[j]).sum()))
    return out


def scan(panel, sites, scores):
    bins = {(x['id'], g): np.zeros((K, 4), dtype=np.int64) for x in sites for g in GROUPS}
    wanted, targets = cohort_targets(panel)
    hist, sizes = {}, {'S': 0, 'T': 0}
    for aa in sizes:
        idx = [j for j, key in enumerate(wanted) if key[2] == aa]
        hist[aa] = idx, np.zeros((len(idx), K, 2), dtype=np.int64)
    n, keys = 0, set()
    with MATRIX.open(encoding='utf8', newline='') as f:
        rows = csv.DictReader(f)
        while batch := list(islice(rows, 4096)):
            n += len(batch)
            matrix = np.empty((len(batch), K))
            for j, x in enumerate(batch):
                data = json.loads(x['kinase_scores'])
                check(data.keys() == panel.keys() and x['resource_id'] == 'afk_1'
                      and x['substrate_taxid'] == '9606', 'AFDB panel')
                keys.add((x['substrate_accession'], x['unp_residue_number']))
                matrix[j] = [data[k] for k in panel]
            check(np.all((0 <= matrix) & (matrix <= 1)), 'Score range')
            ser = np.array([x['unp_residue_name'] == 'S' for x in batch])
            check(all(x['unp_residue_name'] in sizes for x in batch), 'Unsupported residue')
            for aa, sel in [('S', ser), ('T', ~ser)]:
                indices, totals = hist[aa]
                sizes[aa] += int(sel.sum())
                accumulate(matrix[sel], targets[indices], totals)
            bands = np.array([x['confidence_classification'] for x in batch])
            acc = np.array([x['substrate_accession'] for x in batch])
            for site, target in zip(sites, scores, strict=True):
                subsets = (matrix, matrix[ser], matrix[ser & (bands == site['band'])],
                           matrix[acc == site['substrate']])
                for g, subset in zip(GROUPS, subsets, strict=True):
                    if len(subset):
                        bins[site['id'], g] += counts(subset, target)
    check(n == len(keys) == N, 'Human release coverage')
    return bins, scaled_rows(panel, wanted, targets, hist, sizes)


def observations(panel, sites, scores, bins):
    out = []
    for site, row in zip(sites, scores, strict=True):
        for j, (k, header) in enumerate(panel.items()):
            rec = dict(id=site['id'], kinase=k, name=header['kinase_name'],
                       family=header['kinase_family'], score=str(row[j]))
            for g in GROUPS:
                rec.update(zip([g+'_'+stat for stat in ('lower', 'equal', 'higher', 'top10')],
                               bins[site['id'], g][j], strict=True))
            out.append(rec)
    return out


def main(verify):
    validate()
    for name, rows in evidence().items():
        save(DATA/(name+'.csv'), rows, verify)
    panel = {m['kinase_accession']: m for m in read(OLD/'human_meta.csv')}
    check(len(panel) == K, 'Kinase count')
    sites, refs, scores = anchors(panel)
    bins, scaled = scan(panel, sites, scores)
    save(DATA/'sites.csv', sites, verify)
    save(DATA/'reference.csv', refs, verify)
    save(DATA/'counts.csv', observations(panel, sites, scores, bins), verify)
    save(DATA/'scaled.csv', scaled, verify)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    main(parser.parse_args().check)

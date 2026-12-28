"""Rebuild H029 compact observations from the pinned local downloads.

The raw files are ignored by Git. No API calls or model runs here.
"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
import gzip
import lzma
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from analyze import DATA, HERE, check, rank, read, table

ROOT = HERE.parents[1] / 'data/raw/tier1_fulltext'
RAW = ROOT / 'H029'
SPECIES = ('human', 'mouse', 'fruit_fly', 'worm', 'byeast', 'fyeast')
CATEGORIES = ('known', 'same_family', 'within_group', 'between_groups')
ALIASES = {'CDC2': 'CDK1', 'CRK7': 'CDK12', 'p38a': 'MAPK14', 'p38b': 'MAPK11',
           'p38g': 'MAPK12', 'p38d': 'MAPK13', 'CDK-family': 'CDK-family'}


def js(name):
    return json.loads((RAW/name).read_bytes())


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def validate():
    src = read(DATA/'sources.csv')
    check(len({x['file'] for x in src}) == len(src), 'Duplicated source')
    for x in src:
        path = ROOT/x['file']
        check(path.stat().st_size == int(x['bytes']) and digest(path) == x['sha256'], str(path))
    print(f'{len(src)} local files verified')


def spreadsheet(file):
    """GPS attachments have a single populated sheet. Respect sparse cell references."""
    with ZipFile(file) as z:
        strings = [''.join(n.text or '' for n in el.findall('.//{*}t'))
                   for el in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        tree = ET.fromstring(z.read('xl/worksheets/sheet1.xml'))
        rows = []
        for row in tree.findall('.//{*}row'):
            cells = {'row': int(row.attrib['r'])}
            for c in row.findall('{*}c'):
                val = c.findtext('{*}v')
                if val is None:
                    continue
                col = c.attrib['r'].rstrip('0123456789')
                cells[col] = strings[int(val)] if c.get('t') == 's' else val
            if len(cells) > 1:
                rows.append(cells)
    return rows


def name_check():
    uni = js('hgnc_sub.json')['results']
    names = {q['genes'][0]['geneName']['value']: q for q in uni}
    for name, expected in ALIASES.items():
        if name == 'CDK-family':
            continue
        ref = names[expected]
        if name[:3] == 'p38':
            text = 'p38 ' + dict(a='alpha', b='beta', g='gamma', d='delta')[name[-1]]
            check(text in str(ref['proteinDescription']), expected)
        else:
            check(name in {s['value'] for s in ref['genes'][0]['synonyms']}, expected)


def make_site(s):
    return f'{s[0]}_{s[2]}{s[1]}'


def gps():
    name_check()
    with ZipFile(RAW/'gps6.zip') as z:
        test = spreadsheet(io.BytesIO(z.read('Table S4.xlsx')))[2:]
        all6 = spreadsheet(io.BytesIO(z.read('Table S5.xlsx')))[3:]
    all5 = spreadsheet(RAW/'gps5_s4.xlsx')[4:]
    check((len(test), len(all6), len(all5)) == (326, 30369, 23195), 'GPS scope')
    prefix, last = all6[:-len(test)], all6[-len(test):]
    index = defaultdict(list)
    for q in prefix:
        index[(q['A'], q['B'], q['C'], q['E'])].append(q)
    ids = []
    for t, tail in zip(test, last):
        check(tuple(t[i] for i in 'BCDA') == tuple(tail[i] for i in 'ABCD'), 'S4 vs S5 tail')
        a = t['A']
        pos = tuple(t[i] for i in 'BCD')
        old = index[(*pos, tail['E'])]
        matched = [q for q in old if q['D'] == ALIASES[a]]
        ids.append(dict(s4=t['row'], s5=tail['row'], species=tail['E'], site=make_site(pos),
                        alias=a, normalized=ALIASES[a], literal=int(any(q['D'] == a for q in old)),
                        site_match=int(bool(old)), matched_sheet_rows='|'.join(str(q['row']) for q in matched),
                        same_source=int(any(q['F'] == tail['F'] for q in matched))))
    g5 = defaultdict(dict)
    g6 = defaultdict(set)
    for x in all5:
        if x['G'] == 'Homo sapiens':
            g5[x['C'], x['D'], x['E']][x['A']] = x['B']
    for x in all6:
        if x['E'] == 'Homo sapiens':
            g6[x['A'], x['B'], x['C']].add(x['D'])
    return ids, g5, g6


def family(kinase, old, panel):
    if kinase in old:
        return 'known'
    if any(panel[k] == panel[kinase] for k in old):
        return 'same_family'
    if any(panel[k][0] == panel[kinase][0] for k in old):
        return 'within_group'
    return 'between_groups'


def release():
    result = []
    schemas = []
    intro = (RAW/'kinome_index.html').read_text(encoding='utf8')
    for sp in SPECIES:
        check(f'href="{sp}/"' in intro, sp)
        index = (RAW/f'{sp}.html').read_text(encoding='utf8')
        listing = re.findall(r'href="([^/?]+)"', index)
        check(sorted(listing) == ['afk_phosphosite_kinase_prediction_score.csv',
                                  'afk_predicted_kinase_metadata.csv'], sp)
        meta = read(RAW/f'{sp}_meta.csv')
        panel = {x['kinase_accession']: (x['kinase_group'], x['kinase_family']) for x in meta}
        check(len(meta) == len(panel), 'Kinase identifier collision')
        taxid, = {a['kinase_taxid'] for a in meta}
        chunk = (RAW/f'{sp}_head.csv').read_bytes()
        check(len(chunk) == 262144, 'Wrong range size')
        rows = list(csv.DictReader(io.StringIO(chunk.rsplit(b'\n', 1)[0].decode('utf8'))))
        for q in rows:
            scores = json.loads(q['kinase_scores'])
            check(panel.keys() == scores.keys() and q['substrate_taxid'] == taxid, 'Unmatched panel')
            check(all(0 <= v <= 1 for v in scores.values()), 'Probability')
        if sp == 'human':
            human = panel
        if not schemas:
            schemas = [dict(source=k, fields='|'.join(d)) for k, d in
                       [('metadata', meta[0]), ('prediction', rows[0])]]
        check([s['fields'] for s in schemas] == ['|'.join(meta[0]), '|'.join(rows[0])], 'Column drift')
        result.append(dict(species=sp, taxid=taxid, files=len(listing), kinases=len(panel),
                           complete_prefix_rows=len(rows), prefix_scores=len(panel)*len(rows)))
    for k, obj in js('openapi.json')['components']['schemas'].items():
        if k.startswith(('Kinase', 'Phosphorylation', 'Phosphosite')):
            schemas.append(dict(source=k, fields='|'.join(obj.get('properties', {}))))
    return result, schemas, human


def archive(new):
    stream = (gzip.open(RAW/'omni_latest.tsv.gz', 'rt', encoding='utf8') if new
              else lzma.open(RAW/'omni2023.xz', 'rt', encoding='utf8'))
    with stream:
        return [q for q in csv.DictReader(stream, delimiter='\t') if
                q['ncbi_tax_id'] == '9606' and q['modification'] == 'phosphorylation'
                and q['residue_type'] in ('S', 'T')]


def site(x):
    return x['substrate'], x['residue_offset'], x['residue_type']


def typed(rows, panel):
    selected, excluded = defaultdict(dict), set()
    for q in rows:
        k, s = q['enzyme'], site(q)
        if q['isoforms'] != '1' or k not in panel:
            excluded.add(s)
        else:
            check(k not in selected[s], 'Nonunique relation')
            selected[s][k] = q
    return selected, excluded


def citations(changes):
    refs = {}
    for i in range(3):
        response = js(f'refs{i}.json')
        for q in response['resultList']['result']:
            check(q['source'] == 'MED' and q['id'] not in refs, 'Ambiguous citation')
            refs[q['id']] = q
    keys = {p for x in changes for p in x['pmids'].split('|') if p}
    check(refs.keys() == keys, 'Missing reference dates')
    return [dict(pmid=p, date=q['firstPublicationDate'], doi=q.get('doi', ''), pmcid=q.get('pmcid', ''))
            for p, q in sorted(refs.items())]


def changes(panel, g5, g6):
    oldrows, newrows = archive(False), archive(True)
    old, bad = typed(oldrows, panel)
    new, _ = typed(newrows, panel)
    common = (old.keys() & new.keys()) - bad
    full_new = defaultdict(set)
    for q in newrows:
        full_new[site(q)].add(q['enzyme'])
    flow = dict(old_st=len(oldrows), new_st=len(newrows), old_sites=len(old), new_sites=len(new),
                shared=len(old.keys() & new.keys()), old_resolved=len(old.keys()-bad),
                common=len(common), all_old_retained=sum(old[s].keys() <= new[s].keys() for s in common))
    pool = [Counter(), Counter()]
    rows = []
    by_old = {}
    for s in sorted(common):
        ks = frozenset(old[s])
        keep = int(ks <= new[s].keys())
        if ks not in by_old:
            by_old[ks] = Counter(family(k, ks, panel) for k in panel)
        pool[keep].update(by_old[ks])
        pool[keep]['sites'] += 1
        for k in sorted(new[s].keys()-ks):
            q = new[s][k]
            refs = q['references'].split(';') if q['references'] else []
            check(all(re.fullmatch(r'[^:]+:\d+', ref) for ref in refs), 'Unexpected citation')
            rows.append(dict(id=f'A{len(rows)+1:03}', site=make_site(s), substrate=s[0], position=s[1],
                             residue=s[2], kinase=k, name=q['enzyme_genesymbol'],
                             old='|'.join(sorted(ks)), category=family(k, ks, panel),
                             retained_old=keep, sources=q['sources'].replace(';', '|'),
                             signor=int('SIGNOR' in q['sources'].split(';')),
                             pmids='|'.join(sorted({p.split(':')[1] for p in refs})),
                             gps5_pair=int(k in g5[s]), gps5_names='|'.join(sorted(set(g5[s].values()))),
                             gps6_names='|'.join(sorted(g6[s]))))
    pools = [dict(retained_old=i, sites=c['sites'], **{k: c[k] for k in CATEGORIES})
             for i, c in enumerate(pool)]
    return [flow], pools, rows, full_new


def api_records(keys, panel):
    missing = {q['file'].split('/')[-1] for q in read(DATA/'unavailable.csv')
               if q['status'] == '404'}
    urls = {}
    for s in sorted(keys):
        file = f'{s[0]}_{s[1]}.json'
        if file in missing:
            continue
        row, = js(file)['results']
        check((row['substrate_accession'], str(row['unp_residue_number']), row['unp_residue_name']) == s,
              f'API site mismatch {file}')
        vals = {i['kinase_accession']: i['score'] for i in row['kinases']}
        check(len(row['kinases']) == len(vals) and vals.keys() == panel.keys(), f'API panel {file}')
        urls[s] = vals
    check(len(urls) + len(missing) == len(keys), 'Unknown API omission')
    return urls


def ftp_records(keys, panel):
    rows = {}
    seen = set()
    total = 0
    checksums = {}
    with (RAW/'afk_human.csv').open(encoding='utf8', newline='') as f:
        for row in csv.DictReader(f):
            check(row['resource_id'] == 'afk_1' and row['substrate_taxid'] == '9606', 'Wrong matrix')
            s = row['substrate_accession'], row['unp_residue_number'], row['unp_residue_name']
            check(s not in seen, 'Duplicate FTP site')
            seen.add(s)
            scores = json.loads(row['kinase_scores'])
            check(scores.keys() == panel.keys(), 'Unexpected kinases')
            total += len(scores)
            if s in keys:
                rows[s] = scores
                checksums[s] = row['substrate_sequence_checksum']
    return rows, checksums, dict(sites=len(seen), probabilities=total)


def rank_inputs(ch, full_new, panel):
    cross = [q for q in ch if q['category'] != 'same_family']
    keys = {site_derived(x) for x in cross}
    api = api_records(keys, panel)
    ftp, checksums, coverage = ftp_records(keys, panel)
    coverage.update(archive_sites=len(keys), ftp_match=len(ftp), api_match=len(api),
                    both=len(api.keys() & ftp.keys()))
    audit = []
    for x in cross:
        s = site_derived(x)
        k = x['kinase']
        rec = dict(id=x['id'], rank='', best_rank='', old_ranks='', category_size='',
                   category_rank='', category_fraction='', api_rank_low='', api_rank_high='',
                   checksum='', alternatives='')
        if s in api:
            high, low, _ = rank(api[s], k)
            rec.update(api_rank_low=low, api_rank_high=high)
        if s in ftp:
            v = ftp[s]
            old = x['old'].split('|')
            subset = {kk: val for kk, val in v.items() if family(kk, old, panel) == x['category']}
            hi, lo, _ = rank(v, k)
            class_rank, _, frac = rank(subset, k)
            signs = []
            for y in cross:
                other = y['kinase']
                if (y['substrate'] == x['substrate'] or other not in subset
                        or other in full_new[s] or site_derived(y) not in ftp):
                    continue
                sign = 'W' if v[k] > v[other] else 'L' if v[k] < v[other] else 'T'
                signs.append(y['id'] + sign)
            rec.update(rank=hi, best_rank=lo, category_size=len(subset), category_rank=class_rank,
                       category_fraction=f'{frac:.10f}', checksum=checksums[s],
                       old_ranks='|'.join(str(rank(v, a)[0]) for a in old), alternatives='|'.join(signs))
        audit.append(rec)
    return [coverage], audit


def site_derived(x):
    return x['substrate'], x['position'], x['residue']


def extract():
    ids, g5, g6 = gps()
    species, schemas, panel = release()
    flow, pool, ch, new = changes(panel, g5, g6)
    yield 'release', species
    yield 'fields', schemas
    yield 'gps_audit', ids
    yield 'flow', flow
    yield 'pools', pool
    yield 'changes', ch
    yield 'citations', citations(ch)
    coverage, ranks = rank_inputs(ch, new, panel)
    yield 'coverage', coverage
    yield 'rank_inputs', ranks


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    validate()
    for name, dataset in extract():
        table(DATA/(name+'.csv'), dataset, args.check)
        print(name, len(dataset))

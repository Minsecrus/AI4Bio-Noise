"""Rebuild small audit inputs from downloaded records. Run as a standalone CLI."""
import argparse
import csv
import gzip
import hashlib
import json
import lzma
import re
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import pymupdf
from records import DATA, HERE, SITES, read, require, save

# Same archived versions and same XLSX reader as H030, including hidden rows.
sys.path.insert(0, str(HERE.parent / 'H030-kinome-cases'))
from archives import VERSIONS, sheet

ROOT = HERE.parents[1] / 'data/raw/tier1_fulltext'
A, B, C = (ROOT / name for name in ('H029', 'H030', 'H031'))
ARTICLE = '38197897'
WB = B / 'JCB_202302048_DataS1.xlsx'


def load(path):
    return json.loads(path.read_bytes())


def verify():
    sources = read(DATA / 'sources.csv')
    for ref in sources:
        file = ROOT / ref['file']
        with file.open('rb') as f:
            require(file.stat().st_size == int(ref['bytes']) and
                    hashlib.file_digest(f, 'sha256').hexdigest() == ref['sha256'], file)
    print('Verified source files:', len(sources))


def scores(seq):
    """Use the reference to validate every coordinate. Export no peptide sequences."""
    with ZipFile(WB) as z:
        require([f for f in z.namelist() if re.fullmatch(r'xl/worksheets/sheet\d+.xml', f)]
                == ['xl/worksheets/sheet1.xml'], 'Unexpected sheet')
        meta = ET.fromstring(z.read('docProps/core.xml'))
        created = meta.findtext('{*}created')
        modified = meta.findtext('{*}modified')
    rows = []
    for n, hidden, q in sheet(WB):
        if n == 2:
            require('IKKB WT' in q['D'] and 'IKKB SA' in q['E'], 'Group order')
        if n == 3:
            require(q['A'] == 'Q13148', 'Summary')
            summary = dict(created_utc=created, modified_utc=modified, protein_row=n,
                           peptides_wt=q['H'], peptides_sa=q['I'], psm_wt=q['J'], psm_sa=q['K'])
        if n == 4:
            require([q[x] for x in 'DEFG'] == ['IonScore A2', 'IonScore B2', 'Modifications',
                    'phosphoRS Site Probabilities'], 'Columns')
        if 'Q13148' not in q.get('C', ''):
            continue
        require(q['C'] == 'Q13148', 'Shared protein group')
        peptide = q['B']
        start = seq.find(peptide)
        require(start >= 0 and seq.find(peptide, start+1) < 0, f'Ambiguous peptide in {n}')

        def site(aa, offset):
            j = int(offset) - 1
            require(0 <= j < len(peptide) and peptide[j] == aa, f'Site mismatch in {n}')
            return aa + str(start+j+1)

        mods, probs = q.get('F', ''), q.get('G', '')
        assigned = [site(a, j) for a, j in re.findall(r'([ST])(\d+)\(Phospho\)', mods)]
        require(len(assigned) == mods.count('Phospho') and bool(assigned) == bool(probs), n)
        note, values = '', {}
        if probs.startswith('Too many'):
            note = probs
        elif probs:
            for term in probs.split('; '):
                a, j, value = re.fullmatch(r'([ST])\((\d+)\): ([\d.]+)', term).groups()
                key = site(a, j)
                require(key not in values and 0 <= float(value) <= 100, n)
                values[key] = value
            require(set(assigned) <= values.keys(), n)
            require(abs(sum(map(float, values.values())) - 100*len(assigned)) <= .051*len(values), n)
        rows.append(dict(row=n, hidden=hidden, start=start+1, end=start+len(peptide),
                         wt=q.get('D', ''), sa=q.get('E', ''), assigned='|'.join(assigned),
                         localization='|'.join(a+'='+b for a, b in values.items()), note=note))
    require(n == 56804 and [x['row'] for x in rows] == list(range(5, 102)), 'Coverage')
    return rows, [dict(summary, worksheet_last_row=n)]


def signor(seq):
    doc = (C / 'signor_api.html').read_text(encoding='utf8')
    cols = re.search(r'<code>(ENTITYA\t[^<]*?\tSIGNOR_ID\tSCORE)</code>', doc).group(1).split('\t')
    with ZipFile(C / 'manual.docx') as z:
        root = ET.fromstring(z.read('word/document.xml'))
        rows = [[''.join(x.itertext()).strip() for x in tr.findall('{*}tc')]
                for tr in root.findall('.//{*}tr')]
        require(any('post translational modification and enzymatic reactions*' in str(row)
                    and 'YES' in row for row in rows), 'Mechanism constraint')
        require('phosphorylation; sumoylation' in ''.join(root.itertext()), 'Mechanism list')
    page = (B / 'sigA117.html').read_text(encoding='utf8')
    indexed = (C / 'phsignor.html').read_text(encoding='utf8')
    out = []
    with (C / 'signor.tsv').open(encoding='utf8') as f:
        for row in csv.reader(f, delimiter='\t'):
            if row[-1] == '' and len(row) == len(cols)+1:
                row.pop()
            require(len(row) == len(cols), 'SIGNOR schema')
            q = dict(zip(cols, row, strict=True))
            if (q['IDA'], q['IDB'], q['MECHANISM']) != ('O14920', 'Q13148', 'phosphorylation'):
                continue
            name, uid = q['RESIDUE'], q['SIGNOR_ID']
            site = name.replace('Ser', 'S').replace('Thr', 'T')
            pos = int(site[1:])
            require(q['SEQUENCE'].upper() == seq[pos-8:pos+7] and seq[pos-1] == site[0], uid)
            section = page.split("id='"+uid+"'", 1)[1].split('</table>', 1)[0]
            require('<td>'+name+'</td>' in section and 'HEK-293T Cell' in section and
                    q['PMID'] in section, 'SIGNOR web record')
            require(any(uid in tr and name in tr and q['PMID'] in tr and 'O14920' in tr
                        for tr in indexed.split('</tr>')), 'PhosphoSIGNOR')
            out.append(dict(site=site, signor=uid, kinase=q['IDA'], substrate=q['IDB'],
                            pmid=q['PMID'], direct=q['DIRECT'], effect=q['EFFECT'],
                            cell=q['CELL_DATA'], score=q['SCORE'], phosphosignor=1,
                            sentence_sha256=hashlib.sha256(q['SENTENCE'].strip().encode()).hexdigest()))
    require({x['site'] for x in out} == {'T8', 'S92'} and len(out) == 2, 'Pair scope')
    return sorted(out, key=lambda x: SITES.index(x['site']))


def history():
    out = []
    for date, path in VERSIONS:
        reader = gzip.open if path.suffix == '.gz' else lzma.open
        found = {s: [] for s in SITES}
        with reader(path, 'rt', encoding='utf8') as f:
            for q in csv.DictReader(f, delimiter='\t'):
                if (q['substrate'] != 'Q13148' or q['isoforms'] != '1' or q['ncbi_tax_id'] != '9606'
                        or q['modification'] != 'phosphorylation'):
                    continue
                site = q['residue_type'] + q['residue_offset']
                if site in found:
                    found[site].append(q)
        for site, hits in found.items():
            match = [q for q in hits if q['enzyme'] == 'O14920']
            require(len(match) <= 1, site)
            out.append(dict(version=date, site=site, any_enzymes='|'.join(sorted(q['enzyme'] for q in hits)),
                            ikbkb=int(bool(match)), sources=match[0]['sources'] if match else '',
                            references=match[0]['references'] if match else ''))
    return out


def models(seq):
    with (A / 'afk_human.csv').open('rb') as f:
        head = f.readline().decode().strip().split(',')
        afk = list(csv.DictReader((line.decode() for line in f if line.startswith(b'afk_1,Q13148_human_')),
                                  fieldnames=head))
    require(len(afk) == 36 and len({x['unp_residue_number'] for x in afk}) == 36, 'AFK rows')
    ikb = [json.loads(x['kinase_scores'])['O14920'] for x in afk]
    ref = hashlib.md5(seq.encode()).hexdigest()
    summary = {}
    for x in afk:
        j = int(x['unp_residue_number'])
        name = seq[j-1] + str(j)
        require(x['substrate_sequence_checksum'] == ref and x['substrate_accession'] == 'Q13148'
                and x['unp_residue_name'] == name[0] and x['substrate_taxid'] == '9606', name)
        if name not in SITES:
            continue
        ss = json.loads(x['kinase_scores'])
        require(len(ss) == 372, name)
        z = ss['O14920']
        summary[name] = (z, sum(y >= z for y in ss.values()), sum(y >= z for y in ikb),
                         sum(y >= ss['P48729'] for y in ss.values()), x['site_prediction_confidence'])
    with pymupdf.open(C / '42004_2025_1773_MOESM2_ESM.pdf') as pdf:
        tbl = ' '.join(' '.join(pdf[i].get_text().split()) for i in [6, 7])
    sites = re.findall(r'Q13148 (\d+) ([STY]) (func|non-func) ([0-9.]+)', tbl)
    require(len(sites) == len({x[0] for x in sites}) == 49 and
            all(seq[int(n)-1] == a for n, a, _, _ in sites), 'PhosLLPS table')
    phos = {a+n: (pred, val) for n, a, pred, val in sites}
    out = []
    for name in SITES:
        z, rank, within, ck, etd = summary.get(name, ('',)*5)
        out.append(dict(site=name, afk_score=z, afk_rank=rank, afk_n=372 if rank else '',
                        afk_within=within, afk_protein_n=len(afk), ck1a_rank=ck, etd10=etd,
                        phosllps_label=phos[name][0], phosllps_prob=phos[name][1]))
    return out


def citations():
    snap = load(B / 'A117cites.json')
    refs = snap['citationList']['citation']
    hits = {x['id']: x for x in load(C / 'citing.json')['resultList']['result']}
    codes = {x['id']: x for x in read(DATA / 'coding.csv')}
    require(len(refs) == snap['hitCount'] == len(hits) == len(codes) == 20, 'Citations')
    preprint = load(C / 'preprint_biorxiv.json')['collection'][0]
    require(hits['42178983']['doi'] == preprint['published'] and
            hits['PPR822925']['doi'] == preprint['doi'], 'Version link')
    out = []
    for ref in refs:
        uid = ref['id']
        a = hits[uid]
        doi = a['doi']
        code = codes[uid]
        full = a.get('pmcid', '')
        require(bool(full) == (code['judgement'] != 'abstract_only'), uid)
        ids, links = [], []
        if full:
            doc = ET.parse((B if full == 'PMC12063406' else C) / (full+'.xml'))
            ids = [r.get('id') for r in doc.findall('.//ref')
                   if re.search(r'202302048|38197897|kinase phosphorylates cytoplasmic',
                                ET.tostring(r, encoding='unicode'), re.I)]
            pp = doc.findall('.//body//p')
            links = [str(i) for i, p in enumerate(pp, 1)
                     if any(iid in x.get('rid', '').split() for x in p.iter('xref') for iid in ids)]
            require(len(ids) == 1 and links, uid)
        else:
            require(a['abstractText'], uid)
        out.append(dict(id=uid, date=a['firstPublicationDate'], doi=doi,
                        study=preprint['published'] if uid == 'PPR822925' else doi,
                        pmcid=full, scope='body' if full else 'abstract',
                        jats_ref='|'.join(ids), paragraph_1based='|'.join(links)))
    return out


def searches():
    out = []
    for file in [B/'ikk.json', C/'before.json', C/'preprint.json', C/'extra.json']:
        source = load(file)
        ids = [r['id'] for r in source['resultList']['result']]
        require(len(ids) == source['hitCount'], 'Truncated search')
        out.append(dict(snapshot=file.name, query=source['request']['queryString'],
                        hits=len(ids), records='|'.join(ids)))
    return out


def anchors():
    """Check anchors, leaving all image interpretation to the manual ledger."""
    with pymupdf.open(B/'JCB_202302048_review_history.pdf') as pdf:
        pages = [''] + [' '.join(p.get_text().split()) for p in pdf]
        require(len(pdf) == 24 and len(pdf[15].get_images()) == 6, 'Review file')
    for page, term in [(1, '2023-04-05'), (1, '2023-10-16'), (2, 'S92 and S180/183'),
                       (3, 'in vitro kinase assay'), (4, 'T8 and S92'), (7, 'Figure 7F-L'),
                       (10, 'at Ser92 (Figure 7L)'), (12, 'overstatement'),
                       (13, 'below the detection sensitivity'), (15, 'pSer180 antibody'),
                       (15, 'similar for the pT8 antibody'), (15, 'previous version were excluded'),
                       (23, 'in vitro phosphorylation assay'), (24, 'very small')]:
        require(term in pages[page], f'Review {page}, {term}')
    doc = ET.parse(A/'PMC10783433.xml')
    fig4 = ''.join(doc.find(".//fig[@id='fig4']").itertext())
    methods = ''.join(doc.find(".//sec[@id='s24']").itertext())
    require('phosphorylated in Neuro2a cells' in fig4 and 'Mass spectrometry' in methods
            and 'HEK293T cells' in methods and 'UniProt human protein database' in methods,
            'Fig. 4D vs methods')
    for cell, taxon in [('0470', '10090'), ('0063', '9606')]:
        require('NCBI_TaxID='+taxon+';' in (C/('cvcl_'+cell+'.txt')).read_text(encoding='utf8'),
                'Cellosaurus')
    body = ' '.join(''.join(p.itertext()) for p in doc.findall('.//body//p'))
    for term in ['three candidate IKKβ-dependent', '146 spinal motor neurons and 55 oligodendrocytes',
                 'five patients', 'directly phosphorylated TDP-43 at Ser92',
                 'LC-MS/MS revealed that IKKβ phosphorylates TDP-43 at Thr8, Ser92, and Ser180']:
        require(term in body, term)
    with pymupdf.open(C/'jsn63.pdf') as pdf:
        abstract = pdf[116].get_text().split('【Curriculum Vitae】')[0]
        require('kinase B' in abstract and 'S-22-4' in abstract, 'Conference')
    require(load(C/'crossref.json')['message']['published-online']['date-parts'] == [[2024, 1, 10]],
            'Publication date')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    verify()
    anchors()
    seq = load(B/'Q13148.json')['sequence']['value']
    detail, summary = scores(seq)
    for name, rows in [('detail', detail), ('workbook', summary), ('signor', signor(seq)),
                       ('archives', history()), ('models', models(seq)), ('citations', citations()),
                       ('searches', searches())]:
        save(DATA/(name+'.csv'), rows, args.check)

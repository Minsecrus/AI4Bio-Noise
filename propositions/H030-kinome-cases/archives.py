"""Inspect the archive rows, SIGNOR references, GPS species labels and Data S1."""
import csv
import gzip
import io
import json
import lzma
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from common import HERE, cases, check

ROOT = HERE.parents[1] / 'data/raw/tier1_fulltext'
OLD, NEW = ROOT/'H029', ROOT/'H030'
VERSIONS = [
    ('2020-02-17', NEW/'20200217.xz'),
    ('2020-08-03', NEW/'20200803.xz'),
    ('2021-01-21', NEW/'20210121.xz'),
    ('2021-11-13', NEW/'20211113.xz'),
    ('2022-01-14', OLD/'omni2022.xz'),
    ('2023-04-05', OLD/'omni2023.xz'),
    ('2025-08-13', OLD/'omni_latest.tsv.gz'),
]


def archives():
    selected = {(x['substrate'], x['position']): x for x in cases()}
    out = []
    for dt, path in VERSIONS:
        hits = {}
        reader = gzip.open if path.suffix == '.gz' else lzma.open
        with reader(path, 'rt', encoding='utf8') as f:
            for q in csv.DictReader(f, delimiter='\t'):
                key = q['substrate'], q['residue_offset']
                if (key in selected and q['residue_type'] == 'S' and q['isoforms'] == '1'
                        and q['modification'] == 'phosphorylation' and q['ncbi_tax_id'] == '9606'):
                    x = selected[key]
                    check((x['id'], q['enzyme']) not in hits, 'Archive duplicates')
                    hits[x['id'], q['enzyme']] = q
        for x in cases():
            for k in [x['kinase'], *x['old'].split('|')]:
                q = hits.pop((x['id'], k), {})
                out.append(dict(version=dt, id=x['id'], site=x['site'], kinase=k,
                                role='added' if k == x['kinase'] else 'old',
                                present=int(bool(q)), name=q.get('enzyme_genesymbol', ''),
                                pmids='|'.join(sorted(set(re.findall(r':(\d+)', q.get('references', ''))))),
                                references=q.get('references', '').replace(';', '|'),
                                sources=q.get('sources', '').replace(';', '|')))
        check(not hits, 'Unlisted case-site kinase')
    return out


def signor():
    out = []
    for x in cases():
        page = (NEW/('sig'+x['id']+'.html')).read_text(encoding='utf8')
        # Parent row has the enzyme, child has the residue, context and publication.
        for match in re.finditer(r"<tr class='tablesorter-childRow' id='(SIGNOR-\d+)'", page):
            body = page[match.start():].split('</table>', 1)[0]
            if f"<td>Ser{x['position']}</td>" not in body:
                continue
            if match.group(1) not in {'SIGNOR-279552', 'SIGNOR-277860', 'SIGNOR-278951'}:
                continue
            parent = page[:match.start()].rsplit("<td class='help_link regulator_row'>", 1)[-1]
            check('id='+x['kinase']+'&' in parent and 'id='+x['substrate']+'&' in parent
                  and 'phosphorylation' in parent, 'SIGNOR parent')
            pmids = sorted(set(re.findall(r'/pubmed/(\d+)', body)))
            check(pmids == [x['pmids']], 'SIGNOR references')
            fields = re.findall(r'<td[^>]*>([^<>]*)</td>', body)
            j = fields.index(match.group(1))
            sequence = json.loads((NEW/(x['substrate']+'.json')).read_bytes())['sequence']['value']
            pos = int(x['position'])
            check(fields[j+2].upper() == sequence[pos-8:pos+7], 'SIGNOR vs UniProt')
            out.append(dict(id=x['id'], signor=match.group(1), kinase=x['kinase'],
                            site=x['site'], pmid=pmids[0], human_window_matches=1,
                            organism=fields[j+3], cell_line=fields[j+4]))
    check(len(out) == 3, 'SIGNOR records')
    return out


def sheet(stream):
    with ZipFile(stream) as z:
        strings = [''.join(t.text or '' for t in e.findall('.//{*}t'))
                   for e in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        with z.open('xl/worksheets/sheet1.xml') as f:
            for _, row in ET.iterparse(f):
                if not row.tag.endswith('}row'):
                    continue
                item = {}
                for c in row.findall('{*}c'):
                    raw = c.findtext('{*}v')
                    if raw is not None:
                        item[c.get('r').rstrip('0123456789')] = strings[int(raw)] if c.get('t') == 's' else raw
                yield int(row.get('r')), row.get('hidden', '0'), item
                row.clear()


def gps():
    targets = {(x['substrate'], x['position'], x['residue']): x for x in cases()}
    out = []
    with ZipFile(OLD/'gps6.zip') as z:
        for n, _, q in sheet(io.BytesIO(z.read('Table S5.xlsx'))):
            key = tuple(q.get(k, '') for k in 'ABC')
            if key in targets:
                x = targets[key]
                out.append(dict(id=x['id'], site=x['site'], row=n, label=q['D'],
                                species_field=q['E'], source=q['F']))
    return out


def proteomics():
    seq = json.loads((NEW/'Q13148.json').read_bytes())['sequence']['value']
    out = []
    for n, hidden, q in sheet(NEW/'JCB_202302048_DataS1.xlsx'):
        if n == 2:
            check('IKKB WT' in q['D'] and 'IKKB SA' in q['E'], 'Groups')
        if n == 4:
            check(q['D'] == 'IonScore A2' and q['E'] == 'IonScore B2'
                  and 'phosphoRS' in q['G'], 'Columns')
        if q.get('C') != 'Q13148':
            continue
        a = seq.find(q['B'])+1
        b = a+len(q['B'])-1
        if not a or not (a <= 92 <= b):
            continue
        check(seq.count(q['B']) == 1, 'Non-unique peptide')
        assigned = [a-1+int(i) for i in re.findall(r'S(\d+)\(Phospho\)', q.get('F', ''))]
        probs = {a-1+int(i): p for i, p in re.findall(r'[ST]\((\d+)\): ([\d.]+)', q.get('G', ''))}
        out.append(dict(sheet=1, row=n, hidden=hidden, peptide_first=a, peptide_last=b,
                        WT_IonScore=q.get('D', ''), SA_IonScore=q.get('E', ''),
                        assigned_serine='|'.join(map(str, assigned)),
                        T88_pct=probs.get(88, ''), S91_pct=probs.get(91, ''), S92_pct=probs.get(92, '')))
    check([q['row'] for q in out if q['assigned_serine'] == '92'] == [87], 'Data S1 mapping')
    return out


def searches():
    out = []
    for x, name in zip(cases(), ['plk', 'ikk', 'lim'], strict=True):
        query = json.loads((NEW/(name+'.json')).read_bytes())
        cites = json.loads((NEW/(x['id']+'cites.json')).read_bytes())
        matches = query['resultList']['result']
        seen = cites['citationList']['citation']
        check(len(matches) == query['hitCount'] and len(seen) == cites['hitCount'], 'Truncated')
        out.append(dict(id=x['id'], query=query['request']['queryString'],
                        hits=len(matches), match_ids='|'.join(q['id'] for q in matches),
                        cited_by_returns=len(seen), cited_by_ids='|'.join(q['id'] for q in seen)))
    return out


def position_checks():
    """Two additional checks on written descriptions, without inferring construct identity."""
    out = []
    for file, acc, position, label in [
            ('PMC8151535.xml', 'Q99801', 186, 'which are followed by alanine or glycine'),
            ('PMC8261504.xml', 'Q9Y6K1', 914, '745–914')]:
        doc = ET.parse(OLD/file)
        check(any(label in ''.join(x.itertext()) for x in doc.findall('.//body//p')), file)
        seq = json.loads((NEW/(acc+'.json')).read_bytes())['sequence']['value']
        out.append(dict(source=file, accession=acc, coordinate=position, length=len(seq),
                        observation=seq[position-1] if len(seq) >= position else 'past_reference_end'))
    return out


def evidence():
    return dict(archives=archives(), signor=signor(), gps=gps(), proteomics=proteomics(),
                positions=position_checks(), searches=searches())

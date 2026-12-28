"""Audit the species labels in figure 4D versus Methods using background matches.
Export row references and counts only. No spectra, sequences or cell-line assignments.
"""
import argparse
import gzip
import re
from collections import defaultdict
from itertools import groupby

from extract import C, WB, sheet
from records import DATA, require, save


def proteome(name, taxon):
    """Yield canonical entries and supplied isoforms. Merge isobaric I/L."""
    with gzip.open(C/(name+'.fa.gz'), 'rb') as fa:
        for header, lines in groupby(fa, key=lambda s: s.startswith(b'>')):
            if header:
                h, = lines
                require(re.search(rb'\bOX=(\d+)', h)[1] == str(taxon).encode(), name)
                uid = h.split(b'|', 2)[1].decode()
            else:
                yield uid, b''.join(s.strip() for s in lines).replace(b'I', b'L')


def candidates():
    entries = defaultdict(list)
    counts = defaultdict(int)
    for n, hidden, q in sheet(WB):
        if n <= 2 or q.get('B') == 'Sequence':
            continue
        if q.get('A'):
            protein = q['A']
            desc = q['B']
            continue
        counts['detail'] += 1
        acc = q['C']
        if ';' in acc:
            counts['multi'] += 1
            continue
        require(acc == protein, f'Parent group: {n}')
        if acc.split('-')[0] in ('O14920', 'Q13148') or re.search(r'GN=(?:TARDBP|IKBKB)\b', desc):
            counts['target'] += 1
            continue
        if re.search(r'keratin|GN=KRT', desc, re.I):
            counts['keratin'] += 1
            continue
        pep = q['B'].encode().replace(b'I', b'L')
        if len(pep) < 9:
            counts['short'] += 1
            continue
        wt, sa = (float(q.get(j, '0')) for j in 'DE')
        entries[pep].append((acc, n, wt, sa))
    out = {}
    for pep, obs in entries.items():
        if len({t[0] for t in obs}) > 1:
            counts['ambiguous_peptides'] += 1
            continue
        wt = max(t[2] for t in obs)
        sa = max(t[3] for t in obs)
        paired = max(min(t[2], t[3]) for t in obs)
        if max(wt, sa) >= 30:
            out[pep] = dict(accession=obs[0][0], rows='|'.join(str(t[1]) for t in obs),
                            length=len(pep), wt=wt or '', sa=sa or '', paired=paired or '')
    counts['normalized_peptides'] = len(entries)
    counts['at_least_30_either'] = len(out)
    return out, counts


def near_matches(peptides):
    """At most one mismatch must leave at least one of two disjoint blocks intact."""
    blocks = defaultdict(list)
    for p in peptides:
        require(len(p) >= 14, 'Length restriction')
        for j in (0, 7):
            blocks[p[j:j+7]].append((p, j))
    lookup = blocks.get
    near = set()
    for _, seq in proteome('mouse', 10090):
        for i in range(len(seq)-6):
            hits = lookup(seq[i:i+7])
            if not hits:
                continue
            for p, shift in hits:
                start = i-shift
                if start < 0 or start+len(p) > len(seq) or p in near:
                    continue
                segment = seq[start:start+len(p)]
                if sum(a != b for a, b in zip(segment, p)) <= 1:
                    near.add(p)
    return near


def species():
    items, summary = candidates()
    required = defaultdict(list)
    for peptide, record in items.items():
        required[record['accession']].append(peptide)
    confirmed = set()
    for n, (uid, seq) in enumerate(proteome('human', 9606), 1):
        for pep in required.get(uid, ()):
            if pep in seq:
                confirmed.add(pep)
    summary['human_records'] = n
    summary['human_accession_matches'] = len(confirmed)
    by_start = defaultdict(list)
    for pep in confirmed:
        by_start[pep[:9]].append(pep)
    both = set()
    lookup = by_start.get
    for n, (_, seq) in enumerate(proteome('mouse', 10090), 1):
        for i in range(len(seq)-8):
            candidates_here = lookup(seq[i:i+9])
            if candidates_here:
                for pep in candidates_here:
                    if seq.startswith(pep, i):
                        both.add(pep)
    summary['mouse_records'] = n
    subset = {p for p in confirmed if len(p) >= 14 and (items[p]['paired'] or 0) >= 50}
    near = near_matches(subset-both)
    out = [dict(v, also_mouse=int(pep in both),
                mouse_within_one=int(pep in both or pep in near) if pep in subset else '')
           for pep, v in items.items() if pep in confirmed]
    return out, [dict(summary)]


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--check', action='store_true')
    args = cli.parse_args()
    rows, counts = species()
    save(DATA/'background.csv', rows, args.check)
    save(DATA/'background_flow.csv', counts, args.check)

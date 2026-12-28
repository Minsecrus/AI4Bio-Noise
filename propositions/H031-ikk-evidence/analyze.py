"""Reproduce the descriptive comparisons from the small CSVs, without network or PDFs."""
import argparse
import itertools
from collections import Counter

from records import DATA, RESULTS, SITES, read, require, save


def summarize(raw):
    """Keep each XLSX row once, retaining multiple sites and non-numeric outputs."""
    out = []
    for q in raw:
        if not q['assigned']:
            continue
        assigned = q['assigned'].split('|')
        n = len(assigned)
        values = {s: float(p) for s, p in (z.split('=') for z in q['localization'].split('|') if z)}
        require(bool(values) != bool(q['note']), 'Missing localization status')
        require(q['wt'] or q['sa'], 'Both scores missing')
        a = b = ''
        status = 'no_numeric'
        best = ''
        if values:
            a = min(values[s] for s in assigned)
            b = sorted(values.values(), reverse=True)[n-1]
            best = '|'.join(s for s, p in values.items() if p >= b)
            if a < b:
                status = 'other_higher'
            elif len(best.split('|')) > n:
                status = 'tie'
            else:
                status = 'aligned'
        out.append(dict(row=q['row'], assigned=q['assigned'], k=n, wt=q['wt'], sa=q['sa'],
                        observed='both' if q['wt'] and q['sa'] else 'wt' if q['wt'] else 'sa',
                        assigned_min=a, kth_highest=b, at_or_above_kth=best, agreement=status))
    return out


def passes(row, field, level):
    return level is None or (row[field] != '' and row[field] >= level)


def rank_grid(rows, focus):
    out = []
    for field, channel, size, cut in itertools.product(
            ['assigned_min', 'kth_highest'], ['any_wt', 'both', 'wt'],
            ['all', 'single'], [None, 75, 90, 95]):
        subset = [q for q in rows if q['wt'] and (channel == 'any_wt' or q['observed'] == channel)
                  and (size == 'all' or q['k'] == 1) and passes(q, field, cut)]
        ordered = sorted(subset, key=lambda r: -float(r['wt']))
        rank = sum(float(q['wt']) >= float(focus['wt']) for q in subset) if focus in subset else ''
        out.append(dict(localization=field, scores=channel, modifications=size,
                        floor=cut if cut is not None else 'none', n=len(subset),
                        s92_position=rank, rows_by_wt='|'.join(q['row'] for q in ordered)))
    return out


def check_figure(rows, figure, focus):
    """Check cells against the print and bound all rectangular filters giving that selection."""
    shown = {x['row']: x for x in figure}
    selected = [x for x in rows if x['row'] in shown]
    require(len(selected) == len(figure) == 4, 'Fig. 4D')
    printed = []
    for q in selected:
        f = shown[q['row']]
        require(q['assigned'] == f['assigned'] and q['assigned_min'] == float(f['printed_pct']), 'Sites')
        require(round(float(q['wt'])) == int(f['printed_wt']), 'WT score')
        if q['sa']:
            require(round(float(q['sa'])) == int(f['printed_sa']), 'SA score')
        else:
            require(f['printed_sa'] == '0', 'SA empty vs print')
        printed.append(dict(**f, wt=q['wt'], sa=q['sa'], sa_blank=int(not q['sa'])))
    windows = []
    for field in ['assigned_min', 'kth_highest']:
        val = [q for q in rows if q['wt'] and q[field] != '']
        xhi, yhi = min(float(q['wt']) for q in selected), min(q[field] for q in selected)
        # Upper-right quadrant of S92 is unavoidable for any monotone acceptance rule.
        require(xhi == float(focus['wt']) and yhi == focus[field], 'Reference point')
        dom = [q['row'] for q in val if float(q['wt']) >= xhi and q[field] >= yhi]
        require(set(dom) == set(shown), 'Dominating rows')
        other = [q for q in val if q['row'] not in shown]
        xlo = max(float(q['wt']) for q in other if q[field] >= yhi)
        ylo = max(q[field] for q in other if float(q['wt']) >= xhi)
        require(all(float(q['wt']) <= xlo or q[field] <= ylo for q in other), 'Extra corner')
        example = [q['row'] for q in val if float(q['wt']) >= 50 and q[field] >= 75]
        windows.append(dict(localization=field, wt_exclusive=xlo, wt_inclusive=xhi,
                            pct_exclusive=ylo, pct_inclusive=yhi,
                            upper_quadrant='|'.join(dom), example_50_75='|'.join(example)))
    return printed, windows


def paired_screen(rows, focus):
    """Added illustration. Pass the same identification cut in WT only, never impute an intensity."""
    out = []
    for cut, missing in itertools.product([15, 20, 40, 50, 52, 60], ['exclude', 'treat_as_below']):
        passed = [r for r in rows if r['wt'] and float(r['wt']) >= cut and
                  passes(r, 'assigned_min', 75) and
                  (float(r['sa']) < cut if r['sa'] else missing == 'treat_as_below')]
        out.append(dict(cut=cut, missing_sa=missing, n=len(passed), s92=int(focus in passed),
                        rows='|'.join(r['row'] for r in passed)))
    return out


def evidence(rows):
    interpretations = read(DATA/'interpretations.csv')
    require(tuple(r['site'] for r in interpretations) == SITES, 'Site list')
    models = {x['site']: x for x in read(DATA/'models.csv')}
    sig = {x['site']: x for x in read(DATA/'signor.csv')}
    archive = {(x['site'], x['version']): x for x in read(DATA/'archives.csv')}
    by_row = {r['row']: r for r in rows}
    out = []
    for x in interpretations:
        s = x['site']
        h = sig.get(s, {})
        older = archive[s, '2023-04-05']
        later = archive[s, '2025-08-13']
        m, row = models[s], by_row[x['row']]
        require(s in row['assigned'].split('|'), s)
        require(bool(h) == (later['ikbkb'] == '1') and older['ikbkb'] == '0', s)
        if h:
            require('SIGNOR:'+h['pmid'] == later['references'], 'Source propagation')
        out.append(dict(site=s, row=x['row'], modification=row['assigned'], wt=row['wt'], sa=row['sa'],
                        pct=row['assigned_min'], candidate=x['in_results_candidates'],
                        review_assay=x['review_assay'], final_7L=x['final_7L'],
                        signor=h.get('signor', ''), direct=h.get('direct', ''),
                        old_site=int(bool(older['any_enzymes'])), later_ikbkb=later['ikbkb'],
                        afk_rank=m['afk_rank'], phosllps_prob=m['phosllps_prob']))
    return out


def tissue():
    fig = read(DATA/'figure8.csv')
    for r in fig:
        require(round(100*int(r['positive'])/int(r['n'])) == int(r['printed_pct']), r['panel'])
    groups = {r['object']: (int(r['positive']), int(r['n'])) for r in fig if r['group'] == 'ALS_motor'}
    require(set(groups) == {'skein', 'dot', 'round', 'granular'}, 'Panel scope')
    a, b = map(sum, zip(*groups.values()))
    gap = 146 - b
    require(gap >= 0, 'Conditional completion requires a nonnegative gap')
    bounds = [dict(panel='C-F', caption_motor=146, label_total=b, label_positive=a,
                   difference=gap, label_rate_pct=f'{100*a/b:.2f}',
                   conditional_low_pct=f'{100*a/146:.2f}', conditional_high_pct=f'{100*(a+gap)/146:.2f}')]
    # Integer witnesses only. No patient record was available or inferred.
    cases = {
        'all_higher': [(6, 7, 6, 14)]*3 + [(6, 7, 5, 14), (5, 6, 5, 14)],
        'all_lower': [(9, 10, 9, 9), (10, 11, 9, 9), (10, 11, 8, 8)] + [(0, 1, 1, 22)]*2,
    }
    witnesses = []
    for name, items in cases.items():
        require(tuple(map(sum, zip(*items))) == groups['round']+groups['skein'], name)
        for i, (rp, rn, sp, sn) in enumerate(items, 1):
            require(0 <= rp <= rn and 0 <= sp <= sn and rn*sn > 0, name)
            sign = rp*sn - sp*rn
            require(sign > 0 if name == 'all_higher' else sign < 0, name)
            witnesses.append(dict(mathematical_example=name, hypothetical_group=i, round_pos=rp,
                                  round_n=rn, skein_pos=sp, skein_n=sn, round_minus_skein_pp=f'{100*(rp/rn-sp/sn):.3f}'))
    return bounds, witnesses


def background():
    rows = read(DATA/'background.csv')
    flow, = read(DATA/'background_flow.csv')
    require(len(rows) == int(flow['human_accession_matches']), 'Background matches')
    require(len({j for x in rows for j in x['rows'].split('|')}) ==
            sum(len(x['rows'].split('|')) for x in rows), 'Repeated row number')
    for q in rows:
        eligible = int(q['length']) >= 14 and float(q['paired'] or 0) >= 50
        near = q['mouse_within_one']
        require(q['also_mouse'] in {'0', '1'} and eligible == bool(near), 'Species check')
        require(not near or (near in {'0', '1'} and int(near) >= int(q['also_mouse'])), 'Mouse match')
        require(float(q['paired'] or 0) <= min(float(q['wt'] or 0), float(q['sa'] or 0)), 'Paired')
    out = []
    designs = [(9, cut, column, 0) for cut in (30, 50, 70) for column in ('wt', 'sa', 'paired')]
    designs += [(14, 50, 'paired', x) for x in (0, 1)]
    for length, cut, column, tolerance in designs:
        sample = [q for q in rows if int(q['length']) >= length and float(q[column] or 0) >= cut]
        field = 'mouse_within_one' if tolerance else 'also_mouse'
        unmatched = [q for q in sample if q[field] == '0']
        proteins = Counter(q['accession'] for q in unmatched)
        out.append(dict(min_length=length, cut=cut, column=column, mouse_tolerance=tolerance,
                        human_matches=len(sample), also_mouse=len(sample)-len(unmatched),
                        no_mouse=len(unmatched), no_mouse_pct=f'{100*len(unmatched)/len(sample):.2f}',
                        accessions=len({q['accession'] for q in sample}),
                        no_mouse_accessions=len(proteins), at_least_two=sum(n >= 2 for n in proteins.values())))
    return out


def run(check=False):
    detail = read(DATA/'detail.csv')
    require([int(x['row']) for x in detail] == list(range(5, 102)), 'Detail row coverage')
    covered = [x for x in detail if int(x['start']) <= 92 <= int(x['end'])]
    rows = summarize(detail)
    focus, = [x for x in rows if 'S92' in x['assigned'].split('|')]
    require(focus['row'] == '87' and len(covered) == 13, 'H030 cross-check')
    fig, windows = check_figure(rows, read(DATA/'figure4.csv'), focus)
    bounds, witnesses = tissue()
    cites = read(DATA/'citations.csv')
    codes = {c['id']: c for c in read(DATA/'coding.csv')}
    require(len(codes) == len(cites) and set(codes) == {x['id'] for x in cites}, 'Citations')
    joined = [dict(x, **codes[x['id']]) for x in cites]
    counts = Counter(x['observed'] for x in rows)
    loc = Counter(x['agreement'] for x in rows)
    summary = [dict(detail_rows=len(detail), phospho=len(rows), single=sum(x['k'] == 1 for x in rows),
                    distinct_assigned=len({s for x in rows for s in x['assigned'].split('|')}),
                    both=counts['both'], wt_only=counts['wt'], sa_only=counts['sa'],
                    aligned=loc['aligned'], other_higher=loc['other_higher'], tie=loc['tie'],
                    no_numeric=loc['no_numeric'], cover_92=len(covered),
                    cite_records=len(cites), linked_chains=len({x['study'] for x in cites}),
                    body=sum(q['scope'] == 'body' for q in cites),
                    abstract=sum(q['scope'] == 'abstract' for q in cites))]
    outputs = dict(summary=summary, phospho=rows, figure4=fig, cutoffs=windows,
                   rankings=rank_grid(rows, focus), paired=paired_screen(rows, focus),
                   sites=evidence(rows), tissue=bounds, constructions=witnesses, citing=joined,
                   background=background())
    for name, data in outputs.items():
        save(RESULTS/(name+'.csv'), data, check)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--check', action='store_true')
    run(cli.parse_args().check)

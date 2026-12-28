"""Offline tables for H029. Standard library only. No inference of AFK membership."""
import argparse
import csv
from collections import Counter
from itertools import combinations
from pathlib import Path
from statistics import mean, median

HERE = Path(__file__).resolve().parent
DATA = HERE / 'data'
OUT = HERE / 'results'
OLD = HERE.parent / 'H028-conditions'


def read(path):
    with path.open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def table(path, rows, check):
    rows = list(rows)
    if not rows:
        raise ValueError(f'No records in {path}')
    if check:
        got = [{k: str(v) for k, v in row.items()} for row in rows]
        if read(path) != got:
            raise ValueError(f'Stale or changed table: {path}')
    else:
        path.parent.mkdir(exist_ok=True, parents=True)
        with path.open('w', encoding='utf-8', newline='') as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
            wr.writeheader()
            wr.writerows(rows)


def check(condition, msg):
    if not condition:
        raise ValueError(msg)


def pct(x, den):
    return f'{100*x/den:.4f}' if den else ''


def aggregate():
    counts, = read(OLD / 'data/negative_counts.csv')
    total, removed, kept = map(int, (counts[k] for k in ('candidate_decoys', 'removed', 'retained')))
    check(removed + kept == total, 'Negative counts fail to balance')
    row, = [x for x in read(OLD / 'results/kinome_ablations.csv') if x['omitted'] == 'no_agentic_filter']
    return [dict(**counts, removed_pct=pct(removed, total), sites=row['sites'],
                 relative_change_pct=row['relative_change_pct'], possible_min=0, possible_max=removed)]


def dates(refs, info):
    pmids = refs.split('|') if refs else []
    if not pmids:
        return 'unreferenced'
    when = min(info[p] for p in pmids)
    return 'prior' if when < '2023-04-05' else 'later_only'


def temporal(rows, refs):
    info = {x['pmid']: x['date'] for x in refs}
    check(len(info) == len(refs), 'Duplicated citation')
    for x in rows:
        x['time'] = dates(x['pmids'], info)
    check(set(info) == {z for x in rows for z in x['pmids'].split('|') if z}, 'Citation inventory')
    return rows


def summarize(rows, pools):
    def stats(name, a, categories, signor='all', stable=False):
        selected = [q for q in a if q['category'] in categories
                    and (signor == 'all' or q['signor'] == signor)
                    and (not stable or q['retained_old'] == '1')]
        d = Counter(x['time'] for x in selected)
        denom = sum(int(q[k]) for q in pools if not stable or q['retained_old'] == '1' for k in categories)
        return dict(scope=name, sites_with_additions=len({q['site'] for q in selected}),
                    proteins=len({q['substrate'] for q in selected}), additions=len(selected),
                    possible_pairs=denom, additions_per_million=f'{1e6*len(selected)/denom:.3f}',
                    prior=d['prior'], later_only=d['later_only'], no_pmid=d['unreferenced'],
                    also_gps5_pair=sum(int(q['gps5_pair']) for q in selected),
                    gps6_position=sum(bool(q['gps6_names']) for q in selected))
    cross = ('within_group', 'between_groups')
    for c in ('same_family', *cross):
        yield stats(c, rows, [c])
    yield stats('cross', rows, cross)
    yield stats('cross_signor', rows, cross, '1')
    yield stats('cross_other_sources', rows, cross, '0')
    yield stats('cross_all_old_retained', rows, cross, stable=True)


def alias_audit(rows):
    valid = [x for x in rows if x['species'] == 'Homo sapiens']
    for cat, a in [('all', rows), ('human_label', valid),
                   ('human_single', [x for x in valid if x['alias'] != 'CDK-family']),
                   *[(s, [x for x in valid if x['alias'] == s]) for s in sorted({x['alias'] for x in valid})]]:
        yield dict(scope=cat, rows=len(a), sites=len({q['site'] for q in a}),
                   position_in_prefix=sum(int(x['site_match']) for x in a),
                   literal_match=sum(int(x['literal']) for x in a),
                   normalized_string_match=sum(bool(x['matched_sheet_rows']) for x in a),
                   matching_source_string=sum(int(x['same_source']) for x in a))


def family_contrast(rows, pools):
    for keep in (False, True):
        base = [p for p in pools if not keep or p['retained_old'] == '1']
        n = sum(int(p['same_family']) for p in base)
        m = sum(int(p['within_group']) + int(p['between_groups']) for p in base)
        for source in ('all', '1', '0'):
            selected = [x for x in rows if (source == 'all' or x['signor'] == source)
                        and (not keep or x['retained_old'] == '1')]
            a = sum(x['category'] == 'same_family' for x in selected)
            b = len(selected)-a
            yield dict(old_must_persist=int(keep), signor=source, same_family_pool=n,
                       cross_family_pool=m, pct_same_pool=pct(n, n+m), same_added=a, cross_added=b,
                       pct_same_added=pct(a, a+b), rate_ratio=f'{(a/n)/(b/m):.4f}' if b else '')


def rank(scores, k):
    """Conservative rank, optimistic rank and fraction of other items beaten (half ties)."""
    v = scores[k]
    low = 1 + sum(x > v for x in scores.values())
    high = sum(x >= v for x in scores.values())
    n = len(scores)
    frac = (n - (low + high) / 2) / (n - 1) if n > 1 else None
    return high, low, frac


def compatible(a, b):
    # A position points to the ID of the other record, even if a kinase occurs many times.
    if a['substrate'] == b['substrate'] or a['kinase'] == b['kinase']:
        return False
    return b['id'] in a['comparisons'] and a['id'] in b['comparisons']


def swaps(rows):
    counts = Counter()
    by_record = {}
    for a, b in combinations(rows, 2):
        if compatible(a, b):
            counts['swaps'] += 1
            for x, y in ((a, b), (b, a)):
                result = x['comparisons'][y['id']]
                counts[result] += 1
                by_record.setdefault(x['id'], []).append({'W': 1, 'T': .5, 'L': 0}[result])
    check(counts['W'] + counts['L'] + counts['T'] == 2*counts['swaps'], 'Swap counts')
    return dict(swaps=counts['swaps'], wins=counts['W'], ties=counts['T'], losses=counts['L'],
                swap_pct=pct(counts['W'] + counts['T']/2, 2*counts['swaps']),
                usable=len(by_record), record_pct=pct(sum(mean(v) for v in by_record.values()), len(by_record)))


def panels(changes, ranks):
    xmap = {q['id']: q for q in changes if q['category'] != 'same_family'}
    check(len(xmap) == len(ranks) == len({q['id'] for q in ranks}), 'Coverage of archived additions')
    full = []
    for rr in ranks:
        a = dict(xmap[rr['id']], **rr)
        a['comparisons'] = {z[:-1]: z[-1] for z in rr['alternatives'].split('|') if z}
        check(set(a['comparisons']) <= set(xmap), 'Unknown partner')
        full.append(a)
    return full


def splits(rows):
    yield 'all', rows
    for col, val in [('signor', '1'), ('signor', '0'), ('category', 'within_group'),
                     ('category', 'between_groups'), ('time', 'prior'), ('time', 'later_only'),
                     ('retained_old', '1')]:
        yield col+'_'+val, [x for x in rows if x[col] == val]


def rank_summary(rows):
    for name, group in splits(rows):
        a = [x for x in group if x['rank']]
        n = len(a)
        wins = sum(int(x['rank']) <= 10 for x in a)
        ahead = sum(int(x['rank']) < min(map(int, x['old_ranks'].split('|'))) for x in a)
        yield dict(scope=name, total=len(group), scored=n, proteins=len({x['substrate'] for x in a}),
                   sites=len({x['site'] for x in a}), top10=wins, top10_pct=pct(wins, n),
                   optimistic_top10=sum(int(x['best_rank']) <= 10 for x in a),
                   median_rank=median(int(x['rank']) for x in a) if a else '', ahead_of_best_old=ahead,
                   category_pct=pct(sum(float(x['category_fraction']) for x in a), n),
                   **swaps(a))


def worst_case(rows):
    for tag, group in splits(rows):
        if tag not in ('all', 'signor_1', 'signor_0'):
            continue
        a = [x for x in group if x['rank']]
        n = len(group)
        hit = sum(int(x['rank']) <= 10 for x in a)
        best = sum(int(x['best_rank']) <= 10 for x in a)
        for key in ('kinase', 'substrate'):
            scores = [float(swaps([x for x in a if x[key] != v])['record_pct'])
                      for v in sorted({x[key] for x in a})]
            yield dict(scope=tag, drop_one=key, distinct=len(scores), min_record_pct=min(scores),
                       max_record_pct=max(scores), all_missing_fail_pct=pct(hit, n),
                       all_missing_hit_pct=pct(best+n-len(a), n))


def reviewed(rows, audit):
    by_id = {x['id']: x for x in rows}
    check(len({q['id'] for q in audit}) == len(audit), 'Repeated audit')
    check({q['id'] for q in audit if q['scope'] == 'signor'} ==
          {x['id'] for x in rows if x['signor'] == '1'}, 'Incomplete SIGNOR review')
    for item in audit:
        x = by_id[item['id']]
        check(x['pmids'] == item['pmid'], 'Wrong evidence link')
        check(item['read'] == 'full' or item['evidence'] == 'unresolved', 'Abstract-only adjudication')
        yield dict(id=x['id'], site=x['site'], name=x['name'], scope=item['scope'],
                   pmid=item['pmid'], read=item['read'], evidence=item['evidence'], time=x['time'],
                   rank=x['rank'], old_ranks=x['old_ranks'], anchor=item['anchor'])


def analyze():
    ch = temporal(read(DATA/'changes.csv'), read(DATA/'citations.csv'))
    pools = read(DATA/'pools.csv')
    check(len(ch) == len({(q['site'], q['kinase']) for q in ch}), 'Nonunique additions')
    check(len({q['id'] for q in ch}) == len(ch), 'Duplicate change index')
    rankrows = panels(ch, read(DATA/'rank_inputs.csv'))
    check(sum(int(p['sites']) * 372 for p in pools) ==
          sum(int(p[k]) for p in pools for k in ('known', 'same_family', 'within_group', 'between_groups')),
          'Old panels do not partition')
    return {'bounds': aggregate(), 'gps': list(alias_audit(read(DATA/'gps_audit.csv'))),
            'reviewed': list(reviewed(rankrows, read(DATA/'review.csv'))),
            'families': list(family_contrast(ch, pools)),
            'additions': list(summarize(ch, pools)), 'ranks': list(rank_summary(rankrows)),
            'sensitivity': list(worst_case(rankrows)),
            'later': [{k: x[k] for k in ('id', 'site', 'kinase', 'name', 'old', 'gps5_names',
                                          'gps6_names', 'pmids', 'rank', 'best_rank', 'old_ranks',
                                          'category_rank', 'category_size', 'api_rank_low', 'api_rank_high')}
                      for x in rankrows if x['time'] == 'later_only']}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    result = analyze()
    for name, rows in result.items():
        table(OUT / (name+'.csv'), rows, args.check)
    print(f'H029: {len(result)} tables {"verified" if args.check else "generated"}')

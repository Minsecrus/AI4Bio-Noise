"""H030 offline calculations. Only uses the small H029/H030 tables."""
import argparse
from collections import defaultdict
from decimal import Decimal
from statistics import median

from common import CASES, DATA, GROUPS, HERE, K, N, PREV, cases, check, read, save


def rank(values, item):
    return 1 + sum(v > item for v in values), sum(v >= item for v in values)


def background(rows, g):
    # Two times the empirical mid-CDF numerator. There is a common denominator.
    bins = {}
    for k, q in rows.items():
        lo, eq, hi, ten = [int(q[g+'_'+f]) for f in ('lower', 'equal', 'higher', 'top10')]
        n = lo + eq + hi
        check(min(lo, hi, ten) >= 0 and eq >= 1 and ten <= n and n <= N, (k, g))
        bins[k] = dict(n=n, first=hi+1, last=hi+eq, num=2*lo+eq, top10=ten)
    sizes = {x['n'] for x in bins.values()}
    check(len(sizes) == 1 and (g != 'all' or sizes == {N}), g)
    check(sum(x['top10'] for x in bins.values()) <= 10*next(iter(sizes)), g)
    return bins


def compare():
    data = read(DATA/'counts.csv')
    sites = {x['id']: x for x in read(DATA/'sites.csv')}
    refs = {x['accession']: x for x in read(DATA/'reference.csv')}
    prior = {x['id']: x for x in read(PREV/'rank_inputs.csv')}
    check(len(data) == K*len(CASES) and len(refs) == 11, 'Coverage')
    diagnostics, pairs, detail = [], [], []
    for x in cases():
        i = x['id']
        site, ref = sites[i], refs[x['substrate']]
        check(site['substrate'] == x['substrate'] and site['position'] == x['position'] == ref['position']
              and site['residue'] == ref['residue'] == 'S'
              and site['md5'] == ref['md5'] == prior[i]['checksum'], 'Reference '+i)
        rows = {q['kinase']: q for q in data if q['id'] == i}
        check(len(rows) == K, 'Panel '+i)
        scores = {k: Decimal(q['score']) for k, q in rows.items()}
        order = sorted(rows, key=scores.get, reverse=True)
        ten = order[:10]
        check(all(0 <= v <= 1 for v in scores.values()), 'Probability')
        check(abs(sum(scores[k] for k in ten)-Decimal(site['etd'])) <= Decimal('0.0000055'), 'ETD '+i)
        band = ['very low', 'low', 'medium', 'high', 'very high'][
            sum(float(site['etd']) >= z for z in [1.25, 1.75, 2.25, 2.75])]
        check(site['band'] == band, 'Trust '+i)
        old = x['old'].split('|')
        family = {rows[k]['family'] for k in old}
        diagnostics.append(dict(id=i, site=x['site'], band=band, etd=site['etd'],
                                leader=rows[order[0]]['name'], first_score=scores[order[0]],
                                tenth_score=scores[order[9]], top10='|'.join(rows[k]['name'] for k in ten),
                                old_family_in_10=sum(rows[k]['family'] in family for k in ten),
                                api_first=prior[i]['api_rank_low'], api_last=prior[i]['api_rank_high']))
        bg = {g: background(rows, g) for g in GROUPS}
        for k, r in zip([x['kinase'], *old], [prior[i]['rank'], *prior[i]['old_ranks'].split('|')], strict=True):
            check(k in refs, 'Reference '+k)
            first, last = rank(scores.values(), scores[k])
            check(last == int(r), 'H029 rank '+k)
            line = dict(id=i, site=x['site'], role='added' if k == x['kinase'] else 'old',
                        kinase=k, name=rows[k]['name'], score=scores[k], first=first, last=last)
            for g in GROUPS:
                item = bg[g][k]
                a, b = rank([z['num'] for z in bg[g].values()], item['num'])
                pct = f"{50*item['num']/item['n']:.4f}"
                freq = f"{100*item['top10']/item['n']:.4f}"
                detail.append(dict(id=i, name=rows[k]['name'], reference=g, sites=item['n'],
                                   first_among_sites=item['first'], last_among_sites=item['last'],
                                   mid_pct=pct, top10=item['top10'], top10_pct=freq,
                                   first_rescaled=a, last_rescaled=b))
                if g == 'S':
                    line.update(S_mid_pct=pct, S_top10_pct=freq, rescaled_first=a, rescaled_last=b)
            pairs.append(line)
    return diagnostics, pairs, detail


def history(changes, ranks):
    """One row per site. Count repeated old annotations only once."""
    ref = {x['id']: x for x in changes if x['category'] != 'same_family'}
    check(len(ranks) == len(ref) == 86 and set(ref) == {q['id'] for q in ranks}, 'H029 coverage')
    groups = defaultdict(list)
    for row in ranks:
        x = ref[row['id']]
        groups[x['site']].append((x, row))
    out = []
    for key, records in sorted(groups.items()):
        old = {(x['old'], x['retained_old'], q['old_ranks'], q['checksum']) for x, q in records}
        check(len(old) == 1, 'Inconsistent same-site controls '+key)
        prev, kept, scores, _ = old.pop()
        if not scores:
            check(not any(q['rank'] for x, q in records), key)
            continue
        ids = [x['id'] for x, q in records]
        kinases = [x['kinase'] for x, q in records]
        check(len(set(kinases)) == len(records) and set(kinases).isdisjoint(prev.split('|')), key)
        old_ranks = list(map(int, scores.split('|')))
        new_ranks = [int(q['rank']) for x, q in records]
        check(len(old_ranks) == len(prev.split('|')) and
              all(1 <= v <= K for v in old_ranks+new_ranks), key)
        out.append(dict(site=key, retained=int(kept), case=int(bool(set(ids) & set(CASES))),
                        old=prev, additions='|'.join(ids), old_ranks=scores,
                        added_ranks='|'.join(map(str, new_ranks)),
                        n_old=len(old_ranks), n_added=len(new_ranks),
                        best_old=min(old_ranks), best_added=min(new_ranks),
                        best_either=min(old_ranks+new_ranks)))
    check(len(out) == 70 and sum(x['n_added'] for x in out) == 78 and len(groups) == 78, 'Scorable sites')
    return out


def summarize(rows, group, m):
    both = old_only = new_only = neither = 0
    for x in rows:
        old, new = x['best_old'] <= m, x['best_added'] <= m
        both += old and new
        old_only += old and not new
        new_only += new and not old
        neither += not old and not new
    line = dict(group=group, cutoff=m, sites=len(rows), both=both, only_old=old_only,
                only_added=new_only, neither=neither, hit_either=both+old_only+new_only,
                hit_old=both+old_only, hit_added=both+new_only)
    for role in ('old', 'added'):
        scores = [int(r) for x in rows for r in x[role+'_ranks'].split('|')]
        line[role+'_pairs'] = len(scores)
        line[role+'_pairs_hit'] = sum(r <= m for r in scores)
    for role in ('old', 'added', 'either'):
        line[role+'_median_best'] = median(x['best_'+role] for x in rows)
    return line


def coverage(rows):
    groups = {
        'cases': [x for x in rows if x['case']],
        'all': rows,
        'retained': [x for x in rows if x['retained']],
        'one_each': [x for x in rows if x['n_old'] == x['n_added'] == 1],
        'one_each_retained': [x for x in rows if x['retained'] and x['n_old'] == x['n_added'] == 1],
        'other_sites': [x for x in rows if not x['case']],
        'other_one_each_retained': [x for x in rows if not x['case'] and x['retained']
                                    and x['n_old'] == x['n_added'] == 1],
    }
    return [summarize(sub, name, m) for name, sub in groups.items() for m in (1, 10, 25)]


def omit(rows):
    """Stress-test the old vs added comparison with exactly one in each group."""
    changes = {x['id']: x for x in read(PREV/'changes.csv')}
    base = [x for x in rows if x['retained'] and x['n_old'] == x['n_added'] == 1]
    out = []
    for role in ('substrate', 'kinase'):
        groups = defaultdict(set)
        for x in base:
            a = changes[x['additions']]
            keys = [a['substrate']] if role == 'substrate' else [x['old'], a['kinase']]
            for key in keys:
                groups[key].add(x['site'])
        for key, sites in sorted(groups.items()):
            t = summarize([x for x in base if x['site'] not in sites], 'omit', 10)
            diff = t['hit_old'] - t['hit_added']
            out.append(dict(role=role, omitted=key, sites=t['sites'], old=t['hit_old'],
                            added=t['hit_added'], difference_pp=f"{100*diff/t['sites']:.4f}"))
    return out


def same_residue(history, pairs):
    changes = {x['id']: x for x in read(PREV/'changes.csv')}
    expected = {}
    for site in history:
        for role, col in [('old', 'old'), ('added', 'additions')]:
            for ident, r in zip(site[col].split('|'), site[role+'_ranks'].split('|'), strict=True):
                k = changes[ident]['kinase'] if role == 'added' else ident
                expected[site['site'], role, k] = r
    data = read(DATA/'scaled.csv')
    check(len(expected) == len(data), 'Pairs')
    rows = defaultdict(dict)
    sizes = {}
    for q in data:
        site, k = q['site'], q['kinase']
        check(expected.pop((site, q['role'], k)) == q['raw_rank'], site)
        aa = site.split('_')[-1][0]
        n, lo, eq = [int(q[f]) for f in ('sites', 'lower', 'equal')]
        check(aa in ('S', 'T') and sizes.setdefault(aa, n) == n and
              lo >= 0 and eq >= 1 and lo+eq <= n, site)
        check(1 <= int(q['scaled_first']) <= int(q['scaled_last']) <= K, k)
        rows[site][k] = q
    check(sum(sizes.values()) == N, 'S and T')
    for x in pairs:
        q = rows[x['site']][x['kinase']]
        check((int(q['scaled_first']), int(q['scaled_last'])) ==
              (x['rescaled_first'], x['rescaled_last']), x['name'])
    out = []
    for sub in ['all', 'one_each', 'other_one_each', 'one_each_S', 'one_each_T',
                'gps6_human_site', 'no_gps6_human_site']:
        for which in ['raw_rank', 'scaled_last']:
            sample = []
            for x in history:
                if sub != 'all' and not (x['retained'] and x['n_old'] == x['n_added'] == 1):
                    continue
                if sub == 'other_one_each' and x['case']:
                    continue
                if sub[-2:] in ('_S', '_T') and sub[-1] != x['site'].split('_')[-1][0]:
                    continue
                if sub.endswith('gps6_human_site'):
                    found = bool(changes[x['additions']]['gps6_names'])
                    if found != (sub == 'gps6_human_site'):
                        continue
                line = dict(x)
                for role in ('old', 'added'):
                    rr = [q[which] for q in rows[x['site']].values() if q['role'] == role]
                    line[role+'_ranks'] = '|'.join(rr)
                    line['best_'+role] = min(map(int, rr))
                line['best_either'] = min(line['best_old'], line['best_added'])
                sample.append(line)
            t = summarize(sample, sub, 10)
            t.update(ranking=which,
                     old_ahead=sum(q['best_old'] < q['best_added'] for q in sample),
                     tied=sum(q['best_old'] == q['best_added'] for q in sample),
                     added_ahead=sum(q['best_old'] > q['best_added'] for q in sample))
            out.append(t)
    return out


def contrasts():
    # Printed lane labels only. No image intensity measurements or reconstructed replicates.
    rows = read(DATA/'fig6e.csv')
    values = {(x['position390'], x['position393']): Decimal(x['printed_ratio']) for x in rows}
    check(len(rows) == len(values) == 4, 'Figure 6E')
    out = []
    for bg in ('S', 'A'):
        before, after = values[bg, 'S'], values[bg, 'A']
        out.append(dict(position390=bg, before=before, after=after, difference=after-before,
                        relative_change_pct=f'{100*(after-before)/before:.3f}'))
    return out


def analyze():
    diagnostics, pairs, detail = compare()
    rows = history(read(PREV/'changes.csv'), read(PREV/'rank_inputs.csv'))
    return dict(sites=diagnostics, pairs=pairs, backgrounds=detail, history=rows,
                coverage=coverage(rows), omission=omit(rows), rescaling=same_residue(rows, pairs),
                fig6e=contrasts())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    for name, rows in analyze().items():
        save(HERE/'results'/(name+'.csv'), rows, args.check)

"""H031 source boundaries, missing scores, monotone selection and aggregate counts."""
from collections import Counter
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parents[1] / 'propositions/H031-ikk-evidence'
with patch.dict(sys.modules), patch.object(sys, 'path', [str(HERE), *sys.path]):
    A = runpy.run_path(str(HERE/'analyze.py'))


def load(name, folder='data'):
    return A['read'](HERE/folder/(name+'.csv'))


class IkkEvidence(unittest.TestCase):
    def test_outputs(self):
        A['run'](check=True)

    def test_denominator_and_localization(self):
        raw = load('detail')
        self.assertEqual(len(raw), 97)
        self.assertEqual([r['row'] for r in raw if 'S92' in r['assigned']], ['87'])
        self.assertEqual(raw[82]['localization'], 'T88=0.0|S91=12.2|S92=87.8')
        data = A['summarize'](raw)
        self.assertEqual(Counter(r['observed'] for r in data), {'both': 5, 'wt': 15, 'sa': 5})
        self.assertEqual(Counter(r['agreement'] for r in data),
                         {'aligned': 13, 'no_numeric': 8, 'other_higher': 3, 'tie': 1})
        self.assertEqual([r['row'] for r in data if r['agreement'] == 'other_higher'], ['47', '60', '91'])
        empty = next(r for r in data if r['agreement'] == 'no_numeric')
        self.assertTrue(A['passes'](empty, 'assigned_min', None))
        self.assertFalse(A['passes'](empty, 'assigned_min', 0))

    def test_empty_is_not_zero(self):
        raw = next(x for x in load('detail') if x['row'] == '25')
        self.assertEqual(raw['sa'], '')
        self.assertEqual(A['summarize']([dict(raw, sa='0')])[0]['observed'], 'both')
        table = {(x['cut'], x['missing_sa']): x['rows'] for x in load('paired', 'results')}
        self.assertEqual(table['50', 'exclude'], '87')
        self.assertEqual(table['50', 'treat_as_below'], '25|84|87')
        self.assertEqual(table['52', 'exclude'], '')

    def test_frontier_and_rank(self):
        rows = A['summarize'](load('detail'))
        focus, = [q for q in rows if q['row'] == '87']
        _, windows = A['check_figure'](rows, load('figure4'), focus)
        self.assertEqual([w['example_50_75'] for w in windows], ['25|26|84|87', '25|26|47|84|87'])
        for w in windows:
            f = w['localization']
            def selected(x, y):
                return {r['row'] for r in rows if r['wt'] and float(r['wt']) >= x and A['passes'](r, f, y)}
            target = {'25', '26', '84', '87'}
            self.assertEqual(selected(w['wt_inclusive'], w['pct_inclusive']), target)
            self.assertGreater(selected(w['wt_exclusive'], w['pct_inclusive']), target)
            self.assertGreater(selected(w['wt_inclusive'], w['pct_exclusive']), target)
        grid = A['rank_grid'](rows, focus)
        self.assertEqual(len(grid), 48)
        self.assertEqual([(x['n'], x['s92_position']) for x in grid[:4]], [(20, 6), (10, 4), (9, ''), (9, '')])

    def test_records_and_roles(self):
        sig = load('signor')
        self.assertEqual({q['site'] for q in sig}, {'T8', 'S92'})
        for k in ['pmid', 'direct', 'effect', 'cell', 'score', 'sentence_sha256']:
            self.assertEqual(sig[0][k], sig[1][k])
        self.assertEqual(sig[0]['direct'], 't')
        sites = load('sites', 'results')
        self.assertEqual([x['afk_rank'] for x in sites], ['', '36', '39', '47'])
        self.assertEqual([x['site'] for x in sites if x['final_7L'] == '1'], ['S92'])
        self.assertEqual([(x['site'], x['version']) for x in load('archives') if x['ikbkb'] == '1'],
                         [('T8', '2025-08-13'), ('S92', '2025-08-13')])
        review = load('review')
        self.assertEqual(Counter(r['round'] for r in review), {'1': 30, '2': 5})
        self.assertTrue(all(bool(q['response_pdf']) == (q['round'] == '1') for q in review))

    def test_citation_chain(self):
        rows = load('citations')
        self.assertEqual(Counter(r['scope'] for r in rows), {'abstract': 6, 'body': 14})
        self.assertEqual(len({x['study'] for x in rows}), 19)
        self.assertEqual([x['id'] for x in rows if x['study'] != x['doi']], ['PPR822925'])
        self.assertEqual(len(load('sources')), 59)

    def test_background(self):
        data = A['background']()
        paired = [q for q in data if q['column'] == 'paired']
        self.assertEqual([(q['human_matches'], q['no_mouse']) for q in paired],
                         [(8152, 3373), (3984, 1608), (1338, 558), (2840, 1258), (2840, 842)])
        self.assertEqual([q['no_mouse_accessions'] for q in paired], [1090, 654, 312, 579, 424])
        for q in data:
            self.assertEqual(q['human_matches'], q['also_mouse'] + q['no_mouse'])
            self.assertLessEqual(q['at_least_two'], q['no_mouse_accessions'])

    def test_margins(self):
        totals, examples = A['tissue']()
        self.assertEqual([totals[0][key] for key in ('label_positive', 'label_total', 'difference')],
                         [63, 139, 7])
        for group in ('all_higher', 'all_lower'):
            a = [r for r in examples if r['mathematical_example'] == group]
            self.assertEqual([sum(r[k] for r in a) for k in ['round_pos', 'round_n', 'skein_pos', 'skein_n']],
                             [29, 34, 28, 70])
            self.assertEqual(sum(float(r['round_minus_skein_pp']) > 0 for r in a), 5 if group == 'all_higher' else 0)


if __name__ == '__main__':
    unittest.main()

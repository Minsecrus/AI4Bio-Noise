"""Archive denominators, evidence scope, tie handling and swap integrity for H029."""
from collections import Counter
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parents[1]/'propositions/H029-kinome-negatives'
A = runpy.run_path(str(HERE/'analyze.py'))
with patch.dict(sys.modules), patch.object(sys, 'path', [str(HERE), *sys.path]):
    E = runpy.run_path(str(HERE/'extract.py'))


def load(name):
    return A['read'](HERE/'data'/(name+'.csv'))


class KinomeNegatives(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.changes = A['temporal'](load('changes'), load('citations'))
        cls.panels = A['panels'](cls.changes, load('rank_inputs'))
        cls.tables = A['analyze']()

    def test_offline_tables(self):
        for name, values in self.tables.items():
            with self.subTest(name=name):
                A['table'](HERE/'results'/(name+'.csv'), values, True)

    def test_no_inferred_membership(self):
        item, = self.tables['bounds']
        self.assertEqual((item['possible_min'], item['possible_max']), (0, 1689))
        self.assertEqual(int(item['retained']) + int(item['removed']), 210592)
        self.assertEqual(item['removed_pct'], '0.8020')
        self.assertFalse({'removed', 'retained', 'decision'} & self.changes[0].keys())

    def test_ftp_and_api(self):
        species = load('release')
        self.assertEqual(sum(int(q['kinases']) for q in species), 1303)
        self.assertEqual(sum(int(q['complete_prefix_rows']) for q in species), 428)
        self.assertEqual(sum(int(q['prefix_scores']) for q in species), 75847)
        c, = load('coverage')
        self.assertEqual(int(c['sites'])*372, int(c['probabilities']))
        self.assertEqual([int(c[k]) for k in ['archive_sites', 'ftp_match', 'api_match', 'both']], [78, 70, 70, 70])
        self.assertEqual(len({x['site'] for x in self.panels}), 78)
        self.assertEqual(len([x for x in self.panels if x['rank']]), 78)
        self.assertEqual({x['file'] for x in load('unavailable')},
                         {x['substrate']+'_'+x['position']+'.json' for x in self.panels if not x['rank']})
        for x in self.panels:
            if x['rank']:
                self.assertLessEqual(int(x['api_rank_low']), int(x['rank']))
                self.assertLessEqual(int(x['rank']), int(x['api_rank_high']))
                self.assertEqual(len(x['old'].split('|')), len(x['old_ranks'].split('|')))

    def test_archived_scope(self):
        pools = load('pools')
        self.assertEqual(sum(int(x['sites']) for x in pools), 6675)
        self.assertEqual(sum(int(x['known']) for x in pools), 11518)
        self.assertEqual(Counter(x['category'] for x in self.changes),
                         {'same_family': 93, 'within_group': 23, 'between_groups': 63})
        self.assertEqual(Counter(x['time'] for x in self.panels),
                         {'prior': 77, 'later_only': 2, 'unreferenced': 7})
        self.assertEqual(sum(bool(x['gps6_names']) for x in self.panels), 66)
        self.assertTrue(all(x['kinase'] not in x['old'].split('|') for x in self.changes))

    def test_categories_use_all_old_kinases(self):
        family = E['family']
        panel = dict(a=('I', 'a'), b=('J', 'b'), c=('J', 'b'), d=('I', 'd'), e=('K', 'e'))
        self.assertEqual([family(k, ['a', 'b'], panel) for k in panel],
                         ['known', 'known', 'same_family', 'within_group', 'between_groups'])

    def test_ambiguous_isoform_rejects_old_site(self):
        simple = dict(substrate='x', residue_type='S', residue_offset='1', enzyme='a', isoforms='1')
        for extra in [dict(simple, isoforms='1;2'), dict(simple, enzyme='b')]:
            rows, bad = E['typed']([simple, extra], {'a'})
            self.assertEqual(set(rows)-bad, set())

    def test_dates_and_repeated_labels(self):
        self.assertEqual(A['dates']('a|b', dict(a='2024-07-10', b='2021-01-01')), 'prior')
        self.assertEqual(A['dates']('', {}), 'unreferenced')
        gps = next(x for x in self.tables['gps'] if x['scope'] == 'human_single')
        self.assertEqual((gps['rows'], gps['literal_match'], gps['normalized_string_match'],
                          gps['matching_source_string']), (260, 0, 260, 254))
        self.assertEqual(len({x['s4'] for x in load('gps_audit')}), 326)

    def test_conservative_rank(self):
        self.assertEqual(A['rank'](dict(a=1, b=1, c=0), 'a'), (2, 1, .75))
        self.assertEqual(A['rank'](dict(a=1, b=2), 'a'), (2, 2, 0))

    def test_both_sides_required(self):
        one = dict(id='1', substrate='a', kinase='k', comparisons={'2': 'W'})
        two = dict(id='2', substrate='b', kinase='l', comparisons={})
        self.assertEqual(A['swaps']([one, two])['usable'], 0)
        two['comparisons']['1'] = 'T'
        self.assertEqual(A['swaps']([one, two])['record_pct'], '75.0000')
        self.assertEqual(A['swaps']([one, dict(two, substrate='a')])['usable'], 0)
        self.assertEqual(A['swaps']([one, dict(two, kinase='k')])['usable'], 0)

    def test_exchange_denominator(self):
        r = self.tables['ranks'][0]
        self.assertEqual((r['total'], r['scored'], r['top10']), (86, 78, 18))
        self.assertEqual((r['swaps'], r['wins'], r['ties'], r['losses']), (1314, 1673, 0, 955))
        self.assertEqual(r['record_pct'], '64.2598')

    def test_fulltext_grades(self):
        reviewed = [x for x in self.tables['reviewed'] if x['scope'] == 'signor']
        self.assertEqual(len({x['pmid'] for x in reviewed}), 16)
        self.assertEqual(Counter(x['evidence'] for x in reviewed), {'direct': 3, 'partial': 4, 'unresolved': 12})
        self.assertEqual(sorted(int(x['rank']) for x in reviewed if x['evidence'] == 'direct'), [2, 36, 251])
        self.assertEqual({q['name']: int(q['rank']) for q in self.tables['later']}, {'IKBKB': 36, 'RIOK1': 134})


if __name__ == '__main__':
    unittest.main()

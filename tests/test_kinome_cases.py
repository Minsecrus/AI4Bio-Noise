"""H030 site denominators, empirical ranking and source trace."""
from collections import Counter
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parents[1] / 'propositions/H030-kinome-cases'
with patch.dict(sys.modules), patch.object(sys, 'path', [str(HERE), *sys.path]):
    A = runpy.run_path(str(HERE/'analyze.py'))


def load(name):
    return A['read'](HERE/'data'/(name+'.csv'))


class KinomeCases(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tables = A['analyze']()
        cls.selected = [q for q in cls.tables['pairs'] if q['role'] == 'added']

    def test_outputs(self):
        for key, rows in self.tables.items():
            with self.subTest(key=key):
                A['save'](HERE/'results'/(key+'.csv'), rows, True)

    def test_ties(self):
        self.assertEqual(A['rank']([9, 7, 7, 1], 7), (2, 3))
        q = dict(S_lower=4, S_equal=3, S_higher=2, S_top10=4)
        z = A['background']({'x': q}, 'S')['x']
        self.assertEqual((z['num'], z['n'], z['first'], z['last']), (11, 9, 3, 5))
        with self.assertRaises(ValueError):
            A['background']({'x': dict(q, S_equal=0)}, 'S')

    def test_targets(self):
        self.assertEqual([q['name'] for q in self.selected], ['PLK1', 'IKBKB', 'LIMK2'])
        self.assertEqual([q['last'] for q in self.selected], [2, 36, 251])
        self.assertEqual([q['rescaled_last'] for q in self.selected], [33, 328, 125])
        self.assertEqual([q['old_family_in_10'] for q in self.tables['sites']], [2, 7, 2])
        for q in self.selected:
            self.assertEqual(q['first'], q['last'])

    def test_scope_and_classification(self):
        sizes = {q['reference']: q['sites'] for q in self.tables['backgrounds']
                 if q['name'] == 'IKBKB'}
        self.assertEqual(sizes, {'all': 211888, 'S': 153611, 'S_band': 17875, 'protein': 36})
        ranks = [q['last_among_sites'] for q in self.tables['backgrounds']
                 if q['reference'] == 'protein' and q['name'] in {'LIMK2', 'IKBKB', 'PLK1'}]
        self.assertEqual(ranks, [2, 24, 7])
        self.assertEqual(Counter(q['sites'] for q in load('scaled')).keys(), {'153611', '58277'})

    def test_top10_site_denominators(self):
        for q in self.tables['coverage']:
            self.assertEqual(q['sites'], q['both']+q['only_old']+q['only_added']+q['neither'])
            self.assertEqual(q['hit_either'], q['hit_old']+q['hit_added']-q['both'])
        results = {q['group']: q for q in self.tables['coverage'] if q['cutoff'] == 10}
        self.assertEqual([results['all'][t] for t in ('both', 'only_old', 'only_added', 'neither')],
                         [14, 41, 4, 11])
        self.assertEqual([results['all'][t] for t in ('sites', 'old_pairs', 'added_pairs')], [70, 143, 78])
        self.assertEqual([results['one_each'][t] for t in ('sites', 'hit_old', 'hit_added')], [34, 22, 9])
        self.assertEqual([results['cases'][t] for t in ('hit_either', 'hit_old', 'hit_added')], [3, 3, 1])

    def test_leave_one_out(self):
        rows = self.tables['omission']
        self.assertEqual(Counter(q['role'] for q in rows), {'substrate': 30, 'kinase': 40})
        self.assertGreaterEqual(min(float(q['difference_pp']) for q in rows), 33.33)
        self.assertTrue(all(q['sites'] < 34 for q in rows))

    def test_new_scale(self):
        for q in self.tables['rescaling']:
            self.assertEqual(q['sites'], q['old_ahead'] + q['added_ahead'] + q['tied'])
        sub = [q for q in self.tables['rescaling'] if q['group'] == 'one_each']
        self.assertEqual([(x['old_ahead'], x['added_ahead'], x['hit_old'], x['hit_added']) for x in sub],
                         [(24, 10, 22, 9), (25, 9, 15, 5)])
        absent, = [q for q in self.tables['rescaling'] if q['group'] == 'no_gps6_human_site'
                   and q['ranking'] == 'raw_rank']
        self.assertEqual((absent['sites'], absent['hit_old'], absent['hit_added']), (10, 4, 2))

    def test_references(self):
        table = load('archives')
        self.assertEqual(len({q['version'] for q in table}), 7)
        signor = {q['id']: q['pmid'] for q in load('signor')}
        self.assertEqual({x['id']: x['pmids'] for x in A['cases']()}, signor)
        for x in A['cases']():
            keep = [q for q in table if q['id'] == x['id'] and q['role'] == 'added' and q['present'] == '1']
            self.assertEqual([(q['version'], q['pmids']) for q in keep], [('2025-08-13', signor[x['id']])])
        self.assertEqual([q['species_field'] for q in load('gps') if q['label'] == 'DYRK1B'], ['Mus musculus'])
        self.assertEqual(len({q['accession'] for q in load('reference')}), 11)
        self.assertEqual([q['observation'] for q in load('positions')], ['S', 'past_reference_end'])

    def test_printed_values(self):
        self.assertEqual([q['relative_change_pct'] for q in self.tables['fig6e']], ['-6.000', '-51.724'])
        self.assertEqual(len(load('proteomics')), 13)
        row, = [q for q in load('proteomics') if q['assigned_serine'] == '92']
        self.assertEqual((row['row'], row['hidden'], row['WT_IonScore'], row['SA_IonScore']),
                         ('87', '1', '51.19', '15.7'))
        self.assertEqual((row['S91_pct'], row['S92_pct']), ('12.2', '87.8'))

    def test_no_claimed_selection(self):
        self.assertEqual([x['hits'] for x in load('searches')], ['3', '6', '3'])
        for name in ['counts', 'scaled', 'signor', 'sites', 'reference', 'archives']:
            self.assertFalse({'decision', 'removed', 'training_member', 'is_negative'} & load(name)[0].keys())


if __name__ == '__main__':
    unittest.main()

"""Check all rate references independently of the explorer."""
import csv
from pathlib import Path
import unittest


def table(key):
    with Path({'AGES': 'docs/data/04_CHRONOLOGICAL_RESULTS.tsv', 'RATE-REQUIREMENTS': 'docs/data/05_RATE_COMPARISONS.tsv'}[key]).open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


class ConditionalRates(unittest.TestCase):
    def test_all_reference_denominators(self):
        fits = {r['fit']: r for r in table('AGES')}
        seen = set()
        for row in table('RATE-REQUIREMENTS'):
            key = row['fit'], row['benchmark']
            self.assertNotIn(key, seen)
            seen.add(key)
            fit = fits[key[0]]
            t = float(row['LUCA_Ga'])
            self.assertEqual(t, float(fit['LUCA_Ga']))
            rate = float(fit['D']) / (2*(float(row['benchmark_Ga'])-t))
            self.assertAlmostEqual(rate, float(row['required_rate']), places=10)
            self.assertAlmostEqual(float(fit['mean_post'])/t,float(row['post_rate']),places=10)
            for k,v in row.items():
                if k.startswith('fold_') and v:
                    ref = 'post_rate' if k=='fold_post' else k[5:]
                    self.assertAlmostEqual(float(v)*float(row[ref]),rate,places=10)
        self.assertEqual(len(seen),4*len(fits))

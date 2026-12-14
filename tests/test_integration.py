import unittest,csv
def load(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
class Integration(unittest.TestCase):
 def test_gaps(self):
    a=load('docs/data/perturbations.tsv')
    for r,k,v in zip(a,[377,12],[9.68,1.17],strict=True):
        self.assertEqual(int(r['dominant_branch_1based']),k)
        self.assertEqual(float(r['MLE']),50)
        self.assertAlmostEqual(-float(r['python_lnL'])/1e12,v,2)
 def test_rates(self):
    r=next(x for x in load('docs/data/04_CHRONOLOGICAL_RESULTS.tsv') if x['fit']=='C60')
    d=float(r['D'])/2
    rate=float(r['mean_post'])/4.2
    self.assertAlmostEqual(d/(.08*rate),60.6,1)
    self.assertAlmostEqual(d/(.20*rate),24.2,1)
    for model,required in [('native',60.3),('C60',52.4)]:
        q=float(next(x for x in load('docs/data/matched_summary.tsv') if x['model']==model)['max_q975'])
        self.assertAlmostEqual(d/.13/q,required,1)
        if model=='C60':self.assertAlmostEqual(4.2+d/(10*q),4.882,3)
 def test_schedule(self):
    rows=[r for r in load('docs/data/final_simulation_audit.tsv') if r['threshold']=='0.7114' and r['scenario'] in ('early','Archean','Hadean','saturated','C20_to_LG')]
    self.assertEqual(sum(int(x['k']) for x in rows),0)
    self.assertEqual(sum(int(x['n']) for x in rows),1000)

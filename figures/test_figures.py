import unittest
from frozen import counts, priors, updates, prob, families, scores, curves, comparison, required, targets
class Science(unittest.TestCase):
    def test_classes(self):
        self.assertEqual([r['m'] for r in counts],[77,0])
        for r in counts:
            self.assertEqual(r['nodes']-r['mirrors'],r['classes'])
            self.assertEqual(r['m']+r['root']+r['closure'],124)
    def test_medians(self):
        for r in priors:
            if r['lab'].startswith('U'):
                self.assertAlmostEqual((float(r['q50'])/(2*r['nominal']))**78,.5)
        self.assertAlmostEqual(float(priors[2]['obs50']),157.21,places=2)
    def test_deposit(self):
        self.assertAlmostEqual(prob,.9999088269,10)
        for r,t in zip(updates,[245.4,151.4,212.6,166.2],strict=True):
            self.assertAlmostEqual(1000*(float(r['prior_mean'])-float(r['posterior_mean'])),t)
            for k in ['prior','posterior']:
                self.assertTrue(float(r[k+'_q025'])<float(r[k+'_mean'])<float(r[k+'_q975']))
    def test_depth(self):
        self.assertEqual([int(r['n']) for r in families],[197,129,160,210,137])
        for r in families:self.assertAlmostEqual(float(r['total'])/2/float(r['post']),float(r['rho']))
        self.assertAlmostEqual(float(families[0]['rho']),.711403798)
        self.assertAlmostEqual(float(scores[-1]['rho']),1.15459576)
        self.assertAlmostEqual(float(scores[0]['p025']),.468111318)
        self.assertAlmostEqual(float(scores[0]['p975']),1.096648615)
        self.assertTrue(all(not r['p025'] and not r['p975'] for r in scores[1:]))
    def test_predictive(self):
        totals=[sum(float(r[f'fold{i}']) for i in range(3)) for r in scores]
        for t,r,v in zip(totals,scores,[0,582.70,709.86,773.56],strict=True):
            self.assertAlmostEqual(t-totals[0],r['gain'])
            self.assertAlmostEqual(r['gain'],v,places=2)
        self.assertGreater(float(scores[2]['edge']),float(scores[3]['edge']))
    def test_curves(self):
        for row in scores:
            pts=[v for v in curves if v['fit']==row['fit']]
            self.assertTrue(all(a['age_Ga']>b['age_Ga'] for a,b in zip(pts,pts[1:])))
            for v in pts:
                self.assertAlmostEqual((v['age_Ga']-4.2)*v['fold_post']*float(row['post'])/4.2,float(row['edge'])/2)
        for k in targets:
            self.assertAlmostEqual((float(targets[k]['benchmark_Ga'])-4.2)*float(targets[k]['fold_post']),4.2*float(scores[-1]['rho']))
    def test_references(self):
        self.assertAlmostEqual(required,13.795684,6)
        for r,a,t in zip(comparison,[37.302325,52.426544],[4.6849302,4.8815451],strict=True):
            self.assertAlmostEqual(required/r['rate'],a,6)
            self.assertAlmostEqual(r['age10_Ga'],t,6)
            self.assertAlmostEqual(r['age10_Ga'],4.2+.13*r['fold']/10)
if __name__=="__main__":unittest.main()

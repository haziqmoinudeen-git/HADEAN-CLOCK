import unittest,math,json,subprocess,statistics
from hadean_clock import chronology,read,headline,distance,closure,volume_quantile,quantile

class Science(unittest.TestCase):
    def test_graph(self):
        g=read('temporal_dimension_inventory')
        self.assertEqual((len(g),len({r['class0'] for r in g})),(245,124))
        self.assertEqual(closure(g),(124,135,46,77))
        self.assertEqual(closure(g,True),(124,135,123,0))
        self.assertEqual(g[367-246]['class0'],'247')
        with self.assertRaises(ValueError):closure([{**g[0],'parents0':'247'}]+g[1:])
    def test_analytical(self):
        for r in read('analytical_vs_sampled_priors'):
            if r['lab'].startswith('U'):
                self.assertAlmostEqual(volume_quantile(77,7 if r['lab']=='U7' else 13.8,.5),float(r['q50']))
            else:
                # Integer-shape gamma CDF via Poisson survival
                x=float(r['q50'])*(.25 if r['lab']=='G2b25' else .5)
                k=81 if r['lab']=='G4b50' else 79
                self.assertAlmostEqual(sum(math.exp(-x+j*math.log(x)-math.lgamma(j+1)) for j in range(k)),.5)
            self.assertLess(abs(float(r['residual50']))/float(r['q50']),.001)
    def test_synthetic(self):
        for r in read('synthetic_tree_prior_validation'):
            self.assertLess(float(r['KS']),.015)
            if r['mode']=='plain':self.assertAlmostEqual(float(r['theory50']),volume_quantile(int(r['m']),7,.5),places=6)
    def test_prior(self):
        h=headline()
        self.assertAlmostEqual(h['older4'],.999908826891488,14)
        self.assertAlmostEqual(h['iln']-h['prior'],-.2454)
        self.assertLess(h['priorSE'],.000002)
    def test_paths(self):
        paths=[float(x['distance']) for x in read('EF_identity')]
        self.assertEqual(len(paths),197)
        for f in [0,.01,.5,.99,1]:
            self.assertAlmostEqual(distance(1.685042*f,1.685042*(1-f),paths),headline()['LG'],places=10)
        for x in read('validated_relative_evolutionary_depth'):
            self.assertAlmostEqual(float(x['rho']),float(x['total'])/(2*float(x['post'])))
    def test_structure_and_topology(self):
        for k in ['C_core','B_GTPase','D_confident']:
            sites=sum(r[k]=='True' for r in read('EF_structure_map'))
            row=next(r for r in read('EF_structure_fits') if r['subset']==k)
            self.assertEqual(sites,int(row['sites']))
        for k in ['free','free2']:
            r=next(r for r in read('EF_topology_splits') if r['fit']==k and r['target']=='copies')
            self.assertEqual(int(r['discordant']),0)
    def test_predictive(self):
        h=headline()
        self.assertAlmostEqual(h['gain60']-h['gain40'],63.697946915,7)
        self.assertAlmostEqual(h['gain20'],582.69661457,7)
        for x in read('EF_final_cv'):
            self.assertLess(abs(float(x['train'])-float(x['recomputed'])),.001)
    def test_likelihood(self):
        fixed={r['state']:float(r['CODEML']) for r in read('EF_fixed_check')}
        self.assertEqual(len(fixed),18)
        for r in read('exact_approximate_likelihood_comparison'):
            exact=fixed[r['state']]-float(r['exact_MLE'])
            self.assertLess(abs(exact-float(r['exact_delta'])),1e-6)
            self.assertLess(abs(exact-float(r['approximate_delta'])-float(r['error'])),1e-6)
            self.assertLess(float(r['error']),-1300)
    def test_resampling(self):
        a=read('EF_bootstrap_expanded')
        self.assertEqual(len(set(r['seed'] for r in a)),200)
        x=[float(r['pre_total']) for r in a];y=[float(r['post']) for r in a]
        s=next(r for r in read('EF_bootstrap_summary2') if r['metric']=='rho')
        self.assertAlmostEqual(statistics.covariance(x,y),float(s['pre_post_cov']))
        for j,v in zip(('p025','median','p975'),statistics.quantiles([a/(2*b) for a,b in zip(x,y)],n=40,method='inclusive')[::19]):
            self.assertAlmostEqual(float(s[j]),v)
    def test_simulation(self):
        draws=read('EF_magnitude_draws')+[r for r in read('EF_additional') if r['scenario']=='C20_to_LG']
        self.assertEqual(len(draws),1400)
        for r in read('final_simulation_audit'):
            ratios=[float(v['pre'])/(2*float(v['post'])) for v in draws if v['scenario']==r['scenario']]
            if r['scenario']=='max5':ratios=[max(float(v[str(j)]) for j in range(1,6)) for v in read('selection_max')]
            self.assertEqual(len(ratios),int(r['n']))
            self.assertEqual(sum(v>float(r['threshold']) for v in ratios),int(r['k']))
            if int(r['k'])==0:self.assertAlmostEqual(float(r['high']),1-.025**(1/len(ratios)))
    def test_calibrations(self):
        d=read('EF_expanded_rates')
        self.assertEqual(sum(int(v['floor_draws'])<500 for v in d),13)
        for x in read('final_rate_model_validation'):
            r=next(v for v in d if v['event']==x['event'] and v['copy']==x['copy'])
            self.assertEqual(x['held'],r['clade'])
            self.assertTrue(0<=float(x['p_meet_min'])<=1)
            self.assertLessEqual(float(x['log_window_mass']),0)
        self.assertEqual(sum(x['inside']=='True' for x in read('final_rate_model_validation')),11)
        for x in read('matched_summary'):
            values=[float(r['q975']) for r in read('matched_events') if r['model']==x['model'] and r['usable']=='True']
            self.assertAlmostEqual(max(values),float(x['max_q975']))
    def test_rate_units(self):
        h=headline()
        self.assertAlmostEqual(4.2+1.7934389648/(10*(1.5533046526081218/4.2)),h['age10'])
        for k,v in [('RNA',37.302325),('Earth',14.262653),('cross',60.276893),('matched',52.426544)]:
            self.assertLess(abs(v-h[k]),1e-6)
        for r in read('05_RATE_COMPARISONS'):
            fit=next(x for x in read('04_CHRONOLOGICAL_RESULTS') if x['fit']==r['fit'])
            L=float(fit['LUCA_Ga']);B=float(r['benchmark_Ga'])
            self.assertAlmostEqual(2*float(r['required_rate'])*(B-L),float(fit['D']))
            self.assertAlmostEqual(L*(1+float(fit['rho'])/float(r['fold_post'])),B)
    def test_chronology(self):
        data=[]
        for r in read('04_CHRONOLOGICAL_RESULTS'):
            for k in [1,2,5,10,15,20,30,40,50,100]:
                row=[float(r['D']),float(r['mean_post']),float(r['LUCA_Ga']),k,4.33,.26314311754206215]
                self.assertAlmostEqual(chronology(*row)['age'],float(r['age_Ga_x'+str(k)]))
                data.append(row)
            for L in (3,4.33,4.7):
                for B in (4.33,4.40,4.54,4.5673):data.append([row[0],row[1],L,3,B,.17])
        code="const c=require('./docs/clock.js');console.log(JSON.stringify(JSON.parse(require('fs').readFileSync(0)).map(x=>c(...x))))"
        actual=json.loads(subprocess.check_output(['node','-e',code],input=json.dumps(data).encode()))
        self.assertEqual(len(actual),418)
        for x,v in zip(data,actual):
            for key,y in chronology(*x).items():
                if y is None:self.assertIsNone(v[key])
                else:self.assertAlmostEqual(y,v[key],places=10)
        with self.assertRaises(ValueError):chronology(1,1,1,0,2,1)
    def test_biophysics(self):
        for r in read('eigen_threshold_parameter_grid'):
            self.assertAlmostEqual((1-float(r['mu']))**int(r['nt'])*float(r['sigma']),1,places=7)
        self.assertEqual(sum(x['passes']=='True' for x in read('joint_biophysical_constraints')),1167)

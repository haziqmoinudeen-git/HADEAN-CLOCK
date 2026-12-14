import hashlib,json,re,subprocess,unittest
from pathlib import Path
from hadean_clock import read,headline

class Integrity(unittest.TestCase):
    def test_scientific_tables(self):
        for row in read('catalogue'):
            f=Path('docs/data')/row['file']
            self.assertEqual(hashlib.sha256(f.read_bytes()).hexdigest(),row['sha256'],f)
            self.assertEqual(len(read(f.stem)),int(row['rows']))
            for script in row['analysis'].split(' | '):
                self.assertTrue(Path(script).is_file(),script)
    def test_links(self):
        for p in [*Path('.').glob('*.md'),*Path('docs').rglob('*.md'),*Path('theory').glob('*.md'),Path('docs/index.html')]:
            text=p.read_text()
            links=re.findall(r'(?:href|src)="([^"]+)"',text) if p.suffix=='.html' else re.findall(r'\]\(([^)]+)\)',text)
            for link in links:
                if link.startswith(('https://','http://','mailto:')):continue
                if link.startswith('#'):
                    self.assertTrue('id="'+link[1:]+'"' in text or '## '+link[1:] in text.lower(),link)
                else:self.assertTrue((p.parent/link).exists(),(p,link))
    def test_browser(self):
        for path in Path('docs').glob('*.js'):subprocess.run(['node','--check',path],check=True)
        data=json.loads(Path('docs/ledger.js').read_text().split('=',1)[1].strip()[:-1])
        self.assertEqual(data['head'],headline())
        self.assertEqual({x['id'] for x in data['tables']},{Path(x['file']).stem for x in read('catalogue')})
        for t in data['tables']:self.assertTrue((Path('docs/data')/(t['id']+'.tsv')).is_file())
    def test_calibration_windows(self):
        # Historical analysis windows in Ga from Benton et al. and Moody et al.
        bounds={'Boreoeutheria':(.0616,.1646),'Amniota':(.318,.3329),'Tetrapoda':(.337,.351),'Metazoa':(.574,.609),'Embryophyta':(.43054,.5155),'monocot_eudicot':(.125,.2472),'Fungi':(.3921,1.891)}
        for row in read('final_rate_model_validation'):
            lo,hi=bounds[row['event']]
            self.assertEqual(lo<=float(row['median_age'])<=hi,row['inside']=='True')

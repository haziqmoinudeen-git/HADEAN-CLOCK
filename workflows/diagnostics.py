"""Recheck original inputs and regenerated EF states without sampling or refitting."""
from pathlib import Path
import argparse,os,sys,subprocess,tempfile,csv
def rows(p):
 with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
parser=argparse.ArgumentParser()
parser.add_argument('inputs',type=Path,help='Historical clock root containing software and runs')
args=parser.parse_args()
root=Path.cwd()
with tempfile.TemporaryDirectory() as work:
    w=Path(work)
    for name in ['software','runs']:
        (w/name).symlink_to((args.inputs/name).resolve(strict=True))
    (w/'results').mkdir()
    clock=root/'workflows/historical/clock'
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONPATH=str(clock),TMPDIR=work)
    def run(p):
        subprocess.run([sys.executable,'-B',str(p)],env=env,cwd=w,check=True)
    run(clock.parent/'bv_audit.py')
    def compare(data,table,eps):
        expected=rows(root/'docs/data'/{'PERTURBATIONS':'perturbations.tsv','LIKELIHOOD':'exact_approximate_likelihood_comparison.tsv','FIXED':'EF_fixed_check.tsv'}[table])
        assert len(data)==len(expected)
        for x,y in zip(data,expected):
            for key in y:
                if x[key]!=y[key]:assert abs(float(x[key])-float(y[key]))<eps,(key,x,y)
        print(table,len(data),'rows matched',flush=True)
    compare([r for r in rows(w/'results/likelihood_state_comparisons.tsv') if r['state']=='only_gap_tip_changed'],'PERTURBATIONS',0.01)
    # Stop before the unrelated profile edge grid.
    score,sep,_=(clock/'final_likelihood.py').read_text().partition("exec(Path('scripts/profile_cv.py')")
    assert sep
    (w/'score.py').write_text(score)
    run(w/'score.py')
    compare(rows(w/'results/exact_approximate_likelihood_comparison.tsv'),'LIKELIHOOD',1e-6)
    run(clock/'check_fixed.py')
    compare(rows(w/'results/EF_fixed_check.tsv'),'FIXED',1e-6)

"""Numerical and publication checks, executed without optional inference inputs."""
from analysis import *
from io import StringIO
import sys, re
from PIL import Image
from openpyxl import load_workbook
from docx import Document
def check(b,tag):
    if not b:
        raise ValueError(tag)
    print('PASS',tag)
def verify():
    simple=Phylo.read(StringIO('(a_1:1,b_1:3,(c_2:2,d_2:4):4);'),'newick')
    check(np.allclose(measure(simple),[4,2,3,2.5]),'unique connecting split and descendant distances')
    check(np.allclose(measure(simple,{'a_1','d_2'}),[4,1,4,2.5]),'observed-tip selection')
    check(np.isclose(ratio(4,2,3),.8),'half-edge and equal-copy algebra')
    check(scale(4330,4200,130) is None and scale(4330,4200,200) is None,'nonpositive window')
    check(np.isclose(scale(4330,4200,50),scale(4.33,4.2,.05)) and scale(4330,4200,50)==52.5,'unit conversion')
    try:
        measure(Phylo.read(StringIO('(a_1:1,b_2:1,(c_1:2,d_2:4):3);'),'newick'))
    except (AssertionError,IndexError):
        pass
    else:
        raise ValueError('unresolved split accepted')
    seed=json.loads(Path('09_HANDOVER/KEY_NUMBERS.json').read_text())
    def table(n):
        return pd.read_table(tables/f'S{n:02}.tsv')
    r=table(5)
    assert np.allclose(r.edge/(2*r.pooled),r.R)
    check(np.allclose(r.equalCopy,r.edge/(r.post1+r.post2)),'copy-weight sensitivity')
    check(np.allclose(pd.DataFrame(seed['divergence']).R,r.R),'precision ledger')
    check(np.allclose(r.query("model=='LG archive'").R,[.10993,.71140,.08143,.18359,.15836],atol=.00001),'five historical targets')
    g=table(13)
    i=table(14)
    check((g.windowMyr==g.originMa-g.lucaMa-g.delayMyr).all(),'window units')
    check((g.fold.isna()==(g.windowMyr<=0)).all(),'invalid outcomes blank')
    assert not g.duplicated(['family','model','originMa','lucaMa','delayMyr']).any()
    assert not i.duplicated(['family','model','lucaMa','assumedFold']).any()
    for sample in [g,i]:
        z=sample.merge(r,on=['family','model'],validate='many_to_one')
        if 'fold' in sample:
            expected=z.R*z.lucaMa/z.windowMyr.where(z.windowMyr>0)
            weight=z.lucaMa/z.windowMyr.where(z.windowMyr>0)
            value,lo,hi='fold','low','high'
            assert np.allclose(sample.fold,pd.DataFrame(seed['grid']).fold,equal_nan=True)
        else:
            expected=z.R*z.lucaMa/z.assumedFold
            weight=z.lucaMa/z.assumedFold
            value,lo,hi='requiredMyr','lowMyr','highMyr'
            assert np.allclose(z.duplicationMa,z.lucaMa+expected)
            assert np.allclose(sample.requiredMyr,pd.DataFrame(seed['inverse']).requiredMyr)
        assert np.allclose(z[value],expected,equal_nan=True)
        for x,y in [(lo,'lower'),(hi,'upper')]:
            assert np.allclose(z[x],z[y]*weight,equal_nan=True)
    check(True,f'{len(g)} forward and {len(i)} inverse rows including propagated paired bounds')
    assert len(table(9))==200 and len(table(22))==400
    q=table(9)
    a=q.pre_total/(2*q.post)*4200/130
    b=g.query("family=='EF_Tu_G' and model=='LG' and originMa==4330 and lucaMa==4200 and delayMyr==0").iloc[0]
    check(np.allclose(a.quantile([.025,.975]),[b.low,b.high]),'paired resampling before quantiles')
    check(len(table(2))==833 and not table(2).duplicated(['family','tip']).any(),'sequence roster')
    check((table(23).groupby(['part','model']).sites.sum().unstack().diff(axis=1).iloc[:,1]==0).all(),'paired predictive exposure')
    for name in ('1B','1C','2A','2B','2C'):
        f=pd.read_table('05_FIGURES/source_data/'+name+'.tsv')
        ref=r if name[0]=='1' else i if name=='2C' else g
        keys=['family','model']
        if name in ['2A','2B']:keys+=['originMa','lucaMa','delayMyr']
        if name=='2C':keys+=['lucaMa','assumedFold']
        value='R' if name[0]=='1' else 'requiredMyr' if name=='2C' else 'fold'
        joined=f.merge(ref,on=keys,validate='one_to_one',suffixes=['','_ref'])
        check(len(joined)==len(f) and np.allclose(joined[value],joined[value+'_ref'],equal_nan=True),name+' plot data')
    article=Path('07_MANUSCRIPT/MAIN_MANUSCRIPT.md').read_text()
    body=article.split('## Introduction')[1].split('## Declarations')[0]
    count=len(body.split())
    check(2000<=count<=2500,f'main text {count} words including headings')
    count=len(article.split('## Abstract')[1].split('**Keywords')[0].split())
    check(150<=count<=200,f'abstract {count} words')
    for x in r.query("model=='LG archive'").R:
        assert f'{100*x:.1f}%' in article
    for x in r.query("model in ['LG','C20','C40','C60'] and family=='EF_Tu_G'").R:
        assert f'{x:.3f}' in article
    for x in g.query("family=='EF_Tu_G' and model=='C60' and originMa==4330 and lucaMa==4200 and delayMyr in [0,50,100]").fold:
        assert f'{x:.1f}' in article
    check(f"{seed['heldout']['C60']-seed['heldout']['LG']:.1f}" in article,'article ratios, model gain and delay examples')
    if '--publication' in sys.argv:
        book=load_workbook('06_SUPPLEMENTARY/SUPPLEMENTARY_TABLES.xlsx',read_only=True)
        assert len(book.sheetnames)==31
        for j in range(1,30):
            name=f'S{j:02}'
            sheet=book[name]
            matrix=table(j)
            lines=sheet.values
            assert list(next(lines))==list(matrix.columns)
            assert sum(1 for row in lines)==len(matrix)
        check(True,'all 29 workbook sheets match TSV headers and record counts')
        for f in [1,2]:
            for ext in ['png','pdf','svg','tiff']:
                assert Path(f'05_FIGURES/main/Figure{f}.{ext}').stat().st_size>1000
            with Image.open(f'05_FIGURES/main/Figure{f}.png') as pic:
                assert pic.width>2200
        check(len(Document('07_MANUSCRIPT/Article.docx').inline_shapes)==2,'two manuscript illustrations')
        mapping=pd.read_table('06_SUPPLEMENTARY/SUPPLEMENTARY_MAPPING.tsv')
        assert mapping.claim_id.is_unique and len(mapping)>10
        assert len(list(tables.glob('*.tsv')))==29
        check(True,'claim register and supplementary count')
if __name__=='__main__':
    verify()

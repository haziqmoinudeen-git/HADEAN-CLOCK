from analysis import *
import sys,platform
folder=Path('08_REPRODUCIBILITY')
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def publish_files():
    for path in sorted(Path('.').rglob('*')):
        if path.is_file() and not set(path.parts)&{'.git','external','.venv','__pycache__'} and path.name not in ['archive.txt','RESEARCH_INVENTORY.tsv','FINAL.sha256','.DS_Store'] and path.suffix not in ['.zip','.pyc'] and not path.name.startswith('.~lock'):
            yield path
def prepare():
    entries=[]
    for path in publish_files():
        block=path.parts[0]
        if block.startswith(('00','08','09','.')) or block.endswith('md') or path.suffix=='.py':
            continue
        if block=='01_DATA':
            if path.stem.startswith(('profile_', 'EF_C60_pilot','conditional_audit','draw_checks','substitution_specs')):
                origin='comparative panel'
                script='compare.py + conditional.py + pilot.py + panel_outputs.py'
            elif path.stem in ['refit_boot','family_cv','refits']:
                script={'refit_boot':'resample.py','family_cv':'folds.py + predict.py','refits':'refit.py + sensitivity.py + collect.py'}[path.stem]
                origin='fresh likelihood computation'
            elif path.stem in ['scenarios','candidates','rates','data_sources','sequence_manifest']:
                script='analysis.py + publication review'
                origin='new compilation'
            else:
                origin='earlier numerical record'
                script='analysis.py'
        elif block=='03_PHYLOGENETICS':
            origin='new fit' if path.stem[0].isdigit() or path.stem=='C10' else 'retained EF tree'
            script='comparison_tables.py' if len(path.parts)>2 else 'collect.py' if origin=='new fit' else 'analysis.py'
        else:
            origin='standalone build'
            script={'04_RESULTS':'analysis.py + atlas.py + panel_outputs.py','05_FIGURES':'publish_figures.py + artwork.py + extra_plates.py + figures.py','06_SUPPLEMENTARY':'analysis.py + supplement.py + claims.py + publication.py','07_MANUSCRIPT':'publication.py'}.get(block,'author package')
        entries.append([str(path),path.stat().st_size,origin,script,digest(path)])
    save(pd.DataFrame(entries,columns='file bytes stage operation sha256'.split()),folder/'ARTIFACT_PROVENANCE.tsv')
    input_files=[p for p in publish_files() if p.parts[0] in ['01_DATA','03_PHYLOGENETICS']]
    (folder/'INPUTS.sha256').write_text(''.join(f'{digest(p)}  {p}\n' for p in input_files))
def freeze():
    (folder/'FINAL.sha256').write_text(''.join(f'{digest(p)}  {p}\n' for p in publish_files()))
if __name__=='__main__':
    prepare()
    freeze()

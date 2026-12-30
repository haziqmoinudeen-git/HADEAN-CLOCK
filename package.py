from provenance import *
from zipfile import ZipFile,ZIP_DEFLATED
def archive(name,items):
    with ZipFile(name+'.zip','w',compression=ZIP_DEFLATED,compresslevel=6) as z:
        for file in items:
            z.write(file,arcname=file.as_posix())
    with ZipFile(name+'.zip') as z:
        assert z.testzip() is None
        print(name,len(z.namelist()),'entries')
    target=Path(name+'.zip')
    print(digest(target),target)
if __name__=='__main__':
    prepare()
    freeze()
    archive('HADEAN_CLOCK_REPRODUCIBLE',list(publish_files())+[folder/'FINAL.sha256'])
    selected=[p for p in publish_files() if p.parts[0] in ['06_SUPPLEMENTARY','07_MANUSCRIPT'] or p.parts[:2]==('05_FIGURES','main') and p.suffix in ['.pdf','.tiff'] or p.name=='README.md' and len(p.parts)==1]
    archive('HADEAN_CLOCK_AUTHOR_REVIEW',selected+[Path('HADEAN_CLOCK_REPRODUCIBLE.zip')])

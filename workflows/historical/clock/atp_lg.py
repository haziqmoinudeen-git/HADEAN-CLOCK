from ef_search import *
d=Path('data/atp2').resolve();t=next(d.glob('*h055.faa.treefile'))
launch('ATP_safe','LG+F+G4',['-safe','-te',str(t)],127731,str(next(d.glob('*h055.faa'))))

from analysis import *
claims="""C01|Both copies have representation across the cellular split|1|A|S2|01,02,18,20|sequence_manifest|01_DATA/sequence_manifest.tsv|1–6|counts checked
C02|Mean daughter distance is half the edge|1|A|S2|05,18,19,44|profile_panel|05_FIGURES/source_data/1A.tsv|1|tree replay
C03|Five selected ratios and LG baselines|1|B|S1|05,33,43|profile_panel|05_FIGURES/source_data/1B.tsv|7|direct distances
C04|Conditional paired ranges|1|B|S4|35,36,37,48|profile_draws.tsv.gz|06_SUPPLEMENTARY/tables/S36.tsv|7|draw percentiles
C05|EF leads every series and effects differ in sign|1|C|S1|33,43|profile_panel|05_FIGURES/source_data/1C.tsv|7|ranking
C06|Predictive selection across all families|1|C|S1|30,31,32,33,34,47,49|profile_panel|06_SUPPLEMENTARY/tables/S33.tsv|7|fold sums
C07|EF structural and taxon sensitivity|1|B|S3|03,04,11,21,25,28|EF_structure_map|06_SUPPLEMENTARY/tables/S21.tsv|1|retained fits
C08|Topology sensitivity|1|A|S2|06,10,44|EF_topology_splits|03_PHYLOGENETICS/free.nwk|1|splits
C09|Paired edge and scale calibration|1|B|S4|38,39,40|conditional_audit|06_SUPPLEMENTARY/tables/S39.tsv|7|matched pilot
C10|Illustrative start and five age trajectories|2|A|S6|13,29,45|scenarios|05_FIGURES/source_data/2A.tsv|8|forward formula
C11|Delay shrinks available interval|2|B|S6|13,45|profile_panel|05_FIGURES/source_data/2B.tsv|8|window check
C12|Conditional ages at specified rates|2|C|S6|14,46|profile_panel|05_FIGURES/source_data/2C.tsv|8|inverse formula
C13|Earth and illustrative intersections|2|C|S6|29,46|scenarios|05_FIGURES/source_data/2Cevents.tsv|8|inverse formula
C14|Substitution contrasts span several orders|2|D|none|15,41|rates|05_FIGURES/source_data/2D.tsv|9–12|primary texts
C15|Copy weighting and LG resampling|1|B|S3|05,09,22,42,43|refit_boot|06_SUPPLEMENTARY/tables/S43.tsv|7|paired LG
"""
entries=[]
for line in claims.splitlines():
    code,text,figure,panel,supp,items,src,out,cite,verdict=line.split('|')
    codepath='analysis.py comparison_tables.py atlas.py panel_outputs.py artwork.py'
    if code in ['C02','C03','C04','C05','C06','C09','C10','C11','C12']:codepath+=' compare.py exact_prediction.py conditional.py'
    if code in ['C02','C03','C05']:codepath+=' refit.py resample.py sensitivity.py'
    if code in ['C01','C04','C17']:codepath+=' retrieve.py'
    if code=='C14':
        supp='n/a'
    if code=='C04':
        src=next(Path('01_DATA').glob('profile_*.gz')).name
    entries.append([code,text,figure,panel,supp,','.join('S'+i for i in items.split(',')),codepath,'01_DATA/'+src+('' if src.endswith('.gz') else '.tsv'),out,cite,verdict])
save(pd.DataFrame(entries,columns='claim_id claim main_figure panel supplementary_figure supplementary_table script input output literature validation'.split()),'06_SUPPLEMENTARY/SUPPLEMENTARY_MAPPING.tsv')

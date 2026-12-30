from analysis import *
claims="""C01|Both copies have representation across the cellular split|1|A|S2|01,02,18,20|sequence_manifest|01_DATA/sequence_manifest.tsv|1–6|counts checked
C02|The five original estimates and independent ordering agree|1|B|S2|05,12,18,19,21|checked_paths.tsv.gz|04_RESULTS/MASTER_DIVERGENCE_RESULTS.tsv|6|branch replay and refit
C03|LG site uncertainty preserves EF separation|1|B|S1|05,09,22|refit_boot|06_SUPPLEMENTARY/tables/S05.tsv|7|all ratios recomputed
C04|A half edge and observed pooled reference recover R|1|A|S2|05,18,19|pre_luca_branch_lengths|04_RESULTS/MASTER_DIVERGENCE_RESULTS.tsv|1|all tree paths compared
C05|Paired sampling and copy reweighting preserve large EF depth|1|B|S3|05,11,12,17,21|EF_iq|06_SUPPLEMENTARY/tables/S11.tsv|6|archive and new sensitivity
C06|The searched topology retains the EF copy and domain splits|1|A|S2|06,10,21|EF_topology_splits|03_PHYLOGENETICS/free.nwk|1|split and branch checks
C07|A structural core preserves high EF divergence|1|C|S1|03,04,25,28|EF_structure_map|06_SUPPLEMENTARY/tables/S04.tsv|1,5|mask and retained fits checked
C08|EF profile mixtures increase the relative ancestral distance|1|C|S1|05,06,21|EF_models2|03_PHYLOGENETICS/C60.nwk|7|all focal tree ratios checked
C09|Complex mixtures improve EF held-out log likelihood|1|C|S1|07,08,27|EF_final_cv|05_FIGURES/source_data/S1C.tsv|7|training and fold totals checked
C10|All four additional C20 evaluations gain yet the ratio moves in both directions|1|B|S3|21,23|family_cv|06_SUPPLEMENTARY/tables/S23.tsv|7|new held-out likelihoods
C11|A short chronological window demands strong EF acceleration|2|A|S1|05,09,13,29|EF_bootstrap_expanded|04_RESULTS/ACCELERATION.tsv|6,8|paired quantiles and grid checks
C12|Delays and incompatible dates change the rate requirement|2|A|S3|13,29|scenarios|04_RESULTS/ACCELERATION.tsv|8|all windows checked
C13|Rate contrasts differ in unit and comparator|2|B|S3|15|rates|05_FIGURES/source_data/2Brefs.tsv|9–12|published summaries and methods
C14|Assumed acceleration determines duration and conditional duplication age|2|C|S3|14|EF_models2|04_RESULTS/INVERSE.tsv|6|all inverse rows checked
C15|ATP extension supplies an additional low divergence estimate|1|B|S3|16|ATP_independent|06_SUPPLEMENTARY/tables/S16.tsv|13|summary recalculation
C16|Model misspecification and resampling probe depth sensitivity|1|C|S1|26|EF_additional|06_SUPPLEMENTARY/tables/S26.tsv|7|historical diagnostic
C17|Input sizes and known accession anchors|1|A|S2|02,20,21,24|accessions|01_DATA/sequence_manifest.tsv|6|alignment and label checks"""
entries=[]
for line in claims.splitlines():
    code,text,figure,panel,supp,items,src,out,cite,verdict=line.split('|')
    codepath='analysis.py'
    if code=='C10':codepath+=' folds.py predict.py'
    if code in ['C02','C03','C05']:codepath+=' refit.py resample.py sensitivity.py'
    if code in ['C01','C04','C17']:codepath+=' retrieve.py'
    entries.append([code,text,figure,panel,supp,','.join('S'+i for i in items.split(',')),codepath,'01_DATA/'+src+('' if src.endswith('.gz') else '.tsv'),out,cite,verdict])
save(pd.DataFrame(entries,columns='claim_id claim main_figure panel supplementary_figure supplementary_table script input output literature validation'.split()),'06_SUPPLEMENTARY/SUPPLEMENTARY_MAPPING.tsv')

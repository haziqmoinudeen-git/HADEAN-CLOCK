from analysis import *
from openpyxl import Workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Font,PatternFill
from openpyxl.utils import get_column_letter
root=Path('06_SUPPLEMENTARY')
notes="""Family selection|Tier I contains all retained pairs. II adds sampling of the same event. III lacks matched, audited endpoints. Numbers never determined eligibility.
Tip and taxon register|Each row denotes an occupied path. Copy follows suffix. Domain and side are upstream assignments. Occupancy is the fraction of sites with data. Multiple records per species are possible.
Elongation factor coordinates|One-based positions on Tu and G references. Support and occupancy are fractions. Domain zero means unassigned. fnm and dar are structural match symbols. Boolean columns specify retained positions for each mask.
Residue-selection sensitivity|IQ-TREE fits on distinct aligned positions. Each subset uses its own sites. Likelihoods across different filters are on different data.
Divergence results|The primary archive uses original branch paths. LG is the independent fixed fit. The model column also records sensitivity arms. The means use nonempty tips with equal tip or equal copy weights. Bounds are LG site percentiles.
EF models and optimisation|Full alignment. Alpha is the gamma shape. Discordance counts the smallest number of label changes needed for a split. WAG and alternative searches are diagnostic.
EF fold scores|Full fits use fold −1. Training parameters are re-evaluated by pruning. Identity columns give expected same-state probabilities at the indicated hundredths of a substitution and the long-distance limit.
EF richer mixtures|C is component count. Gain is relative to C20 on the same fold. Wins count positive site contrasts. Fold sizes come from S7.
EF site draws|Each seed identifies a complete paired fit. Keep its connecting edge and its descendant average together. Percentiles assume fixed topology and LG.
EF partition support|AE includes archaeal and eukaryotic lineages, B includes the bacterial side. Support is SH-like aLRT percent where recorded. Lengths belong to the corresponding split.
EF sampling checks|Paired retains both copies per taxon. Shared80 requires 80 percent occupancy per copy. Likelihoods across distinct arrays are not directly comparable.
Archive weighting audit|Observed uses occupied paths, pooled gives every tip equal weight, copies gives both copies equal weight. All and half_sites change occupancy. Other weighting choices are retained as archived sensitivities.
Conditional acceleration|Ages are Ma before present. Delay and window are Myr. Fold is minimal compression of the subsequent reference rate. A nonpositive window has no finite result. LG only has site bounds.
Inverse duration|For each LUCA age and assumed multiplier the required interval precedes LUCA. Add it to LUCA age to obtain the implied duplication date. Bounds cover duration. Adding the same LUCA age gives the corresponding date bounds.
Empirical context|Each row specifies lineage, study baseline, time context, molecular unit, method and reported multiplier. Reported_pm preserves the original plus/minus value. Blank uncertainties were not extracted. Comparisons are contextual.
Independent ATP sampling|The retained ATP study uses an expanded set and a catalytic partition. Support values are SH-like and ultrafast percentages or consensus support. Subunit columns are average subsequent paths.
Program and empty-row diagnostics|Original EF sensitivity results. Filters distinguish inclusion of missing tips and matched observed paths. Compare gamma settings only within the same alignment.
Descendant paths|Each record is a tip measured from its copy endpoint. Occupancy zero excludes the path. Weight is an archived alternative. The concatenated rows are diagnostic only.
Ancestral connecting edges|Raw edge and rounded midpoint from the archive. Divide the total by two at full precision before normalising. Source refers to the upstream branch file.
Public source manifest|Relative path, SHA-256, original bytes and pinned source identify every required upstream file. Excluded source files can be retrieved for verification.
Independent fits|Part numbers follow S20. LG and LG+C20 use the same alignment within each pair. Pairs, occupied and nni are filtering or local-search diagnostics. Tree is a relative path.
Comparison resampling|Randomly sampled alignment columns with replacement. Each row contains paired copy means and the pooled post value. Seeds recur across parts and are unique within each part.
New predictive evaluation|Four comparative alignments. Training and independently recomputed sums are log likelihoods. Heldout is evaluated on omitted sites only. Compare paired sums over all folds.
Anchor accessions|Curated reference anchors for EF identity. Length refers to the database protein. Digest identifies the projected sequence. S2 covers all tips.
Assignment sensitivity|EF fit excluding two candidate assignments from an earlier decoy screen. Excluded lists identifiers. Changes are measured relative to S5 LG.
Core and topology resampling|Each scenario is separate. Core sites, core blocks and the searched tree use the observed alignment. C20_to_LG is a simulation with known generating conditions. Seed indexes within scenario.
Site prediction differences|Fit on the full alignment uses negative fold. Site is one-based. Gain is the difference of two log probabilities on the same column.
Alignment agreement|MAFFT column matched by residue order. Agreement fractions refer to all observed sequences and each copy. True identifies columns meeting the named criterion.
Chronology definitions|Age is measured backwards in Ma. Ranges describe exploration. Named values identify the event or contextual reference. Delays and required rates are assumptions.""".splitlines()
inputs=['candidates','sequence_manifest','EF_structure_map','EF_structure_fits','analysis.py','EF_models2','EF_profile_CV','EF_final_cv','EF_bootstrap_expanded','EF_topology_splits','EF_iq','validated_relative_evolutionary_depth','analysis.py','analysis.py','rates','ATP_independent','EF_substitution_model_sensitivity','checked_paths.tsv.gz','pre_luca_branch_lengths','data_sources','refits','refit_boot','family_cv','accessions','EF_decoy_sensitivity','EF_additional','EF_profile_sites','EF_structure_agreement','scenarios']
units={'edge':'inter-copy length in expected substitutions/site','pooled':'mean observed descendant path in substitutions/site','R':'relative divergence E/(2P)','rho':'relative divergence E/(2P)','equalCopy':'ratio using equal copy weights','midpoint1':'copy 1 ratio at midpoint','midpoint2':'copy 2 ratio at midpoint','lower':'2.5th percentile of R','upper':'97.5th percentile of R','low':'2.5th percentile of fold','high':'97.5th percentile of fold','lowMyr':'2.5th percentile of duration','highMyr':'97.5th percentile of duration','fold':'rate multiple','post':'mean subsequent path in substitutions/site','pre_total':'whole connecting edge in substitutions/site','copy':'paralogue index','copy1':'mean subsequent path of copy 1','copy2':'mean subsequent path of copy 2','pre':'half edge in S12 and connecting edge in S26','total':'whole connecting edge','domain':'taxonomic assignment or structural domain in S3','subset':'analysis subset','seed':'random number seed','sites':'alignment columns','source':'upstream record or result path','tips':'observed sequence count','n':'observations','lnL':'natural log likelihood','training':'IQ-TREE training log likelihood','recomputed':'independent training log likelihood','heldout':'test log likelihood','lowMyr':'lower site percentile in Myr','highMyr':'upper site percentile in Myr','distance':'substitutions per site to tip','post1':'mean path in copy 1','post2':'mean path in copy 2','status':'admissibility or upstream file handling','side':'domain grouping in archival tree','originMa':'start age in Ma','lucaMa':'LUCA age in Ma','delayMyr':'delay from origin in Myr','windowMyr':'remaining interval in Myr','requiredMyr':'duration under assumed rate in Myr','duplicationMa':'conditional duplication age in Ma','assumedFold':'rate relative to descendant reference','occupancy':'fraction of occupied sites','exit':'process exit code','path':'relative input file','tip':'alignment row label','gain':'held-out log score difference in nats'}
book=Workbook(write_only=True)
def sheet(name,columns):
    ws=book.create_sheet(name)
    ws.freeze_panes='B2'
    ws.sheet_view.showGridLines=False
    for j,title in enumerate(columns,1):
        ws.column_dimensions[get_column_letter(j)].width=23 if title not in ['description','legend','source','evidence','title','method','qualification','DOI'] else 62
    cells=[]
    for h in columns:
        item=WriteOnlyCell(ws,value=h)
        item.font=Font(color='FFFFFF',bold=True)
        item.fill=PatternFill('solid',fgColor='155D70')
        cells.append(item)
    ws.append(cells)
    return ws
index=sheet('Contents',['table','title','records','source','legend'])
fields=sheet('Dictionary',['table','column','description'])
dictionary=['# Supplementary table guide','Blank cells indicate missing, inapplicable or unavailable measurements. Numeric zero is observed. S5, S13 and S14 are recalculated from 01_DATA and 03_PHYLOGENETICS. In all tables part 1–5 denotes ATP, EF, Leu, SRP and Tyr respectively. All lengths are expected substitutions per amino acid site, times in Myr or Ma, log likelihoods in nats, ratios dimensionless. Headers are identical across workbook and TSV.']
for n,(entry,src) in enumerate(zip(notes,inputs),1):
    code=f'S{n:02}'
    title,note=entry.split('|')
    path=tables/(code+'.tsv')
    d=pd.read_table(path,keep_default_na=False)
    location=src if src.endswith('.py') else '01_DATA/'+src+('' if src.endswith('.gz') else '.tsv')
    assert Path(location).is_file()
    index.append([code,title,len(d),location,note])
    dictionary.append(f'## Table {code}. {title}\n\n{note} Source {location}.')
    ws=sheet(code,d.columns)
    ws.auto_filter.ref=f'A1:{get_column_letter(d.shape[1])}{len(d)+1}'
    for col in d.columns:
        desc=units.get(col,col.replace('_',' '))
        if col=='fold' and n in [7,8,23,27]:
            desc='zero-based held-out column partition'
        if col in ['mean1','mean2','post1','post2']:
            desc='subsequent mean substitutions/site for copy '+col[-1]
        if n==3 and col in d.columns[10:]:
            desc='inclusion in the named alignment mask'
        if n in [3,28] and col.endswith('pos'):
            desc='mapped residue or column position, one-based'
        fields.append([code,col,desc])
        dictionary.append(f'- **{col}** — {desc}')
    for row in d.itertuples(index=False,name=None):
        ws.append(list(row))
book.save(root/'SUPPLEMENTARY_TABLES.xlsx')
(root/'SUPPLEMENTARY_DATA_DICTIONARY.md').write_text('\n\n'.join(dictionary)+'\n')

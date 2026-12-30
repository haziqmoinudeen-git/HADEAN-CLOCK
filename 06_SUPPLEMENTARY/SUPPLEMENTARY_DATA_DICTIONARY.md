# Supplementary table guide

Blank cells indicate missing, inapplicable or unavailable measurements. Numeric zero is observed. S5, S13 and S14 are recalculated from 01_DATA and 03_PHYLOGENETICS. In all tables part 1–5 denotes ATP, EF, Leu, SRP and Tyr respectively. All lengths are expected substitutions per amino acid site, times in Myr or Ma, log likelihoods in nats, ratios dimensionless. Headers are identical across workbook and TSV.

## Table S01. Family selection

Tier I contains all retained pairs. II adds sampling of the same event. III lacks matched, audited endpoints. Numbers never determined eligibility. Source 01_DATA/candidates.tsv.

- **pair** — pair

- **tier** — tier

- **decision** — decision

- **evidence** — evidence

## Table S02. Tip and taxon register

Each row denotes an occupied path. Copy follows suffix. Domain and side are upstream assignments. Occupancy is the fraction of sites with data. Multiple records per species are possible. Source 01_DATA/sequence_manifest.tsv.

- **family** — family

- **copy** — paralogue index

- **tip** — alignment row label

- **domain** — taxonomic assignment or structural domain in S3

- **side** — domain grouping in archival tree

- **occupancy** — fraction of occupied sites

## Table S03. Elongation factor coordinates

One-based positions on Tu and G references. Support and occupancy are fractions. Domain zero means unassigned. fnm and dar are structural match symbols. Boolean columns specify retained positions for each mask. Source 01_DATA/EF_structure_map.tsv.

- **site** — site

- **tu_pos** — mapped residue or column position, one-based

- **g_pos** — mapped residue or column position, one-based

- **tu_support** — tu support

- **g_support** — g support

- **tu_occ** — tu occ

- **g_occ** — g occ

- **domain** — taxonomic assignment or structural domain in S3

- **fnm** — fnm

- **dar** — dar

- **B_GTPase** — inclusion in the named alignment mask

- **C_core** — inclusion in the named alignment mask

- **D_confident** — inclusion in the named alignment mask

- **I_II_shared** — inclusion in the named alignment mask

- **II_only** — inclusion in the named alignment mask

- **I_core** — inclusion in the named alignment mask

- **II_core** — inclusion in the named alignment mask

- **core_complement** — inclusion in the named alignment mask

- **high_occupancy** — inclusion in the named alignment mask

- **C_terminal** — inclusion in the named alignment mask

- **through_II** — inclusion in the named alignment mask

- **drop_bin1** — inclusion in the named alignment mask

- **drop_bin2** — inclusion in the named alignment mask

- **drop_bin3** — inclusion in the named alignment mask

- **drop_bin4** — inclusion in the named alignment mask

- **drop_bin5** — inclusion in the named alignment mask

- **drop_bin6** — inclusion in the named alignment mask

## Table S04. Residue-selection sensitivity

IQ-TREE fits on distinct aligned positions. Each subset uses its own sites. Likelihoods across different filters are on different data. Source 01_DATA/EF_structure_fits.tsv.

- **subset** — analysis subset

- **model** — model

- **filter** — filter

- **tips** — observed sequence count

- **sites** — alignment columns

- **lnL** — natural log likelihood

- **pre_total** — whole connecting edge in substitutions/site

- **post** — mean subsequent path in substitutions/site

- **rho** — relative divergence E/(2P)

- **mean1** — subsequent mean substitutions/site for copy 1

- **mean2** — subsequent mean substitutions/site for copy 2

## Table S05. Divergence results

The primary archive uses original branch paths. LG is the independent fixed fit. The model column also records sensitivity arms. The means use nonempty tips with equal tip or equal copy weights. Bounds are LG site percentiles. Source analysis.py.

- **family** — family

- **model** — model

- **tips** — observed sequence count

- **edge** — inter-copy length in expected substitutions/site

- **post1** — subsequent mean substitutions/site for copy 1

- **post2** — subsequent mean substitutions/site for copy 2

- **pooled** — mean observed descendant path in substitutions/site

- **R** — relative divergence E/(2P)

- **equalCopy** — ratio using equal copy weights

- **midpoint1** — copy 1 ratio at midpoint

- **midpoint2** — copy 2 ratio at midpoint

- **source** — upstream record or result path

- **lower** — 2.5th percentile of R

- **upper** — 97.5th percentile of R

## Table S06. EF models and optimisation

Full alignment. Alpha is the gamma shape. Discordance counts the smallest number of label changes needed for a split. WAG and alternative searches are diagnostic. Source 01_DATA/EF_models2.tsv.

- **fit** — fit

- **lnL** — natural log likelihood

- **alpha** — alpha

- **edge** — inter-copy length in expected substitutions/site

- **post** — mean subsequent path in substitutions/site

- **rho** — relative divergence E/(2P)

- **copy1** — mean subsequent path of copy 1

- **copy2** — mean subsequent path of copy 2

- **copy_diff** — copy diff

- **AE1_diff** — AE1 diff

- **B1_diff** — B1 diff

- **AE2_diff** — AE2 diff

- **B2_diff** — B2 diff

## Table S07. EF fold scores

Full fits use fold −1. Training parameters are re-evaluated by pruning. Identity columns give expected same-state probabilities at the indicated hundredths of a substitution and the long-distance limit. Source 01_DATA/EF_profile_CV.tsv.

- **fit** — fit

- **fold** — zero-based held-out column partition

- **test_n** — test n

- **IQ_train** — IQ train

- **recomputed_train** — recomputed train

- **test_lnL** — test lnL

- **identity169** — identity169

- **identity268** — identity268

- **identity_limit** — identity limit

## Table S08. EF richer mixtures

C is component count. Gain is relative to C20 on the same fold. Wins count positive site contrasts. Fold sizes come from S7. Source 01_DATA/EF_final_cv.tsv.

- **C** — C

- **fold** — zero-based held-out column partition

- **train** — train

- **recomputed** — independent training log likelihood

- **test** — test

- **gain_over_C20** — gain over C20

- **wins** — wins

## Table S09. EF site draws

Each seed identifies a complete paired fit. Keep its connecting edge and its descendant average together. Percentiles assume fixed topology and LG. Source 01_DATA/EF_bootstrap_expanded.tsv.

- **seed** — random number seed

- **pre_total** — whole connecting edge in substitutions/site

- **post** — mean subsequent path in substitutions/site

- **rho** — relative divergence E/(2P)

- **mean1** — subsequent mean substitutions/site for copy 1

- **mean2** — subsequent mean substitutions/site for copy 2

## Table S10. EF partition support

AE includes archaeal and eukaryotic lineages, B includes the bacterial side. Support is SH-like aLRT percent where recorded. Lengths belong to the corresponding split. Source 01_DATA/EF_topology_splits.tsv.

- **fit** — fit

- **target** — target

- **discordant** — discordant

- **support** — support

- **length** — length

- **mismatches** — mismatches

## Table S11. EF sampling checks

Paired retains both copies per taxon. Shared80 requires 80 percent occupancy per copy. Likelihoods across distinct arrays are not directly comparable. Source 01_DATA/EF_iq.tsv.

- **model** — model

- **filter** — filter

- **tips** — observed sequence count

- **sites** — alignment columns

- **lnL** — natural log likelihood

- **pre_total** — whole connecting edge in substitutions/site

- **post** — mean subsequent path in substitutions/site

- **rho** — relative divergence E/(2P)

- **mean1** — subsequent mean substitutions/site for copy 1

- **mean2** — subsequent mean substitutions/site for copy 2

## Table S12. Archive weighting audit

Observed uses occupied paths, pooled gives every tip equal weight, copies gives both copies equal weight. All and half_sites change occupancy. Other weighting choices are retained as archived sensitivities. Source 01_DATA/validated_relative_evolutionary_depth.tsv.

- **family** — family

- **subset** — analysis subset

- **n** — observations

- **stat** — stat

- **total** — whole connecting edge

- **pre** — half edge in S12 and connecting edge in S26

- **post** — mean subsequent path in substitutions/site

- **rho** — relative divergence E/(2P)

## Table S13. Conditional acceleration

Ages are Ma before present. Delay and window are Myr. Fold is minimal compression of the subsequent reference rate. A nonpositive window has no finite result. LG only has site bounds. Source analysis.py.

- **family** — family

- **model** — model

- **originMa** — start age in Ma

- **lucaMa** — LUCA age in Ma

- **delayMyr** — delay from origin in Myr

- **windowMyr** — remaining interval in Myr

- **status** — admissibility or upstream file handling

- **fold** — rate multiple

- **low** — 2.5th percentile of fold

- **high** — 97.5th percentile of fold

## Table S14. Inverse duration

For each LUCA age and assumed multiplier the required interval precedes LUCA. Add it to LUCA age to obtain the implied duplication date. Bounds cover duration. Adding the same LUCA age gives the corresponding date bounds. Source analysis.py.

- **family** — family

- **model** — model

- **lucaMa** — LUCA age in Ma

- **assumedFold** — rate relative to descendant reference

- **requiredMyr** — duration under assumed rate in Myr

- **duplicationMa** — conditional duplication age in Ma

- **lowMyr** — lower site percentile in Myr

- **highMyr** — upper site percentile in Myr

## Table S15. Empirical context

Each row specifies lineage, study baseline, time context, molecular unit, method and reported multiplier. Reported_pm preserves the original plus/minus value. Blank uncertainties were not extracted. Comparisons are contextual. Source 01_DATA/rates.tsv.

- **study** — study

- **year** — year

- **lineage** — lineage

- **quantity** — quantity

- **baseline** — baseline

- **fold** — rate multiple

- **reported_pm** — reported pm

- **interval** — interval

- **method** — method

- **DOI** — DOI

- **comparison** — comparison

- **qualification** — qualification

## Table S16. Independent ATP sampling

The retained ATP study uses an expanded set and a catalytic partition. Support values are SH-like and ultrafast percentages or consensus support. Subunit columns are average subsequent paths. Source 01_DATA/ATP_independent.tsv.

- **tree** — tree

- **n** — observations

- **edge** — inter-copy length in expected substitutions/site

- **support** — support

- **post** — mean subsequent path in substitutions/site

- **rho** — relative divergence E/(2P)

- **F1_beta** — F1 beta

- **V1_alpha** — V1 alpha

- **V1_beta** — V1 beta

- **F1_alpha** — F1 alpha

## Table S17. Program and empty-row diagnostics

Original EF sensitivity results. Filters distinguish inclusion of missing tips and matched observed paths. Compare gamma settings only within the same alignment. Source 01_DATA/EF_substitution_model_sensitivity.tsv.

- **model** — model

- **filter** — filter

- **tips** — observed sequence count

- **sites** — alignment columns

- **lnL** — natural log likelihood

- **pre_total** — whole connecting edge in substitutions/site

- **post** — mean subsequent path in substitutions/site

- **rho** — relative divergence E/(2P)

- **mean1** — subsequent mean substitutions/site for copy 1

- **mean2** — subsequent mean substitutions/site for copy 2

- **program** — program

## Table S18. Descendant paths

Each record is a tip measured from its copy endpoint. Occupancy zero excludes the path. Weight is an archived alternative. The concatenated rows are diagnostic only. Source 01_DATA/checked_paths.tsv.gz.

- **family** — family

- **copy** — paralogue index

- **tip** — alignment row label

- **domain** — taxonomic assignment or structural domain in S3

- **side** — domain grouping in archival tree

- **distance** — substitutions per site to tip

- **weight** — weight

- **occupancy** — fraction of occupied sites

## Table S19. Ancestral connecting edges

Raw edge and rounded midpoint from the archive. Divide the total by two at full precision before normalising. Source refers to the upstream branch file. Source 01_DATA/pre_luca_branch_lengths.tsv.

- **family** — family

- **source** — upstream record or result path

- **d_pre_total_subs_per_site** — d pre total subs per site

- **d_pre_mean_subs_per_site** — d pre mean subs per site

- **root_position_note** — root position note

## Table S20. Public source manifest

Relative path, SHA-256, original bytes and pinned source identify every required upstream file. Excluded source files can be retrieved for verification. Source 01_DATA/data_sources.tsv.

- **path** — relative input file

- **sha256** — sha256

- **bytes** — bytes

- **source** — upstream record or result path

- **status** — admissibility or upstream file handling

## Table S21. Independent fits

Part numbers follow S20. LG and LG+C20 use the same alignment within each pair. Pairs, occupied and nni are filtering or local-search diagnostics. Tree is a relative path. Source 01_DATA/refits.tsv.

- **part** — part

- **arm** — arm

- **tips** — observed sequence count

- **sites** — alignment columns

- **lnL** — natural log likelihood

- **edge** — inter-copy length in expected substitutions/site

- **mean1** — subsequent mean substitutions/site for copy 1

- **mean2** — subsequent mean substitutions/site for copy 2

- **pooled** — mean observed descendant path in substitutions/site

- **R** — relative divergence E/(2P)

- **tree** — tree

## Table S22. Comparison resampling

Randomly sampled alignment columns with replacement. Each row contains paired copy means and the pooled post value. Seeds recur across parts and are unique within each part. Source 01_DATA/refit_boot.tsv.

- **part** — part

- **seed** — random number seed

- **edge** — inter-copy length in expected substitutions/site

- **copy1** — mean subsequent path of copy 1

- **copy2** — mean subsequent path of copy 2

- **pooled** — mean observed descendant path in substitutions/site

- **R** — relative divergence E/(2P)

## Table S23. New predictive evaluation

Four comparative alignments. Training and independently recomputed sums are log likelihoods. Heldout is evaluated on omitted sites only. Compare paired sums over all folds. Source 01_DATA/family_cv.tsv.

- **part** — part

- **model** — model

- **fold** — zero-based held-out column partition

- **sites** — alignment columns

- **training** — IQ-TREE training log likelihood

- **recomputed** — independent training log likelihood

- **heldout** — test log likelihood

## Table S24. Anchor accessions

Curated reference anchors for EF identity. Length refers to the database protein. Digest identifies the projected sequence. S2 covers all tips. Source 01_DATA/accessions.tsv.

- **accession** — accession

- **anchor** — anchor

- **source** — upstream record or result path

- **length** — length

- **projected_sha256** — projected sha256

## Table S25. Assignment sensitivity

EF fit excluding two candidate assignments from an earlier decoy screen. Excluded lists identifiers. Changes are measured relative to S5 LG. Source 01_DATA/EF_decoy_sensitivity.tsv.

- **excluded** — excluded

- **n** — observations

- **edge** — inter-copy length in expected substitutions/site

- **post** — mean subsequent path in substitutions/site

- **rho** — relative divergence E/(2P)

- **mean1** — subsequent mean substitutions/site for copy 1

- **mean2** — subsequent mean substitutions/site for copy 2

## Table S26. Core and topology resampling

Each scenario is separate. Core sites, core blocks and the searched tree use the observed alignment. C20_to_LG is a simulation with known generating conditions. Seed indexes within scenario. Source 01_DATA/EF_additional.tsv.

- **scenario** — scenario

- **seed** — random number seed

- **pre** — half edge in S12 and connecting edge in S26

- **post** — mean subsequent path in substitutions/site

- **rho** — relative divergence E/(2P)

## Table S27. Site prediction differences

Fit on the full alignment uses negative fold. Site is one-based. Gain is the difference of two log probabilities on the same column. Source 01_DATA/EF_profile_sites.tsv.

- **fold** — zero-based held-out column partition

- **site** — site

- **LG** — LG

- **C20** — C20

- **gain** — held-out log score difference in nats

## Table S28. Alignment agreement

MAFFT column matched by residue order. Agreement fractions refer to all observed sequences and each copy. True identifies columns meeting the named criterion. Source 01_DATA/EF_structure_agreement.tsv.

- **site** — site

- **tu_pos** — mapped residue or column position, one-based

- **g_pos** — mapped residue or column position, one-based

- **mafft_pos** — mapped residue or column position, one-based

- **agreement** — agreement

- **agree1** — agree1

- **agree2** — agree2

- **agreement90** — agreement90

- **C_core** — C core

## Table S29. Chronology definitions

Age is measured backwards in Ma. Ranges describe exploration. Named values identify the event or contextual reference. Delays and required rates are assumptions. Source 01_DATA/scenarios.tsv.

- **ageMa** — ageMa

- **role** — role

- **meaning** — meaning

- **source** — upstream record or result path

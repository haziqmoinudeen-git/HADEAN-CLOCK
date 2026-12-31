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

- **site** — column in original alignment (numbered from one)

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

- **lnL** — training natural log likelihood, with all columns for a full fit

- **pre_total** — whole connecting edge in substitutions/site

- **post** — mean subsequent path in substitutions/site

- **rho** — relative divergence E/(2P)

- **mean1** — subsequent mean substitutions/site for copy 1

- **mean2** — subsequent mean substitutions/site for copy 2

## Table S05. Divergence results

All 25 matched trees plus retained archival and perturbation fits. Primary marks one fit per protein system. Site limits refer to the matching model in S36. Midpoint conventions apply only to copy-specific numerator examples. Source analysis.py.

- **family** — family

- **model** — model

- **tips** — observed sequence count

- **edge** — inter-copy length in expected substitutions/site

- **post1** — subsequent mean substitutions/site for copy 1

- **post2** — subsequent mean substitutions/site for copy 2

- **pooled** — observed tip-weighted mean descendant distance, substitutions/site

- **R** — half edge divided by observed mean post path, dimensionless

- **equalCopy** — R with equal copy reference weights

- **midpoint1** — copy 1 ratio at midpoint

- **midpoint2** — copy 2 ratio at midpoint

- **source** — origin path, source identifier or public registry link

- **lower** — conditional lower quantile at 0.025

- **upper** — conditional upper quantile at 0.975

- **primary** — selected maximum held-out fit after applying the 0.01 nat per column tie rule

- **comparison** — comparison

- **interval** — interval

- **ancestral** — ancestral

## Table S06. EF models and optimisation

Full alignment. Alpha is the gamma shape. Discordance counts the smallest number of label changes needed for a split. WAG and alternative searches are diagnostic. Source 01_DATA/EF_models2.tsv.

- **fit** — fit

- **lnL** — training natural log likelihood, with all columns for a full fit

- **alpha** — shape for the four equal-probability gamma classes

- **edge** — inter-copy length in expected substitutions/site

- **post** — mean subsequent path in substitutions/site

- **rho** — relative divergence E/(2P)

- **copy1** — copy 1 subsequent mean path

- **copy2** — copy 2 subsequent mean path

- **copy_diff** — copy diff

- **AE1_diff** — AE1 diff

- **B1_diff** — B1 diff

- **AE2_diff** — AE2 diff

- **B2_diff** — B2 diff

## Table S07. EF fold scores

Full fits use fold −1. Training parameters are re-evaluated by pruning. Identity columns give expected same-state probabilities at the indicated hundredths of a substitution and the long-distance limit. Source 01_DATA/EF_profile_CV.tsv.

- **fit** — fit

- **fold** — held-out partition 0–2. Minus one marks the full data.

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

- **fold** — held-out partition 0–2. Minus one marks the full data.

- **train** — training log likelihood in natural units

- **recomputed** — independent training log likelihood

- **test** — held-out natural log score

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

- **lnL** — training natural log likelihood, with all columns for a full fit

- **pre_total** — whole connecting edge in substitutions/site

- **post** — mean subsequent path in substitutions/site

- **rho** — relative divergence E/(2P)

- **mean1** — subsequent mean substitutions/site for copy 1

- **mean2** — subsequent mean substitutions/site for copy 2

## Table S12. Archive weighting audit

Observed uses occupied paths, pooled gives every tip equal weight, copies gives both copies equal weight. All and half_sites change occupancy. Other weighting choices are retained as archived sensitivities. Source 01_DATA/validated_relative_evolutionary_depth.tsv.

- **family** — family

- **subset** — analysis subset

- **n** — record or paired resample count

- **stat** — stat

- **total** — whole connecting edge

- **pre** — half edge in S12 and connecting edge in S26

- **post** — mean subsequent path in substitutions/site

- **rho** — relative divergence E/(2P)

## Table S13. Conditional acceleration

Ages are Ma before present. Delay and window are Myr. Fold is minimal compression of the subsequent reference rate. A nonpositive window has no finite result. LG only has site bounds. Selected rows have primary=True. Model labels omit LG+ in this grid. The same paired draw of R supplies both endpoints of a scenario, with copy ratios in S35. Blank intervals identify archive and alternative path diagnostics. Source analysis.py.

- **family** — family

- **model** — model

- **primary** — selected maximum held-out fit after applying the 0.01 nat per column tie rule

- **interval** — interval

- **R** — half edge divided by observed mean post path, dimensionless

- **lower** — conditional lower quantile at 0.025

- **upper** — conditional upper quantile at 0.975

- **originMa** — starting age in Ma before present

- **lucaMa** — LUCA age in Ma

- **delayMyr** — assumed delay before duplication, Myr

- **windowMyr** — chronologically available time in millions of years

- **status** — admissibility or upstream file handling

- **fold** — dimensionless rate requirement or measured rate ratio

- **low** — 2.5th percentile of fold

- **high** — 97.5th percentile of fold

## Table S14. Inverse duration

For each LUCA age and assumed multiplier the required interval precedes LUCA. Add it to LUCA age to obtain the implied duplication date. Bounds cover duration. Adding the same LUCA age gives the corresponding date bounds. Selected rows have primary=True. Model labels omit LG+ in this grid. The same paired draw of R supplies both endpoints of a scenario, with copy ratios in S35. Blank intervals identify archive and alternative path diagnostics. Source analysis.py.

- **family** — family

- **model** — model

- **primary** — selected maximum held-out fit after applying the 0.01 nat per column tie rule

- **interval** — interval

- **R** — half edge divided by observed mean post path, dimensionless

- **lower** — conditional lower quantile at 0.025

- **upper** — conditional upper quantile at 0.975

- **lucaMa** — LUCA age in Ma

- **assumedFold** — mean acceleration relative to the subsequent reference

- **requiredMyr** — minimum daughter duration at the chosen multiplier, Myr

- **lowMyr** — lower site percentile in Myr

- **highMyr** — upper site percentile in Myr

- **duplicationMa** — conditional duplication age in Ma

- **lowAgeMa** — younger conditional duplication age, Ma

- **highAgeMa** — older conditional duplication age, Ma

- **preEarth** — point duplication age older than the 4540 Ma reference

## Table S15. Empirical context

Study-specific realised amino acid or molecular rates. Fold is a ratio to the named comparison. Upper closes a reported or calculated range. For a greater-than record fold is a published lower threshold; raw_contrast is division of the rounded published rates. Source reports and calculation types are distinguished. Source 01_DATA/rates.tsv.

- **study** — study

- **year** — year

- **lineage** — lineage

- **quantity** — quantity

- **baseline** — baseline

- **fold** — dimensionless rate requirement or measured rate ratio

- **reported_pm** — reported plus or minus value

- **interval** — interval

- **method** — method

- **DOI** — DOI

- **comparison** — comparison

- **qualification** — qualification

- **unit** — unit

- **how_uncertain** — how uncertain

- **source_detail** — source detail

- **bound** — bound

- **evidence** — evidence

- **upper** — high end of the rate comparison where a span is given

- **raw_contrast** — raw contrast

## Table S16. Independent ATP sampling

The retained ATP study uses an expanded set and a catalytic partition. Support values are SH-like and ultrafast percentages or consensus support. Subunit columns are average subsequent paths. Source 01_DATA/ATP_independent.tsv.

- **tree** — tree

- **n** — record or paired resample count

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

- **lnL** — training natural log likelihood, with all columns for a full fit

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

- **source** — origin path, source identifier or public registry link

- **d_pre_total_subs_per_site** — d pre total subs per site

- **d_pre_mean_subs_per_site** — d pre mean subs per site

- **root_position_note** — root position note

## Table S20. Public source manifest

Relative path, SHA-256, original bytes and pinned source identify every required upstream file. Excluded source files can be retrieved for verification. Source 01_DATA/data_sources.tsv.

- **path** — relative input file

- **sha256** — sha256

- **bytes** — bytes

- **source** — origin path, source identifier or public registry link

- **status** — admissibility or upstream file handling

## Table S21. Independent fits

Part numbers follow S20. LG and LG+C20 use the same alignment within each pair. Pairs, occupied and nni are filtering or local-search diagnostics. Tree is a relative path. Source 01_DATA/refits.tsv.

- **part** — protein index in the pinned part order

- **arm** — arm

- **tips** — observed sequence count

- **sites** — alignment columns

- **lnL** — training natural log likelihood, with all columns for a full fit

- **edge** — inter-copy length in expected substitutions/site

- **mean1** — subsequent mean substitutions/site for copy 1

- **mean2** — subsequent mean substitutions/site for copy 2

- **pooled** — observed tip-weighted mean descendant distance, substitutions/site

- **R** — half edge divided by observed mean post path, dimensionless

- **tree** — tree

## Table S22. Comparison resampling

Randomly sampled alignment columns with replacement. Each row contains paired copy means and the pooled post value. Seeds recur across parts and are unique within each part. Source 01_DATA/refit_boot.tsv.

- **part** — protein index in the pinned part order

- **seed** — random number seed

- **edge** — inter-copy length in expected substitutions/site

- **copy1** — copy 1 subsequent mean path

- **copy2** — copy 2 subsequent mean path

- **pooled** — observed tip-weighted mean descendant distance, substitutions/site

- **R** — half edge divided by observed mean post path, dimensionless

## Table S23. New predictive evaluation

Four comparative alignments. Training and independently recomputed sums are log likelihoods. Heldout is evaluated on omitted sites only. Compare paired sums over all folds. Source 01_DATA/family_cv.tsv.

- **part** — protein index in the pinned part order

- **model** — model

- **fold** — held-out partition 0–2. Minus one marks the full data.

- **sites** — alignment columns

- **training** — IQ-TREE training log likelihood

- **recomputed** — independent training log likelihood

- **heldout** — summed test log likelihood in natural log units

## Table S24. Anchor accessions

Curated reference anchors for EF identity. Length refers to the database protein. Digest identifies the projected sequence. S2 covers all tips. Source 01_DATA/accessions.tsv.

- **accession** — accession

- **anchor** — anchor

- **source** — origin path, source identifier or public registry link

- **length** — length

- **projected_sha256** — projected sha256

## Table S25. Assignment sensitivity

EF fit excluding two candidate assignments from an earlier decoy screen. Excluded lists identifiers. Changes are measured relative to S5 LG. Source 01_DATA/EF_decoy_sensitivity.tsv.

- **excluded** — excluded

- **n** — record or paired resample count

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

- **fold** — held-out partition 0–2. Minus one marks the full data.

- **site** — column in original alignment (numbered from one)

- **LG** — LG

- **C20** — C20

- **gain** — held-out log score difference in nats

## Table S28. Alignment agreement

MAFFT column matched by residue order. Agreement fractions refer to all observed sequences and each copy. True identifies columns meeting the named criterion. Source 01_DATA/EF_structure_agreement.tsv.

- **site** — column in original alignment (numbered from one)

- **tu_pos** — mapped residue or column position, one-based

- **g_pos** — mapped residue or column position, one-based

- **mafft_pos** — mapped residue or column position, one-based

- **agreement** — agreement

- **agree1** — agree1

- **agree2** — agree2

- **agreement90** — agreement90

- **C_core** — C core

## Table S29. Chronology definitions

Starting and LUCA ages in Ma and their roles. 4330 Ma is illustrative. 4360 Ma is an RNA hypothesis. 4540 Ma is an Earth reference. Hypothetical ages have no assigned probability. Source 01_DATA/scenarios.tsv.

- **ageMa** — ageMa

- **role** — training/test role in S30, age type in S29

- **meaning** — meaning

- **source** — origin path, source identifier or public registry link

## Table S30. Design columns

Three roles per alignment position, with positions numbered from one and folds numbered from zero. Test sites are omitted before estimating all continuous parameters. Each family has one common partition. Source comparison_tables.py.

- **part** — protein index in the pinned part order

- **family** — family

- **fold** — held-out partition 0–2. Minus one marks the full data.

- **column** — column

- **role** — training/test role in S30, age type in S29

## Table S31. Site predictive log scores

One row per test column and model in natural log units. gainLG subtracts the score on the identical column under LG. Columns are in original untrimmed row order. Source comparison_tables.py.

- **part** — protein index in the pinned part order

- **family** — family

- **model** — model

- **fold** — held-out partition 0–2. Minus one marks the full data.

- **site** — column in original alignment (numbered from one)

- **log_score** — natural log likelihood of one omitted column

- **gainLG** — log predictive advantage over LG, nats

## Table S32. Predictive log scores by partition

Training records for 75 fits. Alpha, weight vectors and residue frequencies are specific to the listed training file. Test is the held-out log likelihood in nats. Per_site divides the contrast by the held-out count. Hashes correspond to S34. Source comparison_tables.py.

- **part** — protein index in the pinned part order

- **family** — family

- **model** — model

- **fold** — held-out partition 0–2. Minus one marks the full data.

- **spec** — spec

- **seed** — random number seed

- **trainingN** — number of columns used for estimation

- **testN** — number of withheld columns, summed across tests in S33

- **alpha** — shape for the four equal-probability gamma classes

- **weights** — ordered mixture weights as comma-separated decimals; first is empirical

- **frequencies** — empirical amino acid composition in PAML order

- **edge** — inter-copy length in expected substitutions/site

- **post1** — subsequent mean substitutions/site for copy 1

- **post2** — subsequent mean substitutions/site for copy 2

- **pooled** — observed tip-weighted mean descendant distance, substitutions/site

- **R** — half edge divided by observed mean post path, dimensionless

- **lnL** — training natural log likelihood, with all columns for a full fit

- **alignment** — alignment

- **topology** — topology

- **training_hash** — training hash

- **tree_hash** — tree hash

- **report_hash** — report hash

- **version** — version

- **cpu_s** — measured processor seconds

- **command** — command

- **status** — admissibility or upstream file handling

- **tree** — tree

- **stored_hash** — stored hash

- **training_check** — training check

- **test** — held-out natural log score

- **training_error** — training error

- **gainLG** — log predictive advantage over LG, nats

- **per_site** — per site

## Table S33. Model comparison and selection

One row per complete fit. LnL is the full fit objective and test sums the three held-out totals. WithinMax is the shortfall in nats. Choose the smallest complexity within 0.01 nat per column of the best. Contrast the selected model to its closest competitor using the three shared folds. S34 holds original reports at the resolution available. Source comparison_tables.py.

- **part** — protein index in the pinned part order

- **family** — family

- **model** — model

- **fold** — held-out partition 0–2. Minus one marks the full data.

- **spec** — spec

- **seed** — random number seed

- **trainingN** — number of columns used for estimation

- **alpha** — shape for the four equal-probability gamma classes

- **weights** — ordered mixture weights as comma-separated decimals; first is empirical

- **frequencies** — empirical amino acid composition in PAML order

- **edge** — inter-copy length in expected substitutions/site

- **post1** — subsequent mean substitutions/site for copy 1

- **post2** — subsequent mean substitutions/site for copy 2

- **pooled** — observed tip-weighted mean descendant distance, substitutions/site

- **R** — half edge divided by observed mean post path, dimensionless

- **lnL** — training natural log likelihood, with all columns for a full fit

- **alignment** — alignment

- **topology** — topology

- **training_hash** — training hash

- **tree_hash** — tree hash

- **report_hash** — report hash

- **version** — version

- **cpu_s** — measured processor seconds

- **command** — command

- **status** — admissibility or upstream file handling

- **tree** — tree

- **stored_hash** — stored hash

- **test** — held-out natural log score

- **testN** — number of withheld columns, summed across tests in S33

- **gainLG** — log predictive advantage over LG, nats

- **gainPerSite** — predictive gain in nats per site

- **deltaR_pp** — selected profile change from LG, percentage points

- **equalCopy** — R with equal copy reference weights

- **withinMax** — withinMax

- **chosen** — chosen

- **largestScore** — largestScore

- **justification** — justification

- **positive_folds** — number of held-out partitions scoring above paired LG

- **selected_vs_alternative** — selected vs alternative

- **selected_fold_wins** — selected fold wins

- **selected_gain_vs_alternative** — selected gain vs alternative

## Table S34. Parameter ledger

Entries for 25 full and 75 training optimisations. A full fit has fold −1. The weights field is in empirical-first order. Frequencies follow ARNDCQEGHILKMFPSTWYV. Alignment, training, fixed tree, reported tree and output SHA-256 digests identify immutable versions. The stored Newick digest belongs to the retained equivalent. Use S49 for exact profile interpretation. Source 01_DATA/profile_panel.tsv.

- **part** — protein index in the pinned part order

- **family** — family

- **model** — model

- **fold** — held-out partition 0–2. Minus one marks the full data.

- **spec** — spec

- **seed** — random number seed

- **trainingN** — number of columns used for estimation

- **testN** — number of withheld columns, summed across tests in S33

- **alpha** — shape for the four equal-probability gamma classes

- **weights** — ordered mixture weights as comma-separated decimals; first is empirical

- **frequencies** — empirical amino acid composition in PAML order

- **edge** — inter-copy length in expected substitutions/site

- **post1** — subsequent mean substitutions/site for copy 1

- **post2** — subsequent mean substitutions/site for copy 2

- **pooled** — observed tip-weighted mean descendant distance, substitutions/site

- **R** — half edge divided by observed mean post path, dimensionless

- **lnL** — training natural log likelihood, with all columns for a full fit

- **alignment** — alignment

- **topology** — topology

- **training_hash** — training hash

- **tree_hash** — tree hash

- **report_hash** — report hash

- **version** — version

- **cpu_s** — measured processor seconds

- **command** — command

- **status** — admissibility or upstream file handling

- **tree** — tree

- **stored_hash** — stored hash

- **training_check** — training check

- **test** — held-out natural log score

- **gamma_categories** — gamma categories

- **exchangeabilities** — exchangeabilities

- **weights_sum** — weights sum

- **nonzero_components** — nonzero components

- **review** — review

- **branch_rule** — per training set reoptimisation of lengths

- **conditional** — conditional

- **site_roles** — site roles

- **heldout** — summed test log likelihood in natural log units

- **weights_precision** — weights precision

## Table S35. Resampled site fits

Column multiplicities are reconstructed from seed within a family. The two free lengths are represented by the edge and a shared post multiplier. Recalculate R before pooling by seed. Model key points to S34 with fold −1. Success records convergence. Boundary marks the edge ceiling, floor or scale endpoint. Rows from different profiles share sites within a pair. Source 01_DATA/profile_draws.tsv.gz.

- **part** — protein index in the pinned part order

- **model** — model

- **seed** — random number seed

- **edge** — inter-copy length in expected substitutions/site

- **copy1** — copy 1 subsequent mean path

- **copy2** — copy 2 subsequent mean path

- **pooled** — observed tip-weighted mean descendant distance, substitutions/site

- **R** — half edge divided by observed mean post path, dimensionless

- **multiplier** — common scale on all later branches

- **lnL** — training natural log likelihood, with all columns for a full fit

- **success** — convergence indicator

- **boundary** — boundary

- **alpha** — shape for the four equal-probability gamma classes

- **family** — family

- **key** — key

## Table S36. Profile-specific sampling ranges

Point, interquartile diagnostics and central percentiles of paired R. N counts converged fits. OnFloor, onCeiling and scaleLimit count fits meeting bounds. DeltaR_pp is percentage points from fixed LG. All bounds are conditional on the nuisance parameters and post shape in S34. No chronology inputs are used. Source atlas.py.

- **part** — protein index in the pinned part order

- **family** — family

- **model** — model

- **primary** — selected maximum held-out fit after applying the 0.01 nat per column tie rule

- **n** — record or paired resample count

- **R** — half edge divided by observed mean post path, dimensionless

- **lower** — conditional lower quantile at 0.025

- **median** — median

- **upper** — conditional upper quantile at 0.975

- **sd** — sd

- **onFloor** — onFloor

- **onCeiling** — onCeiling

- **scaleLimit** — scaleLimit

- **deltaR_pp** — selected profile change from LG, percentage points

- **gainLG** — log predictive advantage over LG, nats

- **gainPerSite** — predictive gain in nats per site

- **equalCopy** — R with equal copy reference weights

## Table S37. Convergence by cumulative count

n is the number of fixed-seed paired draws included so far. Percentiles are NumPy or pandas linear interpolations. Repeated rows share a growing prefix. Compare the earliest and final estimates to diagnose Monte Carlo sensitivity. Source atlas.py.

- **part** — protein index in the pinned part order

- **family** — family

- **model** — model

- **n** — record or paired resample count

- **lower** — conditional lower quantile at 0.025

- **median** — median

- **upper** — conditional upper quantile at 0.975

- **at_limit** — at limit

- **sd** — sd

## Table S38. Grid and likelihood audit

The leave-in scale and edge come from an unweighted conditional optimisation compared with the original fit. Difference is in nats relative to the report. grid_points is the number of log-scale nodes. The unrounded tree fit supplies the primary point. Source 01_DATA/conditional_audit.tsv.

- **family** — family

- **model** — model

- **width** — width

- **alpha** — shape for the four equal-probability gamma classes

- **tree** — tree

- **deviation** — deviation

- **reference_edge** — reference edge

- **original_edge** — original edge

- **reference_scale** — reference scale

- **grid_points** — number of log multiplier grid values

## Table S39. Paired unrestricted EF pilot

Twenty site-index draws with the same seeds as the main EF C60 draws. Fields ending in restricted describe two free lengths. Other parameters come from an IQ-TREE reoptimisation. Gap equals unrestricted R minus paired restricted R. Wall cost is in seconds. The pilot measures method differences. Source 01_DATA/EF_C60_pilot.tsv.

- **seed** — random number seed

- **edge** — inter-copy length in expected substitutions/site

- **copy1** — copy 1 subsequent mean path

- **copy2** — copy 2 subsequent mean path

- **pooled** — observed tip-weighted mean descendant distance, substitutions/site

- **R** — half edge divided by observed mean post path, dimensionless

- **lnL** — training natural log likelihood, with all columns for a full fit

- **alpha** — shape for the four equal-probability gamma classes

- **weights** — ordered mixture weights as comma-separated decimals; first is empirical

- **frequencies** — empirical amino acid composition in PAML order

- **sample_hash** — sample hash

- **tree_hash** — tree hash

- **cpu_s** — measured processor seconds

- **status** — admissibility or upstream file handling

- **part** — protein index in the pinned part order

- **model** — model

- **edge_restricted** — edge restricted

- **copy1_restricted** — copy 1 conditional mean descendant length

- **copy2_restricted** — copy 2 conditional mean descendant length

- **pooled_restricted** — pooled restricted

- **R_restricted** — conditional two-parameter estimate for the same draw

- **multiplier** — common scale on all later branches

- **lnL_restricted** — lnL restricted

- **success** — convergence indicator

- **boundary** — boundary

- **alpha_restricted** — fixed original gamma shape in the matched site fit

- **family** — family

- **key** — key

- **gap** — gap

## Table S40. Independent interpolation audit

For each percentile-near seed, estimated is the spline log score and direct is the separately pruned score at those two lengths. Error is direct minus interpolated in nats. The checks use six fits including the common Tyr C60 alternative. Source 01_DATA/draw_checks.tsv.

- **part** — protein index in the pinned part order

- **model** — model

- **seed** — random number seed

- **quantile** — quantile

- **estimated** — estimated

- **direct** — direct

- **error_nats** — error nats

## Table S41. Excluded comparisons

Exclusions with reasons and original source. Different molecular units or distinct cellular compartments disqualify each from the headline reference set. Values are retained solely for auditing. Source 01_DATA/excluded_rate_records.tsv.

- **study** — study

- **year** — year

- **lineage** — lineage

- **quantity** — quantity

- **baseline** — baseline

- **fold** — dimensionless rate requirement or measured rate ratio

- **reported_pm** — reported plus or minus value

- **interval** — interval

- **method** — method

- **DOI** — DOI

- **comparison** — comparison

- **qualification** — qualification

- **unit** — unit

- **how_uncertain** — how uncertain

- **source_detail** — source detail

- **bound** — bound

- **evidence** — evidence

- **upper** — high end of the rate comparison where a span is given

- **raw_contrast** — raw contrast

## Table S42. LG replay and two-length comparisons

The historical branch-refitted interval and the conditional LG interval come from different sampling estimators. Compare only within the family and LG fit. Site counts differ. The reference interval uses the original paired observations. Source panel_outputs.py.

- **part** — protein index in the pinned part order

- **family** — family

- **historical_reps** — historical reps

- **LG** — LG

- **branchLow** — branchLow

- **branchHigh** — branchHigh

- **conditionalLow** — conditionalLow

- **conditionalHigh** — conditionalHigh

## Table S43. Family-specific consequences

Primary fits in descending order. Old refers to the former richest comparison, C20 for comparative pairs and C60 in EF. LG and C60 are matched-model ratios. Rates use a common start at 4330 Ma, LUCA at 4200 Ma and delays shown in Myr. Rank one is largest. Age fields are Ma before present. Source panel_outputs.py.

- **part** — protein index in the pinned part order

- **family** — family

- **model** — model

- **primary** — selected maximum held-out fit after applying the 0.01 nat per column tie rule

- **n** — record or paired resample count

- **R** — half edge divided by observed mean post path, dimensionless

- **lower** — conditional lower quantile at 0.025

- **median** — median

- **upper** — conditional upper quantile at 0.975

- **sd** — sd

- **onFloor** — onFloor

- **onCeiling** — onCeiling

- **scaleLimit** — scaleLimit

- **deltaR_pp** — selected profile change from LG, percentage points

- **gainLG** — log predictive advantage over LG, nats

- **gainPerSite** — predictive gain in nats per site

- **equalCopy** — R with equal copy reference weights

- **old** — old

- **oldR** — oldR

- **LG** — LG

- **C60** — C60

- **oldRate** — oldRate

- **newRate** — newRate

- **delay50** — delay50

- **delay100** — delay100

- **age10** — age10

- **age50** — age50

- **primaryRank** — primaryRank

- **commonRank** — commonRank

## Table S44. Ancestral split checks

Number of tips expected to move to recover each labelled partition, minimised over either orientation of a tree edge. Zero means exact correspondence. The panel fixes these splits. The free EF recovery is in S10. Source panel_outputs.py.

- **part** — protein index in the pinned part order

- **family** — family

- **model** — model

- **copy** — paralogue index

- **side** — domain grouping in archival tree

- **n** — record or paired resample count

- **mismatch** — minimum tip-set discrepancy for target partition

- **tree** — tree

## Table S45. Representative initiation scenarios

The selected-model slice of S13 for two initial ages and LUCA at 4200 Ma. Rows with no time retain dates and status. Intervals transform paired conditional draws only. Source panel_outputs.py.

- **family** — family

- **model** — model

- **originMa** — starting age in Ma before present

- **lucaMa** — LUCA age in Ma

- **delayMyr** — assumed delay before duplication, Myr

- **windowMyr** — chronologically available time in millions of years

- **status** — admissibility or upstream file handling

- **fold** — dimensionless rate requirement or measured rate ratio

- **low** — 2.5th percentile of fold

- **high** — 97.5th percentile of fold

## Table S46. Examples of inverse chronology

The selected-model slice of S14 at 4200 Ma. Ranges in Myr give required durations. Ages in Ma are derived by adding 4200. Older than Earth uses a geological reference at 4540 Ma. Source panel_outputs.py.

- **family** — family

- **model** — model

- **lucaMa** — LUCA age in Ma

- **assumedFold** — mean acceleration relative to the subsequent reference

- **requiredMyr** — minimum daughter duration at the chosen multiplier, Myr

- **lowMyr** — lower site percentile in Myr

- **highMyr** — upper site percentile in Myr

- **duplicationMa** — conditional duplication age in Ma

- **lowAgeMa** — younger conditional duplication age, Ma

- **highAgeMa** — older conditional duplication age, Ma

- **preEarth** — point duplication age older than the 4540 Ma reference

## Table S47. Gamma and mixture diagnostics

ASRV means among-site rate variation. Shape determines category means. Active counts weights strictly above zero at report precision. Entropic or effective component counts reflect concentration. Every training fit includes the conditional tree and all-site fits have fold −1. Source panel_outputs.py.

- **part** — protein index in the pinned part order

- **family** — family

- **model** — model

- **fold** — held-out partition 0–2. Minus one marks the full data.

- **alpha** — shape for the four equal-probability gamma classes

- **gamma1** — mean rate category 1

- **gamma2** — mean rate category 2

- **gamma3** — mean rate category 3

- **gamma4** — mean rate category 4

- **C** — C

- **classCount** — classCount

- **active** — active

- **minWeight** — minWeight

- **maxWeight** — maxWeight

- **empiricalWeight** — empiricalWeight

- **effectiveProfiles** — effectiveProfiles

- **diagnostic** — diagnostic

- **edge** — inter-copy length in expected substitutions/site

- **pooled** — observed tip-weighted mean descendant distance, substitutions/site

- **R** — half edge divided by observed mean post path, dimensionless

- **tree** — tree

## Table S48. Interval block comparison

First and last 2000 resamples under each model. Prefix and suffix overlap in shorter runs. Use S37 for cumulative estimates. S35 supplies all seeds and bound flags. Source panel_outputs.py.

- **part** — protein index in the pinned part order

- **family** — family

- **model** — model

- **block** — block

- **startSeed** — startSeed

- **endSeed** — endSeed

- **lower** — conditional lower quantile at 0.025

- **upper** — conditional upper quantile at 0.975

- **median** — median

- **bounds** — bounds

- **n** — record or paired resample count

## Table S49. Exact model definitions

LG denotes the common exchangeabilities. +F uses empirical frequencies. Ck includes k fixed profiles plus one empirical component. Gamma rates are integrated over four equally likely categories. Sources are given by DOI or manual URL. Source 01_DATA/substitution_specs.tsv.

- **model** — model

- **spec** — spec

- **exchangeability** — exchangeability

- **profiles** — profiles

- **frequencies** — empirical amino acid composition in PAML order

- **profile_weights** — profile weights

- **ASRV** — ASRV

- **optimisation** — optimisation

- **shared** — shared

- **LGdoi** — LGdoi

- **mixtureDOI** — mixtureDOI

- **reference** — reference

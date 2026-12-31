# Execution ledger

Each shell command is issued from the standalone repository root. The Makefile declares software entry points. All default build paths are relative and terms are explicit in THIRD_PARTY_NOTICES. The validation workflow uses no login session. The one optional high-cost path requires access to the pinned upstream material.

|Step|Command|Evidence|
|---|---|---|
|Path validation|python retrieve.py|S18–S20|
|Likelihood fits|python refit.py|S21 fixed arms|
|Matched-pair, site and NNI tests|python sensitivity.py|S21 secondary arms|
|Parse and verify|python collect.py|01_DATA/refits.tsv and 03_PHYLOGENETICS|
|New profile folds|python folds.py|S23|
|Independent held-out scoring|OPENBLAS_NUM_THREADS=1 python predict.py|S23 training deviations|
|New resampling|python resample.py|S22|
|Optional EF checks|python replay.py|S3–S6|
|Paired clock transforms|make results|S5, S13, S14|
|Artefacts|make all|Workbook, publication PDFs and panels|
|Smoke and archive tests|make validate verify|All numerical tables and hashes|

The checksummed-input workflow runs independently of upstream servers. Source re-estimation and manuscript validation should be performed in separate clean clones if comparing instrument versions. Keep the original manifest for comparison. White space in the historical TSV files is significant.

The comparative panel uses exact_prediction.py for training and test replay, conditional.py for paired drawing, comparison_tables.py for scores, atlas.py for transformations and publish_figures.py for both compositions. S34 holds fitting times and executable versions. Follow the current METHODS_HANDOVER for staged-input instructions.

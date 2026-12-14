# Reproducing HADEAN CLOCK

The archived code and data for v1.0.0 are available on [Zenodo (10.5281/zenodo.25213333)](https://doi.org/10.5281/zenodo.25213333). Use the [tagged source](https://github.com/haziqmoinudeen-git/HADEAN-CLOCK/tree/v1.0.0) to reproduce this version.

Run from the repository root on Linux with Python 3.12, Node.js 16 or newer, GNU Make and sha256sum. The optional scientific dependencies are listed in environment.yml.

- `make verify` checks file integrity, recomputes numerical summaries, tests analytical predictions and compares the interactive calculator with Python offline.
- `make reproduce-tables` rebuilds the chronology, rate comparisons and uncertainty tables under build/ using NumPy, pandas and NetworkX. It compares all reconstructed values to docs/data and regenerates the scientific summary and browser data.
- `make reproduce-figures` renders both figures to figures/build using Matplotlib and Liberation Sans. Input tables are in figures/source_data and docs/data/luca_shifts.tsv. The latter records comparisons derived from node t_n248 of the Moody et al. CLK, ILN and GBM summaries. Source columns resolve under repository revision a2bf515fe3dddfc006b6d19e5444259857c62557 relative to the parent of LUCA-divtimes under software. Means and equal-tail limits are in Ga. A positive younger_Myr denotes a shift towards the present.
- `make research-check INPUTS=local-inputs` independently checks the dated graph and five family ratios using Biopython. To retrieve only the seven checksum-pinned files and run this check, use `PYTHONPATH=src python workflows/inputs.py local-inputs --fetch`.

See docs/data/catalogue.tsv for table origins, docs/data/dictionary.tsv for units, data/manifests for upstream sources, provenance for fit settings and versions, docs/notes/Methods.md for validation failures and theory for mathematical assumptions. Historical programs require separate writable scratch directories, external source files and compiled software. Never run these programs against original data directories. The lightweight checks do not repeat phylogenetic fitting or sampling.

## Historical analysis dependencies

Use workflows/historical/clock as scripts in the scratch layout with runs, results and software directories. The speed and matched analyses use separate roots. The compact projections here do not replace full upstream data for those runs.

|Stage|Historical calculation|Required material and gate|
|---|---|---|
|Paths|check_depth.py, ef_iq.py and refit_ef.sh|Five individual BV files, original alignments and CODeml controls. The raw audit uses the five-partition BV instead. Ignore all-gap samples.|
|Cross-bracing|ef_clock_probe.py, derive_temporal_volume.py, final_tail.py, synthetic_volume.py|Feasible probe mapping, original species tree, PAML executable and summary statistics. The graph result is independently checked from labels.|
|Approximation|pruned_ef.sh, ef_clock.cpp via ef_clock.py, improved.py, replay_final.py, official_final.py, final_likelihood.py, check_fixed.py|197-sequence likelihood, source build, mapping probe, fit logs and vector seeds. Exclude the posterior chronology. The compact 18-state check uses stored score pairs.|
|Structure|ef_structure.py and ef_structure_check.py|Provide unpacked TM-align/MAFFT tools and IQ-TREE as arguments. Representative PDB files, deposited alignment and topology are external. Mask definitions accompany the tables.|
|Search and prediction|ef_search.py profile and search, ef_cv.py, profile_cv.py, final_cv.py|IQ-TREE empirical mixtures, fitted trees, fixed alignment, profile frequencies and permutation 67231. Compare training scores before summing held-out scores.|
|Simulation|expanded_sim.py, more_checks.py, max_five.py|Original ten replicates per case and first twenty bootstraps, topology, frequencies, observed masks and profile fits. Seeds and generating parameters are in replicate tables. The historical expansion script resumes from those seeds.|
|Descendant tests|desc_map.py, ef_holdout.py, final_rates.py|Accession projections, replacement identities and fossil windows. Retain complete clades in holdout folds.|
|Speed scenarios|historical/speed grid.py, models.py and chrono.py|Use a separate writable root with data/parent and results. Original empirical inventories, calendar conventions and supporting source studies are needed.|
|Matched contrasts|historical/ledger matched.py|These use the historical evidence layout with separate clock and speed projects. The common-kernel projection used seed 613014. Public verification checks endpoint selection and rate arithmetic from retained estimates.|
|External ATP|atp_measure.py, atp_edge.py, atp_shared.py|Requires the targeted V1_F1 deposit members and mixture weights. Preserve the overlap caveat.|

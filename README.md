# Ancient protein duplications challenge a Hadean origin of life

**HADEAN CLOCK · standalone communication · author review**

Three-fold prediction selected C60 for EF-Tu/EF-G, SRP/receptor, ATP synthase and LeuRS/ValRS and C40 for TyrRS/TrpRS. The estimated mean path before LUCA reaches 115.5% of subsequent divergence for the elongation factors and 8.2–19.9% elsewhere. The EF conditional site range spans 71.6–201.7%. [Comparative handover](09_HANDOVER/COMPARATIVE_COMPLETION_HANDOVER.md) · [All 25 fits](06_SUPPLEMENTARY/tables/S33.tsv)

![Protein evidence](05_FIGURES/main/Figure1.png)

Starting at 4.33 Ga and duplicating immediately would allow 130 Myr before a 4.20 Ga LUCA. The estimated EF accelerations are 23.0× under LG and 37.3× under C60. A 50 Myr delay raises C60 to 60.6×. These requirements compare time averages in the same protein.

![Conditional chronology](05_FIGURES/main/Figure2.png)

## Reproduce

Use Python 3.12 on Linux, about 2 GB RAM and 250 MB of working space for the analysis and publication build. The default build uses saved trees and paired paths. The optional estimations require IQ-TREE 1.6.12, additional disk space and several CPU hours. PDF conversion uses LibreOffice Writer with Liberation fonts. On Debian install libreoffice-writer and fonts-liberation2.

```bash
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
make validate
make all
```

## Read and reuse

[Article](07_MANUSCRIPT/MAIN_MANUSCRIPT.md) · [Full methods](06_SUPPLEMENTARY/SUPPLEMENTARY_METHODS.md) · [Divergence estimates](04_RESULTS/MASTER_DIVERGENCE_RESULTS.tsv) · [Supplement index](06_SUPPLEMENTARY/SUPPLEMENTARY_MAPPING.tsv) · [Reproduction](09_HANDOVER/METHODS_HANDOVER.md) · [Start here](09_HANDOVER/MASTER_HANDOVER.md)

The discovery notes explain source selection. Data and trees are in 01_DATA and 03_PHYLOGENETICS. Time scenarios are in 04_RESULTS. Figures and panel tables are in 05_FIGURES. The supplement and article are in 06_SUPPLEMENTARY and 07_MANUSCRIPT. The two final folders contain tests and interpretation. Scripts at root support both the archived and raw workflows. The publication branch is independent of the main project site.

## Source, citation and rights

Cite the title, revision and author-approved article record once issued. Also credit the [source sequence collection](https://doi.org/10.1038/s41559-024-02461-1) for use of alignments. Table S20 pins all ten source files. See [data and code availability](07_MANUSCRIPT/DATA_AVAILABILITY.md). This is a working article package with author metadata pending. The numerical outputs distinguish fresh fit results from archived observations.

Original scripts in this revision carry the MIT terms in LICENSE. Retained derived measurements and manuscript material remain with their respective rights holders. The licence excludes third-party material. Use the retrieval script for published alignments, securing any permissions required by the source. Reuse the branch and cite its commit for exact reproducibility.


[Standalone branch](https://github.com/haziqmoinudeen-git/HADEAN-CLOCK/tree/standalone-communication) · [Earlier software archive](https://doi.org/10.5281/zenodo.25213333)

## File integrity

Run `make verify` on the original release before regeneration. Use `make validate` for routine checks. `make release` creates two local ZIP files, one for a standalone clone and one for a submission rehearsal containing the article, cover, figures and the reproducible archive. Inventory and unpublished handover filenames stay in the local discovery folder.

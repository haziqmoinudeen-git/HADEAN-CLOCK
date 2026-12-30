# Methods handover

Start from the root and run make validate. This uses supplied sufficient statistics and derived trees. make results reconstructs all fixed ratios, fold totals and chronology from the tables and Newicks. make figures rerenders the panels. make supplement builds the indexed workbook. make manuscript embeds exactly two figures, with the legends. See the supplementary methods for the full mathematical derivation.

## Optional high-cost replication

Use a second clone and IQ-TREE 1.6.12 on PATH. The reanalysis used the Debian amd64 build 1.6.12+dfsg-1. IQTREE can point to the full executable path. Use at least six cores for parallel resampling. The five branch files are retrieved as opaque source containers from which only the first tree is parsed.

Use the following order for a fresh analysis.

```bash
python retrieve.py
python refit.py
python sensitivity.py
python collect.py
python folds.py
OPENBLAS_NUM_THREADS=1 python predict.py
python resample.py
python replay.py
python replay.py boot > external/ef-resampled.txt
make results
```

The external directory holds all intermediate files. Alternative input trees may reoptimise differently across platforms. Check RF partitions and compares of S21 before accepting changed branch paths. The refit scripts use seeds 127731 for tree fits, 128731 for sensitivity and 127731 for training. The site permutation is keyed separately. Paths are generated from the branch trees and the fixed EF topology. For the original EF held-out calculation reproduce training with the corresponding fold script and replace part 2 training tree by 03_PHYLOGENETICS/fixed. C40 and C60 profile counts require matching profile arrays when scoring. Retained S7–S8 are the default for these fits. Model targets use the full unrounded edge.

Source fetches are optional for the archived replay. If the IQ-TREE profile download changes, use the hash-verified C10, C20, C40 and C60 frequencies in order from IQ-TREE modelmixture.cpp. The source hash, release tag and PAML check are defined in retrieve.py.

The frozen analysis is the exact route for historical EF numerical replay. Optional raw refits cover new families and focal masks. Archived PDB matching, rerunning MAFFT, alternative ATP panel reconstruction and original site prediction code require the originating environments. No portable bitwise IQ-TREE or TM-align replay is claimed. The pinned sequence and branch inputs suffice for the fresh fixed-tree calculations and optional IQ-TREE reoptimisations. The archived structural map allows branch fitting without a new coordinate search.

### Refit example

```bash
cd external/4_LG+C20
iqtree -s seq -m LG+C20+F+G4 -seed 127731 -keep-ident -pre fit -redo -te tree
```

For paired, occupied and local searches see sensitivity.py. For the column bootstrap see resample.py. The original sequence files stem from upstream part alignments, with occupied columns retained even when shared-site coverage varies. EF replay.py uses the same seed stream and masks as the source. The command reference uses IQ-TREE 1.x syntax. Use the decimal-fold conversion in analysis.py for any derived scenario. The input descendant paths are phylogram tip lengths measured after domain divergence. No substitution-to-calendar conversion is embedded in the tree parser.

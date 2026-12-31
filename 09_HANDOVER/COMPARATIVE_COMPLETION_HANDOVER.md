# Comparative completion | Ancient protein duplications challenge a Hadean origin of life

The previous EF analysis reached C60. The other four pairs reached C20. We preserved every usable full and training fit. We filled the missing cells under the same exchangeabilities, profile library and held-out columns. The article now compares selected models with LG and with common C60. See S33 for the exact comparison. The numerical scripts choose each model before reading its bootstrap file.

|Protein pair|Previous primary|Selected|Relative ancestral divergence|Conditional 95% range|Gain over LG (nats)|
|---|---:|---:|---:|---:|---:|
|EF-Tu / EF-G|115.5% C60|C60|115.5%|71.6–201.7%|773.56|
|TyrRS / TrpRS|18.2% C20|C40|19.9%|9.5–35.3%|610.94|
|SRP / receptor|20.7% C20|C60|19.0%|12.1–27.7%|965.20|
|ATP synthase|9.7% C20|C60|9.5%|0.4–21.6%|1447.18|
|LeuRS / ValRS|7.2% C20|C60|8.2%|3.7–13.5%|1651.52|

At 4.33 Ga and LUCA at 4.20 Ga with no delay, the five requirements in table order change from 37.30, 5.90, 6.69, 3.12 and 2.32 to 37.30, 6.44, 6.15, 3.08 and 2.65. The 4.33 Ga date is illustrative. The Benner RNA scenario at 4.36 Ga yields 30.31 for EF with no preparation time. Reserving 100 Myr in the 4.33 Ga example raises EF to 161.64. At 10× with LUCA at 4.20 Ga the implied EF split lies at 4.685 Ga.

### What changed

- We fitted 12 whole alignments and 39 training sets, including the three missing EF C10 folds. The 49 earlier estimation records and independent held-out implementations supplied the other cells. All 100 fitted trees and model reports were audited. We recomputed every predictive score at the site level. C60 improves by 63.70 nats over C40 in EF. For TyrRS/TrpRS, C40 leads C60 by 2.58 nats overall, with one reversal across the three folds.
- Four pairs move up under the selected profiles. ATP moves down. C20 originally lowered LeuRS/ValRS. C60 lifts it just above LG. The relative positions of SRP and TyrRS depend on which common profile set is chosen. EF ranks first in each of the five series.
- There are 98,000 successful joint site draws over 25 fits. Each primary estimate has 10,000 paired site resamples. We optimised the connecting edge and a common descendant multiplier under fitted profile parameters. We also ran 20 unrestricted EF control fits for the same draws. Their correlation with restricted results is 0.882 and their median absolute difference in R is 0.099. A fully reoptimised profile interval remains unmeasured.
- Mutation supply and the comparison between protein compartments have been confined to the audit. A bacterial enzyme shows a 14-fold contrast. The plant ClpP1 contrast exceeds 3,000-fold on a different reference and interval. Both belong in a balanced interpretation.
- Figure 1 aligns the split, comparative intervals and model-by-system record. Figure 2 compares chronological demands, delays and conditional duplication ages with literature references. The guide contains source paths and design decisions.
- S1–S29 keep their roles. S30–S49 add predictive, paired, chronology and quality-control detail. The selected grid and common-model alternatives are also in KEY_NUMBERS.json. Consult validation.log and VALIDATION_REPORT before preparing a submission.

### Author review

Use the exact title. Decide how prominently to stress that EF's point estimate exceeds the later path but the interval includes equality. Preserve the distinction between an origin of life and the evolution of protein synthesis. Confirm author and prior-release disclosures. The standalone branch stores the source revision. The publication commit is given by git log -1 and the verified release reply. The related primary branch remains untouched.

### Reproduction and additional contrasts

At 4.20 Ga a 50× EF history takes 97.0 Myr. S15 now includes the IspE branch contrast and the ClpP1 lower bound, both discussed alongside the 2.01×, 2.13× and 5.5× estimates. S41 documents both exclusions. The 25 profile estimates use fixed topologies with training-specific parameters. All five selected models have 10,000 paired draws each. ATP has 206 lower boundary encounters. Review S36 and S39 before describing uncertainty. The 12 full and 39 training additions reuse the 49 existing fits. See 05_FIGURES/main/Figure1.pdf and Figure2.pdf and the seven supporting plates. Run make verify before make validate and make all. The Git parent before the comparative work is ea0a313.

### Runtime and scope

The 51 new panel jobs used 10889.4 IQ-TREE CPU seconds in total (3.02 core hours). Of 75 held-out evaluations, 39 filled empty cells and 36 previously scored cells were independently replayed. The EF full-nuisance control required another 20 optimisations. Historical LG site fits remain separate in S42. The exact publication revision is available from git log -1 --format=%H -- 06_SUPPLEMENTARY/tables/S43.tsv.

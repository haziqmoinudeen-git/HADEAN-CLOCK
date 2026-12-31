# Ancient protein duplications challenge a Hadean origin of life

[Authors, affiliations and corresponding author]

## Abstract

The proteins of the last universal common ancestor (LUCA) already performed distinct tasks in translation, targeting and energy conversion. How fast must their ancestors have evolved to fit a proposed early chronology? We compared the connecting edge of each of five ancient protein pairs with subsequent divergence in the same proteins. We tested five substitution models per family using held-out alignment columns. C60 predicted best in four systems and C40 in the tyrosyl and tryptophanyl synthetases. Mean ancestral divergence reached 115.5% of subsequent divergence for the elongation factors EF-Tu and EF-G, compared with 8.2–19.9% for the remaining pairs. The preferred profiles shortened the relative ancestral distance in ATP synthase. With an illustrative start at 4.33 Ga and LUCA at 4.20 Ga, the elongation factors require a 37.3-fold mean acceleration. Allowing 50 Myr before duplication raises the requirement to 60.6-fold. These results identify the rate requirement imposed by a short interval between life's origin and LUCA and show how strongly it depends on the age of LUCA.

**Keywords** molecular evolution, elongation factors, paralogues, LUCA, Hadean, rate variation

## Introduction

The last universal common ancestor (LUCA) could already make proteins. Its ribosomes depended on several distinct factors, each capable of recognizing partners and executing a particular step of translation. The time available to evolve those differences matters whenever the age assigned to LUCA approaches the earliest proposed dates for life on Earth. Even an accurate date for LUCA would leave open the question of how much protein evolution had to fit before it.

Ancient gene duplications provide a way to measure part of that history. When both products of a duplication survive in Bacteria and Archaea, each copy can help orient the tree of the other. This principle underlies early work on elongation factors and ATP synthase [1], the signal recognition particle and its receptor [2], and comparisons across duplicated families [3]. Reconstruction of ancestral synthetases has also connected protein divergence with the expansion of the genetic code [4]. The connecting branch has an additional use. Its length records the combined substitutions on the two daughter lineages before their respective domain splits.

A long connecting branch could reflect rapid functional specialisation, as proposed for the elongation factors [5]. Its length alone cannot distinguish rapid change from a long interval. Each family, however, also supplies an internal reference in the paths linking those ancient splits to the present. Comparing the two distances gives a rate requirement for any proposed pair of dates.

We examine five duplications spanning translation, protein targeting and energy conversion. We first ask how their relative depths vary and whether models that predict unseen alignment columns better recover greater depth. We then calculate the rate needed to fit each history into a specified time window. Finally, we invert the calculation to ask how early a duplication must have occurred at a given rate.

## Materials and Methods

We used individual protein alignments from the LUCA-divtimes collection [6]. The inclusion rule required an ancient duplication supported by comparative work, distinguishable copies, representatives from both sides of the bacterial–archaeal divergence and a measurable branch between the copies. We preserved the full comparison panel. We distinguished the two bacterial elongation factors EF-Tu and EF-G and their homologues by the copy labels in the alignment. The labels identify different roles in translation, aminoacyl-tRNA delivery and translocation.

We extracted the edge separating the two sets of tips from each unrooted tree. We used its endpoints as proxies for the two copies in LUCA. For an edge of length E and an arithmetic mean P of paths from each endpoint to its own observed descendants, the relative divergence is R = E/(2P). Branch lengths measure expected amino acid substitutions per aligned site. The factor of two averages the two lineages evolving between duplication and LUCA. We retained separate descendant means and repeated the comparison giving equal weight to each copy.

We excluded empty sequence rows and optimised branch lengths in IQ-TREE [7] under LG with training frequencies and four gamma categories. For each pair we also fitted mixtures with 10, 20, 40 or 60 published profiles [15,16] and the empirical component. We divided the columns into three folds and fitted each model from the training sites alone. We ranked models by summed held-out log likelihood, preferring the simplest within 0.01 nat per column of the maximum. Prediction was conditional on the shared tree topology. Each selected fit received 10,000 paired column draws. For each resampled alignment we jointly refitted the connecting edge and a multiplier on all descendant branches, retaining the fitted profiles, weights, rate shape and relative descendant lengths. We compared the elongation-factor estimates with 20 full parameter refits to matched samples. Supplementary Methods describe the filters and uncertainty analyses.

For ages measured backwards from the present, let O denote a proposed starting age, L the age of LUCA and d the delay before the family could duplicate. The longest available interval is W = O − L − d. Comparing the mean ancestral rate E/(2W) with P/L gives the minimum required acceleration A = RL/W when W is positive. We classified all other windows as incompatible. At an assumed acceleration a, the minimum duration is RL/a and the implied duplication age is L + RL/a.

We treated published estimates for RNA formation [8] and LUCA [6] as separate scenario inputs. We varied the starting age, LUCA age and time used before duplication, retaining incompatible windows in the grid. We applied the same transformation to every paired bootstrap ratio at fixed dates. For empirical context we sought measured substitution rates in homologous proteins, including unusually fast lineages, preserving the original reference populations and molecular units.

## Results

### Ancient protein pairs differ in the depth of their connecting branches

Elongation factors had the deepest ancestral distance under every substitution model. Under the preferred fits the distance from duplication to LUCA averaged 115.5% of the mean subsequent distance in EF-Tu and EF-G (Figure 1). The corresponding values were 19.9% for tyrosyl and tryptophanyl synthetases, 19.0% for the signal recognition particle and its receptor, 9.5% for ATP synthase and 8.2% for leucyl and valyl synthetases. Elongation factors thus retained 5.8 times the relative divergence of the next pair. Their conditional 95% site range of 71.6–201.7% included equal divergence. Its lower endpoint exceeded the upper endpoint for every other pair (Table S36).

The edge and the subsequent paths both contributed to the contrast. The elongation-factor connecting edge measured 3.587 substitutions per site under C60, against a pooled subsequent distance of 1.553. The ATP synthase edge measured 0.786 and its descendant mean was 4.128. Under the conventional LG fit the ranking began with the elongation factors at 71.2% followed by the targeting proteins at 18.4%. The remaining LG estimates were 15.8% for TyrRS and TrpRS, 11.0% for ATP synthase and 8.1% for LeuRS and ValRS. The five archived ratios agree within 0.06 percentage points with the independent LG fits (Tables S5, S12).

The unconstrained LG search recovered the separation of the copies and both domain partitions within each. It yielded a ratio of 0.647. Restriction to a structurally matched core of 115 residues gave 0.784 under LG and 1.113 under C20. A stricter structural mask retained 112 positions and gave 0.834 under LG. These comparisons locate a substantial part of the signal within the shared architecture of the two factors.

On the same elongation-factor topology, the ratio progressed from 0.712 with LG to 1.036, 0.936, 1.085 and 1.155 with C10, C20, C40 and C60. The drop from C10 to C20 occurred while prediction improved. The C60 fit gained 773.6 natural log units over LG and 63.7 over C40. It won all three comparisons with C40. The last increase in relative depth reflected a shorter pooled subsequent path, despite a slightly shorter ancestral edge (Figure S5).

Every profile mixture improved the total held-out score over LG in all five families. C60 achieved the highest total in four, including LeuRS and ValRS, where C40 won one fold. TyrRS and TrpRS favoured C40 by only 2.58 log units over C60. With C60 common to all five pairs, their ratio fell to 18.6%, just below that of the targeting proteins. Profile models reduced the ATP estimate below LG throughout the series. Prediction and the estimated depth of a duplication could therefore move in opposite directions (Figure S1).

### Short windows require high mean rates

An illustrative start at 4.33 Ga and LUCA at 4.20 Ga allow 130 Myr if the ancestral protein can duplicate immediately (Figure 2). Elongation factors would require 37.3 times their subsequent average rate. The conditional site range translates to 23.1–65.2 times that reference rate. Under LG the requirement is 23.0-fold, and the separately searched LG tree gives about 21-fold. These comparisons isolate variation between models and topologies from the sampling range within C60.

A delay of 50 Myr leaves 80 Myr for divergence and raises the requirement to 60.6-fold. Reserving 100 Myr leaves 30 Myr and requires 161.6-fold acceleration. A 200 Myr delay consumes the entire interval and more. Moving LUCA to 4.00 Ga with no delay reduces the requirement to 14.0-fold. LUCA at 3.80 Ga requires 8.3-fold. These rates describe a family mean across the whole available period.

The starting point matters just as strongly. The proposed optimum for RNA formation around 4.36 Ga in the scenario of Benner and colleagues [8] would allow 160 Myr before a 4.20 Ga LUCA. Allocating all of that time to protein divergence gives a C60 requirement of 30.3-fold. Any interval separating RNA chemistry from translation would consume part of this allowance.

For the same 130 Myr window, TyrRS and TrpRS require a 6.44-fold mean increase. The signal recognition pair requires 6.15-fold, ATP synthase 3.08-fold and LeuRS and ValRS 2.65-fold. With 50 Myr reserved before duplication, the corresponding requirements become 10.47, 10.00, 5.00 and 4.31 times their own subsequent rates. The comparison highlights how the same window places different demands on components of an ancestral cell (Table S45).

### Observed rate contrasts and the inverse problem

Itoh and colleagues measured average amino acid substitution rate ratios of 2.01 for Buchnera relative to Escherichia coli and 2.13 for Reclinomonas mitochondria relative to Rickettsia [9]. Lee and colleagues estimated an approximately 5.5-fold increase in molecular rates during the Cambrian arthropod radiation, assuming an Ediacaran origin [10]. In a comparison of bacterial symbionts the mean protein contrast was 1.88-fold and one enzyme, IspE, showed a 14-fold difference [11].

A much larger contrast comes from the plastid protease ClpP1. Comparing Silene with slowly diverging bryophytes, Williams and colleagues reported a difference exceeding 3,000-fold in amino acid substitution rates [12]. The reported Silene divergence spans about 5 Myr, whereas the reference divergence spans about 490 Myr. Applying the same comparison to the photosystem protein PsaA gives approximately 13.2-fold. Even for the same species, the scale of the contrast depends strongly on which protein supplies the observation.

At tenfold acceleration, the C60 distance requires approximately 485 Myr before a 4.20 Ga LUCA, placing duplication at 4.685 Ga. At fiftyfold acceleration the requirement falls to 97 Myr and the duplication shifts to 4.297 Ga. The latter leaves about 33 Myr after a 4.33 Ga start for all steps preceding the duplication. An assumed rate of 14.3 times the reference places the EF duplication near Earth's formation at 4.54 Ga [17]. The lower and upper C60 site percentiles imply different intersections, so the plotted crossing gives the requirement at the fitted distance.

## Discussion

The elongation factors pose a timing problem because they retain a long record of change between two recognisable states of protein evolution. At the earlier end of that record, an ancestral protein gave rise to two copies. By the later end, descendants on each side of the duplication had diversified into the major cellular lineages. Any proposed history connecting these states must supply enough time, a sufficiently high average rate, or a combination of both. An age estimate for LUCA addresses only the later boundary.

An expanded ATP synthase sample also places little divergence on the catalytic split [13]. The comparison across families clarifies where the pressure comes from. A chronology that places LUCA close to the emergence of life can accommodate much of the divergence in some proteins at moderate accelerations. The same dates ask considerably more of the elongation factors. Several families could have diversified in parallel. Their durations therefore overlap, and the longest requirement matters when evaluating a shared starting point. Averaging the ratios across proteins would obscure an especially demanding history.

One explanation for rapid early evolution follows from the biology of duplication. The two daughter proteins could explore different functional roles as the translation cycle became more specialised. Subsequent selection to preserve interactions with the ribosome could then reduce the rate of accepted substitutions. A brief burst can contribute substantially to the connecting edge. To account for the entire edge, its integrated contribution must still meet the distance requirement. A shorter burst entails a greater peak rate when the rest of the interval proceeds slowly.

The strongest evidence for extensive divergence comes from the agreement between different ways of recognising the ancestral split. An independent tree search separates the copies, and restricting the analysis to corresponding residues preserves the result. The richest EF model predicts held-out sites better than the conventional fit, and recovers a longer connecting edge. For elongation factors this combination suggests that LG underestimates divergence by averaging over distinct site preferences. Other families show both directions of change. The increase under profile mixtures is a property of these data and their fitted trees.

The numerical scale remains model dependent. In a diagnostic simulation of C20 sites with a known ratio of 0.271, LG recovered a median of 0.222 (Table S26). In particular, the freely searched topology reduces the C20 estimate even though the same major groups remain intact. Predicting a site well tests the distribution of observable residues. Several deep branch lengths can produce similar distributions when substitutions repeatedly affect the same position. The contrast between the LG and C60 chronologies quantifies how strongly this distinction affects the timing argument. It also explains why the bootstrap interval for one fitted tree should accompany that estimate alone. The paired resampling fits estimate two lengths under each specified model. In the full C60 pilot, the unrestricted ratios correlated with their matched conditional estimates (r = 0.88), but their median absolute difference was 0.099. Conditional intervals therefore describe a narrower estimation problem (Figure S7).

The published contrasts show why the acceleration calculation has to specify a reference. ClpP1 diverged rapidly in a pair of plants over a relatively short interval, and its reference protein changed exceptionally slowly in another clade. This observation makes a general numerical ceiling on protein evolution difficult to defend. It also defines a specific empirical question for the chronology. Could an early elongation factor maintain the required rate relative to its own descendants for a substantial part of the available interval? A measurement of both the magnitude and the duration of a comparable episode would bear directly on that question.

A Hadean origin faces the greatest quantitative challenge when little time separates the establishment of replication from the emergence of an already specialised translation system. A later LUCA permits a much smaller acceleration even with the same Hadean starting date. This distinction gives the calculation its practical use. Investigators can propose a time for the evolution of translation, choose a plausible history of protein rates and test whether both assumptions can accommodate the measured divergence. Such comparisons put early cellular evolution into a chronology while keeping the age of life itself open to independent evidence.

## Declarations

**Data and code availability.** Derived trees, branch measurements, resampling results and scripts accompany the article. Table S20 provides checksummed upstream sources. Earlier elongation-factor measurements appeared in the HADEAN CLOCK software archive [14]. The independent comparisons and timing calculations here extend that work.

**Authors, contributions, funding, competing interests, acknowledgements and AI disclosure.** [Complete and verify before submission.]

## References

1. Iwabe N, Kuma K, Hasegawa M et al. (1989). Evolutionary relationship of archaebacteria, eubacteria, and eukaryotes inferred from phylogenetic trees of duplicated genes. Proc Natl Acad Sci U S A. https://doi.org/10.1073/pnas.86.23.9355

2. Gribaldo S, Cammarano P (1998). The root of the universal tree of life inferred from anciently duplicated genes encoding components of the protein-targeting machinery. J Mol Evol. https://doi.org/10.1007/pl00006407

3. Zhaxybayeva, Olga, Lapierre, Pascal, Gogarten, J. Peter (2005). Ancient gene duplications and the root(s) of the tree of life. Protoplasma. https://doi.org/10.1007/s00709-005-0135-1

4. Fournier, G. P., Alm, E. J. (2015). Ancestral Reconstruction of a Pre-LUCA Aminoacyl-tRNA Synthetase Ancestor Supports the Late Addition of Trp to the Genetic Code. Journal of Molecular Evolution. https://doi.org/10.1007/s00239-015-9672-1

5. Cavalier-Smith T, Chao EE (2020). Multidomain ribosomal protein trees and the planctobacterial origin of neomura (eukaryotes, archaebacteria). Protoplasma. https://doi.org/10.1007/s00709-019-01442-7

6. Moody ERR, Álvarez-Carretero S, Mahendrarajah TA et al. (2024). The nature of the last universal common ancestor and its impact on the early Earth system. Nat Ecol Evol. https://doi.org/10.1038/s41559-024-02461-1

7. Nguyen, Lam-Tung, Schmidt, Heiko A., von Haeseler, Arndt et al. (2014). IQ-TREE: A Fast and Effective Stochastic Algorithm for Estimating Maximum-Likelihood Phylogenies. Molecular Biology and Evolution. https://doi.org/10.1093/molbev/msu300

8. Benner, Steven A., Bell, Elizabeth A., Biondi, Elisa et al. (2019). When Did Life Likely Emerge on Earth in an RNA‐First Process?. ChemSystemsChem. https://doi.org/10.1002/syst.201900035

9. Itoh T, Martin W, Nei M (2002). Acceleration of genomic evolution caused by enhanced mutation rate in endocellular symbionts. Proc Natl Acad Sci U S A. https://doi.org/10.1073/pnas.192449699

10. Lee, Michael S.Y., Soubrier, Julien, Edgecombe, Gregory D. (2013). Rates of Phenotypic and Genomic Evolution during the Cambrian Explosion. Current Biology. https://doi.org/10.1016/j.cub.2013.07.055

11. Degnan PH, Lazarus AB, Wernegreen JJ (2005). Genome sequence of Blochmannia pennsylvanicus indicates parallel evolutionary trends among bacterial mutualists of insects. Genome Research 15, 1023–1033. https://doi.org/10.1101/gr.3771305

12. Williams AM, Friso G, van Wijk KJ, Sloan DB (2019). Extreme variation in rates of evolution in the plastid Clp protease complex. The Plant Journal. https://doi.org/10.1111/tpj.14208

13. Mahendrarajah TA, Moody ERR, Schrempf D et al. (2023). ATP synthase evolution on a cross-braced dated tree of life. Nat Commun. https://doi.org/10.1038/s41467-023-42924-w

14. Moinudeen H, Duygu A. HADEAN CLOCK. Research software and supporting numerical data. https://doi.org/10.5281/zenodo.25213333

15. Le SQ, Gascuel O (2008). An improved general amino acid replacement matrix. Molecular Biology and Evolution 25, 1307–1320. https://doi.org/10.1093/molbev/msn067

16. Le SQ, Lartillot N, Gascuel O (2008). Phylogenetic mixture models for proteins. Bioinformatics 24, 2317–2323. https://doi.org/10.1093/bioinformatics/btn445

17. US Geological Survey. Age of the Earth. Geologic Time. https://pubs.usgs.gov/gip/geotime/age.html

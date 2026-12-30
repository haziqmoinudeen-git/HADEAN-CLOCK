# Ancient protein duplications challenge short Hadean timelines for protein evolution

[Authors, affiliations and corresponding author]

## Abstract

The last universal common ancestor inherited a translation system whose component proteins had already diverged. How much evolution must a proposed early chronology accommodate? We measured the branch connecting ancient paralogues relative to the paths from their respective domain splits to living descendants. Across five protein pairs, the ancestral fraction relative to subsequent divergence ranged from 0.081 to 0.711 under a common amino acid model. Elongation factors retained extensive divergence across structural masks and alternative trees. On a fixed topology, profile mixtures improved held-out prediction and raised the elongation-factor ratio to 1.155. If diversification could begin 4.33 billion years ago and universal ancestry dates to 4.20 billion years ago, the corresponding ancestral average rates are 23.0 and 37.3 times the subsequent reference rate under the baseline and richest models. A delay of 50 million years raises the latter requirement to 60.6. Later universal ancestry relaxes this constraint sharply. Ancient protein divergence thus identifies a quantitative requirement for chronologies that place the emergence of translation close to universal ancestry.

**Keywords** molecular evolution, elongation factors, paralogues, LUCA, Hadean, rate variation

## Introduction

The last universal common ancestor (LUCA) could already make proteins. Its ribosomes depended on several distinct factors, each capable of recognizing partners and executing a particular step of translation. The time available to evolve those differences matters whenever the age assigned to LUCA approaches the earliest proposed dates for life on Earth. Even an accurate date for LUCA would leave open the question of how much protein evolution had to fit before it.

Ancient gene duplications provide a way to measure part of that history. When both products of a duplication survive in Bacteria and Archaea, each copy can help orient the tree of the other. This principle underlies early work on elongation factors and ATP synthase [1], the signal recognition particle and its receptor [2], and comparisons across duplicated families [3]. Reconstruction of ancestral synthetases has also connected protein divergence with the expansion of the genetic code [4]. The connecting branch has an additional use. Its length records the combined substitutions on the two daughter lineages before their respective domain splits.

A long connecting branch could reflect rapid functional specialisation, as proposed for the elongation factors [5]. Its length alone cannot distinguish rapid change from a long interval. Each family, however, also supplies an internal reference in the paths linking those ancient splits to the present. Comparing the two distances gives a rate requirement for any proposed pair of dates.

We examine five duplications spanning translation, protein targeting and energy conversion. We first ask how their relative depths vary and whether models that predict unseen alignment columns better recover greater depth. We then calculate the rate needed to fit each history into a specified time window. Finally, we invert the calculation to ask how early a duplication must have occurred at a given rate.

## Materials and Methods

We used individual protein alignments from the LUCA-divtimes collection [6]. The inclusion rule required an ancient duplication supported by comparative work, distinguishable copies, representatives from both sides of the bacterial–archaeal divergence and a measurable branch between the copies. We preserved the full comparison panel. We distinguished the two bacterial elongation factors EF-Tu and EF-G and their homologues by the copy labels in the alignment. The labels identify different roles in translation, aminoacyl-tRNA delivery and translocation.

We extracted the edge separating the two sets of tips from each unrooted tree. We used its endpoints as proxies for the two copies in LUCA. For an edge of length E and an arithmetic mean P of paths from each endpoint to its own observed descendants, the relative divergence is R = E/(2P). Branch lengths measure expected amino acid substitutions per aligned site. The factor of two averages the two lineages evolving between duplication and LUCA. We retained separate descendant means and repeated the comparison giving equal weight to each copy.

We excluded empty sequence rows and compared archived branch lengths with new maximum-likelihood fits in IQ-TREE [7]. We optimised lengths on matched topologies under LG with empirical frequencies and four gamma categories, then added site profiles. The elongation-factor analysis included structural subsets, a separate tree search and three-fold site prediction. For each alignment we compared held-out log likelihoods after estimating branch lengths and model parameters from training columns. We calculated percentile ranges from paired site resamples, refitting branches on fixed trees. Supplementary Methods detail the sampling, models and sensitivity analyses.

For ages measured backwards from the present, let O denote a proposed starting age, L the age of LUCA and d the delay before the family could duplicate. The longest available interval is W = O − L − d. Comparing the mean ancestral rate E/(2W) with P/L gives the minimum required acceleration A = RL/W when W is positive. We classified all other windows as incompatible. At an assumed acceleration a, the minimum duration is RL/a and the implied duplication age is L + RL/a.

We treated published estimates for RNA formation [8] and LUCA [6] as separate scenario inputs. We varied both ages and the time consumed before duplication. We evaluated each model separately and transformed the resampled ratios at fixed dates. For empirical context we extracted rate ratios from primary studies, preserving each study's molecular quantity and comparison population.

## Results

### Ancient protein pairs differ in the depth of their connecting branches

The five alignments yielded a consistent ordering of ancestral divergence under LG (Figure 1). Relative to the mean subsequent path, the ancestral distance was 71.1% for elongation factors, 18.4% for the signal recognition particle and its receptor, 15.8% for tyrosyl and tryptophanyl synthetases, 11.0% for ATP synthase and 8.1% for leucyl and valyl synthetases. Each comparison included bacterial and archaeal sequences. An independent optimisation after removing empty rows preserved this ordering. The elongation-factor estimate was 0.712, with a site bootstrap range of 0.468–1.097. Even its lower endpoint exceeded the upper endpoints for the other pairs under this model.

Two distinct features contributed to the elongation-factor result. The edge itself was long, at 1.692 substitutions per site under LG. The later paths averaged 1.189 substitutions per site. By comparison, ATP synthase combined a shorter edge with longer descendant paths. Changing the relative representation of the two elongation factors had little effect. Equal weighting of the copies gave 0.708 in the archive, and restricting the alignment to taxa with both copies gave 0.685 in IQ-TREE.

The unconstrained LG search recovered the separation of the copies and both domain partitions within each. It yielded a ratio of 0.647. Restriction to a structurally matched core of 115 residues gave 0.784 under LG and 1.113 under C20. A stricter structural mask retained 112 positions and gave 0.834 under LG. These comparisons locate a substantial part of the signal within the shared architecture of the two factors.

On the same fixed tree, the ratio rose from 0.712 with LG to 0.936, 1.085 and 1.155 with C20, C40 and C60. The ancestral edge more than doubled between LG and C60 while the average descendant path grew by less than a third. The edge itself was slightly longer under C40 than C60. The last increase in the ratio therefore reflects a shorter fitted reference path. An additional C10 fit gave 1.036, above the C20 estimate (Table S6). The C60 model gained 773.6 log likelihood units on held-out sites over LG and 190.9 over C20. The latter gain was positive in every fold (Figure S1).

The direction of the model effect varied among proteins. With C20 the SRP pair and the tyrosyl and tryptophanyl synthetases moved upwards to 0.207 and 0.182, while ATP synthase and the leucyl and valyl synthetases moved downwards to 0.097 and 0.072. C20 improved prediction in every fold of every family, yet elongation factors remained the most divergent pair. Optimising C20 on the alternative LG search tree gave 0.811, so the magnitude of the profile effect also depended on topology.

### Short windows require high mean rates

A starting point at 4.33 Ga and LUCA at 4.20 Ga leave 130 Myr for divergence if the ancestral protein is available immediately. The LG elongation-factor estimate requires a 23.0-fold rate increase over that interval. Its paired bootstrap range converts to 15.1–35.4 fold. The C60 estimate requires 37.3-fold acceleration (Figure 2). Even the lower LG estimate from the tree search requires about 21-fold acceleration.

Allowing 50 Myr for development before the duplication leaves 80 Myr and raises the C60 requirement to 60.6-fold. A delay of 100 Myr leaves 30 Myr and raises it to 161.6-fold. At 200 Myr the duplication would follow the assumed age of LUCA. With the same starting date and no delay, moving LUCA to 4.00 Ga reduces the required C60 ratio to 14.0-fold. A 3.80 Ga LUCA requires 8.3-fold.

The starting point matters just as strongly. The proposed optimum for RNA formation at 4.36 Ga [8] would allow 160 Myr before a 4.20 Ga LUCA. Allocating all of that time to protein divergence gives a C60 requirement of 30.3-fold. Any interval separating RNA chemistry from translation would consume part of this allowance.

Under the same 130 Myr window, the targeting factors require 5.93-fold acceleration under LG. The corresponding estimates are 5.12 for the tyrosyl and tryptophanyl synthetases, 3.55 for ATP synthase and 2.63 for the leucyl and valyl synthetases. Moving to C20 lowers the ATP requirement even though the model predicts held-out positions better (Table S23). This comparison separates the effect of compressing time from the effect of changing a family's fitted evolutionary distance.

### Observed rate contrasts and the inverse problem

Itoh and colleagues measured average amino acid rate ratios of 2.01 in Buchnera relative to Escherichia coli and 2.13 in Reclinomonas mitochondria relative to Rickettsia [9]. Lee and colleagues estimated a 5.5-fold molecular rate increase during the Cambrian arthropod radiation under an Ediacaran origin [10]. A different comparison within mammals found up to 11.5-fold differences between mitochondrial and nuclear proteins with mitochondrial functions [11]. These studies illustrate the scale of change across distinct biological settings.

Larger changes occur in mutation supply. A mutT lineage in an experimental bacterial population experienced an approximately 150-fold increase in point mutation rate [12]. Its magnitude overlaps some of the short-window requirements, although the experiment measures a different process.

At tenfold acceleration, the C60 distance requires approximately 485 Myr before a 4.20 Ga LUCA, placing duplication at 4.685 Ga. At fiftyfold acceleration the requirement falls to 97 Myr and the duplication shifts to 4.297 Ga. The latter leaves about 33 Myr after a 4.33 Ga start for all steps preceding the duplication.

## Discussion

The elongation factors pose a timing problem because they retain a long record of change between two recognisable states of protein evolution. At the earlier end of that record, an ancestral protein gave rise to two copies. By the later end, descendants on each side of the duplication had diversified into the major cellular lineages. Any proposed history connecting these states must supply enough time, a sufficiently high average rate, or a combination of both. An age estimate for LUCA addresses only the later boundary.

An expanded ATP synthase sample also places little divergence on the catalytic split [13]. The comparison across families clarifies where the pressure comes from. A chronology that places LUCA close to the emergence of life can accommodate much of the divergence in some proteins at moderate accelerations. The same dates ask considerably more of the elongation factors. Several families could have diversified in parallel. Their durations therefore overlap, and the longest requirement matters when evaluating a shared starting point. Averaging the ratios across proteins would obscure an especially demanding history.

One explanation for rapid early evolution follows from the biology of duplication. The two daughter proteins could explore different functional roles as the translation cycle became more specialised. Subsequent selection to preserve interactions with the ribosome could then reduce the rate of accepted substitutions. A brief burst can contribute substantially to the connecting edge. To account for the entire edge, its integrated contribution must still meet the distance requirement. A shorter burst entails a greater peak rate when the rest of the interval proceeds slowly.

The strongest evidence for extensive divergence comes from the agreement between different ways of recognising the ancestral split. An independent tree search separates the copies, and restricting the analysis to corresponding residues preserves the result. The rise in depth with profile complexity accompanies improved prediction on held-out columns. For elongation factors this combination suggests that LG underestimates divergence by averaging over distinct site preferences. Other families show both directions of change. The increase under profile mixtures is a property of these data and their fitted trees.

The numerical scale remains model dependent. In a diagnostic simulation of C20 sites with a known ratio of 0.271, LG recovered a median of 0.222 (Table S26). In particular, the freely searched topology reduces the C20 estimate even though the same major groups remain intact. Predicting a site well tests the distribution of observable residues. Several deep branch lengths can produce similar distributions when substitutions repeatedly affect the same position. The contrast between the LG and C60 chronologies quantifies how strongly this distinction affects the timing argument. It also explains why the bootstrap interval for one fitted tree should accompany that estimate alone.

The protein comparisons provide an empirical scale for interpreting the result. Their baselines differ from the long-term average within an elongation-factor family, and the early translation system could have experienced different selective conditions. An experimental change in mutation supply offers a mechanism for rapid change, but the fraction of altered residues that persists through selection determines the corresponding protein distance. No biological upper bound follows from the comparisons assembled here.

The chronology places the greatest demands on scenarios with early universal ancestry and little time between the appearance of replicating chemistry and the establishment of translation. A later LUCA can accommodate the same protein history at much lower rates, even if life began in the Hadean. The distinction is experimentally and historically important. A proposed time for the emergence of RNA becomes relevant to the protein record through an explicit hypothesis about the processes separating the two. Ancient duplications supply a quantitative target for such hypotheses and a way to compare them as independent estimates of early evolutionary rates improve.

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

11. Weaver RJ, Rabinowitz S, Thueson K et al. (2022). Genomic Signatures of Mitonuclear Coevolution in Mammals. Mol Biol Evol. https://doi.org/10.1093/molbev/msac233

12. Wielgoss, Sébastien, Barrick, Jeffrey E., Tenaillon, Olivier et al. (2012). Mutation rate dynamics in a bacterial population reflect tension between adaptation and genetic load. Proceedings of the National Academy of Sciences. https://doi.org/10.1073/pnas.1219574110

13. Mahendrarajah TA, Moody ERR, Schrempf D et al. (2023). ATP synthase evolution on a cross-braced dated tree of life. Nat Commun. https://doi.org/10.1038/s41467-023-42924-w

14. Moinudeen H, Duygu A. HADEAN CLOCK. Research software and supporting numerical data. https://doi.org/10.5281/zenodo.25213333

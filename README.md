![HADEAN CLOCK — an unrooted connecting edge and two descendant paths](docs/assets/mark.svg)

*Mathematical and computational foundations of pre-LUCA evolutionary chronology*

# Ancient protein divergence challenges a Hadean origin of life

**Research software and source data**  ·  v1.0.0

[![Zenodo DOI 10.5281/zenodo.25213333](https://zenodo.org/badge/DOI/10.5281/zenodo.25213333.svg)](https://doi.org/10.5281/zenodo.25213333)　[Project website](https://haziqmoinudeen-git.github.io/HADEAN-CLOCK/)

**Haziq Moinudeen¹,\*, Alp Duygu²**

¹ UCL Elizabeth Garrett Anderson Institute for Women’s Health, 84–86 Chenies Mews, London WC1E 6HU, United Kingdom

² UCL Department of Chemistry, Christopher Ingold Building, 20 Gordon Street, London WC1H 0AJ, United Kingdom

\* Correspondence: haziq.moinudeen.25@ucl.ac.uk

[Evidence](#evidence)　/　[Equations](#equations)　/　[Reproduction](#reproduction)　/　[Methods](docs/notes/Methods.md)　/　[Data](docs/data/catalogue.tsv)

---

[Mathematical derivation](theory/derivation.md) · [Figure data and code](figures/) · [Assumptions](theory/assumptions.md)

## The question

[Recent molecular dating](https://doi.org/10.1038/s41559-024-02461-1) places the last universal common ancestor (LUCA) approximately 4.2 billion years ago. [Geochemical modelling](https://doi.org/10.1038/s41467-026-76978-3) places the optimum for RNA World emergence at approximately 4.33 Ga. These estimates leave **130 million years** for the emergence and diversification of sophisticated cellular machinery.

Can the evolutionary history recorded within ancient protein paralogues be accommodated within this interval?

We derive the geometry of [cross-braced temporal priors](docs/assets/figure1.svg), examine the [numerical reliability of published dating likelihoods](docs/data/perturbations.tsv) and reconstruct [ancestral protein divergence](docs/assets/figure2.svg) independently of geological calibration.

Under the predictively favoured C60 model, ancestral elongation-factor divergence reaches **115.5%** of the mean molecular distance accumulated subsequently. Granting a 4.2-Ga LUCA, even tenfold acceleration over the mean post-LUCA rate places the duplication at **4.685 Ga**, before Solar System formation. Accommodating this divergence within 130 million years requires **37.3-fold acceleration**.

> Geological compatibility is not imposed upon the molecular analysis; it is the question under investigation.

## Evidence

### Temporal geometry and inference

With direct LUCA calibration withdrawn, **77 dimensions** scale with root age. Retaining that calibration reduces the asymptotic exponent to **0**, while substantial temporal volume still accumulates within the calibrated interval.

Under the published calibrations, the effective prior assigns **99.9909%** probability to LUCA being older than 4 Ga before sequence likelihood enters the analysis. Across four principal dating configurations the deposited posterior means are 151–245 million years younger than their corresponding prior means.

[![Figure 1. Cross-braced ages, root priors and deposited LUCA ages](docs/assets/figure1.svg)](docs/assets/figure1.svg)

[Graph dimensions](docs/data/temporal_dimension_inventory.tsv) · [Prior integration](docs/data/prior_tail_integral.tsv) · [Deposited summaries](docs/data/luca_shifts.tsv)

### Numerical reliability of molecular likelihoods

For two entirely unobserved terminal sequences, the exact likelihood is invariant to terminal branch length. Isolated changes to those lengths in the [deposited five-partition inputs](docs/data/perturbations.tsv) produce quadratic penalties of **9.68 × 10¹²** and **1.17 × 10¹²** log-likelihood units. The identified pathology warrants direct exact-likelihood validation of the published combined posterior. Our reconstruction of ancestral molecular divergence is independent of these approximate dating likelihoods.

Separately, [exact evaluation of 18 regenerated elongation-factor states](docs/data/exact_approximate_likelihood_comparison.tsv) revealed errors of 1,331–6,709 log-likelihood units. We withdrew all six regenerated posterior chronologies and the associated elasticity estimate.

[Fixed-branch validation](docs/data/EF_fixed_check.tsv) · [Negative results](docs/notes/Methods.md)

### Ancient protein divergence

Among [five universal paralogue pairs](docs/data/validated_relative_evolutionary_depth.tsv), elongation factors (EF) show the greatest ancestral depth. Under LG, the observed-tip ratio is 0.711404. The [conditional 95% site-bootstrap interval](docs/data/EF_bootstrap_summary2.tsv) is 0.468–1.097. Across three matched site folds, C60 improves held-out log likelihood by **773.6 units over LG** and 190.86 over C20.

[![Figure 2. Ancestral depth, predictive fit and planetary chronology](docs/assets/figure2.svg)](docs/assets/figure2.svg)

[Structural masks](docs/data/EF_structure_fits.tsv) · [LG and C20 folds](docs/data/EF_profile_CV.tsv) · [C40 and C60 folds](docs/data/EF_final_cv.tsv) · [Simulations](docs/data/final_simulation_audit.tsv)

### Compatibility with planetary chronology

Granting a 4.2-Ga LUCA, the C60 ancestral distance requires a mean rate of **13.7957 substitutions per site per Gyr** within 130 million years. The [required acceleration](docs/data/05_RATE_COMPARISONS.tsv) depends on the rate used for comparison.

|Rate reference|Required acceleration|Duplication age at ten times the reference|
|:--|--:|--:|
|C60 mean post-LUCA rate|37.30×|4.685 Ga|
|C60 model-matched descendant upper resampling endpoint|52.43×|4.882 Ga|

The original LG descendant endpoint gives a cross-model comparison of 60.28×. [Whole-clade holdouts](docs/data/final_rate_model_validation.tsv) show limited predictive transferability. We use these [descendant rates](docs/data/matched_summary.tsv) as empirical benchmarks.

Relative to the C60 post-LUCA mean, the Earth formation reference at 4.54 Ga requires 14.26× acceleration. The 4.40-Ga habitability scenario requires 24.2×.

> The mathematical capacity of an evolutionary model to accommodate a prescribed chronology should not be mistaken for evidence that the corresponding evolutionary regime occurred.

### Evolution before protein divergence

EF diversification presupposes heritable molecular information and coded protein synthesis. Allocating the entire 130 million years to this divergence grants the emergence of heredity, translation and the ancestral protein itself without temporal cost. [Reserving 50 million years](docs/notes/Methods.md) for preceding evolution raises the C60 requirement to **60.6 times the mean post-LUCA rate**.

These requirements bear on the planetary setting of early evolution, including hypotheses of interplanetary and interstellar panspermia.

> The question posed by ancient protein divergence may ultimately concern not only when life began, but where its earliest evolutionary history unfolded.

## Equations

For root age $T$ the marginal time density is proportional to the nominal density times the weighted volume of admissible internal ages. Under scale invariance each free dimension supplies one power of $T$. Internal calibrations make the finite-range slope vary. [Full derivation](theory/derivation.md)

$$p_{eff}(T)\propto p_0(T)V(T),\qquad V(T)\sim C T^m.$$

Let $D$ denote the ancestral connecting edge, $H$ the pooled subsequent path, $L$ the **assumed** LUCA age and $a$ the ancestral rate divided by $H/L$. For an external benchmark $B>L$,

$$\rho=\frac{D}{2H},\qquad T=L(1+\rho/a),\qquad r_{required}=\frac{D}{2(B-L)}.$$

The reversible model identifies the sum of the two ancestral segments, $D$. Their mean distance is $D/2$ for any root position along the connecting edge.

## Reproduction

From the project root with Python 3.12, GNU Make and Node.js 16 or newer,

```sh
make verify
make reproduce-tables
```

Open the [interactive chronology explorer](docs/index.html) locally. See the [reproduction guide](REPRODUCE.md), [data dictionary](docs/data/dictionary.tsv), [upstream inputs](data/manifests/inputs.tsv) and [software versions](provenance/software_manifest.tsv).

## Data and code availability

The [HADEAN CLOCK repository](https://github.com/haziqmoinudeen-git/HADEAN-CLOCK) contains the code, derivations, workflows, numerical results and validation framework. [Zenodo archives version 1.0.0](https://doi.org/10.5281/zenodo.25213333) under DOI **10.5281/zenodo.25213333**. Original dating inputs and chronological summaries are available from [Moody et al. (2024)](https://github.com/sabifo4/LUCA-divtimes).

## Citation, contact and licensing

Moinudeen, H. & Duygu, A. *HADEAN CLOCK*. Research software and supporting numerical evidence, v1.0.0. [Citation metadata](CITATION.cff). Contact [Haziq Moinudeen](mailto:haziq.moinudeen.25@ucl.ac.uk).

Proposed licences cover original code (MIT), scientific documentation (CC BY 4.0) and eligible numerical results (CC0). [Rights and third-party terms](THIRD_PARTY_NOTICES.md).

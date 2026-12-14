# Mathematical foundations

## Definitions and scope

Let T denote the age of the duplicated gene root, L the shared descendant crown age, and t_v an internal age. Time runs backwards in Gyr from contemporaneous tips at zero. Each internal vertex of the rooted binary species tree carries an age unless it is assigned to an equality class. Write u∼v for repeated bracing labels, take transitive closure, and add a directed arc [u]→[v] for each parent to internal child. A self-loop or directed cycle with strict ancestry would make the model infeasible. Remove transitively redundant arcs. The resulting partial order constrains ages to decrease strictly. Equalities never identify substitution rates. Distinct ages are integrated once. Node numbers in scripts are zero-based, while t_n labels start at one.


### Ordered time volume in the braced 4.10.7 model

## Target and graph

[Moody et al., methods](https://doi.org/10.1038/s41559-024-02461-1) describe uniform ages for uncalibrated nodes and ignored birth–death parameters. This is implementation-specific. In software/paml/src/mcmctree.c lines 2914–2922, in the presence of fossils, without tip dating or fossil error, lnpriorTimes adds lnptC and only adds lnptNCgiventC when duplication is zero. Lines 2655–2695 evaluate the root and each enabled fossil once. Ordering is enforced in the state space. The no-fossil branch differs. A root U counts as a calibration in the synthetic tests. The distinction matters even when no internal bounds are present.

workflows/historical/clock/derive_temporal_volume.py parses the 246-tip tree in runs/checked/published_cb/tree independently with Bio.Phylo. It merges matching # labels before constructing order edges and checks every class against the PAML probe. IDs here are zero based. Of 245 internal nodes, 121 mirror another node. There are 124 variables, including duplication 246 and shared LUCA 247 (=367). Transitive reduction has 135 arcs and cycle rank 135−124+1 = 12 in the undirected graph. No directed cycle remains. Different paralogue branches retain different rates.

With direct LUCA bounds removed, drivers 267, 268, 271, 273, 274, 279, 282, 283, 291, 307, 308 and 328 have density factors. Their downward closure has 46 distinct ages, including 34 uncalibrated descendants. This leaves 124−1−46 = **77**. The count uses no fitted medians. With direct LUCA bounds present its closure covers all 123 and the asymptotic exponent is **zero**. See temporal_dimension_inventory.tsv. The species age graph is retained even when only 197 EF sequences inform the branch likelihood.

## Integration

Write D(T) for admissible ages with every parent older than child, root fixed at T and contemporaneous leaves. Relative to one Lebesgue measure per distinct internal age,

    V(T) = ∫ 1_D(T)(x) g(x,T) ∏_j f_j(x_j) dx
    p_eff(T) = p0(T) V(T) / ∫ p0(s) V(s) ds.

Here g=1 in the source branch above. Normalised independent lognormal rate and proper hyperprior densities integrate out for prior-only calculations. Each calibration appears at the driver only. For B(a,b,l,r), interior height z=(1−l−r)/(b−a), lower density z(x/a)^(za/l−1), upper z exp(−z(x−b)/r). An exact hard tail has mass zero. The implemented 1e−300 has noncompact support, effectively hard for these diagnostics. U has constant interior and exponential upper tail. Bounds can overlap, so separate marginal products of subtree volumes generally give the wrong answer.

In the homogeneous case let u=x/T. The Jacobian is T^m. The admissible unit cube splits, up to measure-zero ties, into simplices indexed by compatible total rankings. Each has volume 1/m! by permutation symmetry. Thus V=T^m e(P)/m! for e(P) linear extensions of the partial order, as in [Stanley](https://www-math.mit.edu/~rstan/pubs/pubfiles/66.pdf). Shared nodes enter once. A constant Jacobian from a different convention for the equality subspace cancels.

For the calibrated case separate the downward closure Y from its complement X. Only X is rescaled. All connecting inequalities between groups are of the form T u_i > y_j. Their indicators tend to one almost everywhere. The remaining X integrand is bounded by one on a unit cube. For fixed calibrated values every uncalibrated Y dimension is bounded by a calibrated ancestor. Integrating those dimensions is bounded by a polynomial in calibrated ages. Proper calibration densities with sufficiently many finite positive moments therefore give an integrable dominating function even for soft maxima. Dominated convergence yields V/T^m tending to the order-polytope constant of X times the constrained integral over Y, positive if the ordering is feasible on positive measure. A heavier tail, only a lower indicator without a proper density, sampling dates or a conditional tree density can change this result. Asymptotic equivalence alone does not imply convergence of arbitrary derivatives. Here the omitted unit volume is at most a sum of slabs y_j/T, and the log-scale rate of change is bounded by the same first-moment sum divided by T, by differencing nested slabs. Thus m_eff approaches m wherever differentiable.

For a chain of m internal ages with the youngest restricted to [a,b], V is proportional to [(T−a)_+^m−(T−b)_+^m]/m!. Integrating once increases the power to m+1. For two disjoint ordered bottom windows, the lower one contributes a constant, leaving the same calculation with one fewer dimension. This supplies the synthetic bounded controls.

## Scale-only predictions

With a hard uniform root on (0,B), k=m+1, the normalised density is k T^(k−1)/B^k. Integration gives F=(T/B)^k, Q(q)=B q^(1/k), median B exp(−ln(2)/k), and E[T^r]=B^r k/(k+r) for r>−k. Hence mean B k/(k+1), variance B² k/[(k+1)²(k+2)], and mass above qB equal to 1−q^k. The log elasticity of each positive quantile and mean is one. At m=77 the last 1% carries 54.339% and the last 5% carries 98.170%. As m increases either mass approaches one. A nominal shape–rate gamma gives density proportional to T^(alpha+m−1) exp(−beta T), exactly Gamma(alpha+m,beta) only in this scale-only case.

## Independent numerical tests

* synthetic_tree_prior_validation.tsv uses the stock 4.10.7 binary on mirrored caterpillars with m=1,2,4,8,16,32,64,77 and four calibrated variants. Across twelve runs of 20,000 retained states the largest descriptive CDF distance was 0.01238. No upper root violations. At 77 the observed median 6.937521 compares with 6.938070. Correlated draws preclude ordinary iid KS p-values.
* analytical_vs_sampled_priors.tsv compares scale-only predictions with calibrated simulations. For U7 and U13.8, 6.93807 and 13.67791 versus 6.94027 and 13.67981. For Gamma(2,.5), (2,.25), (4,.5), predictions 157.334, 314.668, 161.334 versus 157.210, 314.729, 161.240. These are leading approximations.
* Independent sequential integration assigns d_i=1 plus each uncalibrated child's d divided by its number of parents. Draw x_i under the minimum parent A with density proportional to x_i^(d_i−1) f_i(x_i), with f=1 when uncalibrated. The conditional integral for calibrated nodes is tabulated on 20,001 points, dropping negligible tails beyond 60 exponential scales and effectively hard limits. For other nodes it is A^d/d. Dividing target by proposal cancels child powers against parent powers. Each uncalibrated child contributes (A/geometric mean of parent ages)^d, with root power factored out. Calibrated children contribute their truncated integral relative to their full one. Constants independent of T are omitted. Systematic resampling below 35% ESS accumulates mean weights. Ten independent 8,192-particle batches use paired perturbations of ±0.01 in log T. MCSE uses the paired delta method and excludes quadrature and differencing bias.
* root_age_volume_scaling.tsv gives m_eff 109.70 ±1.55 at 3.6, 96.53 ±3.10 at 4.52, 80.07 ±1.08 at 7, 77.26 ±0.11 at 13.8 and 76.92 ±0.07 at 160 without LUCA bounds. With LUCA bounds the volume plateaus above 4.52 to numerical precision. The centred derivative at the boundary straddles a kink in the hard approximation. Log volumes have different additive constants across designs.

The conditional-density diagnostic divides the full joint by V(T) wherever positive and finite. Integrating over x then exactly preserves the nominal root distribution on its feasible support. Dividing only by T^77 leaves substantial residual dependence near calibrations. With nonzero tails the ideal uniform diagnostic median is B/2, with exactly hard minima it becomes (B+minimum feasible root)/2. A uniform nominal root still has unit scale elasticity when its lower endpoint is zero. Removing volume concentration need not remove prior-scale dependence. No corrected posterior is claimed.

### Explicit finite-range distinction

For an interior calibration-free region with m=77 and k=78, the quantile ratios at B=7 and B=13.8 depend only on B. The actual graph retains lower scales. In the published direct-bound design the shared L is the unique child of the merged root, so V(T)=∫₀ᵀ f_L(l) W(l) dl, where W is the admissible descendant integral. Its local log slope is T f_L(T) W(T)/V(T) wherever differentiable. A compact upper calibration forces an exact plateau above the bound. With tiny tails the plateau is numerical. Withdrawing f_L replaces it with one. For the prior probability calculation, integrate the hard uniform root over L to 4.52. The numerator integrates (4.52−l)W(l) from 3.347 to 4 and the denominator to 4.52. All constant heights cancel. A different root law replaces 4.52−l by its surviving mass. The 32 paired estimates are ratios of sample means with delta-method error, not means of batch ratios. The general theorem assumes a positive-volume feasible set, constant density for uncalibrated free coordinates and sufficient moments. No arbitrary relaxed-clock software inherits it automatically.

### Distance and time

For an edge e with parent age t_p and child age t_c, b_e = ∫[t_c,t_p] r_e(t) dt = r̄_e (t_p−t_c). Under a fixed time-homogeneous substitution generator Q, the transition matrix depends on exp(Q b_e). Replace every age by c times that age and use r'_e(s)=r_e(s/c)/c for any c>0. Substitution in the integral preserves every b_e and the entire sequence likelihood. Synchronous leaves at zero, order and cross-bracing equalities are homogeneous. Their imposition cannot remove this structural scale symmetry. With independent unconstrained branch rates there is the larger freedom to compensate each positive duration separately.

A measured absolute rate applicable across branches or independent time information coupled through a justified clock can break the symmetry. A single fossil minimum generally excludes part of the scale orbit, without giving a point or an upper bound. A shared relaxed-clock distribution ties branches together. A fixed physical scale for its mean or time-indexed variance can supply time information, whereas a freely rescalable mean preserves a joint ridge. Proper priors can yield a proper numerical answer even when likelihood alone is invariant. Temporal volume changes marginal weights along the ridge without measuring a substitution rate.

With a known calibration and a specified clock the scale may be structurally identifiable, yet practically weak if rates vary across unsampled histories, fossil support is broad, or branch lengths saturate. Under a reversible model the two root segments enter through their sum. For the observed EF ratio 1.685042/(2 × 1.184307706), equal effective pre/post rates and common LUCA time give T_dup = 1.7114038 T_LUCA. The equality of effective rates is an extra assumption. At 4.2 the result is 7.18790 Ga. Neither this ratio, bracing, nor the failure of a particular descendant transfer test supplies either absolute age. The published external constraints and rate scale can identify a conditional chronology. Their removal has not yielded an independently validated replacement here.

## From sequence length to conditional time

Let H be the sum of endpoint-to-tip lengths divided by the total number of retained tips, with each tip visited once in its own component. Let D be the joining length. Put d=D/2 and ρ=d/H. Under stationarity and detailed balance πᵢPᵢⱼ(x)=πⱼPⱼᵢ(x), summing the hidden root state gives

$$\sum_k \pi_k P_{ki}(x)P_{kj}(D-x)=\pi_i[P(x)P(D-x)]_{ij}=\pi_i P_{ij}(D).$$

This holds separately within each reversible site class if the class and generator are shared across the split. Mixing over classes preserves the identity. It need not hold for lineage-specific nonstationary generators or different genealogies. Because the sum alone is identified, d is an arithmetic mean, without an equal-length assertion. H is tip-weighted and includes shared paths repeatedly across different tips. It is not total tree length.

Define the effective pre-rate as D/[2(T−L)] and the post-rate as H/L. Both are path averages. If their ratio is a>0, then

$$T=L\left(1+\frac{\rho}{a}\right),\qquad \frac{\partial T}{\partial a}=-\frac{L\rho}{a^2}.$$

For a proposed earliest start B>L, the condition T≤B requires

$$\overline r_{pre}\ge q_B=\frac{D}{2(B-L)},\quad a\ge\frac{L\rho}{B-L},\quad f_{B,r_0}=\frac{q_B}{r_0}.$$

Only for r₀=H/L is f the intrinsic pre/post acceleration. Otherwise it is a fold contrast against an external reference. With distinct rates their sum must reach D/(B−L). For B≤L and positive D no finite rate suffices within that scenario. A startup delay δ reduces B−L by δ. At fixed D sensitivity to L is ∂q/∂L=q/(B−L). Thus short time budgets magnify age uncertainty. At fixed a the boundary in L is B/(1+ρ/a). For a cap on the average over both branches, compatibility requires the cap to reach q. This is necessary, with no assertion of attainable or historical rates.

A fixed-L bootstrap applies each transform to the paired draw (D,H) before summarisation. In first order, Var(log ρ)≈Var(D)/D²+Var(H)/H²−2Cov(D,H)/(DH). The actual tables use empirical quantiles rather than a Gaussian approximation. A profile-fit uncertainty interval cannot be borrowed from LG. Empirical quantiles use linear interpolation between order statistics.

## Fixed-branch likelihood approximation

For a clock path bₑ=Σⱼ Δtⱼ exp(yⱼ), use the stored unrooted tree order. Let b̂ denote the fitted vector, g and H_b its likelihood gradient and Hessian. Define u(b)=2 asin √[c(1−exp(−b/c))], c=19/20, J=diag(db/du), k=d²b/du² componentwise. Taylor expansion in δ=u(b)−u(b̂) gives

$$\Delta\ell_{quad}=\delta^\top Jg+\tfrac12\delta^\top[JH_bJ+\operatorname{diag}(g_i k_i)]\delta.$$

The inverse is −c log[1−sin²(u/2)/c]. Hence db/du=sin(u)/[2(1−sin²(u/2)/c)]. Near the upper transformed boundary, rounding dominates. A fully unknown child has likelihood vector 1 and P(b)1=1 for every stochastic matrix, proving exact invariance to its pendant length. This proof is independent of posterior sampling. At other branches full pruning uses a product over child conditionals, sums over states and mixes gamma categories before taking the log. The residual of exact and approximate changes tests shape after removing arbitrary additive constants.

## Matching the rate scale

For each stationary profile π and symmetric exchangeability S, set Qᵢⱼ=Sᵢⱼπⱼ for i≠j, set diagonal entries to negative row sums and divide by −ΣπᵢQᵢᵢ. Conditional category means rₖ have mean one. For counts nᵢⱼ of observed residue pairs, maximise

$$\sum_{ij} n_{ij}\log\left[\sum_c w_c\pi_{ci}\frac14\sum_{k=1}^4\{\exp(Q_c r_k b)\}_{ij}\right].$$

Each contrast averages b/2 over opposite-side pairs, then divides by its calibration age. Different kernels turn the same mismatches into different expected path lengths. Re-estimation is preferable to multiplying a complete panel by one empirical model ratio.


For an actual observed count X on m independent sites and two branches under deterministic Poisson intensities, Pr(X≥x)≤Pr(Pois(m(R₁+R₂)Δ)≥x). Inversion gives a one-sided confidence lower duration χ²(2x,α)/[2m(R₁+R₂)] for x>0. For x=0 use zero. Even without Poisson structure Markov gives probability ≤min(1,m(R₁+R₂)Δ/x) from an expectation ceiling alone. Neither applies directly to x=m times an estimated branch length. A uniform bound on the conditional event probability p per step also gives binomial domination by coupling to independent uniforms. None turns an expected ceiling into deterministic exclusion of all finite trajectories.

workflows/historical/speed/chrono.py instead maps each parent's joint bootstrap total through the monotone transform, retaining 2.5% and 97.5% quantiles and the fraction of transformed draws above nominal Earth age. This is a sensitivity calculation conditional on fixed rates, topology treatment and LUCA ages. It is not a posterior probability. Model uncertainty uses distinct rows without averaging. An age excess flag is an algebraic comparison using unrounded values. For extremely fast scenarios use duration_Gyr to avoid cancellation. Over fractions of a cycle the continuous approximation presupposes random phase or average opportunities. Synchronous complete cycles would require rounding up.

### Localisation and survival

Use Eigen's mutation and differential reproduction operator with common dilution. Divide offspring production by background output, aggregate off-peak offspring and suppress return. Columns of the unnormalised operator are (σQ, σ(1−Q)) and (0,1), Q=(1−μ)^L. Subtracting common continuous dilution shifts both eigenvalues equally. Equivalently normalise each discrete generation by mean output. For master fraction x this gives x′=σQx/[1+(σ−1)x]. Its nonzero equilibrium (σQ−1)/(σ−1) is positive exactly when σQ>1. The strict supremum is −expm1(−ln σ/L), approximated from above by ln σ/L with absolute error ≤(ln σ/L)²/2. At equality master abundance goes to zero. No positive abundance at the ceiling was assumed. A required fraction x₀ instead needs Q≥[1+x₀(σ−1)]/σ.

The 72 values and twelve calendars in workflows/historical/speed/grid.py give μ from 1.990066e−9 to 0.0667457. For daily replication the deliberately excessive any-hit envelope spans 2,180.615 to 6.83637e10 per Gyr. At 9.8 minutes the top reaches 1.00453e13. A 100 nt replicator cannot encode either complete factor. Even at 500,000 nt and σ=2 the any-hit rate is about 1.52 million daily-calendar units per Gyr. The engineered 531 kb syn3.0 genome (Minimal in the literature ledger) illustrates scale only. There is no measured Hadean σ or linked target length. A factor of 1000 relative to background need not imply 1000 daughters, since background can be almost sterile.

## Changing the landscape

With symmetric binary mutation and multiplicative fitness 1 and 1−s at each site the matrix is a tensor product of blocks [(1−μ,μ),(μ(1−s),(1−μ)(1−s))] in column notation. Positive blocks have simple leading roots and smooth marginal frequencies for interior parameters. The exact master frequency can be exponentially small while function persists. With back mutation b>0 in the two-class recursion add b(1−x) to its numerator. Zero is no longer fixed. Finite populations without return can lose the master by sampling even above threshold, with conditional one-step probability (1−x′)^N.

For an epistatic neutral network replace σQ by the spectral radius of the retained reproduction block if leakage is one way. Under independent fatal hits at m specified positions and no other load, viable output is B(1−μ)^m. Replacement needs at least one, irrespective of the frequency of any exact sequence. With external competition this alone does not imply persistence. Lethality need not remove every threshold (Lethal, Landscape, Wilke in ledger).

If two duplicates independently retain function with probability q, at least one survives with probability 2q−q². If both functions are required the probability is q². For independent modules of lengths Lᵢ each indispensable and inherited once, exact joint retention is still (1−μ)^ΣLᵢ. With cᵢ redundant draws per compartment it becomes ∏[1−(1−Qᵢ)^cᵢ], subject to assortment and extra copying costs. Recombination can regenerate classes, making the update frequency dependent. None licenses substituting a short module for a whole required system without a transmission model.

The any-hit calculation uses the fidelity inequality as an external restriction on a neutral reporter. A neutral reporter cannot simultaneously be a required exact master at those same positions. The numbers are relaxations, not simultaneous optima.

### Flux along a lineage

In an exchangeable constant haploid population the N parent copies each have neutral fixation probability 1/N by symmetry and eventual absorption. Nu proposals per generation therefore yield u eventual substitutions per generation at low mutation pressure in steady state. Diploids give 2Nu/(2N). The expected neutral changes on a sampled genealogical path also sum to gu over g generations without waiting for fixation. Under reproductive skew weight new origins by reproductive value. Variance effective size controls drift and need not count newborn copies.

## Codon kernel

workflows/historical/speed/grid.py enumerates each of 61 sense sources and every triplet destination. Copy each position unchanged with probability 1−μ, assign transitions κμ/(κ+2) and each transversion μ/(κ+2). Multiply across positions then sum over sense destinations with changed translation and average over sources. Stops are rejected to self in the reporter chain. Symmetry preserves uniform sense occupancy. For κ=1 the 549 directed one-step neighbours contain 134 synonymous, 23 stop and 392 missense edges. The first-order coefficient is 392/183. More generally the exact upper probability of any hit is 1−(1−μ)³≤3μ. Multiple hits within a copied codon produce at most one inherited endpoint change. This is a modern code assumption.

Applying Lee's E. coli estimate with continuous daily division gives 241.065 any-hit and 172.127 sense changes per site per Gyr. A fixed mobile subset f with the same kernel and invariant complement yields exactly f times the latter expectation. For changing backgrounds replace this with a time average of Σᵢ πᵢ(t) Σⱼ Mᵢⱼ(t) Aᵢⱼ(t) 1[aaᵢ≠aaⱼ], where A is a specified retention probability on a path. In fixation models use N Pfix in place of A, which can exceed one. Neither a single measured tolerance nor a present occupancy supplies that average.

## Selected variation

For haploid Wright–Fisher diffusion with drift sx(1−x), variance x(1−x)/Ne, solve p″+2Ne s p′=0 at absorption boundaries 0,1. Thus p=(1−exp(−2Ne sx))/(1−exp(−2Ne s)). Start at 1/N for one new uniformly located copy. Integrate N u(s)p against the mutation measure, counting each target once. Tables set N=Ne as a sensitivity convention. The V bottleneck is a census observation only. Under variable size even the ideal drift equivalent is a harmonic mean, not the peak census.

At N=10⁴ and s=.01 the diffusion predicts 198 times neutral flux per beneficial opportunity. At U_b=10⁻⁸ per target the waiting flux is 1.98e−6 per generation. The logistic transit from 1/N to 1−1/N takes 2 ln(N−1)/s≈1842 generations. Expected overlapping establishments are .00365, rising to 3.65 at U_b=10⁻⁵. The latter isolated-sweep estimate is rejected. The 0.1 overlap flag is a diagnostic, equivalent to about 9.5% risk under Poisson arrivals. Competing targets elsewhere increase overlap. Strong linkage limits independent sweeps, while multiple changes can travel on one winning background. For comparable weak effects and large asexual populations the Desai–Fisher travelling-wave heuristic gives log-fitness speed of order s²[2 ln(Ns)−ln(s/U_b)]/ln²(s/U_b) in its multiple-mutation regime. Division by s estimates driver counts only with equal additive log effects. Recombination at fraction c leaves linkage probability (1−c)^t without reassociation across t transmissions. If c t is large, independent-locus flux may be appropriate. Standing frequency x instead uses p(x), allowing a response without a new origin. Conversion of fraction h from donors differing at fraction δ contributes hδ expected endpoint mismatches per cycle under random sampling. Imported history needs a local genealogy before inclusion in a duplication clock.

At s=−10⁻⁵ and N=10⁴ the relative flux is 0.90334. For irreversible independent losses with log cost a and flux K, aKt consumes a log reserve ln B in expectation. The table gives this formal time per site, treating weak s as log fitness and allowing recurring losses. Divide by target length for equal independent liabilities. Zero after numerical underflow is flagged. At reversible balance with forward and compensatory rates k and c the inferior occupancy k/(k+c) is stationary while total flux 2kc/(k+c) persists. Costs depend on occupancy and absolute reproduction. A finite fitness reserve cannot bound cumulative reversible change.

### Conditional costs of substitution

For a haploid sweeping allele with relative viability 1 against exp(−s), mean viability w gives x′=x/w. Summing −ln w over a sweep telescopes to ln(x_final/x_initial). This is a log load. For small loss 1−w it approximates the fraction killed each generation. Stronger selection shortens transit but leaves integrated log load unchanged between specified endpoints. The relation assumes a fixed reference and no repeated introduction.

Haldane's illustrative 30 population equivalents divided by a budget of 0.1 population equivalent per generation gives 300 generations per replacement. With k candidates per adult and fraction φ of deaths selective, the count budget is φ(k−1) per adult. At k=2 the same cost takes 30 generations if φ=1, versus 300 at .1. This calculation holds cost fixed and differs from a multiplicative log budget. See Haldane, Ewens and Load in the ledger for the assumptions behind selective deaths and finite population accounting.

If independently segregating loci have multiplicative survival, mean viabilities multiply at linkage equilibrium. Constant replacement with B potential offspring gives Σ−ln wᵢ≤ln B. Integrating, completed hard sweeps from x₀ to one average at most ln B/ln(1/x₀) per generation, apart from boundary cohorts. For B=2 and x₀=10⁻⁶ this is 0.05017 genome-wide, or 1.254e−4 per residue if all spent on 400 residues, about 45.8 million per Gyr under granted daily replication. This budget allows overlapping sweeps but does not guarantee supply or feasible instantaneous mortality. No finite B permits every schedule. A single contest on linked haplotypes can move m alleles at one cost. Soft local competition can redistribute parentage without lost global output. Density regulation can absorb losses that would otherwise occur. Fisher's selection component of mean fitness change depends on additive variance under the chosen scale and does not bound neutral passengers or environmental deterioration (Price).

V found 14 of 27 translation-module candidates fixed, excluding amplifications. Thus competing sweeps are empirically relevant. Even a strict adaptive cap K_A gives a total cap K_A/f_A only given a positive lower bound f_A on adaptive fraction. No such EF fraction was identified.

### What the bits measure

Shannon entropy H=−Σp log₂ p counts uncertainty. For candidate parents with frequencies p and relative expected reproduction w of mean one, selected frequencies q=pw give relative entropy D(q||p)=E_q log₂ w≤log₂ E_p w²=log₂(1+CV²) by Jensen. If w≤B then also D≤log₂ B. B here bounds relative reproductive weights, requiring equal absolute normalisation before using an offspring budget. At CV=.1 this gives .01436 bits per draw. For N conditionally independent parental draws the path divergence from the matching neutral kernel adds across draws and times by the chain rule. Observing only descendants after a shared mutation channel cannot increase it. At N=10⁴, B=2 the B-only path budget is 10⁴ bits per generation. This concerns a distribution of histories. Under a mixing mutation operator with contraction η<1 and additive injected budget C, I′≤ηI+C implies equilibrium I≤C/(1−η). Neither η nor C has been measured for ancestral EF.

Worden and the postscript concern selected phenotypic information and dispute the additivity needed for a recombination argument. The population information treatment in Information uses a neutral reference. Our inequalities specify their own observable. Functional rarity −log₂ Pr_reference(activity above threshold) additionally requires a sequence ensemble, environment and assay.

EF-Tu delivers aminoacyl tRNA and EF-G promotes translocation. Shared GTPase architecture, different domain complements and ribosomal interfaces support differentiation. See [GTPase review](https://pmc.ncbi.nlm.nih.gov/articles/PMC3165542/) and K2. Neither their current functions nor the restricted alignment supplies a starting phenotype, functional volume or minimum bits per replacement. A neutral two-state chain with flip probability u has expected cumulative gu changes and stationary entropy one bit with zero divergence from neutrality. Conversely V15V changes fitness without amino acid change. Thus no positive universal information increment per EF substitution follows.

### A necessary power test

Let N adults share usable power P, each requiring maintenance p and producing B potential descendants per nonoverlapping cycle τ seconds at cost E each. Necessarily P≥N(p+BE/τ) under this replacement convention. For net biomass doubling use one new cell equivalent instead. Build estimates at 298 K are 3.69e−12 J for syn3A and 9.54e−11 J for E. coli. Power gives 190 zW as a fitted low maintenance value. Combining these unmatched proxies grants a daily net requirement of 4.29e−17 or 1.104e−15 W, 226 or 5,812 times that maintenance term. No synthesis is funded when supply equals maintenance. No ancestral minimum follows from these modern models.

For illustration a 10⁻¹⁰ W patch with 10⁴ adults gives 10⁻¹⁴ W each. At B=2 and the larger cost τ must exceed about 19,080 seconds (5.30 h). Increasing N to 10⁶ makes the same limit 22.1 days. Lost City H₂ observations have median 9 mM (Hydrogen). With fluid throughput F litres/s, capture efficiency ε and usable free energy magnitude ΔG joules per mole H₂, supply is at most .009 F ε ΔG W if H₂ alone limits. Concentration without sustained throughput, reaction partners, temperature and capture cannot bound ancestral power.

Partition costs as E_other+L e_nt+L c_proof(μ)+A e_aa/(1−e)^j for A required residues in length-j chains if any mistranslation of probability e per residue forces complete replacement. This geometric retry model gives a factor 1.49 for j=400,e=.001 and 55.7 at .01. Relaxing quality control changes this factor. An illustrative proofreading scheme rejecting fraction r of candidate additions costs e_attempt/(1−r) per accepted addition, with final error u₀(1−r_wrong)/(1−r). At raw u₀=.001, rejecting 99% of errors and no correct bases gives μ≈1.001e−5 at 1.001 times attempts, before proofreading overhead. There is no calibrated ancestral error-cost curve. Do not add component estimates on top of an inclusive build cost.

The joint screen holds the larger build allowance fixed for all L and μ, as a hypothetical constant body budget. With m fatal positions successful output is Bq, q=(1−μ)^m. Required B lies in [1/q,(P/N−p)τ/E]. Additional hard selection with mean survival w requires Bqw≥1, leaving log budget ln(Bq). For L=5 million, m=4.5 million and μ=10⁻⁶, B=2 leaves only 0.0222 viable offspring. At m=500,000 output is 1.213, enough in mean before further burdens. Stochastic extinction is possible even there. Neither power feasibility nor this output screen implies an organism can be built.

### Reading the ledger

We use the following classes. 1 measured, 2 independently inferred, 3 theoretical, 4 modern extrapolation, 5 deliberately permissive, 6 speculative and 7 unresolved. Classes describe use here. The original observation can be measured while its ancestral application is class 4. Sensitivity grids are not probability distributions.

Continuous activity excludes dormancy, interruption, establishment and recovery. No temporal allowance has been made for the emergence of the ancestral molecular machinery itself. We retain daily division because it affords ancestral evolution greater latitude under energy limitation. Compared with a once-yearly lineage at 10% duty and 1% mobile sites, uninterrupted daily copying with all sites mobile multiplies the same neutral reporter expectation by 365,250 and divides its minimum interval by that factor. This is a controlled comparison with unchanged chemistry. It does not also multiply by population size, selection, information gain or a second redundant copy. Two descendant branches already enter the denominator.

The only screened power and load combinations are in joint_biophysical_constraints.tsv. Neither fastest division nor smallest L has automatic biological standing. An empirical percentile, a selected simulation parameter and a physical limit carry different interpretations even when chronology uses the same arithmetic.

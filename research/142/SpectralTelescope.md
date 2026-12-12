# Erdős #142: amortize observed information, not the length of one branch

**Status: partial, three-term case.** Continued from [RelativeSpectrum](RelativeSpectrum.md). This note proves an actual multi-stage bound for observations on a complete partition tree, gives a counterexample to the analogous bound on an arbitrarily selected branch, and tests a midpoint-moment alternative. The Riesz-product input is the usual [local Chang method](https://msp.org/apde/2012/5-3/apde-v5-n3-p05-s.pdf). For established high-moment density increments with genuine Bohr geometry see [Bloom–Sisask](https://msp.org/ent/2023/2-1/ent-v2-n1-p02-p.pdf) and [Raghavan](https://arxiv.org/html/2603.27045v3). No general extremal bound is improved here.

## 1. Charge a batch to the information actually revealed

Start with a finite carrier K, P uniform on K, Q uniform on the nonempty A∩K. Assume a nonnegative majorant from RelativeSpectrum at this node, giving a reference probability P0 with P≤exp(κ) P0 and Fourier support Σ. Λ is a list of k frequencies dissociated relative to Σ; bλ=|E_Q χλ−E_P χλ|, with bλ≥δ>0. Observe simultaneously the q-arc bins of each phase, with q≥16π/δ; call the complete observed label Y. The parent partitions into all its nonempty observation cells, not just one favorable cell. Write D_Y=D(Q_Y||P_Y). Then

    k δ² ≤ 32 D_Y + 48 κ.

In fact let aλ=|E_Q χλ|, take unit ζλ aligning its expectation, and form the Riesz product W=product(1+(aλ/2) Re(ζλ χλ)). As in RelativeSpectrum, E_(P0) W=1, E_P W≤exp(κ), and E_Q log W≥sum aλ²/4. Replace the phase in each factor by its arc midpoint, yielding an exactly Y-measurable positive W'. With u=π/q, the log changes in absolute value by at most u sum aλ: the base real coordinate moves by ≤u and log has derivative at most 2 over the factor range [1/2,3/2]. Thus the probability proportional to W' P_Y gives

    D_Y ≥ sum aλ²/4 − 2u sum aλ − κ
        ≥ sum aλ²/8 − 8k u² − κ.

The same Riesz-product estimate directly for P relative to P0 gives sum |E_P χλ|²≤4κ. Now sum bλ²≤2 sum aλ²+2 sum |E_P χλ|²≤16D_Y+24κ+128ku². Substitute u≤δ/16 and absorb half of kδ². The entropy being charged is that of the **new observation**, not the remaining divergence of Q from P on the entire current region.

**Exact soft version.** Instead observe independent binary values Lλ conditional on X, of mean Re(ζλ χλ(X)), with the phases ζλ chosen from Q as above. On output labels use product(1+(aλ/2)Lλ). Under P its expectation is E_P W (by conditional independence); under Q its expected log is at least sum aλ²/4. Thus kδ²≤8D(Q_L||P_L)+16κ. This exact observation needs only binary outcomes, but its children are generally weighted posterior measures rather than smaller convex carriers. The counting argument below needs the deterministic version and cannot be applied to soft support sizes.

## 2. A global entropy and volume bound

Take uniform P_* on K_* and uniform Q_* on A∩K_*; write α_*=Q's defining relative density, i.e. |A∩K_*|/|K_*|. In a finite deterministic partition tree, let v range over internal cells with positive Q_* mass and q_v, k_v, δ_v, κ_v be the corresponding quantities of Section 1. At a node use the restrictions of P_*,Q_* normalized to probabilities. If a node contributes no new modes it can be omitted from this charge; for the volume bound below assume its split has at most q_v^{k_v} children, in particular no additional uncharged subdivision. Let D_v be the divergence of its next label. Along a sampled path of Q_*,

    E_Q sum_v D_v = D(Q_leaves || P_leaves) ≤ log(1/α_*).

This is the finite entropy chain rule: the child probability ratios multiply to the leaf ratio, and grouping the expectation by parents gives the identity. The last bound follows from restricting the likelihood ratio 1_A/α_* to the partition, or simply from Q_*(leaf)/P_*(leaf)≤1/α_*. Consequently

    E_Q sum_v k_v δ_v² ≤ 32 log(1/α_*) + 48 E_Q sum_v κ_v.

In particular if κ_v ≤ k_v δ_v²/96 at each visited parent, the rightmost error is absorbed, giving E_Q sum_v k_v δ_v²≤64 log(1/α_*). A near-lossless positive majorant as in RelativeSpectrum can reduce κ on a regular box, but its larger multiplier bandwidth also changes which modes are dissociated; one must check both requirements together. Alternatively a summable weighted budget on κ_v suffices. No common Σ across stages is required.

The **expected spatial cost** satisfies another exact bookkeeping identity. Write p_v, q'_v for the child distributions under P and Q. The Q-average logarithmic depletion in cardinality at one step is

    E_(q'_v)[−log p_v] = H(q'_v) + D_v ≤ k_v log q_v + D_v.

The left side telescopes along a path into log(|K_*|/|K_leaf|). Hence if log q_v≤L δ_v² and the majorant penalty is absorbed as above, then

    E_Q log(|K_*|/|K_leaf|) ≤ (1+64L) log(1/α_*).

Here L can be taken as δ_min^(-2) log q_max when those bounds apply. This contrasts with selecting a thin path for which neither expected bound applies.

One conditional stopping consequence: assume the tree can be constructed until every terminal region has density <α_*/2 or at most M points. The low-density leaves have total Q mass at most 1/2, since each has Q(leaf)≤P(leaf)/2 and they are disjoint. Therefore

    log(|K_*|/M) ≤ 2(1+64L) log(1/α_*).

This is only a reduction. We cannot presently construct such a tree for all progression-free A with the simultaneous regularity, mode strength and termination needed for a better asymptotic bound. With the presently available single-mode threshold, L is far too large; high-moment increments are needed to change that scale.

### A profitable single branch, when the structured children exist

The expectation argument does not control an arbitrary branch, but one can choose a profitable one. At a node of density α put L_0=log(1/α), with D_v>0, and let R be its number of nonempty children. The Q-weighted average of child log gains log(α_child/α) is D_v. Each gain is at most L_0. Consequently the children with gain at least D_v/2 have Q-mass ≥D_v/(2L_0): the other gains are bounded above by D_v/2. Some good child therefore has Q-mass at least D_v/(2R L_0) and P-mass at least α D_v/(2R L_0). Its log density gain is at least D_v/2. Under κ_v≤k_vδ_v²/96 this is at least k_vδ_v²/128, so the sum of k_vδ_v² along a branch chosen this way is at most 128 log(1/α_*). This yields an explicit **unweighted** productive-branch budget, including a simultaneous size guarantee. It cannot be used recursively unless a good child also admits the appropriate spectral majorant and midpoint-counting geometry; its phase-bin center need not be the phase of any point, and a density boost obtained by replacing the child is not automatic.

## 3. Why an arbitrary nested chain need not amortize, even with exact references

Take distinct odd primes p_i≥37 and G=Z/2 × product_(i=1)^T Z/p_i (cyclic by CRT). Let K_j be the subgroup on which the first j prime coordinates vanish, leaving the binary coordinate free. Each K_j is realized by small zero-centered phase windows. Take H_j=1_(K_j) itself: κ_j=0 and the Fourier support is the subgroup spanned by the first j coordinate characters. Define A by the first nonzero prime coordinate x_i: accept if it is one of the (p_i−1)/2 nonzero residues closest to zero (resolve the last tied pair arbitrarily). If every prime coordinate is zero, accept exactly when the binary bit is 0. By backward induction the density is exactly 1/2 in every K_j.

Nevertheless at K_j the next coordinate character is outside the old span, is a relative-dissociated singleton, and has P-mean zero. Its Q-mean is (2/p)[1/2+sum_(r∈S) exp(2πir/p)] where p=p_(j+1). The real sum is at least floor(p/6)−1: symmetric residues up to p/6 each contribute cos≥1/2, other symmetric included residues have nonnegative cosine, and the possibly unmatched boundary residue costs at most one. The resulting amplitude is ≥1/3−3/p≥1/4. Thus the unweighted sum of squared fresh amplitudes along this nested chain is at least T/16 at constant remaining divergence log 2. The exception is important: A need not be progression-free, and the chosen zero branch has no density increment. This disproves an unrestricted deterministic-chain entropy inference, not amortization for some specially chosen profitable branches or a theorem about all AP-free sets.

### Independent obstruction: child geometry can lose the low-bandwidth majorant

Fix an integer q≥128, h=1/q and arbitrarily large prime N. Start with K=Z/N and two fresh modes 1,2 (they are dissociated relative to {0}, since the nonzero signed sums are ±1,±2,±3). Observe q equal arcs for each, with independent shifts. Choose the arcs [0,h) for phase θ=x/N and [−h+ε,ε) modulo one for phase 2θ, where ε=2(floor(sqrt N)−1/2)/N<h. Their intersection in θ is [0,ε/2), containing L=floor(sqrt N) points for prime N large. Both observed widths remain exactly h. If a nonnegative H is ≥1 on this child and has Fourier support in Σ, Fourier inversion and |Hhat|≤EH give 1≤|Σ| EH. Hence the normalization relative to the child's mass is C≥N/(L|Σ|). Any fixed old coefficient box |c_i|≤B in modes 1,2 has at most 6B+1 frequencies. Therefore C≥N/[L(6B+1)], diverging for fixed B, even though parent and arcs have fixed complexity. To keep C bounded requires expanded bandwidth Ω(N/L).

For an AP-free example, take A inside this tiny cell to be all numbers with only digits 0 or 1 in s base-four positions, with 4^s≤L. It is integer AP-free by the no-carry argument and cyclic AP-free for large N since 2L<N. Both frequencies tend to centered amplitude 1 on the parent: the P-means vanish and their phases on A are at most 2L/N in circle coordinates. This fixed joint partition has all its Q-mass in the thin cell, so it is its only density-increasing child. The example does not rule out choosing different phase offsets or observations adaptively. It rules out automatic inheritance of a low-bandwidth majorant under productive simultaneous binning, even for AP-free A. Recentering a narrow child and paying its bandwidth is different: it can change which subsequent modes count as fresh.

A quantitative partial repair is available. For a shifted phase box K of radii r_i, let B be the zero-centered box with the same phases and radii, and write M=|B|/|K|. A signed product-bin preimage now injects into B rather than into K. If the enlarged K of radii (1+τ)r_i has at most (1+ε)|K| points, rerun RelativeSpectrum's convolved majorant proof with η=ε/(64 d 10^d max(1,M)). Inside the enlarged K nothing changes; outside it the product-bin error is multiplied by M, which is paid for in η. Hence C≤1+4ε, with m_i=ceil(1/(ητr_i)). This proves inheritance with an explicit distortion and bandwidth tradeoff, not uniform inheritance. If a child retains the old tests and only adds bins, its zero-centered comparison box is contained in the old one; the distortion increases by at most the inverse fraction of the parent retained. The profitable-child estimate puts an explicit, but possibly large, ceiling on this price.

## 4. A different test: moments of the midpoint profile

In an odd cyclic group, fix nonempty 3-AP-free A, |A|>1. Let q(y) be the number of ordered distinct pairs in A with midpoint y, divided by |A|. Then 0≤q≤1, q=0 on A, and μ=E q=(|A|−1)/N. For p>1 Hölder gives E q^p≥μ^p/(1−α)^(p−1), where α=|A|/N. Thus an upper moment strictly below that level would certify a progression; this threshold is sharp solely from the support restriction (a constant profile off A attains it).

Choose m pivots independently and uniformly from A. The pivot x excludes the midpoints (x+z)/2 with z∈A distinct from x; none lies in A. The expected excluded density is exactly E[1−(1−q)^m]. Since (1−q)^m≤1/(1+mq), by Cauchy–Schwarz this is at least

    E[mq/(1+mq)] ≥ m μ²/(μ+m E q²).

Let J=E q²/μ² such that J≥1. Taking m=ceil(1/μ) removes at least 1/(1+J) for some realized set of pivots, while retaining every member of A. The remaining carrier has relative density at least α(1+1/J). The number of pivots needed for a constant deletion fraction is necessarily Ω(1/α) for this construction, since each pivot excludes at most |A|−1 points. This gives a genuine finite density increment without selecting any individual Fourier frequency. But the new carrier is the complement of a union of translates of a dilated copy of A (with each pivot's diagonal omitted). We have not shown that it stays in a class with a useful count of midpoints on the next step.

There is a spectral certificate on the other side. For f=1_A let q_+ include diagonal pairs with the same normalization, so q_+=(f*f)(2y)/α in normalized convolution notation. Parseval gives α² E q_+²=sum |fhat|⁴. If E q_+²≥K α², then max_(ξ≠0)|fhat(ξ)|≥α^(3/2) sqrt((K−1)/(1−α)) by bounding the fourth-power sum outside zero by max² times α−α². In particular a large J gives K≥J(1−1/|A|)²; q_+≥q. The low/high moment split thus trades either a carrier-reconstruction problem or a frequency-selection problem, rather than resolving both at once.

## 5. Recover the lost center from the full multiplicity histogram

There is an exact alternative to following the off-diagonal moment hierarchy. Let M(y) count **all** ordered pairs, including the diagonal, with midpoint y in an odd cyclic group (or over integer centers of an interval). Pair reversal matches off-diagonal pairs; the only unpaired pair is (y,y), present exactly at y∈A. Therefore M(y) is odd exactly at y∈A. If H(j)=#{y:M(y)=j}, then

    |A| = sum_{j odd} H(j),
    directed nontrivial progressions = sum_{j odd} (j−1) H(j).

Thus even the **unlabelled exact histogram** recovers the triple test and the number of points. The histogram can be recovered from all moments of orders 0 through the maximum possible multiplicity by invertibility of the Vandermonde matrix on the distinct integer multiplicities. This does not say few moments suffice. For an exact countertest, double the two homometric sets in [Incidence](README.md), i.e. multiply every element of {0,1,4,5,11,13} and {0,1,2,6,10,13} by 2 and use the same containing interval. All pair sums are now even. Their first M moment is |A|² for both; their second M moment is the additive energy, which equals the sum of squares of ordered difference counts by rearranging a+b=c+d as a−c=d−b. Homometry thus makes the second moments equal, although the first set is AP-free and the second contains two undirected three-term progressions. First and second moments cannot implement exact center recovery. In fact an exact search found a stronger collision: in Z/23 the six-point sets {0,2,3,5,9,11} and {0,2,3,4,6,11} give raw moment sums (36,90,270) through order three. Their directed nontrivial counts are 0 and 8 respectively. Distinct fourth moments separate this pair only; they are not shown to suffice in general. The obstruction persists at arbitrarily large scales: take independent t-digit products in radix 23, viewed in Z/23^t. Pair-sum digits are at most 22, so their full multiplicities factor; multiplication by 2 permutes the midpoint labels. Consequently the first three sums match at (36^t,90^t,270^t). Each progression equation also separates digit by digit, since the digit defect lies in [−22,22] and its residue must be zero. The first family stays AP-free; the second has 14^t−6^t directed nontrivial triples. A separate 11-point pair defeats even four moments: in Z/79 take {2,4,9,10,22,26,28,32,33,37,39} and {0,3,7,13,18,19,21,23,28,36,39}. Both give (121,367,1363,5851) yet their directed nontrivial counts are 0 and 16. Radix 79 gives the same factorization and amplifies the second count to 27^t−11^t. These are exact counterexamples to using only those moments as a universal detector, not to using them with extra information.

### A finite signed hierarchy with rigorous truncations

Write S_j=sum_y binom(M(y),j). Binomial expansion of (1−(−1)^m)(m−1)/2 gives the exact identity

    directed nontrivial progressions
      = sum_{j≥3} (−1)^(j+1) (j−2) 2^(j−2) S_j.

The sum is finite. To check the coefficient, expand (−1)^m=(1−2)^m and use m binom(m,j)=j binom(m,j)+(j+1)binom(m,j+1). For each fixed m≥3 the unsigned terms a_j=(j−2)2^(j−2)binom(m,j) are unimodal: their successive ratios 2(j−1)(m−j)/[(j−2)(j+1)] decrease. Before a maximum term, an even partial sum is ≤0 by pairing 3 with 4 and so on; an odd partial sum is ≥a_3≥m−1 by pairing 4 with 5 and so on. At or after a maximum term, the omitted tail alternates with nonincreasing absolute values, so its sign is the sign of its first term. Thus even truncations give lower bounds and odd truncations give upper bounds pointwise; m≤2 is trivial. Summing yields, for example, the finite positivity test 2S_3−8S_4>0. These signed factorial moments are distinct from the coarse raw second-moment certificate.

### Exact recovery from only logarithmically many moment orders

The coefficient at order j has 2-adic valuation j−2+v_2(j−2). In particular every term of order j≥R+2 vanishes modulo 2^R. The first R+1 raw moments (with the cardinality of the midpoint domain supplied) determine the first R+1 factorial moments, since binom(m,j) is a rational polynomial of degree j evaluated exactly. They therefore determine the directed progression count modulo 2^R. This count is at most |A|(|A|−1) (one midpoint per ordered distinct pair in the odd cyclic setting or the interval). Choose R=ceil(log2(|A|(|A|−1)+1)) for |A|≥2. The unique representative in [0,2^R) is the exact count. Thus exact recovery needs only O(log |A|) global moment orders, not the entire multiplicity histogram. This is an information reduction, not a bound on the time needed to compute those exact moments or a general asymptotic bound. More generally agreement of raw moments through order r≥2 forces directed counts to agree modulo 2^(r−1). The four-moment collision above is consistent with that divisibility.

**Odd-length extension.** For k=2s+1≥3 in a finite integer interval, let M_s(y) count integer steps d with y±id∈A for every 1≤i≤s, deliberately omitting the center requirement. Every nonzero witness is paired with −d, while d=0 is allowed exactly at a center in A. Thus the same parity and factorial identities apply to M_s and recover the number of directed genuine k-term progressions. The bound |A|(|A|−1) still holds using the ordered pair y−d,y+d. The same argument works in odd cyclic groups counting nonzero steps; if distinctness of all terms is required, the allowed nonzero steps must be restricted to orders at least k. For even k there is no such center condition with a unique diagonal parity marker, and this argument does not supply one.

## 6. Next test

For the tree route, look for observations which simultaneously charge significant divergence, retain a useful midpoint-counting geometry, and keep the total loss of volume small. For the moment route, approximate the pivot masks only insofar as needed to recover the next midpoint test, not to recognize A exactly. The proof of this document includes neither of those structural recovery lemmas.

The Lean file verifies the finite absorption, additive chain budget and stopping arithmetic only. The test script includes rational finite partition identities, checks the CRT construction through product factorization, and enumerates finite pivot deletion distributions. The analytical entropy inequalities, arithmetic character calculations and general reductions are written proofs.

Reproduce with Lean 4.19.0 and Python 3:

    lean -DwarningAsError=true research/142/SpectralTelescope.lean
    python3 research/142/verify_spectral_telescope.py

Seven Lean kernels compile without sorryAx. The script checks 511 finite targets for the tree identity, 162 exact pivot distributions, the prime-coordinate chain, both moment collisions (including radix amplification), 14,278 truncation inequalities, and 1,936 single-multiplicity residue tests.

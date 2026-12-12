# Erdős #142: residual energy, signed leakage, and a two-axis density increment

**Status: partial, k=3.** This note continues [the band and centering analysis](Spectral.md). It closes a full proof loop back to the classical Roth-order upper bound, not to a new asymptotic. It also explains why a residual-only progression count does not suffice on dyadic quotients.

## 1. One binary refinement charges only fresh energy

Let f be the indicator of a finite set of normalized mass alpha, let P be a partition, and put g=E(f|P), h=f−g. If |hat h(chi)|≥epsilon, rotate the phase so E(h Re chi)≥epsilon. Because E h=0, integrating indicators of the sets {Re chi>u} for −1≤u≤1 gives this correlation. Some one threshold S therefore satisfies |E(h 1_S)|≥epsilon/2. Refine each old cell by S and its complement, writing g' for the new conditional mean. Since S is measurable for the refinement, E((g'−g)1_S)=E(h1_S). Cauchy–Schwarz gives ||g'−g||₂≥epsilon/2.

Conditional expectation makes the increment orthogonal to the old model, and the new residual orthogonal to the new model. Thus ||g'||₂²−||g||₂²=||g'−g||₂²≥epsilon²/4. The total energy is ≤||f||₂²=alpha, so after at most floor(4alpha/epsilon²) such refinements the residual has no Fourier coefficient strictly larger than epsilon. The proof uses one binary phase cut per increment; it does not pay again for a feature already measurable in the partition.

On an odd cyclic group or product of odd cyclic groups, the normalized three-term count T obeys

    |T(f)−T(g)| ≤ 3 alpha ||hat(f−g)||∞.

Telescope the three factors one at a time; in Fourier, multiplying the index by −2 permutes the group, so any factor may pay its sup norm while the other two pay their L² norms, each at most sqrt(alpha). Thus an AP-free indicator has a structured model whose three-term count differs very little. The theorem does **not** give a lower bound of order alpha³ for every such model. That missing step cannot simply be replaced with positivity of g: a nonnegative function can itself be supported on an AP-free set.

## 2. Dyadic quotient: exactly one signed mixed term survives

Work in Z/(2^n), and take g=E(f|x mod 2^j) with j<n (the full partition gives zero residual). Put q=2^(n−j) and h=f−g. The spectrum of g is on multiples of q and that of h is on the complement. In the formula T(f)=sum_xi hat f(xi)² hat f(−2xi), if xi is a multiple of q then all factors lie in g. Otherwise the two outside factors lie in h. The middle factor lies in g exactly on the single boundary band (q/2 divides xi but q does not). Therefore

    T(f) = T(g) + T(h) + sum_{xi in the boundary band} hat h(xi)^2 hat g(−2xi).

This is a signed count, not a statement about separate magnitudes. In dyadic conditional-mean iteration every single newly added band has T(h)=0; its effect is the mixed boundary term. Repeated raw coefficients need not record any progress: where all dyadic slice densities are exactly flat, successive conditional means and their signed counts agree. The algebraic band test is checked in Lean.

**Exact counterexample.** On Z/8, f=1_{0,1,6} and g the conditional mean modulo 4 give T(f)=3/64, T(g)=7/128, and T(h)=0. The signed mixed term is −1/128. An estimate that only tracks the count of the pure residual misses the full discrepancy.

**Amplification.** Choose a large power of two L and a 3-AP-free C⊂[0,L/32) of Behrend size. Let B₀=C union (C+3L/4) and choose a translate B₁=L+(C+z mod L)⊂[L,2L). Both pieces are AP-free: the midpoint of a pair spanning the components of B₀ lies in its gap, and the cyclic translate defining B₁ preserves freedom. For x∈C, y∈C+3L/4 the value 2y−x lies in [L,2L); averaging z gives a choice with at least |C|³/L such mixed APs in B=B₀ union B₁. Embed B modulo M=8L; its midpoint equations unwrap. Every nonconstant B-AP has endpoints of opposite colors, since a same-color endpoint pair would have both its midpoint in that interval and hence a monochromatic AP. Lift B₀ unchanged and B₁ by +M in Z/(2M); parity of the lift kills every one of these projected APs, while a projected trivial AP cannot give a nontrivial lift because only one lift per residue was selected. For its indicator f and g=E(f|x mod M), alpha=3|C|/(2M), T(g)≥(8/27)alpha³, but T(f)=alpha/(2M) and T(h)=0. Thus even at Behrend-scale density a boundary term of order alpha³ may be the entire discrepancy. Behrend is used only for the size of the construction.

## 3. Closing a known upper-bound loop with two-axis boxes

This derives the classical [Roth](https://doi.org/10.1112/jlms/s1-28.1.104) order O(N/log log N) by closing the loop through boxes rather than asserting a stronger new bound.

Let Q=[0,n₁)×[0,n₂) with volume V and A⊂Q free of coordinatewise nonconstant 3-APs. Write alpha=|A|/V. Embed Q in G=Z/(2n₁+1)×Z/(2n₂+1), set beta=V/|G| and r=1_A−alpha 1_Q. Midpoint congruences unwrap coordinatewise. Hence T(1_A)=alpha beta²/V. In each full interval the ordered endpoint pairs with even sum contribute at least half of all pairs, so T(1_Q)≥beta²/4. Telescope the triple count around alpha 1_Q. Since the other L² factors each cost at most sqrt(alpha beta), |T(1_A)−T(alpha 1_Q)|≤3alpha beta ||hat r||∞. For alpha²V≥8 we get a mode whose unnormalized correlation in Q is at least eta V, eta=alpha²/24.

For each axis i choose by pigeonhole an integer stride d_i≤Q_i=floor(sqrt(n_i)) such that ||d_i theta_i||≤1/Q_i, where theta_i is the corresponding frequency. Partition each residue chain into full blocks of K_i=floor(eta Q_i/100) terms and tails. If min(n_i)≥(9600/alpha²)², then K_i≥alpha² sqrt(n_i)/9600. The products of full blocks miss at most 2 eta V/100 cells. In each complete box the phase differs from a fixed phase by at most 4 pi eta/100, by the two axis bounds. Since |r|≤1, the sum of absolute deviations of the full boxes is at least (1−(2+4pi)/100)eta V. Their signed total is ≥−2eta V/100 by the zero mean of r. Therefore some box has density at least alpha+eta/4=alpha+alpha²/96. Reindex the two sides by their strides: the affine reindexing preserves the coordinatewise APs.

Iterate. With alpha₀ the initial density and L_t the log of the smaller side, as long as the step is admissible,

    L_(t+1) ≥ L_t/2 − ell,    ell=log(9600/alpha₀²),
    1/alpha_(t+1) ≤ 1/alpha_t − 1/97.

For T=ceil(97/alpha₀), if L₀≥4 ell ·2^T then L_t≥2ell through all T steps, so all are admissible and the reciprocal becomes nonpositive, impossible. Thus log log(min(n₁,n₂))=O(1/alpha₀). Embed [0,N) into a square with side ceil(sqrt N) by the low and high digits. Its density falls by at most a factor four, and a coordinatewise nonconstant AP gives a nonconstant integer AP because the encoding is injective and affine. This proves r₃(N)=O(N/log log N).

**Sharper conditional route.** If each large free box of density alpha has a mode of size ≥c alpha² for which both axes admit strides d_i≤C alpha^(−κ) and ||d_i theta_i||≤d_i/n_i, use K_i=floor(c alpha² n_i/(100d_i)). The same tail and phase estimates now yield a density increment and lose only O(log(1/alpha₀)) in the log of the smaller side, per step, rather than halving that log. Iteration would give alpha₀≪log log n₀/log n₀. This joint low-denominator hypothesis has not been proved here; even this conditional bound is not advertised as competitive with the best known ones.

## 4. A positivity bound for finite phase partitions, and its cost

There is an elementary partial answer to modeled positivity. Suppose g≥0 is constant on cells obtained by at most r octant tests of phases {xi x/N} on integer representatives x of Z/N. Within any cell, partition the endpoints further by the parity of x and by the parities of all integer parts floor(xi x/N) tested on its path. This gives at most 2^(r+1) pieces. Two endpoints from the same piece have an integer midpoint in the original cell: each relevant fractional phase of the midpoint is the average of the two phases already in one octant, because the corresponding integer parts have the same parity. The same argument works for adaptive octant tests of depth r.

By Cauchy–Schwarz this gives at least |C|²/2^(r+1) ordered midpoint triples from each cell C. If a_C is its value, mu(C) its relative size, and J≤8^r is the number of cells, then T(g)≥2^(-r-1) sum_C mu(C)^2 a_C³ ≥ alpha³/(2^(r+1) J) ≥ alpha³/(2·16^r). The second inequality is Hölder, using sum sqrt(mu(C))≤sqrt(J). This is a true lower bound for a concrete class of models, but its exponential dependence on depth does not close the energy-refinement argument. In particular the binary threshold refinement of Section 1 is not asserted to be the same as this octant model.

## 5. Verification and next step

    lean -DwarningAsError=true research/142/Residual.lean
    python3 research/142/verify_residual.py

Six Lean declarations were audited without sorryAx (only standard axioms). Lean checks the orthogonal energy algebra, the increment budget, doubling at the subgroup boundary, and the algebra of carry separation. The Fourier estimates, Chebyshev-free density increment and interval asymptotic iteration remain written proofs. Python checks the tiny signed boundary example, a finite tagged lift, orthogonal energy, and an exact no-carry box using rational and integer arithmetic.

The decisive next questions are whether signed boundary terms or genuine residuals can repeatedly be made small on large structured regions, and whether enough centered modes have good joint rational approximations. The boundary example prevents bypassing the first question by ignoring mixed terms.

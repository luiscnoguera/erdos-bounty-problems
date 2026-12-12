# Erdős #142: a relative entropy budget for new frequencies

**Status: partial, for the three-term problem.** This continues [RankBudget](RankBudget.md). The broad input, local Chang bounds by Riesz products, is classical; see [Sanders, On the Bogolyubov–Ruzsa lemma, §§4 and 6](https://msp.org/apde/2012/5-3/apde-v5-n3-p05-s.pdf). The purpose here is a concrete certificate for the project's existing phase-box model: exact representation of centered large modes modulo a finite box of old frequency combinations, with a budget in the **relative** density, not the ambient density. This does not improve the unconditional bound for r_3(N).

## 1. A majorant with only old frequencies

Use the cyclic group G=Z/N and characters χ_ξ(x)=exp(2πiξx/N). Let
K={x: ||η_i x/N||≤r_i for i=1,...,d}, where 0<r_i≤1/2 and the bars denote distance to the nearest integer. Realizable translates x_0+K are allowed. Let β=|K|/N. Frequencies may repeat or have relations. For d=0 use H=1. For d≥1, put m_i=floor(1/(2r_i))≥1 and define the normalized positive polynomial

    V_m(u) = |sum_{j=0}^{m-1} exp(2πiju)/m|²,
    H(x) = product_i 3 V_{m_i}(η_i x/N).

The same formula centered at x_0 applies to a translate. For ||u||≤r_i, using m_i r_i≤1/2, sin(πm_i||u||)≥2m_i||u|| and sin(π||u||)≤π||u||, gives V≥4/π² (at zero use V=1). Hence H≥1 on K. Also V_m(u)≤min(1,1/(4m²||u||²)), and m_i≥1/(4r_i). Fourier support is contained in

    Σ = {sum_i c_i η_i : |c_i|<m_i}.

To estimate its average, partition the phases into signed bins j_i r_i≤||u_i||<(j_i+1)r_i, assigning endpoints once. For any nonempty product bin, subtract one point of it. Every coordinate difference has circle distance at most r_i, so this injects the bin's preimage into K. The same statement holds in the translated coordinates. The bin masses are therefore each at most β, irrespective of arithmetic relations. For either sign in coordinate i, the factor 3 V is at most 3 min(1,4/j_i²), using 3 in bin 0. Summing over signs and indices gives at most 30, using sum_{j≥3}j⁻²≤1/2. Thus

    1_K ≤ H,    EH ≤ 30^d β,    supp Fourier(H) ⊆ Σ.

This is an explicit bandlimited upper approximation of the indicator; it is not an assertion that K occupies all points in a torus box.

## 2. Weighted relative Chang certificate

In fact assume any nonnegative H with 1_K≤H, EH≤Cβ, and Fourier support inside a symmetric list Σ containing 0. Let P,Q be the uniform probabilities on K and A∩K respectively and P_0(x)=H(x)/(N EH). Write α=|A∩K|/|K|>0. Then

    D(P || P_0) ≤ log C,
    D(Q || P_0) ≤ log(1/α)+log C.

This follows pointwise on each support, since H≥1 there. Define a centered witness's amplitude as b_λ=|E_Q χ_λ−E_P χ_λ|; equivalently b_λ is the absolute Fourier coefficient of 1_(A∩K)−α1_K divided by αβ (up to character conjugation). Call Λ dissociated relative to Σ if every nonzero choice of coefficients in {-1,0,1} has sum outside Σ.

For R=P or Q, write a_λ=|E_R χ_λ| and choose unit phases so Re(ζ_λ E_R χ_λ)=a_λ. With t_λ=a_λ/2, the positive Riesz product W=product(1+t_λ Re(ζ_λ χ_λ)) has E_(P_0)W=1: every nonconstant term indexed by a nonzero signed vector has frequency outside Σ. Relative entropy is nonnegative, so using the probability W P_0 as comparison gives

    D(R || P_0) ≥ E_R log W ≥ (1/4) sum_(λ∈Λ) |E_R χ_λ|².

For the last step apply log(1+u)≥u−u² on [-1/2,1/2], term by term. Taking the Euclidean triangle inequality for the vector of centered coefficients yields

    (sum_(λ∈Λ) b_λ²)^(1/2)
      ≤ 2 (sqrt(log(1/α)+log C) + sqrt(log C)).

A maximal relative-dissociated Λ taken from {λ:b_λ≥δ} represents every member of the list as σ+sum ε_j λ_j, with σ∈Σ, ε_j∈{-1,0,1}: for a mode outside Λ, maximality gives a signed relation into Σ with coefficient ±1 on that mode, and Σ is symmetric. Consequently the list is representable with no more than the following number of **new** generators:

    (4/δ²) (sqrt(log(1/α)+log C) + sqrt(log C))².

For the explicit H in Section 1 this is O((log(1/α)+d)/δ²), without log(1/β). Signed coefficients of the new generators are at most 1, and the old coefficient budget is explicit. If the old coefficient box already covers the dual group, the representation is vacuous as a low-complexity statement; the bandwidth must be tracked as well. This is selection of a basis for the list, not selection of an increment using only old modes. The estimate applies to all A, and does not require that A be progression-free.

## 3. Optional small mass loss for a boundary-controlled carrier

If K enlarged termwise to radii (1+τ)r_i has mass ≤(1+ε)β, where 0<τ≤1/4 and 0<ε≤1, there is another positive majorant with C≤1+4ε. It uses a larger list of old coefficients, |c_i|<m_i with m_i=ceil(1/(η τ r_i)), η=ε/(64 d 10^d); here d≥1. This eliminates the additive d from the entropy budget at the price of bandwidth. We give the details because a uniform approximation over the entire cyclic group alone can impose a loss that depends on β.

Let F_m=m V_m, a probability density on the circle. Let U_i be the convolution of F_{m_i} with the indicator of the circle interval of radius b_i=(1+τ/2)r_i, using U_i≡1 when b_i≥1/2. Put H=(1−η)^(-d) product_i U_i. For unsaturated coordinates, the mass of F_m at distance at least s is ≤1/(2 m s), by integration of 1/(4m||u||²). For x∈K, contributions from distances ≤s_i=τ r_i/2 are in the convolved interval, so U_i≥1−η. Clearly 0≤U_i≤1. On the complement of the enlarged box some coordinate has phase distance >(1+τ)r_i and hence U_i≤η by the same tail estimate. The support in old coefficients follows directly from convolution.

For the mass estimate again use the signed bins of Section 1, each of preimage mass ≤β. The sum of bin suprema for U_i is at most 10: the first three bins per sign each cost at most 1, and for j≥3 the circular distance to the interval of radius b_i is at least j r_i/2, so the convolution is ≤3/(m_i r_i j²). A saturated coordinate has at most four bins and no tail. Restricting the bins of an unsaturated coordinate to the part outside the enlarged interval gives a sum of at most 7η: bins 1 and 2 for each sign cost at most η each, and the remaining tail costs at most 3/(m_i r_i)≤3η. Over the enlarged box the product U_i is at most 1; outside, a union bound over which coordinate is outside and the product-bin estimates give

    EH ≤ β (1−η)^(-d) (1+ε+7 d η 10^(d−1)) ≤ β(1+4ε).

For the second inequality, Bernoulli gives (1−η)^d≥1−dη≥1−ε/64, and the other error is ≤ε/64. This yields a weighted witness sum controlled by relative density and ε, with no ambient-volume penalty.

## 4. What this does and does not buy in #142

Sections 1–2 replace a global spectral charge in log(1/(αβ)) by one in log(1/α)+d for a whole list, even when the carrier already has tiny mass. Section 3 gives a bandwidth versus entropy tradeoff for regular windows. These certificates preserve actual Fourier identities, not just pairwise spectral similarities. A selected generator can still be needed at every stage: the theorem does **not** force the new list to be empty, nor give a fixed total cost across several successively re-centered carriers. At the three-term threshold in [RankBudget](RankBudget.md), δ proportional to α·2^(-d) for this normalization, the inverse-square dependence is far too expensive to compete with the [density-increment scale in Raghavan's preprint](https://arxiv.org/html/2603.27045v3). The next mathematical question is whether one can charge the *productive* relative spectrum against entropy across changing boxes, or use higher moment increments rather than requiring individual large modes. Nothing here claims a stronger upper bound for r_3(N).

The finite tests evaluate the two majorants, include dependent generators and cyclic groups of even order, and check the signed-relation witness. They are not proofs of the analytic inequalities. The Lean companion checks the finite support expansion and the signed-span consequence of maximality as elementary kernels.

Reproduce with Lean 4.19.0 and Python 3:

    lean -DwarningAsError=true research/142/RelativeSpectrum.lean
    python3 research/142/verify_relative_spectrum.py

The numerical suite checked 84 basic majorants (including 80 nonempty relative bases) and 14 convolved majorants; the 80 mass-budget comparisons use exact rational arithmetic. The finite-point Fourier and convolution evaluations use floating-point tolerances and are not interval certificates. The four Lean kernels compiled with no dependency on sorryAx.

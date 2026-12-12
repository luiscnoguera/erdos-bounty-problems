# Erdős #142: replace many edge compressions by one priced selection

**Status: partial, U3-B/V → U4.** [FaceCompression](FaceCompression.md) gives a one-step gain-or-compression rule. The unsolved issue is how many such moves are needed between density increments. Here a finite maximization selects one nested box with explicit density and volume charges and a bound on its subsequent boundary concentration. The argument is elementary variational accounting (its interval estimate is reminiscent of a Frostman bound); it is not a new asymptotic estimate for r₃(N).

## 1. The selector

Start with a finite phase box K0 described by d old angular intervals I_i^0, written in fixed real lifts, of lengths l_i^0. The sets are finite, so half-open endpoint conventions can be handled by shrinking intervals to their actually attained endpoints. Use P0 uniform on K0 and Q0 uniform on A∩K0, with relative density α0>0. For a nested phase box K of positive Q0 mass write

    p_K=P0(K), q_K=Q0(K), α_K=α0 q_K/p_K,
    g_K=log(α_K/α0), c_K=−log p_K.

For each coordinate choose a floor f_i>0 and a weight γ_i>0; choose 0<θ<1. With l_i(K) the chosen interval length set

    W_K = sum_i γ_i log[(l_i^0+f_i)/(l_i(K)+f_i)],
    score(K) = g_K − θ c_K + W_K.

Maximize this over nested boxes. This finite choice can be made by enumerating attained endpoints, together with the initial intervals: for a fixed nonempty cell, tightening each interval to the minimum and maximum actually attained coordinates preserves the same set and can only raise the score. If a box is specified with looser widths, the same finite optimization bounds its score by that of its tightened version.

Let K* attain this maximum. Write α*=α_(K*), W*=W_(K*) and S=log(1/α0). The initial score is zero, so

    g* ≥ θ c* − W*,       α* ≥ α0 exp(−W*),
    c* ≤ (S+W*)/θ,
    W* ≤ sum_i γ_i log[(l_i^0+f_i)/f_i].

This is the one-step loss account replacing a chain of edge compressions. It pays the *achieved* angular compression W* and charges nothing for the number of intermediate intervals. It does not make angular compression free.

## 2. What maximality buys on the same box

Let P*,Q* now be the uniform conditional laws on K* and A∩K*. For every nested box C⊆K* with Q*(C)>0, maximality gives

    Q*(C) ≤ P*(C)^(1−θ)
              · product_i [(l_i(C)+f_i)/(l_i(K*)+f_i)]^γ_i.     (1)

Indeed subtract score(K*) from score(C); the first two terms become log Q*(C)−(1−θ)log P*(C), and the width bonus becomes the sum of log reciprocals of the displayed ratios. The zero-mass case is immediate. In particular, every subinterval of width b in coordinate i has

    Q*(that strip) ≤ [(b+f_i)/(l_i(K*)+f_i)]^γ_i,

or the stronger (1) if its ambient probability is known. This also handles a union of bands by summing their probabilities. In contrast with a regularity condition on the ambient law alone, this controls the law of the actual set A whose mass is being smoothed.

### Explicit passage to the fresh-window test

Suppose the centered witness on K* has probability-normalized amplitude δ>0. Choose tolerances t_i∈(0,1) such that 2 sum_i t_i^γ_i≤δ/8 (for instance t_i=(δ/(16d))^(1/γ_i)). For each coordinate that satisfies

    f_i < t_i (l_i(K*)+f_i),

one can choose a positive h_i<l_i(K*)/4 with (2h_i+f_i)/(l_i(K*)+f_i)≤t_i. The two face bands of width 2h_i then carry Q* mass at most 2 t_i^γ_i. If every coordinate satisfies the test, the union is at most δ/8, so [BoundarySwitch, §2](BoundarySwitch.md#2-small-a-weighted-leakage-add-at-most-one-mode-and-recover-regular-geometry) produces a genuine translated child under the same witness. No positive h_i is claimed when equality holds.

If some coordinate fails that strict test, then l_i(K*)≤f_i(t_i^(-1)−1): the selector has driven it to the prescribed resolution range. If the full phase grid for that frequency has spacing 1/m_i, its exact phase support on K* is at most

    1 + floor(m_i f_i(t_i^(-1)−1)),

using real lifts within one turn and increasing the bound by one if a repeated endpoint convention is used. When this quantity is small, [the finite fiber repair](BoundarySwitch.md#a-finite-repair-when-an-ambient-coordinate-has-small-phase-support) gives a price for dropping the frozen direction. Thus the output is either direct control of A-weighted leakage, or an explicit list of near-floor coordinates. No free-grid independence between the old directions is assumed in (1).

### An exact boundary-budget alternative on a finite search list

One can cap W at a prescribed value and maximize over a finite list of candidate boxes, starting with K0. Then the cost bounds use that cap, but (1) is certified only on subboxes also in the list and inside the cap. For a proposed strip on the list, compute its extra angular price relative to K*. If it fits the cap, (1) controls it. If it does not, the available angular budget falls short of that explicit price. This is a second, cheaper accounting certificate, and deliberately does not claim concentration control for excluded candidate strips.

## 3. Decompose the remaining accounting obstruction

- **Choose the floors.** Microscopic floors near 1/m_i make saturation cheap in labels, but the worst-case angular tax contains log(1+m_i l_i^0). Coarser floors lower this tax but may leave a saturated coordinate with many labels. This is now a precise tradeoff rather than an unspecified number of compressions.
- **Choose the exponents.** A smaller γ_i reduces its contribution to W but makes t_i=(δ/(16d))^(1/γ_i) much smaller and increases the cost of the next old-coordinate radii. One needs one choice satisfying both constraints.
- **Keep the witness alive.** The selection preserves the convex-lift model and charges visible cardinality, but it does not transport a previously chosen Fourier witness. Recompute it on K*, and only invoke the fresh-window test while the relative-size guard remains valid. If the guard fails, use the recorded volume/density prices, not a claim that an AP was forced.
- **Measure actual rather than worst-case angular cost.** The formula for W* uses actual selected widths. A route to attack is to replace microscopic nominal floors by intrinsic resolution on the phase image, or to prove a simultaneous bound on W* and on the saturated labels. The present theorem supplies neither uniform bound.

### A saturation countertest

A positive floor alone does not ensure a macroscopic choice. In one coordinate take all n equally spaced phases in [0,1), A={0,1} as points of Z/n, θ=1/2 and γ=1. Choose f≤1/n² and n≥3. A singleton in A has, up to a common normalization, score exponential (1/2)√n/f, since q=1/2, p=1/n. Any interval containing k≥2 points has width ≥(k−1)/n and gives a relative score at most

    2f / [√k (f+(k−1)/n)] < 1.

Hence a maximizer is a singleton. The input is AP-free for odd n≥5. The selector has no reason to stop above the chosen scale merely because the initial density is known. This is a counterexample to unconditional macroscopic selection by this score, not to other choices of score or floors.

The remaining target is a *simultaneous* cheap floor, exponent and witness selection with enough cardinality for the next step. No asymptotic improvement is claimed.

Verification:

    lean -DwarningAsError=true research/142/MacroCompression.lean
    python3 research/142/verify_macro_compression.py

Lean 4.19 verifies three scaled bookkeeping lemmas without sorryAx. The script exactly checks 1,082 finite maximization instances, 3,086 nested comparisons and five microscopic-floor saturation examples. The variational and leakage proofs are written above.

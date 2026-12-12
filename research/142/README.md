# Erdős #142: from pair counts to incidence

**Status: Partial.** [The original question](https://www.erdosproblems.com/142) asks for an asymptotic formula for the largest size of a subset of an interval containing no nonconstant progression of length k. This note addresses k = 3 and does not give a new asymptotic bound. See [Raghavan](https://arxiv.org/abs/2603.27045) and [Elsholtz–Roth](https://arxiv.org/abs/2611.40206) for recent upper and lower bounds.

See also [Thirteen reformulations and test results](Reformulations.md), with a compressed automaton and a signed-carry construction.

See also [Multiscale barriers and exact automaton certificates](Multiscale.md), including why sparse selections and fixed digit memory cannot reach the target scale.

See [the topology-inspired decomposition for every progression length](Decomposition.md) for the exact residue interfaces, general future masks, and joint carry compression.

See [the cross-level budget and reconstruction obstructions](CrossLevel.md) for the entropy/Fourier interface, cyclic coloring, and the limitations of low-width and local certificates.

See [Spectral witnesses across residue levels](Spectral.md) for alias energy, centered tests, and repetition obstructions.

See [residual energy and a two-axis density increment](Residual.md), including recovery of the classical Roth-order bound and an obstruction to unsigned dyadic charging.

See [long blocks and relative carriers](LongBlocks.md) for the sharp convex midpoint budget and an obstruction to short resonances in fixed coordinates.

See [the rank budget and recognition obstruction](RankBudget.md) for exact and approximate carrier limitations and the cost of phase tests within a fixed span.

See [relative entropy for new phase generators](RelativeSpectrum.md) for an exact signed-span certificate with explicit old bandwidth, and the limits of its density dependence.

See [amortized phase observations and midpoint moments](SpectralTelescope.md) for the multiscale entropy budget, a thin-cell obstruction, and exact recovery from the midpoint histogram.

See [low-precision residue tests](ResidueTests.md) for active parity certificates and an obstruction for every fixed modulus on the unlabelled midpoint histogram.

## 1. Exact incidence reformulation

For each positive step d put an edge between x and x+d if both lie in A. Every vertex has degree at most two. A vertex has degree two exactly when it is the midpoint of a three-term arithmetic progression with step d. Thus A is 3-AP-free if and only if every step graph is a matching. If e_d counts edges and v_d counts their incident vertices, double counting gives exactly 2e_d − v_d progressions: e_d = (n_1 + 2n_2)/2 and v_d = n_1 + n_2, with n_i the number of vertices of degree i.

The unordered positive difference multisets of {0,1,4,5,11,13} and {0,1,2,6,10,13} agree: each difference from 1 through 13 occurs once, except for one additional copy of both 1 and 4. Yet the first set has no three-term progression and the second has two. This also obstructs detection from autocorrelation or Fourier magnitude alone. The verification script checks this directly. The distinction survives digit products in base 27: differences convolve identically, and an equation x+z=2y must hold separately in each digit because each coefficient lies between −26 and 26 (reduce modulo 27, then divide and repeat). Consequently the number of increasing nonconstant progressions in the second t-fold product is (10^t − 6^t)/2, while the first has none. No historical novelty is claimed.

## 2. Transfer from short-step density

Let M_D(N) be the largest size in an interval of length N avoiding steps 1 through D. Let ρ_D be the limit of M_D(N)/N, which exists by the finite-state argument below. With L = 2D+1,

**r₃(L)/(L+D) ≤ ρ_D ≤ r₃(L)/L.**

The upper bound follows by partitioning into full L-blocks and a bounded remainder; any three-term progression contained in an L-block has step at most D. For the lower bound choose an optimal 3-AP-free block of length L, and repeat it with D vacant positions after each copy. Two points in different blocks are separated by at least D+1, so no progression with the restricted steps crosses a gap. Therefore Lρ_D ≤ r₃(L) ≤ (L+D)ρ_D. This transfers order-of-magnitude bounds, but does not recover an asymptotic equivalent.

For arbitrary block length L ≥ 1 the same argument, with a short-step-optimal block instead, proves

**M_D(L)/(L+D) ≤ ρ_D ≤ M_D(L)/L.**

The endpoints differ by at most D/(L+D), since M_D(L) ≤ L. Hence, for fixed D, finite blocks approximate the exact local density with an explicit error. This is a statement about growing L at fixed D, not a bound for growing D.

## 3. Finite-state density and certificates

Keep the last 2D bits. Label each allowed transition by its next bit b. The maximum average weight of a directed cycle is ρ_D: repeating a cycle gives its density, and deleting cycles from a long walk leaves a simple path of bounded length, while every removed cycle has average weight at most the maximum. The initial all-zero mask can reach every state retained in the verifier.

To certify an upper bound p/q, find an integer potential h on states such that for every allowed transition u → v of weight b,

    q*b - p ≤ h(v) - h(u).

Summing along a walk gives at most (p*N + max h − min h)/q ones in N positions. An allowed periodic word of weight p and length q matches the upper bound in the limit. The script independently verifies the word modulo its period and the inequality on every reachable transition.

| D | Exact ρ_D |
|---|---|
| 1–2 | 2/3 |
| 3 | 1/2 |
| 4–8 | 4/9 |
| 9 | 2/5 |

Run `python3 research/142/verify.py` from the repository root. The verifier also compares the incidence count with direct enumeration for every subset of an 18-point interval and computes selected exact small interval maxima. These computations do not bound the limit as D grows.

A useful next target is an explicit multiscale potential rather than storing every 2D-bit state. To derive the original asymptotic formula would also require improving the constant-factor transfer or controlling its error.

## Lean verification

[Incidence.lean](Incidence.lean) compiles with Lean 4.19.0 and no Mathlib dependency:

    lean -DwarningAsError=true research/142/Incidence.lean

It proves the matching equivalence, the restriction to a block of length 2D+1, padding both an unrestricted block of that length and an arbitrary short-step block, telescoping of path potentials, and the concrete pair-count obstruction. Its eight audited theorems use no axioms or only propext and Quot.sound. The proof of the density limit, the numerical automaton certificates, and the finite extremal search are separate from those Lean proofs.

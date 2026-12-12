# Erdős #142: proof tree and research ledger

**Status: Partial.** No new general bound for r₃(N) is claimed. The [original problem](https://www.erdosproblems.com/142) asks for an asymptotic formula for r_k(N), the maximum size of a subset of [1,N] with no nonconstant k-term arithmetic progression. A full result supplies an explicit scale f_k(N) with r_k(N)/f_k(N)→1 for each fixed k≥3. An order-of-magnitude estimate is weaker; settling k=3 alone is a landmark, not full closure.

## Dependency tree

- **T0 · Original asymptotic [OPEN]**
  - **T1 · Three terms [PARTIAL]**
    - **U · Upper bound [OPEN]**
      - **U1 · Detect progressions in a specified set [PROVED].** Exact incidence, midpoint and active residue certificates. This does not force a progression from density alone.
      - **U2 · If a carrier has too few progressions, find a productive witness [PARTIAL].** A centered Fourier witness exists under the established convex-carrier size condition; stronger witnesses and controlled alternatives are needed at the quantitative scale of interest.
      - **U3 · Choose a child that is both productive and suitable for the next step [PARTIAL; current priority].** A [conditional translated-window lemma](RegularChild.md) yields gain, size and regular geometry in one step. Open: force a strong witness with affordable boundary, rank and bandwidth costs.
        - **[Partition redistribution / witness transport](TransversalTransfers.md#2-u2u3-priced-transport-of-a-centered-witness-or-density-gain) · PROVED UNDER LOW UNAVAILABLE MASS.** At one accessible certified cell, either large between-cell variation yields a density gain or small variation retains a centered witness with constant density loss. **REFUTED:** simultaneous inheritance of a specified witness, even on two nonterminal R cells. **PENDING:** force the unavailable-mass bound at spectral scale and recover the next regular geometry where needed.
      - **U4 · Pay for all stages and force termination [CONDITIONAL].** Fixed-span and conditional entropy stopping arguments exist. Their hypotheses must hold along one actual refinement, with volume left for a final progression test. An accounting bound alone does not construct that refinement.
        - **[Endpoint guard](EndpointGuard.md) · PROVED UNDER A TEST.** Disjoint endpoints in a repeated signature give a centered witness. A residual phase test selects one gaining cut preserving a heavy signature and gives a conditional iteration.
        - **[Signed projection and transport](SpectralTransport.md) · PROVED UNDER (S).** Oriented rank matching recovers the reduced test exactly. A signed midpoint bound forces a common frequency and a gaining child.
        - **[Terminal escape and hereditary reserve](BranchReserve.md) · PROVED without an extra spectral hypothesis in the stated terminal zone; PROVED UNDER R / JOINT CHARGE for a complete branch.** A rank-gap profile and block-heavy envelope close old-axis cuts. The formerly blocked Z/17 descendant has both terminal and certified nonterminal escapes.
        - **U4 · REFUTED (specific universal inferences).** (S) need not hold at an interval root (Z/9); even the reduced test need not hold at an admissible descendant (Z/17); the new rank-gap condition R is not automatically true at all roots (large dilated ternary example). None refutes all branches.
        - **[Defect transversal and median-tree reserve](EntryTransversal.md) · PROVED UNDER QUANTITATIVE ENTRY / MEDIAN CERTIFICATE.** Static rank-defect intervals have an exact minimum hitting number tau. A small transversal and low inaccessible mass yield priced entry into R by at most two old-axis cuts. The separate full median-tree certificate gives a closed branch with q>=1/3 and conditional O_H(1/log n) density. Both mechanisms pass the previously gap-defective 2^22-point example; tau=1 there.
        - **U4 · REFUTED (further specific inferences).** Uniform constant tau fails by disjoint digit-product copies of a defective seed. The fixed median rule can have zero surplus, including after an initially productive median cut. Neither obstruction refutes all branches or the union of reserves.
        - **[Clustered entry and fault-tolerant medians](ClusteredEntry.md) · PROVED UNDER MASS / FAULT-DEPTH HYPOTHESES.** A capped rank grid discards clustered short-defect mass, giving one accessible R cell with q>=1/(2m), beta>=gamma alpha and cost <=log(2m/alpha); no bound on total tau is required. A static worst-path median fault count D prices non-gaining steps by D log 3, preserving the conditional O_H(1/log n) scale if D=O_H(1/alpha). Both mechanisms handle a shifted 2^22-point root failing R and the original median certificate simultaneously. **REFUTED:** D<=1 universally; a fixed grid scale can have every cell contaminated.
        - **[Backward saturation with a fault budget](BackwardSaturation.md) · EXACT WITHIN THE FIXED MEDIAN TREE.** Saturate backwards from terminal states, charging faults only on admissible nondecreasing-density paths. A recovered path yields the same RunningBudget bound with minimum viable fault depth, or the sharper actual retained-mass toll. Two exact examples separate this from worst-path depth and the all-subtrees heavy-signature condition. A useful density-dependent toll bound is open.
        - **U4 · PENDING: force a priced scale or fault budget.** Find m with useful density-dependent log m and gamma bounded below, or force D=O_H(1/alpha) and the heavy-label condition. The earlier quantitative tau and joint weighted loss conditions remain alternatives. Direct terminal cuts may bypass all of them. See [ClusteredEntry §6](ClusteredEntry.md#6-verification-and-precise-remaining-gap).
      - **U5 · Transfer back to intervals and compare rates [PARTIAL].** Zero padding gives exact qualitative transfer in the needed direction. Finite/local block transfer gives a constant factor, not a limiting ratio. The quantitative benchmark is below.
    - **L · Lower bound [PARTIAL].** No-carry digit products and finite carry automata supply certified constructions. Need families whose size matches the target upper scale with the correct leading behavior, not merely a better fixed-base example.
    - **J · Match upper and lower [OPEN].** Compare on the same N, with the same definition and precision. A leading exponent alone need not decide the asymptotic ratio.
  - **T2 · Odd k≥5 [PARTIAL TOOLS].** Exact residue interfaces, finite-state/block tools, and parity/moment detection transfer. [Lifted residues modulo k−1](TransversalTransfers.md#3-t2t3-lifted-residue-interpolation-replaces-midpoint-parity) give an exact interior-hole witness and conditional rank-gap / median entry and closure. **PENDING:** force those certificates at useful cost. No general sharp upper/lower match follows.
  - **T3 · Even k≥4 [PARTIAL TOOLS].** Exact residue and carry interfaces transfer. [Lifted interpolation](TransversalTransfers.md#3-t2t3-lifted-residue-interpolation-replaces-midpoint-parity) with modulus coprime to k−1 replaces midpoint exclusion for the hereditary gap route; conditional entry/closure transfer. **REFUTED:** the original parity exclusion and naive signed sum of interior discrepancies. **PENDING:** force quantitative reserves or a replacement spectral witness.

These are dependencies, not a promised sequence. For example, an upper-bound proof by another method may bypass U3; a constructive lower bound does not depend on our Fourier detector.

## What is already proved, and where it fits

**Labels:** **Exact** means the information in the stated representation can be recovered for the specific task; **Conditional** gives a theorem under extra hypotheses; **Finite** is a certified computation, not an asymptotic theorem; **Obstruction** refutes the named inference only. Written proofs, Lean kernels, and test scripts have separate scopes, recorded in the linked notes.

| Node | Established result or limit | Evidence |
|---|---|---|
| U1 · Incidence | **Exact:** a set has no 3-AP iff the graph for every fixed positive step is a matching. The count is 2e_d−v_d for that step. **Obstruction:** the same multiset of pair differences can hide different 3-AP counts, even at arbitrarily large digit-product scales. | [Proof below](#1-exact-incidence-reformulation), [Lean](Incidence.lean) |
| U1, T2 · Midpoint histogram | **Exact:** the diagonal is the unique parity marker at a true center. The full histogram recovers the number of progressions; factorial-moment identities and residues recover the exact count from O(log |A|) exact moment orders, for odd lengths. **Obstruction:** even four raw moments can coincide for a progression-free set and one with progressions; this persists under digit products. | [Histogram and logarithmic recovery](SpectralTelescope.md#5-recover-the-lost-center-from-the-full-multiplicity-histogram) |
| U1 · Active parity | **Exact one-sided test:** a random restriction and one parity bit detect a 3-AP with probability at least 1/8 per trial if present; a characteristic-two endpoint fingerprint is another route. **Obstruction:** for every fixed modulus, even the full original unlabelled histogram modulo that modulus can fail to distinguish existence. | [Residue tests](ResidueTests.md) |
| U1, U5, T2, T3 · Residue interfaces | **Exact:** split by divisibility level of the step; reconstruct mixed residue/quotient constraints and joint carries. In the three-term parity split, neither of the two mixed constraints can be omitted. | [Decomposition for every k](Decomposition.md) |
| U5 · Short-step transfer | **Exact bounds:** padded blocks and full-block restrictions bracket short-step density; for the usual scale this transfers within a constant factor to r₃. **Finite:** maximum-cycle density with periodic witness and telescoping potential; future-mask quotient, certified plateaus and obstruction to short periods. | [Transfer below](#2-transfer-from-short-step-density), [13 reformulations](Reformulations.md), [Multiscale](Multiscale.md) |
| U4, U5 · Local certificates | **Obstructions:** sparse step tests need not force the intended density; the fractional edge LP gives a false 2/3; locally consistent tests need not glue. Additional exact results: cyclic parity lift becomes a bipartiteness test, and finite-width digit models have a block restriction. | [Reformulations](Reformulations.md), [Multiscale](Multiscale.md), [Cross-level obstructions](CrossLevel.md) |
| U2 · Spectral bookkeeping | **Exact:** dyadic alias energy, removal of the padding baseline, and a signed mixed term that must be retained. **Conditional:** capped reuse of spectral bands gives a quantitative bound. **Obstruction:** raw repeated witnesses and universal short resonance in fixed axes fail. Centered spectral identification holds under its stated additional arithmetic conditions. | [Cross-level](CrossLevel.md), [Spectral](Spectral.md), [Residual](Residual.md), [Long blocks](LongBlocks.md) |
| U2 · Convex carriers | **Proved:** sharp modular midpoint production for convex phase carriers, including rank dependence; centered relative witnesses in sufficiently large carriers; Gram-budget transfer with the proper baseline. The two-axis iteration reconstructs a classical Roth-scale bound, not a record. | [Long blocks](LongBlocks.md), [Residual](Residual.md) |
| U3, U4 · Rank and finite Fourier support | **Proved:** exact convex recognition of an AP-free set can require rank log₂|A|; repeated tests with the same bounded generator span have polynomial, not general exponential, cell complexity. A local signed-span certificate charges relative rather than ambient density, with an explicit bandwidth/mass tradeoff. **Conditional:** fixed-span stopping, not a proof that a fixed span suffices. | [Rank budget](RankBudget.md), [Relative spectrum](RelativeSpectrum.md) |
| U3, U4 · Entropy over refinement | **Proved accounting:** observed relative entropy telescopes over a full partition tree; there is also a profitable-branch selection with a size guarantee. **Obstructions:** a raw chosen chain can repeatedly show expensive witnesses at constant density; the only profitable child of a prescribed partition can force increasing bandwidth even for AP-free A. **Conditional repair:** a boundary and distortion hypothesis yields a controlled majorant. | [Spectral telescope](SpectralTelescope.md) |
| U3 · Regular translated child | **Conditional selection:** smoothing with a symmetric regular window transfers a batch of centered witnesses into log-density gain inside the parent, with explicit volume and rank costs. A one-mode version needs no spectral majorant. Anisotropic shrink is allowed; a CRT example shows why isotropic volume loss cannot be removed in general for that operation. | [Regular child](RegularChild.md) |
| U3-W/B/V, U4 · Rank-free face route | **Conditional bridge proved:** unexplained mass near one face forces an old-axis harmonic. A single-coordinate convex cut turns it into a gain, with a retention cost charged against the actual gain. Consecutive rank-free cuts pay the initial log-density budget only once. Availability and transitions to new spectra remain open. | [Rank-free faces](RankFreeFaces.md) |
| U3-B/W/C · Switch between old and fresh directions | **Conditional switch proved:** A-weighted leakage suffices to regain regular geometry with one new direction; large leakage with small ambient shells gives an old direction instead. Small discrete phase support permits a fiber repair. Large ambient shells with large realized support remain open. | [Boundary switch](BoundarySwitch.md) |
| U3-B/V · Heavy ambient faces | **Finite fallback proved:** an ambient-heavy face yields a central density gain when depleted in A, or one short end interval with arbitrarily small controlled density loss. The free subgroup grid diagnoses when a narrow band cannot be heavy. Number and cumulative price of compressions remain open. | [Face compression](FaceCompression.md) |
| U3-B/V, U4 · Macro compression | **Priced selector proved:** one box can replace a sequence of edge compressions, with explicit density and volume charges and A-weighted bounds for face strips. Microscopic floors can force singleton saturation. Choosing floors and exponents cheaply and preserving the witness-size guard remain open. | [Macro compression](MacroCompression.md) |
| U3-B/V/C · Volume plateau and padding | **Two conditional transfers proved:** actual cardinality replaces microscopic floors; screened old modes either fail or give a large jump that preserves the witness-size guard. Cheap outward padding preserves the old witness and can give a fresh regular window using only old A points. Iterating these without repaying the full cost remains open. | [Volume plateau and padding](VolumePlateau.md), [52 checked attempts](DeepReformulations.md) |
| U3-W/C, U4 · One running old-mode budget | **Proved:** a mixed old combination is testable by one convex slab. The entire standard majorant support has bounded functional oscillation even when its nominal coefficients are large. Old-mode cuts share one budget across phases; fresh steps enter by their actual score debt. Forcing cheap fresh witnesses remains open. | [Running budget](RunningBudget.md) |
| U1 · Quotient detector and threshold stability | **Exact:** any noninjective fixed partition of an interval of length at least seven fails even with fiber counts at size three; midpoint closure loses original incidence; threshold AP-count decisions have an explicit exact max-norm failure radius. | [Topology transfers](TopologyTransfers.md#1-universal-exact-detection-even-fiber-counts-cannot-compress-the-labels) |
| L, T2, T3 · Conflict repair and compatible prefixes | **Proved:** random shifts with defect-priced deletion glue prescribed cyclic fibers, and for each fixed k a single infinite AP-free set has near-extremal prefixes along a subsequence. These do not determine the all-scale rate. | [Repair](TopologyTransfers.md#2-repair-after-lifting-charge-actual-coarse-defects), [Infinite compatibility](TopologyTransfers.md#5-one-infinite-set-near-extremal-along-a-subsequence-for-each-fixed-k) |
| U3/U4 · Conditional fresh moves | **Proved under structural hypotheses:** compatible low-drift progressions reset the geometry; a bounded-conductor fourth-moment tail yields a full coset iteration; a quotient progression floor forces fresh spectrum and prices a sector. Actual midpoint-signature collisions refine the next-witness guard. Forcing these hypotheses at competitive cost remains open. | [Conditional fresh moves](ConditionalFreshMoves.md) |
| U2, U3 · Moment route | **Proved:** exact midpoint moment thresholds and a pivot-mask density increment in the low-second-moment regime; the high-moment regime supplies a spectral certificate. **Open at U3:** the pivot carrier need not stay in a class admitting the next midpoint count. | [Midpoint moment branch](SpectralTelescope.md#4-a-different-test-moments-of-the-midpoint-profile) |
| L, T2, T3 · Lower constructions | **Exact/finite certificates:** no-carry composition, signed-carry state minimization and computed optimal patterns within specified digit-product classes, including a 4-term construction. **Obstruction:** fixed alphabets and fixed-memory languages cannot by themselves provide the desired unrestricted density scale. No global extremal claim from these finite optima. | [Reformulations](Reformulations.md), [Multiscale](Multiscale.md), [Decomposition](Decomposition.md), [Cross-level](CrossLevel.md) |

## The first open node to attack: U3

Record a selection lemma with three separate outputs. Given an AP-free set in an admissible carrier at a stated size and density, find **one and the same** child that:

1. raises relative density by a stated amount;
2. retains a stated fraction of the parent;
3. belongs to a class for which the next witness and midpoint-counting proof work, with explicit new rank, bandwidth, and boundary loss.

The [regular-child lemma](RegularChild.md) meets all three requirements under its explicit witness-strength and boundary hypotheses. The next subproblem is to force an affordable choice of widths and witnesses, not to reprove geometric closure. Existence of one child for each criterion separately is not enough. Nor does a lower bound on information gained imply preservation of geometry. Test the proposed lemma against thin shifted bins, repeated spectral witnesses, the signed mixed term, and pivot masks. For an affirmative result, prove the selection or give a verified choice rule before invoking termination. For a negative result, specify whether it defeats a prescribed partition or all admissible selections.

**Detailed decomposition:** [five pieces of U3, five reformulations per piece, and three cross-bridges](U3Reformulations.md). The pieces are witness strength, boundary leakage, retained volume, closure of the next certificate, and iteration budget.

Only after U3 is quantitative should we price the full loop. Write S=log(1/α) with α=|A|/N. [Raghavan, Theorem 1.4 and its proof](https://arxiv.org/html/2603.27045v3) give an upper-bound benchmark equivalent in budget form to log N≤O(S⁶ log S) for 3-AP-free sets. A sufficient target for an asymptotic improvement by this style of proof is a general bound log N≤F(S) with F(S)=o(S⁶ log S), under comparable normalization. The project's current conditional single-mode bounds are not at that scale. On the construction side, [Elsholtz–Roth](https://arxiv.org/abs/2611.40206) provide a Behrend-scale preprint benchmark; it is a separate branch, not a consequence of U1–U4. Even equality of leading exponents does not imply an asymptotic equivalent: a candidate N exp(−s(N)) needs log(N/r_k(N))=s(N)+o(1) to establish the ratio limit.

## How this tree is maintained

Use this README as the single status index for #142 and apply the [project method](../../README.md#method): decompose, reformulate, prove, and reassemble. With each new research commit, update the affected node, link the proof or reproducible counterexample, and state whether it proves the node, needs an extra hypothesis, or only rules out a route. Record the first unmet dependency before starting the next one. Do not duplicate proofs here, reopen a refuted inference without a changed hypothesis, or mark an ancestor complete because a child is complete. Keep computational certificates, Lean scope, and mathematical proofs distinct. The root README links here; this is an update-on-research convention, not a scheduled job.

The [topology mechanism audit](TopologyTransfers.md) separates transfers verified here from the [50 checked exploratory attempts](TopologyTransferLedger.md). The attempts are not counted as solutions.

## Foundational proof notes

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

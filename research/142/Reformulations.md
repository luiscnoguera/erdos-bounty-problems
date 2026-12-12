# Erdős #142: Thirteen reformulations and test results

**Status: Partial; three-term case only.** None of the routes below improves the known asymptotic bounds on the interval extremal function. This is a record of what survives a reformulation, which numerical tests it enables, and which versions provably lose too much information.

## Route map

| # | Reformulation | What transfers, and what does not |
|---|---|---|
| 1 | **Midpoint equation.** Replace an increasing progression by x+z=2y. | Exact after excluding the diagonal. `midpoint_iff`. |
| 2 | **Three shifted copies.** For each allowed positive step d, test A ∩ (A−d) ∩ (A−2d). | Exact for arbitrary step families. Two-fold differences are not sufficient, as the earlier homometric witness shows. `triple_intersections_iff`. |
| 3 | **Reflection about an occupied center.** Pair the sites at equal distance to the left and right. | In R pairs at most R sites may be occupied. This local count is a necessary inequality, not a sufficient substitute for checking each pair. `reflected_window_capacity`. |
| 4 | **Affine slices and covers.** Pull back membership under x ↦ b+mx, m>0. | A progression-free set has progression-free slices. Separate slice checks miss progressions that cross slices; use an exact mixed constraint such as route 5. `affine_slice_free`. |
| 5 | **Parity recursion.** Divide each of the even and odd fibres by two, keeping a separate odd-step constraint. | Exact only with the mixed constraint. The interval {0,1,2} passes both separate-fibre tests. `parity_split_iff`. |
| 6 | **Cyclic embedding.** Test midpoint congruences instead of equations. | Exact for A⊆[0,N] and m>2N; no wraparound. This opens the door to cyclic harmonic methods, but magnitude alone still drops information. `safe_cyclic_embedding`. |
| 7 | **No-carry digit products.** Pack two free alphabets at sufficiently spaced scales. | Constructive lower bound: for lengths H,L and base M>2(L−1), r₃(M(H−1)+L)≥r₃(H)r₃(L). Equality at M=2(L−1) need not preserve freeness: radix 4 and factors {0,1}, {0,2} yield {0,2,4,6}. `radix_product_free`. |
| 8 | **Adjacent gap-block sums.** Use a strictly increasing enumeration. | A 3-AP occurs exactly when two consecutive nonempty blocks of gaps have equal sums. The formal statement uses an increasing sequence; the finite version is the same calculation restricted to valid indices. `increasing_gap_blocks_iff`. |
| 9 | **Center deletion.** For arbitrary A, delete every occupied midpoint of an AP. | The survivors are free. Thus r₃(N)=max_A (|A|−|C(A)|), with equality attained by any extremal free A; also r₃(N)≥|A|−#AP(A). The extremal expression is exact as a written corollary of `center_pruning_free` and `free_has_no_centers`. |
| 10 | **Fractional triple inequalities.** Relax 0–1 indicators to [0,1], keeping each edge sum at most 2. | Fails even at the density scale: the uniform 2/3 assignment is feasible for every step; consecutive disjoint triples give density at most 2/3 asymptotically. Lean uses integer units with scale three. |
| 11 | **Signed carry automaton.** Permit carries between digits instead of imposing their absence. | Exact for positional products; keep carry c∈{−1,0,1} and a flag recording any nonconstant digit triple. `bounded_carries_iff` proves the arithmetic equivalence; the Python program uses it for finite optimization. |
| 12 | **Sparse step certificates.** Retain only a chosen subset of the short steps. | Always a one-way upper-bound transfer. For D=9, the seven steps {1,2,3,5,7,8,9} already give the same upper density 2/5; the all-step periodic witness attains it. Monotonicity in Lean; the example is checked in Python. |
| 13 | **Continuation state: occupied history + forbidden future.** Compress the raw 2D-bit suffix by identifying states with the same future behavior under the rules below. | Exact, not a relaxation. Lean proves the update, the vanishing beyond D, and the admission test. Reproduces the known finite certificates and enables larger D. |

## Two routes that improved the finite computation

### A. Future-mask automaton (upper-bound side)

Before slot n, H encodes occupancy of n−d for d=1,...,D and F encodes whether a pair entirely before n forbids n+j, j=0,...,D−1. There are no such forbidden slots beyond this range. Appending b=1 requires F's low bit to be clear. After appending b, the update is:

    H' = ((H << 1) | b) & mask
    F' = (F >> 1) | (H if b else 0)

For sparse steps, mask the added bits by the active-step mask. An existing obstruction shifts; each new one is made by a pair with midpoint n and a left point n−d. This proves the rule pointwise. Inducting on appended bits now shows that two histories with identical (H,F) have identical allowed continuations. The worst-case memory is still exponential in D. At D=13 the reachable state count fell from 204,380 to 22,849.

For each periodic lower witness, the verifier checks all cyclic steps up to D and verifies an integer potential on every reachable edge, as in the earlier short-step calculation. These are exact densities, not fitted data.

| D | Density | Compressed reachable states |
|---:|---:|---:|
| 10 | 4/11 | 3,069 |
| 11 | 1/3 | 6,234 |
| 12 | 56/177 | 11,752 |
| 13 | 6/19 | 22,849 |
| 14 | 6/19 | 36,324 |
| 15 | 6/19 | 74,794 |

### B. Signed carries (construction side)

In low-to-high digit order put v_i=x_i+z_i−2y_i. Zero total defect is exactly a carry path from 0 to 0 satisfying v_i+c_i=m_i c_(i+1), where m_i is the radix at position i. Since |v_i|≤2(m_i−1), carries stay in {−1,0,1}. A path is nontrivial if some digit triple is nonconstant. Thus a product is 3-AP-free precisely when no marked zero-to-zero path exists. Dynamic programming uses subsets of the six carry/flag states and maximizes the product of alphabet sizes.

In four radix-6 positions this exhaustive restricted-family search finds **72** points in an interval of length 972, versus **16** when the same alphabet is repeated across all four positions. Direct enumeration verifies the 72-point witness. This is not a record for r₃(972) and not a better asymptotic lower bound. Reflection of a digit alphabet can change whether the product is free; the concrete nine-point example is verified in Lean.

## Verification and next target

    lean -DwarningAsError=true research/142/Routes.lean
    python3 research/142/verify_routes.py

Lean 4.19.0 audited 17 named declarations, with no axioms or only propext and Quot.sound. The numerical density and optimization certificates above were run in Python; they were not all computed in Lean. Previous proofs of the transfer from short-step density to the original interval problem remain in the [case-study note](README.md).

The strongest follow-up on the upper-bound side is to avoid enumerating (H,F) entirely: try potentials depending on coarser summaries of future forbidden bits, but test that all merged transitions still satisfy the edge inequality. On the construction side, try coupled alphabets or nonstationary carry-budget schedules, then compare the resulting densities against actual asymptotic baselines rather than same-alphabet products alone.

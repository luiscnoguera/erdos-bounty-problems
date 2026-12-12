# Erdős #142: a topology-inspired decomposition for every progression length

**Status: Partial.** This note decomposes all progression lengths k≥3. It gives exact finite reconstruction, a quantitative transfer from local step bounds, and a smaller alphabet of carry vectors. It does not establish a new unrestricted asymptotic bound.

## 1. Where the tools come from

The proof files in [Topology Open Problems](https://github.com/luiscnoguera/Topology-Open-Problems) supply different transfer patterns. These are transfers of proof ideas, not applications of the topological theorems to arithmetic.

| Proof read | What is transferred here |
|---|---|
| [P29](https://github.com/luiscnoguera/Topology-Open-Problems/blob/main/solved/P29/README.md) | Do not stop at encoding. Construct the inverse witness: the residue stack both detects every actual progression and reconstructs a genuine progression from any failed slice test. |
| [P18](https://github.com/luiscnoguera/Topology-Open-Problems/blob/main/solved/P18/README.md) and [P20](https://github.com/luiscnoguera/Topology-Open-Problems/blob/main/solved/P20/README.md) | Projection can forget precisely the pairs that need separation. Here independent residue slices forget mixed progressions; two explicit compatibility profiles repair the loss for k=3. |
| [P62–P63](https://github.com/luiscnoguera/Topology-Open-Problems/blob/main/solved/P62-P63/README.md) | Test whether a small detector really suffices in both directions. Deleting either one of the two mixed profiles supplies a different counterexample, even at the same extremal size. |
| [P1004](https://github.com/luiscnoguera/Topology-Open-Problems/blob/main/solved/P1004/README.md) | Compose blocks with explicit budgets. Here charge the D vacant places needed to reset all cross-block obligations rather than assume block optima concatenate freely. |
| [P35](https://github.com/luiscnoguera/Topology-Open-Problems/blob/main/solved/P35/README.md) | Keep the coordinate data that decide compatibility, not unrelated whole histories. Here that gives shifted future masks and joint modular carry vectors, rather than independent coordinates that introduce fictitious transitions. |

## 2. Complete decomposition by the divisibility level of a step

Fix an integer base q≥2, not necessarily prime. Every d>0 factors as d=q^j u with q not dividing u, by repeated exact division. For any residue r modulo q^j, take the normalized slice A_(j,r)={a:r+q^j a belongs to A}. A progression of step d in A lies in a single slice at level j, and divides down to one of step u there. Conversely, a failed unit-step test in any normalized slice lifts to a genuine progression in A. Hence **the full problem is equivalent to excluding steps not divisible by q in every normalized residue slice**, not to checking the slices internally and ignoring the mixed steps. This is finite on a finite interval: no level with (k−1)q^j>N−1 contributes. Here “unit” in the theorem name means only “not divisible by q”; for composite q it need not be a unit modulo q.

The interface between q residue classes is exact for any length. Write the start as a+qX and the step as b+qT. Term i lands in residue (a+ib) mod q at normalized coordinate X+iT+floor((a+ib)/q). Thus the mixed-step condition is the joint emptiness of k explicitly shifted slice tests, with the zero step excluded. Lean proves both directions, the factorization theorem, and the divisibility-only branch.

## 3. The two mixed interfaces for three terms

For A⊂[0,N−1], write A=2E ∪ (2O+1), and further divide E and O into normalized parity slices E_0,E_1,O_0,O_1. Then A is 3-AP-free iff E and O are internally free and

    (E_0+E_1) ∩ O = empty,
    (1+O_0+O_1) ∩ E = empty.

Indeed the endpoints of an odd-step progression have the same parity while its midpoint has the other parity. An even-endpoint midpoint of 4a and 4b+2 is 2(a+b)+1; the odd-endpoint calculation adds one in normalized coordinates. The formal theorem expresses these same constraints before compressing their parity sums. The two requirements are independent: at N=8 the true maximum is 4, but removing either of the mixed clauses gives 5. Witnesses are {0,1,3,4,6} when the even-endpoint clause is removed, and {0,1,3,4,7} when the odd-endpoint clause is removed. All subsets of the eight-point interval were checked.

These interfaces give an exact **recombination algorithm**: enumerate even choices, suppress their forbidden odd positions, and enumerate the compatible odd choices with the reverse conflicts still enforced. To decide if r3(N) increases from r3(N−1), only the next size needs testing; translation lets the search anchor 0. The branch-and-bound solver uses exact maxima on independent small blocks as upper bounds and checks each new witness separately. It returns r3(64)=20 and matches every value for 1≤N≤64 in [OEIS A003002](https://oeis.org/A003002). This is verification, not a new extremal record.

A first written upper-bound interface comes from the sumsets: for instance |O|+|E_0+E_1| is at most the available number of odd sites. With both slices nonempty, |E_0+E_1|≥|E|−1 by the increasing path through two ordered summand sets. This gives only |A|≤floor(N/2)+1 in that case. A serious density bound would need to exploit both interfaces across many levels, not just the cardinality of one sumset.

## 4. Blocks and future obligations for general k

Let M_(k,D)(L) be the maximum size in an L-block avoiding k-term progressions with positive step at most D. The limiting density exists by partitioning into blocks (subadditivity). For any L≥1,

    M_(k,D)(L)/(L+D) ≤ rho_(k,D) ≤ M_(k,D)(L)/L.

Upper bound: partition into L-blocks. Lower bound: repeat an optimal block with D vacant sites between copies. A progression of allowed step cannot jump that gap. The universal padding D is sharp for arbitrary pairs of legal blocks: if only g<D vacancies are used, take a progression of step g+1 and split it into two nonempty pieces at consecutive terms. Each piece is legal alone and their union after padding contains the progression. This does not say the density ratio is sharp for optimal blocks.

At L=(k−1)D+1 the short-step maximum is exactly r_k(L), giving L rho_(k,D)≤r_k(L)≤(L+D)rho_(k,D), a loss of less than k/(k−1). It costs only an additive O_k(1) on the logarithmic density scale. For an asymptotic equivalent of r_k itself the constant-factor loss still matters.

For the finite automaton, keep (k−2)D recent occupancy bits and a mask of the next D forbidden sites. One appends a point only if the corresponding bit is clear. Old forbiddances shift. A new one is generated exactly when a completed (k−1)-term prefix uses the new point as its last term; checking that prefix needs at most (k−2)D bits of past occupancy. The general update, the finite horizon for pending sites, and the admissibility criterion are proved in Lean.

## 5. Joint carries are polynomially many before restricting alphabets

For k synchronous digit words, use the k−2 second differences jointly. At the end of a low prefix of modulus P, a live vector has prefix values x_i that form an arithmetic progression modulo P. Write x_i/P={alpha+i beta}, with 0≤alpha,beta<1. If b_i=floor(alpha+i beta)−floor(alpha+(i−1)beta), then b_i∈{0,1}, and the normalized second-difference carry is c_i=b_i−b_(i+1). In particular nonzero signs alternate. Lean checks the algebra of the carry identity. Tracking coordinates independently is wrong: for k=4 and alphabet {0,1,2}, each projected defect can be +3 but the vector (+3,+3) cannot be realized by a quadruple. The difference between its last and first successive gaps would have to be 6, larger than the maximum 4.

The ambient family (before restricting the digit alphabets) has exactly

    sum_(q=1 to k−1) (k−q) phi(q)

possible carry vectors. Indeed the overflow bits are precisely the finite lower mechanical words of length k−1, counted by [Mignosi's Sturmian-factor formula](https://doi.org/10.1016/0304-3975(91)90172-X). Taking successive differences identifies only the constant-zero and constant-one words. Boundary floor patterns are realized in nearby interior cells (move alpha slightly up, then perturb beta); each interior also meets a sufficiently fine base-M rational grid for every fixed M≥2. Thus these are genuine ambient prefix possibilities, not just a rectangular bound. The count is O(k³), replacing the naive 3^(k−2) vector alphabet. Tracking subsets of live vectors can still be expensive; this does not give a polynomial algorithm for the unrestricted problem.

The finite verifier enumerates rational cells and checks the counts, including 2,739 ambient vectors for k=30. In the specific k=4, radix-6 positional-product model it checks all 55 nonempty 4-AP-free digit alphabets, five reachable carry subsets and the exact growth sqrt(10) per digit using an integer potential certificate. The two-digit set {0,1,2,4,5,12,13,14,16,17} is 4-AP-free modulo 36 (Lean verifies the finite table); hence radix-36 products give r4(36^t)≥10^t, by looking at the first digit where the step is nonzero. No improved unrestricted asymptotic is claimed.

## 6. Reproduction and what is left

    lean -DwarningAsError=true research/142/Decompose.lean
    python3 research/142/verify_decomposition.py
    node research/142/parity_solver.js 64

Twelve Lean declarations were audited with no sorryAx (only propext and Quot.sound). The finite solvers, carry orbit counts, and growth certificate were checked independently by executable tests. Block density limits and the transfer from mechanical words are mathematical proofs written above, not Lean declarations.

The resulting ladder is now explicit: classify or bound mixed interfaces at one node, prove a composition inequality across divisibility levels, then transfer the resulting local density estimate via the block bound. The open step is the composition inequality strong enough as D grows. Separate slice estimates or a catalogue of finite automata do not prove it.

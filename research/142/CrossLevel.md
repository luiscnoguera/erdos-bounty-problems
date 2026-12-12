# Erdős #142: a cross-level budget and three reconstruction obstructions

**Status: partial.** For the base tools see [the decomposition](Decomposition.md). This note gives a quantitative conditional theorem under a spectral hypothesis and limitations on three exact or relaxed gluing models. It does not give a new general asymptotic estimate.

The transfer pattern comes directly from [P1004's block budgets](https://github.com/luiscnoguera/Topology-Open-Problems/blob/main/solved/P1004/README.md), [P1011(b)'s finite capacity from normalized mass](https://github.com/luiscnoguera/Topology-Open-Problems/blob/main/solved/P1011/P1011b.md), and [P35's finite-coordinate compatibility](https://github.com/luiscnoguera/Topology-Open-Problems/blob/main/solved/P35/README.md). These are analogies between proofs, not invocations of the topological statements.

## 1. An entropy budget for the mixed-parity interfaces

Take a nonempty 3-AP-free A⊆[0,2^n). At each normalized residue-tree node with interval length L≥4, write B_i={x:4x+i belongs to the normalized set} for its four grandchildren. Let alpha be the density at the node. Call the split balanced if each grandchild gets at least one eighth of the node's points.

Put M=L/2 and work on G=Z/M with normalized Fourier transform. Let B=B_0, C=B_2, and O={x:2x+1 belongs to the node}. The even-endpoint interface gives (B+C)∩O=empty in G: the actual sums never reach M, so there is no wraparound. Let beta,gamma,eta be their three densities on G. Using the convolution identity and Parseval (see [Green's additive combinatorics notes](https://people.maths.ox.ac.uk/greenbj/papers/additive-combinatorics.pdf)),

    beta gamma eta ≤ λ sqrt(gamma(1−gamma) eta(1−eta)),
    λ = max_{ξ≠0} |Fourier(1_B)(ξ)|.

Indeed the left side is the zero-frequency term of the vanishing three-set count, and Cauchy–Schwarz bounds the sum of all remaining frequencies. For a balanced node, beta,gamma,eta≥alpha/4, so λ≥alpha²/16. Thus every occupied node either has an imbalanced split or carries a definite spectral witness. A related exact integer certificate uses representation counts R(z): since R is zero on O, the sum of (M R(z)−|B||C|)² over all z is at least |O| (|B||C|)². This finite inequality is proved in Lean.

**Composition law.** Choose uniformly a member of A and follow its normalized residue path in chunks of two bits. At a node with child mass distribution p, charge KL(p || uniform). The expected sum of the charges equals log(2^n/|A|), including the last one-bit charge if n is odd. Proof: the entropy chain rule is just telescoping conditional log probabilities of the uniformly selected member, while the corresponding uniform bit code has cost n log 2. If some child's p<1/8, the charge is at least 1/32. To see this, group that child against the other three (log-sum inequality). The resulting binary divergence from 1/4 has second derivative at least 4 on (0,1), and is at least 2(p−1/4)²≥1/32, including endpoints by continuity.

Consequently, if the expected number of visited levels with a spectral witness is at most B, the density of A is at most exp(−(floor(n/2)−B)/32): every remaining visited full level is necessarily imbalanced. In particular, a uniform hypothesis excluding λ≥alpha²/16 on all occupied nodes gives power decay. For unrestricted A the missing theorem is to control spectral-witness levels; the same modes may recur coherently at multiple scales. The entropy inequality, Fourier interface, and their use here are written proofs; only finite algebraic kernels are compiled in Lean. No novelty is claimed for the classical Fourier and entropy ingredients.

## 2. A cyclic reconstruction becomes a graph coloring problem

Use the group convention that a nonzero step of order two also counts, even when the first and last term agree. For odd q, the projection of a 3-AP-free subset of Z/(2q) into Z/q is injective: two lifts of the same residue create the order-two progression. On a projected set S, draw an edge x–z between distinct vertices if their midpoint in Z/q belongs to S. Then **S has a 3-AP-free lift iff this graph is bipartite.** Identify Z/(2q) with Z/q×Z/2. The midpoint equation in the parity factor depends only on equality of the endpoint colors; the middle color disappears on doubling. A proper 2-coloring reconstructs exactly the needed lift. The parity factor and coloring equivalence are verified in Lean; the CRT crosswalk is written.

A 5-term progression with distinct terms in S produces a triangle on its first, third and fifth vertices, using the intervening midpoints and the central term. The converse fails: {0,1,2,4,5,8} modulo 17 has no 5-term progression but has a midpoint triangle on {0,2,8}. More strongly, **any finite simple graph can occur as the non-isolated part of such a midpoint graph.** Encode its vertices as 2e_i and add e_i+e_j for every edge. Two vectors can have a present midpoint only if they have identical coordinate parity. The edge-encoding points have distinct nonzero parity vectors and hence are isolated; the original vertices have exactly the prescribed edges. Base 5 embeds the finite vector set into the integers without midpoint carries (each coefficient in x+z−2y has magnitude at most 4). Take an odd modulus greater than twice the maximum encoded point to avoid wraparound. This gives odd cycles of arbitrarily large girth, so checking only short odd cycles cannot certify a lift. No historical priority is claimed.

Python checks the cyclic equivalence on smaller moduli and explicit odd cycles through length nine. An independent coloring solver checks the cyclic maxima for odd q up to 27. At q=23 it computes 10, attained by an explicit cyclic-free lift modulo 46, larger than the interval value r3(23)=9. This is a finite gap, not an assertion of an asymptotic gap.

## 3. Exact width at a fixed length constrains block composition

Let a deterministic width-K digit program in base M accept exactly a k-AP-free subset A of [0,M^n) at length n; no restriction on other lengths. Write n=tL+r. At each viable low prefix, group the viable next L-digit blocks by ending state. Within one ending state all blocks can use a single accepting suffix. Any progression among these block values would lift by a common affine map (fixed low prefix and fixed high suffix). Hence at most r_k(M^L) choices occur in each state class. Iteration gives

    |A| ≤ M^r min(M^L, K r_k(M^L))^t.

The affine witness and counting iteration are in Lean. The same bound holds for nondeterministic programs by a union over boundary-state sequences: for each sequence and fixed remainder the compatible choices form a rectangle contained wholly in A. Overcounting cannot invalidate the upper bound.

For k=3 and fixed M, using [Raghavan's preprint upper bound](https://arxiv.org/abs/2603.27045) on the interval block extremum, a family with |A|≥M^n exp(−C sqrt(n)) must have log K≫ n^(1/10)/(log n)^(6/5), with constants depending on M and C. Substitute L of order a n^(3/5)/(log n)^(6/5) with sufficiently small fixed a: dividing the logarithmic loss by the number of blocks yields log K≥c L^(1/6)/log L−O(L/sqrt(n)). Thus even programs built separately for each length face a stretched-exponential state lower bound at the Behrend density scale. This limits the representation; it is not a stronger bound on r3.

A robust variant: for a deterministic program predicting membership in A, let precision p>0 be the true-positive fraction among accepted words. Boundary states and the remainder partition its accepted set into at most K^t M^r disjoint rectangles. Rectangles with true-positive density <p/2 contain at most half the true positives. In each other rectangle every block alphabet has at most 2r_k(M^L)/p entries: fix other blocks, bound the true members in that fiber by r_k(M^L), and average. Hence true positives are at most 2K^t M^r(2r_k(M^L)/p)^t. Constant precision and constant recall preserve the stated asymptotic obstruction.

## 4. Consistent local tests can fail to glue globally

For k≤m<N, and every test set of at most m of the N vertices, assign its labels to distinct abstract slots among m, choose k−1 slots uniformly, and report the chosen labels belonging to the test set. Exchangeability makes the local laws exactly compatible under restriction. Every supported local assignment is progression-free (at most k−1 selected points). Yet the point marginals report total expected mass (k−1)N/m, greater than k−1. No global law realizes them: each k-subset has zero probability of being wholly selected, so any global realization would select at most k−1 points almost surely.

In the Sherali–Adams convention where an original k-edge inequality is multiplied by at most t literal indicators, take m=t+k. All these lifted inequalities see at most m sites and hold in the compatible local laws. The relaxation therefore admits value at least (k−1)N/(t+k) when k≤m<N. In this particular hierarchy the number of tested coordinates must grow substantially to reach stretched-exponentially small relative density. This is a limitation of local relaxations, not a lower bound on r_k. Lean checks the restriction arithmetic for the simpler singleton variant; the exchangeable generalization and hierarchy interpretation are written.

## 5. Checks

    lean -DwarningAsError=true research/142/CrossLevel.lean
    python3 research/142/verify_cross_level.py
    node research/142/cyclic_solver.js

Seven Lean algebraic/interface theorems audited (only standard axioms, no sorryAx). Python checks the finite CRT equivalence, explicit cyclic-gap and odd-cycle witnesses, marginal restriction, and integer energy inequality on all nonempty 3-AP-free profiles in [0,7]. No claim that the asymptotic, combinatorial, or probabilistic arguments were fully formalized. The next useful target is multiscale control of the spectral-witness levels, not a new finite-state optimization alone.

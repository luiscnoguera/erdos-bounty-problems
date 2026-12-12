# Erdős #142 · U4 · Nearest midpoint representations and correlated deletion barriers

**Partial, k=3 only.** Continue [MidpointSampling](MidpointSampling.md) at b4a6b341f2c7fabe6b614d237a02df528c8950de; main was identical at the start. Keep the actual midpoint graph and the spectral potential sigma=Lambda/M. We use the expanded convex graph, including the singleton-exposure macros of MidpointSampling, so every actual midpoint closure can be realized while preserving a positive edge. We do NOT infer bounded rank, heavy labels, a short elementary path, or control of intermediate reciprocal debt from this realization. Macro price always refers to the actual completed state. No external Roth estimate is invoked.

We attack two concrete subclasses of correlated selection, consecutive endpoint partitions and fixed-cardinality deletions. The first has an exact nearest-representation reduction and a linear boundary-price certificate. The second has an exact matching-cover expectation and a genuine asymptotic local-deletion obstruction. Neither one is universally sufficient for the O_H(1/alpha) preparation budget.

## 1. Six observables and two mechanisms

| Observable | Preserves | Limitation |
|---|---|---|
| Nearest representative of a midpoint | The minimal endpoint interval witnessing that midpoint | Does not determine arbitrary nonconsecutive subset closures |
| Rank span d_m | Number of endpoint boundaries crossed by that representative | Does not measure ambient metric gap |
| Boundary coverage c_i | Number of midpoint labels lost when cutting the endpoint order | Individual losses of a child need not match aggregate loss |
| Unused carrier D0 | Exact zero-toll compression to the full clique closure | Does not itself price repeated reductions inside a closed carrier |
| Matching hitting count H_m(D) | Whether deleted endpoints destroy every representation of m | Correlations between different midpoint labels |
| Fixed-size deletion expectation | Average number of completely destroyed midpoint labels | A positive expectation test is sufficient, not necessary |
| Hamming-ball incidence | Number of low-multiplicity labels reachable per deleted endpoint on the ternary family | Not a generic incidence bound for arbitrary AP-free sets |

The first four objects give a new static criterion for consecutive partitions. The latter three give an independent selection/obstruction route that does not use consecutivity.

## 2. Clique interface and an exact price without equal-block assumptions

Let B={x_0<...<x_(b-1)} be a same-parity set of b>=2 distinct ordinary representatives, forming a full clique in the actual midpoint graph of K. Assume its ordinary midpoint is internal to K for every pair, and that Lambda=b-1. This is true for the largest parity clique at a padded interval root; it is also true on its actual full midpoint closure. More generally the results apply whenever these explicit hypotheses hold. Write M=|K|, and S_C=C union all ordinary pair midpoints of C, for C subset B. By AP-freeness S_C intersect A=C. Its graph is the complete graph on |C| vertices and its radius is |C|-1. All sites in S_C belong to K. Section 2 of MidpointSampling realizes the same S_C in the expanded convex graph.

For L>0 and h=|C| define the signed score

    P(C) = M(h-1)/(b-1) - (b-h)/L - |S_C|.                (1)

For h>=2, P(C)>0 guarantees a strictly self-financing macro via the rational price test of SpectralMidpointDebt, since spectral retention s=(h-1)/(b-1), p=|S_C|/M and U/M=(b-1)/M. This follows by multiplying (U/M)(1-s)<L(s-p) by M/L. Equality can also give a non-strict sufficient certificate when s>p; strict positivity is used here. For h=1, P(C)<0, so a winning score always keeps an edge. P(C) is a sufficient rational price test, not a necessary test for the logarithmic price of an actual cut.

For an arbitrary partition B=C_1 disjoint union ... disjoint union C_k, summing (1) gives the exact identity

    sum_j P(C_j) = D - (k-1)(M/(b-1)+b/L),
    D = M - sum_j |S_(C_j)|.                            (2)

No equal-block-size assumption is necessary. For consecutive blocks the closures are disjoint, since each is contained between its own extreme endpoints. For nonconsecutive blocks D is a signed defect; their closures can overlap. In either case a strictly positive right side forces a positive score of one actual closure. This is an **unweighted sum of individual price scores**, an alternative to the weighted block score of MidpointSampling. In particular the dominance theorem below concerns (2), not every weighted aggregate or every individually profitable child.

Let C0=S_B, D0=M-|C0|>=0. If D0>0 the full clique closure itself is a zero-spectral-toll compression (s=1), before any further restriction. The nontrivial closed-carrier case is D0=0. We retain D0 in all identities so the root can be tested directly.

## 3. Exact nearest-representation reduction

For each midpoint label m in C0 outside B, consider all pairs x_i,x_j in B with i<j and x_i+x_j=2m. These pair intervals are linearly ordered by inclusion: if the left endpoint of one is farther left, its right endpoint is farther right. Thus there is a unique innermost pair (i_m,j_m), simultaneously minimizing ordinary length and rank span. Put d_m=j_m-i_m. For every consecutive block [i,j] of endpoint ranks,

    m is in S_[i,j] iff i<=i_m<j_m<=j.                  (3)

The forward implication follows by nesting inside any representing pair in the block. The reverse implication uses the innermost pair itself. This is an exact compression of all midpoint representations for all consecutive blocks, even when many pairs give the same midpoint. It uses the ordinary midpoint and fails as a general claim across modular seams or arbitrary phase orderings.

For an internal endpoint boundary c=0,...,b-2, define

    C_c = {m: i_m<=c<j_m},   c_c=|C_c|.

For a partition by a nonempty set J of k-1 boundaries the missing midpoint labels are exactly the union of C_c over c in J. Indeed a midpoint survives in some block iff its nearest pair is not separated by any boundary. Every endpoint remains in one block, and closures of consecutive blocks are disjoint. Hence

    D = D0+|union_(c in J) C_c|.                        (4)

In particular the two-block defect at c is D0+c_c and sum_c c_c=sum_m d_m.

**Two-block dominance theorem.** If an aggregate multiblock partition passes (2), a two-block partition at one of its own boundaries passes (2). Proof: put P0=M/(b-1)+b/L. If every c in J has D0+c_c<=P0, then

    D <= D0+sum_(c in J)c_c
      <= |J| P0-(|J|-1)D0 <= |J| P0,

contrary to strict aggregate gain. For k=1, the only positive score is the free full closure compression D0>0. This theorem reduces the search for a passing unweighted aggregate of consecutive blocks to single boundaries. It does NOT say that if all two-block aggregates fail, every individual consecutive closure fails: one positive individual score may be outweighed by a negative companion. Nor does it cover nonconsecutive closures. The Lean theorem multiblock_forces_boundary verifies the arithmetic implication after clearing rational denominators, while nearest_pair_nested and interval_retains_nearest verify the key ordinary-order geometry.

### Shifted rank partitions and an explicit profile

Fix integer 1<=h<=b. For shift s=0,...,h-1 partition endpoint ranks by floor((i+s)/h), truncating at the ends. The number of shifts separating a pair of span d is min(h,d), since boundaries between its extremes hit exactly that many residue classes of the shift. Each internal boundary occurs in exactly one shift. Writing k_s for the number of nonempty blocks, (4) gives the exact averaged identities

    E_s D = D0 + (1/h) sum_m min(h,d_m),
    E_s(k_s-1) = (b-1)/h.                               (5)

In particular, if

    h D0 + sum_m min(h,d_m) > M + b(b-1)/L,             (6)

some shift passes (2) and therefore has one actual positive-score closure. The left side is nondecreasing in h, so h=b is the strongest of these averaged tests. At h=b, each shift has at most two blocks, consistent with the dominance theorem. Smaller h may be useful if an extra block size cap is imposed, but are not stronger for unbounded existence. There is no separate maximization of spectral retention and volume.

There is a simple incidence lower bound on this profile: put n=|C0|-b, the number of midpoint labels. Their nearest pairs are distinct (a pair determines its midpoint). For each r>=1 the number with d_m<=r is at most r b-r(r+1)/2 for r<b. In particular

    sum_m min(h,d_m) >= h n-b h(h-1)/2.                 (7)

To see this write the sum as h n minus the sum for r=1,...,h-1 of the number with d_m<=r and use the weaker upper bound rb. This is a sufficient check of (6) in sparse or highly unused carriers; it does not force (6) at high density. Conversely failure of all two-block aggregate tests forces c_c<=P0-D0 for every boundary and sum_m d_m<=(b-1)(P0-D0). The nearest-pair graph (one edge per midpoint label) then has that explicit cutwidth upper bound in the endpoint order. This is a structural statement about a present state, not a contradiction in itself.

### Exact ternary profile

For B=1+2T_d, where T_d is the d-digit ternary 0/1 set of MidpointSampling, b=2^d and C0=[1,3^d], so M=3^d, D0=0. The order of endpoints is their binary digit-mask order. Fix a midpoint sum string with at least one ternary digit 1. Its differing endpoint bits form a nonempty binary mask J. If its highest bit is 2^k, its nearest pair has rank difference

    d_m = 2^k-(J-2^k).

Indeed the highest differing bit determines the sign of the difference and taking all lower differing bits with opposite sign minimizes its positive absolute value. The common bits have no effect. There are 2^(d-|J|_bits) labels with this differing mask. Thus the span sum has the exact closed form

    sum_m d_m = (2^(d-1)+1) 3^(d-1)-2^(d-1).            (8)

For completeness group masks by their highest bit k. At k=0 the contribution is 2^(d-1). For k>=1, summing the lower masks with weights 2^(k-|lower|_bits) gives total weight 3^k and weighted mask value (2^k-1)3^(k-1). Multiply the resulting difference by 2^(d-1-k), obtaining 2^d 3^(k-1)+2^(d-1-k)3^(k-1). Sum the two geometric series over k=1,...,d-1 to obtain (8). At L=1 and h=b, (6) passes for all d>=5: the difference from M+b(b-1) is (b-4)M/6-b²+b/2, which is positive at d=5 and remains positive since (1-4/b)(3/2)^d increases. The particular highest-digit cut already passes for d=4; the averaged test is weaker there.

## 4. Fixed-cardinality deletion: exact expectation and a strong obstruction

Now assume the carrier is the full midpoint closure C0 of the clique B, so M=b+n. This assumption can always be arranged by the zero-toll preparation above in this clique interface. Delete a set D of t endpoints, with 1<=t<=b-2, retaining C=B minus D. For each midpoint label m, its representing unordered pairs form a matching of k_m edges. The midpoint is lost exactly when D meets every edge of this matching. Let H(D) count such lost labels. Then |S_C|=M-t-H(D). The exact rational score (1) becomes

    P(C) = H(D)-t(M/(b-1)-1+1/L).                       (9)

For unpriced strict spectral improvement (sigma_C>sigma) the exact criterion is H(D)>t(M/(b-1)-1), obtained by comparing (b-t-1)/|S_C| to (b-1)/M. These identities distinguish midpoint deletion from endpoint deletion.

**Fixed-size expectation.** If D is uniform among all t-subsets of B,

    E H(D) = sum_m [sum_(j=0)^k_m (-1)^j binom(k_m,j)
                           binom(b-2j,t)] / binom(b,t). (10)

The outer division is common to every midpoint. Proof: for a fixed matching, use inclusion-exclusion on the events that both endpoints of one of its edges are missed by D. For any j distinct edges, their 2j endpoints are disjoint, so the number of eligible t-subsets is binom(b-2j,t). Binom(n,t)=0 for t>n. This gives (10) exactly without assuming independent deletion or independent midpoint labels. If the expectation exceeds the right-hand threshold in (9), some actual fixed-cardinality sample yields a self-financing macro. For t=1, (10) is 2 times the number of unique-representation midpoints divided by b. Individual endpoint private degree can outperform that average.

On the other hand, a matching of size >t cannot be hit by D. Hence H(D)<=number of midpoint labels with k_m<=t, a deterministic obstruction to all fixed-size deletions if this number is below the threshold. One can sharpen it by counting incidences of low-multiplicity pairs at the deleted vertices, rather than counting all potentially deletable labels. This yields the following uniform family obstruction.

**Ternary local-deletion barrier.** For all sufficiently large d, in the ternary closed-carrier clique B=1+2T_d, EVERY deletion of t endpoints with

    1<=t<=floor(2^(d/10))

fails even to increase the normalized spectral reserve, although the highest-digit correlated split is self-financing at L=1 for d>=4. In fact its actual closure has strictly smaller sigma than the parent.

Proof. Each representing pair whose endpoint masks differ in k bits has midpoint matching size 2^(k-1), as proved in MidpointSampling. If its label is lost by deleting t vertices, necessarily 2^(k-1)<=t, so k<=1+floor(log_2 t)<=1+floor(d/10). For every lost label choose one of its representing pairs and a deleted endpoint of that pair. Each selected pair belongs to only one label, and the chosen endpoint has at most

    B_d = sum_(i=1)^(1+floor(d/10)) binom(d,i)

possible partners at these Hamming distances. Hence H(D)<=t B_d, uniformly for every D, without a probability argument.

For the asymptotic bound, use x=1/9 in (1+x)^d. Each term with i<=1+floor(d/10) has x^i>=x^(1+floor(d/10)), so

    B_d <= 9^(1+d/10) (10/9)^d = 9 c^d,
    c = 9^(1/10) (10/9) < 3/2.

The strict inequality is equivalent to the rational inequality 9(10/9)^10 < (3/2)^10. Since M/(b-1)> (3/2)^d, for large d we have B_d<M/(b-1)-1. Consequently H(D)<t(M/(b-1)-1) and the exact unpriced condition fails strictly. The proof treats EVERY deletion up to the stated exponentially growing threshold, not just a typical random subset. Removing additional sites from the closure is not included in this assertion: that could delete surviving midpoints and alter the actual graph, so it is a different spectral selection. No claim of failure for all convex restrictions is made. This barrier shows that greedy local deletion of endpoints with their actual closure cannot provide universal spectral gain, and that correlated bulk deletion can be essential.

## 5. Exact nonconsecutive rescue and scope of experiments

In the odd cyclic group Z/71 take B={3,5,11,15,21,29,33,35}, and K=S_B, the actual ordinary midpoint closure of size 29. Direct pair checking gives modular AP-freeness by padding, and K is reachable by the free closure macro from [1,35]. Its graph is K8 with Lambda=7. At price L=1 every proper consecutive block of at least two endpoints has strictly negative rational score (1); the maximum is -1/7, attained by deleting the smallest endpoint. But the nonconsecutive set C={5,11,15,21,29,35} has |S_C|=18, Lambda'=5, and score 5/7>0. Thus a nonconsecutive correlated closure is self-financing at the same price. This refutes sufficiency of searching all consecutive closures for this rational selector, not the existence of another ordinary phase cut or a cheaper logarithmic-price macro. It is stronger than simply finding a case where (6) is inconclusive.

The finite verifier [verify_closure_span.py](verify_closure_span.py) was executed locally using exact integer and Fraction arithmetic. It checks the nearest-pair containment, all contiguous block closures, every shifted partition, the defect/score identity and the incidence lower bound on 499 generated same-parity AP-free states with 4632 profiles (3629 passing (6)), plus the ternary examples. The 150 additional fixed-deletion states contribute 1037 exact expectation rows (281 passing at L=1), exhaustively enumerating subsets of each deletion size. It checks the nonconsecutive example and the large ternary Hamming bounds at d=100,200,500,1000 using exact integers. The asymptotic theorem is the written uniform proof in section 4, not an extrapolation of these experiments.

[ClosureSpan.lean](ClosureSpan.lean) compiled in repository CI [run 49005618299](https://github.com/luiscnoguera/erdos-bounty-problems/actions/runs/49005618299) at head 78e64c8e631822c918d2673e6b24c7bd8898334e, pinned Lean 4.19.0. Its six printed declarations certify nesting, uniqueness, retention of the nearest pair, crossing inheritance, and the arithmetic multiblock dominance and its contrapositive. All 25 modules compiled, 139 axiom reports were printed, and no sorryAx was reported. The full finite midpoint-label coverage identity, fixed-size probability expectation and asymptotic ternary obstruction are written proofs, not fully Lean-formalized statements.

## 6. Remaining dependency

The next step is to force a genuinely nonlocal correlated selection in closed carriers: a supplied endpoint partition or subset must satisfy the actual spectral price, or a different bounded-debt preparation must be exhibited. For ordinary cliques, nearest-pair cutwidth now characterizes the obstruction to the unweighted consecutive aggregate; the low-multiplicity matching incidence controls the obstruction to local endpoint deletion. The nonconsecutive rescue shows that neither obstruction alone is an invariant of all possible branches. The results do not prove a universal O_H(1/alpha) preparation bound, nor a new extremal asymptotic. The previously proved unpriced terminal macro remains available in the expanded graph; the original heavy-signature graph is not changed. Status Partial, exclusively k=3.

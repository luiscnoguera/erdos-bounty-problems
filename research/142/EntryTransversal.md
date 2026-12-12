# Erdős #142 · U4 · Defect transversals and a median-tree reserve

**Partial, k=3.** Continuation of [BranchReserve](BranchReserve.md), checkpoint 866aab6c557ee3cee459e084ddb6178e0f32c8f6. Use its exact odd cyclic, convex-lift model, active injective axis 1, modular 3-AP-free A⊆K, M=|K|, a=|A|, alpha=a/M, fixed integer H>=2, initial heavy signature, and stop at a<=H. Write J=12 pi H and kappa=alpha/J. All old-axis restrictions retain the compatible lifts and signatures. No new Fourier premise, rank increase, or general bound is asserted. Direct terminal escape remains available independently of both mechanisms below.

## 1. Decompose and redefine

The two problems are different: entry can pay a finite preparation debt; continuation must repeatedly choose a productive side preserving a certificate. All quantities below are fixed by the present data, before a gaining branch is known.

| Object | Measures / preserves | Forgets / limitation | Lemma enabled |
|---|---|---|---|
| Defect interval D=[i,j-1] in A-edge ranks, separately tagged gap and signature | Exact location and reason a consecutive A block fails R | How much a particular split gains | Stab every defect with a small number of old-axis boundaries |
| Defect packing number tau (maximum number of pairwise edge-disjoint D); tau_g,tau_h for separate tags | Number of geographically separated repairs needed, with max(tau_g,tau_h)<=tau<=tau_g+tau_h | Mass of cells, signed density, and actual cut prices | A minimal partition into R cells; bound entry price using retention |
| Accessibility loss eta | A-mass of cells whose isolating prefix and suffix both fail the heavy condition at the intermediate state | Gain and gap distribution | Retain the original state hypotheses during a two-cut preparation |
| Entry debt (c,g, negative part of g-rho c) | Same cell's volume, density and actual budget score at price rho | What happens after entry | RunningBudget composition with a single macro charge |
| Median endpoint margin m=|k M-b c|/b² at a node of size b, k=floor(b/2), c the selected prefix size | Cumulative mass imbalance instead of maximum gap; balanced A retention | All other thresholds, even if better | A one-cut quantitative gain independent of maximum hole size |
| Median-tree certificate Mcal | All nodes of an explicitly fixed full partition tree, including losing children | Blocks not in the tree; arbitrary fresh-axis cuts | Closed alternative to R, with halving retention |

Do not define a reserve by the existence of a profitable future branch. The two developed objects are the defect transversal (entry) and the median tree (continuation). Merely bounding tau_g ignores splitting of old labels; a global heavy label alone does not control tau_h. The Z/17 blocked descendant has a signature defect with no gap defect. Merely requiring a median cut to gain at the root says nothing about the rest of its tree. A median margin can vanish even with R (example in §4). The large dilated ternary example defeats the old gap requirement but not either new mechanism.

## 2. Route A: stab the bad blocks before selecting a child

Order A in axis 1 as x_1<...<x_a, and let g_i count K points strictly between x_i and x_{i+1}. For a block [i,j], b=j-i+1>H, declare a gap defect if 18H max_{i<=t<j} g_t<b, and a signature defect if H max_label count_in_[i,j]<b. Each defect gives the nonempty interval of edges [i,j-1]. Take the union family, and let tau be its interval packing number. A defect crossing a chosen boundary does not survive inside a cell; one wholly inside a cell does survive unchanged. This is a static test on the parent, not a selection of a successful branch.

**Transversal lemma (exact).** For every such state, the minimum number of A-edge boundaries meeting all defect intervals equals tau. Cutting K immediately after x_e for those boundaries e partitions it into m=tau+1 nonempty cells, all with A-restrictions in R (terminal cells included). Conversely any partition by old-axis thresholds into consecutive nonempty A-blocks all satisfying R must meet every defect, so has at least tau+1 cells.

Proof: process intervals in increasing right endpoint, selecting the right endpoint of the first interval not yet hit. The intervals that cause selections are pairwise edge-disjoint: the next one has left endpoint beyond the last selection, since its right endpoint is no earlier. Every interval is hit and each disjoint witness needs a distinct boundary. Thus the selected count is both a packing and a hitting bound. The same proof applies to the two tagged families; their union gives max(tau_g,tau_h)<=tau<=tau_g+tau_h. A consecutive block of A inside a cell has exactly its original internal K gaps and signatures. If it failed R, the corresponding defect interval would be unhit, impossible. The converse follows for the same reason. Thresholds immediately before the next A point also work; only the distribution of boundary holes changes, not the internal block certificate. The cells are intersections with intervals in the existing lift, hence convex. This does not use the signed spectral test.

**Priced entry theorem.** For every state above, construct this partition, with q_i=|A∩K_i|/a and p_i=|K_i|/M. Call a cell accessible if it is an end cell, or at least one enclosing prefix ending at its right boundary or enclosing suffix starting at its left boundary has a heavy signature (or is terminal). Let eta=sum q_i over inaccessible cells. For any 0<epsilon<1-eta, a single accessible cell K_* in R (or terminal) satisfies, simultaneously,

    q >= epsilon/m,    alpha_*/alpha=q/p >= beta:=1-eta-epsilon,
    p >= alpha q,      c=log(1/p)=g+log(1/q),  g=log(alpha_*/alpha).

It is reached by at most two old-axis cuts, preserving geometry, AP-freeness and the heavy condition at every nonterminal intermediate state. The preparation need not gain density at each cut. If all cells are accessible and min_i q_i>=lambda>0, one can instead choose q>=lambda and alpha_*>=alpha. In particular this applies to interval roots with only axis 1 active, and the accessibility condition can replace the stronger hypothesis that every consecutive block is heavy.

Proof: discard inaccessible cells and those with q_i<epsilon/m. Their combined A-mass is at most eta+epsilon, so the retained q-sum is >=beta and their p-sum is <=1. A retained cell of maximal q_i/p_i therefore has ratio >=beta, and it meets the same retention bound. If none is discarded, sum q_i=sum p_i=1 gives a ratio >=1. The intermediate cut is the accessible enclosing prefix or suffix; the second cut isolates the desired cell. End cells require one cut. Terminal intermediate states require no further iteration; if one elects to continue the preparation, the subset also remains terminal. Both cuts are old-lift convex restrictions with positive retained A. Inclusion A⊆K gives p>=alpha q. The identity for c follows algebraically from alpha_*/alpha=q/p. No independent maximizers are combined.

A sharper density-loss estimate uses the actual removed p-mass: for discarded union D, the retained ratio is >=(1-q_D)/(1-p_D). In particular p_D>=q_D suffices for no loss; the retained-cell retention bound is unchanged. The theorem is conditional on a small tau and acceptable eta for quantitative entry, not conditional on already having found a gaining R child. It always produces a finite partition, but tau may be enormous. If every cell is small, selecting one may discard most of A.

**Budget.** With any RunningBudget price 0<=rho<=1 the net preparation score is

    g-rho c=(1-rho)g-rho log(1/q)
       >= (1-rho)log beta-rho log(m/epsilon).

Charge the preparation as one macro move (no witness is invoked between its cuts). Its negative score debt is at most (1-rho)log(1/beta)+rho log(m/epsilon). This bounds the *net* debt, not the sum of negative parts of two separately priced moves. If the selected cell is terminal, stop. Otherwise apply the already proved [R closure](BranchReserve.md#3-a-hereditary-rank-free-certificate-conditional-and-strictly-weaker-than-a-support-cap) from alpha_*. The exact revised size inequality for an interval root n, alpha_0, is

    log n <= log(H/alpha_0) + log(1/q)
             + ((J+1)/alpha_*) log(J/alpha_*).

Indeed a_terminal>=a_0 q (alpha_*/J)^t and t<=(J+1)/alpha_* by the original reciprocal-density budget. In particular the two last terms can be bounded by log(m/epsilon)+((J+1)/(beta alpha_0))log(J/(beta alpha_0)). For fixed H, beta bounded below, epsilon bounded below and m polynomial in 1/alpha_0, this recovers only the previous conditional O_H(log log n/log n) density scale. There is no uniform bound of this form on tau here. The joint surplus loss inequality is not used: entry is a priced preparation, not a claim that Cbar is small for the old weighted candidate family.

**Limits.** The previous Z/17 descendant K={1,3,5,6,7,8}, A={1,3,6,7}, axes=(1,8), H=2 has exactly the defect on its first three A points (signature only). Its single transversal boundary is after 3; the prefix is terminal with q=1/2, p=1/3. This is not a universal continuation obstruction. Conversely tau can grow without bound at fixed H=2: use the large gap-defective seed A_0⊆[1,P] of §3, and form A=A_0+L T with L>2P, T any ordinary AP-free ternary 0/1 digit product. A relation x+z=2y reduces modulo L to a seed relation because the seed defect has absolute value <L, and then to a relation in T. Pad the resulting interval into an odd group of order twice its length plus one. Each copy of A_0 has the same internal gaps and is a consecutive defect block, and the corresponding edge intervals are disjoint. Thus tau_g>=|T|. This refutes a uniform constant bound, not a polynomial bound in 1/alpha (the densities decrease). No claim that every state with large tau lacks another cheap entry.

## 3. Adversarial large example: a one-cut entry into R

Use exactly the seed from BranchReserve §5: P=3^22=31381059609, r=19612169989 coprime to P, T the 2^22 ternary 0/1 words, A=1+(rT mod P), K=[1,P], ambient Z/(2P+1), axis 1, H=2. Modular AP-freeness of T follows digit by digit modulo 3 and division, and is preserved by dilation. The resulting set is ordinary AP-free and then modular AP-free in the padded ambient group. The maximal internal gap is 104361<2^22/36, so the full A-block fails R. All blocks satisfy the heavy condition by the two parity labels.

To verify the gap criterion without enumerating quadratic many blocks, use the following exact equivalence. For an A-block of size b, split at a largest internal gap (fix the leftmost tie), and recurse on both halves. A block satisfies the all-subblocks gap requirement iff every node of this maximum-gap tree with size c>H has split gap >=c/(18H). Necessity is immediate. For sufficiency, any subblock of size >H has a smallest containing node in this tree; it crosses that node's split gap, which is >= node_size/(18H) >= subblock_size/(18H). It suffices to stop at size <=18H when the block-heavy property holds: the compatible midpoint argument in BranchReserve supplies at least one hole in each nonterminal subblock. This equivalence also works in a noninterval carrier by using K ranks.

The exact checker verifies both halves of the original ordered A (each with 2097152 points) satisfy R using this tree. Therefore all defective blocks cross the median A edge, and tau=tau_g=1, tau_h=0. The root itself provides a nonempty defect witness, so one boundary is optimal. Choosing the threshold immediately after the lower median x_{a/2}=15690359242 gives the actual child

    K_*=[1,15690359242], A_*=A intersect K_*,
    q=1/2, p=15690359242/31381059609,
    q-p=341125/62762119218,
    alpha_*/alpha=31381059609/31380718484 > 1.

The surplus is even >=alpha/(72), hence above the original kappa (H=2). The volume price is log(31381059609/15690359242)≈0.69315805; the log-density gain is log(31381059609/31380718484)>0. All quantities refer to the same child, with no new axis. This is a concrete entry into R for a root that fails R, not a claim that all such roots have tau=1. For this example the exact revised bound in §2 has log(1/q)=log 2 and the increased alpha_*; the one-cut price does not double-charge the gain. The arithmetic certificate uses the supplied finite input, not an asymptotic family of uniform guarantees.

## 4. Route B: a smaller predetermined family, based on median imbalance

For every state fix the following full binary partition tree, independent of R and of branch success. At each node with b=|A_node|>H, m=|K_node|, order the A points in the existing injective axis 1 and set k=floor(b/2). Consider the two thresholds immediately after x_k and immediately before x_{k+1}. Their prefix carrier sizes are c_0,c_1. Choose c maximizing |k m-b c|, breaking ties in favor of c_0. Split into both children at that threshold, even if the discrepancy is zero or a child lacks a heavy label. Recursively do this for *both* children until b<=H. This is a deterministic finite partition with positive A in each child; no branch has been chosen yet. Write v=k m-b c and define the median-tree certificate Mcal: every nonterminal node in this fixed tree has a heavy signature and

    36H |v| >= b².

This is a smaller family than all consecutive A-blocks, with at most a-1 nonterminal nodes. Its condition is different from a gap lower bound; neither R nor Mcal alone implies the other. The union R or Mcal is a strictly weaker continuation reserve than R. The test for Mcal is not 'there is some successful branch': every node, including all losing sides, is tested with a prescribed local rule. No signature is appended.

**Median continuation theorem.** For every state satisfying Mcal, if b>H, the winning side of the specified median threshold is a single admissible child with

    q-p=|v|/(b m) >= alpha/(36H)>alpha/J,
    q>=floor(b/2)/b>=1/3,  p>=alpha q.

The child is terminal or satisfies Mcal. In particular there is a complete branch, with at most ceil(log_2(a/H)) moves, and with the original reciprocal-density step bound (J+1)/alpha_0 as well.

Proof: the signed discrepancy of the prefix is k/b-c/m, and the suffix has the opposite discrepancy. The prescribed lower bound on |v| supplies the gaining orientation. Both retain a nonempty A block, of size floor(b/2) or ceil(b/2), so q>=1/3 for b>=3. Each carrier is a convex restriction in the same lift. Its fixed partition tree is literally a subtree of the original one: the local rule depends only on the restricted carrier and A with the same tie convention. All of its nonterminal nodes inherit the certificate, and terminal children have a heavy signature automatically. Thus the chosen child, not merely one of two witnesses, has every property. Induction bounds the retained size by ceil(a/2^t); the reciprocal-density argument is the one already proved in BranchReserve. This is a preservation proof, not just a root margin check.

The balanced retention gives a cheaper RunningBudget accounting than for R. Each cost c_log=g+log(1/q)<=g+log 3; gains telescope once. Hence for an interval root satisfying Mcal,

    log n <= log(H/alpha_0) + ((J+1)/alpha_0) log 3,

so alpha_0=O_H(1/log n) *conditionally on Mcal*. The original R branch retains only the weaker guarantee in BranchReserve. The union reserve preserves a path by staying in whichever certificate applies; it inherits the weaker of the two quantitative bounds unless the median certificate holds. The median conditional estimate is still weaker than known general Roth estimates (see [the benchmark in the research tree](README.md)); it is not an improvement for r_3(n) over arbitrary AP-free sets, nor an asymptotic equivalent.

**Large test and strictness.** On the exact large example of §3, integer checks of the entire fixed median tree yield 2,097,151 nonterminal nodes and zero margin failures. All nodes have <=2 parity labels. Thus Mcal holds although R fails. The deterministic gaining branch has 21 cuts and ends at |A|=2, |K|=143. The median rule's first cut is precisely the one-cut entry of §3, but the median continuation proof does not depend on that fact. The verifier compares |v| to ceil(b²/72) rather than multiplying by 72; the int64 products b*m and b²+71 are explicitly bounded. No floating-point test certifies a margin.

**What fails without the margin:** in Z/17 let K=[1,8], A={2,4,5,7}, H=2, axis 1. It is AP-free (all pair midpoints absent, no wrap), and R holds by the small-block midpoint shortcut. But at the central gap between 4 and 5, the two thresholds are identical on K and split both A and K exactly in half. Thus v=0, and this median rule cannot produce a positive first move. This refutes universal initialization of Mcal, not of the union R or Mcal, and not a general branch. A root-only passing margin is also insufficient. In Z/27 take K=[1,13], A={2,3,6,8,11,12}, H=2, axis 1. The six points are AP-free by pair checking and padding. The median rule compares c=6 and c=7, giving v=3 and v=-3; the tie selects c=6. This passes 72|v|>=36 and its winning prefix has A'={2,3,6}, K'=[1,6]. In the child the median gap between 2 and 3 is empty, c=2, k=1, b=3, m=6 and v=0. The first move is admissible, but the prescribed next move fails. R or another rule can still close this example.

## 5. Verification and pending dependency

Run from the repository root:

    python3 research/142/verify_branch.py --large
    python3 research/142/verify_entry.py --large

Both commands were executed. The previous checker reproduces all recorded counts and the gap obstruction. The new checker enumerates 255 AP-free interval roots (n=3,...,9, a>=3), 4,411 state/H rows including unrestricted appended axes with heavy root signatures (repetitions counted), 124 median-certificate failures, and 544 rows containing signature defects among the appended-axis rows. It checks the static transversal partition and the same-cell price/retention inequalities with exact fractions, and independently tests the explicit small obstructions. The large case uses NumPy integer arithmetic, with split modular multiplication and overflow-safe median inequalities. Counts and literal examples are finite checks only. The interval transversal, maximum-gap tree equivalence, priced entry, median preservation and budget are written proofs. No Lean compiler was available; no new Lean theorem is claimed.

**U4 status:** entry is proved under a quantitative defect-packing and accessibility hypothesis; median continuation is proved under Mcal; both escape the known large gap counterexample. Universal constant tau is refuted, universal Mcal is refuted, but neither refutes all branches. Next: bound tau at useful density-dependent scale (or control the mass of inaccessible/tiny cells) for arbitrary interval roots not covered by R or Mcal, or prove an affordable alternate certificate there. The union's universal initialization remains open. Direct terminal escape remains a separate alternative. No change to the original Partial status, k>3, or any other research node.

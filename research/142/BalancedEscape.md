# Erdős #142 · U4 · Balanced gap escape and a relative small-doubling toll bound

**Partial, k=3.** Continuation of [BackwardSaturation](BackwardSaturation.md) at adea62921c13172317464695d65519221f1085e0 (main was identical before this work). Use its exact odd cyclic group, convex carrier K in fixed nonnegative phase lifts, active injective axis 1, nonempty modular 3-AP-free A⊆K, a=|A|, M=|K|, alpha=a/M, fixed integer H>=2, and stop at a<=H. Every nonterminal state must have a heavy old signature (at least a/H of A). The fixed median rule compares the thresholds immediately after and immediately before the two central A points, with k=floor(a/2) points in the prefix and tie favoring the earlier threshold. A median fault is 36H |kM-ac|<a² at the selected prefix size c. The backward toll W is the minimum sum of log(1/q) over faulty edges of admissible density-nondecreasing median paths, infinity if none. No other problem is treated here.

Two advances are distinct. The arithmetic small-doubling reduction proves an a priori bound for every **finite** W using an existing global Roth theorem, not a new proof of that theorem. The balanced gap rule gives a new internal retention guarantee on the existing hereditary reserve R and improves its conditional budget. It can bypass a genuine fixed-median dead end at a reachable state.

## 1. Decompose the obstruction before selecting a branch

Separate (i) what a median fault forces locally, (ii) why those constraints can recur on the chosen branch, and (iii) what arithmetic actually limits their total price. Counting losing branches does not answer (ii) or (iii).

| Observable | Measures / retains | Loses / limit | Lemma enabled |
|---|---|---|---|
| Median rank error: max_i |c_i-kM/a| at the two prescribed endpoints | Local balance and the actual central K-gap | Off-median discrepancies and all other gaps | Exact local consequences of a fault, §2 |
| Reciprocal drift on a side: (p-q)/(alpha q) | Signed density debt of the same side, including losing sides | Which signatures remain; zero drift need not spend anything | Bounds density change per almost-neutral split, §2 |
| Spent rank reserve log(a/H) | Total log-retention toll, decreasing by log(1/q) on each cut | Does not distinguish faults from productive moves | W<=log a on a viable path; alone circular as an independent density proof |
| Midpoint compression D_B=|B+B|/|B| for a heavy compatible label B, using integer axis-1 representatives | Actual additive relations in one large part of A, not the visual spacing of A | Ordered location of holes; cannot choose a median child | Small-doubling model in a short interval, §3 |
| Central protected gap: largest K-rank gap inside a deterministically trimmed A-block | Large discrepancy with both A-sides of uniformly positive mass | Total defect count and heavy labels outside the current block | Balanced continuation in R, §4 |
| Midpoint gap occupancy: number of internal gaps containing a midpoint from a specified compatible endpoint class | Concentration versus dispersion of genuine missing points | Their signs in the prefix discrepancy and future cell labels | A pigeonhole lower bound on one gap if enough midpoint holes concentrate; no such universal concentration proved |
| Hybrid admissibility graph with a fixed median and central-gap candidate list | Actual common child, label check, and terminal recovery | Not an a priori estimate just by saturating it | An exact certificate that can bypass a forbidden median, §4 |

The two developed mechanisms are midpoint compression and the central protected gap. The rank reserve is not renamed as a new bound: without an independent upper estimate on a it gives only the original scale problem. The median error is not a uniformity test. The hybrid graph is a finite certificate interface, not a replacement for an arithmetic inequality.

## 2. What a median fault really forces; all-branches tests

Write b=|A_v|, m=|K_v| at a node, k=floor(b/2), and c_0,c_1 for the two prefix carrier counts (after x_k, before x_(k+1)). Then c_1-c_0=g is the number of K holes in the central A-gap. Put v_i=km-bc_i.

**Local fault identities.** A fault implies, at both endpoints,

    |c_i-km/b| < b/(36H),        g < b/(18H).

Indeed |v_i|<b²/(36H) for both i, since the larger absolute value was chosen; and |v_0-v_1|=bg. For either nonempty A-side at the prescribed cut, q>=1/3 and |p-q|<alpha_v/(36H). Its reciprocal-density change is exactly

    1/alpha_child - 1/alpha_v = (p-q)/(alpha_v q),

of absolute value <1/(12H). This includes the discarded sibling; the chosen nondecreasing side has nonpositive drift. These facts give local balance at a single rank. They say nothing about all interior gaps or all prefixes, and allow zero density drift for a long time. No AP is inferred from rank balance.

### An unbounded number of unavoidable faults, with the correct density scale

For every integer d>=0 define a set S_d in [0,L_d-1]:

    L_0=1, S_0={0};
    B_d=3 L_(d-1)-2, L_d=2 B_d;
    S_d=3 S_(d-1) union (B_d+3 S_(d-1)).

Then L_d=(6^d+4)/5 and |S_d|=2^d. Both endpoints are present, and the two copies occupy tight adjacent half-intervals of length B_d. Since B_d=1 mod 3, the two copies have residues 0 and 1 modulo 3. A 3-AP equation among these residues is monochromatic, so induction proves ordinary AP-freeness. Translate by one and embed in the interval root K=[1,L_d] in Z/(2L_d+1) with axis 1. Padding excludes wrap of integer second differences. Every restriction has at most two signatures.

At depth t of ANY admissible fixed-median path, before termination, the state is a translated copy of 3^t S_(d-t) in its tight integer carrier, with b=2^(d-t). The two halves of the next copy have equal A-count and equal tight carrier length; the number of holes between them is g=3^t-1. Therefore the two endpoint margins are +bg/2 and -bg/2. The tie convention chooses the earlier threshold. At t=0 both sides have equal density and both are allowed; they have the same translated shape. At t>=1 only the prefix is density-nondecreasing, since the earlier threshold has positive margin. Its carrier is tight again. This proves the assertion inductively for every admissible branch, not just a chosen bad path.

All edges retain q=1/2. A node is faulty exactly when

    18H(3^t-1) < 2^(d-t).

For fixed H, stop at the first b<=H. Thus all paths have the same fault count F_d, and W=F_d log 2 exactly. For t>=1 use (2/3)3^t<=3^t-1<=3^t. The number of t satisfying the condition is (log 2/log 6)d+O_H(1), with the terminal cutoff immaterial for sufficiently large d. Since alpha_d=5*2^d/(6^d+4),

    W = ((log 2)^2/(log 6 log 3)) log(1/alpha_d)+O_H(1).

In particular W grows unboundedly but alpha_d W -> 0. This refutes a uniform constant toll, NOT W=O_H(1/alpha). The central balance survives many scales precisely because residue-separated copies can be placed next to one another without creating a crossing AP. It also refutes the inference that a long almost-neutral chain alone forces an AP or global rank uniformity.

This family actually satisfies the old reserve R: if i is the rank of an internal edge (1<=i<2^d), its gap length is 3^(d-1-v_2(i))-1, where v_2(i) is its 2-adic valuation. Prove the formula by induction: the middle edge has gap zero, the other two halves are scaled by three, changing g to 3g+2. Every consecutive block of b>=3 A-points contains an odd edge, whose gap is 3^(d-1)-1. For d>=2 and H>=2 this is >=2^d/(18H)>=b/(18H). The heavy envelope follows from the two parity labels. Thus the median obstruction can recur even when a different rank-free certificate is already available. Section 4 removes the entire faulty toll on this family.

### A reachable heavy state with no admissible fixed-median path

Take N=21, K_0=[1,10], A={1,3,7,9,10}, H=2, initially axis 1. Direct pair checking gives modular AP-freeness. Append r=5 and keep r x mod 21<16. This is a legitimate convex prefix with q=1, p=4/5, surplus 1/5 (above the required alpha_0/(36H)), and child

    K={1,2,3,5,6,7,9,10},  A'=A,  axes=(1,5).

The ordered A-labels are (1,1),(1,1),(1,0),(1,1),(0,0). Hence the child is heavy. Its median has k=2, m=8, c_0=3, c_1=5, v_0=1, v_1=-9. The prescribed cut uses c_1=5; its unique gaining side contains {7,9,10}, three distinct signatures, and is nonterminal. The prefix is terminal but loses density. Both possible sides have therefore been checked: the fixed backward saturation is empty at this state, W=infinity. No quantitative upper bound on a finite toll can cure this admissibility obstruction. This is not a counterexample at an interval root with only axis 1, where every nonempty restriction has at most two signatures. Nor is it an obstruction to every cut: the other threshold after 3, with K'={1,2,3}, retains q=2/5, p=3/8, surplus 1/40, and terminates. It will occur in the new central-gap candidate list.

## 3. A priori finite-toll bound via a relative arithmetic model

The existing global Roth estimates already rule out an interval-root counterexample to W=O_H(1/alpha), since W<=log a on any viable path and axis-1-only roots always have such a path. The useful additional fact is that the estimate can be transferred to the *relative* convex carrier, even if its ambient modulus is arbitrarily larger than M. This does not follow by applying an interval theorem to the ambient modulus.

**Compression lemma.** For every nonterminal state in the interface, choose one heavy old signature B⊆A, b=|B|>=a/H. Work with its integer axis-1 representatives in [0,N-1]. Then

    |B+B| <= M-a+b,   D_B:=|B+B|/b <= 1+H(1-alpha)/alpha <= H/alpha.

Proof. Equal old signatures give exact compatible midpoint interpolation in the original lifts. In particular all integer sums of two B-elements are even, and their ordinary integer half is the same as the modular midpoint; it lies in K. Distinct integer sums have distinct halves. Diagonal sums give the b elements of B; all other sums give points of K outside A by AP-freeness. This proves the first inequality and the others follow from b>=a/H. The argument does not assume a small ambient span or a rank bound. B is itself ordinary AP-free.

Here is a self-contained short form of the standard small-doubling modeling argument; it specifies exactly how a witness for an interval theorem returns to B.

**Model lemma.** For any finite nonempty ordinary AP-free set B of b integers, if |B+B|<=D b, there is an ordinary AP-free set of at least b/2 points in an interval of integer length Q<=4 D^4 b. Its density is at least 1/(8 D^4), and any new 3-AP in the model would give a 3-AP in B. No external inverse sumset theorem is required for this reduction.

Proof of the growth bound. Write 2B=B+B. Choose nonempty X⊆B minimizing kappa=|X+B|/|X|<=D. For every finite C, |X+B+C|<=kappa|X+C|. To see this, enumerate c_i in C, and let X_i be those x∈X for which x+c_i is already in the union of the earlier X+c_j. Then X_i+B+c_i is already in the earlier union of X+B+c_j. The number of new points at step i is at most |X+B|-|X_i+B|<=kappa(|X|-|X_i|) by minimality of X (the empty case is harmless). Summing gives the claim because the increments of |X+C| are |X|-|X_i|. With C=B we get |X+2B|<=kappa²|X|. For finite U,V and nonempty X, |U-V||X|<=|U+X||V+X|: fix one representation u-v of each difference, then (difference,x) maps injectively to (u+x,v+x). Apply this with U=V=2B to obtain

    |2B-2B| <= |X+2B|²/|X| <= D^4 b.

Proof of modeling. Put E=2B-2B and Q=4|E|. Choose an odd prime P>max(Q,max_{e in E}|e|). A nonzero e∈E has uniform nonzero residue lambda e mod P when lambda ranges over nonzero residues mod P. The bad residues are those represented by a nonzero integer multiple of Q of absolute value <P. There are at most 2 floor((P-1)/Q) of them, so the union of all bad events has probability <=2(|E|-1)/Q<1/2. Fix a multiplier avoiding every bad event. Among the least nonnegative residues lambda x mod P for x∈B, at least b/2 lie in one of the two half-intervals of [0,P-1]. Keep their preimages B_0. All their residues u_x lie in an interval of diameter <=(P-1)/2. Map them to [0,Q-1] by reduction modulo Q.

The map is injective: for x≠y, x-y∈E is nonzero, and u_x-u_y is congruent to lambda(x-y) mod P, nonzero and of absolute value <P, so it cannot be a multiple of Q. If the model has a 3-AP with preimages x,y,z, then u_x+u_z-2u_y is a multiple of Q of absolute value <P. It is congruent mod P to lambda(x+z-2y). If that integer second difference is nonzero in E, it is a forbidden bad residue. Hence x+z=2y, which is trivial in B. Injectivity rules out a nonconstant model progression. The growth estimate gives Q<=4D^4 b and the retained fraction proves the density assertion. The proof is a direct modeling construction, not an assumption that reducing modulo an arbitrary small integer preserves AP-freeness.

**A priori relative-size and toll theorem (using published bounds).** There is an absolute constant C such that, for every heavy AP-free state of the interface,

    log M <= C (1+log(H/alpha))^9.                         (A)

Consequently whenever its fixed median saturation has a viable path,

    W <= log a <= C (1+log(H/alpha))^9 = O_H(1/alpha).

Proof. For nonterminal states apply the two lemmas with D=D_B<=H/alpha. Use the primary result of Bloom and Sisask, [An improvement to the Kelley–Meka bounds on three-term arithmetic progressions](https://arxiv.org/abs/2309.02353), 5 September 2023: an ordinary AP-free subset of an interval of length Q has density at most exp(-c (log Q)^(1/9)) for an absolute c>0 (adjust constants for bounded Q). The model density >=1/(8 D^4) implies log Q<=C_1 (1+log D)^9. Since b/2<=Q and a<=Hb, we have M<=2HQ/alpha. This proves (A); a<=H is trivial directly. For any actual terminating path the sum of log(1/q) over ALL edges telescopes to log(a/a_terminal)<=log a. The subset of faulty edges has nonnegative terms, so its toll is no larger. Take the minimum over viable paths. At an interval root axis 1 is the only active axis; every nonempty restriction is heavy, a median always has a density-nondecreasing side and b decreases. Thus W is finite there and the bound is unconditional as a consequence of the external theorem. The family in §2 cannot violate it; nor can any other AP-free interval-root family. For general heavy descendants the infinity example in §2 still applies.

The polylogarithmic estimate is o_H(1/alpha) as alpha tends to zero. This is not an independent proof of a new Roth bound: the strong published interval theorem is explicitly an input, and (A) is already a size bound before any median iteration. Inserting this toll bound in the old RunningBudget estimate recovers only O_H(1/log n) at an interval root, weaker than the input theorem. No record, priority, or asymptotic-equivalent claim is made for this standard additive-combinatorial reduction.

**Example and limit.** A relative model need not be an ambient interval model. Take d=1000003, L=44, N=d(2L+1), and K={d x: 0<=x<L}. This is the convex phase carrier with axis 1 restricted to the displayed range and axis 2L+1 restricted to residue zero. Set A=d{0,9,12,21,22,31,34,43}, the d-dilation of S_3 above, H=2. It is modular AP-free by division by d and padding in Z/(2L+1); alpha=8/44. The even signature class B=d{0,12,22,34} has b=4 and |B+B|=9. The exact model verifier finds Q=100 and retains all four points, although the ambient group has size 89d. Without the heavy label condition (A) can fail altogether: take distinct odd primes p_i>=5, N=product p_i, axis 1 unrestricted and axes N/p_i with phase coordinates restricted to residues 0,N/p_i. The carrier K consists of the CRT tuples in {0,1}^s; set A=K. Every AP is coordinatewise constant, hence constant modulo N. The parity labels distinguish all 2^s tuples since N/p_i is odd. At alpha=1 the carrier size is unbounded as s increases, but no heavy label exists for fixed H once 2^s>H. Thus the heavy-label hypothesis in compression cannot simply be dropped.

## 4. Balanced central gaps: a new budget inside the old hereditary reserve

This part is independent of the external theorem in §3.

Put B_H=max(100,2H). At a nonterminal state order A as x_1<...<x_a in axis 1. Define t=floor(a/100) if a>2H, and t=0 otherwise. Use the consecutive central block x_(t+1),...,x_(a-t) of size b=a-2t>H. Choose its largest internal K-rank gap, ties to the left, before inspecting gain or admissibility. Consider exactly the two thresholds just before and after this gap (after its left A endpoint and before its right A endpoint), each with both orientations. The same definition works at every descendant.

**Balanced-R theorem.** For every state satisfying the existing R of BranchReserve §3 (all consecutive A-blocks of size b>H have a heavy label and largest internal K-gap >=b/(18H)), if a>H then one candidate in the central-gap list satisfies, simultaneously,

    q-p >= alpha/(37H) > alpha/(12 pi H),
    q >= 1/B_H,        p >= alpha q,

and the same child is terminal or satisfies R. In particular R alone, with no stronger spectral or median condition, admits a full branch with

    log M <= log(H/alpha) + ((37H+1)/alpha) log B_H.       (B)

Proof. The trimmed block has b>=49a/50 when a>2H, and b=a otherwise; in either case b>H. Its largest internal gap has g>=b/(18H) by R. Let f(c)=Q(prefix)-P(prefix) at a carrier rank c. The two endpoint discrepancies differ by -g/M because no A point lies in the gap. At least one of their absolute values is >=g/(2M)>=49alpha/(1800H)>alpha/(37H), using 37*49>1800. Choose that endpoint with its gaining orientation (or maximize surplus on the fixed candidate list). Both orientations at either endpoint retain at least t+1 A-points. When a>2H, (t+1)/a>1/100; otherwise it is >=1/(2H). Inclusion gives p>=alpha q. The selected region is an old-axis convex restriction and its A is a contiguous block. Its internal gaps and signatures are unchanged, so every subblock inherits both R inequalities. This is the one selected child, not separate gain and size maximizers. The inequality 37<12 pi makes the gain stronger than the original threshold.

For the budget, each accepted move has alpha'/alpha=q/p>=1+alpha/(37H), and the reciprocal density drops by at least 1/(37H+alpha)>=1/(37H+1). Hence at most (37H+1)/alpha_initial such moves occur. They reduce the carrier strictly and cannot continue nonterminal forever by the reciprocal bound. The total log-retention cost is at most the step count times log B_H; use a_terminal<=H to obtain (B). Equivalently c_log=g_log+log(1/q)<=g_log+log B_H, so RunningBudget telescopes the gain only once. The proof strengthens the previous R continuation by locating the gap inside a protected rank band; it does not change the R initialization condition.

This improves the *conditional R scale* from O_H(log log n/log n) to O_H(1/log n). It does not improve general bounds. The family in §2 is a nontrivial test of the distinction: it is in R for arbitrarily large a and has W growing like log(1/alpha), but balanced-R continuation uses zero faulty edges. Merely having a heavy whole-set label and the gap bound for the full block does not justify preservation or even a heavy gaining central side. For instance N=15, K=[1,7], A={2,4,5,7}, H=2, axes=(1,12) with the second unrestricted. The set is AP-free by pair checking and padding; labels are (0,1),(0,1),(1,0),(1,1). The full block is heavy and its largest gap is 1. The leftmost maximum is between 2 and 4. The two gaining suffixes have q=3/4 and p=5/7 or 4/7, respectively, and both exceed the required gain. Each retains {4,5,7}, three distinct labels, so neither is admissible. The full-block-only hypothesis fails for this candidate list. Other cuts are not ruled out.

### Hybrid saturation with a finite prescribed list

For each old-axis interval state, before looking for a successful path, allow (i) the original fixed-median edges with their original fault toll and (ii) the four central-gap candidates above when q-p>=alpha/(37H) and q>=1/B_H. In both types require nondecreasing density, nonempty A, and a heavy child unless terminal; a nonheavy nonterminal parent is forbidden. Type (ii) is productive and pays zero fault toll. The direct terminal escape from BranchReserve §1 is an independent option: it can be included as an extra final edge at any state, with its original threshold alpha/J (J=12 pi H); it may add one phase because no further continuation is needed. In the finite checker only the old-axis subset of these extra terminal edges at the stronger rational threshold alpha/(37H) is used. It is not necessary for the proof of (B).

The states form a finite directed acyclic graph (each edge strictly reduces |K|; the median and central-gap cuts also strictly reduce |A|), with fixed old lifts on nonterminal edges. Saturate backwards exactly as in BackwardSaturation, using the actual edge toll and an empty minimum equal to infinity. Store the accepted child on every addition. Induction on decreasing carrier size proves the equivalence with existence of a path with that budget, even though the graph is no longer one fixed binary tree. The minimum hybrid faulty toll W_hyb is <=W when W is finite, since all original edges remain. The balanced-R theorem gives W_hyb=0 on R using only type (ii), independently of the discarded nodes. This is a new sufficient constructive bound, not merely recalculating a minimum.

On any recovered path ordinary productive edges (both types) have q>=1/B_H and reciprocal drop >=1/(37H+1). Faulty median edges have nondecreasing density and are charged their actual log(1/q). Thus the same argument as (B) gives

    log M <= log(H/alpha) + ((37H+1)/alpha) log B_H + W_hyb

if no extra direct terminal edge is used. If one is used, the last edge alone may have smaller q; its additional cost is <=log(J/alpha) since q>=alpha_current/J>=alpha_initial/J. Add this term once, not at every state. This accounts for the same path certified by saturation.

The reachable infinity example of §2 is rescued by type (ii) itself: its largest internal gap is between 3 and 7, and the earlier endpoint selects the terminal prefix {1,2,3} with surplus 1/40. Hence W_hyb=0 there. A second adversarial check uses the shifted 2^22-point root failing R and the original median certificate in ClusteredEntry §4: n=31381519426, a=4194304, shift 400000. The fixed trimmed-gap list selects the gap of length 104361 at rank k=2044781, and the earlier endpoint c=15298590209. Its positive integer margin is 1396565446170, so

    q=2044781/4194304,
    p=15298590209/31381519426,
    q-p=698282723085/65811816227274752 > alpha/74.

The exact maximum-gap tree test verifies this very prefix is in R (all blocks have at most two labels). Thus the new productive edge enters R without paying the former root median fault, and W_hyb=0 on this literal double-failure example. This uses the finite data, not universal initialization. The ordinary unshifted seed after its previous half-entry also passes the new balanced rule through 17 cuts.

## 5. Recompose the entry budget, and state the next unmet condition

Keep the contamination-weighted entry theorem of ClusteredEntry §2 unchanged. Its hypothesis gamma=1-omega-eta>0 on an m-cell rank grid supplies one accessible R cell (terminal allowed) with q>=1/(2m), beta>=gamma alpha and actual cost C=log(1/p)<=log(2m/alpha). The preparation may lose density, as in the original theorem. Its intermediate accessibility checks remain necessary. Once entered, use (B), evaluated at the actual beta, not at alpha:

    log M <= C+log(H/beta)+((37H+1)/beta) log B_H
          = log(H/alpha)+log(1/q)+((37H+1)/beta) log B_H
          <= log(H/alpha)+log(2m)+((37H+1)/(gamma alpha)) log B_H.

If entry is terminal the continuation term is unnecessary. The identity C=log(beta/alpha)+log(1/q) pays the actual gain once. For fixed H, gamma bounded below and log m=O_H(1/alpha), this now has the conditional O_H(1/log n) density scale at an interval root. The same improvement applies to the original transversal entry with q>=epsilon/(tau+1), beta>=gamma alpha, substituting log((tau+1)/epsilon) for log(2m). A fixed polynomial bound on m or tau in 1/alpha is more than sufficient; it is still not forced internally.

**What is closed and what is not.** The finite-W upper estimate at every interval root is a proved consequence of the published interval bound (and the relative version (A) holds on every heavy state); a counterexample to W=O_H(1/alpha) on those roots is impossible. The strong theorem was used as input, so this does not supply a new independent Roth proof. Universal fixed-median viability on heavy descendants is refuted, with an actual admissible incoming cut. Balanced retention inside R and the hybrid certificate are internally proved. The remaining independent U4 target is to force cheap entry into R or an alternative productive/terminal hybrid path at arbitrary heavy states, without importing a stronger extremal bound. In particular find a rank scale with gamma bounded below and log m=O_H(1/alpha), or prove a local bound on the hybrid fault toll together with viability. For axis-1-only roots viability is automatic but a new independent quantitative toll proof remains open. No general hybrid-viability theorem for multi-axis descendants follows from the finite tests. Direct terminal escape and the earlier joint-charge route remain alternatives. Even universal closure at the weak budget scale (B) is below the general published benchmark; #142 remains Partial.

## 6. Verification and scope

Run from the repository root:

    python3 research/142/verify_balanced_escape.py --large

This command was executed. The exact finite checker uses rational arithmetic, comparing tolls by products of retained fractions rather than floating logarithms. It enumerates 477 small interval AP-free roots (n=3,...,10, a>=3), 9615 heavy state/H rows including unrestricted appended axes, 8149 R states, 340 strict toll improvements in the tested hybrid graph, and 6 blocked fixed-median states (all 6 rescued in that finite suite). These rows include repetitions. It tests the two explicit obstructions, the arithmetic model on 420 small ordinary AP-free sets and the thin-carrier and no-heavy examples, all admissible fixed-median branches of the recursive family at d=2,3,4,6,8,10,12,16, and the prior large seed and shifted double-failure entry (NumPy only for --large). The family at d=16 has 65536 points, five faulty edges on every fixed-median path for H=2, and a four-step balanced-R branch. The unshifted seed after its half-entry ends at |A|=2, |K|=2262 with the new rule.

The mathematical arguments above are written proofs, and the finite computations test literal instances only. The bound (A) explicitly uses the external Bloom–Sisask theorem. No Lean compiler was available in this execution environment, so no new Lean formalization is claimed. No other problem or progression length is investigated.

# Erdős #142 · U4 · Carry-layer concentration and mixed-slab rank reset

**Partial, k=3 only.** Continue [AffineRankFolding](AffineRankFolding.md) at c402274c64a74de7e92f00f0c8735c21be355a79 (main was identical before editing). Keep the odd cyclic group Z/N, fixed least-nonnegative integer lifts y_i(x)=r_i x mod N with axis 1 active, convex carrier K, modular 3-AP-free nonempty A subset K, a=|A|, M=|K|, alpha=a/M, and uniform laws Q on A and P on K. The rational affine rank d of the lifted K-cloud bounds signature support by 2^d, as proved in AffineRankFolding. H is fixed, with terminal a<=H. The original phase-threshold graph is distinguished from the extension to mixed convex slabs below; the latter uses the same convex carrier model as [RunningBudget §1](RunningBudget.md#1-a-mixed-old-frequency-still-admits-a-rank-free-cut), not a claim that every such slab is an ordinary phase threshold. No external extremal bound is used in this note.

We remove the previous global no-wrap, invertibility and small-quantization-error assumptions from a rank-preserving selection theorem. Instead of charging a nominal denominator, charge the number of actual carry levels needed to cover almost all A-mass. A separate obstruction shows that this new quantity cannot be uniformly small on the previously constructed affine-scrambled roots. Thus the new bridge is geometrically stronger but does not solve its quantitative initialization.

## 1. Decompose and redefine

| Observable | Measures / retains | Loses / limitation | Lemma enabled |
|---|---|---|---|
| Integer carry J=(u y+V)/N | Exact relation between new and old lifts | Ordering of distinct carry levels by the new phase | Rational affine rank reset on a level |
| Carry oscillation W=osc(V) | A bound on the number of attainable levels | Actual occupancy and A-mass of those levels | Ordinary phase separation if W<N |
| Mixed order F=NJ+y | Lexicographic order by carry and new phase as a single old-plus-new linear functional | Ordinary one-coordinate realization if levels overlap | Isolate a level subinterval by two mixed thresholds |
| Effective carry cover B_eta | Minimum count of levels covering >=1-eta of Q | Placement of the centered signal within a level | Trim many low-mass levels without losing the witness |
| Tilted surplus q-(1+delta/4)p | A same-cell gain and retention certificate | Future availability of another witness | Select a retained interval by a real projection of one Fourier mode |
| Rank-reset price floor | Required effective carry count forced by the density of large progression carriers | Non-rank-preserving exits | Exclude universal polynomially many useful carry levels |

The two developed mechanisms are effective carry selection (§2) and its obstruction on rank-one roots (§4). The mixed order is an exact geometric interface, not a newly assumed recurrence. A small number of occupied levels without a witness need not give any gain (the neutral example of AffineRankFolding still applies). Neither the cover nor the tilted surplus is defined by the cost of a successful future path.

## 2. Carry layers instead of unwrapped residues

Fix an actual frequency r!=0 modulo N, a positive integer u (possibly 1, and not necessarily coprime to N), and integers c_i with

    u r + sum_i c_i r_i = 0 mod N.

Write y(x)=r x mod N and V(x)=sum_i c_i y_i(x). A constant multiple of N may be subtracted from V, without changing any of the arguments. Then

    J(x)=(u y(x)+V(x))/N is an integer,
    F(x)=N J(x)+y(x)=(u+1)y(x)+V(x).                         (1)

No range restriction on V is imposed. For each attained integer j let L_j={x in K:J(x)=j}. On L_j the new lift satisfies y=(jN-V)/u, a rational affine function of the old lifts. Thus L_j and every restriction of it have affine rank <=d after appending r, and at most 2^d signatures. The entire enlarged lifted cloud has rank <=d+1 and at most 2^(d+1) signatures. All original phases remain fixed; the proof does not replace them by a rational change of coordinates. The carry equality is itself a convex slab (or hyperplane) in the enlarged lift.

The attainable values F on L_j lie in [jN,(j+1)N). An interval of y within one level is exactly one interval of F, since distinct j give disjoint ordered F-bands. Thus one can isolate any such cell by at most two thresholds of a SINGLE mixed functional, without separately optimizing or sorting two different phase coordinates. Append r on the first cut if it is not already active. This is a valid convex restriction with the original midpoint rule. We explicitly allow mixed-linear threshold edges on the extended cloud for this macro, in the spirit of RunningBudget. The previous ordinary binary phase graph is not silently enlarged in any assertion about its own minimum toll.

**Ordinary phase-only subcase.** Put W=max V-min V. The number of attained levels is at most

    1+floor((u(N-1)+W)/N).

This follows by bounding the span of the integer J. If W<N, then for points x in L_j, z in L_k, k>j,

    u(y(z)-y(x))=(k-j)N-(V(z)-V(x))>=N-W>0.

Hence the levels are disjoint ordered phase bands, even if V crosses a multiple of N. Any within-level y interval can then be isolated by ordinary phase thresholds, and the mixed extension is unnecessary. A directly checked separation of attained phase ranges also suffices, regardless of W. The residue classes of V modulo u may coincide between different levels; it is the integer J, not the congruence class, that provides the affine reset. Without separation, a level need not be a phase interval (see §3).

### Effective carry-cover theorem

Let 0<delta<=2 be a lower bound on the actual centered amplitude |E_Q exp(2 pi i y/N)-E_P exp(2 pi i y/N)|. More generally one may use any real-valued function f on the new phase sites with values in [-1,1], E_Q f-E_P f>=delta, and every superlevel set a circular interval or a union of at most two ordinary phase intervals. This includes the real projection of the witness in the direction of its complex discrepancy. Fix a nonempty set of B attained carry levels with Q-mass at least 1-eta, where 0<=eta<delta/4. The levels can be chosen before any cut by sorting their A-counts; for the bounds below use eta<=delta/8.

If H>=2^(d+1), there exists one and the same cell I, an interval within one retained carry level, with

    q-(1+delta/4)p >= (delta/4-eta)/(2B)>0,                (2)
    q>=delta/(16B), beta/alpha=q/p>=1+delta/4,
    p>=alpha q>=alpha delta/(16B),
    C=log(1/p)<=log(16B/(alpha delta))                   (3)

when eta<=delta/8. Here q=Q(I), p=P(I), beta=|A intersect I|/|I|, and C is the actual carrier price of THIS cell. If all levels are retained (eta=0), the retention bound improves to delta/(8B). The cell can be isolated by at most two mixed F-thresholds as above (ordinary phase thresholds in the separated subcase), every intermediate density is at least alpha, and the completed carrier has rank <=d. Individual second-cut gains relative to the first enclosure are not asserted.

Proof. Let the finite signed measure h=Q-(1+delta/4)P. Since 0<=f+1<=2 and the two probability laws have total mass one,

    integral (f+1) dh
       = E_Q f-E_P f - (delta/4) E_P(f+1)
       >= delta/2.

If L is the union of the B retained levels, deleting its complement can reduce this integral by at most 2 Q(K outside L)<=2eta: the P-term of h is nonpositive and the integrand is nonnegative. Consequently

    integral_L (f+1) dh >= delta/2-2eta.

The finite layer-cake identity writes the left side as the integral over t in [0,2] of h(L intersect {f+1>=t}); it follows simply by integrating the indicator for each point (endpoints of the integration variable are immaterial). For some threshold the integrand is >=delta/4-eta. For the Fourier projection its superlevel set is a circular arc, which becomes at most two ordinary phase intervals in the fixed lift; the more general f assumption gives the same statement directly. Intersect it with the B levels and split into at most 2B disjoint within-level intervals. One has h(I)>=(delta/4-eta)/(2B), since their sum has that lower bound. Its positive surplus forces p>0 (Q is supported inside K). This is (2), hence (3) by inclusion A intersect I subset I. No error term proportional to W/u occurs, unlike the earlier quantization argument.

For realization, let the enclosing F-prefix and F-suffix of I be P0,S0 (these are sets, not the probability P). They cover K and overlap exactly in I. Their discrepancies sum to q-p>0, so some proper enclosure has nonnegative (indeed positive) discrepancy. Restrict to it, appending r if necessary; its density is >=alpha. Then isolate I by the other threshold. Its density is >=alpha(1+delta/4). If the first cut already yields I, omit the second. A terminal intermediate can also simply stop if desired. Both sets are convex in the enlarged fixed lifts and have at most 2^(d+1) labels, so the heavy condition holds whenever required. On I, (1) gives the exact affine relation and the rank resets. The entire argument uses the same selected cell and actual enclosing cuts.

The proof gives a static finite candidate list: select the retained levels by A-mass before choosing a child, then consider all intervals of the new phase within them. Maximizing the tilted surplus on this list is sufficient; a numerical Fourier phase need not be used by a finite verifier when a rigorous lower bound delta is available. In contrast to selecting tiny uniform quantization bins, there is no extra factor 1/delta in the number of interval pieces charged in (2).

### Reassembly with one budget

Fix a rank cap d0 and H>=2^(d0+1). Suppose that at every reached nonterminal completed state one can find a frequency with centered amplitude >=alpha/(3H) and a representation as in (1) whose carry levels have an effective cover B<=B0 with eta<=alpha/(24H). Use delta=alpha/(3H) in the theorem. The witness amplitude alone is supplied by the repeated-signature midpoint argument of [EndpointGuard §2](EndpointGuard.md#2-use-disjoint-endpoints-to-remove-the-diagonal); the affordable representation and cover are NOT supplied by it. No coprimality, (U) or (F) is required here.

Each macro gives beta>=alpha(1+alpha/(12H)), so the reciprocal density decreases by >=1/(12H+1). There can be at most (12H+1)/alpha0 completed productive macros, each retaining q>=alpha0/(48H B0). The rank and label bound are inherited at completed states, and every intermediate is heavy. Telescope the actual q values or the exact identity C=log(beta/alpha)+log(1/q); no new budget is paid just because a different representation is used. If the conditional path reaches terminal,

    log M0 <= log(H/alpha0)
          + ((12H+1)/alpha0) log(48H B0/alpha0).           (4)

More generally the right hand side can use the sum of the actual log(16 B_i/delta_i) over the completed macros in place of the product bound. If a certified R or R_aff cell is reached instead, add the actual total macro volume cost to the balanced continuation budget evaluated at the actual beta. As before, polynomial B0 in 1/alpha0 gives only the conditional O_H(log log M0/log M0) density scale; a constant amplitude and polynomial B0 would give a quadratic-logarithmic size budget if such a path reached terminal. No universal forcing is proved. When the intermediate edges are mixed thresholds, (4) pertains to that expanded convex graph, not to W of BackwardSaturation. Direct terminal, clustered entry, old-axis affine/gap continuations and ordinary hybrid saturation remain alternatives.

## 3. Exact positive tests and the missing ordinary-phase implication

**A wrapped, overlapping, nonprogression example.** N=1009, K=[1,504] intersect {7x mod N<400}, axes=(1,7), H=8. This is the nonprogression rank-two carrier of the preceding note, with M=228. Take the new AP-free set

    A={5,7,29,33,47,157,163,165,171,183,197,289,291,299,303,329}.

Direct midpoint checking proves modular AP-freeness. Choose r=503, u=2, V=3x; the congruence in (1) holds because 2r+3=1009. Here osc(V)=1464>N. The three carry levels j=1,2,3 have sizes 82,112,34 respectively. All 16 A-points are in L_1. Its phase range is [2,503], and x=488 in L_2 has phase 277 strictly in that range. Thus L_1 cannot be isolated by an interval of the new phase. In particular simply omitting (U) from the old exact band identity would be invalid. The old error condition (F) also fails for this literal representation since 2 pi W/(uN)>2 while the amplitude is <=2.

Nevertheless L_1={x in K:F(x)<2N}, a single mixed prefix. It retains q=1, p=41/114, beta=16/82, and has cost log(114/41). All original coordinates remain fixed. Its projection is nonprogression and the three old lifted points at x=1,3,145 are noncollinear, so the completed rank is exactly two. At most four signatures remain; with H=8 and a=16<=18H, the compatible missing-midpoint shortcut of BranchReserve gives R in this same child. No separate choice of a good geometric descendant is used.

There is an exact spectral trigger too. All A-phases lie below N/2, and six lie in [N/8,3N/8], so the Q-mean of the sine is >=6*(2/3)/16=1/4. K consists of four runs of 57 consecutive sites. Pair neighboring sites in each run, leaving four unpaired; the two character values of a pair have sum of modulus <=3 pi/N since r=(N-3)/2. Therefore the absolute P-mean is <=4/228+3 pi/(2N)<4/228+33/(7N). Their difference in sine exceeds 1/5. We may thus take delta=1/5 exactly, eta=0, B=1; this is a rigorous analytic bound, not a floating Fourier estimate. The stronger explicit choice L_1 itself has the displayed retention and gain.

**Crossing with separation.** In Z/7, K=[1,3], r=2, u=2, V=3x: the earlier residue fiber {1,3} was not a phase interval. Here W=6<N and the actual J values are 1,2,3, separated by phase. The new integer-level assertion is correct without (U), whereas the older congruence-fiber assertion remains false on this input.

**Noncoprime denominator.** In Z/303, K=[1,150], axis 1, A=1+6T where T is the eight-element ternary 0/1 digit set with three digits. The set is modular AP-free by digit reduction and padding. Take r=101, u=3, V=0. Then J=3y/303 and its three levels are exactly the residue classes modulo three, all of size 50. All A lies in the class 1. The centered character has modulus exactly one (P has all three phases equally, Q has one). The theorem applies with B=1, eta=0 even though gcd(u,N)=3; the resulting fiber is progression and rank one. This special case is a check of the more general congruence interface, not a novel quotient theorem.

## 4. A lower bound on effective carry cover, even for data-adaptive representations

A key question is whether one can always obtain small B after finding a large witness. The previous progression obstruction rules this out already at rank-one roots, for ALL frequencies and ALL integer representations, not just a predeclared dictionary.

Use exactly the affine-scrambled roots constructed in [ResidueFolding §3](ResidueFolding.md#3-obstruction-simultaneous-near-neutrality-under-affine-scrambling). For fixed H>=4, these have K=[1,P] in N=2P+1, a=2^(t²), log(1/alpha)=Theta(t), and alpha^(-1)=a^(o(1)). The simultaneous progression property there says every arithmetic progression in [1,P] with retained volume >=a^(-1/16) has relative density within 1 +/- alpha/(400H) times alpha. This is an internal consequence of the explicit coded-color AP-free seed and affine-group second moments, not a published Roth bound.

**Rank-one realization fact.** At such a root every cell of the form used in (2), for any r,u,c with u>=1 and ur+c=0 mod N, is an arithmetic progression in ordinary positive representatives. Indeed on J=j, u y=jN-cx, with y=r x mod N. Equivalently x satisfies (ur+c)x=jN mod uN, and y=(jN-cx)/u lies in [0,N) and the specified phase interval. To verify the equivalence, the congruence implies y is an integer congruent to r x modulo N; the phase range identifies the actual least residue. The solutions of one integer linear congruence, if nonempty, are a single residue class modulo uN/gcd(ur+c,uN). The phase bounds and [1,P] are linear interval constraints on x (also when c=0). Intersecting a residue class with an interval gives an ordinary progression, including the singleton case. The proof applies equally to mixed F-threshold cells; no separation hypothesis is needed.

**Effective-cover obstruction.** On these same scrambled roots, for every frequency with amplitude delta>=alpha/6, and for every integer representation as above, any cover of >=1-delta/8 of Q by B carry levels must satisfy

    B > (alpha delta/16) a^(1/16).                        (5)

Otherwise (3) would give a rank-one cell with retained volume p>=a^(-1/16) and beta/alpha>=1+delta/4>=1+alpha/24. By the rank-one realization fact this cell is an arithmetic progression, contradicting the simultaneous progression density bound. The initial rank-one signature condition H>=4 suffices for (3), including the mixed preparations. This proves (5) for all such representations of each witness, even ones selected after inspecting A. There is at least one witness of amplitude >=alpha/6 by the root two-label endpoint argument. Since alpha^(-1)=a^(o(1)), the lower bound is a^(1/16-o(1)), superpolynomial in 1/alpha. In particular the obstruction applies even to a representation with many tiny levels but a proposed small cover of almost all A, not just to its nominal denominator or full layer count.

This refutes universal polynomial-B initialization of the new rank-reset mechanism. It does not refute arbitrary-rank growth, nor small effective covers on the first nonprogression rank-two child of AffineRankFolding. It also does not refute the weak preparation target O_H(1/alpha): the logarithm of the lower bound in (5) is only Omega(log²(1/alpha)). No universal quantitative bound on actual cover cost after a rank increase is proved.

## 5. Verification and exact remaining dependency

Run from repository root:

    python3 research/142/verify_carry_layers.py

This command was executed in the local execution environment. The self-contained verifier uses exact integer and Fraction arithmetic, including rational Gaussian elimination for rank. It checks the three literal examples, then 414 deterministic randomized state/representation/arc rows, both full-level and trimmed-cover selection, with 327 genuinely trimmed, 44 short-oscillation, 57 noncoprime and 312 overlapping-level rows (categories can overlap). For the randomized rows an exactly evaluable signed phase-arc indicator (values +/-1) supplies the real projection hypothesis; the analytic sine bound in the explicit N=1009 example and the exact order-three witness test actual Fourier triggers. Thus the finite tests check the combinatorial selection and rank-reset inequalities, not an asymptotic distribution theorem or a claim to have tested arbitrary Fourier angles. The mathematical layer-cake, geometric equivalence, budget and asymptotic obstruction are written proofs. No Lean or Lake executable was available; no new formalization is claimed.

**Pending U4:** force a useful affordable carry cover at reached rank-two or higher nonprogression carriers, or develop a different rank/signature budget that permits a controlled rank increase when such covers are expensive. The first rank-two escape at the scrambled root is already available by the preceding note; this note proves that staying at rank one by the new mechanism cannot be made uniformly polynomial-cost in the effective number of levels. Mixed slabs must be charged as actual additional edges when used; ordinary hybrid saturation remains unchanged. The weak universal O_H(1/alpha) preparation budget, and the original asymptotic question, remain open in this independent approach. Status Partial, exclusively k=3.

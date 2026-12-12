# Erdős #142 · U4 · Affine-rank folds and the boundary of predeclared phase dictionaries

**Partial, k=3 only.** Continue [ResidueFolding](ResidueFolding.md) at 2a6d87d1488fa6ab0d8bd768e52dbe356510244f; main was identical before editing. Use its exact odd cyclic group, fixed least-nonnegative integer phase lifts y_i(x)=r_i x mod N, convex carrier K with axis 1 active, nonempty modular 3-AP-free A subset K, a=|A|, M=|K|, alpha=a/M, fixed heavy-signature threshold H and terminal a<=H. A binary edge is still an actual prefix or suffix in an appended or existing phase. No external Roth estimate is used in these new arguments.

The main positive result generalizes progression folding to genuinely nonprogression convex carriers. The relevant complexity is the rational affine rank of the integer lifted cloud, not the number of phase coordinates. A centered Fourier witness satisfying an explicit unwrapped-multiple test pays for a rank-preserving fold. The negative result extends the previous small-conductor obstruction to predeclared phase dictionaries on nonprogression box carriers. On the same adversarial roots, a frequency outside the dictionary necessarily gives a productive rank-two nonprogression child. This is a one-step existence theorem, not a universal rank-two iteration.

## 1. Decompose the next geometric dependency

| Observable | Measures / preserves | Loses / limitation | Lemma enabled |
|---|---|---|---|
| Rational affine rank d of the lifted K-cloud | Dimension of all actual integer phase differences | Distribution of A and the length of possible lifted functionals | Signature support <=2^d independently of the number of axes |
| Unwrapped multiple of a frequency | Integer old-phase functional representing -u r without wrap | Arbitrary ambient frequencies | Exact residue bands of a new phase; affine-rank reset |
| Fiber variation T | Total positive surplus across one fixed congruence partition | Which individual fiber has acceptable retention | Same-child density gain and retained mass with a macro price |
| Phase quantization error E | Oscillation of the old functional divided by its fold denominator | Amplitude of a witness not of that form | Transfer centered Fourier amplitude into fiber variation |
| Phase dictionary bracket complexity | Number of quantile-grid tests needed to control all intersections of a fixed number of phase intervals | Data-adaptive frequencies, general convex subregions | Simultaneous two-moment discrepancy obstruction on nonprogression boxes |
| First fresh rank-two escape | Gain, actual retention and new geometric rank of a witness-selected child | Viability of the next frequency | Recover a nonprogression convex child outside the obstructed dictionary |

Only two routes are developed: rank-reset selection including the spectral bridge (§2), and dictionary obstruction with the corresponding forced fresh escape (§3). A low rank is not itself a density-increment certificate, nor is a new frequency outside a finite dictionary necessarily repeatable. Neither observable is defined by the cost of a successful future path.

## 2. Rank-preserving folds of general convex carriers

Write Y(x)=(y_1(x),...,y_s(x)) for the old integer lifts. Define d as the dimension over Q of the linear span of Y(x)-Y(x0), x in K, with any fixed x0 in K.

**Signature-rank lemma.** At most 2^d parity signatures occur on K (and hence on A). After appending any one phase the corresponding bound is 2^(d+1). If on a child the new phase is a rational affine function of the old phases, the child's affine rank is <=d and its signature count <=2^d.

Proof. Form the integer matrix whose rows are all the differences Y(x)-Y(x0). Its rank modulo 2 is at most its rational rank: a nonzero minor over the field of two elements is an odd integer determinant and thus is nonzero over Q. Every parity vector is in the affine translate of the row span over that field. Appending one column increases rational rank by at most one. On a restriction, difference vectors have rank at most the parent's rank; adjoining a rational linear combination of their columns does not raise it. The affine constant disappears from the differences. This argument requires neither an integral coordinate change nor a progression carrier. It also does not recode any phase or delete any signature bit.

**Unwrapped fold interface.** Choose integers c_i and h such that

    v(x)=sum_i c_i y_i(x)-hN satisfies 0<v(x)<N on ALL of K.     (U)

Choose an integer u>=2 with gcd(u,N)=1, and let r=-(sum_i c_i r_i)u^(-1) modulo N. The latter is nonzero: otherwise v(x) would vanish modulo N, contradicting (U). For each x let j(x) in {1,...,u} satisfy j(x)N=v(x) modulo u. Then

    y_new(x)=r x mod N=(j(x)N-v(x))/u,
    (j(x)-1)N < u y_new(x) < j(x)N.                           (1)

This is the same modular calculation as in ResidueFolding, now applied to an integer linear functional on the old cloud rather than to the absolute coordinate x. Each fiber of v modulo u is exactly one phase band of r, and at most two binary thresholds isolate it. On a fiber, j is constant, so (1) is a rational affine function of the old phase coordinates. The rank resets by the preceding lemma. On either enclosing prefix or suffix the rank can rise by one, and the signature count is still at most 2^(d+1). The geometry is the intersection of the old convex lift set with an interval in a new fixed lift. All retained A-points are the actual intersection, with AP-freeness preserved. The proof does not thin A to an arbitrary class.

**Priced rank-fold theorem.** Let H>=2^(d+1), and form the entire fixed partition into nonempty fibers I of v modulo u. Put p_I=|I|/M, q_I=|A intersect I|/a, and T=sum_I (q_I-p_I)_+, the total variation of the two mass laws on this partition. If T>0, one and the same fiber K' has

    q>=T/(2u),  beta/alpha=q/p>=1+T/2,
    p>=alpha q>=alpha T/(2u),
    C=log(1/p)<=log(2u/(alpha T)).                            (2)

Here beta is the actual density in K'. It is reachable by at most two phase thresholds; every intermediate nonterminal state is heavy and has density at least alpha, and the completed state has affine rank <=d. The second cut is not claimed to increase density relative to the first unless a separate hypothesis holds.

Proof. Discard fibers with q_I<T/(2u). There are at most u, so their total A-mass is <=T/2, and their lost positive surplus is at most this. The surviving positive-surplus fibers carry total surplus >=T/2. Their total p-mass is <=1, so one has q_I/p_I>=1+T/2; select a maximum ratio among these survivors. This gives the same q lower bound and gain. Inclusion gives p>=alpha q. The two enclosures P,S of this cell, consisting of all phase bands at or before and at or after it, satisfy q_P+q_S=1+q and p_P+p_S=1+p. Since q>p, at least one enclosure has positive surplus and is proper. Use it as the first cut; its density is at least alpha. The second isolates the selected cell whose beta>alpha; hence neither state drops below the parent density. Both have the stated signature support and geometry by the rank lemma. If already at the desired fiber, omit the second cut. All quantities refer to one selected fiber.

If instead the maximally dense fiber has carrier mass >=nu/u for a given nu>0, it gives beta>=alpha, q>=p>=nu/u and cost <=log(u/nu). Both individual thresholds can then be density-nondecreasing: each enclosure is a union of whole fibers and has density at most beta. In the case of a tie beta=alpha all fiber densities equal alpha, so a proper enclosure can be selected (if there are at least two nonempty fibers). This recovers the balanced progression theorem of ResidueFolding with nu=1/2; the TV version (2) does not assume balanced fibers. A neutral partition may admit no positive gain, and a single nonempty fiber gives no proper refinement.

### Transfer an actual centered Fourier witness without raising rank

Let delta=|E_Q exp(2 pi i r x/N)-E_P exp(2 pi i r x/N)| for the same r in (1), with P,Q uniform on K,A. Put osc(v)=max_K v-min_K v, and E=2 pi osc(v)/(u N). Then

    delta <= 2T+E.                                         (3)

Proof. From (1), the character equals exp(2 pi i j/u) exp(-2 pi i v/(uN)). Replace the second factor by its value at the midpoint of the range of v. The pointwise error is at most pi osc(v)/(uN), by the Lipschitz bound for the complex exponential. Each expectation incurs at most that error; the remaining difference of expectations is a sum over the same fibers with coefficients of modulus one, at most sum_I |q_I-p_I|=2T. This gives (3).

In particular, if delta>0 and

    u >= 4 pi osc(v)/(N delta),                            (F)

then T>=delta/4. With H>=2^(d+1), apply (2) to obtain a rank-preserving macro with

    beta/alpha>=1+delta/8, q>=delta/(8u),
    p>=alpha delta/(8u), C<=log(8u/(alpha delta)).            (4)

The frequency used in (3) is exactly the one producing the geometric fibers. This is not a combination of a spectral maximizer with a separate geometric maximizer. It is a static test on the old cloud and an explicit candidate multiple of the witness. It permits genuinely new r not equal to an old phase or an absolute inverse conductor. The old lifts themselves are never reduced modulo a new scale. No universal claim that an arbitrary centered witness has a useful representation (U),(F) is made.

**Conditional iteration and budget.** Fix H and a rank cap d0 with H>=2^(d0+1), and fix a denominator bound U0. At a completed state of rank <=d0, suppose a candidate with (U),(F), u<=U0 and delta>=alpha/(3H) is available. The latter witness amplitude exists somewhere in the ambient spectrum when nonterminal and heavy, by [EndpointGuard §2](EndpointGuard.md#2-use-disjoint-endpoints-to-remove-the-diagonal); the representation premise is additional. Choose a candidate by a fixed ordering of the finite tested list (or give its explicit integers) and use (4). The completed child has rank <=d0 and the same heavy threshold, so the structural interface is inherited. Its reciprocal density drops by at least 1/(24H+1). Consequently if the witness representation remains available on every nonterminal completed state, until terminal or R_aff, there are at most (24H+1)/alpha0 such macros and every q>=alpha0/(24H U0). Charge their actual log-volume losses C_i=log(beta_i/alpha_i)+log(1/q_i); gains telescope only at the completed states, while the intermediate signatures and density floor have already been proved.

If a terminal is reached by these macros alone, the product of the q's gives

    log M0 <= log(H/alpha0)
             + ((24H+1)/alpha0) log(24H U0/alpha0).          (5)

If an R_aff state is reached instead, use its actual density beta and total cost C_total: add C_total to log(H/beta)+((37H+1)/beta) log max(100,2H). For U0 polynomial in 1/alpha0, (5) gives only the conditional O_H(log log M0/log M0) density scale, with constants depending on that polynomial. If the gains are bounded below by a fixed delta0>0 instead, the number is at most log(1/alpha0)/log(1+delta0/8); the same telescoping gives a conditional quadratic-logarithmic size budget for polynomial U0 when these folds reach terminal. No general forcing of the representation or of such large gains is asserted. In particular a low affine rank is not an arithmetic proof of (U),(F). The next section refutes predeclared small dictionaries as a forcing strategy.

### Exact nonprogression examples and limits

1. **Two completed folds, constant rank.** N=1009, K0=[1,504], K={x in K0: 7x mod N<400}, axes=(1,7). Set A={147,150,159,162,180,183,189,192,436,439,448,454,463,466,475,481}, H=8. Pair checking gives modular AP-freeness, and A is entirely retained by the incoming cut. It has M=228, a=16; the rank is two and K is not an arithmetic progression. Take v=x+(7x mod N), u=3, r=670. Its range on K is [8,885], and the target residue 2 modulo 3 corresponds to phase band [383,670]. Each of the three cells has 76 points, and all A belongs to the target. The two enclosures each have 152 points. Then take the same old functional v on the child, u=2, r=1005. Its range is [8,869], and residue 1 modulo 2 corresponds to band [70,421], with 38 points. All A is retained again. The new carrier sizes are 228 -> 76 -> 38 with q=1 on both macros and p=1/3,1/2 respectively; the total macro volume cost is log 6. Both are density-nondecreasing at every threshold because the final cell is a maximum-density fiber. The completed lifted clouds at axes (1,7), (1,7,670), (1,7,670,1005) all have rational rank two and four signatures on K. All three carriers are nonprogressions. The final 16 A-points have <=4 labels and a<=18H, hence R by the compatible midpoint small-block shortcut. This checks an actual incoming edge, a two-cut preparation and a second fold, not merely an abstract affine rank calculation.
2. **A spectral trigger with exact error bounds.** N=10007, K={1<=x<=5003:7x mod N<4000}, axes=(1,7), v=x+(7x mod N), u=31, r=2905. Here M=2285, osc(v)=8851, and all 31 cells are nonempty. Choose A={124,310,372,465,1464,1681,2928,3145,3207,3300,3331,4299,4454,4547,4578,4764}. It is modular AP-free by checking pairs and belongs entirely to the residue-zero cell of 75 points. For the carrier masses the deviation sum from uniform on the 31 fibers is sum |p_I-1/31|=1094/70835. Since Q is in one cell and the sum of all 31 equally weighted roots of unity is zero, the discretized character discrepancy is at least 1-1094/70835. Using pi<22/7, E<=(44/7)*8851/(31*10007)=389444/2171519<2/5. Thus the reverse triangle inequality from the same approximation gives delta>=1-1094/70835-E>4/5. In particular (F) holds, with no floating-point test of the amplitude. The actual fold q=1,p=15/457 gives beta=16/75, C=log(457/15); rank remains two and the final child is in R for H=8. It is another nonprogression child. No numerical Fourier estimate is needed for its certificate.
3. **Neutrality is real.** In Z/15 take K=[1,7] intersect {3x mod 15<10}={1,2,3,5,6,7}, A={1,2,5,6}, axes=(1,3). It is AP-free and rank two. With v=x+(3x mod 15), u=2, r=13, the two cells are {1,2,3} and {5,6,7}, each of density 2/3. T=0, so rank reset alone forces no gain. This small test does not refute another direction.
4. **The unwrapped condition matters.** In Z/7 take K=[1,3], v=3x, u=2, r=2. The odd v-fiber {1,3} has new phase sites 2,6 with site 4 of x=2 between. It is not one phase interval and cannot be isolated by the two enclosures of (1). Here v crosses N. This is a failure of the exact band identity without (U), not of the rank lemma.

## 3. A stronger obstruction to static phase dictionaries, and a forced escape

The previous prime-scrambling obstruction concerned progressions and inverse-conductor directions. We now allow intersections of arbitrary phase intervals using a predeclared dictionary. These carriers need not be progressions. The following argument does NOT apply to arbitrary convex subregions of the lifted cloud or to dictionaries chosen after inspecting the affine image.

**Phase-dictionary prefix-net lemma.** Let P be an odd prime, a=|A0|>0 for A0 subset Z/P, alpha=a/P, U=[1,P] representing zero by P, and N=2P+1. Fix a dictionary D of B>=1 nonzero frequencies modulo N, and an integer ell>=1. Define a box query to be the subset of U obtained by intersecting at most ell phase intervals with frequencies in D (half-open integer thresholds; repetitions allowed). For 0<epsilon<=1, if

    4(ell+1) B^ell (36 ell/epsilon)^(2ell) < epsilon² a,     (6)

some affine permutation of Z/P has image A with

    ||A intersect S|-alpha |S|| <= epsilon a               (7)

for EVERY such box query S. If A0 is modular AP-free, the resulting A is modular AP-free in Z/N by ordinary representative transfer and padding. The dictionary is fixed before the affine permutation, although it may depend on P and the seed A0.

Proof. For a fixed frequency r, its attainable prefixes {x in U:r x mod N<j}, j=0,...,N, form a chain, even when many points have the same phase. Let h=max(1,floor(epsilon P/(8ell))). Bucket the distinct prefix sets by floor(|prefix|/h), and retain the smallest and largest set in each occupied bucket. Every prefix has a lower and upper retained bracket with difference of size <h. If h=1 the brackets coincide with the prefix itself. If h>=2 then h>=epsilon P/(16ell), so the number of retained sets is <=2(P/h+1)<=34ell/epsilon. If h=1 then P<16ell/epsilon and the number of distinct prefixes is <=P+1<=17ell/epsilon. In either case 36ell/epsilon is a valid bound, including the empty and full prefixes. This construction handles phase ties by bracketing attained sets rather than splitting a tied fiber.

A phase interval is the difference of two prefixes. Subtract the upper bracket of its lower prefix from the lower bracket of its upper prefix for a lower interval bracket; reverse the choices for an upper bracket. Both are differences of retained prefixes, including the empty case. They bracket the interval with at most 2(h-1) points of difference. Intersect the respective brackets for every one of the ell or fewer constraints. They bracket S with at most 2ell(h-1)<=epsilon P/4 points of difference (or exactly zero when h=1). The number of possible net queries, including brackets and the full set, is <=(ell+1)[B(36ell/epsilon)^2]^ell.

Under a uniformly random affine permutation x -> t x+b of Z/P with t nonzero, images of two distinct points are uniform ordered distinct points. Thus for each fixed net query S, the count X of A0-images in S has mean alpha |S| and variance a z(1-z)(P-a)/(P-1)<=a where z=|S|/P. This is the exact two-point calculation from ResidueFolding, now for arbitrary fixed box sets rather than progressions. By Chebyshev the probability of error >epsilon a/2 is <=4/(epsilon² a). Union bound over the net gives a failure probability <=the left side of (6) divided by epsilon² a. It is <1. For a permutation passing the net tests, monotonicity between the two brackets and the mean bracket difference <=epsilon a/4 give (7) on every query. This uses no independence beyond two-point affine uniformity and no statistical assumption about the original seed.

**Transfer to all large dictionary descendants.** Fix 0<lambda<=1 and epsilon<lambda, and consider ANY parent K that is a box query using at most ell-1 intervals and has M>=lambda P. Its density alpha_K satisfies |alpha_K/alpha-1|<=epsilon/lambda. For any subsequent threshold cut I of K from D (so it has at most ell constraints), put q=|A intersect I|/|A intersect K| and p=|I|/M. By subtracting the two actual count errors from (7),

    |q-p| <= 2 epsilon/(lambda-epsilon).                  (8)

Indeed the numerator before normalization is |(|A intersect I|-alpha |I|)-p(|A intersect K|-alpha |K|)|<=2epsilon a, and the denominator is >=(lambda-epsilon)a. Both orientations obey it, as does any added phase interval from D. For epsilon=alpha lambda/(400H), the right side is <alpha/(100H), while alpha_K>=alpha/2. In particular no such cut can reach alpha_K/(37H) or alpha_K/(12 pi H). If the dictionary contains axis 1 and the parent is nonterminal, it cannot satisfy R or R_aff under the usual heavy-signature hypothesis, because the balanced continuation theorems supply an old-axis productive cut. This conclusion controls the SAME parent and every one of its tested cuts. It is not restricted to progression geometry. It does not cover a parent with an arbitrary convex slab that is not a dictionary box, nor a parent with too many interval constraints.

### Application on the earlier seed family and a guaranteed nonprogression exit

Use the coded-color seed of AffineEscape §3 with parameter t, a=2^(t²), interval length n=L a, log L=3t log 3+O(log t). Choose an odd prime P with 2n<P<4n by Bertrand's postulate, so the seed is modular AP-free in Z/P. After affine permutation and transfer to N=2P+1, alpha=a/P and log(1/alpha)=Theta(t). For fixed ell>=2 and fixed H, set

    kappa=1/(10(ell+1)), B<=floor(a^kappa),
    lambda=a^(-kappa), epsilon=alpha lambda/(400H).

For sufficiently large t, (6) holds with failure probability tending to zero: after inserting epsilon, the bound is O_(ell,H)(a^((3ell+2)kappa-1) alpha^(-2ell-2)), which tends to zero since alpha^(-1)=a^(o(1)). Thus for ANY predeclared dictionary of that size (including 1), there exists a scrambled AP-free root on which all its productive cuts fail at all parents covered by (8). Both the dictionary size horizon and the reciprocal retained-volume horizon are superpolynomial in 1/alpha. This statement allows nonprogression parents; it is stronger than a test of small absolute conductors alone. It does not say a single affine image defeats every possible choice of dictionary.

In choosing the permutation we can simultaneously require the progression prefix property of ResidueFolding §3: take B_prog=floor(a^(1/8)), lambda_prog=a^(-1/8), epsilon_prog=alpha lambda_prog/(1600H). Its proof has failure probability <=144 B_prog³/(epsilon_prog³ a)=o(1). Add this to the dictionary net failure probability, still <1. For that SAME root, every progression carrier of retained volume >=a^(-1/16) has relative density within alpha*(1 +/- alpha/(400H)), by the proof of the previous transfer lemma. In particular all progressions of polynomial retained volume in alpha have that small relative density error.

**Forced first nonprogression child.** At such a root, take H>=8 fixed. There are at most two old signatures. EndpointGuard's disjoint compatible endpoints therefore force a frequency r with delta>=alpha/6 (apply its H=2 bound to the root). The signed prefix identity delta<=2 pi V_r from SpectralTransport gives a prefix or suffix with

    q-p>=alpha/(12 pi), q>=alpha/(12 pi),
    p>=alpha²/(12 pi), beta/alpha>=1+alpha/(12 pi).         (9)

This is one actual side; choose r with the stated amplitude and maximize its signed surplus over thresholds. The gain exceeds the bounds in (8) at the root, so r is outside the fixed dictionary. Also, for large t, p>=a^(-1/16) because alpha^(-1)=a^(o(1)). If the selected K' were an arithmetic progression, the simultaneous progression property would give beta/alpha<=1+alpha/(400H), contrary to (9). Thus K' is nonprogression. It is a convex carrier with axes (1,r), at most four labels, and is nonterminal for large t by q a>=alpha a/(12 pi). The actual volume cost is <=log(12 pi/alpha²).

Its affine rank is exactly two. Indeed its lifted cloud consists of all integer lattice points in a rectangle with x in [1,P] and y in a prefix or suffix band, subject to y-rx=0 modulo N. This lattice has determinant N and x is injective within the phase range. If the cloud were contained in an affine line, its integer points would lie in a translate of the primitive integer direction of that line. The lattice congruence restricts the integer line parameter to an arithmetic progression (solve the resulting one-variable linear congruence). Convexity of the rectangle makes the allowed line parameters consecutive in that progression. Hence their x-projection would itself be an arithmetic progression, contrary to what was just proved. Rank zero is excluded by the nonterminal size. This proves rank two without choosing a favorable representation separately from the gain.

This is a genuine first escape from BOTH the small-progression and predeclared-dictionary obstructions at a polynomial volume cost. Section 2 now provides a rank-two continuation interface with H=8 (independent of the accumulated axes), **if** useful unwrapped witness multiples can be found. We have not forced one at this child. In particular the argument does not establish a fixed rank cap for arbitrary further fresh spectral cuts. The obstruction also does not apply to frequencies chosen adaptively using the actual image, as (9) demonstrates.

## 4. Exact remaining dependency and verification

We have replaced the requirement of progression geometry by a sufficient invariant of the actual integer lifted cloud. Rank-preserving folds are possible with the same density, retention, signature and convexity requirements, even in nonprogression carriers, and (3)-(4) convert an actual Fourier witness to such a fold under an explicit multiple test. The dictionary result shows that enlarging a static list of directions to any polynomial size in 1/alpha is not sufficient even for large nonprogression box descendants. The forced first rank-two exit is nevertheless available by an adaptive spectral choice on those very roots. No inference from a merely flat rank plot is used.

**Pending U4:** given a reached low-rank convex carrier (in particular the forced rank-two child), force a centered witness with an unwrapped old-functional multiple (U),(F) of affordable denominator, or a different admissible productive move that preserves a quantitative rank/signature budget, or a cheap entry into R or R_aff. If rank must increase, bound its actual cumulative cost rather than assume rank resets automatically. The fixed-axis affine, contamination, direct terminal and hybrid saturation alternatives remain available. The previous O_H(1/alpha) preparation budget is not refuted. No new general extremal bound or asymptotic equivalent is claimed, and #142 stays Partial.

Run from the repository root:

    python3 research/142/verify_affine_rank.py

This command was executed. It checks the two successive rank-two folds and the exact spectral-trigger example, the neutral and wrap counterexamples, 440 random convex-state fold rows (372 with positive variation), 550 phase-band bracket tests, 3043 exact descendant-error rows, and 20 exact affine-group moment tests on box queries. The random generator is seeded and the checks use rational and integer arithmetic; the bound pi<22/7 is used only for the analytic trigger certificate. The general rank, fold, spectral transfer, quantile net, concentration and nonprogression exit results are written proofs. The finite tests do not establish the asymptotic existence theorem. No Lean or Lake executable was available in the execution environment, so no new Lean result is claimed. Exclusively k=3.

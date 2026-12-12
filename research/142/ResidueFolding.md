# Erdős #142 · U4 · Residue folding, signature reset, and an obstruction to small-conductor screening

**Partial, k=3 only.** Continue [AffineEscape](AffineEscape.md) at e73d576b30bdb5c4d19c6a5f009a324fea968c1d; main was identical before editing. Keep the exact odd cyclic, convex-lift model, positive axis-1 representatives (all descendants of interval roots exclude zero), modular 3-AP-free A subset K, a=|A|, M=|K|, alpha=a/M, and heavy-signature threshold H. Terminal means a<=H. The original productive threshold is alpha/(12 pi H), with the stronger rational threshold alpha/(37H) for balanced R or R_aff continuation. No stronger published extremal theorem is imported in these proofs.

There are two new mechanisms. The coded-color escape is generalized to arbitrary coprime residue folds, with an exact signature reset on progression carriers and a single budget for a sequence of folds. But this does NOT force a useful direction: a second-moment construction gives AP-free roots on which all low-conductor folds and old-axis thresholds are nearly neutral, even at many possible progression descendants. In particular allowing such folds does not rescue universal polynomial-cost entry into R or R_aff.

## 1. Decompose the remaining obstruction

| Observable | Measures / retains | Loses / limitation | Lemma enabled |
|---|---|---|---|
| Fold conductor u | Actual absolute residue classes recovered by one phase axis | Arbitrary phase windows and directions | Exact convex realization of a congruence restriction |
| Affine-lift progression carrier | Every old residue lift affine in the progression index | More general convex carriers with missing points | Reset of signature support after a fresh fold |
| Prospective fiber coherence | Number of joint old/new labels on a union of whole fibers | Density and retention | Intermediate accessibility at H=2, rather than assuming the final labels suffice |
| Point-only rational strip | Residuals v t_k-u k of ordered A-index positions | Endpoint-gap width; may miss a good residue class | Static support bound for a candidate conductor |
| Conductor prefix deviation | Simultaneous count errors in initial intervals within each residue | General frequencies or higher-order incidence | Uniform control of all threshold candidates at progression descendants |
| Progression entry floor | Smallest possible volume cost implied by the preceding deviations | Nonprogression convex carriers and arbitrary new axes | Obstruction to polynomial retention even after multiple folds |

The two developed tools are residue folding with affine-lift reset (§2) and simultaneous conductor prefix deviation (§3). The latter is an obstruction to a specific expanded candidate family, not a definition of minimal future cost. In particular neither a small affine strip in the sense of AffineEscape nor a point-only strip relative to a large scale implies concentration modulo some useful small conductor.

## 2. Exact residue folding and one running budget

**Fold identity.** Let N be odd, K any subset of {1,...,N-1} with its original fixed lifts, and u>=2 an integer coprime to N. Put r=-u^(-1) modulo N. For each x in K let j(x) in {1,...,u} be the unique representative satisfying j(x)N=x modulo u. Then

    r x mod N = (j(x)N-x)/u,                      (1)
    (j(x)-1)N < u(r x mod N) < j(x)N.

Indeed the numerator is divisible by u, strictly positive and <uN, and multiplying by u gives -x modulo N. Thus (1) gives the actual least nonnegative residue. The j-values are in bijection with residue classes modulo u, and their attained phase values lie in disjoint ordered bands. A complete residue fiber K intersect {x=f mod u} is exactly the intersection of K with one interval in the new phase axis. At most two ordinary prefix/suffix threshold cuts realize it. Convexity in the original and new fixed lifts is preserved. Within a fiber, increasing x by u decreases the new integer lift by one. Zero is excluded: otherwise the class 0 can straddle the endpoint of the chosen phase lift. No inverse construction is asserted when gcd(u,N)>1.

This identity alone is not a theorem about binary admissibility: adding a bit at the first cut may destroy the heavy signature, even if the final fiber is heavy.

**Progression reset and priced fold theorem.** Suppose K={x0+D t:0<=t<m}, with positive representatives <N, D>=1 and all old integer lifts of the form b_i+s_i t (integer coefficients). Let H>=4, and choose any integer 2<=L<=m with gcd(DL,N)=1. Partition by t modulo L, equivalently by x modulo u=DL. Select a nonempty fiber K' of maximum relative density, ties by phase order. With beta=|A intersect K'|/|K'| and q,p its normalized A and K masses, respectively, the same child satisfies

    beta>=alpha,     q>=p>=1/(2L),     C=log(1/p)<=log(2L).       (2)

It is reachable by at most two phase thresholds along (1), with nondecreasing density and a heavy signature at every nonterminal intermediate state. In K' all old lifts and the new lift are affine functions of the new progression index. Thus at completed states there are at most two occupied signatures, and at the preparation stage at most four, regardless of how many axes have been added. All restrictions remain modular AP-free; they are convex carriers if the parent is. The condition H>=4 can be replaced by H>=2 together with the static condition that the prospective signatures on A before either threshold have support <=H. No claim of universal H=2 accessibility is made.

Proof. The L quotient fibers are nonempty and their sizes are floor(m/L) or ceil(m/L). The maximum density is >=alpha by the carrier-size weighted average. This gives q>=p and the size bound in (2). The enclosing prefix P and suffix S of the chosen phase band are unions of whole fibers and overlap exactly in K'. Their discrepancies q_P-p_P and q_S-p_S sum to q-p. If q>p, one enclosure has positive discrepancy and cannot be the whole carrier. If q=p at the maximum density, all fibers have density alpha, so one may use any nonwhole enclosure. A proper enclosure always exists since L>=2. Choose a gaining (or equal-density) nonwhole one. Its density is <=beta because it is a union of fibers. The second threshold isolates K' without density loss; omit it if already there. The old signature vector depends only on t modulo 2; adding one bit gives at most four labels on any intermediate subset. Finally writing t=l+L h on the chosen fiber, the old lift is b_i+s_i l+s_i L h and (1) is an integer constant minus h. Both are affine in h, so the same two-label conclusion applies at the completed child and can be used at the next fold. Old-axis interval restrictions within these carriers also preserve the affine-lift property.

**H=2 obstruction.** In Z/13 let K=[1,6], A={1,2,5,6}, axes=(1), H=2. Direct midpoint checking proves AP-freeness. Take L=3, r=4. The unique densest fiber is {2,5}, of density one (the other two have density 1/2). It is terminal, but its two enclosing sides are {1,2,4,5} and {2,3,5,6}. Each has density 3/4>alpha=2/3 and three distinct prospective signatures on three A-points. Neither has a heavy label, so no two-threshold binary entry to that fiber is admissible with H=2. A single simultaneous convex slab would bypass the intermediate requirement, but is not an edge of the original binary graph; no such bypass is silently assumed. This is not a counterexample to all cuts or to the H>=4 theorem.

### An explicit rational-strip sufficient test

Order the A quotient indices t_1<...<t_a in such a progression carrier. For coprime positive integers u,v with 2<=u<=m and gcd(Du,N)=1, measure

    w=max_k(v t_k-u k)-min_k(v t_k-u k).

The residuals are integers; modulo u they are v t_k, so at most T=min(u,w+1) quotient residue classes are occupied. Since each has at most ceil(m/u) carrier points, their total carrier mass is <=T ceil(m/u)/m. The largest density fiber consequently satisfies

    beta/alpha >= m/(T ceil(m/u)).                           (3)

Thus, for example, T ceil(m/u) <= m/(1+delta) forces a fold of relative gain >=1+delta at cost <=log(2u), with the label/reset conditions of the theorem. It suffices to bound the support of the residuals modulo u directly instead of their range. This condition uses only ordered points and a proposed rational slope, not the existence of a good future child. It is different from R_aff, which tests endpoint rank clouds including holes. It applies to the coded-color escape in AffineEscape by taking u=L of that construction; the density gain and signature bounds follow, and its separate color geometry proves R on the final fiber.

Example with noninteger slope: N=21, K=[1,10], A={1,2,5,7,10}, H=4. It is modular AP-free by pair checking and padding. In the quotient t=x-1, u=5, v=2 gives residual width w=3, so (3) gives beta/alpha>=10/(4*2)=5/4. In fact the maximum density is one, attained by the fibers {2,7} and {5,10}. The theorem isolates one terminal fiber, with p=1/5 and q=2/5, without assuming any relation between N and a.

### Screened iteration, not a universal forcing theorem

Fix before selecting any branch a finite conductor limit Lmax>=2 and gain threshold delta>0. At each completed progression state consider all L<=min(Lmax,m) with gcd(DL,N)=1. Compute each maximum-density fiber using the static partition. Stop at a terminal or a certified R_aff state; otherwise choose the first L in increasing order with beta/alpha>=1+delta. If none exists, output the residue-screen obstruction, not a successful path. Under H>=4 every accepted preparation has the same child's properties (2) and resets its signatures. The number of accepted folds is at most log(1/alpha0)/log(1+delta); their actual combined volume cost is at most

    C_total <= log(2 Lmax) log(1/alpha0)/log(1+delta).        (4)

The proof telescopes log-density gains once over completed states. If a terminal is reached then log M0<=C_total+log(H/beta). If R_aff is reached, substitute its actual beta in the prior balanced continuation bound:

    log M0 <= C_total + log(H/beta)+((37H+1)/beta) log max(100,2H).

Alternatively screen by a fixed efficiency threshold log(beta/alpha)>=theta log(2L), theta>0. Then C_total<=log(1/alpha0)/theta directly. No productive-witness estimate is invoked at the intermediate enclosure. For constant delta and Lmax polynomial in 1/alpha0, a branch terminating purely by folds would give log M0=O_H(log²(1/alpha0)), but this is conditional on reaching terminal, not an unconditional bound. If only R_aff is reached, the displayed continuation term may dominate.

At a residue-screen obstruction every tested partition satisfies q_i<=(1+delta)p_i, so total positive discrepancy sum(q_i-p_i)_+<=delta and total variation <=delta. This is a finite statement about tested quotient residues, not arbitrary spectral modes. In particular every centered character exp(2 pi i b t/L) at a tested L has amplitude <=2delta. Section 3 shows that this obstruction can be real even if one adds all old-axis thresholds and enormously many tested conductors.

Nontrivial iteration example: K=[1,3^7], N=2*3^7+5, A=1+{sum epsilon_j 3^j: epsilon_j=0,1, 0<=j<7}, H=4. Digit reduction and padding give modular AP-freeness. At each completed fold take L=3 (coprime to N at every stage), selecting either occupied quotient residue of maximum density. The normalized remaining digits are the same ternary set of one fewer digit. Each fold has q=1/2, p=1/3 and gain factor 3/2. After five folds there are six axes but at most two signatures on the completed carrier, with M=9, a=4, beta=4/9. This example already lies in R; its purpose is to demonstrate repeated reset, not new extremality.

## 3. Obstruction: simultaneous near-neutrality under affine scrambling

The following construction goes beyond the explicit old-axis obstruction in AffineEscape. It can hide density gains from **every** conductor up to a superpolynomial horizon in 1/alpha, and from old-axis thresholds at many possible descendants. It uses a second moment on the affine group of a prime field, not an inference from visual flatness.

**Uniform prefix lemma.** Let P be an odd prime and A0 a subset of Z/P of size a>0, alpha=a/P. Use representatives 1,...,P (representing zero by P). For integer 1<=B<=P and 0<epsilon<=1, if

    a > 144 B³/epsilon³,                                    (5)

there is an affine permutation x -> r x+t modulo P, r nonzero, whose image A satisfies for every 1<=u<=B, every residue f modulo u and every integer interval J subset [1,P],

    ||A intersect J intersect (f mod u)| - alpha |J intersect (f mod u)|| <= 2 epsilon a/u.       (6)

In fact for initial intervals the right side can be epsilon a/u. Affine permutations preserve modular AP-freeness if A0 has it.

Proof. Choose (r,t) uniformly from the P(P-1) possibilities. Images of any distinct two fixed points are uniform among ordered distinct pairs: the two equations uniquely determine r and t. For a fixed test set S, X=|A intersect S| therefore has mean a z and variance a z(1-z)(P-a)/(P-1)<=a z, where z=|S|/P (sum the diagonal variances and the negative pair covariance). This is exact, with no independence assumption for triples.

For a fixed modulus u and residue f, list its m<=ceil(P/u)<=2P/u points. Test initial segments of this ordered list at a grid of counts with spacing h=max(1,floor(epsilon P/(4u))), including both endpoints. There are at most 18/epsilon grid counts: if h>=2 then h>=epsilon P/(8u), and otherwise P/u<8/epsilon and every count is tested. At each grid count the variance is <=2a/u, so by Chebyshev the probability of error >epsilon a/(2u) is <=8u/(epsilon² a). Sum these probabilities over all u residues and the grid counts and u<=B. The total is <=144 B³/(epsilon³ a)<1 by (5). Fix a permutation passing every test. Between grid counts the actual count and its mean are monotone, and the mean changes by at most alpha h<=epsilon a/(4u) if h>=2; if h=1 no interpolation is needed. Hence every initial segment has error <=epsilon a/u. Subtraction of two initial segments proves (6). The argument uses only a union bound and the exact two-point distribution.

### Transfer of the simultaneous bound to actual descendant cuts

Embed the representatives of A in the new odd group N=2P+1 with K0=[1,P]. If A0 was modular AP-free, A is ordinary AP-free because an ordinary nonconstant AP in these representatives gives a nonconstant AP modulo P. Padding then gives modular AP-freeness in Z/N.

Fix 0<lambda<=1, lambda P>=2B, and delta=4epsilon/lambda<1. Consider ANY completed progression carrier

    K=J intersect (f mod D),  J subset [1,P] an integer interval,
    |J|>=lambda P, 1<=D<=B,

and A_K=A intersect K. Its size is M>=lambda P/(2D) because any such interval contains at least |J|/D-1 points of the residue. By (6),

    |alpha_K/alpha-1|<=delta,  alpha_K=|A_K|/M.

In particular A_K is nonempty. Let I be either side of an old-axis threshold of K, or either side of a phase threshold along a fold direction r=-(DL)^(-1) modulo N, with integer L>=2, DL<=B and gcd(DL,N)=1. Put p=|I|/M, q=|A intersect I|/|A_K|. Then

    |q-p| <= 8 epsilon/((1-delta)lambda) = 2delta/(1-delta).      (7)

Proof. For an old threshold I is another interval restricted to the same residue, so its unnormalized count error is <=2epsilon a/D. For a fold threshold, (1) shows that I is a union of at most L pieces, one per finer residue mod DL, each being that residue intersected with a subinterval of J (including a partial band if the threshold is internal). Each piece has error <=2epsilon a/(DL); their sum is again <=2epsilon a/D. The parent also has error <=2epsilon a/D. Thus

    ||A intersect I|-p |A_K|| <= 4epsilon a/D.

Divide by |A_K| >= (1-delta)alpha M >= (1-delta)lambda a/(2D). This proves (7) for all cuts, not just whichever fiber is densest. No simultaneous selection of different children is used. The bound need not apply inside an arbitrary nonprogression intermediate state; it applies at every specified completed progression state and to its first threshold.

Choose delta=alpha/(400H) and epsilon=delta lambda/4. Then (7) is <=4delta=alpha/(100H), strictly less than alpha_K/(37H) and also alpha_K/(12 pi H), since alpha_K>=alpha/2 and 24 pi<100. Consequently there is NO productive old-axis or tested fold threshold at any such progression state. In particular, if nonterminal, it cannot satisfy R or R_aff with a heavy signature: either reserve would imply a productive old-axis cut by the preceding theorems. This implication does not require a specific choice of old lifts. Moreover all complete quotient fibers with DL<=B and the same interval J have density within the same delta tolerance of alpha, so even their relative gains are <=(1+delta)/(1-delta).

### Application to AP-free roots with a large conductor horizon

Use the explicit coded-color AP-free family from AffineEscape §3 as A0, of size a=2^(d²) in an interval of length n=L a with log L=3d log 3+O(log d). By Bertrand's postulate choose a prime P with 2n<P<4n. The original set is modular AP-free in Z/P by padding, and after affine scrambling and re-embedding it is AP-free in Z/(2P+1). Its density satisfies 1/(4L)<alpha<1/(2L), so log(1/alpha)=Theta(d). In particular a grows faster than every fixed power of 1/alpha.

For sufficiently large d at fixed H take

    B=floor(a^(1/8)), lambda=a^(-1/8),
    delta=alpha/(400H), epsilon=alpha lambda/(1600H).

Then lambda P>=2B, B<=P, and (5) holds: its right side is at most 144(1600H)^3 a^(3/4) alpha^(-3)=o(a). All states above have |A_K|>H for large d, since their lower bound is (1-delta)lambda a/(2B). This proves the following for infinitely many explicit-size AP-free roots (the existence of the affine multiplier is nonconstructive but finite):

- All old-axis thresholds and every coprime residue-fold threshold with absolute conductor <=B are nonproductive at the root.
- This remains true at every progression carrier J intersect (f mod D) with D<=B and |J|>=lambda P, for every further tested fold DL<=B.
- No progression carrier of retained volume |K|/P>=a^(-1/16) can be terminal or in R or R_aff. Indeed for a progression of at least that many points its common difference D is <=2P/|K|<=2a^(1/16)<=B, and its spanning interval has length >=|K|>=lambda P. Apply (7) and the reserve theorem.

Thus even allowing arbitrary numbers of completed residue folds and old-axis restrictions, ANY entry into either reserve or terminal that ends at a progression carrier must pay

    C=log(P/|K|) > (1/16) log a = Omega(log²(1/alpha)).       (8)

This is a stronger obstruction than polynomial old-axis entry failure: the destination can be any arithmetic progression carrier, not necessarily one reached by a particular branch, and the low-conductor horizon B itself exceeds every fixed power of 1/alpha. All parts follow from the same root permutation, not a different permutation for each conductor. No claim about an arbitrary nonprogression convex carrier, a frequency not of the displayed inverse-conductor form, or a preparation costing O(1/alpha) follows. In particular (8) remains much smaller than the weak budget target 1/alpha. No global asymptotic bound or new extremal construction scale is claimed; the seed was already available.

### Deterministic finite-scale blindness example

For reproducible exact examples without a random prime search, modify the coded-color family as follows. Let Q_d=lcm(1,...,d), a0=a-a mod Q_d, keep high indices 0<=i<a0, multiply every even low code f(c) by Q_d, and set L'=2 Q_d 3^s+1. Use x=1+L'i+Q_d f(c(i)), K=[1,L'a0], N=2L'a0+1. The no-carry and proper-color proofs of AffineEscape are unchanged, since the low second difference still has magnitude <L'. Now L'=1 mod Q_d and x=1+i mod Q_d. For every 2<=u<=d the A and K residue counts are exactly uniform: a0/u and L'a0/u, respectively. All such u are coprime to N. Thus none of these complete residue folds gains density. The one-point-per-L'-cell estimates of AffineEscape remain valid, including the old-axis affine-width obstruction when a0>27H(L'-1) and the old-axis productivity obstruction when a0>148HL'.

For completeness log Q_d=O(d) follows elementarily: the prime powers in (ceil(d/2),d] contribute their primes to the central binomial coefficient by the factorial valuation formula, at most one power per prime in this range. Therefore Q_d<=Q_ceil(d/2) 2^d, and induction gives Q_d<=2^(3d). Hence log L'=Theta(d) and a0>=a/2 eventually. The deterministic blind horizon grows like log(1/alpha), weaker than the simultaneous prime scrambling theorem. Its large fold u=L' is still the explicit coded-color escape with r=2a0; the selected color fiber satisfies R by the same highest-varying-digit proof. Truncating the high range does not destroy that proof, and the low offsets are even, so the original H=2 coherent-label argument applies.

At d=8 exact arithmetic gives Q_d=840, a0=18446744073709551600, L'=1423444863864241, largest color count b=2425666588128, and density after the large fold b/a0. The largest full color in half-pattern zero survives truncation (all its high indices lie below a/2), and truncation cannot increase any count. The exact verifier computes the norm count by coefficient convolution. This example passes the small-conductor obstruction literally and recovers a same-child escape; it does not assert that the prime-scrambled roots have that escape.

## 4. Reassembly and exact pending dependency

The reset theorem gives a general admissible interface for residue fibers and a budget independent of rank growth when H>=4. A verifiable rational strip can trigger it, and the screened iteration can terminate or enter a certified reserve under the stated conditions. It does not force such a trigger. The stronger obstruction in §3 shows the missing inference is not merely a bad choice of a small conductor or a bad branch: on some AP-free roots ALL such productive choices fail, even throughout a large class of potential descendants. The old affine-strip/contamination and backward-saturation tools remain valid, but polynomial-retention entry ending in a progression carrier is ruled out as a universal target.

Next independent U4 objective: find a productive direction outside the screened inverse-conductor family, or construct a nonprogression convex child with controlled signatures and a new hereditary reserve, at affordable actual cost. A third possibility is a genuinely priced longer preparation with cost between Omega(log²(1/alpha)) and O_H(1/alpha). The direct terminal alternative and the earlier weighted contamination theorem remain unchanged. Neither the viability of general multi-axis hybrid saturation nor the weak universal budget is refuted. The result is exclusively about k=3 and does not resolve the original asymptotic question. Status Partial.

## 5. Verification

Run from the repository root:

    python3 research/142/verify_residue_fold.py --large

This command was executed. It checked 534 phase partitions (including conductors larger than the ambient modulus), 804 randomly generated finite progression-state tests, 416 small AP-free interval roots and 2590 fold rows, the exact H=2 obstruction, rational-strip example and five successive reset folds. It also checked the exact two-point affine-group first/second moments for 34 test sets and 64360 finite cut-error rows using measured simultaneous prefix discrepancy. These last checks test the transfer inequality, not the asymptotic existence conclusion of the second-moment proof. The deterministic blind examples were materialized for d=2,3,4; the d=8 norm count and residue/price arithmetic were checked symbolically with bounded integer coefficient convolution. The general fold, reset, budget, affine-group concentration and lower-bound assertions are written proofs. No Lean or Lake compiler was available; no new formalization is claimed.

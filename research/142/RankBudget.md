# Erdős #142: how much rank must an adaptive Fourier proof retain?

**Status: partial (three-term case).** This note continues [the long-block analysis](LongBlocks.md). The remaining question was whether adaptive relative-density increments can be made without adding a new phase at each round. Here are an explicit rank-charging theorem, two obstructions to unconditional choices, and reproducible finite tests. No general asymptotic improvement is claimed.

## 1. A conditional stopping theorem, with an explicit rank budget

Let K be a convex phase carrier for d fixed generators on Z/N, of relative ambient mass beta. Let A be cyclic 3-AP-free (nonzero steps include order-two steps), and alpha=|A intersect K|/|K|. Suppose each carrier reached at which alpha≥alpha0 and |K|≥2^(d+1)/alpha² has a centered witness of relative size at least c alpha²/2^d whose frequency is an integer combination of those d generators with coefficient l1-norm at most B.

The amplitude threshold is always attained by **some** ambient mode when the size threshold holds: the sharp convex count in [LongBlocks](LongBlocks.md) gives T(1_K)≥beta²/2^d and the centered three-slot telescoping estimate gives the required relative size. It is selection in a bounded common span, not the existence of a witness, that is assumed.

The convex strip operation increases alpha by at least c1 alpha²/2^d and retains at least c2 alpha²/(2^d(B+1)) of the carrier. Consequently, with absolute constants (depending on c),

    log |K_0| <= O(2^d/alpha0) log(C 2^d(B+1)/alpha0²).

Proof: a gain of c1 alpha²/2^d decreases the reciprocal by at least c3/2^d while alpha≤1. Thus at most O(2^d/alpha0) steps are possible. For every step use the lower mass fraction with alpha0; if the displayed inequality fails, every step still has size at least 2^(d+1)/alpha0² and the reciprocal would cross zero. The two recurrence stages were checked in the companion Lean module; the geometric selection theorem is written in the previous note. For fixed d and B polynomial in 1/alpha0 this reobtains the conditional log log |K_0| / log |K_0| scale. It does not show that any general extremizer satisfies common-span selection.

## 2. Low rank is useful, but exact or very accurate convex models cannot always have low rank

Let K be any nonempty d-generator convex phase carrier in Z/N, and A⊆K be cyclic 3-AP-free. Put L=|K| and r=|A|/L. The sharp bound supplies at least L²/2^d ordered APs in K (triples counted as (x,d), including d=0). Deleting one site of K erases at most 3L triples: choose one of its three positions and the first endpoint if the site is the midpoint, or the middle point if it is an endpoint; the rest is determined. Therefore

    L²/2^d <= |A| + 3 L (L−|A|),
    1−r >= (2^(−d) − r/L)/3.

In particular, exact recognition K=A requires d≥log₂|A|. An approximation using several accepted convex carriers can be treated similarly if they are disjoint: summing the deletion bound gives a precision/disjoint-size constraint. For example, if A is contained in their union, all carriers have rank≤d and the union has L points and J disjoint cells, then, by Cauchy–Schwarz,

    |A| + 3 sum_C |C|·|C without A| >= 2^(−d) L²/J.

These limitations concern highly accurate recognition, not the ordinary density increment, which need not approximate A accurately. They explain why “keep adding phases until A is modeled exactly” cannot by itself prove a bounded-rank theorem. The sharp base-four phase box from [LongBlocks](LongBlocks.md) attains the exact-recognition rank lower bound.

## 3. Many phase tests can be cheap if they reuse the same geometry

Suppose a phase tree uses r tests at frequencies expressed as integer combinations of d base modes, with coefficient l1-norm ≤B. Use lifted base phases u_i=eta_i x/N modulo 2. Each shifted octant test and its integer-part parity is fixed on faces of an arrangement of O(r(B+1)) affine hyperplanes in [0,2)^d (use boundaries with phase equal to a multiple of 1/8). The total number of faces, including boundary faces, is O_d((r(B+1))^d). This standard arrangement bound follows by choosing an independent subset of active hyperplanes defining a flat, then counting regions on the flat by the hyperplane-increment recurrence. Including parity of x gives at most that many leaf/parity labels, up to the factor two.

For any nonnegative model g constant on leaves, let theta(C) count attained parity signatures in leaf C, mu(C)=|C|/N, and a_C the leaf value. Endpoints of the same signature have their ordinary integer midpoint in the same leaf, since the phases average within all ancestral convex bins. Therefore

    T(g) >= sum_C mu(C)^2 a_C³ / theta(C)
         >= (E g)^3 / sum_C theta(C).

The second inequality follows from Hölder and sum sqrt(mu theta) ≤ sqrt(sum theta). So repeated use of a bounded set of modes costs a polynomial number of effective labels in fixed d, rather than the exponential worst-case bound in the number of tests. However, it is precisely bounded rank and controlled coefficients that the general proof has yet to force.

A useful extreme case is a log-concave weighted lift g(x)=G({eta_1 x/N},...,{eta_d x/N}) with G nonnegative and log-concave. The modular midpoint classifications proved in the previous note give at least one accepted midpoint for every matching pair in at most 2^d signatures (or two per pair compensating for twice as many signatures in the even case). Along each accepted pair, g(midpoint)≥sqrt(g(left)g(right)); summing yields T(g)≥2^(-d)(E g^(3/2))²≥2^(-d)(Eg)^3. This is a structured-model positivity tool, not an approximation theorem for AP-free sets.

## 4. Finite and formal verification

    lean -DwarningAsError=true research/142/RankBudget.lean
    python3 research/142/verify_rank_budget.py

Lean checks the finite accounting behind the stopping inequality, triplet deletion error, and a sharp discrete rank witness. Python tests the number-of-triples bound on arbitrary small subsets of carriers and the sharp exact models. The analytic stopping, midpoint counting, and hyperplane arrangement arguments are written proofs, not fully formalized.

The remaining target is a uniform bounded-span selection result *before* exact recognition. Reusing many tests within one rank-d representation is now demonstrably affordable, but adding one new frequency per round can still make the increment too small. Nothing in this note reduces arbitrary AP-free sets to that bounded-rank regime.

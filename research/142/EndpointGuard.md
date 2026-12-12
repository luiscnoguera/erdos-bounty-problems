# Erdős #142 · U4 · Keeping a centered witness on the gaining child

**Partial, k=3.** The exact update below weakens a sufficient test in [ConditionalFreshMoves §4](ConditionalFreshMoves.md#4-reassembly-can-charge-actual-midpoint-classes-not-the-nominal-rank). The selector uses a different test on the endpoints in A. Neither test is necessary for a Fourier witness.

## 1. Exact transport in compatible lifts

Throughout, N is odd, G = Z/N, K is a convex phase carrier as in [LongBlocks §2](LongBlocks.md), and ∅ ≠ A ⊆ K. Write M=|K|, a=|A|, α=a/M, and P,Q for the uniform laws on K,A respectively. Use phases (rx mod N)/N in [0,1). Each signature bit is (rx mod N) mod 2, equal to the LongBlocks bit because N is odd. For two points of equal signature the coordinatewise averages of the residues are integers and represent the phases of their unique modular midpoint. Convexity puts that midpoint in K. All cuts below keep the actual old lifts. Appending a phase before cutting adds one bit. No claim is made for an unrelated recoding.

Let n_i be old K-class sizes and C=Σ n_i²/M². The carrier guard is G₀=Mα²C. Indeed the carrier has at least Σ n_i² ordered triples, so G₀≥2 makes the expected count α³Σ n_i² at least twice the AP-free diagonal a. In a convex child retaining p of K and q of A, both positive, let r_i be the retained fraction of class i and t_i the minority proportion of the new bit there (zero for empty classes or no bit). Put w_i=n_i²/Σ n_j². Then

    G₁/G₀ = (q²/p³) Σ_i w_i r_i² [(1−t_i)²+t_i²].

Indeed the refined sum of squares is Σ n_i² r_i² [(1−t_i)²+t_i²] and G₀=a²Σ n_i²/M³. Thus G₁≥2 iff the weighted sum is at least 2p³/(q²G₀). The uniform assumptions r_i≥ηp, t_i≤ε<1/2 imply a sum ≥η²p²(1−2ε+2ε²). The weighted test permits zero retention. For instance take K=[0,24) in Z/51 with axes 1 and 17, A={0,3,9,12}, and keep residue 0 modulo 3. The set is free by division by 3 and the two ternary digits 0,1. Here G₁=1, so even retaining all A need not pass the factor-two guard. For a strict passing example take K=[0,42) in Z/87 with axes 1 and 29, and A=3T where T consists of the eight numbers with three ternary digits in {0,1}. No wrap is possible and reduction modulo 3 successively forces equal digits. The same cut drops both old classes with odd second bit and G₁=64/(2·14)>2. This identity alone gives no simultaneous selector.

## 2. Use disjoint endpoints to remove the diagonal

Assume from now on that A contains no nonconstant modular 3-AP. For every pair of nonempty disjoint sets B,D ⊆ A whose cross midpoints all lie in K,

    Δ := max_{r≠0} |E_Q χ_r − E_P χ_r| ≥ √(|B||D|)/M,

where χ_r(x)=exp(2πirx/N). In particular a single A-signature class of size b≥2 gives Δ≥√(⌊b/2⌋⌈b/2⌉)/M≥b/(3M).

**Proof.** Set h=1_A−α1_K. Every cross midpoint is outside A, hence h there is −α. With normalized Fourier coefficients and unnormalized summation over frequencies, Fourier inversion gives

    −α |B||D|/N² = Σ_r hat(1_B)(r) hat(1_D)(r) hat(h)(−2r).

This follows by expanding h((x+z)/2) and changing frequency using invertible doubling. Parseval and Cauchy–Schwarz bound the absolute value by (a/N)Δ √(|B||D|)/N since hat(h)(0)=0. Cancel and split the class as evenly as possible. The character obtained is an ambient character on the original carrier. Its freshness is not asserted. In particular an upper bound Δ<d excludes every such rectangle of product ≥d²M². This implication need not reverse.

## 3. A parent test selecting a single child

Fix an integer H≥2. Maintain the property that some signature has Q-mass ≥1/H. Whenever a>H, §2 gives Δ≥α/(3H). For **any** frequency r with discrepancy δ>0, form the prospective signatures by appending r unless already a coordinate. Choose L distinct prospective labels, 1≤L<H, as a core. Let R be Q restricted to points outside this core, without renormalizing, and τ=1−L/H.

For 0<t<1 let I run over the phase prefix [0,t) and its complementary suffix [t,1), interpreted on K via r. Define

    V = ∫₀¹ |Q([0,t))−P([0,t))| dt,
    E = ∫₀¹ Σ_I (R(I)/τ − P(I))₊ dt.

These are finite sums with spacing 1/N. The hypothesis is E≤V/2. It concerns the residual distribution before choosing a cut. A stronger simple check is R≤τP on each phase fiber, which gives E=0. No individual old class has a retention requirement.

**Selector.** Under this hypothesis, one of these cuts has

    q−p ≥ V/2 ≥ δ/(4π),     q/p ≥ 1+δ/(4π),

and some prospective label has at least 1/H of its retained A. The child is convex in the specified lifts and adds at most one axis. Its log size cost satisfies c=log(1/p)≤log(4π/δ)+log(q/p). There is no bound here on the complexity of a Bohr majorant.

**Proof.** Integrate the derivative of exp(2πit) against the signed prefix mass, or expand each exponential as 1 minus the integral of its derivative from its phase to 1. The total mass cancels, giving δ≤2πV. At each threshold the two discrepancies are opposite, hence their positive parts sum to the integrand of V. If no core label has mass ≥q/H in a positive-surplus cut, then R(I)>τq, and the positive surplus is bounded by (R(I)/τ−p)₊. Bad cuts thus contribute at most E. At most one orientation per threshold has positive surplus, so a good cut has surplus ≥V−E by finite averaging. Now p>0, p≤1 and q≥δ/(4π), proving the other bounds. The retained label yields §2 immediately if qa>H. If qa≤H we have reached a small terminal set. This proof does not pair two different maximizing children.

## 4. Reassembly and first missing implication

Start with the property in §3. Suppose at **each reached state** with a>H there is an r with δ≥α/(3H) and a core passing E≤V/2. Select as above. With J=12πH, α'≥α(1+α/J), so 1/α−1/α'≥1/(J+α)≥1/(J+1). Thus after at most (J+1)/α₀ steps the terminal size is ≤H. Each move keeps at least α₀/J of A. Equivalently, summing c≤log(J/α₀)+log(α'/α) uses the [running budget](RunningBudget.md) with the actual gains telescoping. Consequently

    log M₀ ≤ log(H/α₀) + ((J+1)/α₀) log(J/α₀).

For A⊆[1,n] take N=2n+1, K=[1,n] with axis 1. Modular progressions are ordinary ones by the range of x+z−2y. Two signatures give the initial property for every H≥2. If the hypothesis held uniformly with fixed H this would give α₀=O_H(log log n/log n) by substitution, a weak conditional upper bound. The root property alone does not provide the successive residual tests. Neither an order of magnitude nor an asymptotic equivalent follows.

## 5. Tests of the hypotheses and a repair

**Positive example with a nonempty residual.** In Z/303 let K=[0,150) with axes 1 and 101 (second axis unrestricted), A=6T ∪ {1,4}, with T as in §1. The two occupied residues 0,1 modulo 3 force any triple to be monochromatic modulo 3. No wrap is possible, and both fibers are free. Use H=2, r=101 and the single core label (0,0). The phase masses of P,Q,R are respectively (1,1,1)/3, (4,1,0)/5 and (0,1,0)/5. Thus on the two proper prefixes and suffixes R≤P/2, E=0, V=4/15 and δ=√13/5. The prefix keeping residue zero has p=1/3, q=4/5, collapses A to one signature and removes two old K labels. Now G₁=8²/(2·50)=0.64, yet §2 gives Δ_child≥4/50. Starting instead with only axis 1 gives exactly the same calculation with 101 appended as a new coordinate. Its bit splits the old even A-class (0 and 4 separate). This checks a transition with actual splitting, without assuming closure thereafter.

**Maximizing surplus can fail.** In Z/9 take K=G with axis 1, A={0,1,3} and append r=4. No distinct pair has its midpoint in A. The parent has a repeated signature. In phase order the occupied residues are 0,3,4, so the unique maximizing set among prefixes and suffixes keeps residues 0 through 4, with surplus 4/9. Indeed the prefix surplus in ninths after each site is 2,1,0,2,4,3,2,1,0. The three refined signatures are (0,0),(1,0),(1,1). There is no repeated signature, despite the gain. This defeats the prescribed maximization, not every selection rule.

**The raw residual test can fail at the root for every frequency.** Take n=5, N=11, A={1,2,4,5}, H=2 and axis 1. The only integral midpoints of distinct pairs are 3, outside A. Each parity has mass 1/2. For r=1,...,5 the pairs 220(V,min E), minimizing over one prospective label, are

    (6,12), (12,24), (22,122), (22,122), (13,66).

The remaining five occur in reverse order. To reproduce the integer calculation, for each t=j/11, j=1,...,11 (including the full prefix), and each side I, add (5|I∩A|−4|I|)₊ for V and (10|I∩A outside the label|−4|I|)₊ for E, with I restricted to K. Minimize only after summing. Empty labels cannot improve E. Thus 2E>V throughout. In particular §2 cannot force the raw test.

**Weaker version for iteration.** Define E* by omitting from E every cut with at most H occupied prospective A labels on that side. Such a cut already has a label of relative mass ≥1/H whenever nonempty, including every terminal cut. Thus all bad cuts in §3 are still charged (here bad means no label at all reaches the target). The same proof and budget hold with E*≤V/2 and V≥α/(6πH) in place of the two hypotheses on E and δ. Indeed q−p≥V/2≥α/J is all §4 uses. In the failed root example r=1 gives E*=0 and V=6/220>α/(6πH). The prefix {1,2} gains and terminates.

**Update.** [SpectralTransport §5](SpectralTransport.md) refutes the universal descendant assertion for H=2. Existence of a suitable path remains open. The question tested was the following. For a fixed H≥2, can every reached nonterminal interval descendant with a label of mass ≥1/H admit a frequency and a core with V≥α/(6πH) and E*≤V/2? Here descendants use the cuts of §3 with surplus ≥α/J and the stated label property. Section 2 guarantees the V threshold separately. A sufficient invariant is that some such frequency has at most H occupied prospective labels. The open issue is joint selection when many labels split. The conditional bound in §4 needs only one successful path.

## Checks and comparison

[Croot–Sisask, §2, (2.1)](https://arxiv.org/pdf/0801.2577) gives the normalized Fourier identity and Parseval in the prime cyclic setting. The three-input expansion here uses the same orthogonality. [Bloom–Sisask](https://arxiv.org/pdf/2007.03528) study spectral structure and density increments in Roth's problem. The specific comparison here is the use of disjoint endpoints in a single lifted class followed by a residual prefix test. No priority claim is made.

Run `python3 research/142/verify_endpoint_guard.py`. Besides the examples in this section it checks 4,299 small set/frequency cases, including 769 with positive V passing the raw test for the chosen largest core at H=2. This checks finite arithmetic only.

[EndpointGuard.lean](EndpointGuard.lean) passed Lean 4.28.0-pre (WASM, 38f3c0c, `-j1 -DwarningAsError=true`). It checks the private capacity bound, `split_in_child` and `excluded_center`. For a nonterminal good core use k=ceil(qa/H)−1 and its L counts, whose sum is ≥Lqa/H>Lk. The first public lemma gives a splittable class and the factor three, the second excludes all its cross centers given midpoint closure. Lift geometry, Fourier analysis, integration, selection and iteration remain written proofs.

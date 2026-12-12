# Erdős #142: fresh moves and reassembly under explicit hypotheses

**Status: Partial.** This proves three sufficient bridges after [RunningBudget](RunningBudget.md), not a new bound for arbitrary intervals. Each hypothesis is a condition on geometry, conditional expectation, or Fourier tail, rather than an assumption that the desired increment already exists. The general step remains to force an affordable hypothesis on every necessary transition. Standard Bohr and almost-periodic alternatives are in [Schoen–Sisask](https://schoen.home.amu.edu.pl/Roth.pdf) and [Bloom–Sisask](https://msp.org/ent/2023/2-1/ent-v2-n1-p02-p.pdf).

## 1. Few runs and phase drift: a fresh move that resets the geometry

Let K⊆G, G finite cyclic of odd order, and let A⊆K have density α>0. Suppose a centered character λ has probability-normalized amplitude ≥δ>0. Assume a direction v of order m for which K is a union of at most r cyclic intervals along v, counting full v-cosets as single runs. Put

    L = floor(δ |K|/(32r)) ≥ 1,       ||λ(v)||_circle ≤ 1/(12L).

Here λ(v) denotes the phase in R/Z. Then a translated progression z+[-L,L]v contains an A-subset of relative density at least α(1+δ/10) and has at least δ|K|/(32r) sites. All retained points of A belonged to the old K, though the new carrier need not be a subset of K.

**Proof.** Let B=[-L,L]v. Since |K|≤rm and δ≤2, L≤m/16, so B has 2L+1 distinct points. Every old run gains at most 4L points by adding B+B; hence p=|K+B+B|/|K|−1≤4rL/|K|≤δ/8. The fresh phase condition implies |mu_B hat(λ)|≥1/2. For F=(1_A−α1_K)*μ_B, its mean is zero, its normalized Fourier amplitude at λ is ≥αβδ/2, and its positive integral is ≥αβδ/4 (β=|K|/|G|). Put K^+=K+B+B. The support K+B lies in the erosion I={z:z+B⊆K^+}. Subtract α1_(K^+\K)*μ_B: the positive integral on I stays ≥αβ(δ/4−p)≥αβδ/8. Therefore some z has |A∩(z+B)|/|B|≥α(1+δ/[8(1+p)])≥α(1+δ/10). Finally 2L+1≥δ|K|/(32r). Translating the v-coset and writing its coordinate in Z/m makes the child a rank-one interval carrier. Cyclic progressions there map back correctly to progressions in G. This is the [outward padding method](VolumePlateau.md#3-alternative-to-compressing-inward-cheap-outward-padding) with an explicit geometric hypothesis that pays for the padding.

For a single isolated run and a slowly varying character this specializes to a cheap long progression. For many scattered runs or rapid phase drift it may be inapplicable. A direction with few runs and a direction with slow drift are not sufficient independently: the same v must do both.

### Conditional reassembly with the old-mode budget

Put S=log(1/α0)≥2. Fix exponents a,b≥0 and a constant rank cap d0≥1. Start with a rank-at-most-d0 convex phase carrier K0; all retained A-sets stay AP-free if the initial set is free. Suppose at every reached carrier in the following regime there is a witness of amplitude ≥δ=S^(-a) **either** in the old models testable by at most O(S^b) slabs **or** with a run certificate from §1 with r=O(S^b) and the stated phase drift. The regime is |K|≥2^(d+1)/α² and |K|≥64r/δ for a proposed fresh move. This is a concrete structural assumption on eligible witnesses, not a hypothesis that a gain-preserving window is given.

Use [RunningBudget](RunningBudget.md) for the old moves and §1 for fresh moves. A fresh step has g≥δ/12, cost c≤log(32r/δ)=O(log S), and child rank at most one after recoding. Choose one positive price θ sufficiently small of order δ/log S so that all fresh moves give g−θc≥δ/24 and all moderate old moves give at least a fixed constant times δ; thin old jumps have c<4ΔU with the usual potential U. All new cardinalities are at most the old in these moves, so U≤S over the whole history. The total log-size loss is O(S^(a+1)log S), with constants depending on a,b and the bounds in the hypothesis.

If log|K0| exceeds that total plus 2S+d0 log2+O(log S), no step runs out of the size regime; the logarithmic slack in the O(log S) term covers the 64r/δ threshold. There is always another move, each scoring ≳δ, contradicting U≤S. Thus conditional on this run/old-witness availability, every AP-free input in the class obeys

    log|K0| ≤ O(S^(a+1) log S + d0).

For a<5 and bounded d0 this is a stronger **conditional** budget than the S^6 log S scale. It does not show that the hypothesis holds on unrestricted inputs, where available δ or compatible runs could be far worse. The theorem is intentionally stated for the actual reachable carriers so that applying it to a subclass requires checking closure there, not merely checking the root.

## 2. A tail-to-coset theorem: prove an entire iteration under a spectral hypothesis

Let A be a nonempty 3-AP-free subset of an odd cyclic group of size N, with density α. Assume that for every positive-density coset reached in this argument, of odd size M and density a, whenever M≥4/a² there is a divisor q of M, q≤Q, such that the indicator f on the reanchored group satisfies the normalized bound

    sum_{characters of order not dividing q} |fhat|^4 ≤ a^5/64.       (T)

One may demand (T) on all cosets to avoid any dependence on selection. Then

    N < (4/α²) Q^ceil(5/α).

To see this, the ordered triple density is a/M, while the zero Fourier term is a³. The tail triads have magnitude at most sqrt(a sum_tail |fhat|^4) ≤a³/8 by Cauchy–Schwarz and invertible doubling. Since a/M≤a³/4, the low nonzero triads have magnitude at least 5a³/8. Parseval therefore supplies a nonzero coefficient of magnitude ≥a²/2 whose character order divides q. For an order m≤Q character, partition into its equal fibers and write a_j for their densities. The coefficient is at most E_j|a_j−a|≤2(max a_j−a). Some exact coset has density ≥a+a²/4 and size at least M/Q. It remains in the same class of odd cyclic cosets. Each move decreases reciprocal density by at least 1/(4+a)≥1/5. Under N≥(4/α²)Q^ceil(5/α) the guard persists for enough steps to exhaust this reciprocal, a contradiction.

For fixed Q this recovers a conditional O(log Q/log N) density bound (when Q≥2; the trivial Q=1 case is already excluded at the guard). Condition (T) is a testable fourth-moment tail on successive cosets, not a statement that all Fourier weight or all large witnesses lie there. Measuring it only at the starting group is insufficient for the reassembly.

## 3. The opposite regime: a quotient with many triples forces genuinely fresh spectrum

For any finite abelian group G of odd order let π:G→G/H be a quotient. Put f=E(1_A|π) and g=1_A−f. The Fourier supports are disjoint: f is on H^perp, g off it. Since doubling preserves this distinction, the three-term count splits **exactly**:

    Λ(1_A)=Λ(f)+Λ(g).

If A is free, α/|G| is its ordered triple density. Thus any projected floor Λ(f)≥c α³ with |G|≥2/(cα²) forces

    max_{χ outside H^perp}|1_A hat(χ)| ≥ cα²/2,
    sum_{χ outside H^perp}|1_A hat(χ)|^4 ≥ c²α^5/4.

Indeed |Λ(g)|≥cα³/2, while Parseval gives E g²≤α; use respectively its largest coefficient or Cauchy–Schwarz on the fourth-power sum. A concrete condition forcing the floor is f≥λα everywhere on the quotient, giving c=λ³. This shows that a near-uniform projected input cannot at the same time have arbitrarily little fourth-moment tail outside the corresponding annihilator.

There is an exact cost for a related density increment. Let m be the order of χ restricted to H. For each offset partition χ-phase into m equal half-open sectors. Each sector retains exactly 1/m of every quotient fiber. Thus the baseline f mass per sector is α/m (normalized on G). For uniform offset over one sector width, replacing the phase by its sector midpoint sends the χ test to sinc(π/m) times the original character in expectation. By the triangle inequality some offset therefore has Σ_sector |E_G[g 1_sector]|≥sinc(π/m)|1_A hat(χ)|. The signed scores have sum zero, so one sector gives a density gain at least sinc(π/m)|1_A hat(χ)|/2, at log size cost log m. Phases are well defined through the circle; choices on boundaries have zero offset measure. In a direct splitting where χ is trivial on the complementary subgroup, this sector is an exact coset of the kernel on the H factor, with the old quotient still available. Without splitting it is a skew transversal slice, so later closure must be proved or not claimed.

## The remaining task

These three branches answer different questions: §1 pays for one fresh move and gives one conditional competitive reassembly; §2 proves a complete weaker-rate iteration under a low-conductor tail; §3 proves production of a genuinely fresh mode under a quotient floor, but not that its order/geometry is always cheap. No general theorem forces these hypotheses to cover all dense AP-free sets.


## 4. Reassembly can charge actual midpoint classes, not the nominal rank

For an odd cyclic convex phase carrier, group points by the modular-midpoint signatures of [LongBlocks](LongBlocks.md). Write n_σ for class sizes and κ=|K|²/Σ n_σ². The midpoint count is at least |K|²/κ; this is the original same-signature proof with the exact collision sum rather than Cauchy–Schwarz's worst-case 2^d. It yields the witness guard log(|K|α²/κ).

Suppose a child retaining ambient fraction p retains at least ηp of every old class, for 0<η≤1. Suppose appending an extra phase/signature bit has minority fraction ≤ε<1/2 within each retained class. A split of size n into a majority and minority has sum of squared sizes ≥(1−2ε)n², so κ_child≤κ/[η²(1−2ε)]. If the child takes Q fraction q, its new guard minus the old is at least

    2 log q − log p + 2 log η + log(1−2ε).

In particular a bit determined on each retained old class causes no *additional splitting* penalty. One concrete way this can happen for a mode that is an integer combination of old generators (even outside a screened bandwidth) is when its lift carry has one parity across the chosen child: writing u_λ=Σc_i u_i−m(x), the new signature equals the corresponding old linear combination plus m(x) modulo 2, because N is odd. This changes the next-witness cost, **not** the number of phase radii to shrink or the running volume debt. The class-retention and minority hypotheses are explicit finite tests and are not automatic consequences of density gain.


## 5. Nonvacuous examples and a return from non-axis-aligned cuts

**A split quotient example.** In G=F_3×F_3×F_3^d, take A={(x,x²,t):t∈{0,1}^d}, with the first coordinate as the old quotient. The quadratic second difference forces any progression's x-step to vanish; then its other steps vanish as well, since each two-digit factor avoids nonconstant triples. Every old fiber has density α=(1/3)(2/3)^d, so Λ(f)=α³ and the diagonal relative to α³ is (3/4)^d≤1/2 for d≥3. A fresh t-coordinate fiber gives a factor 3/2 in density while retaining the splitting. This shows that the projection hypothesis is compatible with AP avoidance above the stated size threshold in a structured finite-group family. It is not a claim about ordinary integer intervals.

**Weighted erosion on an arbitrary old slab intersection.** For any convex phase polytope C in fixed lifts, use W with old widths uℓ_i (ℓ_i the actual coordinate ranges) and new witness radius 1/12, then a symmetric regular dilation B of W between 1/2 and 1. As in BoundarySwitch, if Q(C\(C⊖(W+W)))≤δ/8, then positive smoothed mass away from C⊖B costs at most αβδ/8, so a translate z+B⊂C gains at least αδ/8. Binning the old lifted ranges and the new phase gives |B|/|C|≥(1/25)(u/5)^d. This is an explicit return to regular windows **after non-axis-aligned cuts**; no inherited positive majorant on the polytope is required for the singleton version.

A sufficient geometric check is as follows. For F old affine faces with normals n_a, define b_a=osc_C(n_a·u). Assume b_a≥τ Σ_i |n_ai|ℓ_i, and Q{n_a·u∈I}≤M(|I|/b_a+ε) for all intervals I. In the chosen lifts with no wrapping, movement by W+W has normal thickness at most 2u b_a/τ. Taking u≤τδ/(32FM) and ε≤δ/(16FM) yields total leakage ≤δ/8 by the union bound. This hypothesis fails, for example, on a very thin oblique slab in a unit square: its coordinate ranges may be large while the width in its oblique normal tends to zero.

## Verification

    lean -DwarningAsError=true research/142/ConditionalFreshMoves.lean
    python3 research/142/verify_conditional_fresh.py

The Lean file checks elementary padding and budget inequalities; the geometry, Fourier arguments and full conditional iterations are written proofs. The script checks 116 run-padding cases, 60 quotient identities with finite sector checks, and 3,844 exact parity-class comparisons. Numerical amplitudes are used only to choose conservative finite test inputs, not to certify the analytic proofs.


### A constant-price sector under a product mixing hypothesis

The saturated case of §3 extends to some nonsaturated products. Let C=X×S⊂K×H, μ=|C|/|K×H|, and define f(x)=|A_x|/|S| on X (zero elsewhere), F=f(x)1_S(y), g=1_A−F. The coefficients of g vanish on all characters trivial on H; the Fourier triangle inequality and Parseval give

    |Λ(1_A)−Λ_K(f)Λ_H(1_S)| ≤ 3 α μ ||g hat||∞,

where α is relative density in C. This follows by telescoping the three factors, since both 1_A and F have squared normalized L² norm ≤αμ. Therefore if the diagonal αμ/|G| is at most half the product floor, some fresh character has δ=|g hat(χ)|/μ≥Λ_K(f)Λ_H(1_S)/(6αμ²).

Let m be the order of its fine factor on H and l=floor(m/2)/m∈[1/3,1/2]. Assume every translated fine phase arc of length l has S-mass l±ε with ε≤δ/(64α). For a sliding arc of the full character, the signed mass of g conditional on C has mean zero, and its first angular Fourier coefficient has modulus δ sin(πl)/π. A real mean-zero function has maximum at least the modulus of any nonconstant coefficient (subtract it from its maximum and use the triangle inequality). Hence some arc has signed mass >δ/8. Replacing g by 1_A−α1_C costs at most 2αε by the zero mean over X of f−α and the arc-mass hypothesis. Because δ≤2α, the retained mass lies between 1/3−1/32 and 1/2+1/32. It follows that the child retains >1/4 of C and its density rises by at least δ/8. This proves a constant-price fresh move under a finite mixing test even when the full fine factor is not filled. It does not automatically make the child a product, so it is not an iteration theorem.

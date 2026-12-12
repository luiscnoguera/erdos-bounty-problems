# Erdős #142: compress a heavy face without freezing its phases

**Status: partial, U3-B/V/C.** This continues [BoundarySwitch](BoundarySwitch.md). The remaining input there was a shifted phase box whose *ambient* law has a large boundary band, with too many exact phase values for inexpensive fiber selection. This note separates that case into an old-coordinate gain, concentration into one short interval, and a test for whether a genuinely independent coordinate would have prevented the heavy band. These are finite geometric/measure-theoretic statements, not stronger bounds for r₃(N). For the regular-Bohr background see [Sanders](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n1-p20-p.pdf).

## 1. A heavy boundary gives gain or compression

Let K be the current box in fixed old phase lifts and let I=[a,b] be one of its coordinate intervals, of length l≤1. Harmless half-open endpoint conventions are allowed. Let P,Q be uniform on K and A∩K, with α=|A∩K|/|K|>0. For 0<t<l/2 take W to be the union of the two end bands of width t, and suppose P(W)≥τ>0. Circle distance to either endpoint gives the same union within I: if one endpoint is close only across the wrap, the point is within t of the other endpoint along I. Use a deterministic convention when an endpoint is shared. Write g=log(α_child/α) and c=log(|K|/|child|). The following two-way rule uses no new coordinate and never freezes all exact phases individually. Fix 0<ε<1/4.

- **Depleted band.** If Q(W)≤(1−ε)P(W), keep the central interval. It is nonempty with positive P mass: otherwise P(W)=1 forces Q(W)=1. Abbreviate p=P(W), q=Q(W). Then
      α_child/α = (1−q)/(1−p) ≥ 1+ετ,
      Q(child) ≥ ετ,                    c ≤ g+log(1/(ετ)).
  The child is again a box in the same lifts. This gain does not require a Fourier witness from the band.
- **Occupied band.** Otherwise call an end band good if Q(band)≥(1−2ε)P(band). The union has Q mass > (1−ε)P(W); the bad bands contribute ≤(1−2ε)P(W). Consequently some good band has Q mass at least ετ/2. Keep it. It may lose a little density, but
      α_child/α ≥ 1−2ε,       Q(child)≥ετ/2,       c≤g+log(2/(ετ)).
  Its width in this coordinate is at most t instead of l, and it changes none of the other widths. It may still contain arbitrarily many exact labels. This is a **compression** move, not a promised density gain.

The common volume identity is c=g−log Q(child), from α_child/α=Q(child)/P(child). Thus these are costs on the same child and not independent choices of gain and retention.

### Why permit a small density loss?

Without slack, a rule that demands both no density loss and Q mass bounded below in terms of τ alone can fail among the two end bands. On (left,right,center) use P=(1/2−e,e,1/2), Q=(1/2−2e,2e,1/2), with rational 0<e<1/4. Both have total boundary mass 1/2. Only the right band has density at least α, and its Q mass 2e tends to zero. These rational distributions can be realized by finite counts with α=1/4. This example concerns that band-selection rule; it is not asserted that those counts come from an AP-free set.

### Cost across compression moves

On the j-th compression (j≥1), take ε_j=1/(16j²). If each heavy-band trigger is ≥τ (fixed), after any number of compressions their combined density multiplier is at least 1−2Σ ε_j≥3/4. This uses the elementary product lower bound and Σj⁻²≤2. After m compressions the excess log-volume cost over their actual gains is at most

    m log(32/τ) + 2 Σ_{j=1}^m log j.

The gains of an interleaved full branch telescope separately. This is useful if the number of compressions is controlled. The formula does not show that m is small: a narrow band can be followed by another narrow band at the next scale.

## 2. Diagnose the boundary by a free subgroup direction

Let H be the common kernel of every old coordinate **other than** the one under test, and let m be the size of the tested character's image on H. The other constraints are constant on each H-coset. In each selected coset the tested phase is a uniform translated grid of m equally spaced values, each of multiplicity |H|/m. An arc of length l contains at least ml−1 grid values, and each end interval of length t contains at most mt+1. Summing over all the cosets, for ml>1 we obtain the exact finite bound

    P(W) ≤ (2mt+2)/(ml−1).

This covers rank one (H is the whole ambient group) and any direction with a sufficiently fine grid even after freezing the other modes. In particular if t≤τl/8 and ml≥1+8/τ, then the right side is strictly below τ. So a heavy boundary at such a narrow scale **certifies a lack of independent resolution**: the other constraints have reduced the free grid to effective width ml below the displayed threshold. This does not bound the total number of phases on K, since distinct H-cosets can have different offsets. In rank one, the latter caveat disappears: if the effective grid is small, there are at most ml+1 labels altogether and the finite fiber repair of BoundarySwitch applies; if the grid is large the narrow band is not heavy.

For numerical diagnostics, one can also compute the exact multiplicity function of the tested phase by the fiber formula in [U3Reformulations](U3Reformulations.md), rather than replacing it by a single free-grid bound. A small conditional concentration estimate on that function suffices for a cheap boundary, even if the worst possible coset estimate above is poor.

## 3. Tight coordinate ranges and many phases do not settle the case

Take integers M≥5, L large, 0<b<L/4 and N=ML. Select coordinates 1 and M. Use the old phase intervals [0,(L+b)/N] and [0,b/L], respectively, using ordinary fractional lifts. The exact box is

    K = {0,...,b} union {L,...,L+b}.

Both coordinate ranges are already tight, and the first phase takes 2(b+1) distinct values. Yet its two boundary bands of width b/N contain all of K, and (b/N)/l=b/(L+b) can tend to zero while b tends to infinity. Here the free grid for coordinate 1, after fixing coordinate M, has m=M and ml=1+b/L. This matches the low-independent-resolution diagnosis, and disproves the inference that tight lifts plus abundant phase labels imply small boundary mass.

The compression rule handles this particular carrier cheaply. Choose an integer 3-AP-free digit set D⊂[0,b] (e.g. base-four digits 0/1 up to the scale b), and take A=D union (L+D). It is 3-AP-free in the odd modulus instance: the cluster indices 0,1 must match by the equation x+z−2y=0 and L>2b, then D rules out a nontrivial solution. The interval also embeds without wrap since 2(L+b)<N. Each end band retains half of K and exactly the old density while shortening the first coordinate by the ratio b/(L+b). No arithmetic property of a general correlated carrier is inferred from this example.

## 4. Decomposition for the next proof round

| Piece | Working tests and remaining bridge |
|---|---|
| Heavy ambient band | Compare Q with P (depleted vs occupied), not with its width alone. Both choices now have a verified retained-mass account. |
| Effective phase resolution | Test the free grid m after freezing the other coordinates, the actual weighted phase histogram, or a different basis of old directions. A large raw number of labels is not a substitute for any of those. |
| Geometry after compression | Intersecting a single old interval preserves convex lifts exactly. To switch to the fresh-window route, rerun its leakage test on that child. The proof does not presume a cheap new reference. |
| Number and price of repeated compressions | Use summable density slack, and count genuine reductions of occupied width or covering entropy. Width alone bounds the count only at the microscopic label scale; that may still be far too large for a competitive bound. A new intrinsic-scale potential or a bound on repeated correlations is the missing lemma. |

The earlier block “heavy ambient boundary with many labels” therefore has an unconditional finite fallback that makes identifiable geometric progress. It does not yet have a competitive multi-stage bound. [MacroCompression](MacroCompression.md) groups the moves into a single priced selection and isolates the scale-floor obstruction. No asymptotic improvement is claimed.

Verification:

    lean -DwarningAsError=true research/142/FaceCompression.lean
    python3 research/142/verify_face_compression.py

Lean 4.19 compiled three auxiliary accounting lemmas without sorryAx. The script checked 42,532 exact switching instances, 328 finite free-grid configurations and four exact two-cluster constructions. The general switching and grid arguments are proved above in writing.

# Erdős #142: screen old bandwidth with one running budget

**Status: Partial, U3-W/C → U4.** This combines [one-coordinate cuts](RankFreeFaces.md), [volume-floor jumps](VolumePlateau.md), and the topology-inspired proof rule “charge the gluing, not each proof in isolation”. It replaces repeated plateau searches by a one-step decision with a single potential across stages. It also extends screening from isolated old harmonics to the full support of a bounded old spectral majorant. No new unconditional asymptotic bound is claimed.

## 1. A mixed old frequency still admits a rank-free cut

Use a convex phase carrier K in fixed real lifts u_i(x), i=1,...,d, in a cyclic group. P,Q are uniform on K and A∩K. Suppose λ=Σ c_iη_i has b_λ=|E_Qχ_λ−E_Pχ_λ|≥δ, with 0<δ≤2, and the actual real functional v(x)=Σ c_i u_i(x) has oscillation at most W on K. Partition its range into at most R=max(1,ceil(4πW/δ)) intervals of width at most δ/(4π). Each child is a convex slab cut in the old lift, possibly not an axis-parallel box. Approximate exp(2πiv) by the value at the interval midpoint. The two expectations change by at most δ/4 each, so the sum of positive discrepancies in interval masses is at least δ/4. Cells where q<(1+δ/8)p contribute positive discrepancy at most δ/8 in total. Some other cell has Q-mass a≥s=δ/(8R), log-density gain g≥g0=log(1+δ/8), and log-volume loss c satisfying

    c = g−log a ≤ g+log(1/s).

No new generator is needed. Half-open slabs remain convex, so the existing midpoint parity argument applies in the original real lifts. This generalization does not promise an axis-aligned Bohr majorant on the child.

In particular consider [the standard positive majorant](RelativeSpectrum.md#1-a-majorant-with-only-old-frequencies) on a centered old box with radii r_i. Its Fourier support lies in |c_i|<floor(1/(2r_i)). Consequently every mode of that support has a representation with actual oscillation at most Σ 2r_i|c_i|≤d, **independently of the individual tiny radii**. For other bandwidths the honest price is Σ 2r_i times the respective coefficient bound (possibly improved by actual cancellations). The result avoids charging 1/r_i to the bin count just because the frequency representation has coefficients of that size.

## 2. Local stop test, not a new plateau search

Fix δ,R, put s=δ/(8R), h=s², g0=log(1+δ/8), η=g0/4, and choose

    0<θ≤min(1/4, g0/(4 log(1/s))).

On the current carrier test whether **one** convex slab cut from the screened list has P mass p≥h and score increment g−θc≥η, where c=−log p. Accept such a cut if it exists. If none exists, there are two possibilities.

- All screened frequencies have centered amplitude <δ. This is a genuine stop certificate for that list, not a claim that there is no ambient Fourier witness.
- Some screened mode passes the threshold. Take its cell from §1. If p≥s² then its increment is at least (1−θ)g0−θlog(1/s)≥g0/2>η, contradicting the test. Thus p<s². Since a≥s, one has g>log(1/s) and c<2g: the thin jump strictly improves the same-rank witness guard H=log|K|−d log 2+2log α. Its score increment is >g/2.

The slab comparison can be evaluated by sorting values of the real functional and using prefix counts; interval position changes only at attained labels. This is a one-stage finite test, not a polynomial-time claim in the number of frequencies. The previous full cardinality plateau [VolumePlateau](VolumePlateau.md) also controls arbitrary strip masses at the selected box; the present rule only certifies the advertised list of moves and does not assert that stronger stability.

### What “fresh” now means

Suppose the selected box/convex carrier still meets the no-AP witness size guard and yields an ambient mode of amplitude ≥δ. Suppose also that every mode in a chosen majorant's actual Fourier support is in the screened list. A stop certificate then puts that witness **outside** the support, making it a relatively dissociated singleton (include both signs in the symmetric support). This is stronger than merely ruling out old axis harmonics. It does not manufacture a whole dissociated batch or guarantee a low-penalty new majorant after a cut. On a shifted or nonrectangular carrier one must separately exhibit the support and its oscillation bounds; no axis-box majorant is automatically inherited.

## 3. One budget across all old phases, even when fresh steps intervene

Take a single initial carrier with density α0 and size N0, and keep all later sizes ≤N0 (e.g. start with the whole finite ambient group). Define

    U(K) = log(α_K/α0) + θ log(|K|/N0) ≤ S:=log(1/α0).

A moderate accepted cut adds at least η to U and spends c≤2log(1/s). A thin jump adds >g/2 to U and spends c<2g. The U-increments of these two move types are positive. At other moves, e.g. fresh windows or geometry repairs, let D be the sum of the negative parts of their actual U increments. Telescoping, **over the whole finite history**, gives

    number of moderate cuts ≤ (S+D)/η,
    their total log-volume loss ≤ 2 log(1/s)(S+D)/η,
    total log-volume loss in thin jumps ≤ 4(S+D).

The guard loss in every moderate cut is bounded by its cost; thin jumps improve it individually. No full plateau budget is paid again on entering a new old-mode phase. If parameters change, a nonincreasing θ can be updated without a negative score jump, because log(|K|/N0)≤0. With different s,η one sums the actual charged increments, rather than assuming a uniform step count for free.

This isolates a precise open branch: design fresh moves with controlled total D and controlled rank, and force useful witness levels δ through the whole chain. The existing weak single-mode amplitude and repeated geometric shrink do not meet the [published benchmark](https://arxiv.org/html/2603.27045v3#S4.SSx2). Reassembly requires a successful terminal AP test and size guard at all intended stages; exhausting the budget is not a contradiction.

Verification:

    lean -DwarningAsError=true research/142/RunningBudget.lean
    python3 research/142/verify_topology_transfer.py

Five Lean 4.19 auxiliary statements compiled without sorryAx, including the finite swap arithmetic. The exact finite suite checked 85,285 equal-count collisions, 2,036 midpoint closures, 10,260 mixed-lift bounds, and 27 finite prefix repairs. The general Fourier, compatibility, and threshold arguments are written proofs.

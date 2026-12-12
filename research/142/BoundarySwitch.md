# Erdős #142: a switch between old-axis cuts and fresh windows

**Status: partial (U3-B → U3-W/C).** [RankFreeFaces](RankFreeFaces.md) turns excess boundary concentration into a same-rank cut, while [RegularChild](RegularChild.md) constructs a fresh translated window under geometric/spectral hypotheses. We connect them for a *shifted* phase box, using the positive part of a smoothed centered signal. This removes the factor α from the needed boundary-probability tolerance on the single-witness route and avoids a new majorant at that step. Fourier density increments and Bohr smoothing themselves are classical; see [Bloom–Sisask](https://www.diva-portal.org/smash/get/diva2%3A1327898/FULLTEXT01.pdf). We do not claim a competitive iteration or a new bound for r₃(N).

## 1. Exact switch variables

Work in G=Z/N. Let K be a box of d≥1 existing angular coordinates, each written on an interval I_i of length l_i≤1 in a chosen real lift; the intervals need not be centered at a common group element. Let P,Q be uniform on K and A∩K, β=|K|/N and α=|A∩K|/|K|>0. Suppose a centered witness at λ has |E_Qχ_λ−E_Pχ_λ|≥δ>0.

Choose h_i with 0<h_i<l_i/4, and set E_i to the circular bands of width 2h_i around the old faces in coordinate i. Write q=Q(union_i E_i). Define the inner box I by insetting each face by h_i. A symmetric noise window B will obey ||η_i b/N||≤h_i on the old coordinates and ||λ b/N||≤1/12. If z lies in I, then z+B⊆K. If x∈K is outside every E_i, then x+B⊆I. These inclusions use the fixed lifts and the margins; near wrap points the test uses circular distance, which only enlarges the discarded sets. One may take a regular dilation of B between 1/2 and 1 as in RegularChild.

## 2. Small A-weighted leakage: add at most one mode and recover regular geometry

Use normalized ambient expectation, put f=1_(A∩K)−α1_K, and put F=f*μ_B with the uniform noise probability. This centered convolution has mean zero and |Fhat(λ)|≥αβδ/2. Hence E F_+≥αβδ/4.

The useful sharper inequality is pointwise F_+≤1_(A∩K)*μ_B. Therefore

    E[ F_+ 1_(I^c) ] ≤ αβ · Q_B(I^c) ≤ αβ q,
    where Q_B=Q*μ_B.

If q≤δ/8, some z∈I has F(z)≥αδ/8, since I is contained in K. Thus z+B⊆K and its relative density is at least α(1+δ/8). It is a translate of a symmetric regular window in at most d+1 modes, so it returns to the regular geometry after a run of shifted, rank-free cuts. The old single-mode estimate in RegularChild bounded the ambient boundary cost directly; here the tolerance is δ/8 for the conditional probability Q, not a boundary-volume constraint of order αδ.

The volume certificate is explicit. In coordinate i partition I_i into at most 1+2l_i/h_i bins of diameter ≤h_i/2. Partition the fresh angular circle into at most 25 bins of diameter ≤1/24. Each joint nonempty cell injects, by subtraction of a representative, into the half-sized pre-regularization symmetric window, and hence into B. Therefore

    |B|/|K| ≥ 1 / [25 product_i (1+2l_i/h_i)].

One can replace the product by the actual number of occupied joint bins. These bounds apply regardless of dependencies between the phases.

## 3. Large A-weighted leakage: reuse a face, unless the ambient geometry explains it

If q>δ/8 then, by a union bound, some i has Q(E_i)>δ/(8d). For each i let W_i(t_i) be the circular bands of width t_i around the same faces, with 2h_i≤t_i≤1/2 and 2h_i≤1/4. Assume the following *ambient separation* tests hold:

    P(W_i(t_i)) ≤ δ/(192d),    24(2h_i/t_i)^2 ≤ δ/(32d).

For a flagged face, the positive Fejér bound from U3Reformulations gives an unexplained excess greater than δ/(16d), and hence an old harmonic jη_i with b≥δ/(96d) and 0<|j|<1/(4h_i). Applying [RankFreeFaces](RankFreeFaces.md) changes only coordinate i. Using that lower bound as the certified amplitude, the log gain is at least log(1+δ/(768d)). Its actual volume price satisfies c≤g+log(8R/δ_old) with R≤1+4π|j|l_i/δ_old and δ_old=δ/(96d).

Together, Sections 2 and 3 give a quantitative **switch under ambient separation**, without requiring a low-penalty old majorant:
- small Q leakage → translate a regular window and add at most one direction;
- large Q leakage with a small wide ambient band → make a profitable old-coordinate cut without adding one;
- a large wide ambient band → the switch is not certified; record an ambient geometry problem, not a missing Fourier witness.

## 4. The remaining pieces, with alternative tests

**Erosion / leakage.** (i) Check the exact probability Q_B(I^c), which suffices in place of q in Section 2. (ii) Check the union q, which avoids evaluating a convolution. (iii) Use the cheaper coordinate-wise union bound when correlations cannot be computed. (iv) Carry only leaked positive mass E[ F_+ 1_(I^c) ]; this is sufficient even when most leaked Q mass cancels against the parent. These tests are ordered relaxations or alternative certificates, not equivalent in general.

**Ambient geometry.** (i) Use the actual finite histogram of each old phase to search for widths satisfying the two inequalities. (ii) When a coordinate has a large atom, isolate its fiber and account for the exact loss, rather than treating it as a thin continuous band. A fiber can give a gain only if Q puts more mass there than P; a large common atom alone gives no gain. (iii) Replace a product of nominal width costs by occupied-bin counting; when available, a genuine better carrier representation can remove redundant tests. (iv) Test moving faces at fixed rank, but account for A-weighted loss rather than only ambient volume. No unconditional cheap choice of widths is proved.

**Signal conversion.** (i) One witness outside the old accessible relations uses the fresh-window test. (ii) A cheap old harmonic skips smoothing and uses RankFreeFaces directly. (iii) A positive boundary excess yields a certified no-new-rank witness, with the explicit deterioration δ/d. (iv) For high-dimensional boundaries, a useful open replacement for the union bound is a low-Fourier-norm majorant of the *union* of the bands; prove that its nonconstant Fourier support is cheap before claiming it gives a better rank-free witness.

**Accumulation.** (i) Old-axis costs charge the actual logarithmic gain once across a chain. (ii) New-window costs can be charged to the retained volume or occupied cells. (iii) At each prefix maintain the finite witness-size guard log|K|−d log 2−2 log(1/α) from U3Reformulations. (iv) A successful terminal must force a progression or another exact contradiction. Running out of window size is a failed proof route, not such a terminal. This note does not control the number or width of future fresh moves.

### Obstruction to the universal ambient-separation shortcut

Let G=Z/p×Z/q with distinct odd primes, so it is cyclic. Use one old coordinate x/p, and let K be its interval [0,1/p] with the other coordinate unconstrained. There are exactly two indexed fibers, both on faces; hence P(W(t))=1 for every t>0. Let A={0}×S, where S is cyclically 3-AP-free of size much larger than sqrt(q), obtained for example from base-three 0/1 digits fitted into a half-interval. The first-coordinate witness of A relative to K is nonzero, and α²|K|=|S|²/(2q) can be arbitrarily large as q grows. So the ambient-separation tests are not a consequence of the usual witness-size guard. This example does not rule out a productive move: splitting the two atomic fibers solves this particular geometry. It identifies a role for atom-aware or intrinsic coordinate reparametrization rather than stronger smooth estimates on fixed faces.

### A finite repair when an ambient coordinate has small phase support

Suppose the problematic old coordinate takes at most M values on K. For any 0<ε<1, split K into those exact phase fibers. Let p_v,q_v be their P,Q masses. Fibers with q_v<(1−ε)p_v carry Q mass at most 1−ε in total. Thus one fiber with q_v≥(1−ε)p_v has q_v≥ε/M. On this fiber, with actual log gain g and volume loss c,

    g≥log(1−ε),       c=g−log q_v≤g+log(M/ε).

This allows a small controlled density loss, not necessarily an increment. A nonempty fiber is a coset of the kernel of that character intersected with the other old constraints. Translate the coset to its subgroup, restrict the other characters, and drop the now-constant coordinate. Modular progressions in the subgroup lift to progressions in the original group, and the actual cardinality is unchanged by that translation. Keep track of both the smaller subgroup ambient size and the surviving carrier volume. The same proof applies to joint fibers of several problematic coordinates if their joint phase image on K has at most M realized labels. Thus small-support ambient atoms really can be removed at finite price; a large observed support or a large accumulated fiber price remains an obstruction to a competitive iteration.

**Next precise target:** for each costly ambient face, either replace its coordinate by an intrinsic discrete/fiber constraint with an explicit volume and density account, or produce widths that satisfy the ambient tests at tolerable cost. That is the first missing bridge in this switch. [Follow-up](FaceCompression.md): a heavy boundary yields a same-coordinate gain or a priced width compression, and a free-subgroup diagnostic separates some intrinsic cases. A competitive total price remains open. No asymptotic bound improves here.

Verification:

    lean -DwarningAsError=true research/142/BoundarySwitch.lean
    python3 research/142/verify_boundary_switch.py

Lean 4.19 compiles three auxiliary statements without sorryAx. The script verifies 168 finite smoothing examples (all failing the corresponding old ambient-size test), a heavy-face and an independent fresh-mode case, and 6,480 exact fiber probability vectors. Fourier evaluations in the script are numerical; the general inequality and reconstruction are written proofs.

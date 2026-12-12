# Erdős #142: volume plateaus, guard-neutral jumps, and outward padding

**Status: Partial.** These are the main positive transfers from [52 deep reformulation attempts](DeepReformulations.md) after [MacroCompression](MacroCompression.md). None gives a new general extremal bound.

## 1. Plateau by actual cardinality

In a finite phase box K0 of relative A-density α0>0 let P0,Q0 be uniform on K0,A∩K0; write L=log(1/α0). For a nested box C of positive A mass let p_C=P0(C), and maximize score(C)=log(α_C/α0)+θ log p_C over p_C≥r, with 0<θ<1. The optimal value M(r) is in [0,L], since the parent gives zero and α_C≤1. Finite traces of the allowable boxes suffice for maximization.

For 0<u<1 and η>0 set J=ceil(L/η)+1. Among floors 1,u,...,u^J some adjacent pair has M(u^(j+1))−M(u^j)≤η. Choose an optimizer K* at u^j. Its density is at least α0 and the logarithmic loss in size is at most (J−1)log(1/u). For every nested box D with P*(D)≥u,

    Q*(D) ≤ exp(η) P*(D)^(1−θ),                         (1)

where the starred probabilities are conditioned on K*. Indeed p_D≥u^(j+1), and the score difference is log Q*(D)−(1−θ)log P*(D). This needs monotonicity of optimal values, not nesting of optimizers. It uses no microscopic phase floor.

For an interval strip in one coordinate below the threshold u, enlarge it inside the parent until reaching u, adding one phase fiber at a time. The overshoot is at most the largest exact-fiber mass a_i in that coordinate. Thus Q*(D)≤exp(η) min(1,u+a_i)^(1−θ) in this case. Consequently if all 2d ambient face-strip probabilities and all u+a_i are ≤v, the Q boundary probability is ≤2d exp(η) v^(1−θ), which feeds the fresh window test of [BoundarySwitch](BoundarySwitch.md) if this is ≤δ/8. The bound transfers *small* ambient shells; it does not make heavy shells or atoms small.

## 2. A below-floor cell can pay its own way

Suppose an old harmonic of amplitude δ has a rank-free quantization with at most R bins. [RankFreeFaces](RankFreeFaces.md) yields a child of actual log gain g≥g0=log(1+δ/8), Q* mass a≥s=δ/(8R) and volume loss c≤g+log(1/s). Choose η=g0/4 and 0<θ≤min(1/4,g0/[4 log(1/s)]). Apply §1 with relative floor u=s².

- If P*(D)≥s², (1) gives g≤η+θc, so (1−θ)g≤η+θlog(1/s). The left side is ≥3g0/4 and the right side ≤g0/2. Hence this intermediate case cannot occur.
- If P*(D)<s², then g=log(a/P*(D))>log(1/s) and 2g−c=log(a²/P*(D))>0. This same-rank jump increases the witness-size guard H=log|K|−d log 2−2 log(1/α). The step pays its own loss in that guard, though its actual cardinality decreases.

Thus at the plateau either the tested cheap old harmonics are absent, or one gives a guard-improving large jump. The plateau itself costs at most 2 ceil(L/η)log(1/s); that initial cost remains. Absence of a cheap old harmonic does not prove relative dissociation of the surviving spectrum. To guarantee that the plateau box still admits a witness one must track its guard independently (at worst the preliminary selection can consume its log-size cost).

A related safe optimization restricts candidates to H≥H_min. Within that scope comparison still works. A guard-rejected strip of ambient mass p automatically has Q mass <exp(−(H(K)−H_min)/2)√p by the exact guard change. If a separate angular bonus W is included and θ≥1/2, nonnegative score vs the parent gives H_new≥H_old−2W; this reserve is not free for the smaller θ used in the harmonic screen.

## 3. Alternative to compressing inward: cheap outward padding

Let K be a lifted box and let A∩K have density α and a centered Fourier witness of amplitude δ>0. Choose symmetric B with old phase widths at most h_i and witnessing angular width 1/12, regularizing as in [RegularChild](RegularChild.md) if desired. Suppose K^+ pads each old face outward by at least 2h_i without wrap and p=|K^+\K|/|K|≤δ/8. Write β=|K|/N and

    F=(1_(A∩K)−α1_K)*μ_B.

Then E F_+≥αβδ/4 from the preserved Fourier mode and mean zero. The support is in K+B, itself contained in I={z:z+B⊆K^+}. Subtract G=α1_(K^+\K)*μ_B, whose integral is αβp. The inequality (F−G)_+≥F_+−G yields

    E[1_I (F−G)_+]≥αβδ/8.

Some z in I therefore has F(z)−G(z)≥αδ/[8(1+p)], since |I|≤|K^+|. On I this difference is precisely |(A∩K)∩(z+B)|/|B|−α. Hence density increases in a regular translated window **using only the old A points**, even if the carrier moves outside K. The A-input can remain nested; the carriers need not, so a proof requiring nested carriers must adjust its accounting. This transfer neither recomputes the old witness nor needs a boundary estimate under Q.

Cheap padding may be impossible at even one new grid level: a CRT parent consisting of a single exact phase fiber can gain another equal-size fiber in either outward direction, costing ≥1. Padding below the grid spacing is possible but freezes that phase; use an explicit fiber repair rather than claiming a useful free width. For centered regular boxes with wrap slack cheap outward dilation follows from the standard regularity bound for small u; arbitrary shifted parents need not have that bound.

For a batch giving D(Q_B||P_B)≥T, use Q_B/P_B≤1/α and D≤(L+1)TV(Q_B,P_B), where L=log(1/α). Indeed for ratio r in [1,e^L], r log r/(r−1) increases and is at most L/(1−e^(−L))≤L+1, while terms at r≤1 only decrease KL. Then E F_+≥αβ T/(L+1), and padding p≤T/[2(L+1)] gives the corresponding relative gain T/[2(L+1)(1+p)] by the same argument. This variant still requires the original batch and its reference.

**Next dependency:** retain a guard-valid carrier while forcing inexpensive padding or a genuinely fresh usable witness after old-mode screening. Do not repeat the full plateau cost at every stage without an amortization theorem.

Verification:

    lean -DwarningAsError=true research/142/VolumePlateau.lean
    python3 research/142/verify_volume_plateau.py

Lean 4.19 compiled four auxiliary statements without sorryAx. The script passed 11,330 exact plateau comparisons, 5,345 below-floor checks, an exact nonnested-optimizer example, and 24 padding instances with numerical spectral estimates and exact counting. The general plateau and padding arguments are the written proofs above.

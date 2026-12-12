# Erdős #142: turn an overfull face into a rank-free density increment

**Status: partial, linking U3-W, U3-B, U3-V and U3-I.** This proves the first proposed bridge in [U3Reformulations](U3Reformulations.md) through a full repeatable step in the convex-lift class. The method uses the classical principle of gaining density from a Fourier coefficient; see [Roth's density-increment method and its exposition](https://ecroot.math.gatech.edu/noniterativeroth.pdf). The new bookkeeping here measures cost against the actual log gain on the same selected cell and narrows only one old coordinate. It is not a new upper bound for r_3.

## 1. Convert an old-axis harmonic to one profitable cell

Let K be a convex phase carrier for fixed integer frequencies η_1,...,η_d with chosen real lifts u_i(x) in fixed intervals of length at most one. A lifted phase means η_i x/N differs from u_i by an integer. Let P,Q be uniform on K and A∩K, and α=|A∩K|/|K|>0. Suppose some integer j≠0 on an old coordinate i has centered amplitude

    |E_Q exp(2πij u_i)−E_P exp(2πij u_i)| ≥ δ > 0.

Let l be the length of the occupied coordinate range (one may use any containing closed interval within the lift). Partition it into R=max(1,ceil(4π |j| l/δ)) intervals of length at most δ/(4π|j|), ignoring empty ones if desired. Call the cell probabilities p_v=P(cell v), q_v=Q(cell v). Replacing the exponential by its value at each interval midpoint makes an error ≤δ/4 under P and ≤δ/4 under Q; hence Σ|q_v−p_v|≥δ/2. The sum of positive differences is at least δ/4. On cells with q_v<(1+δ/8)p_v, positive differences contribute at most δ/8 in total. Thus cells with q_v≥(1+δ/8)p_v carry at least δ/8 of Q mass. Choose one of them with q_v≥δ/(8R).

Let K' be the selected cell and define the actual log-density gain g=log(α'/α), volume loss c=log(|K|/|K'|). The ratio α'/α=q_v/p_v gives

    g ≥ log(1+δ/8),        c = g − log q_v ≤ g + log(8R/δ).

The same cell therefore gives all three outputs: actual gain, quantitative retention linked to that gain, and the same convex-lift class. Only coordinate i is cut; all other constraints remain unchanged. No extra generator is introduced, and this does not require any positive majorant or geometric regularity of K. The old bandwidth j enters the number R, but not the rank. The price g is the **actual** log gain, not its lower guarantee; summing that price is what prevents repeated payment in log(1/α).

Convexity of the child means its original lifted region is intersected with a slab u_i in an interval. The midpoint parity argument of [LongBlocks](LongBlocks.md) applies in the same lifts and with the same parity classes; those classes require only that the arithmetic mean of two accepted lifts lies in the region, not that the shifted interval be centered at the phase of a group element. For instance for odd N, two endpoints in the same class yield an ordinary lifted average after choosing the unique parity of the modular lift. This ensures at least |K'|²/2^d modular ordered progressions in the carrier, including diagonals. No corresponding claim of low-penalty regular Bohr majorant for the child is being made.

**A cheap alternative when the harmonic barely oscillates.** Let F_Q,F_P be the coordinate distribution functions on the occupied interval. Integration by parts for a finite signed measure of total mass zero yields δ≤2π|j|l·sup|F_Q−F_P|. A prefix or its complement therefore gives Q−P≥δ/(2π|j|l) when l>0. It is another single-coordinate cut, with log gain at least log(1+δ/(2π|j|l)) and c−g≤log(2π|j|l/δ). This may be a better retention certificate when |j|l is small; the many-bin test has a gain independent of that product. If l=0 there is no nonzero centered amplitude.

## 2. A heavy face either has an ambient explanation or supplies that harmonic

On old angular coordinate i let E_h be the union of the circle bands of width h about the two face phases, and let F_t be the wider bands, 0<h≤t≤1/2 and h≤1/4. Assume a positive unexplained boundary gap

    ε = Q(E_h) − 6 P(F_t) − 24(h/t)^2 > 0.

Use the positive polynomial H=3V_m(u−r)+3V_m(u+r) with m=floor(1/(2h)), in the centered coordinates where the faces are ±r; arbitrary face positions can be used by shifting the two factors. Here V_m is the normalized squared Fejér sum in [RelativeSpectrum](RelativeSpectrum.md). This polynomial majorizes 1 on E_h, has maximum and Fourier coefficient l1-norm at most 6, and is at most 24(h/t)^2 off F_t. Subtracting the Q and P expectations cancels the constant coefficient, so there is 0<|j|<m with b_(jη_i)≥ε/6. There is no charge for a new direction.

Applying Section 1 to δ=ε/6 delivers an actual rank-free increment with

    g ≥ log(1+ε/48),
    c − g ≤ log(48R/ε),
    R ≤ 1 + 12π l/(h ε).

The last estimate uses |j|<1/(2h). If ε≤0, this route does not promise an increment: the boundary could be modest, or ambient mass could explain it. In particular, this is not a solution to bounding the joint leakage of all the other faces.

## 3. What really telescopes across consecutive cuts

In a sequence of certified rank-free cuts let S=log(1/α_initial). The true g's sum to at most S, since densities never exceed one. Section 1 therefore gives the actual volume account

    Σ c ≤ S + Σ log(8R_i/δ_i).

Unlike a bound obtained by replacing q_v/p_v by 1/α at every stage, this pays the initial log-density budget only once. Conditionally, if δ_i≥S^(−a) and R_i≤S^b along a sequence (fixed nonnegative a,b and S≥2, up to absolute constants), there are O(S^(a+1)) cuts and the log-volume loss is O(S+S^(a+1)log S). These statements concern **rank-free phases for which the hypotheses actually hold**: they do not show that every stage has an old-axis witness, or supply a terminal AP or a way to pay for transitions to fresh spectra.

The practical next interface is: certify at least one of (i) cheap rank-free gain via a face or existing harmonic, (ii) sufficiently small Q-weighted leakage for the regular translated-child route, or (iii) an affordable return from the resulting shifted convex carrier to the setting of the next fresh-spectrum test. The proof here closes the path from a positive boundary gap to a usable rank-free child, not the universal availability of one of these alternatives.

Verification:

    lean -DwarningAsError=true research/142/RankFreeFaces.lean
    python3 research/142/verify_rank_free_faces.py

Three Lean 4.19 auxiliary lemmas compiled without sorryAx. The script uses rational probabilities and numerical Fourier evaluations and checks 7,632 finite spectral cases plus a positive boundary-gap example. The general Fourier and cost inequalities are written proofs.

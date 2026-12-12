# Erdős #142 · U4 · Weighted midpoint-label threshold and endpoint-preserving compression

**Partial, k=3 only.** Continue ClosureSpan and MidpointSampling, with the actual midpoint adjacency G of A in the current convex K, M=|K|, Lambda>0, sigma=Lambda/M. The expanded graph permits the actual singleton-exposure macros; any selected positive carrier is realizable by deleting its complement, retaining all old lifts. All price calculations are at completed macro endpoints. No bound on elementary cut count or intermediate reciprocal debt, and no fixed-heavy-label claim, is made. No external Roth estimate is used.

The preceding local-deletion barrier concerns full midpoint closures. Instead of deleting endpoints and retaining every surviving midpoint, we keep a chosen endpoint set and optimize which midpoint labels to retain. This gives an exact finite optimization for a fixed vector, a first-step dichotomy at ordinary maximal cliques, and a much stronger compression of the ternary clique.

## 1. Fixed-vector exact selector

Fix a nonempty B subset A and a nonzero nonnegative vector v supported on B, extended by zero to A. For each actual midpoint label m of a distinct pair in B, define the weighted matching contribution

    c_m(v) = [sum_(x,z in B, x!=z, (x+z)/2=m) v_x v_z]/||v||².

The sum is over ordered pairs. Each label induces a matching, so 0<=c_m<=1 by 2xy<=x²+y²; summing c_m is the Rayleigh quotient of the graph on the full closure of B. Let U>=Lambda be a certified upper bound and L>0 the fixed spectral price.

For any subset J of actual labels, the actual carrier I=B union J is a subset of K with I intersect A=B by AP-freeness. Its midpoint graph consists of exactly the retained matching matrices restricted to B. Thus p=(|B|+|J|)/M, its Rayleigh lower bound is R_J=sum_(m in J)c_m, and s=R_J/U is a certified spectral retention fraction. In particular 0<=s<=Lambda_I/Lambda<=1. The rational sufficient self-financing condition

    (U/M)(1-s) < L(s-p)

is exactly

    X(J,v) := sum_(m in J) [(1+LM/U)c_m(v)-L] - U-L|B| > 0.   (1)

The score is separable in midpoint labels. Its exact maximum for a fixed v is

    X*(v) = sum_m ((1+LM/U)c_m(v)-L)_+ - U-L|B|,          (2)

attained by retaining every strictly positive-credit label and no strictly negative-credit label. Zero-credit labels are optional. Equivalently the threshold is

    c_m(v) > L U/(U+LM).                                (3)

The proof is termwise maximization of (1). If X*(v)>0, then s>p, s>0 and p<1, so the selected same actual carrier is proper, has positive reserve, and is self-financing by SpectralMidpointDebt. The singleton-exposure theorem realizes it by an actual nested macro, with every intermediate containing its surviving edge. No claim that every elementary deletion is self-financing is made.

For fixed B and exact U=Lambda there is also an exact variational characterization: maximize X*(v) over nonnegative unit vectors supported on B. The maximum equals

    max_J [(1+LM/Lambda) Lambda_(B union J) - L|J|]
        - Lambda-L|B|.

Indeed the Rayleigh principle permits a nonnegative maximizing vector for each retained nonnegative symmetric adjacency matrix, and the finite maximum over J commutes with the maximum over the compact unit sphere. Thus positivity is equivalent to existence of a strictly passing **rational spectral-price** test at some B-preserving label subset. This is not equivalence to the weaker actual logarithmic-price inequality, and optimizing v itself is still nonlinear. The advantage is eliminating the subset search over midpoint labels for each supplied v.

For exact Perron weights and B=A in a carrier equal to its actual endpoint-plus-midpoint closure, retaining all labels has score zero. If any label has c_m below (3), removing it alone gives positive score. If all labels have c_m at least (3), the fixed-vector selector gives no strict improvement. This yields a directly observable obstruction (not an assumption of future success) and allows labels with different multiplicities to be treated differently.

## 2. First-step dichotomy for an ordinary maximal clique

Use the ordinary maximal-clique interface of ClosureSpan: B has b>=2 same-parity endpoints, all ordinary midpoints in K, and Lambda=b-1. First restrict to its full midpoint closure, a zero spectral-toll macro if needed, then let M be that closure's size. With the uniform Perron vector on the clique and U=b-1, the midpoint of the first two endpoints has exactly one representation, since all other distinct pairs have strictly greater sums. Its weight is 2/b.

At price L=1, if

    M < (b-1)(b-2)/2,                                    (4)

this weight is strictly below (3). Removing just that midpoint with all b endpoints retained is therefore a self-financing positive-reserve macro, certified even by the original uniform vector. If (4) fails, u=M/(b-1)>=(b-2)/2; the exact terminal triple macro of SpectralLocalization has net reciprocal debt <=1 and spectral toll log(b-1)<=b-2<=2u. All positive-representative hypotheses of that terminal theorem hold on the padded-root clique closure; more generally we require the selected terminal triple to avoid zero. If b=2 we are already spectral-small.

Consequently at every padded interval root with a>=4, one can enter a maximal parity clique closure at zero spectral toll, and then either make a price-one strict productive move retaining all endpoints of that clique or terminate with preparation toll <=2u<=8/alpha_root and net debt <=1. This is a genuine unconditional first-step-or-affordable-exit disjunction. It does NOT prove the O_H(1/alpha) path budget: in the productive case the new graph need not be complete, so (4) is not an inherited interface.

## 3. Exponentially strong endpoint-preserving compression of the ternary clique

Let d>=2, b=2^d, M=3^d, N=2M+1, A=1+2T_d and K=[1,M], with the usual ternary 0/1 digits of T_d. The full graph is a clique on the b endpoints. Keep ALL endpoints and keep exactly the midpoint labels whose ternary sum string has at least

    h=ceil(5d/12)

digits equal to one. Such a label has matching size 2^(k-1) when the number of ones is k. It has 2^k ordered representing pairs. In particular the actual retained graph is the graph on d-bit masks in which two masks are adjacent exactly when their Hamming distance is >=h.

This graph is regular of degree

    Lambda' = sum_(k=h)^d binom(d,k).

The all-ones vector attains this Rayleigh quotient, and the row-sum bound proves equality with its radius. There are binom(d,k)2^(d-k) midpoint labels with k ones. Thus the actual spectral retention and carrier fraction are exactly

    s = Lambda'/(2^d-1),
    p = [2^d+sum_(k=h)^d binom(d,k)2^(d-k)]/3^d.           (5)

There is no separate choice of a dense graph and a small carrier: both equations concern the same explicitly selected label set.

For the carrier tail let X be a binomial variable with d trials and success probability 1/3. For the missing-edge fraction let Y have success probability 1/2. Applying the elementary exponential-moment bound with t=3/2 for X and t=2/3 for Y gives

    p <= (2/3)^d + c_1^d,
    1-s <= (2^d/(2^d-1)) c_2^d,

    c_1=(7/6)/(3/2)^(5/12) < 1,
    c_2=(5/6)/(2/3)^(5/12) < 1.

For example E(t^X)=(2/3+t/3)^d and X>=h implies t^X>=t^(5d/12) for t>1. Similarly Y<h implies Y<5d/12, and t^Y>t^(5d/12) for 0<t<1. Dividing these expectations by the threshold gives the bounds; excluding the zero-distance term can only reduce the lost-edge numerator. The base inequalities are exact rational inequalities after raising to the twelfth power and clearing denominators. Hence the carrier shrinks exponentially, all b endpoints survive, and the spectral radius fraction tends exponentially to one. In particular for sufficiently large d this is a strong price-one compression (s>=(1+p)/2 suffices). This directly escapes the local-deletion barrier of ClosureSpan: no endpoint is deleted at all, and we do not keep the full midpoint closure.

The exact binomial formulas give, at d=256, p approximately 0.00285553046 and s approximately 0.99645936297. At d=8, (5) already gives p=217/729 and s=163/255; the fixed-vector optimal threshold (3) yields exactly the same label set of size 1697, with all 256 endpoints retained. The carrier is 1953 rather than 6561 sites. The weighted Hamming graph is a new reached interface, not an ordinary clique; no general repetition theorem follows.

## 4. Verification, certified scope and remaining step

Run python3 research/142/verify_midpoint_labels.py. The local exact Fraction/integer verifier checks 260 weighted general-state label tests (all exhaustively optimized over the small midpoint-label subsets) and 200 closed ordinary clique rows (77 exhaustively optimized). None of these small random rows passed the strict price-one test with the supplied vectors/upper bounds; they verify the optimization, not forcing. The explicit ternary case passes and checks the actual labels. Formula (5) was checked by exact binomial arithmetic at d=8,16,32,64,128,256; decimals are only for display.

[MidpointLabelSelection.lean](MidpointLabelSelection.lean) compiled in [run 49006316316](https://github.com/luiscnoguera/erdos-bounty-problems/actions/runs/49006316316), head 5e9d370d28b7f5e930485ccf60098b0ff309a91e. The four declarations certify the termwise and total positive-credit maximization and the two exact rational tail-base inequalities. Full pinned Lean 4.19.0 audit: 26 modules, 143 printed axiom reports, no sorryAx. The weighted Rayleigh/graph reduction, moment argument and first-step dichotomy remain written proofs; the entire theorem has not been fully formalized.

**Pending U4:** prove continuation of the new reached graphs, or find a bounded-debt repair when the exact label threshold has no positive score. In particular one can jointly optimize an endpoint block and the midpoint labels via (2), rather than require a full midpoint closure. The first-step dichotomy is unconditional on the ordinary maximal-clique interface but not hereditary. The ternary compression is a family result; it is not a general extremal bound, an asymptotic equivalent, or a solution of #142. Status Partial, exclusively k=3.

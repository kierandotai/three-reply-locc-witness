# Exact nearby witnesses and a region certificate

This audit accepts the original score and legality as established. It does not run the original verifiers, regressions or optimizer. Keep exactly the accepted protocol's projectors and final sign assignments from `c090ed3`, independent of the input parameters. Only the triplet prior and shared-pair amplitudes change.

Define

\[
p_0=27456000/34486157,\quad u_0=1/3,\quad
\alpha(u)=\frac{1-u^2}{1+u^2},\quad
\beta(u)=\frac{2u}{1+u^2}.
\]

The shared state is α(u)|00>+β(u)|11>; both amplitudes are rational at rational u. The original pair is obtained at u₀. The protocol remains the accepted fixed measurement, so no optimization is used to select favorable measurements after changing parameters.

## Comparison against the one-way optimum at the changed input

The comparator is recomputed analytically for each changed pair and prior, rather than held at its original numerical value:

\[
B(p,u)=2p/3+2\sqrt{Q(p,u)},\qquad
Q=b^2r^2+a^2(1-r^2),\quad r=2\alpha\beta,
\quad a=(4p-3)/6,\ b=(3-2p)/6.
\]

The closed form extends to these pairs by the same general spectral argument: refine the first local POVM into weighted rank-one effects. For a conditional pure vector, let G be its resource marginal after multiplying by diag(α,β). Its conditional trace norm is (a+b)Tr G + sqrt(a²(Tr G)²+4(b²−a²)det G). Completeness gives ΣG=2 diag(α²,β²). The square-root term, written as a function of the normalized Bloch vector, is concave; Jensen bounds the sum by its mean, and the four Bell effects attain it. This applies in the parameter rectangle below, with b>a>0, and in both one-way directions by symmetry. No numerical one-way search is repeated.

`nearby.py` contracts the four accepted negative product leaves against the fragment identity and swap, obtaining fixed rational 2×2 resource coefficient matrices. Thus its fixed-protocol score L(p,u) is rational at each rational point. For a positive proposed gain g, it certifies L−B>g by the exact inequalities Z=L−2p/3−g>0 and Z²>4Q. Decimal values are display only.

`verify_perturbations.py` independently checks the eight *new* points by direct product-vector overlaps. It does not import the coefficient code or either original verifier. Both calculations agree on every exact score and gain-floor inequality. The original point is deliberately excluded from the point tests.

## A few exact witnesses

All rows use the same accepted measurement projectors; the changed input plus those projectors is the exact witness. Each listed floor is a strict rational lower bound, not a rounded floating-point claim. Exact scores, benchmark radicands and positive comparison residuals are in `nearby-points.json`.

| Triplet prior p | Pair parameter u | Strict gain floor |
| --- | --- | --- |
| p₀−1/10000 | 1/3 | 752297/10¹² |
| p₀+1/10000 | 1/3 | 754641/10¹² |
| p₀ | 9997/30000 | 7569/10¹⁰ |
| p₀ | 10003/30000 | 752339/10¹² |

For u=9997/30000 the exact pair amplitudes are (800059991,599820000)/999940009. For u=10003/30000 they are (799939991,600180000)/1000060009. The four additional rows in the JSON vary both parameters simultaneously.

## Entire rectangle, not just sampled points

The exact fixed protocol satisfies

\[
L(p,u)-B(p,u)>7/10^7
\quad\text{for every}\quad
|p-p_0|\le1/10000,\quad |u-1/3|\le1/10000.
\]

`region.py` clears the positive rational-function denominators in Z=L−2p/3−7/10⁷ and G=Z²−4Q. It substitutes p=p_min+(p_max−p_min)x and u=u_min+(u_max−u_min)y and expresses the resulting polynomials in the Bernstein basis on [0,1]². The degrees are (1,4) and (2,8). All 37 exact Bernstein coefficients are strictly positive; their full values and positive denominators are in `region-certificate.json`. A polynomial lies between its Bernstein coefficient extrema because its basis functions are nonnegative and sum to one. This therefore certifies the whole closed rectangle, not an interpolation of the grid.

The independently derived two-reply upper bound also remains below a rational lower bound on B throughout the rectangle, as recorded in that JSON. Hence three remains the minimum within the stipulated binary-first protocol model on this entire rectangle.

More generally, there is a conservative neighborhood covering arbitrary shared-state perturbations, including phases and mixed states. Both a fixed signed measurement score and the supremum one-way score are 1-Lipschitz in Y under trace norm. For a shared density matrix σ,

\[
\|X_p\otimes\sigma-X_{p_0}\otimes\sigma_0\|_1
\le2|p-p_0|+\|\sigma-\sigma_0\|_1.
\]

Using only the accepted original strict gap >7.5×10⁻⁷, the advantage remains positive whenever 4|p−p₀|+2||σ−σ₀||₁<7.5×10⁻⁷. This continuity statement does not require re-evaluating the original score. It is a sufficient neighborhood, not the maximum robustness radius.

**Confirmed:** the advantage is not an isolated point. This audit certifies a useful explicit two-parameter rectangle and supplies eight exact nearby witnesses; it does not claim the entire domain or a globally optimized ternary protocol.

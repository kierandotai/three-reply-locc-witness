# Reach of the fixed Werner three-reply advantage

The accepted protocol beats the one-way optimum in **one connected, curved region** of triplet prior \(p\) and shared-pair strength \(\lambda\). The exact boundary is given below. The reference parameters are \((p_0,\lambda_0)=(27456000/34486157,9/25)\approx(0.79614554,0.36)\).

| Reach | Parameter | Lower boundary ≈ | Upper boundary ≈ |
| --- | --- | ---: | ---: |
| Projection onto the prior axis | \(p\) | 0.7821236873 | 0.8109970586 |
| Projection onto the pair-strength axis | \(\lambda\) | 0.3042612582 | 0.3940618556 |
| Same pair-strength projection in amplitude ratio | \(t\) | 0.6613026068 | 0.8064325572 |
| At the reference pair strength \(\lambda=9/25\) | \(p\) | 0.7941000736 | 0.7982519248 |
| At the reference prior \(p=p_0\) | \(\lambda\) | 0.3535720284 | 0.3658190035 |
| Same fixed-prior section in amplitude ratio | \(t\) | 0.7395693081 | 0.7594977981 |

Each row gives an open interval with algebraic endpoints shown as decimal estimates. The projections describe marginal reach. Use the joint boundary to check a pair of parameters.

**Peak.** The numerical location is \((p,\lambda)\approx(0.7925214340,0.3483153640)\), with \(t\approx0.7310844970\) and a score gain of approximately \(8.097575681\times10^{-7}\). The **global maximum gain is certified** to lie strictly between \(8.0975756\times10^{-7}\) and \(8.0975757\times10^{-7}\). The coordinates are numerical.

![Full physical domain and enlarged score contours, with the reference parameters and numerical peak marked.](werner-reach.png)

The outline samples the exact algebraic boundary. The interior contours are numerical estimates of the score gain. [PNG](werner-reach.png) · [SVG](werner-reach.svg) · [Boundary CSV](boundary.csv)

## Exact boundary

Write the shared pair as \((|00\rangle+t|11\rangle)/\sqrt{1+t^2}\), with \(0\le t\le1\) and \(\lambda=t^2/(1+t^2)\). Set \(a=(4p-3)/6\), \(b=(3-2p)/6\) and \(r=2t/(1+t^2)\). For the accepted identity and swap matrices \(N_I,N_F\), define \(n_j=(1,t)N_j(1,t)^{\mathsf T}/(1+t^2)\). The total signed input trace is \(4a+2b=2p-1\). Subtracting twice the trace assigned negative readout gives \(S=2p-1-2(a n_I+b n_F)\). [Audit coefficient data](../nearby-points.json)

The one-way optimum is \(B=(2p+\sqrt R)/3\), where \(R=(3-2p)^2r^2+(4p-3)^2(1-r^2)\). With \(Z=3S-2p\), the strict comparison requires both \(Z>0\) and \(Z^2-R>0\). Clearing the positive denominator gives the integer polynomial

\[
F=\mathcal A(t)p^2+\mathcal B(t)p+\mathcal C(t),\qquad
D(t)=\mathcal B(t)^2-4\mathcal A(t)\mathcal C(t).
\]

Let \(t_-\) and \(t_+\) be the second and third roots of \(D\) in \([0,1]\). The complete strict-advantage region is

\[
t_-<t<t_+,\qquad
-\frac{\mathcal B}{2\mathcal A}-\frac{\sqrt D}{-2\mathcal A}
<p<
-\frac{\mathcal B}{2\mathcal A}+\frac{\sqrt D}{-2\mathcal A}.
\]

The **zero-gap boundary** includes both tips, where the two prior roots coincide. [Coefficients and exact rational root isolations](analysis.json)

## Certificate checks

- **One-way formula on the full domain.** Refining a first-party POVM into rank-one effects can only increase the sum of conditional trace norms. In the Schmidt basis of the resource-weighted vector from one effect, let \(g_1,g_2\) be its unnormalized resource marginal eigenvalues. The conditional operator has diagonal entries \((a+b)g_1,(a+b)g_2\) on two uncoupled basis states. The other block has diagonal entries \(ag_1,ag_2\) and off-diagonal entry \(b\sqrt{g_1g_2}\). Since \(a+b\ge0\) and \(b\ge |a|\) for every physical \(p\), that block has nonpositive determinant. Its trace norm is \(w\sqrt{b^2-(b^2-a^2)\|\mathbf v\|^2}\), where \(w=g_1+g_2\) and \(\mathbf v\) is the normalized marginal's Bloch vector. The square root is concave on the Bloch ball, including the endpoints by continuity. Completeness gives total weight \(2\) and mean normalized marginal \(\operatorname{diag}(1-\lambda,\lambda)\). Jensen's inequality gives the stated upper bound. Four Bell effects achieve it since their normalized marginals all equal that mean. Exchange symmetry gives the same optimum in both one-way directions. [Audit derivation on the local rectangle](../ROBUSTNESS.md)
- **No additional lobes or flipped-readout advantage.** Exact root counts give \(\mathcal A<0\) and four simple physical roots of \(D\). The positive-\(D\) interval near \(t=0\) has \(Z<0\) at the quadratic vertex. The sign cannot change within a slice where \(F>0\), since \(Z=0\) would imply \(Z^2-R\le0\). Near \(t=1\), \(F\) increases throughout the physical prior interval and is strictly negative at \(p=1\). The middle interval lies in \(33/50<t<81/100\), where both relevant roots lie in \(39/50<p<13/16\) and \(Z>0\) throughout that box. Separately, \(S>-1/2\) everywhere by exact endpoint checks and affinity in \(p\), while \(B\ge1/2\). Thus the same region applies to \(|S|\).
- **Projections, sections and peak.** The prior extrema on \(F=0\) require \(\partial F/\partial t=0\). The discriminant in \(t\) has exactly two roots in the certified prior box, giving the two projection endpoints. The sections use the exact polynomials at \(t=3/4\) and \(p=p_0\). For each of the four section endpoints, an exact rational check on each side confirms the change of sign. For the peak's upper bound \(g=8.0975757\times10^{-7}\), the cleared polynomial for \((Z-3g)^2-R\) has a negative leading coefficient in \(p\) and a negative discriminant throughout the certified \(t\) box. An exact rational point near the numerical peak supplies the lower bound. [Exact polynomials and checks](analysis.json)
- **Reply count within the audit's model.** The established binary-first, two-reply upper bound is \(U_2=2p-1+(3-2p)(1-\lambda)/3\). On the certified box, \(B-U_2\ge [3-4p+(3-2p)(r-(1-\lambda))]/3\ge811/43068>0\). The last inequality uses \(p\le13/16\) and \(r-(1-\lambda)=(2t-1)/(1+t^2)\), increasing on the box. Three replies therefore remain necessary and sufficient to beat one-way within the stipulated binary-first model at every point in the mapped region. [Two-reply bound](../TWO-REPLY-DERIVATION.md)

The reach claims apply to the accepted fixed protocol and a global readout reversal. Other three-reply protocols may have different reach.

## Reproduce

Run `python -B analyze.py` from this folder with Python, SymPy, mpmath, NumPy and Matplotlib installed. The script reads the parent coefficient JSON and generates the exact data, the 1,001 sampled boundary slices, and both figures. The CSV columns are `t`, `lambda`, `p_lower` and `p_upper`. Each row gives two boundary points at one pair strength. [Calculation](analyze.py) · [Plotting](plot_map.py)

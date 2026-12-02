# Independent derivation of the two-reply bound

Target: Cycle 56 verification's arbitrary-binary-first-instrument extension, not merely the fixed-filter statement in its worker result. Only the written argument was consulted; no Cycle 56 program or output was imported or run. Below is a self-contained argument, including a simpler rational estimate for rank two.

## Model and contraction

Each site has a fragment qubit and resource qubit. Let

\[
Y=(aI+bF)\otimes |\chi\rangle\langle\chi|,
\quad a=(4p-3)/6>0,\quad b=(3-2p)/6>0,
\quad |\chi\rangle=\alpha|00\rangle+\beta|11\rangle.
\]

Here F swaps the fragments; the tensor factors are permuted into site order. Define D = I₂ ⊗ diag(α,β). Alice's binary instrument can be coherently dilated to two maps A₀,A₁ with A₀†A₀+A₁†A₁=I₄. The maps may be rectangular, so retained local ancillas are allowed. Keeping the dilation can only enlarge her available final measurements. Bob's discarded output matters only through his two effects E and I−E.

Contracting the fragment identity and swap directly in indices gives

\[
\Xi(E)_{ac,a'c'}=
a\,\delta_{aa'}\sum_b E_{bc',bc}+bE_{ac',a'c},
\qquad
C_s(E)=A_s D\Xi(E)DA_s^\dagger.
\]

Equivalently, Xi(E)=a I₂⊗(Tr_fragment E)ᵀ+b E^Γ, where Γ transposes only the resource index. Alice's best signed readout on a conditional Hermitian operator C is ||C||₁. Consequently branch s has score ||C_s(E)||₁+||C_s(I−E)||₁. This function is convex in E. Spectral threshold decomposition writes every effect as a mixture of projectors, so a uniform bound for projectors bounds all complex effects.

## Why only one negative eigenvalue contributes

For E≥0, Xi(E) is nonnegative on every product vector: its first term is positive, and the expectation of E^Γ on x⊗y is the expectation of E on x⊗conjugate(y). Every complex two-dimensional subspace of C²⊗C² contains a product vector. To see this, reshape two spanning vectors as 2×2 matrices: their homogeneous determinant polynomial has a projective complex root, giving a nonzero rank-one matrix, or vanishes identically. Thus a block-positive operator here has at most one negative eigenvalue.

Rectangular congruence cannot increase this negative index. A negative subspace for A_s D Xi(E) D A_s† would pull back injectively to a negative subspace for Xi(E); otherwise a nonzero negative vector would be mapped to zero. Therefore the negative trace mass of C_s(E) is bounded by the magnitude of one eigenvalue.

## Rank bounds without a numerical search

For a unit two-qubit vector w with Schmidt coefficients sqrt(1−t),sqrt(t), 0≤t≤1/2, the eigenvalues of (|w><w|)^Γ, in increasing order, are

\[
-\sqrt{t(1-t)},\quad t,\quad \sqrt{t(1-t)},\quad 1-t.
\]

For a rank-r projector P, the variational principle applied to
<w|P^Γ|w>=Tr[P(|w><w|)^Γ]
bounds this expectation below by the sum of its r smallest eigenvalues. It follows that:

- Rank 1: λ_min(P^Γ)≥−1/2.
- Rank 2: λ_min(P^Γ)≥t−sqrt(t(1−t))>−1/4. The last inequality follows for all t from (t+1/4)²−t(1−t)=2(t−1/8)²+1/32>0.
- Rank 3: λ_min(P^Γ)≥t≥0.
- Ranks 0 and 4: nonnegative.

Dropping the positive a-term and applying congruence gives negative mass at most b||A_sD||²/2 for a rank-1 effect, and b||A_sD||²/4 for a rank-2 effect; rank 3 contributes none. Thus for either complementary rank split (1,3) or (2,2), the *sum* of both negative masses in one branch is at most b||A_sD||²/2. This also covers the trivial splits. Using ||C||₁=Tr C+2 Tr C₋,

\[
L_{\mathrm{two\ replies}}
\le T+b\sum_{s=0}^1\|A_sD\|^2
\le T+2b\max(\alpha^2,\beta^2),
\qquad T=\operatorname{Tr}Y=2p-1.
\]

The final step uses A_s†A_s≤I independently for both announced branches. Private local ancillas and shared classical randomization do not weaken this upper bound.

## Fixture comparison and scope

At p=27456000/34486157 and (α,β)=(4/5,3/5), this gives

\[
L_{\mathrm{two\ replies}}\le
\frac{769560587}{862153925}=0.8926023122843174\ldots
<L_{\mathrm{one\ way}}=0.9815598549989535\ldots.
\]

The comparison is exact: if B=2p/3+2 sqrt(Q), Q=b²(24/25)²+a²(7/25)², then δ=769560587/862153925−2p/3>0 and
4Q−δ²=53733831006177056/743309390392905625>0. See `binary_bound.py` and `binary-bound.json`.

**Confirmed.** With the already accepted three-reply witness, three replies are minimum in the stipulated Alice-binary-message → Bob-return-message → Alice-readout model. This does not claim a minimum for arbitrary numbers of first-message labels, extra shared resources or other message orders.

# An exact three-reply LOCC protocol for entanglement-assisted singlet–triplet discrimination

Kieran Sweeney · 2 December 2026 · kieran@kierans.net

**Status: no subject-matter review yet.** This note asks one person in the field to check it. Code and data are in the accompanying archive at https://github.com/kierandotai/three-reply-locc-witness, release tag `v1.1`. `MANIFEST.md` lists every code and data file with its SHA-256, and the SHA-256 of `MANIFEST.md` itself is `cbaa4ae95d218133f312f255a6a811fd027bc3fef8eccec66d5c244f003d1723`.

## Main statements

The setting is binary-first, two-message LOCC: Alice measures and sends one bit, Bob measures and replies with one of $k$ symbols, and Alice decides.

1. At the reference parameters below, an explicit protocol with $k = 3$ scores strictly above the one-way optimum $L_1$. The comparison is exact. It is conditional on the derivation of $L_1$ cited below.
2. No binary-first protocol with $k = 2$ exceeds $769560587/862153925 < 0.892603$, which is below $L_1$. So in the binary-first model, three is the smallest reply alphabet that beats the one-way optimum.
3. With the protocol held fixed, the advantage persists on a connected region of priors and helper states, shown in the figure.

## Setup

The hypotheses are the two extremal two-qubit Werner states: the singlet $\Pi_-$ (prior $1-p$) and the normalized triplet mixture $\Pi_+/3$ (prior $p$). Alice and Bob each hold one qubit of the pair. They also share one helper pair $|\chi\rangle = \sqrt{1-\lambda}\,|00\rangle + \sqrt{\lambda}\,|11\rangle$. The reference parameters are $p_0 = 27456000/34486157 \approx 0.796146$ and $\lambda_0 = 9/25$, so $|\chi\rangle = (4|00\rangle + 3|11\rangle)/5$.

For a decision measurement $M = \{M_T, M_S\}$ the score is

$$L(M) = \operatorname{Tr}\big[Y(M_T - M_S)\big] = 1 - 2P_{\mathrm{err}}(M), \qquad Y = \Big[\tfrac{p}{3}\Pi_+ - (1-p)\Pi_-\Big] \otimes |\chi\rangle\langle\chi| .$$

**One-way benchmark.** The one-way optimum $L_1$ is the maximum of $L(M)$ over protocols in which one party measures, sends a single classical message of any size, and the other party decides. With $a = (4p-3)/6$, $b = (3-2p)/6$ and $r = 2\sqrt{\lambda(1-\lambda)}$,

$$L_1 = \tfrac{2p}{3} + 2\sqrt{b^2r^2 + a^2(1-r^2)}, \qquad L_1 = 0.981559854998953\ldots \ \text{at the reference parameters.}$$

The upper-bound derivation is the first item under "Certificate checks" in `audit/reach-map/result.md`: refine the first measurement into rank-one effects, evaluate each conditional trace norm in closed form, and apply Jensen's inequality. Four Bell-basis effects attain the bound, and exchange symmetry gives the same value in both directions. That derivation has not had subject-matter review, so statement 1 is conditional on it. The numerical searches below are consistency checks only.

## Protocol

Each party orders its local basis as (data qubit, helper qubit) $= 00, 01, 10, 11$. Write $P(x)$ for the projector onto a real vector $x$. Let

$$q_0 = (80,-33,0,0),\quad q_1 = (0,0,33,80),\quad u = (2289,5720)/6161,\quad v = (-15336,6623)/16705 .$$

1. Alice measures $\{E,\ I-E\}$ with $E = P(q_0) + P(q_1)$ and sends one bit.
2. On bit 0, Bob measures the three-outcome projective measurement $M_\pm = P(u \oplus \pm v)$, $M_* = I - M_+ - M_-$ and sends his outcome.
3. On reply $\pm$, Alice guesses singlet on $P(73q_0 \pm 75q_1)$ and triplet on the rest of $E$. On reply $*$ she guesses triplet.
4. On bit 1, the same steps apply with every local operator conjugated by $X$ on the data qubit.

**Result.** At the reference parameters the protocol scores

$$L_3 = \frac{367674813398461842274026218045492}{374581874587669394077933662825625} = 0.981560610222235\ldots, \qquad L_3 - L_1 \approx 7.552 \times 10^{-7} .$$

The gain exceeds $3/4000000$ in exact rational arithmetic. In error probability: $0.00921969$ against $0.00922007$ one-way.

## Checks

- **The witness, exactly, three ways.** `verify_witness.py` (Python fractions, helper pair contracted first), `replay_witness.cjs` (Node BigInt, full $16\times16$ operator) and `independent_check.py` (a separate implementation built from the setup above). All three return the same fraction. They also check that every operator is a projector, that Bob's three outcomes sum to the identity, and that Alice's final effects lie inside her first one.
- **Benchmark consistency.** `oneway_search.py` maximizes over one-way protocols with rank-one measurements of 4 to 16 outcomes from 105 random starts at the reference parameters. `reach_check.py` repeats a smaller search at four other parameter settings. In every case the best value found agrees with $L_1$ to within $10^{-13}$ and never exceeds it.
- **Two replies at the reference parameters.** `audit/TWO-REPLY-DERIVATION.md` bounds every binary-first protocol with a two-symbol reply by $2p - 1 + 2b\max(\lambda, 1-\lambda)$, which is $769560587/862153925 < 0.892603$ here. `audit/binary_bound.py` checks the comparison with $L_1$ exactly. `two_reply_search.py` searches that model numerically from 150 starts and finds nothing above $0.787$.
- **Two replies across the region.** The item "Reply count within the audit's model" in `audit/reach-map/result.md` gives an exact inequality: $L_1$ exceeds the two-reply bound by at least $811/43068 \approx 0.0188$ on the rectangle $39/50 < p < 13/16$, $33/50 < t < 81/100$, where $t = \sqrt{\lambda/(1-\lambda)}$. That rectangle contains the whole region in the figure.
- **Local certificate.** With the protocol held fixed, `audit/region.py` certifies with exact Bernstein coefficients that the gain stays above $7\times10^{-7}$ on the rectangle $|p - p_0| \le 10^{-4}$, $|w - 1/3| \le 10^{-4}$, where the helper amplitudes are written $\big(\tfrac{1-w^2}{1+w^2}, \tfrac{2w}{1+w^2}\big)$.
- **Region map.** `audit/reach-map/analyze.py` computes the exact algebraic boundary of the region where the fixed protocol beats $L_1$. `reach_check.py` recomputes the map numerically and matches both sections through the reference parameter point to ten digits.

## Where the fixed protocol wins

The fixed protocol beats $L_1$ on one connected region. Its projections are $0.7821 < p < 0.8110$ and $0.3043 < \lambda < 0.3941$. At $\lambda_0$ the prior window is $0.79410 < p < 0.79825$, and at $p_0$ the window is $0.35357 < \lambda < 0.36582$. The largest gain of this fixed protocol over the parameter domain lies strictly between $8.0975756\times10^{-7}$ and $8.0975757\times10^{-7}$. It occurs near $(p, \lambda) = (0.79252, 0.34832)$; that location is numerical.

![Region where the fixed three-reply protocol beats the one-way optimum. Left: the full parameter domain. Right: detail with gain contours.](audit/reach-map/werner-reach.png)

## Not yet checked

- The mathematical arguments have had no subject-matter review. That covers the $L_1$ derivation, the two-reply bound and the region certificates.
- Whether a different three-reply protocol wins outside the mapped region. The map covers only the fixed protocol above.
- Larger first messages and other message orders. Everything here is binary-first.
- The same project reports a four-reply protocol reaching $0.98156139$. It is not included here.

## Questions for a reader

1. Is the reply-alphabet threshold for a two-message advantage already known, for this setup or a family containing it?
2. Is the derivation of $L_1$ correct, and can a certified upper bound on one-round LOCC, for example a semidefinite hierarchy, confirm it?
3. Is there an error in the protocol or in how messages are counted?

## Related work

- Matthews, Winter, arXiv:0710.4113. Optimal error probability and measurement for LOCC discrimination of extremal Werner states.
- Dutra, Ohst, Nguyen, Gühne, arXiv:2510.09381. One round with bounded message size; names multi-round per-round budgets as future work.
- Chitambar, Hsieh, arXiv:1304.1555. A two-way protocol beats the best one-way protocol on the double trine ensemble.
- Leung, Winter, Yu, arXiv:1904.10985. At most $d_{\mathrm{loc}}^2$ outcomes per measurement are needed, which is 16 here and too loose to separate three from four.
- Lim, arXiv:2610.04288. One message plus one feedback message separates one-way from two-way LOCC for maximally entangled states.

## Provenance

Kieran Sweeney designed and directed the automated research workflow, selected the question, and is responsible for this note. The mathematical derivations, numerical searches, and verification programs were developed using OpenAI Codex and Anthropic Claude. Numerical search over the stated protocol class identified a candidate that was converted into the exact rational protocol reported here. Separate implementations reproduced the stated arithmetic results, as detailed above. The mathematical arguments and their interpretation have not yet received independent subject-matter review. Per-file attribution, tool versions where recorded, and source identifiers are in `MANIFEST.md`.

## Rerun

```
python verify_witness.py
node replay_witness.cjs
python independent_check.py
python oneway_search.py 1
python two_reply_search.py 11 150
python reach_check.py
cd audit
python binary_bound.py
python nearby.py
python verify_perturbations.py
python region.py
cd reach-map
python analyze.py
```

`oneway_search.py`, `two_reply_search.py` and `reach_check.py` need numpy and scipy; the longest takes about three minutes. `region.py` needs sympy. `analyze.py` needs sympy, mpmath, numpy and matplotlib. Everything else uses only the standard library and finishes in seconds. The files in `audit/` call the data qubit the fragment and the helper pair the resource.

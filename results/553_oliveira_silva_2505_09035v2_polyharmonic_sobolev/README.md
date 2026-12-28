# Conjecture 1 and Theorem 1.4 of de Oliveira–Silva (`arXiv:2505.09035v2`): Removable Origin Singularity and Extremizer Classification for Critical Radial Polyharmonic Sobolev Inequalities in Real Dimension

## Result Summary

This directory contains a complete proof of **Conjecture 1** (and removal of the endpoint hypothesis in **Theorem 1.4**) of José Francisco de Oliveira and Jeferson Silva, *Minimizers and best constants for a weighted critical Sobolev inequality involving the polyharmonic operator* (`arXiv:2505.09035v2`, DOI `10.1142/S0219530526500478`), for every integer $m \ge 1$ and every real dimension parameter $d = \alpha + 1 > 2m$:

- **Unconditional Removable Singularity & Even $C^{2m}$ Regularity:** Every finite-energy weak solution $u \in \mathcal{D}_\infty^{m,2}(\alpha)$ of $(-\Delta_\alpha)^m u = |u|^{q-2} u$ ($q = 2d/(d-2m)$)—with **no** sign restriction and **no** a priori boundedness assumption at the origin—extends evenly across $r = 0$ as a $C^{2m}$ function on $\mathbb{R}$, with all odd derivatives $u^{(2j+1)}(0) = 0$ ($0 \le j \le m - 1$).
  - On the logarithmic line ($t = \log r$, $v = e^{at} u(e^t)$, $a = d/2 - m > 0$), $\mathcal{D}_\infty^{m,2}(\alpha) \cong H^m(\mathbb{R})$ maps $(-L)^m$ to $A = \prod_{j=0}^{m-1}(-D^2 + (a+2j)^2)$, whose strictly positive Green kernel satisfies $K(t) \le C e^{-a|t|}$.
  - A two-stage contraction first establishes sub-critical decay $|v(t)| \le C_\eta e^{-\eta|t|}$ ($a/p < \eta < a$), and a second convolution eliminates any logarithmic loss to yield $|v(t)| \le C e^{-a|t|}$ (boundedness of $u$ near $r = 0$).
  - Subtracting $(-1)^m B^m(|u|^{p-1}u)$ via the regular radial right inverse $Bh(r) = \int_0^r s \int_0^1 \tau^{d-1} h(s\tau)\,d\tau\,ds$ eliminates all strictly negative Euler indicial roots $\{2-d, \dots, 2m-d\}$ (all $2m$ roots are pairwise distinct for $d > 2m$), and iterating $B: C^k_{\text{even}} \to C^{k+2}_{\text{even}}$ $m$ times upgrades even continuity to even $C^{2m}$ regularity without differentiating the possibly non-smooth nonlinearity when $1 < p < 2$.
- **Unconditional Sharp Constant & Extremizers:** Combining removability with strict positivity at the origin ($u(0) > 0$ via the matching lower bound $K(t) \ge c e^{-a|t|}$) unconditionally verifies all hypotheses of de Oliveira--Silva Theorem 1.2, establishing
  $$
  S = \inf_{0 \neq u \in \mathcal{D}} \frac{E(u)}{\|u\|_{L^q(d\mu)}^2} = P\left(\frac{\Gamma(d/2)^2}{2\Gamma(d)}\right)^{2m/d}, \qquad P = \prod_{j=-m}^{m-1}(d + 2j),
  $$
  with nonzero real extremizers precisely $c(\varepsilon / (\varepsilon^2 + r^2))^a$ ($c \neq 0$, $\varepsilon > 0$; unit-equation normalization $c = P^{a/(2m)}$).
- **Equal-Weight Inhomogeneous Threshold:** Whereas the scaling-matched weighted space $\beta_j = d - 1 - 2(m-j)$ coincides with $\mathcal{D}$, the equal-weight inhomogeneous space $X_\infty^{m,2}(d-1,\dots,d-1)$ shares the same infimum $S$ for the homogeneous quotient yet attains it **if and only if $d > 4m$** (logarithmic divergence at $d = 4m$).

**Attribution:** Attainment in $\mathcal{D}$ and weighted-space equivalence are due to de Oliveira--Silva (*Anal. Appl.* **22**, 2024, Thm. 1.2, Cor. 2.5, Prop. 2.15); non-existence of nodal minimizers (quantitative energy gap $\ge 2^{2m/d}S$) and conditional classification of positive regular solutions are de Oliveira--Silva (`2505.09035v2`, Lemma 2.8, Theorem 1.2, Theorem 1.4). Related prior constructions include Pearson (*Houston J. Math.* **25**, 1999, §§3.1--3.2), Huang--Li (*JDE* **258**, 2015, assuming closed half-space $C^{2m}$), and König (`2612.02331v2`, Props. 2.1--2.2, positive integer-dimension punctured solutions). The contribution here is unconditional origin removability and even $C^{2m}$ extension directly from the finite-energy space $\mathcal{D}$ for all $m \ge 1$ and all real $d > 2m$, together with the equal-weight threshold $d > 4m$.

## Contents

- [`proof.md`](proof.md): Self-contained analytic proof including exact Sobolev core equivalence, two-stage Green contraction, regular right-inverse bootstrapping, strict origin positivity, Gegenbauer second-variation spectral gap check, and equal-weight tail threshold.
- [`verify_oliveira_polyharmonic_sobolev.py`](verify_oliveira_polyharmonic_sobolev.py): Primary zero-dependency pure Python 3.9 exact rational/polynomial verifier (`16` dimension/order pairs, `48` scaled bubbles, `128` Gegenbauer angular modes, `64` Euler indicial tests, Beta ratios, second-variation gap, and `35` single-line mathematical mutation tests).
- [`verify_oliveira_polyharmonic_referee.py`](verify_oliveira_polyharmonic_referee.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (`42` parameter pairs across $m = 1 \dots 6$ including non-integer real $d$, $d = 4m$, near-$p=1$, logarithmic symbol & energy signs, Euler roots, scaled bubbles, regular right-inverse identities $B, B^m, (Bh)''$ on even monomials, Gegenbauer spectrum modes $0 \dots 7$, tail thresholds, and `40` single-line mathematical mutation tests).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_oliveira_polyharmonic_sobolev.py
python -B -S -O verify_oliveira_polyharmonic_sobolev.py

python -B -S verify_oliveira_polyharmonic_referee.py
python -B -S -O verify_oliveira_polyharmonic_referee.py
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_oliveira_polyharmonic_sobolev.py` | `8c557d73b2b2fb4db2cd48109b84112cd0015f69598620b4cff7aa0ef4735803` | `c5301d75235881f1` | `35/35` |
| `verify_oliveira_polyharmonic_referee.py` | `8d1ebd9271beabf2c22fcd03e8b569ac5f6346da6e681df58eed7085c3132160` | `93a34f916adb9188` | `40/40` |

Total single-line physical mutations killed across both independent verifiers: **`75/75`**.

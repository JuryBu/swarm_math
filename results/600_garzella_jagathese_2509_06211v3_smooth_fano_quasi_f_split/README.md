# Smooth Counterexamples to Question 4.11 and Critical-Capacity Height-Two Theorem for Garzella–Jagathese (`arXiv:2509.06211v3`, *Nagoya Math. J.* 2026)

## Problem Statement

In *On $F$-pure thresholds and quasi-$F$-purity of hypersurfaces* (*Nagoya Mathematical Journal* **261** (2026), e67, 1–13; `arXiv:2509.06211v3`, doi:`10.1017/nmj.2026.10150`), J. Garzella and V. Jagathese ask in **Question 4.11** whether the numerical inequality
$$L(n, d) := \binom{n + d - 1}{d} - n^2 + 1 < W(n, d, p) := [t^{d(p-1)}](1 + t + \cdots + t^{p-1})^n$$
forces every hypersurface of degree $d$ in $\mathbb{P}^{n-1}_{\mathbb{F}_p}$ (intended over the smooth Fano moduli locus) to be quasi-$F$-split. They also leave open in **§4 (Question 4.5 & after Example 4.7)** the quasi-$F$-split height of smooth Fano Fermat hypersurfaces at the critical capacity boundary $n \lfloor (p-1)/d \rfloor = p - 2$, explicitly noting $(n, d, p) = (9, 6, 11), (9, 7, 11), (9, 8, 11)$ as computationally out of reach.

## Main Result

We **refute Question 4.11 under strict smoothness, geometric integrality, and the Fano condition**, prove a **universal length-two Fedder-trace theorem at the critical capacity boundary** (settling all uncomputed characteristic-11 examples and all odd-prime Fano Fermat/diagonal hypersurfaces), and **clarify the smooth vs. literal scope of Corollary 4.11.1**:

1. **Smooth Fano counterexamples to Question 4.11 (Theorems 1–2, §1–§2)**:
   - **Minimal characteristic-3 quartic fivefold (Theorem 1)**: The smooth, geometrically integral Fano Fermat quartic $X = V(\sum_{i=1}^7 x_i^4) \subset \mathbb{P}^6_{\mathbb{F}_3}$ satisfies $L(7,4) = 162 < 357 = W(7,4,3)$ (and also $161 < 357$ under the coarse $\mathrm{PGL}_n$ count), yet $f^{p-2} = f \in \mathfrak{m}^{[3]}$, giving **infinite projective quasi-$F$-split height** via Kawakami–Takamatsu–Yoshikawa [KTY I, Cor. 4.19(1) & Thm. 5.16(1)]. Forward differences in the $\binom{n-7}{k}$ basis certify every $n \ge 7$ simultaneously.
   - **Infinite index-one smooth Fano family with $p > d$ (Theorem 2)**: For **every prime $p \ge 11$**, setting $d = (p+1)/2$ and $n = d + 1$ yields a smooth, geometrically integral **index-one** Fano Fermat hypersurface (containing the geometric line $[s:\alpha s:t:\alpha t:0:\cdots:0]$ with $\alpha^d = -1$) satisfying $W(n, d, p) = \binom{n+p-2}{n-1} > \binom{n+d-1}{n-1} > L(n, d)$ yet $n < p - 2 \implies f^{p-2} \in \mathfrak{m}^{[p]} \implies \operatorname{ht}(X) = \infty$ (first instance $(7, 6, 11)$: $876 < 8008$).
2. **Universal critical-capacity height-two theorem (§3)**:
   - For every odd prime $p$, $n \ge 3$, $1 \le d < n$, $p \nmid d$, and $a = \lfloor (p-1)/d \rfloor$ with **$n a = p - 2$**, we construct an explicit monomial multiplier $x^b g \in I_1 \cap \ker u$ (using $h = ((2a+1)^3, (2a)^{n-3})$ and $E_i = pa + h_i$) whose integral multinomial coefficient $Q = (p^2-1)! / \prod_i E_i!$ has exact $p$-adic valuation $v_p(Q) = 1$, producing an explicit escaped trace monomial $x^T \in I_2 \setminus \mathfrak{m}^{[p]}$ and proving **$\operatorname{ht}(X) = 2$** uniformly for all smooth Fano Fermat and nondegenerate diagonal hypersurfaces.
   - In particular, for the three previously uncomputed cases $(n, d, p) = (9, 6, 11), (9, 7, 11), (9, 8, 11)$, the escaped trace coefficients are all **$4 \pmod{11}$** at exponent vectors $(7^9)$, $(8^9)$, and $(10^3, 9^6)$, respectively.
3. **Smooth vs. literal scope of Corollary 4.11.1 (§4)**:
   - The **smooth** interpretation of Corollary 4.11.1 for quartic threefolds in $\mathbb{P}^4_{\mathbb{F}_p}$ ($p = 5, 7$) already follows from Tanaka [T, Prop. 3.2(3)] and separable base-change descent [KTY II, Cor. 2.9], independent of Question 4.11.
   - Conversely, if singular geometrically integral quartic threefolds are allowed under the literal wording, $V(x^3y - z^4) \subset \mathbb{P}^4_{\mathbb{F}_p}$ has $f^{p-2} \in \mathfrak{m}^{[p]}$ and hence infinite projective height at both $p = 5$ and $p = 7$.

## Files in This Directory

- `manuscript.md`: Complete, self-contained publication-grade mathematical manuscript (incorporating all independent zero-code blind audit refinements).
- `verify_smooth_fano_quasi_f_split.py`: Pure Python 3.9 standard-library offline exact verifier (bounded compositions, Newton forward differences, prime-ray growth, Fermat/diagonal height-two Witt trace witnesses, and 30/30 single-line mathematical mutants killed; byte-identical under `-B -S` and `-B -S -O`).
- `verify_blind_audit_smooth_fano_quasi_f_split.py`: Independent zero-shared-code blind-audit offline exact verifier written from scratch solely from `manuscript.md` (112 critical triples through $p = 43$, full 43,758-term Witt convolution at $p = 11$, two-row mixed DP, diagonal twists, and 32/32 single-line mathematical mutants killed; byte-identical under `-B -S` and `-B -S -O`; 62/62 combined physical mutants killed).

## Independent Reproduction

```bash
python -B -S verify_smooth_fano_quasi_f_split.py
python -B -S verify_smooth_fano_quasi_f_split.py --mutate
python -B -S verify_blind_audit_smooth_fano_quasi_f_split.py
python -B -S verify_blind_audit_smooth_fano_quasi_f_split.py --mutate
```

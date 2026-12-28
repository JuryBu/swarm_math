# Rueda Zoca (arXiv:2607.13788v1, Question 1): Counterexample to Uniform D2P Stability Under Countable $\ell_p$-Sums for All $1 \le p < \infty$

## Problem Statement

In Abraham Rueda Zoca, *Uniform diameter two properties in Banach spaces* (`arXiv:2607.13788v1`, §7, Question 1, label `question:uniformd2plpsums`, `main.tex:709-715`), the author asks whether, for an arbitrary family $(X_i)_{i \in I}$ of real Banach spaces with the **uniform diameter two property** (uniform D2P: every free ultrapower $(X_i)_{\mathcal{U}}$ over $\mathbb{N}$ has D2P) and any finite exponent $1 \le p < \infty$, the $\ell_p$-sum $(\bigoplus_{i \in I} X_i)_p$ must also have uniform D2P. (Unlike Proposition 7.1, which restricts to $1 < p < \infty$ and convex combinations of slices in the original sum, and Example 7.3, whose scalar summands do not have uniform D2P, Question 1 covers arbitrary index sets and all $1 \le p < \infty$, including $p = 1$.)

## Main Result (`proof.md`)

We answer Question 1 **negatively for every finite exponent $1 \le p < \infty$** using a single explicit sequence of real Banach spaces:

- For $1 < r < \infty$, let $E_r = \ell_r(\mathbb{N}, L_1[0,1])$ and $X_r = \mathbb{R} \times E_r$ equipped with the complete norm
  $$N_r(t, y) = \max\{ |t|,\; \|y\|,\; t + \|y^-\|,\; -t + \|y^+\| \}.$$
- **Fixed inner exponent ($r > 1$)**: Every $X_r$ has **uniform D2P**. Given any $x = [(t_k, y_k)]_{\mathcal{U}} \in B_{(X_r)_{\mathcal{U}}}$ (radially retracted and finitely truncated), simultaneous dyadic bisection of $f^+\,ds$ and $f^-\,ds$ on each coordinate $f = y_k(i)$ plus fresh-coordinate perturbations $\sigma_k d_k e_{m_{k,j}} h_{\pm}$ yield ball endpoints $v_j^{\pm}$ at exact distance $2$ whose deviations are images of the standard bases of $\ell_2$ and $\ell_r$ ($r > 1$) under uniformly bounded operators into $(X_r)_{\mathcal{U}}$, guaranteeing weak convergence to $x$ against the **entire** dual $((X_r)_{\mathcal{U}})^*$.
- **Varying inner exponent ($r_n = 1 + 1/n \to 1$)**: In the ultraproduct $H = (X_{r_n})_{\mathcal{U}} \cong \mathbb{R} \times E$ ($E = (E_{r_n})_{\mathcal{U}}$), convexity squeezing $2^{1/r_n - 1}(\|u_n\| + \|v_n\|) \le \|u_n + v_n\| \le \|u_n\| + \|v_n\|$ makes the norm additive on $E_+$, yielding $M \in E^*$ with $M(y) = \|y^+\|_E - \|y^-\|_E$. The norm-one functional $L(t, y) = t - M(y)/2$ satisfies $\|(t, y) - e\|_H \le 2(1 - L(t, y))$ on $B_H$, strongly exposing $e = (1, 0)$.
- **Moving-coordinate lift ($1 \le p < \infty$)**: For $Z_p = (\bigoplus_{n \ge 1} X_{r_n})_p$, the rowwise $n$-th coordinate projection $P$ splits $(Z_p)_{\mathcal{U}}$ as an exact $p$-sum with $\mathrm{ran}(P) \cong H$. On the $\delta$-slice of $L \circ P$, every $z$ satisfies the radius bound $\|z - e\| \le 2\delta + [1 - (1 - \delta)^p]^{1/p}$ and diameter bound $\le 4\delta + 2[1 - (1 - \delta)^p]^{1/p} \to 0$ (including $p = 1$, without uniform convexity). Thus $(Z_p)_{\mathcal{U}}$ has a strongly exposed unit vector and fails even slice-D2P for every free ultrafilter $\mathcal{U}$ on $\mathbb{N}$.

## Provenance and Literature Attribution

- A. Rueda Zoca (`arXiv:2607.13788v1`, §7, Question 1) posed the uniform-D2P stability problem for infinite $\ell_p$-sums ($1 \le p < \infty$).
- The moving-coordinate $\ell_1$-sum mechanism for producing small slices in an ultrapower appeared earlier in A. Rueda Zoca (*Bull. Malays. Math. Sci. Soc.* 48 (2025), `DOI:10.1007/s40840-025-01847-z` / `arXiv:2406.02129`, Theorems 4.4–4.6) for $\varepsilon$-dependent sums of ordinary Daugavet spaces; ordinary (non-ultrapower) direct-sum stability and small-diameter results appear in Acosta–Becerra Guerrero–López-Pérez (*J. Convex Anal.* 22 (2015)) and Langemets–Saealle (`arXiv:2612.30669v1`, §4, Theorem 4.6(1)).
- The increment here is the single explicit sequence $(X_{r_n})$ of individually uniform-D2P spaces whose every free ultrapower of $Z_p$ admits a fixed strongly exposed point for all finite $1 \le p < \infty$; no claim is made for identical summands or $p = \infty$.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code audit returned **`0 P0`, `0 P1`, and `2 P2`** (`MINOR_REVISION`), both P2 exposition/attribution items fully absorbed in `proof.md`:
- **P2-1**: Explicitly restated and cited Question 1 of `arXiv:2607.13788v1` (distinguishing it from Proposition 7.1 and Example 7.3), included the formal definition of slices and slice-D2P, and explicitly distinguished the radius bound from the factor-of-$2$ diameter bound.
- **P2-2**: Added Section 5 (Related Work and Scope of Increment) explicitly crediting Rueda Zoca (2025, Theorems 4.4–4.6) for the moving-coordinate ultrapower strategy and Langemets–Saealle (`arXiv:2612.30669v1`, §4) for ordinary countable sums, precisely delimiting the new contribution.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib checkers are deposited in this directory (testing exact discrete/rational finite models of the norm, dyadic sign splitting, endpoints, varying-exponent power squeezing, AL strong exposure, and moving-summand $p$-energy; infinite-dimensional quantifiers are proved analytically in `proof.md`):

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_rueda_zoca_2607_13788v1_uniform_d2p.py` | 9,374 | `aa8175b99b6b0ab4cccf22da8576cd80f0da56ce22ca2ce2739de9e156f91c9f` | Exact rational finite signed-ball, weak-witness, additivity, and exposure checks (`77 B`, SHA-256 `24ee5d1bf6f28601...`) + **`44/44`** physical single-line mathematical mutants killed in both modes (`mutations`, `129 B`, SHA-256 `fd5303873d9bed0b...`) |
| `verify_rueda_zoca_2607_13788v1_referee.py` | 16,098 | `029664a865aeab06c9c28a6d9d8dd1fa93fe49f2edb7f00487144846c5a0c1f1` | Clean-room finite rational checks across 2,835 sublevel & 13,668 triangle configs, 420 splitting/Cauchy–Schwarz checks, 90 endpoint configs, 42 power-squeeze & 249 AL-ball checks, 882 outer moving-summand slice witnesses + **`20/20`** physical single-line mathematical mutants killed (`216 B`, SHA-256 `8bd91d1567efd98a...`) |

Total independent dual-mode physical single-line mathematical mutations killed across both verifiers: **`64 / 64`** (`0` survivors).

```sh
python -B -S verify_rueda_zoca_2607_13788v1_uniform_d2p.py
python -B -S -O verify_rueda_zoca_2607_13788v1_uniform_d2p.py
python -B -S verify_rueda_zoca_2607_13788v1_uniform_d2p.py mutations
python -B -S -O verify_rueda_zoca_2607_13788v1_uniform_d2p.py mutations
python -B -S verify_rueda_zoca_2607_13788v1_referee.py
python -B -S -O verify_rueda_zoca_2607_13788v1_referee.py
```

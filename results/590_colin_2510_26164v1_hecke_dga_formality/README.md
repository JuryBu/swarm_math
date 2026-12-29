# Formality of the Differential Graded Hecke Algebra of a Disk in Arbitrary Characteristic

## Problem Statement

In Section 6.1 of *Towards a symplectic Khovanov homology for links in fibered 3-manifolds* ([arXiv:2510.26164v1](https://arxiv.org/abs/2510.26164v1)), V. Colin, K. Honda, and Y. Tian define the differential graded Hecke algebra $R_n$ over a field $F$ with nonzero parameter $b = \hbar$ and recursively construct degree-one cocycles $h_{n,1}, \dots, h_{n,n}$ (Definition 6.1.8). **Conjecture 6.1.12** asks to prove that $h_{n,1}, \dots, h_{n,n}$ satisfy the strict chain-level exterior relations $h_{n,i}^2 = 0$ and $h_{n,i} h_{n,j} + h_{n,j} h_{n,i} = 0$, and that the resulting unital DGA map $\Lambda_F(u_1, \dots, u_n) \to R_n$ is a quasi-isomorphism (establishing formality of $R_n$).

## Main Result

We prove Conjecture 6.1.12 for **every $n \ge 1$, every nonzero $b$, and every ground field $F$, including characteristic two** ([proof.md](proof.md)):

1. **Baxterized row conjugation & support stabilization:** Setting $B_i(t) = 1 + t T_i$, $C(t) = 1 + b t - t^2$, $P_n(t) = B_1(t) \cdots B_{n-1}(t)$, and $X_n(t) = P_n(t)^{-1} x_1 P_n(t)$ collapses the four-term recursion to the exact polynomial identity $\sum_{i=1}^{2n-1} h_{n,i} t^{i-1} = C(t)^{n-1} X_n(t)$. The normalized coefficients $g_r = [t^r] X_n(t) \in R_{r+1}$ stabilize for all $n \ge r + 1$ and satisfy $d g_r = 0$, while clarifying that the unnormalized generators obey the unitriangular shift $h_{n,i} = h_{n-1,i} + b h_{n-1,i-1} - h_{n-1,i-2}$ ($1 \le i < n$, e.g. $h_{3,2} = h_{2,2} + b x_1 \ne h_{2,2}$) rather than literal equality.
2. **Two-row Yang–Baxter exchange over $\mathbb{Z}[b]$:** Using the polynomial Hecke Yang–Baxter relation with formal group parameter $a = (t - u)/(1 + b u)$, the two-row exchange $B_1(a) Q_n(t) P_n(u) = Q_n(u) P_n(t) B_n(a)$ conjugates the two-strand boundary identity $\{x_1, B_1(a)^{-1} x_1 B_1(a)\} = 0$ into $\{X_n(u), B_n(a)^{-1} X_n(t) B_n(a)\} = 0$. Taking $n \ge \max(r,s) + 2$ places the terminal crossing $B_n(a)$ outside the support of $[t^{\le s}] X_n(t)$, yielding $\{g_r, g_s\} = 0$.
3. **Characteristic-free strict square-zero & formality:** Extracting $[t^{2r}] X_n(t)^2 = 0$ gives $g_r^2 = -\sum_{0 \le i < r} \{g_i, g_{2r-i}\} = 0$ **without dividing by two**, establishing strict chain-level exterior relations in every characteristic (including $\operatorname{char}(F) = 2$). An explicit endpoint-filtration cohomology calculation over an arbitrary field confirms that the induced DGA map $H(R_n) \to R_n$ is a quasi-isomorphism.

## Independent Exact Verification

Two independent, zero-shared, 100% offline pure Python 3.9 standard-library exact algebraic verifiers construct the PBW algebra $R_n$ over $\mathbb{Z}[b]$, $\mathbb{F}_2$, and $\mathbb{F}_3$ from scratch, verify all defining relations, Leibniz law, $d^2 = 0$, identities (1)–(9) as exact bivariate polynomials (30,127 checks in the independent verifier), low-rank full cohomology dimensions ($2, 4, 8$ for $n = 1, 2, 3$ over $\mathbb{F}_2, \mathbb{F}_3$), and kill all single-line physical mathematical mutations:

| Script | SHA-256 | `-B -S` & `-B -S -O` stdout (byte-identical) | `--mutate` physical kills |
|---|---|---|---|
| [verify_colin_rk_dga_formality.py](verify_colin_rk_dga_formality.py) | `e7713cc75b0e4db9...` | `350 B`, SHA-256 `48305e2698ac89ba...` | `32/32` (`-B -S` / `-O` byte-identical, `0 B` stderr) |
| [verify_independent_colin_rk_dga.py](verify_independent_colin_rk_dga.py) | `bec856522719fe89...` | `615 B`, SHA-256 `c4e4ec361759d212...` | `33/33` (`-B -S` / `-O` byte-identical, `0 B` stderr) |

```bash
python -B -S verify_colin_rk_dga_formality.py --mutate
python -B -S verify_independent_colin_rk_dga.py --mutate
```

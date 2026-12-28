# Pontryagin Classes on Oriented Lee–Szczarba Covers (Resolution of Bustamante–Reyes–Riolo Conjecture 6.15)

## Problem Statement

Let $X_n$ be the Lee–Szczarba flat $n$-manifold and $Y_n \to X_n$ its orientation double cover. In *Stably tangential strict hyperbolization* ([arXiv:2604.05956v2](https://arxiv.org/abs/2604.05956v2)), Bustamante, Reyes, and Riolo verified that the mod-2 reduction of the $i$-th Pontryagin class $p_i(Y_n)$ is nonzero for $i=1$ ($n \ge 8$) and $i=2$ ($n \ge 16$) in Corollary 6.14(3),(5), and formulated **Conjecture 6.15**: for every $i \ge 1$, $\rho_2 p_i(Y_n) \ne 0$ whenever $n \ge 8i$.

## Main Results (`proof.md`)

1. **Resolution of Conjecture 6.15 and linear improvement (Theorem 2)**: For all $i \ge 1$, $\rho_2 p_i(Y_n) \ne 0$ whenever $n \ge U(i) := \min(8i, 6i+5)$, strictly improving the conjectured $8i$ bound for every $i \ge 3$ via a balanced tensor product $R \otimes_{K[t]} P$ with a graded $K[t]$-module projection onto $K[t]/(t^4)$.
2. **Asymptotically sharp leading constant (Theorem 3)**: Using swap-invariant doubled Catalan blocks $R = C \otimes C$ coupled with a Frobenius binary-run buffer $P = A_{q+h-2}$, the minimal dimension $n_0(i)$ of nonvanishing satisfies
   \[
   n_0(i) = 4i + O(\sqrt{i}), \qquad \lim_{i \to \infty} \frac{n_0(i)}{i} = 4.
   \]
3. **Exact sharp low-degree thresholds & complementary-degree boundary certification (§3)**:
   - $n_0(1) = 8$, $n_0(2) = 16$, $n_0(3) = 23$, $n_0(4) = 27$, and $30 \le n_0(5) \le 33$ (via a shifted-buffer construction $A_6 \otimes A_5$ for the upper bounds and exact complementary-degree kernel bases showing $0/4$ odd pairings at $n=15$, $0/1228$ at $n=22$, and $0/34$ at $n=26$).
   - Exact finite arithmetic formula for $n_0(i)$ in all degrees, explicit Gröbner basis of $B_m = A_m/(L)$, and self-contained recursive decision pseudocode.
4. **Erratum and geometric repair for Proposition 6.13 (§1)**: We prove that the square-free monomial basis in $n-2$ variables asserted in Proposition 6.13 of `arXiv:2604.05956v2` is linearly dependent for every $n \ge 4$ (e.g., $x_1 x_2 = 0$ at $n=4$), while supplying a self-contained Leray–Hirsch + Gysin geometric proof that the quotient presentation $B_{n-1} = A_{n-1}/(L)$ itself holds.
5. **Simultaneous hyperbolic torsion Pontryagin classes (Corollary 4)**: For every $k \ge 1$ and $n \ge N(k) = \max_{1 \le j \le k} n_0(j) = 4k + O(\sqrt{k})$ (in particular $n \ge \min(8k, 6k+5)$), there exist closed orientable real hyperbolic $n$-manifolds with $\rho_2 p_i(M) \ne 0$ simultaneously for $1 \le i \le k$ in infinitely many arithmetic and infinitely many nonarithmetic commensurability classes.

## Verification Artifacts

Two completely independent, zero-shared-code pure Python 3.9 standard-library exact integer verifiers are included:

- `verify_brr_2604_05956v2_oriented_ls_pontryagin.py`: Verifies the holonomy ring relations, Proposition 6.13 counterexamples ($n=4..7$), $15$-mask seed functional on $B_7^4$, Theorem 2 & Theorem 3 detectors, shifted-buffer detectors ($n=27,33$), exact arithmetic formula $Z(m,4i)$, reciprocal Hilbert check, complementary-degree vanishings ($n=7,15,22,25,26,29$), and `--mutations` (`36/36` single-line mathematical mutations killed identically in `-B -S` and `-B -S -O`).
- `verify_brr_2604_05956v2_referee.py`: Independent clean-room verifier reproducing all boundary quotient dimensions and complementary-degree kernel pairings (`n=15: 0/4`, `n=16: 92/202`, `n=22: 0/1228`, `n=25: 0/0`, `n=26: 0/34`, `n=29: 0/0`) plus block detectors and `--mutations` (`34/34` single-line mutations killed identically in `-B -S` and `-B -S -O`).

### Reproduction

```sh
python -B -S verify_brr_2604_05956v2_oriented_ls_pontryagin.py
python -B -S -O verify_brr_2604_05956v2_oriented_ls_pontryagin.py
python -B -S verify_brr_2604_05956v2_oriented_ls_pontryagin.py --mutations

python -B -S verify_brr_2604_05956v2_referee.py
python -B -S -O verify_brr_2604_05956v2_referee.py
python -B -S verify_brr_2604_05956v2_referee.py --mutations
```

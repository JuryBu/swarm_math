# Eventual Betti Recurrence Characterization of Golod Rings and Strict Serre Radius Gap

## Problem Statement

Let $(R, \mathfrak{m}, k)$ be a Noetherian local ring of embedding dimension $e$ and depth $t$ ($c = e - t$), with Koszul homology dimensions $h_j(R) = \dim_k H_j(K^R)$ and Serre denominator $D(t) = 1 - \sum_{j=1}^e h_j(R) t^{j+1}$. In *On direct summands of syzygies of the residue field of a local ring* ([arXiv:2510.24220v1](https://arxiv.org/abs/2510.24220v1), Section 3), Đ. T. Cường and T. Kobayashi pose:

- **Question 3.11:** If there exists *some* integer $m \ge 1$ such that $\Omega_R^{e+1+m} k \cong \bigoplus_{j=1}^c (\Omega_R^{e-j+m} k)^{\oplus h_j(R)}$, must $R$ be Golod?
- **Question 3.12:** If $\Omega_R^{n+1} k \in \operatorname{add}(\Omega_R^0 k, \dots, \Omega_R^{n-1} k)$ for some $n \ge e$, must $R$ be Golod?

## Main Results

We completely resolve **Question 3.11 affirmatively for every Noetherian local ring**, establish a **strict convergence-radius gap** for non-Golod rings, and prove three structural results (including the **complete Gorenstein case**) toward Question 3.12 ([proof.md](proof.md)):

1. **Eventual Betti recurrence criterion (Theorem 1 & Corollary 2 — resolves Question 3.11):** For every Noetherian local ring $R$, $R$ is Golod $\iff D(t) P_k^R(t) \in \mathbb{Z}[t] \iff b_d = \sum_{j=1}^e h_j(R) b_{d-j-1}$ for all sufficiently large $d$. In particular, a single shifted syzygy isomorphism for any $m \ge 1$ forces $R$ to be Golod. The proof saturates every tail Koszul diagonal simultaneously to show that a single high syzygy $M = \Omega_R^s k$ satisfies $D(t) P_M(t) = H_M(t)$ (a nonzero Golod module), whence hyperhomology cancellation gives Golodness of $R$.
2. **Bounded-window recurrence deficit & strict Serre radius gap (Proposition 3):** Whenever $R$ is not Golod, letting $q \ge 1$ be the first nonzero index of $E(t) = (1+t)^e - D(t) P_k^R(t)$ with $\epsilon = [t^q] E(t) > 0$, the recurrence deficits $d_n = \sum h_j(R) b_{n-j-1} - b_n \ge 0$ satisfy $\epsilon b_s \le \sum_{i=0}^q b_{q-i} d_{s+i}$ for all $s \ge e + 2$. Summing this window bound forces the radius of convergence of $P_k^R(t)$ to be **strictly larger** than the unique positive real root $\rho$ of $D(t)$, without assuming rationality of $P_k^R(t)$.
3. **Partial results & honest boundary for Question 3.12 (Propositions 4 & 5):** We establish a weight-zero graded face obstruction (showing that Examples 2.2–2.4 of [1] do not satisfy the hypothesis of Question 3.12), reduce Question 3.12 to complete depth-zero rings over arbitrary (including finite) residue fields via generalized prime avoidance (Stacks Tag 00DS), and prove Question 3.12 affirmatively for **all Gorenstein local rings**. The general non-Gorenstein case of Question 3.12 remains open.

## Independent Exact Verification

Two independent, zero-shared, 100% offline pure Python 3.9 standard-library exact rational/integer verifiers check short monomial rings, exact minimal free resolution differential matrices and Berglund simplicial denominators on 8 local rings (including Examples 2.2–2.4 through $\beta_6 = 1{,}912$ and $\beta_5 = 144$), Koszul homology $H_{Z_s} \preceq U_s$, bounded-window deficit bounds (1), Bernstein-certified strict radius gap witnesses, weight-zero face ranks, and single-line physical mathematical mutations:

| Script | SHA-256 | `-B -S` & `-B -S -O` stdout (byte-identical) | `--mutate` physical kills |
|---|---|---|---|
| [verify_cuong_golod_syzygy_summands.py](verify_cuong_golod_syzygy_summands.py) | `100489a949e4c61c...` | `129 B`, SHA-256 `a929c8c65cc3bc80...` | `29/29` (`-B -S` / `-O` byte-identical, `0 B` stderr) |
| [verify_independent_cuong_golod.py](verify_independent_cuong_golod.py) | `541df1df987e1b78...` | `1174 B`, SHA-256 `1c57c9da5cee354b...` | `32/32` (`-B -S` / `-O` byte-identical, `0 B` stderr) |

```bash
python -B -S verify_cuong_golod_syzygy_summands.py --mutate
python -B -S verify_independent_cuong_golod.py --mutate
```

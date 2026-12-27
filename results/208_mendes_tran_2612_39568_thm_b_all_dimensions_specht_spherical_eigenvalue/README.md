# Removing the d >= 10 Threshold in Mendes--Tran Theorem B (First S_d-Invariant Spherical Eigenvalue for All d >= 1, n >= 3)

- **Target problem**: Ricardo A. E. Mendes and Bach Tran (`arXiv:2612.39568v1`, Theorem B, p. 2): for every orthogonal representation of the symmetric group $S_d$ on $\mathbb{R}^n$ with $d \ge 10$ and $n \ge 3$, the first positive $S_d$-invariant Laplacian eigenvalue on $S^{n-1}$ satisfies $\lambda_1(S^{n-1}, S_d) \le 4(n + 2)$.
- **Status & honest scope**:
  - **Complete removal of the $d \ge 10$ hypothesis**: Theorem B holds unconditionally for **all** $d \ge 1$ and $n \ge 3$, without assuming faithfulness.
  - **Sharpness**: For the chiral octahedral rotation group $S_4 \subset \mathrm{SO}(3)$ ($d = 4, n = 3$), there are no non-radial invariant polynomials of degrees $1, 2, 3$, while $x^4 + y^4 + z^4$ is invariant, so the bound $4(n + 2) = 20$ is attained with equality.
  - **Caveats**: This removes the low-$d$ threshold for $S_d$ representations only; it does not extend the constant $4(n + 2)$ to arbitrary finite groups.

## Proof Overview

1. **Reducible case & $d \le 3$**: If the orthogonal representation of $S_d$ on $\mathbb{R}^n$ ($n \ge 3$) is reducible, the squared norm of orthogonal projection onto a proper nonzero invariant subspace is a non-radial $S_d$-invariant quadratic polynomial, yielding a non-constant invariant spherical harmonic of degree $j \in \{1, 2\}$ and eigenvalue $j(j + n - 2) \le 2n < 4(n + 2)$. Since $S_1, S_2, S_3$ have no irreducible real representations of dimension $\ge 3$, every action with $d \le 3$ and $n \ge 3$ is reducible.
2. **Exact hook-length average-gap criterion for $4 \le d \le 9$**: For an irreducible real Specht module $V_\lambda$ of dimension $f = n \ge 3$, set $N = \binom{d}{2}$, $R = \sum_i \binom{\lambda_i}{2}$, and $C = \sum_j \binom{\lambda'_j}{2}$. By Mendes--Tran (pp. 6--8, which hold for all $d \ge 2$ without threshold), the transposition trace is $t = f(R - C)/N$, the quartic invariant $Q(x) = \sum_\tau \langle x, \tau x\rangle^2$ has spherical average $N(2f + t^2)/(f(f + 2))$, and polytabloid evaluation (together with sign-tensoring to $\lambda'$) gives a unit vector with $Q(x) \ge \max(R, C)$. Thus $Q$ is non-radial—producing an invariant spherical harmonic of degree $0 < j \le 4$ and eigenvalue $\le 4(n + 2)$—whenever the exact integer gap
   $$\delta(\lambda) = \max(R, C)\,N(f + 2) - f(R - C)^2 - 2N^2 > 0.$$
3. **Exhaustive low-degree verification**: Retaining exact hook-length dimensions $f = d! / \prod h_{i,j}$ (rather than the crude bound $f \ge d - 1$ used for $d \ge 10$) shows $\delta(\lambda) > 0$ for all $77$ irreducible Specht modules with $f \ge 3$ across $4 \le d \le 9$:

| $d$ | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| Irreducible partitions with $f \ge 3$ | 0 | 2 | 5 | 9 | 13 | 20 | 28 |
| Minimum integer gap $\delta(\lambda)$ | — | 6 | 40 | 135 | 462 | 924 | 1656 |

(The two $2$-dimensional Specht modules $(2, 1)$ and $(2, 2)$ have $\delta = -6, -24$, which only occur for $n = 2$ or as summands of reducible $n \ge 3$ actions already covered in Step 1.) Combining with Mendes--Tran for $d \ge 10$ proves $\lambda_1(S^{n-1}, S_d) \le 4(n + 2)$ for all $d \ge 1, n \ge 3$.

## Independent Verification

Run with Python 3.9+ (pure standard library, offline):

```sh
python -B -S verify_mendes_tran_all_dim_specht_gap.py
python -B -S -O verify_mendes_tran_all_dim_specht_gap.py
```

Verified byte-identically in both `-B -S` and `-B -S -O` modes on native Windows CPython 3.9 (`rc = 0`, `stderr = 0 B`, `stdout = 122 B`, `SHA-256 = 37061297289a86af451ae3b5c0f7bb07162ed135e5ce9969f198bbb3ff2b5b47`): enumerates all partitions of $d = 3 \dots 9$, verifies $\sum f^2 = d!$ and $\delta(\lambda) > 0$ for all $77$ modules with $f \ge 3$, verifies directly over the $24$ rotation matrices of the chiral octahedral group that degrees $1, 2, 3$ have no non-radial invariants while degree $4$ yields eigenvalue $20$, and rejects all $6/6$ physical source-code mutations.

## Priority & Attribution Note

This directory was committed to the public repository at `46aa046a` on `2026-12-25T05:40:51Z`. An external-priority audit as of 2026-12-27 UTC identified a subsequent independent convergent preprint by **Henry Chan Jung**, *The First Invariant Eigenvalue of a Sphere Under Symmetric, Alternating, and Classical Weyl Groups*, Zenodo `10.5281/zenodo.25641868` (v1.0.0 created `2026-12-25T21:52:49Z`, `+58,318 s` / 16.20 hours later; v1.0.1 `10.5281/zenodo.25662358`, `2026-12-26T16:41:47Z`), whose Theorem 2 independently removes the $d \ge 10$ hypothesis in Mendes--Tran Theorem B via the same finite $77$-partition check for $3 \le d \le 9$ and further extends the analysis to alternating groups $A_d$ (identifying the icosahedral exception $A_5 \subset \mathrm{SO}(3)$ with $\lambda_1 = 42$) and classical Weyl groups $B_d, D_d$. In addition, an earlier version of this README miswrote the second author's given-name initial of `arXiv:2612.39568v1` as "T. Tran"; the second author is **Bach Tran** (University of Oklahoma).

## References

- Ricardo A. E. Mendes and Bach Tran, *On the first eigenvalue of a sphere invariant under a compact or symmetric group*, `arXiv:2612.39568v1` (`2026-12-23`), Theorem B (p. 2), Theorem 4 (p. 6), Lemma 5 (pp. 6--7), and Lemma 6 (pp. 7--8).
- Henry Chan Jung, *The First Invariant Eigenvalue of a Sphere Under Symmetric, Alternating, and Classical Weyl Groups*, Zenodo `10.5281/zenodo.25641868` (`2026-12-25T21:52:49Z`, v1.0.0; concept doi:10.5281/zenodo.25641867) -- independent post-commit convergent proof of the all-$d$ $S_d$ bound with extensions to $A_d, B_d, D_d$.

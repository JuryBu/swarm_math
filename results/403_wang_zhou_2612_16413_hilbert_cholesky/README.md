# All-Order Proof of the Wang–Zhou Cholesky Decomposition Conjecture for Odd Tangent Chern Characters on Hilbert Schemes of Points (`arXiv:2612.16413v1/v2`, Conjecture 2)

## Problem Resolved

In *Hilbert schemes, Chern characters of tangent bundles, and quasimodular forms* ([arXiv:2612.16413v1](https://arxiv.org/abs/2612.16413v1), [v2](https://arxiv.org/abs/2612.16413v2), Conjecture 2, p. 36), Z.-L. Wang and J. Zhou conjectured that for every $m \ge 1$ the universal coefficient matrix $(C_{ik})_{1\le i,k\le m}$ governing the pairing
$$A_{ik}(S) = \int_{S^{[i+k-1]}} \mathrm{ch}_{2i-1}(TS^{[i+k-1]})\,\mathrm{ch}_{2k-1}(TS^{[i+k-1]}) = K_S^2\,C_{ik}$$
is strictly positive definite and admits the explicit Cholesky factorization $C = L L^{\mathsf t}$ with
$$L_{ij} = \frac{(-1)^{i+j}\binom{2i-1}{i-j}^2\sqrt{2j-1}}{(2i-1)!} \qquad (1 \le j \le i).$$

## Main Results

- **Theorem 1 (All-order proof of Conjecture 2 & normalization resolution):** For every smooth projective complex surface $S$ and all $i,k \ge 1$, $A_{ik}(S) = K_S^2 C_{ik}$ holds identically with $C = L L^{\mathsf t}$ (and for the half-normalized convention $B = A/(2K_S^2)$ appearing in Section 5.1 of [1], the exact Cholesky factor is $L/\sqrt{2}$ rather than $L$). In particular, every finite leading section $C_{[m]}$ is strictly positive definite with $\det C_{[m]} = \prod_{i=1}^m (2i-1)/((2i-1)!)^2$.
- **Geometric reduction & infinite-wedge mechanism:** Taking the derivative transverse to the symplectic torus $a+b=0$ in the connected affine-plane vertex (backed both by [1, Cor. 3.1] and by an independent proper Hilbert–Chow coordinate-axis pole argument plus $\mathbb{P}^1\times\mathbb{P}^1, \mathbb{P}^2$ Laurent elimination and ordinary EGL universality) identifies $C_{ik} = (-1)^{i+k}[\theta^{i+k-1}]\operatorname{Cov}_\theta(H_i, H_k)$ for Poissonized Plancherel even hook moments. Filtering the coherent infinite-wedge action on the Chen–Möller–Zagier hook character shows that only single-oscillator odd modes survive at top degree, each contributing $I_0(2u)I_{2j-1}(2u)/u$, whose $[u^{2i-1}]$ coefficient yields $b_{ij} = \binom{2i-1}{i-j}^2/(2i-1)!$ via Vandermonde's identity.
- **Theorem 4 (Closed-form finite-sum inverse & strict sign alternation):** Using Neumann's monomial expansion and the reciprocal Bessel numbers $A_r = (r!)^2 a_r$ of $J_0(2\sqrt{x})^{-1}$ (Carlitz 1955), we obtain an explicit finite-sum formula for $T^{-1}$ and prove strict positivity of $a_r$ via the Riccati identity $Dp = x + p^2$, giving another proof of strict alternating integrality ([1, Prop. 5.2]).
- **Three textual corrections to `arXiv:2612.16413v1/v2`:**
  1. Factor-of-2 discrepancy between Theorem 1.4 ($A_{ik}=B_{ik}K^2$) and Section 5.1 ($B_{ik}=A_{ik}/(2K^2)$);
  2. Two omitted mixed terms in the five-variable display of Corollary 5.1 (p. 36): $+7x_1x_9q^5/160$ and $-217x_3x_9q^6/2880$ in $F_{q,1}/K^2$;
  3. Index correction in Corollary 5.2 (p. 37; v1 L1425 / v2 L1440): $(L^{-1})_{ij} = \sqrt{2i-1}\,K_{ij}$ carries the **row** square root $\sqrt{2i-1}$ rather than the column square root $\sqrt{2j-1}$ (e.g. $(L^{-1})_{21} = 3\sqrt{3}$).

## Files

- `proof_wang_zhou_2612_16413_hilbert_cholesky.md`: Complete self-contained English proof incorporating full literature attributions (Ellingsrud–Göttsche–Lehn, Chen–Möller–Zagier, Okounkov–Pandharipande, Panova, Carlitz, DLMF).
- `verify_wang_zhou_2612_16413_hilbert_cholesky.py`: Zero-float, pure Python 3.9+ standard-library verification script checking $\mathbb{P}^2$ compact localization through $N=12$ (18,239 partition triples, 42 unordered pairs), second weight specialization through $N=9$, affine hook covariance through $N+1$, Bessel/Vandermonde/Neumann/Riccati identities, and physical source mutations in both `-B -S` and `-B -S -O` modes.

## Independent Verification

Run with Python 3.9+ (standard library only):

```bash
python -B -S verify_wang_zhou_2612_16413_hilbert_cholesky.py
python -B -S -O verify_wang_zhou_2612_16413_hilbert_cholesky.py
```

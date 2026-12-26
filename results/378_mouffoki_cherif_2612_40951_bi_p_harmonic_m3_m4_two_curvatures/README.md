# Local Minimality of Euclidean Bi-$p$-Harmonic Hypersurfaces in $\mathbb{R}^4$, $\mathbb{R}^5$ ($\le 3$ Principal Curvatures), and All Dimensions ($\le 2$ Principal Curvatures) (`arXiv:2612.40951v1`, Conjecture 2.1)

## Overview

In *Bi-$p$-Harmonic Submanifolds of Space Forms* (`arXiv:2612.40951v1`, Conjecture 2.1), K. Mouffoki and A. Mohammed Cherif conjecture that for every real $p \ge 2$, every bi-$p$-harmonic hypersurface $M^m \hookrightarrow \mathbb{R}^{m+1}$ is minimal, having established the Euclidean surface case $m=2$ (Theorem 2.6).

This directory proves Conjecture 2.1 unconditionally across three major regimes for **every real $p \ge 2$** (with no compactness, completeness, global orientability, or global constant-multiplicity assumptions):

1. **Theorem 1 (Full 3D Resolution in $\mathbb{R}^4$):** Every 3-dimensional bi-$p$-harmonic hypersurface $M^3 \hookrightarrow \mathbb{R}^4$ is minimal for all real $p \ge 2$ (generalizing Hasanis--Vlachos 1995 and Defever 1998 from $p=2$ to all nonlinear $p > 2$).
2. **Theorem 2 (All Dimensions, At Most Two Principal Curvatures, Arbitrary Multiplicities):** For every $m \ge 2$ and real $p \ge 2$, every bi-$p$-harmonic hypersurface $M^m \hookrightarrow \mathbb{R}^{m+1}$ with at most two distinct principal curvatures at each point is minimal (ruling out repeated gradient eigenblocks via Codazzi and resolving both the resonant parabola $2p = (m-2)^2$ and the non-resonant branch via exact $\mathbb{Q}[m,p]$ factorization).
3. **Theorem 3 (4D Resolution with At Most Three Principal Curvatures):** Every 4-dimensional bi-$p$-harmonic hypersurface $M^4 \hookrightarrow \mathbb{R}^5$ with at most three distinct principal curvatures at each point is minimal for all real $p \ge 2$.
4. **Corollary 4 (Two-Curvature CMC Rigidity in Arbitrary Space Forms):** In any real space form $N^{m+1}(c)$ ($m \ge 2$, $p \ge 2$), every bi-$p$-harmonic hypersurface with at most two distinct principal curvatures is locally CMC (hence minimal whenever $c \le 0$, and subject to the proper-CMC characterization of Mouffoki--Cherif 2023 when $c > 0$).

### Proof Architecture & Honest Scope
- On any regular gradient patch with two transverse curvature blocks of sizes $(r,t)$, differentiating the normal leaf equation $D^2 = P + TU$ produces a degree-6 leafwise polynomial in $D$ with nonvanishing leading coefficient $1/(nT)$, forcing transverse principal curvatures to be constant on each level leaf without assuming $e_i(x)=e_i(y)=0$.
- The mixed Gauss identity $uv = -xy$ reduces the $xy \ne 0$ regime to a quadratic polynomial $F$ and its derivative $G$ along a polynomial vector field; the single formal specialization $X = -1$ of their padded $5\times 5$ Sylvester resultant is strictly negative across the entire interval $a \in [1/3, 1)$ for both $(r,t)=(1,1)$ and $(r,t)=(1,2)$ (avoiding the $a=3/4$ degeneracy of $X=1/2$), while $xy=0$ is closed directly.
- Four or more distinct principal curvatures in dimension $m \ge 4$ for $p > 2$ (as well as non-CMC three-curvature hypersurfaces in curved space forms $c \ne 0$) remain open.

## Files
- [proof.md](proof.md): Complete standalone paper with full differential-geometric derivations, exact $\mathbb{Q}[m,p]$ and Sylvester resultant factorizations, and complete literature attributions.
- [verify_bi_p_harmonic_m3.py](verify_bi_p_harmonic_m3.py): Zero-float, stdlib-only exact rational polynomial and 5x5 Sylvester resultant verification script (`9/9` physical source mutations killed in both `-B -S` and `-B -S -O` modes).

## Verification
```bash
python -B -S verify_bi_p_harmonic_m3.py
python -B -S -O verify_bi_p_harmonic_m3.py --mutate
```

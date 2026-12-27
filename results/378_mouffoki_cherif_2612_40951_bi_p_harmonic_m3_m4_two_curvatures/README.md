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

## Priority & Attribution Note

- **Audited commit**: `dabd212cd02e074ee2e3c93f628e02ca857f2214` (`2026-12-26T20:33:47Z`), addressing Conjecture 2.1 of K. Mouffoki and A. Mohammed Cherif, *Bi-$p$-Harmonic Submanifolds of Space Forms*, `arXiv:2612.40951v1` (`2026-12-24T13:11:28Z`).
- **Priority & classical $p=2$ antecedents**: No prior external resolution of Conjecture 2.1 for nonlinear $p > 2$ in $\mathbb{R}^4$ ($m=3$), $\mathbb{R}^5$ ($m=4$, $\le 3$ distinct principal curvatures), or $\mathbb{R}^{m+1}$ ($\le 2$ distinct principal curvatures) was found across S1-S10 as of `2026-12-27` UTC. In addition to Dimitrić (1992), Hasanis-Vlachos (1995), Defever (1998), and Fu (2015), classical $p=2$ attributions should explicitly cite **B.-Y. Chen**, *Some open problems and conjectures on submanifolds of finite type*, Soochow J. Math. **17** (1991), 169-188 (the original Euclidean biharmonic conjecture), **G. Y. Jiang** (*Chinese Ann. Math. Ser. A* **7** (1986), 389-402), **R. Caddeo, S. Montaldo, and P. Piu** (*Contemp. Math.* **288** (2001), 286-290), and **A. Balmuş, S. Montaldo, and C. Oniciuc**, *Classification results for biharmonic submanifolds in spheres*, Israel J. Math. **168** (2008), 201-220 (`doi:10.1007/s11856-008-1064-4`) & *Math. Nachr.* **283** (2010), 1696-1705 (establishing $p=2$ CMC rigidity for hypersurfaces with at most two distinct principal curvatures in arbitrary space forms, generalized to all $p \ge 2$ in Corollary 4).
- **Bibliographic corrections applied to `proof.md` References `[9]` and `[10]`**:
  - Ref. `[9]` (`arXiv:2111.12003`) exact published citation: A. Mohammed Cherif and K. Mouffoki, *$p$-Biharmonic hypersurfaces in Einstein space and conformally flat space*, Bull. Korean Math. Soc. **60** (2023), no. 3, 705-715 (`doi:10.4134/BKMS.b220347`).
  - Ref. `[10]` (`doi:10.46298/cm.10289`) exact title and pagination: K. Mouffoki and A. Mohammed Cherif, *On the $p$-biharmonic submanifolds and stress $p$-bienergy tensors*, Communications in Mathematics **31** (2023), no. 1, **117-129**.

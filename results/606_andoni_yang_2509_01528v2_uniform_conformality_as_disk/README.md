# Round Small Spheres and Asymptotic Similarities on the Disk

## Overview

This directory contains a complete affirmative resolution in the unit-disk setting of both open problems posed in Section 4 of Y. Andoni and S. Yang, *On asymptotically symmetric embeddings and conformal maps* (*Mathematika* **72** (2026), no. 3, e70112; `arXiv:2509.01528v2`).

## Main Results

1. **Equivalence of uniform conformality, weak asymptotic symmetry, and full asymptotic symmetry on the unit disk (Theorem):** For *any* topological embedding `f: D -> C` of the Euclidean open unit disk `D` into the complex plane (with no a priori global quasisymmetry, bounded-image, boundary-extension, or orientation hypothesis), the following three conditions are equivalent:
   - (1) Uniform conformality: `H_f(x, r) -> 1` as `r -> 0+`, uniformly in `x in D` (where `H_f(x, r)` is computed over the relative sphere `{y in D : |y - x| = r}`);
   - (2) Weak asymptotic symmetry (`AS` condition (1.4) at `t = 1`);
   - (3) Full asymptotic symmetry (`AS` condition (1.4) for every fixed `t > 0`).
2. **Necessity of symmetric quasidisks for uniform conformality:** When `f: D -> G` is a conformal bijection onto a bounded Jordan domain `G`, uniform conformality on `D` is equivalent to `partial G` being a symmetric quasicircle (asymptotically conformal curve), answering the necessity problem in Section 4 of Andoni and Yang.

## Proof Architecture

- **Elementary inscribed-ball estimates (§2):** Using only planar invariance of domain and compactness of closed balls, doubling bounds `M(p, 2s) <= (1 + K) M(p, s)`, `M(p, s) <= (K / (K + 1)) M(p, 2s)`, and neighbor transfer `M(q, s) <= 2(1 + K) M(p, s)` hold on interior balls.
- **Blow-up compactness & tangent-ball midpoint rigidity (§3):** Rescaling shrinking triples `(x_n, a_n, b_n)` to `U_n -> Omega = {Re z < lambda}` (`lambda in [0, infty]`) and anchoring at interior points `o = -3, o + i in Omega` gives equicontinuity via dyadic contraction `(2/3)^k` without any normal-family or quasisymmetry input. Disjoint inscribed target balls for tangent source balls force `F((u+v)/2) = (F(u)+F(v))/2`, whence `F` extends to a global planar similarity `S` (direct or opposite).
- **Recovery of moving boundary points (§4):** For `z_n in U_n -> z in partial Omega`, comparing `z_n` against leftward interior witnesses `w_n = c_j - |z_n - c_j|` from three noncollinear interior anchors `c_1, c_2, c_3 in Omega` over clipped relative spheres forces `F_n(z_n) -> S(z)` by trilateration, completing `(1) => (3)`.
- **Boundary correspondence (§5):** Combines with Andoni–Yang Theorem 1 / Theorem 3 and Brania–Yang Theorem 3.2 (with a self-contained short-arc check) and distinguishes Matsuzaki–Tao (`arXiv:2609.19733v1`), which treats a priori quasisymmetric maps on curves.

## Contents

- `manuscript.md`: Self-contained mathematical paper incorporating all independent referee revisions.
- `verify_uniform_conformality_as.py`: Primary offline pure-stdlib Python 3.9+ verifier (exact rational checks and 31 physical single-line mathematical mutation checks).
- `audit_verify_uniform_conformality_as.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier (exact rational checks across ball/ellipse/relative-sphere/half-plane/hull/Gram/trilateration/arc families and 32 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_uniform_conformality_as.py
python -B -S -O verify_uniform_conformality_as.py
python -B -S verify_uniform_conformality_as.py --mutate
python -B -S -O verify_uniform_conformality_as.py --mutate

python -B -S audit_verify_uniform_conformality_as.py
python -B -S -O audit_verify_uniform_conformality_as.py
python -B -S audit_verify_uniform_conformality_as.py --mutate
python -B -S -O audit_verify_uniform_conformality_as.py --mutate
```

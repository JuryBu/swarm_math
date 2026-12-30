# Górka–Kurowski Remark 7.5: Unconditional Completeness and Full-Norm Lipschitz Density for Test-Curve Newtonian Spaces

## Problem Statement

Przemysław Górka and Kacper Kurowski (*Annals of Functional Analysis* **17**, Article 47 (2026), DOI `10.1007/s43034-026-00519-8`, `arXiv:2407.13051v3`, VoR p. 64, Remark 7.5) asked for minimal assumptions on a metric measure space $(X,d,m)$ ensuring that the test-curve Newtonian spaces $\mathcal{N}^{1,p}_{TC}(X)$ and $\mathcal{N}^{1,p}_{\widehat{TC}}(X)$ are Banach spaces, and for sufficient and/or necessary conditions under which Lipschitz functions are dense in these spaces.

## Main Results

- **Unconditional Banach completeness, full-norm Lipschitz density, and canonical isometry (`manuscript.md`, Theorem & Sections 2–4)**: For *every* metric space $(X,d)$, *every* positive measure $m$ on a $\sigma$-algebra $\mathcal{A} \supseteq \mathcal{B}(X)$ (without completeness, separability, $\sigma$-finiteness, Borel regularity, or finiteness on balls), and every $1 \le p < \infty$, the canonical isometric inclusion $\mathcal{N}^{1,p}_{\widehat{TC}}(X) \hookrightarrow \mathcal{N}^{1,p}_{TC}(X)$ is a surjective isometry, both spaces are Banach spaces, and bounded, boundedly supported global Lipschitz functions belonging to them are dense in the *full* Sobolev norm.
- **Key mechanisms**:
  1. **Endpoint transfer (`Section 2`)**: Using the symmetrized variation cost $C_w$ of a BV test curve, pointwise convergence off $\{A=\infty\}$ transfers to both endpoints of every finite-$A$-cost curve without appealing to Borel null hulls or continuity on exceptional sets.
  2. **Difference-level Lipschitz approximation (`Section 3`)**: Single-jump tests yield Borel layers $\{g \le n\}$ and an $L^p$ Borel envelope $A = \max(g,|u|)$; applying the bounded pair-to-curve lemma (`[GK, Lemma 6.8]`, together with a self-contained finite-jump $\eta \downarrow 0$ verification correcting the $1/2$ printing slip on `[GK, p. 55]` while preserving the exact constant $18$) to the *difference* $U_j - U_k$ of clipped McShane extensions yields $\|u - U_k\|_N \le 74 \|A \mathbf{1}_{\{A>k\}}\|_p \to 0$, followed by bounded-support distance cutoff.
  3. **Sharp boundaries (`Section 5`)**: Explicit constructions show that bounded support cannot be strengthened to compact support (atomic measure on $(0,1)\cap\mathbb{Q}$), non-$\sigma$-finite non-Borel-regular measures support nontrivial Sobolev elements, and classical rectifiable-curve Newtonian spaces differ from test-curve spaces even on compact atomic spaces $\{0\}\cup\{1/n\}$ at $p=1$.

## Verification

Two independent zero-shared-code Python 3.9+ standard-library verifiers check finite-space exact moduli, multi-jump occupation symmetry, clipped McShane extensions, difference-level tail bounds, cutoff gradients, sharp counterexamples, and mutant rejections:

```bash
python -B -S verify_test_curve_sobolev.py
python -B -S -O verify_test_curve_sobolev.py
python -B -S verify_test_curve_sobolev.py --mutate
python -B -S independent_verify_test_curve_sobolev.py
python -B -S -O independent_verify_test_curve_sobolev.py
python -B -S independent_verify_test_curve_sobolev.py --mutate
```

## Files

- `manuscript.md`: Complete proof of the main theorem, self-contained Lemma 6.8 constant verification, and sharp boundary examples.
- `verify_test_curve_sobolev.py`: Primary exact rational verifier (12 ordered jumps, 252 4-point paths, dyadic $2^{-i}$ tail moments, 32 disjoint alternating pairs, 27/27 single-line physical mutants killed).
- `independent_verify_test_curve_sobolev.py`: Independent zero-shared-code verifier using a 5-point non-collinear metric space, $p=1,2,3$ moduli, signed oscillating $u(n)=(-1)^n n$ with $3^{-i}$ weights, full 441-pair cutoff verification, Lemma 6.8 $(8+1)\to 18$ and $2+18\cdot 4=74$ checks, and 24/24 physical mutants killed.

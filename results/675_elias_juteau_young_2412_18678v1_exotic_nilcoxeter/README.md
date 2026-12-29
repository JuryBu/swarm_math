# The Two Roundabout Relations in Affine Rank Two: Exact Hilbert Polynomial, Frobenius Property, and Non-Symmetry

## Summary

This directory resolves the $n = 3$ case (for **all** $m \ge 1$) of Conjecture 6.7 (`conj:justtheroundabout`) of Ben Elias, Daniel Juteau, and Benjamin Young, *Frobenius extensions and the exotic nilCoxeter algebra for $G(m,m,3)$*, *Trans. Amer. Math. Soc.* (2026), `doi:10.1090/tran/9757`, `arXiv:2412.18678v1` — proving unconditionally over $K = \mathbb{Q}(\zeta_{3m})$ (and $\mathbb{C}$) that the abstract quotient $A = N / (L, S)$ of the $\zeta$-twisted affine type-$\widetilde{A}_2$ nilCoxeter algebra by the clockwise and counterclockwise degree-$2m$ roundabout elements satisfies:

1. **Exact Palindromic Hilbert–Poincaré Polynomial & Dimension**:
   $$H_A(t) = (1 + t + t^2)(1 + t + \cdots + t^{2m-1})^2 = (1 + t + t^2)[2m]_t^2, \qquad \dim_K A = 12m^2,$$
   with unique top degree $4m$ of dimension $1$ and $A_{4m+1} = 0$ (extending the authors' computational verification for $m \le 20$ to all $m \ge 1$, while carefully distinguishing the abstract quotient $A$ from the smaller polynomial-operator image $\mathrm{NC}(m,m,3)$ of top degree $3m$).
2. **Frobenius Property**: The unique top-degree functional $T : A_{4m} \to K$ is nondegenerate on $A$, making $A$ a Frobenius algebra for every $m \ge 1$.
3. **Exact Nakayama Automorphism & Non-Symmetry**: The Nakayama automorphism is the degree-sign character $\nu(x_i) = -x_i$ ($T(x_i z) = -T(z x_i)$). Moreover, the unique top class lies in the commutator subspace $[A, A]$ via $[x_{j-2m}, G(2m-1, 2m-1, j)] = 2P_j \ne 0$, ruling out **any** symmetrizing linear functional (homogeneous or inhomogeneous); thus $A$ is Frobenius but **never symmetric**.

Key contributions:

1. **Pre-Quotient Normality of Both Roundabout Elements**: Proving $L x_i = \omega^{-1} x_{i+m} L$ and $S x_i = \omega x_{i-m} S$ ($\omega = \zeta^m$) directly in the twisted affine nilCoxeter algebra $N$ collapses the two-sided ideal $(L, S)$ to the vector-space sum $LN + NS$.
2. **Boundary Elimination & Top Hexagon**: In the folded-word basis $G(a,b,j)$, $LN + NS$ eliminates all coordinates outside $[0, 2m-1]^2$, deletes two axis elements in degree $2m$, kills degree $2m+1$ and above, and collapses the six remaining degree-$4m$ elements into a single 6-cycle $P_j = -\omega^2 Q_{j+1}, Q_j = -\omega^2 P_{j+1}$ of rank $5$, leaving the exact anti-cyclic top functional $T(P_j) = \omega^j, T(Q_j) = -\omega^j$.
3. **Two-Letter Socle Detection**: A complete two-letter detection argument for $h = 2m \ge 6$ (including the critical degree-$h$ colliding axis pair) plus a field-free support certificate for $h = 2, 4$ proves $J = \{x : T(xA) = 0\} = 0$.

## Contents

- `manuscript.md`: Complete, self-contained proof for all $m \ge 1$ with exact literature attribution for the classical $m=1$ Fomin–Kirillov cycle algebra (Blasiak–Liu–Mészáros, *J. Algebraic Combin.* **44** (2016)).
- `verify_exotic_nilcoxeter.py`: Exact offline pure-Python verifier in $\mathbb{Q}(\zeta_{3m})$ checking window representations, pre-quotient normality, exact dimensions, full-rank Frobenius pairings and non-cyclic entries for $m = 1 \dots 4$, and `24/24` physical single-line mutation kills.
- `independent_verify_exotic_nilcoxeter.py`: Independent zero-shared-code offline exact verifier using an upper-endpoint affine-window BFS basis and direct degree-by-degree two-sided ideal closure $I_d = \delta_{d,2m}\langle L,S\rangle + \sum_i(x_i I_{d-1} + I_{d-1} x_i)$ (without assuming normality), independently verifying dimensions, full pairing ranks `12, 48, 108, 192`, vanishing top coordinate of every symmetric functional for $m = 1 \dots 4$, and `29/29` physical single-line mutation kills.

## Verification

Run both independent verifiers under Python 3.9+ (pure standard library, offline, byte-identical under `-B -S` and `-B -S -O`):

```bash
python -B -S verify_exotic_nilcoxeter.py
python -B -S verify_exotic_nilcoxeter.py --mutate
python -B -S independent_verify_exotic_nilcoxeter.py
python -B -S independent_verify_exotic_nilcoxeter.py --mutate
```

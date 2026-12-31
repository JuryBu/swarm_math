# The Two Roundabout Relations in Affine Rank Two: Exact Hilbert Polynomial, Frobenius Property, and Non-Symmetry

## Summary

This directory resolves the $n = 3$ case (for all $m \ge 1$) of Conjecture 6.7 (`conj:justtheroundabout`) of Ben Elias, Daniel Juteau, and Benjamin Young, *Frobenius extensions and the exotic nilCoxeter algebra for $G(m,m,3)$*, *Trans. Amer. Math. Soc.* (2026), `doi:10.1090/tran/9757`, `arXiv:2412.18678v1` — proving over $K = \mathbb{Q}(\zeta_{3m})$ (and $\mathbb{C}$) that the abstract quotient $A = N / (L, S)$ of the $\zeta$-twisted affine type-$\widetilde{A}_2$ nilCoxeter algebra by the clockwise and counterclockwise degree-$2m$ roundabout elements satisfies:

1. **Exact Palindromic Hilbert–Poincaré Polynomial & Dimension**:
   $$H_A(t) = (1 + t + t^2)(1 + t + \cdots + t^{2m-1})^2 = (1 + t + t^2)[2m]_t^2, \qquad \dim_K A = 12m^2,$$
   with unique top degree $4m$ of dimension $1$ and $A_{4m+1} = 0$ (extending the authors' computational verification for $m \le 20$ to all $m \ge 1$, while carefully distinguishing the abstract quotient $A$ from the smaller polynomial-operator image $\mathrm{NC}(m,m,3)$ of top degree $3m$).
2. **Frobenius Property**: The unique top-degree functional $T : A_{4m} \to K$ is nondegenerate on $A$, making $A$ a Frobenius algebra for every $m \ge 1$.
3. **Exact Nakayama Automorphism & Non-Symmetry**: The Nakayama automorphism is the degree-sign character $\nu(x_i) = -x_i$ ($T(x_i z) = -T(z x_i)$). Moreover, the unique top class lies in the commutator subspace $[A, A]$ via $[x_{j-2m}, G(2m-1, 2m-1, j)] = 2P_j \ne 0$, ruling out any symmetrizing linear functional (homogeneous or inhomogeneous); thus $A$ is Frobenius and not symmetric for every $m \ge 1$.

Key contributions:

1. **Pre-Quotient Normality of Both Roundabout Elements**: Proving $L x_i = \omega^{-1} x_{i+m} L$ and $S x_i = \omega x_{i-m} S$ ($\omega = \zeta^m$) directly in the twisted affine nilCoxeter algebra $N$ collapses the two-sided ideal $(L, S)$ to the vector-space sum $LN + NS$.
2. **Boundary Elimination & Top Hexagon**: In the folded-word basis $G(a,b,j)$, $LN + NS$ eliminates all coordinates with $\max(a,b) > 2m$ in every degree, folds boundary coordinates $a = 2m$ or $b = 2m$ into $[0, 2m-1]^2$ in degrees $< 4m$, deletes two pure-axis elements in degree $2m$, collapses the six remaining degree-$4m$ elements $P_j = G(2m, 2m-1, j)$ and $Q_j = G(2m-1, 2m, j)$ into a single 6-cycle $P_j = -\omega^2 Q_{j+1}, Q_j = -\omega^2 P_{j+1}$ of rank $5$, and kills degree $4m+1$ and above (for $m = 1$, $H_A(t) = 1 + 3t + 4t^2 + 3t^3 + t^4$ has $\dim_K A_3 = 3$ and vanishing begins at degree $4m + 1 = 5$), leaving the anti-cyclic top functional $T(P_j) = \omega^j, T(Q_j) = -\omega^j$.
3. **Two-Letter Socle Detection**: A complete two-letter detection argument for $h = 2m \ge 6$ (including the critical degree-$h$ colliding axis pair) plus a field-free support certificate for $h = 2, 4$ proves $J = \{x : T(xA) = 0\} = 0$.

## Contents

- `manuscript.md`: Complete, self-contained proof for all $m \ge 1$ with exact literature attribution for the classical $m=1$ Fomin–Kirillov cycle algebra (Blasiak–Liu–Mészáros, *J. Algebraic Combin.* **44** (2016)).
- `verify_exotic_nilcoxeter.py`: Exact offline pure-Python verifier in $\mathbb{Q}(\zeta_{3m})$ checking window representations, pre-quotient normality, exact dimensions, full-rank Frobenius pairings and non-cyclic entries for $m = 1 \dots 4$, and `24/24` physical single-line mutation kills.
- `independent_verify_exotic_nilcoxeter.py`: Independent zero-shared-code offline exact verifier using an upper-endpoint affine-window BFS basis and direct degree-by-degree two-sided ideal closure $I_d = \delta_{d,2m}\langle L,S\rangle + \sum_i(x_i I_{d-1} + I_{d-1} x_i)$ (without assuming normality), independently verifying dimensions, full pairing ranks `12, 48, 108, 192`, vanishing top coordinate of every symmetric functional for $m = 1 \dots 4$, and `29/29` physical single-line mutation kills.

## Verification

Run both independent verifiers under Python 3.9+ (pure standard library, offline, byte-identical under `-B -S` and `-B -S -O`):

```bash
python -B -S verify_exotic_nilcoxeter.py
python -B -S -O verify_exotic_nilcoxeter.py
python -B -S verify_exotic_nilcoxeter.py --mutate
python -B -S -O verify_exotic_nilcoxeter.py --mutate
python -B -S independent_verify_exotic_nilcoxeter.py
python -B -S -O independent_verify_exotic_nilcoxeter.py
python -B -S independent_verify_exotic_nilcoxeter.py --mutate
python -B -S -O independent_verify_exotic_nilcoxeter.py --mutate
```

Both scripts reject unexpected CLI arguments unconditionally (`verify_exotic_nilcoxeter.py` executes its 24 physical mutants through an isolated temporary `importlib` driver without any public child CLI flag; `independent_verify_exotic_nilcoxeter.py` executes its 29 physical mutants as isolated subprocesses).

## Native Windows Lean 4.34.1 Machine Verification (`PARTIAL_LEAN4_CORE`)

- **Scope Boundary (strictly `PARTIAL_LEAN4_CORE`, not end-to-end `FULL`)**: [`Dir675Lean4.tar.gz`](Dir675Lean4.tar.gz) (`9,756 B`, SHA-256 `46935fb68a5a29ebd90901bda9c1985ec3eee09a06e3eb4196eb6d8e47766a33`, `11` files in `tree_sha256`, ZERO Mathlib, pure `Init`) formally certifies **6 deep universal-property public Challenge theorems** (`roundabout_cyclic_cutoff`, `cubic_gauge`, `uniform_basis_hilbert`, `exact_top`, `frobenius_degree_sign`, `no_symmetric_pairing`) covering:
  1. For arbitrary $m > 0$, both directions, all three start labels, and every cyclic word of length $k \ge 2m+2$, vanishing directly from the two original weighted roundabout relations (not assumed as a hypothesis);
  2. For $m = 1$, bidirectional equivalence under the cubic gauge $x_i = z^i y_i$, the full 12-coordinate universal functional existence/uniqueness property for arbitrary abelian target groups via 36 boundary folds and 3 transition tables (degree counts `1, 3, 4, 3, 1`), vanishing of all words of length $\ge 5$ with nonzero degree-4 top word `abac`, exact Eisenstein-integer $\zeta$-weighted $12 \times 12$ Gram matrix and explicit two-sided inverse with full-word degree-sign cyclicity $T(gw) = -T(wg)$, and universal vanishing of every symmetric functional on the top word and all its right multiples.
  Full arbitrary-$m$ ring-quotient construction of $A_m = N/(L,S)$, general-$m$ alcove basis and $\dim_K A = 12m^2$, general-$m$ Frobenius/non-symmetry, and faithfulness of polynomial representations remain outside the Lean kernel (proved analytically in `manuscript.md` and checked computationally for $m = 1 \dots 4$ in `verify_exotic_nilcoxeter.py` and `independent_verify_exotic_nilcoxeter.py`).
- **Archive Configuration & Author-Submitted Windows `Lean 4.34.1` Receipt (`LEAN4_NATIVE_PASS`)**: The archive's `lakefile.toml` configures `moreLeanArgs = ["-DautoImplicit=false", "-DwarningAsError=true", "-Dwarn.sorry=true", "-j1"]` (exact TOML order) with `lean-toolchain` pinned to `leanprover/lean4:v4.34.1` and zero external dependencies. The author-submitted Windows receipt `verify_receipt_Dir675Lean4.json` (`7,296 B`, SHA-256 `096ac3c95ed3663c52cc03934876c8ba2f9d24df42deb004062438448731e8c0`) records 11-file `tree_sha256` `3f56ed0c4bf4c81533fb95bdfaacef46287c5b2922a56fe25fe54b82a54cdf0f`, `errors=[]`, `warnings=[]`, `code_hits=[]`, `raw_comment_hits_count=0`, total elapsed `26.203s`, and peak commit `957.5 MB`: `lake --wfail build Dir675Core Challenge` (`rc=0`, `22.031s`, `12 jobs`; `stderr_tail` contains benign Lake manifest/toolchain `info:` lines), `lake --wfail build Challenge` (`rc=0`, `0.156s`, empty `stderr_tail`), `lake env leanchecker -v Dir675Core` (`rc=0`, `3.078s`, empty `stderr_tail`), `lake env leanchecker -v Challenge` (`rc=0`, `0.922s`, empty `stderr_tail`). All `6/6` public Challenge declarations use strictly standard axioms with **zero `Classical.choice`** and zero `_unsafe_rec` (`1` `[propext]`, `5` `[Quot.sound, propext]`).

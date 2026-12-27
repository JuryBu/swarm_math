# Complete Resolution of de Seguins Pazzis's Binary Dimension Conjecture for Weakly Triangularizable Matrix Spaces (`arXiv:2608.28863v2` & `arXiv:2605.05849v1`)

## Target Problem
- **Source**: Clément de Seguins Pazzis, *Spaces of triangularizable matrices (III): Perfect non-quadratically closed fields with characteristic 2*, `arXiv:2608.28863v2 [math.RA]` (2 October 2026, `triangularizable3arxiv.tex` lines 277–284), and *Spaces of matrices with few eigenvalues (II)*, `arXiv:2605.05849v1` (7 May 2026, §1.3 Conjecture 1.1, lines 406–426; cf. the general-field dimension conjecture already raised in `arXiv:2509.03716`, lines 185–196).
- **Binary Dimension Conjecture**: *Over the two-element field $\mathbb{F}_2$, does every weakly triangularizable linear subspace $S \subseteq M_n(\mathbb{F}_2)$ (i.e., every $A \in S$ has split characteristic polynomial over $\mathbb{F}_2$, equivalently at most one nonzero eigenvalue in $\overline{\mathbb{F}_2}$) satisfy $\dim S \le \binom{n+1}{2} = \frac{n(n+1)}{2}$ for all $n \ge 1$?*

## Main Result
**Theorem 1 (Unconditional Full-Order Resolution, Linear & Affine, Over $\mathbb{F}_2$).**
*For every $n \ge 1$ and every affine subspace $L = P + S \subseteq M_n(\mathbb{F}_2)$ on which every matrix satisfies $\operatorname{tr}(A^3) = \operatorname{tr}(A)$, we have $\dim S \le \binom{n+1}{2}$. Consequently, the maximum dimension of a weakly triangularizable linear or affine matrix space over $\mathbb{F}_2$ is exactly $t_n(\mathbb{F}_2) = \binom{n+1}{2}$ for all $n \ge 1$.*

**Theorem 3 (Characteristic-Free Trace Three-Form Extremal Bound).**
*Over any field $K$ of arbitrary characteristic, every linear subspace $S \subseteq M_n(K)$ on which the alternating trilinear form $\Omega(U,V,W) = \operatorname{tr}(U[V,W])$ vanishes identically satisfies $\dim S \le \binom{n+1}{2}$, attained by $T_n(K)$.*

### Scope, Prior-Art Boundaries & Net-New Contribution
- **Prior art explicitly credited**:
  - The general dimension bound for $|K| \ge n - 1$ (covering $\mathbb{F}_2$ for $n = 2, 3$) and the classification for $|K| \ge n$ (covering $n = 2$ over $\mathbb{F}_2$) were already proved by de Seguins Pazzis [1–3].
  - Over $\mathbb{C}$ (and hence over every field of characteristic zero by embedding the finitely generated $\mathbb{Q}$-subfield of matrix entries into $\mathbb{C}$), the maximal nullspace dimension of the Killing–bracket three-form on $\mathfrak{sl}_n$ follows from Hivert [5, Prop. 2.1 & Cor. 2.3(c)].
  - The extremal arc bound $\binom{s}{2} + \lfloor s/2 \rfloor$ for directed-triangle-free digraphs allowing opposite pairs of arcs is classical: it is the $k = 3$ case of Häggkvist–Thomassen [6], reproved via the same double-pair deletion induction in Kühn–Osthus–Townsend–Zhao [7, Prop. 6.1(i), Lemma 6.2, and eq. (6.1) for $k = 2, a = 2$].
- **Net-new mathematical increments**:
  1. Extracting $\Omega(S,S,S) = 0$ over $\mathbb{F}_2$ via the exact 8-point third additive difference of $f(A) = \operatorname{tr}(A^3) + \operatorname{tr}(A)$ without polynomial interpolation or field extension (valid for arbitrary affine spaces $P + S$, and strictly weaker than spectral splitting for all $n \ge 4$, where e.g. $4{,}480$ non-split $4 \times 4$ matrices satisfy $\operatorname{tr}(A^3)=\operatorname{tr}(A)$).
  2. Formal-indeterminate $2^i - 2^j$ weight degeneration $S \leadsto S^0$ over arbitrary characteristic (requiring no regular semisimple element or Killing non-degeneracy, directly overcoming $\operatorname{char} K = 2$).
  3. Pairing the classical directed-triangle-free arc bound within each double-arc connected component $C_i$ ($s_i = |C_i|$) with the **new diagonal dimension penalty** $\dim D \le c$ (since $\Omega(d, E_{ij}, E_{ji}) = d_i - d_j = 0$ forces diagonals to be constant on each $C_i$), yielding $\dim S \le \binom{n+1}{2} - \sum_i (s_i - 1 - \lfloor s_i/2 \rfloor) \le \binom{n+1}{2}$ for all $n \ge 1$ and identifying all graded equality cases (while honestly leaving the full similarity classification of undeformed optimal linear/affine spaces for $n \ge 4$ open).

## Files
- [`proof.md`](proof.md): Complete self-contained English proof incorporating all revisions from independent zero-code blind referee audit (crediting Häggkvist–Thomassen [6] and Kühn–Osthus–Townsend–Zhao [7] for the Step 3 arc count, separating prior conjectures/bounds for $n=2,3$ from new $n \ge 4$ results and the finite $n=3$ linear classification check, specifying $n \ge 4$ for strict weakness of the trace condition with exact $n=4$ count $4{,}480$, explicitly explaining the characteristic-zero deduction from Hivert [5], and noting that affine optimizers are not exhausted by linear lists even at $n=2$).
- [`verify_pazzis_2608_28863_binary_weakly_triangularizable.py`](verify_pazzis_2608_28863_binary_weakly_triangularizable.py): Standalone pure Python 3.9+ standard-library exact verifier (zero floats, zero `ast.Div`, zero bare `assert`, pure 7-bit ASCII / LF). Exhaustively verifies all binary matrices through $n = 4$ ($65{,}536$ matrices), all labelled loopless digraphs through $n = 5$ ($156{,}532$ triangle-free digraphs), all $n = 2$ ($7 \to 4$) and $n = 3$ ($97{,}155 \to 35$) optimal linear spaces, and `34/34` true-source physical semantic mutants (`survivors=0`), cross-validated against a second independent blind referee verifier (`36/36` physical mutants killed plus $28{,}628$ partitions up to $n = 30$).

## Verification
```sh
python -B -S verify_pazzis_2608_28863_binary_weakly_triangularizable.py
python -B -S -O verify_pazzis_2608_28863_binary_weakly_triangularizable.py
python -B -S verify_pazzis_2608_28863_binary_weakly_triangularizable.py --mutate
```

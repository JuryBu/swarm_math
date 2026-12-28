# Francesca La Piana (arXiv:2512.08797v3) Theorem 3.3 ($C_4$ QMS) - Pure-Init Lean 4.34.1

## Target Claim & Primary Source Reconciliation
- **Source**: Francesca La Piana (University of Oslo), *Graph Quantum Magic Squares and Free
  Spectrahedra*, arXiv:2512.08797v3 (v1 submitted 9 Dec 2025; v2 19 Jan 2026; v3 3 Mar 2026;
  24 pp.), **Theorem 3.3** (`Draft_GQMS.tex`, lines 541-556, PDF pp. 9-10) and **Appendix
  A.1** (`Draft_GQMS.tex`, lines 1377-1424, PDF p. 21).
- **Mathematical Relationship to Source Theorem 3.3**: In `arXiv:2512.08797v3`, Theorem 3.3
  asserts the existence of a $C_4$ quantum magic square $B \in \mathcal{M}_2^{(C_4)} \setminus
  \mathrm{mconv}(\mathcal{P}^{(C_4)})_2$ (formed by $\mathbb{Z}_4$-averaging the $4 \times 4$
  counterexample seed $A$ of De las Cuevas, Drescher, and Netzer, Theorem 16, p. 15) based on
  a floating-point CVXPY dual SDP witness $Y$ in Appendix A.1. This Lean 4.34.1 development
  algebraically **refutes** that separation claim over our pure-`Init` Hermitian scalar
  interface: Theorem `LaPiana.PSD.c4_matrix_hull_iff` (`no_c4_counterexample`) proves every
  $C_4$ quantum magic square dilates to the matrix convex hull of projective $C_4$ quantum
  magic squares, and `Seed.lean` / `Gram.lean` / `NoSeparation.lean` prove in exact rational
  arithmetic (common denominator `1,083,245,042,880`) that La Piana's $\mathbb{Z}_4$-averaged
  matrix $B$ has an explicit rank-`6` positive-semidefinite primal slack (`nullity = 26`,
  Slater strict feasibility fails) and nonnegative dual objective $\mathrm{Tr}(Y M_B) \ge 0$
  for every admissible PSD dual $Y$ (`exact_no_negative_dual`).
- **Source Disclosure**: `arXiv:2512.08797v3` contains zero generative-AI disclosures.

## Priority & Literature Note
- **Initial Repository Commit**: `5fcffb6bd773f2b57fbd2f128676867c52319bde`
  (`2026-12-24T05:38:29Z`).
- **Prior Overlapping Works on Companion Problems in `arXiv:2512.08797v3`**:
  1. **Odd-Cycle / $C_5$ Strict Separation (Section 4 / Question 1.3)**: Resolved prior to
     this commit in `the-omega-institute/trureturing` Issue `#19303` (`2026-10-19T21:41:10Z`)
     and merged PR `#19515` (`2026-10-20T23:43:55Z`), proving
     $\mathrm{mconv}(\mathcal{P}^{(C_5)}) \subsetneq \mathcal{M}^{(C_5)}$:
     https://github.com/the-omega-institute/trureturing/pull/19515
  2. **First-Order Arveson Extreme Point Characterization**: Cataloged prior to this commit on
     Lean4Human as `L4H-20261221-151522-0782-GraphQuantumMagicSquareArvesonExtremePoints`
     (`2026-12-21T15:15:22Z`; corresponding to internal build tag
     `L4H-20261221-192024-BC12-GraphQuantumMagicSquareArvesonExtremePoints` cited in the
     earlier README). We claim no priority on $C_5$ or first-order Arveson extreme-point
     criteria.

## Verification Scope Note
- Self-contained pure-`Init` Lean 4.34.1 package (`LaPianaC4Thm33_Lean4.tar.gz`, `48,928`
  bytes, SHA-256 `80a09089eb50ff0246aac9768b253b88032b16f06ee0f96f289035aab9efb39c`, `28`
  library modules, zero `Mathlib`, zero `sorry`, standard core axiom closure `{Quot.sound,
  Classical.choice, propext}`).
- All matrix-hull theorems quantify over an explicit pure-`Init` Hermitian scalar field
  interface (`StarScalars` / `PositiveScalars` with scalar norm square roots); instantiation
  at Cauchy-complete analytic $\mathbb{C}$ in `Mathlib` lies outside the zero-dependency
  `Init` boundary, while the DDN/La Piana singular-SDP primal Gram factorization and dual
  non-separation theorems are unconditionally exact over $\mathbb{Z}$ and $\mathbb{Q}$.

## Mechanically Certified Kernel Theorems (`LaPiana.PSD` & Exact Certificates)
1. **All-Order $C_4$ Matrix Convex Hull Equivalence (`LaPiana.PSD.c4_matrix_hull_iff` & `no_c4_counterexample`)**:
   - For every internal dimension $n$ and every $C_4$ quantum magic square $x$ (16 Hermitian blocks with nonnegative quadratic form on all vectors, all row/column sum normalizations, and adjacency orthogonality equations), `Hull s n x <-> EffectMember s c n x` holds unconditionally, explicitly constructing a $4n$-dimensional projective dilation with 16 self-adjoint idempotents and all graph/row/column relations.
   - Degenerate positivity is proved from first principles (zero-norm directions are orthogonal to all columns, yielding controlled-size Gram factorizations via zero/nonzero pivot recursion) together with unitary rank-1 Householder-type matching of equal-Gram column families (allowing linearly dependent columns).
   - Independent non-commutative algebraic Halmos compression lemmas (`halmos_square`, `lift4_compression`, `sequential_8s_branch`) are separately verified without zero-padding shortcuts.
2. **Exact Rational DDN / SDP Singular-Feasibility & Non-Negative Dual Certificates (`Seed.lean`, `Gram.lean`)**:
   - Exact transcription and verification of the 4-block DDN seed (common denominator `1,083,245,042,880`), row-major slack $X_0 = T - \operatorname{diag}(B) - \psi(B)$, explicit $16 \times 16$ positive-integer-weight Gram factorization (rank `6` / nullity `26` for the $32 \times 32$ complex slack; 12 strictly positive real pivots and 4-dimensional zero block), `primal_whole` linking all $64 \times 64$ realified entries, and `exact_no_negative_dual` proving nonnegative trace pairing against every real Gram dual orthogonal to all 100 $C_4$ directions without Slater assumptions.
3. **$K_3$ Cofactor & $C_3 \sqcup C_4$ Non-Projective Corner Obstruction**:
   - Exact rank-1 positive-weight factorization of $M_{56}/56$ and signed cofactor determinant `-448` along ordered row indices `[0,1,6,3,2,7,4,5,8]`.
   - Characteristic-zero homogeneous kernel triviality in 9 and 17 directions, `quadratic_boundary` from raw Hermitian positive dilations, and `joint_commutant_scalar`, `reducing_projections`, `not_quantum_permutation`, and `no_projective_corner` ruling out any projective magic square having the 7-vertex disjoint-union witness as its upper-left corner.

## Native Windows & Dual-Mode Verification Receipt (2026-12-24)
- **Archive**: `LaPianaC4Thm33_Lean4.tar.gz` (`48,928` bytes, SHA-256 `80a09089eb50ff0246aac9768b253b88032b16f06ee0f96f289035aab9efb39c`, `38` files / `28` Lean 4 modules, `SHA256SUMS.txt 37/37 bad=0`, `CR = 0`, `TAR_PRIVACY_HITS = 0`).
- **Native Windows Clean Build (CP936, Python 3.11.6, `PYTHONUTF8=0`, `LEAN_NUM_THREADS=1`, Lean `v4.34.1`)**:
  - `python -B -S Accept.py` (`108.516s`) and `python -B -S -O Accept.py` (`107.000s`): both `rc=0`, `stderr=0 B`, byte-identical `288 B` stdout (SHA-256 `5dd30b89902775562070a762fe8f88f3b33694b74e1d82ea2b3215fe427b9560`).
  - **Kernel & Audit Metrics**: `owner scan: owned=1231 forbidden=0 deps=[Quot.sound, Classical.choice, propext]`; `cold build; leanchecker modules=28; private canaries=2/2; consumers=0/1; Lean physical edits=30/30`; `Python CheckError edits=12`; final sentinel `LAPIANA_C4_GRAM_CERTIFICATES_PASSED`.
  - Isolated archive wrapper dual-mode cold replay (4 additional full cold builds): `214.453s / 214.812s`, `rc=0`, `stderr=0 B`, byte-identical `419 B` stdout (SHA-256 `88f7d61415354fd3...`).

## References
1. Francesca La Piana, *Graph Quantum Magic Squares and Free Spectrahedra*, arXiv:2512.08797v3
   (2026), https://arxiv.org/abs/2512.08797v3
2. Gemma De las Cuevas, Tom Drescher, and Tim Netzer, *Quantum magic squares: Dilations and
   their limitations*, Journal of Mathematical Physics 61 (2020), 111704,
   https://doi.org/10.1063/5.0022344
3. Eric Evert and J. William Helton, *Arveson extreme points span free spectrahedra*,
   Mathematische Annalen 375 (2019), 629-653, https://doi.org/10.1007/s00208-019-01858-9
4. William B. Arveson, *Subalgebras of C*-algebras*, Acta Mathematica 123 (1969), 141-224,
   https://doi.org/10.1007/bf02392388
5. Paul R. Halmos, *Two subspaces*, Transactions of the American Mathematical Society 144
   (1969), 381-389, https://doi.org/10.1090/s0002-9947-1969-0251519-5

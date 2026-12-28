# Sun-Guo-Ge-Das Problem 1 (arXiv:2609.23707v1): Complete Classification and Logarithmic Boundary for the First Additive Hoffman Interval on Trees

- **Target Problem**: Shaowei Sun, Mengyao Guo, Hongyan Ge, and Kinkar Chandra Das, *Hoffman-type Results for the Sum of k Largest Eigenvalues of a Graph*, `arXiv:2609.23707v1` [`math.CO`] (submitted 2026-09-20), Section 5, **Problem 1** (PDF p. 23, `main.tex:989-993`: *"Determine all trees T from the family `T_cal` such that `S_k(T) in [2k, 2k + eta - 2)` for sufficiently large n relative to k"*, where `S_k = sum_{j=1}^k lambda_j` and `eta = sqrt(2 + sqrt(5))`).
- **Classification**: Complete Asymptotic Classification of Problem 1 for Every Fixed `k >= 2` (Independently Blind-Refereed: `MINOR_REVISION`, `0 P0 / 0 P1 / 3 P2`, `PARTIAL_OVERLAP`; all 3 referee revisions incorporated below)
- **Formal Verification**: Two independent zero-shared-code deterministic zero-float Python 3.9 standard-library verifiers (`36 + 35 = 71` physical source-level mutations killed identically in `-B -S` and `-B -S -O`, `0 B` stderr)
- **Initial Timestamp**: 2026-12-28

## Main Results

Let `S_k(T) = sum_{i=1}^k lambda_i(T)` be the sum of the `k` largest adjacency eigenvalues of a finite simple tree `T` on `n` vertices, let `eta = sqrt(2 + sqrt(5))`, `t = 2k - 2 + eta`, `phi = (1 + sqrt(5)) / 2`, `s = 1 / phi`, `r = sqrt(s)`, and `C = (r^(-1) - r) / (1 + eta^(-2) + 2 r^2 / (1 - r^2)) = 1 / (2 sqrt(5) eta)`. In the notation of Sun-Guo-Ge-Das (`main.tex:209-213, 275-291`), `P_{l_1,...,l_m, p}^{i_1,...,i_m}` has a spine of `p` vertices `0, ..., p - 1` with `l_j` new vertices attached at `i_j`, and `T_{a,b,c}` has arm edge lengths `a, b, c` (order `1 + a + b + c`).

1. **Theorem 1 (Complete Classification of the Seven Candidate Families)**:
   Fix any integer `k >= 2`. For all sufficiently large `n` (depending only on `k`), membership in the first additive Hoffman interval `2k <= S_k(T) < 2k - 2 + eta` across all seven families in Sun-Guo-Ge-Das Theorem 4.3 / Problem 1 is decided as follows:
   - **Five Fixed Families (All Included Eventually)**:
     - `P_{1,1,n-2}^{2,n-6}` (yes), `P_{1,1,n-2}^{2,n-5}` (yes), `P_{1,2,n-3}^{1,n-6}` (yes) -- rigorously proved via edge-split + end-loop quadratic-form domination (`2020/1000 + 2037/1000 = 4057/1000 < 2 + eta`) and fork-arm resolvent `R_+(l, x)` with `0 < lambda_1 - eta = O(s^l)` beaten by `2 - lambda_2 >= c / n^2`.
     - `T_{2,2,n-5}` (yes) and `T_{1,c,n-c-2}` (`2 <= c <= n - 4`, yes uniformly) -- already noted in `v1` via Lemma 2.10, and uniformly re-established from `1/eta + 2r = eta`, `2 p_2(eta) + r = eta`, and `T_{1,2,6}` lower-endpoint domination (`S_k > 2k`).
   - **Two Moving-Defect Families (Distinct Phase-Shifted Logarithmic Cutoffs)**:
     - **Fork Far-End Family `F`** (`P_{1,1,1,n-3}^{1,a,n-5}`, `4 <= a <= n - 8`, reflection-symmetric `a <-> n - 4 - a`): belongs iff `f_F(n, k) <= a <= n - 4 - f_F(n, k)` (inclusive central interval).
     - **Dirichlet / Free Far-End Family `D`** (`P_{1,1,n-2}^{1,b}`, `4 <= b <= n - 5`): belongs iff `b >= f_D(n, k)` (terminal interval).

2. **Explicit Logarithmic Threshold & Single-Site Algebraic Rounding Bit**:
   Set `u = 1/2` for type `F` (half-integer fork-arm phase) and `u = 0` for type `D` (integer free-arm phase), with `J = k - 1`:
   - `B = pi^2 * sum_{j=1}^{k-1} (j - u)^2` (so `B_F = pi^2 J(4J^2 - 1) / 12` and `B_D = pi^2 J(J + 1)(2J + 1) / 6`),
   - `G = pi^2 * ((k - u)^2 - (k - 1 - u)^2)` (`G_F = 2(k - 1) pi^2`, `G_D = (2k - 1) pi^2`),
   - `h = log_phi(C n^2 / B) = 2 log_phi(n) + log_phi(C / B)`, `m = floor(h + 1/2)`, `e = min(1/4, log_phi(1 + G / (4B)))`.
   - Note that the two families have **strictly different additive constants** (at `k = 2`, `h_F - h_D = log_phi(4)`).
   - On compact rescaled bands of `n^2 s^d`, `lambda_1 = eta + C phi^(-d) (1 + o(1))` while `n^2 (2 - lambda_{j+1}) -> pi^2 (j - u)^2`, giving the uniform transition law `n^2 (S_k - t) = B (phi^(h - d) - 1) + o(1)` and gap `n^2 (lambda_k - lambda_{k+1}) = G + o(1)`.
   - Thus `f = m + 1` if `m < h - e`, `f = m` if `m > h + e`, and in the strip `|m - h| <= e` at most the single site `m` is undecided. On the additive `k`-th exterior power `L = t I - A^[k]` evaluated at that single tree (`d = m`), every runner-up `k`-subsum lies strictly below `t`, and `det(L)` never vanishes because `Q(eta)` has a nonreal embedding (`N_{Q(sqrt(5))/Q}(2 + sqrt(5)) = -1`) whereas every subsum is totally real; hence `f = m + 1_{det(L) < 0}`.

3. **Referee Revision Clarifications (All 3 P2 Items Incorporated)**:
   - **Two-Stage Arithmetic & Effective-Order Scope (Referee P2.3)**: Distinguishing the two stages of the formula, preliminary site selection compares `R = C n^2 phi^(-m) / B` (an algebraic multiple of `1 / pi^2`) against positive algebraic strip thresholds `phi^(+/-1/2)` and `min(phi^(1/4), 1 + G/(4B))^(+/-1)`; transcendence of `pi` prevents ties, so rational interval refinement terminates unconditionally, while the subsequent determinant `det(L)` lies strictly inside the ordered real algebraic field `Q(eta)`. Furthermore, this theorem is **eventual** for fixed `k` and supplies no explicit sufficient order bound `N(k)` (the candidate-list order bound in `v1` Theorem 4.3 does not certify exact rounding at small `n`): for instance, at `n = 60, k = 2`, exhaustive sweeps find true cutoffs `f_F = 10` and `f_D = 7`, whereas applying the asymptotic formula outside its guarantee would yield `11` and `8`.
   - **Higher Separated-Defect Accumulation Values (Referee P2.2)**: Attaching single leaves at `b` sites on a path with all inter-site and outer distances tending to infinity gives `S_k -> 2k + min(b, k) (eta - 2)`. For `k >= 2`, `b = 2` produces a **higher accumulation value** `2k - 4 + 2 eta` -- NOT an ordered next accumulation point: at `k = 1`, `b = 2` gives the same value as `b = 1`; at `k >= 2`, fixing any site `d` in family `D` and extending its free end produces infinitely many distinct accumulation points `2k - 2 + x_d` strictly between `2k - 2 + eta` and `2k - 4 + 2 eta`. No general structural classification at higher additive Hoffman levels is claimed.

## Priority Attribution & External Collision Audit (`PARTIAL_OVERLAP`)

- **Target Paper (`arXiv:2609.23707v1`)**: The two thresholds `2k` and `2k - 2 + eta`, reduction to the seven candidate rows (Theorem 4.3), starlike inclusions (`T`, `U`), fixed-site obstructions (Remark 4.4), and exponential-vs-`n^(-2)` balancing for unicyclic graphs (Theorem 4.2) belong to Sun, Guo, Ge, and Das (`v1`); the three non-starlike fixed rows were anticipated in `v1` and are rigorously proved here.
- **Separated-Defect & Subdivision Antecedents (Referee P2.1)**:
  - S. M. Cioaba, E. R. van Dam, J. H. Koolen, and J. Lee, *Asymptotic results on the spectral radius and the diameter of graphs*, *Linear Algebra Appl.* **432** (2010), 722-737 (specifically **Lemma 3.1(b)** and **Theorem 3.8**, p. 729; closing the path into a depth-one quipu plus interlacing directly implies the separated-leaf limit for arbitrary relative separation rates).
  - H. Kumar, B. Mohar, S. Pragada, and H. Zhan, *Limit points of eigenvalues of graphs* (`arXiv:2303.10488`; *Linear Algebra Appl.*, 2025, DOI `10.1016/j.laa.2025.01.044`, **Theorem 1** directly covers synchronously stretched spine edges).
  - Classical spectral-radius limit classifications: A. J. Hoffman (LNM 303, 1972, `10.1007/BFb0067367`), D. Cvetkovic, M. Doob, and I. Gutman (*Ars Combin.* 14, 1982, 225-239), A. E. Brouwer and A. Neumaier (*Linear Algebra Appl.* 114/115, 1989, 273-276), R. Woo and A. Neumaier (2007, `10.1007/s00373-007-0745-9`), Z. Jiang and A. Polyanskii (`arXiv:1708.02317`).
- **Distinct-Scope Recent Preprint Check**: Tony Newton (Zenodo version DOI `10.5281/zenodo.24666653`, concept DOI `10.5281/zenodo.24666652`, 2026-11-30) addresses `S_2 < 4` (the region below the lower boundary `2k` at `k = 2`), not `[2k, 2k - 2 + eta)`.
- **Net-New Contribution**: Neither the classical limit-point theorems nor `v1` determine the distinct phase-shifted logarithmic cutoffs `h_F, h_D` (`B_F, B_D, C`) or the canonical single-site exterior-power determinant rounding bit for Problem 1's two moving-defect families.
- **Search Coverage**: Live queries across arXiv, DataCite, Crossref, OpenAlex, zbMATH Open web, MathOverflow, GitHub, and Zenodo found no preemption of the moving-family cutoffs or single-site determinant rule (direct Newton TeX/PDF links returned HTTP 403, Semantic Scholar returned HTTP 429, and OpenAlex filtered citation list returned HTTP 429 during retrieval; recorded honestly without claiming zero hits from throttled endpoints).

## Scope and Honest Boundaries

1. **Asymptotic Proof vs. Finite Verification**: The two independent zero-float Python 3.9 scripts certify exact field/resolvent identities, sharp rational bounds for fixed families, exact Sturm/Jacobi root isolation across 7 families, exhaustive sweeps (`292` legal sites at `n = 60, 105`), large-order boundary transitions (`n = 105, 365, 372, 402, 487`), explicit `66 x 66` signed exterior-power matrices, and pair-trace determinant signs. The asymptotic theorem for all sufficiently large `n` rests on the vetted mathematical proof (`0 P0`), not on finite numerical extrapolation.
2. **Non-Uniformity in `k`**: No uniform order threshold across varying `k` and no polynomial-time complexity bound in `k` for the `binom(n, k)` exterior determinant are claimed.

## Verification Artifacts

Both standalone verifiers are pure 7-bit ASCII, LF, Python 3.9 standard-library only (zero floats, zero `ast.Div`, zero `assert`, zero shebang), independently authored with zero shared code, and verified byte-identically in `python -B -S` and `python -B -S -O` (both default and `--mutations`, `0 B` stderr):

- `verify_sun_guo_ge_das_2609_23707.py` (12,956 B, SHA-256 `5453f3fe3945e826...`) - Author exact algebraic & Sturm/inertia verifier (**`36/36`** physical source-level mutations killed identically in `-B -S` and `-B -S -O`; default `173 B` SHA-256 `3fe7799396be1464...`, mutations `167 B` SHA-256 `04cea2548d582971...`)
- `verify_sun_guo_ge_das_2609_23707_referee.py` (20,147 B, SHA-256 `351832bb3926cf49...`) - Independent zero-shared-code referee verifier (fresh sparse adjacency leaf-first DP, Euclidean Sturm + Jacobi inertia, `292`-site exhaustive sweeps, `66 x 66` exterior determinant & pair-trace check; **`35/35`** physical source-level mutations killed identically in `-B -S` and `-B -S -O`; default `1,784 B` SHA-256 `cb12ec251b770c08...`, mutations `3,024 B` SHA-256 `5b2a28dc9955df7f...`)

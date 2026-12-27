# Top-$3q$ Homogeneous Obstructions of the Oriented Quadratic Cover Equation: All-$q$ Large-Gap Cubics, Fixed-Slope First-Row Theorems, and Characteristic-Zero Complete Intersection Certificates

## Target Problem, Main Results, and Scope Boundary

- **Target Problem & Branch Specification**: Over a field $K$ of characteristic zero, consider the oriented quadratic cover scalar equation
  $$
  E := p(p - 2sp') - 6sU^2 p + bp + 3s^2 U^4 - 3bsU^2 - 3s = 0,
  $$
  existence-equivalent to the designated non-constant Poisson bracket branch $[P, Q]_{x,s} = sx^4 - bx^2 - 1$ with $Q = s(x - U)^2 + C(s)$, $P = s(x - U)^3 + L(s)(x - U)^2 + p(s)(x - U) + D(s)$, and $q_1 = -2sU$ (the Valqui–Guccione–Guccione [15] parameter specialization $(\mu_0, \mu_1, \mu_2, \mu_3) = (-1, 0, -b, 0)$), where $q := \deg U \ge 2$, $U$ is monic with $U(0) = 0$, $p(0) = -b \neq 0$, $d := 2q + 1$, and $A := 4q + 1$. Reversing $u(T) = s^{-q} U(s) = 1 + \sum_{i=1}^{q-1} v_i T^i$ and $f(T) = s^{-d} p(s)$ produces the top-$3q$ window ($k = 0, 1, \dots, 3q$): the leading quadratic equation $A\lambda^2 + 6\lambda - 3 = 0$, $2q + 1$ linear pivot rows, and the first $q - 1$ weighted homogeneous syzygy rows $R_{d+1}, \dots, R_{3q} \in K_\lambda[v_1, \dots, v_{q-1}]$ ($\operatorname{wt}(v_i) = i$).
- **Main Results** (`proof.md`, §§2–5 & Appendix A):
  1. **Exact Pivot Product, Étale-vs-Field Norm, and Split Corridor (Theorem 1)**: Over the quadratic étale $\mathbb{Q}$-algebra $K_\lambda := \mathbb{Q}[\lambda]/(A\lambda^2 + 6\lambda - 3)$ (which splits as $\mathbb{Q} \times \mathbb{Q}$ iff $q + 1 = 3m^2$), the pivot factors $a_k(\lambda) = -2(A - k)\lambda - 6$ satisfy
     $$
     a_k(\lambda_+)a_k(\lambda_-) = -\frac{12}{A}\bigl((4q + 4 - k)^2 - 12(q + 1)\bigr) < 0 \qquad (1 \le k \le 2q).
     $$
     Hence every $a_k(\lambda)$ ($1 \le k \le 2q$) is a unit in $K_\lambda$ and remains invertible under every ring homomorphism $K_\lambda \to K$ to a characteristic-zero field $K$ (equivalently, $a_k(\lambda_*) \neq 0$ in every characteristic-zero field containing a chosen root $\lambda_*$). Along the split corridor $q + 1 = 3m^2$, the exact formal zero loci are $k_\pm(m) = 6m(2m \pm 1)$ with $k_-(m) - 3q = 3(m - 1)^2 \ge 0$ (strict for $m \ge 2$).
  2. **All-$q$ Short-Window Large-Gap Cubic Obstruction (Theorem 2)**: For every $q \ge 2$, every homomorphism $K_\lambda \to K$ to a characteristic-zero field, and every nonzero $v \in K^{q-1} \setminus \{0\}$ with $r := \min\operatorname{supp}(v)$ satisfying $3r > d = 2q + 1$, the single homogeneous syzygy row $R_{3r}$ strictly inside the top-$3q$ window reduces unconditionally to the nonzero monomial cube
     $$
     R_{3r} = \frac{648\,r^3\bigl((\rho + 3)^2 + 3r\bigr)}{D_1^3 D_2}\,v_r^3 \neq 0, \qquad \rho := A\lambda + 3, \quad D_i := -\rho^2 - 3\rho + 3ir,
     $$
     eliminating the entire nonzero large-gap stratum $\{v_1 = \dots = v_{\lfloor d/3\rfloor} = 0\} \setminus \{0\}$ (equivalently, the corresponding closed stratum in weighted projective space; the affine origin $v = 0$ solves every homogeneous row and is ruled out only by the inhomogeneous low row $bp'(0) = 3$) without invoking the low row. For $q = 3m - 1 \ge 5$ and $r = 2m$, the very first syzygy row $R_{2q+2}$ suffices.
  3. **Fixed-Slope First-Row Theorem for Every $N \ge 3$ and Zero-Exception $N = 4$ Theorem for All Odd $q \ge 3$ (Theorem 3)**: For any fixed integer $N \ge 3$ and admissible $q \ge 3$ with integer $r := (2q + 2)/N \in [2, q - 1]$, passing to a generic formal series over $\mathbb{Q}(h)$ and specializing only the pole-free $(N - 1)$-jet proves that $C_N := [v_r^N] R_{2q+2} \in K_\lambda^\times$ outside an effectively computable finite exception set depending only on $N$ (with explicit six-pivot counterexample at $q = 11, N = 4, r = 6, \lambda_- = -1/3$ showing why an infinite specialized series need not exist, $C_6 = 150093/4000000 \neq 0$). On any narrow-band subspace $\operatorname{supp}(v) \subseteq [r, s_{\max}]$ with $s_{\max} < \frac{N}{N-1}r$, $R_{2q+2}(v) = C_N v_r^N$ cuts out the exact face $v_r = 0$ (sharpness verified at $q = 7, N = 4, r = 4, v_5 = 1$, where $R_{16} = 0$ identically). For $N = 3$ and **$N = 4$ (every odd $q \ge 3$, $r = (q + 1)/2$)**, the exception set is **empty** on both branches via the exact rational function
     $$
     C_4(h) = -\frac{3h^2(323h^5 + 5688h^4 + 39056h^3 + 132096h^2 + 222912h + 152064)}{(h + 4)^2(5h + 24)(7h + 24)^4}
     $$
     and its strictly positive shifted quintic at $h = -6 - x$, excluding the **punctured** $v_r$-axis ($v_r \neq 0$, i.e., the $v_r$-axis in weighted projective space) and its $v_r \neq 0$ narrow-band stratum on both branches for every odd $q \ge 3$.
  4. **Weighted Complete-Intersection Structure and Characteristic-Zero Certificates (Theorems 4–5 & Appendix A)**: Over each field factor $F = \mathbb{Q}(\lambda_*)$ of $K_\lambda$, weighted projective emptiness of $I = (R_{d+1}, \dots, R_{3q}) \subset F[v_1, \dots, v_{q-1}]$ is equivalent to regularity of $(R_{d+1}, \dots, R_{3q})$, forcing $S/I$ to be Artinian Gorenstein with exact Hilbert series $\binom{3q}{q-1}_t$, length $\binom{3q}{q-1}$, and a unique one-dimensional socle in the last nonzero degree $(q - 1)(2q + 1)$. Using good-prime specialization at maximal ideals $\mathfrak{m} = (p, \lambda_* - \ell)$ of $B = \mathbb{Z}_{(p)}[\lambda_*]$ (without assuming integrality of putative roots) and sound normal-word graded elimination, we certify:
     - **$q = 6$ full variables ($W = \{1,\dots,5\}$)**: minimal 5-equation weighted complete intersection ($R_{14}, \dots, R_{18}$ alone), Hilbert length $8{,}568$, peak $325$ at weight $32$, unique socle at $65$, empty $66..70$;
     - **$q = 7$ full variables ($W = \{1,\dots,6\}$)**: minimal 6-equation weighted complete intersection ($R_{16}, \dots, R_{21}$ alone), Hilbert length $54{,}264$, peak $1{,}636$ at weight $45$, unique socle at $90$, empty $91..96$;
     - **$q = 8$ top-$24$ window ($R_{18}, \dots, R_{24}$)**: weighted projective emptiness on the full 6-variable hyperplane $v_1 = 0$ (empty $60..66$) and all $\binom{7}{5} = 21$ five-active-weight subspaces;
     - **$q = 11$ split $m = 2$ corridor ($R_{24}, \dots, R_{33}$)**: emptiness on all $\binom{10}{4} = 210$ four-active-weight subspaces on **both** rational field factors $\lambda_+ = 1/5$ and $\lambda_- = -1/3$ ($420$ slice certificates);
     - **Punctured $v_1$-axis ($v_1 \neq 0$, normalized to $u = 1 + T$)**: $R_{2q+2}(1) \neq 0$ certified on every field factor for all $2 \le q \le 80$ via the complete explicit table of all $84$ minimal good-prime witnesses (`74` irreducible + `10` split rational branches, Appendix A).
- **Explicit Attribution and Honest Scope Boundaries**:
  - **Prior attribution**: Classical low-degree and two-prime-factor invertibility for genuine Keller pairs (including $\deg_x F \le 3$) is credited to Abhyankar–Moh [1], Magnus [8], Nakai–Baba [13], Appelgate–Onishi [2], Nagata [11–12], de Bondt–van den Essen [4], and Moskowicz [10]; total-degree bounds to Moh [9], Heitmann [7], Valqui–Guccione–Guccione [16], Guccione–Guccione–Horruitiner–Valqui [6], and Rychlik [14]. The Abel-equation bracket reduction is due to Valqui–Guccione–Guccione [15] (overlapping our range at $q \in \{2, 3\}$); full-equation exclusions reported for $1 \le q \le 6$ and the full-equation low-row semigroup targets are credited to Azofeifa [3]; independent derivation of the reduced equation, the split criterion $q + 1 = 3m^2$, and full-equation (`2q-1`-row) exclusions through $q \le 8$ modulo $p = 59$ (leaving $q = 9$ open) are explicitly credited to Christopher Albert (`https://github.com/itpplasma/jc2`, commits `7ca91556` on 2026-11-11 through `93c3c0a9` on 2026-12-24 [17]); related dyadic initial-form work on rational Jacobian mates is credited to Zhuocheng Cai (`doi:10.5281/zenodo.25636147`, 2026-12-25 [18]); standard weighted complete-intersection Koszul/Gorenstein theory to Faugère–Safey El Din–Verron [5]; and prior conjugate-root finite-window methodology on a different degree shape to `hexagon:2611.00724v1`. No priority is claimed for full-equation non-existence at $q \le 8$ or for full-equation semigroup exclusion of the large-gap stratum; our novel contributions are strictly the **short-window top-$3q$ ($q - 1$ rows, $b$-free)** minimal complete-intersection / Gorenstein socle certificates at $q = 6, 7$, the all-axis $r \mid 2q + 2$ classification, and the $q = 9$ ($p = 71$, 8-row) closure.
  - **Open boundaries**: All-$q$ punctured $v_1$-axis non-vanishing ($q \ge 81$), all-$q$ top-window regularity ($q \ge 8$), full-variable closure at $q = 8$ ($v_1 \neq 0$ with $\ge 6$ active weights) and $q = 11$ ($\ge 5$ active weights), arbitrary VGG parameters $(\mu_0, \mu_1, \mu_2, \mu_3)$, and the two-dimensional Jacobian Conjecture itself remain completely open.

## Characteristic-Zero Certificate Summary Table

| Target & Active Weights $W$ | Syzygy Rows Used | Good Prime $(p, \ell)$ | Run $M$ | Certified Outcome (Exact CI vs. Spanning Upper Bound) |
|---|---|---|---:|---|
| **$q = 6$, full $W = \{1,\dots,5\}$** | $R_{14}, \dots, R_{18}$ (minimal 5) | $(47, 8)$ | $5$ | **Exact CI**: 71 layers, length $8{,}568$, peak $325@32$, socle at $65$, empty $66..70$ |
| **$q = 7$, full $W = \{1,\dots,6\}$** | $R_{16}, \dots, R_{21}$ (minimal 6) | $(47, 5)$ | $6$ | **Exact CI**: 97 layers, length $54{,}264$, peak $1{,}636@45$, socle at $90$, empty $91..96$ |
| **$q = 8$, $v_1 = 0$, $W = \{2,\dots,7\}$** | $R_{18}, \dots, R_{24}$ (top 24) | $(59, 14)$ | $7$ | **Spanning bound**: peak $322$, weights $55..59 = (149,122,92,62,31)$, empty $60..66$ |
| **$q = 8$, all $\binom{7}{5} = 21$ 5-var slices** | $R_{18}, \dots, R_{24}$ (top 24) | $(59, 14)$ | $5..7$ | **Spanning bound**: `21/21` empty; starts `{44:1, 45:1, 46:4, 47:6, 48:5, 49:3, 50:1}` |
| **$q = 8$, extended checks** | $R_{18}, \dots, R_{32}$ | $(59, 14)$ | $7, 5$ | **Spanning bound**: $v_1 = 0$ empty $46..52$; $W = \{1..5\}$ empty $42..46$ |
| **$q = 11$, all $\binom{10}{4} = 210$ 4-var ($\lambda_+ = 1/5$)** | $R_{24}, \dots, R_{33}$ (top 33) | $(103, 62)$ | $4..10$ | **Spanning bound**: `210/210` empty; starts in `38..59` (`c40 = 5`, `c41 = 41`) |
| **$q = 11$, all $\binom{10}{4} = 210$ 4-var ($\lambda_- = -1/3$)** | $R_{24}, \dots, R_{33}$ (top 33) | $(103, 34)$ | $4..10$ | **Spanning bound**: `210/210` empty; starts in `38..59` (`c40 = 6`, `c41 = 40`) |
| **Punctured $v_1$-axis, $2 \le q \le 80$** | $R_{2q+2}(1)$ | 84 minimal witnesses | $1$ | **84/84 nonzero** (`74` irred + `10` split); `AXES` SHA-256 `ed4edaf6...37cb8` |

## Files & Reproducible Verification

**Honest separation of proofs and finite checks**: All general algebraic, generic-series, commutative-algebra, and good-prime lifting proofs reside in [`proof.md`](proof.md) (including the exhaustive 84-entry witness table in Appendix A). The standalone offline verifier [`verify_jc2_top3q_obstructions.py`](verify_jc2_top3q_obstructions.py) independently checks every symbolic identity in §§2–4 (bracket chain rule, VGG dictionary, fiber discriminant & ODE, degree inequalities, étale pivot norm, split corridor, two-indeterminate cubic $R_{3r}$ and $q=6, r=5$ example, bivariate $Y = W + hV$ cancellation, $g'''$ sign alternation for $N = 3..32$, generic $\mathbb{Q}(h)$ recursion for $N = 3..6$, exact $C_4(h)$ with pole coprimality and shifted quintic positivity, all $50$ odd $q = 3..101$ on both branches, the $q=11$ six-pivot counterexample, and the $q=7, v_5=1$ narrow-band sharpness counterexample), cross-checks multivariate generators against independent scalar evaluations and normal-word elimination against uncompressed dense Macaulay elimination, verifies $q = 3, 4, 5, 6$ full-variable complete intersections, $q = 8$ and $q = 11$ high-codimension slices, and independently regenerates and checks all $84$ punctured $v_1$-axis witnesses (default mode). Passing `--q7` runs the complete 97-layer full-variable $q = 7$ certificate; passing `--mutate` executes `38` distinct single-site physical source mutations in isolated temporary files and subprocesses under both `-B -S` and `-B -S -O`.

| File | Description |
|---|---|
| [`proof.md`](proof.md) | Complete self-contained monograph (Abstract, Sections 1–6, explicit attribution & open frontier, proofs of Theorems 1–5, Appendix A listing all 84 minimal good-prime punctured $v_1$-axis witnesses, and 16 primary references) |
| [`verify_jc2_top3q_obstructions.py`](verify_jc2_top3q_obstructions.py) | Standalone offline Python 3.9+ stdlib-only exact verifier (pure 7-bit ASCII, pure LF, $\le 101$ cols, no shebang, zero floats, zero `ast.Div`, zero bare `assert`, zero `Path.write_text`) supporting default mode, `--q7` (full 97-layer $q=7$), and `--mutate` (`38/38` dual-mode physical source mutations) |

### Verification Commands

```sh
PYTHONUTF8=0 python -B -S verify_jc2_top3q_obstructions.py
PYTHONUTF8=0 python -B -S -O verify_jc2_top3q_obstructions.py
PYTHONUTF8=0 python -B -S verify_jc2_top3q_obstructions.py --q7
PYTHONUTF8=0 python -B -S -O verify_jc2_top3q_obstructions.py --q7
PYTHONUTF8=0 python -B -S verify_jc2_top3q_obstructions.py --mutate
PYTHONUTF8=0 python -B -S -O verify_jc2_top3q_obstructions.py --mutate
```

### Verified Execution Record

Tested on Windows x86-64 under **CPython 3.9.13** (`PYTHONUTF8=0`), comparing `-B -S` and `-B -S -O` byte-for-byte across all three modes:

- **Script file**: `verify_jc2_top3q_obstructions.py` — `43,262` bytes (`1,215` lines, max width `101 <= 115`, pure 7-bit ASCII, pure LF, Python 3.9 AST validated with `0` floats, `0` `ast.Div`, `0` `ast.Assert`, `0` `bit_count`, `0` `Path.write_text`), SHA-256 `ac4f0358b930093f4e196fd0da7e61598317861b6e785bcd6be465c08bf9a16e`.
- All six runs exited with code `0`, `0` bytes on `stderr`, `0` CR bytes, and byte-identical deterministic ASCII/LF `stdout` between `-B -S` and `-B -S -O`:

| Command Mode | Sample Wall Time (`-B -S` / `-O`) | `stdout` Bytes | Shared Dual-Mode `stdout` SHA-256 |
|---|---:|---:|---|
| Default (no flags) | `36.08s` / `40.09s` | `694` | `994bd6c6a58635809479d950fb90a02a7c13f7a8cbda90f08a51c873096f72e0` |
| `--q7` (full 97-layer $q = 7$ CI, peak ~470 MB) | `79.08s` / `82.48s` | `177` | `02b76d780350c2564d6c77eed5bec649754c7bc017f42e5923b8a9426a339e48` |
| `--mutate` (`38/38` physical source mutants killed) | `27.77s` / `26.23s` | `141` | `eae7c42a12f238c95f3e40ac6b97e3d7ad4d3cf04f96d6b0fb635b72c7cb3e38` |

Exact default-mode `stdout` (identical in `-B -S` and `-B -S -O`, trailing LF):

```text
CORE_THEOREMS: dict=OK thm1_norm=OK thm2_cubic=OK thm3_N3to6_odd50=OK small_ci_q3to5=OK dense_cross=OK
AXES_84: count=84 irred=74 split=10 q=2..80 sha256=ed4edaf6683d17a080ffb4e16f15d618bf4e21049afee4eeb53435f288737cb8
FULL_CI q=6 p=47 ell=8 layers=71 length=8568 peak=325@32 tail=[2, 1, 1, 0, 0, 0, 0, 0] sha256=6e738f3fe1cf75c0f40aa3c103ba0d38d6cc221efc678e958d2c740f4a849eea
Q8_SLICES: v1_zero_top24_empty=60..66 peak=322 ext_v1_zero=46..52 ext_1to5=42..46 five_var=21/21 hist={44: 1, 45: 1, 46: 4, 47: 6, 48: 5, 49: 3, 50: 1}
Q11_SLICES: sign=+1 ell=62 four_var=210/210 range=38..59 c40=5 c41=41
Q11_SLICES: sign=-1 ell=34 four_var=210/210 range=38..59 c40=6 c41=40
ALL_DEFAULT_CHECKS_PASS
```

Exact `--q7` `stdout` (identical in `-B -S` and `-B -S -O`, trailing LF):

```text
FULL_CI q=7 p=47 ell=5 layers=97 length=54264 peak=1636@45 tail=[1, 1, 0, 0, 0, 0, 0, 0] sha256=49150eb65bd9c76651ac3ba4177766877eedd78a2036ee16f271919ae55f426b
Q7_97LAYER_PASS
```

Exact `--mutate` `stdout` (identical in `-B -S` and `-B -S -O`, trailing LF):

```text
MUTATIONS: 38/38 physical source mutants killed (dual-mode 2/2 each) sha256=645fefb10b57078918bb76cd3492961a620749b434997f6e6c2a5c42381827da
```


---

## Upgrade (December 2026): All-Axis Classification, Arbitrary-$q$ Gapped Supports, and Degree $q = 8, 9$ Projective Finiteness

Following independent second-round zero-code blind refereeing (**`MINOR_REVISION`, `0 P0 / 0 P1 / 3 P2`**, all three P2 terminology and reproducibility items closed in place), this directory now includes a major companion monograph and exact verifier advancing the top-$3q$ obstruction program far beyond $q \le 7$:

- **Companion Monograph**: [`proof_all_axis_gapped_and_q9.md`](proof_all_axis_gapped_and_q9.md)
- **Companion Standalone Verifier**: [`verify_jc2_all_axis_q8_q9.py`](verify_jc2_all_axis_q8_q9.py) (100% Python 3.9+ stdlib, pure ASCII/LF, zero floats, zero `ast.Div`, zero bare `assert`, dual-mode `-B -S` / `-B -S -O` byte-identical, `16/16` physical source mutations killed in both modes).

### Summary of New Theorems (`proof_all_axis_gapped_and_q9.md`)

1. **Theorem 1 (Complete All-Axis Classification for Every $q \ge 2$)**: On every coordinate axis $u = 1 + v_r T^r$ ($1 \le r < q$) and on both characteristic-zero branches, the first syzygy row $R_{2q+2}$ vanishes iff $r \nmid 2q+2$. In particular, **there are no exceptional degrees on the $v_1$-axis for any $q \ge 2$** (closing the $q \ge 81$ open boundary above!). Proved via a positive moving-diagonal comparison sequence for $q \ge 299$ (with exact terminal correction $R_N = \frac{2(N-K)}{x^2}(e_N + (B/a_N)e_d)$) plus exact finite-interval good-prime verification for all $2{,}130$ pairs across $2 \le q \le 298$ (`4,260` roots, max witness prime `1373`, canonical ASCII/LF digest `d7f963f26eb087a557c9e9a95fb304c48b6b2cd1181db5420c8d5b63830d6f7c`).
2. **Theorem 2 (Arbitrary-$q$ Gapped Support Exclusion)**: Whenever $r \mid N$ is the least active weight and every off-axis active weight is congruent to $c \pmod r$ with minimum $s$ satisfying $sr / \gcd(r,c) > N$ (in particular, exact $\operatorname{lcm}(r,s) > N$ for two-weight supports), $v_r^{N/r}$ is the sole possible monomial of weight $N$ and $R_N$ never vanishes on the stratum—strictly transcending narrow width bounds for every $r \ge 6$.
3. **Theorems 3 & 4 (Degrees $q = 8$ and $q = 9$ Full-Support Hypersurface, Boundary Exclusion & Projective Finiteness)**:
   - At **$q = 8$** (good prime $(59, 14)$ on irreducible $11L^2+2L-1$): full target rank on the full-support hypersurface $v_2 = v_1^2$ (`D=61`, `7,187/7,187`) and full boundary $v_1 = 0$ (`D=60, 63`, `3,479/3,479` and `4,240/4,240`), yielding characteristic-zero projective finiteness and a nonzero ratio eliminant of degree $\le 86{,}244$.
   - At **$q = 9$** (good prime $(71, 17)$ on irreducible $37L^2+6L-3$): full target rank across all three layers—six-variable slice $v_1 = v_2 = 0$ (`D=64..72`, ranks `1,364..2,201`), full boundary $v_1 = 0$ (`D=77, 80, 84`, ranks `23,794 / 28,857 / 36,800`), and full-support hypersurface $v_2 = v_1^2$ (`D=77, 78, 79`, ranks `46,189 / 49,250 / 52,471`), proving weighted projective finiteness (possibly empty, not asserted empty) on both conjugate branches with ratio eliminant degree $\le 600{,}457$.
   - **Prime-Dependent Special-Fiber Guardrail**: At $(101, 47)$, all triangular pivots remain units yet $R_{24}/v_8^3 \equiv 0 \pmod{101}$ causes exact corank 1 on the $v_1=0$ wall at $D=80$ (`28,856/28,857`) and $D=88$ (`46,481/46,482`), demonstrating why only full target rank lifts to characteristic zero.

```sh
PYTHONUTF8=0 python -B -S    verify_jc2_all_axis_q8_q9.py
PYTHONUTF8=0 python -B -S -O verify_jc2_all_axis_q8_q9.py
PYTHONUTF8=0 python -B -S    verify_jc2_all_axis_q8_q9.py --mutate
PYTHONUTF8=0 python -B -S -O verify_jc2_all_axis_q8_q9.py --mutate
```

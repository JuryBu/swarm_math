# Scheme-Theoretic vs. Reduced Hecke Incidence Stein Factorizations and Exceptional Cartan Fixed Algebras for Hausel's ICM 2022 Conjecture 3.19(3)

## Target Problem, Four-Object Separation, Three-Tier Attribution, and Scope

- **Target Problem**: **T. Hausel**, *Enhanced mirror symmetry for Langlands dual Hitchin systems* (ICM 2022 Lecture; *Proc. ICM 2022*, Vol. 3, p. 2246; `arXiv:2112.09455v2`), **§§3.3–3.4, Conjecture 3.19(3)** (with Defs. 3.7, 3.17, Thms. 3.12, 3.18, Rems. 3.14, 3.20). For a reductive group $G$ and a fixed point $E$ in the $G$-Higgs moduli space whose dual dominant weight $\mu$ yields a **weight-multiplicity-free** representation $V^\mu$ of $G^\vee$, Conjecture 3.19(3) links the restriction of the Hitchin map to the Białynicki–Birula (BB) saturated closure $\overline{\overline{W_E^+}}$ with the ordinary cohomology ring $H^*(\overline{\mathrm{Gr}^\mu}; \mathbb{C})$.
- **Four Distinct Algebro-Geometric Objects Separated**:

```text
  W_E^+ (open upward flow) ~~~> \overline{\overline{W_E^+}} (BB saturated closure; scheme structure NOT claimed here)
                                              ^
                                              |  (closed immersion on central fiber & neighborhood)
  X_red (reduced total space) ------------->  X  \subset  \overline{Gr^\mu} x B  (equation-cut Hecke incidence)
      |                                       |
      v  Stein                                v  Stein
   Spec S  <-------------------------------  Spec D   (finite over Hitchin / jet base B, origin 0 \in B)
```

| Family / Benchmark | Quantifier of Conj. 3.19(3) | Equation-cut generic Stein rank / local structure | Reduced Stein generic rank / central fiber $S_0$ | Satake $\dim V^\mu$ |
|---|---|---|---|---|
| **Minimal witness** ($\mathrm{GL}_2, 2\omega_1$) | Inside ($m_0 = 1$) | Rank **$4$** ($1+2+1$); $D_{2,2;0} = \mathbb{C}[U,W]/(U^3, UW, W^2)$ (**non-Gorenstein**, socle dim $2$) | Rank **$3$**; $S_{2,2;0} = \mathbb{C}[U]/(U^3) \simeq H^{2*}$ | **$3$** |
| **Family I** ($\mathrm{GL}_n, m\omega_1$; $n, m \ge 2$) | Inside ($m_0 = 1$) | Rank **$n^m$**; $D_0 = (\mathbb{C}[\mathbf{z},\mathbf{x}]/(e_j(\mathbf{z}), x_i^n))^{S_m}$ | Rank **$\binom{n+m-1}{m}$**; $S_0 = (\mathbb{C}[\mathbf{x}]/(x_i^n))^{S_m} \simeq H^{2*}$ | **$\binom{n+m-1}{m}$** |
| **Quasi-minuscule** ($\mathrm{Sp}_{2n}, \theta^\vee$; $\mathrm{G}_2, \theta^\vee$) | Inside ($m_0 = 1$) | Rank **$3n+1$** / **$9$** (vertex $k[\mathfrak{t}]/\mathfrak{m}^2$); $\dim D_0 \ge 3n+1, 9$ | Rank **$2n+1$** / **$7$**; $S_0 = \mathbb{C}[U]/(U^{L+1}) \simeq H^{2*}$ | **$2n+1$** / **$7$** |
| **All 9 simple types** ($G, \theta^\vee$) | Outside when $m_0 > 1$ | Rank **$L + r + 1$** ($L = |W\theta^\vee|$) | Rank **$L + 1$** | **$L + m_0$** |
| **Rectangular $\mathrm{GL}_n$** ($(2^k, 0^{n-k})$; $\mathrm{GL}_4$ $k=2$) | Outside for $k \ge 2$ | Rank **$\binom{n}{k}^2$** ($\mathrm{GL}_4$: **$36$**); bottom ideal $J$ len $\binom{2k}{k}$ | Rank $\sum_a \frac{n!}{a!(2k-2a)!(n-2k+a)!}$ ($\mathrm{GL}_4$: **$19$**) | $\binom{n}{k}^2 - \binom{n}{k-1}\binom{n}{k+1}$ ($\mathrm{GL}_4$: **$20$**) |
| **Super-quasi-minuscule $F_4$** ($\beta^\vee = 2e_1$) | Outside ($m_0 = 4$) | Rank **$134$** ($24\cdot 1 + 24\cdot 4 + 14$); bottom $\mathbb{C}[h_1,\dots,h_4]/(Q, \mathfrak{m}^3)$, no indep. $u^2$ | Rank **$49$** ($24 + 24 + 1$) | **$52$** ($\dim \mathfrak{f}_4$) |
| **Super-quasi-minuscule $G_2$** ($\beta^\vee$) | Outside ($m_0 = 2$) | Rank **$45$** ($6\cdot 1 + 6\cdot 5 + 9$); $cg_2$ $\mathbb{C}[s,t]/(s^3, t^3, st)$, bottom $1+2q+4q^2+2q^3$ | Rank **$13$** ($6 + 6 + 1$) | **$14$** ($\dim \mathfrak{g}_2$) |

In every case, the naive central reduction is $(D_0)_{\mathrm{red}} = \mathbb{C}$ ($\dim 1 \neq S_0$).

- **Three-Tier Attribution**:
  - **Category I — Established Prior Theorems (Cited Foundations)**:
    - **P. Shlykov** (`arXiv:1903.12205`, *Proc. AMS*, Thm. 2.2): $\overline{\mathcal{O}_{\min}} \cap \mathfrak{t} = \operatorname{Spec} k[\mathfrak{t}]/\mathfrak{m}^2$ of length $1 + \operatorname{rk} G$ for **every** simple Lie algebra $\mathfrak{g}$.
    - **R. Biagioli, S. Faridi, and M. Rosas** (`arXiv:0803.0658`, Cor. 6.5, building on **C. De Concini–C. Procesi**, *Invent. Math.* **64** (1981), 203–219 and **T. Tanisaki**, *Tohoku Math. J.* **34** (1982), 575–585): exact rectangular Cartan intersection ideal $J = (x_1^2, \dots, x_{2k}^2, \sum x_i)$ of length $\binom{2k}{k}$.
    - **X. Zhu** (`arXiv:0710.5247`, *Adv. Math.* **221** (2009), §1.3, Thms. 0.2.2, 1.2.2, 2.1.2): $\mathrm{Gr}_T = (\mathrm{Gr}_G)^T$ and type $A$ torus-fixed subschemes / global product lengths ($n^m$, $\binom{n}{k}^2$).
    - **A. Malkin, V. Ostrik, and M. Vybornov** (*Duke Math. J.* **126** (2005), `arXiv:math/0305095`, §§2.2.3, 2.3.3, 3.1, Thm. 5.2(2), §§6.3.3, 7.6.4): minimal-orbit slice, Levi reduction, and $cg_2$.
    - **P. N. Achar and A. Henderson** (*Selecta Math.* **19** (2013), `arXiv:1108.4999`, Prop. 3.2, §5.2, Table 7): small-coweight $F_4$ single-orbit isomorphism and $G_2$ dense double cover.
    - **H. Nakajima and A. Weekes** (`arXiv:1907.06552`, §3(i), Thm. 4.1(2), Prop. A.1, Rem. A.2): symmetrizer Coulomb branch presentation of $cg_2$.
    - Plus wobbly-fiber, fat-line, and big-algebra precedents (**Hausel–Hitchin**, **González**, **Bejleri**, **Huang–Jiang–Oblomkov**, **Hausel–Rychlewicz**, **Hausel**, **N. T. S. Ngô**, **Panyushev**).
  - **Category II — Unified Reproofs, Three-Column Accounting, and Full-Family Applications**:
    - Full-family $\mathrm{GL}_n, m\omega_1$ dual Stein pushforwards $D$ vs. $S$, boundary cases $m = 1, n = 1$, non-Gorenstein $D_{2,2;0}$, rank-$2$ unsplit vs. split branch intersections, and exact reduced two-branch gluing for $\mathrm{Sp}_{2n}$ and $\mathrm{G}_2$.
    - Generic regular-semisimple localization via $T_A$-torsor triviality over $A = R[[z]]$ ($\operatorname{Pic}(A) = 0$) and Zhu §1.3 without representation weight-avoidance assumptions (eliminating the $\mathrm{PGL}_3$ $h(0) = \operatorname{diag}(1, 0, -1)$ weight-collision failure), with finite stratum sum indexed by $\lambda \in X_*(T), \lambda^+ \le \mu$ and transverse formal product $\widehat{U} \times \widehat{S}_\lambda$.
    - 10-line type-free split-Casimir lift $q P(c - \Omega)/c$ reproving Shlykov Thm. 2.2 with exact $\dim V(2\theta)_0$ across all simple types, nine-simple-type three-column generic-rank table ($L+r+1$ / $L+1$ / $L+m_0$), and general $\mathrm{GL}_n$ rectangular three-column accounting (`36/19/20` for $\mathrm{GL}_4$) with constructible square-free Gröbner basis.
  - **Category III — New Exact Local Fixed-Subscheme Multiplicative Presentations in Exceptional Types $F_4$ and $G_2$**:
    - **$F_4$ ($\beta^\vee = 2e_1$)**: intermediate $C_3$ slice (length $4$), bottom closed graph $x \mapsto I + u A + u^2 A^2/2$ in $V_{26}$ (no independent second-order parameter), and exact bottom Cartan fixed algebra $\mathcal{O}(X_s^T) = \mathbb{C}[h_1, h_2, h_3, h_4]/(Q, \mathfrak{m}^3)$ (Hilbert series $1 + 4q + 9q^2$, length $14$), totaling **134 / 49 / 52**.
    - **$G_2$ ($\beta^\vee$)**: intermediate framed $cg_2$ fixed ring $\mathbb{C}[s, t]/(s^3, t^3, st)$ (length $5$) via a 4-step equivariant derivation from Nakajima–Weekes, and exact bottom Cartan fixed algebra with genuine second-order Lie component $Z = Y - X^2/2$ (negating uniqueness of recovery from $X$, not a transcendentally free parameter) and weighted Hilbert series $1 + 2q + 4q^2 + 2q^3$ (length $9$) proved via the two non-isomorphic $77$-dimensional $G_2$-modules $V(3\beta) \not\cong V(2\theta)$, totaling **45 / 13 / 14**.
    - Distinguished explicitly in `proof.md` §2.3 from **M. Besson–S. Liang** (`arXiv:2608.24226`, derived enhancements) and **M. Varagnolo–E. Vasserot** (`arXiv:2611.27331`, §10 & App. C.2, smooth $4$-fold Kirwan image carrying odd-degree cohomology).

- **Honest Scope Boundaries**:
  - Does **not** identify the scheme structure of the BB saturated closure $\overline{\overline{W_E^+}}$ in Conjecture 3.19(3), nor claim that positive-dimensional central fibers refute the global-functions/mirror-algebra reading or parts (1)–(2).
  - Most non-minuscule examples in §§6–9 (adjoint/little-adjoint cases with $m_0 > 1$, rectangular $k \ge 2$, super-quasi-minuscule $F_4, G_2$) lie **outside** the weight-multiplicity-free quantifier of Conjecture 3.19(3).
  - Does **not** compute the full zero-parameter multiplication table of the unreduced global Stein algebra $D_0$ across the discriminant for non-type-$A$ families (establishes exact generic local fixed rings, generic Stein ranks, and Nakayama lower bounds).

## Main Result Summary

1. **Regular Stability and Closed Immersion (`proof.md`, §3)**:
   - For $2g - 2 > m$ ($\mathrm{GL}_n, m\omega_1$; $\mathrm{SL}_n$ descent requiring $n \mid m$) and $g \ge 3$ ($\mathrm{Sp}_{2n}, \mathrm{G}_2$), every central Hecke modification is regularly stable, and Fitting-ideal fixed determinant + $Z$-gerbe torsor triviality + Stacks Project Tag `06ND` yield a closed immersion of $X_0$ (and $X_W$ over an open $W \ni 0$) into $\mathcal{M}_G(C)$.
2. **Full-Family $\mathrm{GL}_n, m\omega_1$ Dual Stein Algebras & Rank-Two Tangency (`proof.md`, §§4–5)**:
   - Exact global presentations $D = [R[\mathbf{z},\mathbf{x}]/(e_j(\mathbf{z}), P(z_i, x_i))]^{S_m}$ (rank $n^m$) and $S = [R[\mathbf{x}]/(P(0, x_i))]^{S_m}$ (rank $\binom{n+m-1}{m}$, $D_{\mathrm{red}} = S$), including boundary cases $m = 1, n = 1$, non-Gorenstein $D_{2,2;0} = \mathbb{C}[U, W]/(U^3, UW, W^2)$, and rank-$2$ branch intersections (length $2$ vs. $1$ on unsplit $d$, length $1$ on split $a$).
3. **Generic Regular-Semisimple Localization, Minimal Orbits, Reduced Quasi-Minuscule Gluing, and Nine-Type Table (`proof.md`, §6)**:
   - Exact generic identification $X_\eta \times_{k(\eta)} F \cong (\overline{\mathrm{Gr}^\mu})^T$ via $T_A$-torsor triviality over $A = R[[z]]$ and Zhu §1.3; exact stratum sum over $\lambda \in X_*(T), \lambda^+ \le \mu$; transverse stabilizer-complement product $\widehat{U} \times \widehat{S}_\lambda$; type-free split-Casimir lift $q P(c - \Omega)/c$; exact reduced two-branch gluing $\Gamma(X_{\mathrm{red}}, \mathcal{O}_{X_{\mathrm{red}}}) \cong R[U]/(U P_\mu(U))$ for $\mathrm{Sp}_{2n}$ and $\mathrm{G}_2$; and nine-simple-type three-column table (`Eq` $L+r+1$ / `Red` $L+1$ / `Satake` $L+m_0$).
4. **Type $A$ Two-Row & Rectangular Coweights (`proof.md`, §7)**:
   - Two-row $(2, 1)$ triple $n\binom{n}{2}$ / $n(n-1)+\binom{n}{3}$ / $n(n^2-1)/3$; rectangular $(2^k, 0^k)$ Cartan ideal $J$ (BFR Cor. 6.5) with $\mathfrak{sl}_2$-Lefschetz Hilbert polynomial and constructible square-free Gröbner basis; and general $\mathrm{GL}_n$ rectangular accounting yielding **36 / 19 / 20** for $\mathrm{GL}_4$.
5. **Exceptional Super-Quasi-Minuscule Fixed Algebras in $F_4$ and $G_2$ (`proof.md`, §§8–9)**:
   - **$F_4$ (`2e_1`)**: intermediate $C_3$ ($6$ long, $12$ short roots, length $4$), bottom closed graph $I + uA + u^2 A^2/2$ in $V_{26}$, exact bottom ring $\mathbb{C}[h_1,\dots,h_4]/(Q, \mathfrak{m}^3)$ (via $S^2\mathfrak{f}_4 = \mathbf{1} \oplus V(2\beta) \oplus V(2\theta)$ and $16$ half-root cubic character sums with coefficient $12$), Hilbert $1 + 4q + 9q^2$ (length $14$), total **134 / 49 / 52**.
   - **$G_2$ ($\beta^\vee$)**: intermediate framed $cg_2$ fixed ring $\mathbb{C}[s, t]/(s^3, t^3, st)$ (length $5$, 4-step Nakajima–Weekes equivariant derivation), dense long-$A_2$ arc $I + uX + u^2 Y$ with $Z = Y - X^2/2$, Cartan-restricted upper-bound derivation separating $i \neq j$ and $i = j$, and lower bound via $V(3\beta) \not\cong V(2\theta)$ ($77 \not\cong 77$), exact weighted Hilbert $1 + 2q + 4q^2 + 2q^3$ (length $9$), total **45 / 13 / 14**.

## Files & Reproducible Verification

| File | Description |
|---|---|
| [`proof.md`](proof.md) | Complete self-contained research monograph (Sections 1–11), four-object diagram and comparison table, three-tier attribution, full-family proofs, $T_A$-torsor localization, nine-type table, rectangular $\mathrm{GL}_n$ Gröbner construction, exceptional $F_4$/$G_2$ multiplicative algebras, literature comparison table, and 33-entry primary bibliography |
| [`verify_hausel_conj319_stein_factorization.py`](verify_hausel_conj319_stein_factorization.py) | Standalone Python 3.9+ stdlib-only exact integer/`Fraction` algebraic verifier (pure 7-bit ASCII, pure LF, $\le 115$ cols, no shebang, zero floats, zero bare `assert`, zero `ast.Div`, zero `Path.write_text`) covering 10 algebraic suites and **56 physical source-mutation tests** |

### Verification Commands

```sh
PYTHONUTF8=0 python -B -S verify_hausel_conj319_stein_factorization.py
PYTHONUTF8=0 python -B -S -O verify_hausel_conj319_stein_factorization.py
PYTHONUTF8=0 python -B -S verify_hausel_conj319_stein_factorization.py --mutate
PYTHONUTF8=0 python -B -S -O verify_hausel_conj319_stein_factorization.py --mutate
PYTHONUTF8=0 python -B -S verify_hausel_conj319_stein_factorization.py --basis 4
```

**Verified Execution Record (Windows x86-64, CPython 3.9.13, `PYTHONUTF8=0`)**:
- Source file `verify_hausel_conj319_stein_factorization.py`: `46,520` bytes, SHA-256 `e7ce51751b8cc71b0d2f6c10b6d90b092da18e3bc0b6d80c7f5e03111b7518df`.
- Default run (`-B -S` and `-B -S -O`): exit code `0`, `0` bytes on `stderr`, `10/10` exact algebraic modules passed, `56/56` physical source mutants killed cleanly in both modes (`112` child process rejections with exit code `23` and exact `FAIL <tag>` diagnostics), and byte-identical `371`-byte ASCII/LF `stdout`:
  - `stdout` SHA-256: `6a3ada1a928206456b536612b04b09f72d641dbfc6f3773511f3a3ff7d9bcf58`.
- Mutation-only run (`--mutate`, `-B -S` and `-B -S -O`): exit code `0`, `0` bytes on `stderr`, and byte-identical `72`-byte ASCII/LF `stdout`:
  - `stdout` SHA-256: `e55fd6a66984be150f58c4534e4d396fa791e9eb065a2751724c3c335266d894`.
- Explicit rectangular Gröbner basis inspection (`--basis 4`, `-B -S` and `-B -S -O`): exit code `0`, `0` bytes on `stderr`, and byte-identical `486`-byte ASCII/LF `stdout`:
  - `stdout` SHA-256: `910dfe9cacac5786a3f4f558816ff8f118b047e4df9073879182863be755ad57`.

## Priority & Attribution Note

- **External Audit Window**: Audited through `2026-12-27` against commit `a0af076c5947c0429c62e8c9938f001a6e095898` (`2026-12-25T23:22:49Z`, upgrading initial commit `db15ae8fe3045b8432de4879cf15b2310cdd6254` of `2026-12-25T20:48:24Z`) across all 14 academic, preprint, and formalization sources.
- **Non-Overlap & Scope Separation**: No external paper or repository establishes the scheme-theoretic versus reduced Hecke incidence Stein-rank dichotomy or the explicit Cartan fixed-subscheme presentations for rectangular $\mathrm{GL}_n$ and super-quasi-minuscule $F_4$ (`134` vs. `49` vs. `52`) and $G_2$ (`45` vs. `13` vs. `14`). Concurrent works by Hausel (`arXiv:2509.20159v2`), González (`arXiv:2503.01289v1`), N. T. S. Ngô (*SIGMA* **22** (2026), 024, `arXiv:2501.04605v2`), Besson–Liang (`arXiv:2608.24226v1`), Huang–Jiang–Oblomkov (`arXiv:2610.34676v1`), and Varagnolo–Vasserot (`arXiv:2611.27331v1`) treat distinct objects as cited in `proof.md`. The intrinsic scheme structure of the Białynicki–Birula saturated closure $\overline{\overline{W_E^+}}$ in Hausel's Conjecture 3.19(3) remains open.

# Rank-Two Ordinary Vector Bundle Counterexample on an Abelian Surface to Weak Semiregularity on the Hochschild Evaluation Image (Markman ICM 2026 Question 11.4)

## Target Problem, Three-Tier Attribution, and Exact Scope

- **Target Problem**: **E. Markman**, *ICM 2026 Lecture* (`arXiv:2509.23403v2`; *Proc. ICM 2026*, Vol. 3, `doi:10.1137/25M1803796`), **§2 (Theorem 2.1) and §11.4 (Lemma 11.3 & Question 11.4)** (see also `arXiv:2502.03415v2`, §§7–8, Lemma 8.3.4, Rem. 8.3.5): *"Is the surjectivity of $\mathrm{ev}_E$ needed in Lemma 11.3?"*—specifically, whether injectivity of the Buchweitz–Flenner semiregularity map $\sigma$ merely on the image of the full Hochschild evaluation map $\mathrm{ev}_E : HH^2(Y) \to \operatorname{Ext}^2(E, E)$ suffices to preserve the deformation-extension conclusion of Theorem 2.1 (for ordinary or twisted coherent sheaves).
- **Three-Tier Prior-Art Attribution**:
  1. **Existing high-dimensional claim of a general negative answer**: The 2026 preprint **`rStation 51 (v3)`** (`https://rstation.ai/problems/hodge_conjecture/papers/51`, Thms. A–B) already claims a general negative answer to Question 11.4 via twisted sheaves on $8$-dimensional abelian varieties and ordinary bundles on Brauer–Severi spaces over $8$-dimensional abelian varieties. Its high-dimensional computations and supplemental certificates are **not** independently verified here. **We do not claim the first general negative answer to Question 11.4.**
  2. **Classical extension construction form**: Constructing a rank-$2$ vector bundle on a complex $2$-torus as a non-split extension of an ideal sheaf of a point twisted by a line bundle by a line bundle (and distinguishing saturated invertible subsheaves from subbundles) follows **G. Elencwajg and O. Forster**, *Ann. Inst. Fourier* **32**(4) (1982), 25–51 (§§1.1–1.3, §3, Prop. 4.9).
  3. **Delimited contribution of this entry**: An elementary, self-contained **$2$-dimensional abelian surface** ($Y = D^2$) example of an **ordinary** (untwisted, locally free, non-simple, non-semistable) rank-$2$ vector bundle $E$ satisfying weak injectivity of $\sigma$ on the full $HH^2(Y)$ evaluation image, along an explicit smooth $(1, 2)$-polarized analytic disc preserving all Chern character components of $E$, where **every** first-order lift fails to extend to second order—proved directly without external certificates via exact $R_2$ determinant square-root normalization and the three-line self-dual relative Fourier–Mukai Bockstein obstruction ($ba = 0$).
- **Honest Scope Boundaries**:
  - Does **not** cover simple vector bundles, slope-(semi)stable bundles, or the $8$-dimensional Weil secant-sheaf setting (on a surface, simple bundles are already genuinely semiregular by Serre duality).
  - Does **not** contradict the Buchweitz–Flenner semiregularity theorem (`arXiv:math/9912245`, `doi:10.1023/A:1023999012081`), which requires injectivity on all of $\operatorname{Ext}^2(E, E)$ (here $\dim \operatorname{Ext}^2(E, E) = 5$, $\dim \operatorname{im}(e_E) = 1$, and the actual second-order obstruction lies in $\ker(\sigma) \setminus \operatorname{im}(e_E)$).
  - Implies nothing about non-algebraicity of Weil or Hodge classes, does not represent independent journal peer review, and does not treat absence of literature hits as a certificate of absolute priority.

## Main Result Summary

Let $D = \mathbb{C}/(\mathbb{Z} + i\mathbb{Z})$, $Y = D \times D$, $p = (0, 0)$, $L = \mathcal{O}_D(0) \boxtimes \mathcal{O}_D(0)$ with $c_1(L) = e_1 + e_2$, and $Q = I_p L^{-1}$. Let $E$ be the unique (up to scaling) non-split extension
$$0 \longrightarrow L \xrightarrow{\;i\;} E \xrightarrow{\;q\;} I_p L^{-1} \longrightarrow 0.$$

1. **Ordinary Rank-$2$ Bundle and Square-Zero Endomorphism Radical** (`proof.md`, §2):
   - $E$ is an ordinary (untwisted, locally free) rank-$2$ vector bundle with $\det(E) \simeq \mathcal{O}_Y$, $\operatorname{ch}(E) = 2 + [p]$, and $c_2(E) = -[p]$.
   - $L \hookrightarrow E$ is a positive-slope saturated invertible subsheaf ($\mu_h(L) = 3 > 0 = \mu_h(E)$ for $h = e_1 + 2 e_2$), which is a subbundle outside $p$ (and has zero fiber map $i_p = 0$ at $p$).
   - $\operatorname{End}(E) = \mathbb{C}\cdot \mathrm{id}_E \oplus J$ with $J = i\,\operatorname{Hom}(Q, L)\,q \cong H^0(Y, L^2) \cong \mathbb{C}^4$, $J^2 = 0$; hence $\bigl(\dim\operatorname{Hom}, \dim\operatorname{Ext}^1, \dim\operatorname{Ext}^2\bigr) = (5, 6, 5)$.
   - By naturality of the full Hochschild action $e_E(x) \circ i = i[2] \circ e_L(x)$ (verified both via diagonal kernels and componentwise via Atiyah classes) and Serre trace cyclicity, $\operatorname{im}(e_E) \subseteq J^\perp$. Since $\sigma(e_E(z, 0, 0)) = 2z$, we obtain $\operatorname{im}(e_E) = J^\perp$ ($1$-dimensional), $\sigma|_{\operatorname{im}(e_E)}$ is an isomorphism, and
     $$(\sigma \circ e_E)(z, v, \pi) = 2z + \pi \lrcorner [p], \qquad \ker(e_E) = \ker(\sigma \circ e_E) \quad (\text{dim } 5).$$
     Every Kodaira–Spencer class $v \in H^1(Y, T_Y)$ satisfies $v \lrcorner \mathrm{At}(E) = 0$, so first-order locally free lifts $V_1$ exist along every first-order deformation of $Y$.

2. **Explicit $(1, 2)$-Polarized Analytic Disc** (`proof.md`, §3):
   - With $Z_j = X_j - i Y_j = 2\partial_{z_j}$, $c = e_j(Z_j, \bar{Z}_j) = 2i$, and anti-holomorphic subbundle $U_t = \langle \bar{Z}_1 + t Z_2,\, \bar{Z}_2 + 2t Z_1 \rangle$ on $\Delta = \{|t| < 1/\sqrt{2}\}$, the class $h = e_1 + 2 e_2$ satisfies both Riemann bilinear relations identically:
     $$h(U_t, U_t) \equiv 0, \qquad i\, h(U_t, \bar{U}_t) = 2(1 - 2|t|^2)\operatorname{diag}(1, 2) > 0,$$
     with normalized period matrix $\tau(t) = \frac{i}{1 - 2t^2}\bigl(\begin{smallmatrix} 1 + 2t^2 & 4t \\ 2t & 1 + 2t^2 \end{smallmatrix}\bigr)$ ($D_h \tau$ symmetric for $D_h = \operatorname{diag}(1, 2)$).
   - Thus $h$ induces a relative $(1, 2)$-polarization and family of isogenies $\lambda_h : \mathcal{Y} \to \widehat{\mathcal{Y}}$ over $\Delta$, preserving all Chern components $\operatorname{ch}(E) = 2 + [p]$, whereas $(e_1 + 4 e_2)(u, w) = 4 i t \neq 0$ leaves Hodge type at first order.

3. **Three-Line Self-Dual Bockstein Obstruction for Every First-Order Lift** (`proof.md`, §4):
   - For any hypothetical flat lift $V_2$ over $R_2 = \mathbb{C}[t]/(t^3)$ (automatically locally free), normalizing $\det(V_2) \simeq \mathcal{O}_{Y_2}$ directly on $R_2$ via the multiplicative finite binomial inverse square root $1 - \frac{1}{2}\eta + \frac{3}{8}\eta^2$ gives $V_1^\vee \simeq V_1$.
   - The forward relative Fourier–Mukai transform $C_n = \mathbf{R}p_{2*}(p_1^* V_n^{\mathrm{norm}} \otimes \mathcal{P}_n)$ has central cohomology given by three consecutive line bundles $S_0 = \Phi^0(L)$, $S_1 \simeq \mathcal{O}_{\widehat{Y}}$, and $S_2 = \Phi^2(L^{-1})$.
   - Over $\mathcal{O}_{\widehat{Y}_2, y}$, minimal free reduction yields rank-$1$ free terms in degrees $0, 1, 2$ whose modulo-$t^2$ differentials represent the global $\mathcal{O}_{\widehat{Y}}$-linear Bockstein maps $a : S_0 \to S_1$ and $b : S_1 \to S_2$; existence of $C_2$ forces $b \circ a = 0$ globally.
   - Relative Serre duality $C_1^\vee \simeq \iota^* C_1[2]$ (dual differentials $(-t b^T, +t a^T)$) implies $b \neq 0 \iff a \neq 0$. Because $\lambda_{h, 0}^* S_0$ has first Chern class $-(e_1 + 4 e_2)$, $S_0$ cannot extend to $\widehat{Y}_1$, forcing $a \neq 0$, hence $b \neq 0$, hence $b \circ a \neq 0$ on the integral surface $\widehat{Y}$—contradicting $b \circ a = 0$.

4. **Independent Appendix on Eight-Dimensional Integral Transforms** (`proof.md`, Appendix A):
   - Records exact self-contained notes on Markman (`arXiv:2502.03415v2`), including why a translated HM partner $G(F_1, t_b^* F_1)$ has unshifted cohomology at $(b, \mathcal{O}_X)$ in degrees $0, 4$ and shifted derived fiber in degrees $-4, 0$ (ruling out any single shift of a vector bundle), the positive-diagonal spin/Mukai Gram pairing $(8 q^2 \delta, 8 q \delta, 0)$, the étale descent vanishing requirement $\operatorname{Ext}^1(\mathcal{B}, \mathcal{B}\otimes L_\chi) = 0$, and the mod-$2$ Lagrangian incidence expectation $|\Sigma|/257$.

## Files & Reproducible Verification

| File | Description |
|---|---|
| [`proof.md`](proof.md) | Complete self-contained mathematical proof (Sections 1–6), literature comparison table, 19 primary references, and Appendix A on 8-dimensional transform invariants |
| [`verify_markman_q114_abelian_surface.py`](verify_markman_q114_abelian_surface.py) | Standalone Python 3.9+ stdlib-only exact integer/`Fraction`/`Poly` symbolic verifier (pure 7-bit ASCII, pure LF, $\le 115$ cols, no shebang, zero floats, zero bare `assert`, zero `/`, `\`, `**`, `.bit_count()`) with 34 physical source-mutation tests |

### Verification Commands

```sh
PYTHONUTF8=0 python -B -S verify_markman_q114_abelian_surface.py
PYTHONUTF8=0 python -B -S -O verify_markman_q114_abelian_surface.py
```

**Verified Execution Record (Windows x86-64, CPython 3.9.13 with `PYTHONUTF8=0` and default environment)**:
- Source file `verify_markman_q114_abelian_surface.py`: `16,917` bytes, SHA-256 `c2d30e91cf6962c3fc1f4885317f7154759011d9d1c34f84058fb211e60c66bb`.
- Both `-B -S` and `-B -S -O` exit with code `0`, `0` bytes on `stderr`, `34/34` physical source mutants killed cleanly across both interpreter modes (`68` child process rejections with exit code `23` and exact `FAIL <tag>` diagnostics), and byte-identical `201`-byte ASCII/LF `stdout`:
  - `stdout` SHA-256 (`-B -S` and `-B -S -O`): `8d86c9e6e8eff51f43b596dc843bd7176c9720586ca85d4d4008e7cc5b84b6dd`.

## Priority & Attribution Note

- **External Audit Window & Partial-Overlap Delineation**: Audited through `2026-12-27` against commit `d968125fdbe35b810279fe2e39a33020fa50688a` (`2026-12-25T20:31:32Z`). On the general negative answer to Question 11.4 of E. Markman (*Secant Sheaves and Weil Classes on Abelian Varieties*, Proc. ICM 2026, Vol. 3, pp. 586–602, `doi:10.1137/25M1803796`, `arXiv:2509.23403v2`), this entry has deliberate problem-level partial overlap with the prior high-dimensional negative resolution in `rStation Paper 51 (v3)` (*Weak semiregularity and obstructed bundles in algebraic families*, `2026-10-25T15:48:00Z`, $\Delta = -5{,}287{,}412\text{ s}$, using twisted sheaves on abelian eightfolds and untwisted bundles in dimension $m + 7 \ge 8$).
- **Unpreempted Surface Contribution**: Across all 14 audited sources (including ColdHarvest open card `arxiv-open-problems:2509.23403#4#record#a`, Preprints.org `doi:10.20944/preprints202611.0672.v1` by Deep Bhattacharjee and Ushashi Bhattacharya, and Zenodo records `23227940`, `23682740`, `25166238`, `25311661` on abelian fourfolds and eightfolds), no external work constructs an ordinary (untwisted, locally free) rank-2 vector bundle counterexample on a $2$-dimensional abelian surface $Y = D^2$.

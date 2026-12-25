# Uniform Real Linearity for Closed Non-Double Mixed 3-Manifolds ($\mathrm{GL}_{13}(\mathbb{R})$), Marked-Cusp Rigidity, $\mathrm{GL}_4(\mathbb{R})$ Hyperbolic Graphs, and Cone-Angle Phase Obstructions (On AFW Q7.3.1 & Kirby Problem 3.37(b))

## Target Problem & Exact Scope

- **Classical Context**: **M. Aschenbrenner, S. Friedl, and H. Wilton**, *3-Manifold Groups*, EMS Series of Lectures in Mathematics, 2015, **Question 7.3.1(1)–(2)** (pp. 120–121; author draft v3 **Question 9.14(2)**, p. 99); **R. İ. Baykur, R. Kirby, and D. Ruberman (eds.)**, *K3 — A New Problem List in Low-Dimensional Topology*, **Problem 3.37(a)–(b)** (p. 157, characteristic-zero linearity and uniform dimension bounds, distinct from Thurston's 4-dimensional Problem 3.33(A) resolved negatively by **Button** 2014). While **Przytycki–Wise** (*JAMS* **31** (2018), Thm. 1.1, Cor. 1.2) prove every mixed 3-manifold is virtually special and hence $\mathbb{Z}$-linear, finite-cover induction multiplies dimension by unbounded cover indices and yields no uniform bound.
- **Honest Scope Statement**: This entry establishes **conditional uniform real linear dimension upper bounds** ($\mathrm{GL}_{13}(\mathbb{R})$ for **closed non-double** orientable-base bipartite mixed 3-manifolds; $\mathrm{GL}_4(\mathbb{R})$ for marked-similarity all-hyperbolic graphs; and complementary $\mathrm{GL}_{14}(\mathbb{R})/\mathrm{GL}_{28}(\mathbb{R})$ bounds when free Seifert boundaries or non-orientable mirror-free bases are present) together with **sharp local and peripheral obstructions** (real-algebraic marked-cusp double-line rigidity, gap-truncation cusp-modulus rigidity, cone-angle adjoint phase determinant obstruction with explicit closed non-double counterexamples, and $1+k+1$ middle-rank obstructions). It does **not** resolve unconditional AFW Q7.3.1(2) or Kirby 3.37(b), does **not** prove global minimal dimension optimality ($6$ is minimal only under the fixed length-$1,2,3$ chain ansatz, not a global bound $D \ge 13$), does **not** cover same-type JSJ adjacencies ($S$–$S$, $H$–$H$) beyond identity doubles and similarity hyperbolic graphs, closed non-double non-orientable bases, or rationally null-homologous fiber slopes $[h] = 0$, and makes no claim of discreteness or convex projective geometry.

## Main Theorems

1. **Theorem 1 (Closed Non-Double Bipartite Mixed 3-Manifolds — $\mathrm{GL}_{13}(\mathbb{R})$)**:
   Let $M$ be a compact, **closed**, connected, orientable, irreducible mixed 3-manifold whose JSJ graph is a finite **bipartite multigraph** (cycles and parallel edges permitted) joining complete finite-volume hyperbolic pieces $H_v$ to orientable-base, mirror-free Seifert pieces $S_u$ with $\chi^{\mathrm{orb}}(\mathcal{O}_{S_u}) < 0$. Assume on each $H_v$ that:
   - every incident regular-fiber slope has $[h] \neq 0$ in $H_1(H_v; \mathbb{R})$ (yielding a single cohomology class $\psi_v \in H^1(H_v; \mathbb{R})$ non-vanishing on all incident $h$, with ratios $t_i = \psi_v(d_i)/\psi_v(h)$); and
   - there exists a **single** representation $\eta_v : \pi_1(H_v) \to \mathrm{PSL}_2(\mathbb{C})$ simultaneously killing $h$ and mapping each complementary section slope $d_i$ to a loxodromic element (e.g. via simultaneous multi-cusp hyperbolic Dehn filling along sufficiently long slopes, **Lackenby** *Math. Ann.* 2018, Thm. 2.1).

   Assume each $S_u$ (genus $g$, $m \ge 1$ boundaries, $k \ge 0$ cone points of orders $\alpha_j$, Euler number $E = b + \sum a_j/\alpha_j$, oriented complete cusp ratios $\tau_i = a_i' + i b_i'$, $b_i' \neq 0$) satisfies:
   - **$g \ge 1$** (any $m \ge 1, k \ge 0$ — **a single handle suffices** via graded commutator surjectivity in $Z_{\mathrm{GL}_6}(N)$, with no cancellation requirement on $\operatorname{Im}\tau_i$); or
   - **$g = 0$, $m + k \ge 4$**, a globally compatible choice of $\{\psi_v\}$ satisfies $\sum a_i' = \sum t_i = E$ on every $g = 0$ piece, and the exact **Lorentz-length mass-split criterion** holds ($m \ge 4$; or $m = 3$ with $\max |b_i'| \ge \sum_{\text{other}} |b_j'|$; or $m = 2$ with $|b_1'| = |b_2'|$ — allowing negative scalars in $\mathrm{GL}_6(\mathbb{R})$, so same-sign $b_i'$ are allowed while equal triples $(2, 2, 2)$ fail); or
   - any remaining $\chi^{\mathrm{orb}} < 0$, $g = 0$ orbifold admitting a faithful $\mathrm{PSL}_2(\mathbb{C})$ base representation with the prescribed boundary loxodromic conjugacy classes (up to inversion) together with the same sum and mass-split conditions.

   Then $\pi_1(M) \hookrightarrow \mathrm{GL}_{13}(\mathbb{R})$ directly (no finite covers, no free boundaries, no doubling). Key ingredients:
   - **Lemma 1**: Single-handle graded **group** commutator surjectivity onto all of $I + \mathfrak{z}_{\ge 2} \subset Z_{\mathrm{GL}_6}(N)$ (complete 11D positive grading, all 55 bracket pairs, exact non-zero and zero quadratic branches, unconditional rank-2 cubic correction, and quartic $G$-shift).
   - **Lemma 2**: Prescribed-multiplier **non-discrete** faithful $\mathrm{PSL}_2(\mathbb{C})$ base-orbifold representations for all $g \ge 1$ and $g = 0, m \ge 2, m+k \ge 4$, using non-elementary pants decompositions, Fricke charts (**Goldman** `0901.1404`), transcendental free-product witnesses (**Shalen** 1979), an explicit equal-trace self-seam ping-pong witness $B_s$ ($g = 1, m = 1, k = 0$), intrinsic marked-end peripheral rigidity ($a = b, g \in \langle d_a \rangle$) without discreteness, and seam twists $\{z_e\}$ chosen algebraically independent over the countable field $K_1$ generated by all fixed pants matrices, eigenbases, and intertwiners.
   - **Two equivalent global completions**: Deleting the shared trivial line yields a **12D real pointed detector** $(W = V_6 \oplus \mathfrak{sl}_2(\mathbb{C})_{\mathbb{R}}, Z, \lambda)$ satisfying all four hypotheses of **Wu–Ye** (`arXiv:2610.17608v1`, Thm. 2.3, $n = 12 \mapsto 13$); we also provide a completely self-contained 13D square-zero shear / spanning-tree / repeated-edge cyclic-trace proof.

2. **Theorem 2 (Gap-Truncation Homomorphism $\Theta$ & Real Cusp-Modulus Obstruction)**:
   Crediting **Elashvili–Grélaud** (*C. R. Acad. Sci. Paris* **317** (1993), 445–447) for the type-A reachable nilpotent criterion $e \in [\mathfrak{g}^e, \mathfrak{g}^e]$ (gap-free Jordan partition from $1$), any real nilpotent $N$ missing a block size $s < d_{\max}$ admits an explicit additive first-order dual-number trace homomorphism $\Theta(X) = \operatorname{tr}(A_1(X) A_0(X)^{-1})$ on $Z_{\mathrm{GL}}(N)$. Applied to the full restricted representation (or an $S$-invariant subquotient) of any nontrivial real-algebraic $\mathrm{PSL}_2(\mathbb{C})$ representation after aligning the same marked fiber $h$, this enforces $\sum_i \operatorname{Re}\tau_i = E$.

3. **Theorem 3 (Cone-Angle Adjoint Phase Determinant Obstruction & Closed Non-Double Counterexamples)**:
   For fiber cone angle $\theta = 2\pi/N$ ($N > 2$) and $\mathrm{PSL}_2(\mathbb{C})$ boundary log-multipliers $w_i = i\theta(\tau_i + o(1))$ (**Neumann–Zagier** 1985 Lemma 4.1; **Thurston** generalized surgery via **Boileau–Porti** 2001 App. B Thm. B.1.1 & **Petronio–Porti** `math/9901045`), extending the 6D staircase plus $\mathrm{Ad}_{\mathbb{R}}(\rho_{\mathrm{cone}}) \oplus 1$ across $S$ (even with arbitrary mixed $\mathrm{GL}_{13}$ conjugations) forces $L(\sum_i \operatorname{Im} w_i - E \theta) \in \pi\mathbb{Z}$ ($L = \operatorname{lcm}_j \alpha_j$) on the $S$-invariant 2D $\zeta$-eigenspace $K$, forcing $\sum_i \operatorname{Re}\tau_i = E$ as $N \to \infty$. Gluing $S = \Sigma_{g,1} \times S^1$ ($g \ge 1$) to any hyperbolic knot exterior $S^3 \setminus K$ with three distinct rational lines on the unique JSJ torus yields explicit **closed irreducible non-double** manifolds exhibiting both the meridian cone-angle obstruction ($b \neq 0, \operatorname{Re}\tau$) and genuine closed non-double Theorem 1 examples (sufficiently long non-null-homologous slope $h = n\mu + \lambda$).

4. **Theorem P (Marked-Cusp Rigidity Wall for Real-Algebraic Functors)** *(preserved)*:
   For any nontrivial real-algebraic $R : \mathrm{Res}_{\mathbb{C}/\mathbb{R}}\mathrm{SL}_2 \to \mathrm{GL}(V)$, two markings $\tau_1, \tau_2$ yield real-conjugate marked $\mathbb{Z}^2$-actions iff $A = \tau_2 \tau_1^{-1}$ is a Euclidean similarity or anti-similarity (fixed top-power rank-drop locus $\{x=0\} \cup \{y=0\}$ plus real-invertible conjugation intertwiner).

5. **Theorem A (All-Hyperbolic Marked-Similarity Graphs — $\mathrm{GL}_4(\mathbb{R})$)** *(preserved)*:
   Arbitrary marked similarity/anti-similarity hyperbolic torus-cusp graphs (including non-orientable pieces via $\mathrm{O}^+(3,1)$, self-loops, parallel edges, and free cusps) embed in $\mathrm{GL}_4(\mathbb{R})$.

6. **Theorems B & C (Complementary Free-Boundary, Identity-Double & Non-Orientable-Base Bounds — $\mathrm{GL}_{14}(\mathbb{R})$ / $\mathrm{GL}_{28}(\mathbb{R})$)** *(preserved)*:
   When every $S$-piece has a free boundary torus, the dual-adjoint model gives $\mathrm{GL}_{14}(\mathbb{R})$ (orientable $S$-bases) and $\mathrm{GL}_{28}(\mathbb{R})$ (non-orientable mirror-free $S$-bases via the boundary-collar index-$\le 2$ cover), without requiring $[h] \neq 0$ or $g = 0$ mass splits, and extends to the closed identity double $D(M)$.

7. **Peripheral Obstructions (Zero-Homology Fibers, $1+k+1$ Cup Middle Rank, & Mod-2 Spin Signs)**:
   When $[h] = 0 \in H_1(H_v; \mathbb{R})$, the 6D fiber partition degenerates $[3,2,1] \to [3,1,1,1]$, restoring gap $2$; any $1+k+1$ cup-product extension over complete Lorentz/$\mathrm{Ad}$ middle blocks has $\operatorname{rk}(R(h)-I) \ge 2$ and cannot match a rank-$1$ Seifert fiber; and **Menal-Ferrer–Porti** (`arXiv:1001.2242`, Corollaries 3.10 & 3.11, crediting **Calegari** `math/0510416`) force trace $-2$ on every mod-2 null-homologous essential peripheral curve (bypassed cleanly by all our projective/Lorentz/adjoint constructions).

## Precedents & Delimited Contribution

| Reference | Established Scope / Mechanism | Relationship to This Entry |
|---|---|---|
| **Przytycki–Wise** (*JAMS* **31** (2018), Thm. 1.1, Cor. 1.2) | Virtual specialization and $\mathbb{Z}$-linearity of all mixed 3-manifolds | Gives linearity without uniform dimension; our Theorems 1 and B–C give uniform real dimension on unpassed groups. |
| **Elashvili–Grélaud** (*C. R. Acad. Sci. Paris* **317** (1993), 445–447) | Type-A reachable nilpotent criterion $e \in [\mathfrak{g}^e, \mathfrak{g}^e]$ (gap-free Jordan partition from $1$) | Exact Lie-algebraic precedent for Theorem 2(2); our additions are the real-group homomorphism $\Theta$, $\sum \operatorname{Re}\tau_i = E$, and single-handle graded **group** commutator surjectivity (Lemma 1). |
| **Wise** (`2610.13801v1`) & **Wu–Ye** (`2610.17608v1`, Thms. 0.1, 1.4, 2.3, Prop. 3.8) | Graph-manifold covers ($\mathrm{GL}_5(\mathbb{Q}[u])$, $\mathrm{GL}_{73}(\mathbb{R})$) and abstract $n \mapsto n+1$ pointed graph-of-groups detection (Thm. 2.3) | Direct combinatorial precedents: our 12D real cross-type $H/S$ vertex data satisfies Wu–Ye Thm. 2.3 verbatim ($12 \mapsto 13$); our novelty is constructing those compatible mixed $H/S$ vertex models. |
| **Q. Guo** (`2612.33821v1`, Thms. 1–2, §4) & **W. Liu** (`hexagon:2612.04159v1`, unrefereed) | Seifert uniform bounds ($\mathrm{GL}_{10}/\mathrm{GL}_5$, 3D open-boundary, §4 cup extensions); announced graph-manifold bounds (686/1372) | Do not treat hyperbolic pieces or prescribed hyperbolic cusp matching; Guo §4 informs our §9.2 middle-rank cup comparison. |
| **Goldman** (`0901.1404`) & **Shalen** (*JPAA* 1979) | 2-generator $\mathrm{SL}_2$ Fricke charts; transcendental conjugation for amalgams | Precedents used in Lemma 2; our additions are prescribed complex multipliers with cone orders, self-seam witness $B_s$, and strictly ordered $K_1$-independent seam twists. |
| **Neumann–Zagier** (1985 Lemma 4.1), **Thurston / Boileau–Porti** (2001) / **Petronio–Porti** (`9901045`), **Hodgson–Kerckhoff** (2005), **Lackenby** (2018), **Lackenby–Meyerhoff** (`0808.1176`) | Generalized multi-cusp Dehn surgery, $w_i = u_i(\tau_i + o(1))$, geodesic-core fillings, 1-cusped exceptional surgery bound ($\le 10$) | Geometric foundations for Axis Condition F and Theorem 3's cone-angle adjoint phase congruence. |
| **Calegari** (`math/0510416`) & **Menal-Ferrer–Porti** (`1001.2242` Cor. 3.10–3.11; *AMBP* 2012) | Mod-2 null-homologous peripheral trace $-2$; 1-cusped nonpositive spin lifts; local character coordinates | Explains why unsigned $\mathrm{SL}_2$ cusp lifts fail and why all constructions here act projectively. |

## Files & Reproducible Verification

| File | Description |
|---|---|
| [`proof.md`](proof.md) | Complete self-contained monograph containing Theorems 1, 2, 3, P, A, B, and C, Lemmas 1 and 2, Proposition 4.1, Wu–Ye Thm. 2.3 12D detector verification, explicit closed non-double counterexample/positive families, obstruction analysis, and 33 primary references |
| [`verify_mixed_3mfd_linearity.py`](verify_mixed_3mfd_linearity.py) | Standalone Python 3.9+ stdlib-only exact integer/`Fraction`/`Gauss`/cyclotomic verifier (`35,374` bytes, pure 7-bit ASCII, pure LF, max col `108 <= 115`, no shebang, zero floats, zero `ast.Div`/`FloorDiv`/`Pow`/`Assert`, zero `bit_count`/`write_text(`) with **42 physical source-level semantic mutations** |

### Verification Commands

```sh
PYTHONUTF8=0 python -B -S verify_mixed_3mfd_linearity.py
PYTHONUTF8=0 python -B -S -O verify_mixed_3mfd_linearity.py
PYTHONUTF8=0 python -B -S verify_mixed_3mfd_linearity.py --mutate
PYTHONUTF8=0 python -B -S -O verify_mixed_3mfd_linearity.py --mutate
```

**Verified Execution Record (Windows x86-64, CPython 3.9.13 with `PYTHONUTF8=0`)**:
- Source file `verify_mixed_3mfd_linearity.py`: `35,374` bytes, SHA-256 `52aa8a8bebc09b555736b3e3500312b9c0a162e01ff31a36401dfe37ff7a39d7`.
- Default mode (`-B -S` and `-B -S -O`): exit code `0`, `0` bytes on `stderr`, byte-identical `552`-byte ASCII/LF `stdout`, SHA-256 `dfeb3b0e212ea68146ec28b4a2729945ea92790e981ed64f3eb986b1595b0f05`.
- Mutation mode (`-B -S --mutate` and `-B -S -O --mutate`): exit code `0`, `0` bytes on `stderr`, **`42/42` physical source mutants killed** in both modes (`84` isolated child-process semantic rejections with exit code `71` and exact failure labels), byte-identical `613`-byte ASCII/LF `stdout`, SHA-256 `4421e871b97c5d1817a3ee26f6065542393ad88479b6dd6322565195106177aa`.

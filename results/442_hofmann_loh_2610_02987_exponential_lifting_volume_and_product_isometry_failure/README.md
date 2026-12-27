# Negative Resolution of Hofmann–Löh Questions 5.16 and 9.20: Exponential Cohomological Lifting Volume in Finite Covers and Failure of Product Isometry for the Simplicial Seminorm (`arXiv:2610.02987v1`)

## Target Problems
- **Source**: Franziska Hofmann and Clara Löh, *Quantitative chain extensions and integral cohomological fillings*, `arXiv:2610.02987v1 [math.GT]` (2 October 2026, 43 pp.; Definition 5.1 p. 9, Corollary 5.12 p. 13, **Question 5.16 p. 14**, **Question 9.20 p. 43**).
- **Question 5.16 (p. 14)**: *Given a finite CW-complex $X$ and $k \in \mathbb{N}$, does there exist a constant $c \in \mathbb{R}_{\ge 0}$ such that $L_k^F(C_*^{\mathrm{cell}}(\overline{X})) \le c$ for every finite-sheeted covering $\overline{X} \to X$ with the induced CW-structure?*
- **Question 9.20 (p. 43)**: *Let $f : X \to X'$ and $g : Y \to Y'$ be continuous maps and $n \in \mathbb{N}$ such that $H_p(f;\mathbb{R})$ and $H_q(g;\mathbb{R})$ preserve the simplicial $\ell^1$-seminorm for all $p, q \in \{0, \dots, n\}$. Does $H_n(f \times g; \mathbb{R})$ also preserve the simplicial $\ell^1$-seminorm?*

## Main Results (Complete Negative Resolution of Both Questions)
1. **Theorem 1 & Corollary 2 (Negative Answer to Question 5.16 in Every Positive Degree $k \ge 1$)**:
   For the fixed finite three-generator one-relator $2$-complex $X = \langle s, t, a \mid [t, s a s^{-1} a^{-2}] \rangle$ and every $m \ge 2$, there is an explicit connected $m$-sheeted covering $X_m \to X$ with the induced cellular structure whose integral first homology is **torsion-free**, $H_1(X_m; \mathbb{Z}) \cong \mathbb{Z}^{m+3}$, yet for **every subfield $F \subseteq \mathbb{R}$** (in particular $F \supseteq \mathbb{Q}$),
   $$L_1^F(C_*^{\mathrm{cell}}(X_m)) = 2^{m-3} \xrightarrow[m \to \infty]{} \infty.$$
   Taking products with spheres $X_m \times S^{k-1} \to X \times S^{k-1}$ extends the exact exponential formula $L_k^F = 2^{m-3}$ to **every positive degree $k \ge 1$** over a fixed finite CW-base in each degree.
2. **Theorem 5 (Negative Answer to Question 9.20 in Degree $n = 4$)**:
   Let $S$ be an oriented closed hyperbolic surface of genus $2$, $W$ a tree-wedge of $N = 16$ copies $S_1, \dots, S_{16}$ of $S$, and $P = \prod_{v \in I} S$ where $I = \{-1, 1\}^{16} \cup \{e_1, \dots, e_{16}\}$ ($|I| = 65,552$). The explicit continuous map $f : W \to P$ induces **injective $\ell^1$-seminorm-preserving maps $H_j(f;\mathbb{R})$ in every degree $j \ge 0$**. Yet for the $16 \times 16$ Sylvester matrix $A$ ($A^\mathsf{T} A = 16 I$, rank $16$) and the integral $4$-class $z_A = \sum_{i,j=1}^{16} A_{ij} w_i \times w_j$ (a rank-$16$ sum of elementary cross products, not a single decomposable tensor), simultaneous tree-median bounded area calibration yields $\|z_A\|_1 \ge 4096$, while Bucher-Karlsson's $\|[S \times S]\|_1 = 24$ together with Grothendieck's Gaussian sign factorization ($\sinh(\pi/2) < 5/2$) gives
   $$\|(f \times f)_* z_A\|_1 \le 24 \cdot 64 \sinh(\pi/2) < 3840 < 4096 \le \|z_A\|_1.$$

### Scope & Prior-Art Boundaries
- **Question 5.16 context**: In `arXiv:2610.02987v1`, Remark 5.4 already exhibits unbounded lifting volume $d/2$ using varying marked boundary complexes $(d, 1)$, but not induced cellular coverings of a fixed finite CW-base; our construction resolves Question 5.16 over a fixed finite base with torsion-free $H_1$. We also note a boundary-control subtlety in `arXiv:2610.02987v1` Example 5.3 for the $m$-edge circle ($L_1^F = 1/(2m)$), while noting that the weaker upper bound actually used in Proposition 5.6 via Definition 4.2 is unaffected.
- **Question 9.20 context**: Our construction combines two established mechanisms—tree-median localization in bounded cohomology (Bucher–Burger–Frigerio–Iozzi–Pagliantini–Pozzetti 2014) and Grothendieck's $\sinh(\pi/2)$ sign factorization (Grothendieck 1953/1956; Pisier 2012 §3; Oertel 2024 eq. (4.1.1))—into a single map $f : W \to P$ satisfying all topological and homological isometry hypotheses of Question 9.20. Because $z_A$ has tensor rank $16$, Theorem 5 is completely compatible with multiplicativity results for single **decomposable** cross products $\alpha \times \beta$ (e.g., Heuer–Löh 2020, Cor. 2.11 & Thm. 7.1; Blanchi 2026 preprint on $(2,2)$ decomposable cross products).

## Files
- [`proof.md`](proof.md): Complete self-contained proof incorporating all four minor-revision refinements from independent zero-code blind referee audit (subfield $F \subseteq \mathbb{R}$ and positive-degree $k \ge 1$ precision, Remark 5.4 / Proposition 5.6 attribution, full primary-source publication metadata including Grothendieck and Bucher et al. preprint vs. published theorem numbers, and tensor-rank-$16$ vs. decomposable cross-product distinction).
- [`verify_hofmann_loh_2610_02987_lifting_and_product.py`](verify_hofmann_loh_2610_02987_lifting_and_product.py): Standalone pure Python 3.9+ stdlib-only exact verifier (zero floats, zero `ast.Div`, zero bare `assert`, pure 7-bit ASCII / LF). Independently certifies cover connectivity, unimodular Smith normal form and torsion-free $H_1 \cong \mathbb{Z}^{m+3}$, exact continuous fundamental-domain covering radius $2^{m-3}$, tree-median localization, Alexander–Whitney pairing $4096$, strict rational enclosure $\sinh(\pi/2) < 5/2$ giving $3840 < 4096$, and `33/33` true-source physical mutants (`survivors=0`), cross-validated against a second independent blind referee verifier (`32/32` physical mutants killed).

## Verification
```sh
python -B -S verify_hofmann_loh_2610_02987_lifting_and_product.py
python -B -S -O verify_hofmann_loh_2610_02987_lifting_and_product.py
python -B -S verify_hofmann_loh_2610_02987_lifting_and_product.py --mutate
```

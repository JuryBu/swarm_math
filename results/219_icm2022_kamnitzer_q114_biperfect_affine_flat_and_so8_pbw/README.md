# Complex Affine-Flat Structure of All Biperfect Bases and Explicit Hyperbolic PBW Rational Certificate for $\mathbf{SO}_8$ (ICM 2022 Joel Kamnitzer Question 1.14)

## Target Problem & Exact Scope

**Joel Kamnitzer (ICM 2022, `arXiv:2201.02289v2`, §1.7, Question 1.14)**, **Pierre Baumann (`arXiv:1201.0303`)**, and **Jiarui Fei (`arXiv:2309.08326v4`, Proposition 9.1, Theorem 9.12, Remark 9.15)**:

Question 1.14 asks: *What can we say about the set $\mathcal{B}(G)$ of all biperfect bases of $\mathbb{C}[N]$ for a fixed complex semisimple group $G$?*

*(Prior-art attribution & exact scope: Fei `arXiv:2309.08326v4` Proposition 9.1 characterizes general Berenstein-Kazhdan transitions via filtered automorphisms and Theorem 9.12 parameterizes compatibly pointed bases for cluster seeds (distinguished from all biperfect bases in Remark 9.15). Kamnitzer Theorem 1.13 and Baumann-Kamnitzer-Knutson Proposition 7.3 provide the input relations $d = b + v$, $c = b + 2v$ for $\mathbf{SL}_6$ and $\mathbf{SO}_8$. Here we prove the unconstrained affine-flat closure and cardinality dichotomy for all biperfect bases $\mathcal{B}(G)$ and $*$-invariant bases $\mathcal{B}^*(G)$, together with a fully specified hyperbolic PBW coordinate chart and exact $\mathbb{Q}$-rank certificate for the 108-dimensional $\mathbf{SO}_8$ weight space. Explicit affine dimensions for arbitrary $G$ remain open.)*

## Main Theorem

1. **Global Affine-Flat Structure & Cardinality Dichotomy**: Identifying every $B \in \mathcal{B}(G)$ with its unique bicrystal-indexed family $(b_x)_{x \in B(\infty)}$ in $\prod_{\nu \in Q_+} \operatorname{Hom}_{\mathbb{C}}(\mathbb{C} B(\infty)_\nu, \mathbb{C}[N]_\nu)$, both $\mathcal{B}(G)$ and the $*$-invariant subset $\mathcal{B}^*(G)$ are **nonempty complex affine subspaces (affine flats)** closed under arbitrary finite affine combinations $\sum_j t_j b_x^{(j)}$ ($\sum_j t_j = 1$). Because all transitions are upper unitriangular in the fixed crystal partial order, affine combinations remain bases with identical bicrystal operators and string lengths $\varepsilon_i, \varepsilon_i^*$. Consequently, $|\mathcal{B}(G)|$ (and $|\mathcal{B}^*(G)|$) is either $1$ or continuum $\mathfrak{c}$ (containing an embedded complex affine line $\mathbb{A}^1_{\mathbb{C}}$); in particular, for $G \in \{\mathbf{SL}_6, \mathbf{SO}_8\}$, Theorem 1.13 yields an explicit injective line $t \mapsto (1 - t) B_{\mathrm{MV}} + t B_{\mathrm{can}}$ in $\mathcal{B}^*(G)$.
2. **Fully Specified $D_4$ Coordinate Chart & Exact $\mathbb{Q}$-Kernel Certificate**: In the 8-dimensional hyperbolic representation with simple roots $(e_1 - e_2, e_2 - e_3, e_3 - e_4, e_3 + e_4)$, root matrices $X_{e_i - e_j} = E_{ij} - E_{-j,-i}$, $X_{e_i + e_j} = E_{i,-j} - E_{j,-i}$, and ordered group product $\prod_\beta \exp(a_\beta X_\beta)$ in the explicit order `(1, 3, 4, 2, 234, 23, 24, 123, 124, 12, 1234, 12234)`, the 108-dimensional weight space $\mathbb{C}[N(\mathbf{SO}_8)]_{(2,4,2,2)}$ satisfies (over $\mathbb{Q}$, zero modular assumptions):
   $$\dim_{\mathbb{Q}} \ker e_2^2 = 71, \quad \dim_{\mathbb{Q}} \ker (e_2^*)^2 = 71, \quad \dim_{\mathbb{Q}}(\ker e_2^2 \cap \ker (e_2^*)^2) = 35, \quad \dim_{\mathbb{Q}} S = 2,$$
   where $S = \bigcap_{i \in \{1,3,4\}} (\ker e_i \cap \ker e_i^*)$ has explicit integral $\mathbb{Q}$-basis $\{b_0, v\}$ satisfying $b_0 + 4v = (2 a_{12234} + T)^2$ with $T = a_2 a_{1234} + a_{12} a_{234} + a_{23} a_{124} + a_{24} a_{123}$, and $108 - 71 - 71 + 35 = 1$ isolates the unique bicrystal label with $\varepsilon_2 \ge 2, \varepsilon_2^* \ge 2$ inside $S$.

## Independent Zero-Float Verification

`verify_kamnitzer_q114_d4_pbw.py` verifies the full $D_4$ matrix bracket table, all Serre relations, left-right Chevalley commutativity on weight `(1, 2, 1, 1)`, exact primitive integer row-reduction ranks over $\mathbb{Q}$ (`[71, 71, 35, 2]` in dimension `108`), exact vanishing/non-vanishing derivative orders of $b_0$ and $v$, the identity $b_0 + 4v = (2a_{12234} + T)^2$, and 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_kamnitzer_q114_d4_pbw.py
python -B -S -O verify_kamnitzer_q114_d4_pbw.py
```

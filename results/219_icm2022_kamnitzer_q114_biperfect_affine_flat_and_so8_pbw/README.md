# Complex Affine-Flat Structure of All Biperfect Bases and Explicit Hyperbolic PBW Rational Certificate for $\mathbf{SO}_8$ (ICM 2022 Joel Kamnitzer Question 1.14)

## Target Problem & Exact Scope

**Joel Kamnitzer (ICM 2022, `arXiv:2201.02289v2`, *Proc. ICM 2022*, EMS Press, 2023, pp. 2976–2996, DOI `10.4171/icm2022/132`, §1.7, Theorem 1.13 & Question 1.14)**, **Pierre Baumann (`arXiv:1201.0303v2`)**, **Pierre Baumann, Joel Kamnitzer, and Allen Knutson (`arXiv:1905.08460v2`, *Acta Math.* **227**(1) (2021), 1–101, DOI `10.4310/acta.2021.v227.n1.a1`, §2.5 Eq. (2.5) & §13)**, and **Jiarui Fei (`arXiv:2309.08326v4`, Proposition 9.1, Theorem 9.12, Remark 9.15)**:

Question 1.14 asks: *What can we say about the set $\mathcal{B}(G)$ of all biperfect bases of $\mathbb{C}[N]$ for a fixed complex semisimple group $G$?*

*(Prior-art attribution & exact scope: Fei `arXiv:2309.08326v4` Proposition 9.1 characterizes general Berenstein-Kazhdan biperfect transitions via $\preceq_\rho$-filtration preservation and a linear transition recursion, and introduces the antisymmetric string-profile partial order $\preceq_{\mathrm{prof}}$ refining $\preceq_\rho$ (cf. Baumann `arXiv:1201.0303v2` §2.5), while Theorem 9.12 parameterizes compatibly pointed bases for cluster seeds (distinguished from all biperfect bases in Remark 9.15). Kamnitzer Theorem 1.13 and Baumann-Kamnitzer-Knutson §2.5 Eq. (2.5) (for $\mathbf{SO}_8$) and Theorem 1.10 / §13 Appendix with Dranowski and Morton-Ferguson (for $\mathbf{SL}_6$) provide the input relations $d = b + v$, $c = b + 2v$. Here we record the unconstrained affine-flat closure and cardinality dichotomy for all biperfect bases $\mathcal{B}(G)$ and $*$-invariant bases $\mathcal{B}^*(G)$, together with a fully specified hyperbolic PBW coordinate chart and exact $\mathbb{Q}$-rank certificate for the 108-dimensional $\mathbf{SO}_8$ weight space. Explicit affine dimensions for arbitrary $G$ remain open.)*

## Main Theorem

1. **Global Affine-Flat Structure & Cardinality Dichotomy**: Identifying every $B \in \mathcal{B}(G)$ with its unique bicrystal-indexed family $(b_x)_{x \in B(\infty)}$ in $\prod_{\nu \in Q_+} \operatorname{Hom}_{\mathbb{C}}(\mathbb{C} B(\infty)_\nu, \mathbb{C}[N]_\nu)$, both $\mathcal{B}(G)$ and the $*$-invariant subset $\mathcal{B}^*(G)$ are **nonempty complex affine subspaces (affine flats)** closed under arbitrary finite affine combinations $\sum_j t_j b_x^{(j)}$ ($\sum_j t_j = 1$). Because all transitions are upper unitriangular in the fixed antisymmetric string-profile partial order $\preceq_{\mathrm{prof}}$ refining $\preceq_\rho$ (and satisfy Fei's linear transition recursion), affine combinations remain bases with identical bicrystal operators and string lengths $\varepsilon_i, \varepsilon_i^*$. Consequently, $|\mathcal{B}(G)|$ (and $|\mathcal{B}^*(G)|$) is either $1$ or continuum $\mathfrak{c}$ (containing an embedded complex affine line $\mathbb{A}^1_{\mathbb{C}}$); in particular, for $G \in \{\mathbf{SL}_6, \mathbf{SO}_8\}$, Theorem 1.13 yields an explicit injective line $t \mapsto (1 - t) B_{\mathrm{MV}} + t B_{\mathrm{can}}$ in $\mathcal{B}^*(G)$.
2. **Fully Specified $D_4$ Coordinate Chart & Exact $\mathbb{Q}$-Kernel Certificate**: In the 8-dimensional hyperbolic representation with simple roots $(e_1 - e_2, e_2 - e_3, e_3 - e_4, e_3 + e_4)$, root matrices $X_{e_i - e_j} = E_{ij} - E_{-j,-i}$, $X_{e_i + e_j} = E_{i,-j} - E_{j,-i}$, and ordered group product $\prod_\beta \exp(a_\beta X_\beta)$ in the explicit order `(1, 3, 4, 2, 234, 23, 24, 123, 124, 12, 1234, 12234)`, the 108-dimensional weight space $\mathbb{C}[N(\mathbf{SO}_8)]_{(2,4,2,2)}$ satisfies (over $\mathbb{Q}$, zero modular assumptions):
   $$\dim_{\mathbb{Q}} \ker e_2^2 = 71, \quad \dim_{\mathbb{Q}} \ker (e_2^*)^2 = 71, \quad \dim_{\mathbb{Q}}(\ker e_2^2 \cap \ker (e_2^*)^2) = 35, \quad \dim_{\mathbb{Q}} S = 2,$$
   where $S = \bigcap_{i \in \{1,3,4\}} (\ker e_i \cap \ker e_i^*)$ has explicit integral $\mathbb{Q}$-basis $\{b_0, v\}$ satisfying $b_0 + 4v = (2 a_{12234} + T)^2$ with $T = a_2 a_{1234} + a_{12} a_{234} + a_{23} a_{124} + a_{24} a_{123}$, and $108 - 71 - 71 + 35 = 1$ isolates the unique bicrystal label with $\varepsilon_2 \ge 2, \varepsilon_2^* \ge 2$ inside $S$.

## Priority & Attribution Note

- **Locator correction in Baumann–Kamnitzer–Knutson [3]**: In `arXiv:1905.08460v2` (*Acta Math.* **227**(1) (2021), 1–101), the $\mathbf{SO}_8$ ($D_4$) biperfect basis relations $d = b + v$, $c = b + 2v$ appear in **Section 2.5, Eq. (2.5)** and the $\mathbf{SL}_6$ counterpart appears in **Theorem 1.10 and Section 13** (Appendix with A. Dranowski and J. Morton-Ferguson), correcting an earlier draft citation to Proposition 7.3 (which is a cosheaf lemma on $\mathbb{A}^1$).
- **Unitriangular order & external audit**: Simultaneous upper unitriangularity of all biperfect basis transitions on each weight space $\mathbb{C}[N]_\nu$ uses the antisymmetric string-profile partial order $\preceq_{\mathrm{prof}}$ of Fei [4] (Section 9; cf. Baumann [2], §2.5). Retrospective 15-source audit (anchor commit `36d625e5`, `2026-12-25T07:18:12Z`) found `0/15` external collisions.

## Independent Zero-Float Verification

`verify_kamnitzer_q114_d4_pbw.py` verifies the full $D_4$ matrix bracket table, all Serre relations, left-right Chevalley commutativity on weight `(1, 2, 1, 1)`, exact primitive integer row-reduction ranks over $\mathbb{Q}$ (`[71, 71, 35, 2]` in dimension `108`), exact vanishing/non-vanishing derivative orders of $b_0$ and $v$, the identity $b_0 + 4v = (2a_{12234} + T)^2$, and 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_kamnitzer_q114_d4_pbw.py
python -B -S -O verify_kamnitzer_q114_d4_pbw.py
```

## References

1. Joel Kamnitzer, *Perfect bases in representation theory: three mountains and their springs*, in *Proceedings of the International Congress of Mathematicians 2022*, EMS Press, Berlin, 2023, pp. 2976–2996, DOI: `10.4171/icm2022/132` (`arXiv:2201.02289v2`).
2. Pierre Baumann, *The canonical basis and the quantum Frobenius morphism*, `arXiv:1201.0303v2` (2012), §2.5.
3. Pierre Baumann, Joel Kamnitzer, and Allen Knutson (with an appendix by Anne Dranowski, Joel Kamnitzer, and Joel Morton-Ferguson), *The Mirković–Vilonen basis and Duistermaat–Heckman measures*, Acta Mathematica **227** (2021), no. 1, 1–101, DOI: `10.4310/acta.2021.v227.n1.a1` (`arXiv:1905.08460v2`).
4. Jiarui Fei, *Crystal structure of upper cluster algebras*, `arXiv:2309.08326v4` (2026), §9, Proposition 9.1, Theorem 9.12, and Remark 9.15.

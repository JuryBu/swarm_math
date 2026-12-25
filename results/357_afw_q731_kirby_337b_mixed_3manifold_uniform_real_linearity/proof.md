# Uniform Real Linearity Bounds for Marked-Similarity Hyperbolic Graphs, Axis-Matched Mixed 3-Manifolds, and Their Identity Doubles, with a Marked-Cusp Obstruction

## Abstract

Motivated by Aschenbrenner–Friedl–Wilton (2015, Question 7.3.1(1)–(2)) and Baykur–Kirby–Ruberman (K3 Problem List, Problem 3.37(a)–(b)), we establish a sharp local rigidity obstruction for marked hyperbolic cusps under arbitrary real-algebraic representations of $\mathrm{Res}_{\mathbb{C}/\mathbb{R}}\mathrm{SL}_2$, together with uniform real linear dimension upper bounds for three explicit topological subclasses of compact 3-manifolds with incompressible torus JSJ decompositions:

1. **Theorem P (Exact Marked-Cusp Wall for Real-Algebraic Functors)**: For any nontrivial finite-dimensional real-algebraic representation $R : \mathrm{Res}_{\mathbb{C}/\mathbb{R}}\mathrm{SL}_2 \to \mathrm{GL}(V)$, two markings $\tau_1, \tau_2 : \mathbb{Z}^2 \otimes \mathbb{R} \xrightarrow{\sim} \mathbb{C}$ of the parabolic translation subgroup $U(\mathbb{C})$ yield real-conjugate marked $\mathbb{Z}^2$-representations $R \circ U \circ \tau_1$ and $R \circ U \circ \tau_2$ if and only if $A := \tau_2 \tau_1^{-1}$ is a Euclidean similarity or anti-similarity ($w \mapsto c w$ or $w \mapsto c \bar{w}$, $c \in \mathbb{C}^\times$). The same similarity-or-anti-similarity condition remains necessary when two distinct nontrivial real-algebraic representations $R_1, R_2$ are used on the two sides of a cusp gluing (with sufficiency further requiring isomorphism of the restricted edge modules).
2. **Theorem A (All-Hyperbolic Marked-Similarity Graphs — $\mathrm{GL}_4(\mathbb{R})$)**: Let $M$ be a compact connected 3-manifold obtained by gluing finitely many compact hyperbolic pieces—each having complete finite-volume hyperbolic interior and only incompressible torus boundary components—along torus boundary components (allowing arbitrary multiplicity of pieces, cusps, parallel edges, self-loops, and unglued boundary tori). If every actual JSJ gluing induces a Euclidean similarity or anti-similarity between the corresponding marked cusp lattices, then $\pi_1(M)$ embeds into $\mathrm{GL}_4(\mathbb{R})$ (using $\mathrm{SO}^+(3,1)$ vertex holonomies for orientable pieces and full $\mathrm{O}^+(3,1)$ holonomies whenever non-orientable hyperbolic pieces occur).
3. **Theorem B (Axis-Matched Bipartite Mixed 3-Manifolds — $\mathrm{GL}_{14}(\mathbb{R})$ and $\mathrm{GL}_{28}(\mathbb{R})$)**: Let $M$ be a **compact, connected, orientable** 3-manifold decomposed along disjoint incompressible JSJ tori into hyperbolic pieces $H$ (complete finite-volume hyperbolic interiors with torus cusps) and standard Seifert fibered pieces $S$ **without mirror edges (no reflector curves)** whose base 2-orbifolds $\mathcal{O}_S$ satisfy $\chi^{\mathrm{orb}}(\mathcal{O}_S) < 0$. Assume that:
   - the JSJ gluing graph is **bipartite** (every gluing joins an $H$-piece to an $S$-piece);
   - every $S$-piece possesses **at least one free torus boundary component** not glued to any $H$-piece; and
   - every $H$-piece satisfies **Axis Condition F**: there exists a **single** representation $\sigma_H : \pi_1(H) \to \mathrm{PSL}_2(\mathbb{C})$ that **simultaneously** sends every attached Seifert regular fiber slope $z_i$ on $H$ to $1$ and sends a complementary integral basis generator $c_i$ ($\langle z_i, c_i \rangle = \pi_1(T_i)$) to a nontrivial loxodromic element $L_i \in \mathrm{PSL}_2(\mathbb{C})$.

   Then $\pi_1(M)$ embeds into $\mathrm{GL}_{14}(\mathbb{R})$ if every $S$-piece has an **orientable** base orbifold, and into $\mathrm{GL}_{28}(\mathbb{R})$ in general (allowing non-orientable base orbifolds without mirror edges, while keeping the total space $M$ orientable). The bounds $14$ and $28$ are independent of the number of pieces, genera, Betti numbers, graph cycles, cone points, and cone orders.
4. **Theorem C (Identity-Doubled Closed Mixed 3-Manifolds — $\mathrm{GL}_{14}(\mathbb{R})$ and $\mathrm{GL}_{28}(\mathbb{R})$)**: Under the exact hypotheses of Theorem B, let $D(M) = M \cup_{\mathrm{id}_{\partial M}} \overline{M}$ be the **closed** mixed 3-manifold obtained by **identity doubling** along all remaining free torus boundary components with identical boundary markings. Then $\pi_1(D(M))$ embeds into $\mathrm{GL}_{14}(\mathbb{R})$ when every $S$-piece of $M$ has orientable base orbifold, and into $\mathrm{GL}_{28}(\mathbb{R})$ in general.

All positive constructions operate at the unsigned projective/adjoint level and therefore bypass the Menal-Ferrer–Porti obstruction (`arXiv:1110.3718`, Cor. 3.4) forbidding all-positive $\mathrm{SL}_2(\mathbb{C})$ spin lifts on 1-cusped complete finite-volume orientable hyperbolic 3-manifolds.

**Honest Scope and Non-Claims**: This work establishes conditional uniform bounds on explicit non-empty infinite subclasses; it does **not** resolve Aschenbrenner–Friedl–Wilton Question 7.3.1(2) or Kirby Problem 3.37(b) for all compact 3-manifolds, does not prove or disprove a uniform bound for arbitrary-slope all-hyperbolic gluings or general mixed 3-manifolds without free boundaries or Axis Condition F, does not claim discreteness or convex projective structures for the resulting global representations, and does not treat absence of literature search hits as a certificate of absolute priority.

---

## 1. Literature Context, Direct Precedents, and Original Contribution

We distinguish carefully between open target questions, direct technical precedents whose algebraic machinery we invoke or adapt, geometric classification precedents, and the specific contributions of this document.

### 1.1 Open Problems and Known Linearity Landscape

1. **Aschenbrenner–Friedl–Wilton (2015, pp. 120–121, Question 7.3.1(1)–(2))**: Question 7.3.1(1) asks whether every compact orientable irreducible 3-manifold that is *not* a closed graph manifold embeds into $\mathrm{GL}_4(\mathbb{R})$; Question 7.3.1(2) asks whether there exists a single integer $n$ such that $\pi_1(M) \hookrightarrow \mathrm{GL}_n(\mathbb{R})$ for *every* compact 3-manifold $M$. Question 7.3.1(1) is distinct from closed graph manifolds, for which **Button (`arXiv:1210.3068`, Intro & §5 Cor. 5.2)** constructed a closed graph manifold whose fundamental group admits no faithful 4-dimensional representation over *any* field (§5 Cor. 5.2 supplies the positive-characteristic step).
2. **Baykur–Kirby–Ruberman (K3 Problem List, p. 157, Problem 3.37(a)–(b))**: Problem 3.37(a) asks about linearity over some field of characteristic zero for finitely generated 3-manifold groups, and Problem 3.37(b) asks for uniform dimension bounds; this is a distinct updated problem numbering rather than a relabeling of Thurston's classical 4-dimensional question (Problem 3.33(A)).
3. **Virtual specialization and non-uniform linearity**: **Przytycki–Wise (*J. Amer. Math. Soc.* 31 (2018), 319–347, Thm. 1.1 & Cor. 1.2)** prove that every mixed 3-manifold is virtually special, hence linear over $\mathbb{Z}$; **Agol (`arXiv:1204.2810`, Thms. 1.1, 9.1, 9.2)** establishes virtual specialization for hyperbolic cubulated groups and virtual Haken/fibering. Because finite-index covers have unbounded index across families, virtual specialization yields linearity without a uniform dimension bound.
4. **Seifert and graph-manifold uniform bounds**: **Qilong Guo (`arXiv:2612.33821v1`, Main Theorem, §§3–5)** proves that every compact connected Seifert 3-manifold group embeds into $\mathrm{GL}_{10}(\mathbb{R})$ (and into $\mathrm{GL}_5(\mathbb{R})$ when the total space is non-orientable), without imposing prescribed boundary markings for JSJ gluing. **Wenbiao Liu (`hexagon:2612.04159v1`, Thm. A, §2 Prop. 2.1, §§3–5)** announces uniform bounds $686$ (orientable bases) and $1372$ (general orientable irreducible graph manifolds) via 49-character modules over $E/7E$ and relative cup-product Euler corrections, explicitly noting on p. 1 that decompositions containing hyperbolic pieces remain open. (The Hexagon registry flags v1 as predominantly AI-generated and not peer-verified; no proof in the present paper relies on its results, and its scope remark is not treated as a field-wide negative certificate.)
5. **Related 3-manifold representation literature (distinct directions)**:
   - **Derbez–Yi Liu–Wang (`arXiv:1401.0073`, Thm. 1.11)** study representation volumes using representations factoring through Dehn fillings of hyperbolic pieces; volume additivity does not yield faithfulness.
   - **Derbez–Yi Liu–Hongbin Sun–Wang (*Geom. Topol.* 21 (2017), 3159–3190, Thm. 5.1)** extend controlled Seifert representations across a filled hyperbolic piece after passing to a *finite cover* (note that Yi Liu is a distinct author from Wenbiao Liu above). Neither work produces uniform-dimension faithful representations of the *unpassed* mixed fundamental group.
   - **Ballas–Danciger–Lee (`arXiv:1508.04794`, Thms. 1.1, 1.3–1.5)** deform certain infinitesimally projectively rigid hyperbolic pieces into convex projective manifolds with totally geodesic boundary and glue matching boundary holonomies, covering some doubles with a strictly stronger geometric structure than ours, but not providing an arbitrary-graph criterion from complete cusp similarity alone.
   - **Long–Reid (*Canad. Math. Bull.* 41 (1998), 445–457, Thm. 1.1, Cor. 5.5)** detect splittings using existing representations into $p$-adic Lie groups, and **Cooper–Long–Thistlethwaite (*Geom. Topol.* 11 (2007), 2413–2440, Thms. 1.1 & 2.2)** flex representations of closed hyperbolic manifolds; neither constructs simultaneous multi-torus marked matchings for graphs of pieces.
   - **Hsu–Wise (*Michigan Math. J.* 46 (1999), 251–259, Def. 2.1, Thm. 3.2; *Invent. Math.* 199 (2015))** treat graph products and cubulation of graphs of free groups with cyclic edge groups, which are distinct from fixed-dimension shears along rank-two torus edge groups.

### 1.2 Direct Technical Precedents (Explicit Attribution)

The combinatorial gluing step and marked-cusp classification build directly on established results that we credit explicitly:

1. **Wise (`arXiv:2610.13801v1`, Thm. 1, Lemma 3, §4 Eqs. (3)–(4) and leading-degree induction, Lemma 4, Cor. 5–6)** — *Direct precedent for the single-parameter rank-one shear*: Wise proves a 5-dimensional representation for finite-index subgroups of closed non-geometric graph manifolds using precisely the single transcendental parameter $u$, rank-one edge shear $(I + \varepsilon_e u x \varphi) C_e$ (with opposite sign on the reverse orientation), matching row/column markers, non-vanishing leading-degree induction off pinches, and tree-path trivialization. Section 3 below applies this exact shear mechanism verbatim to our geometric vertex data, spelling out the four signed turn pairings explicitly.
2. **Wu–Ye (`arXiv:2610.17608v1`, Thm. 0.1, Rem. 0.3, Def. 1.3(iv)–(v), Thm. 1.4, Thm. 2.3)** — *Direct precedent for abstract graph-of-groups detection and $(n \mapsto n+1)$ neutral-line lifting*: Wu–Ye obtain dimension $73$ on finite covers of non-geometric graph manifolds and isolate the index obstruction (Thm. 0.1, Rem. 0.3). Taking $\dim W = 1$ with edge inclusions $i_e$ and projections $p_e$ in **Def. 1.3(iv)–(v) and Thm. 1.4** directly encompasses the multi-parameter version of Section 3's combinatorial gluing step. Even more concretely, on our *undoubled* bipartite mixed graph (Theorem B), removing the constant line leaves a 6-dimensional complex representation $\rho_6 = \mathrm{Ad}(\rho_{\mathrm{comp}}) \oplus \mathrm{Ad}(\sigma_H)$ (on $H$) and $\mathrm{Ad}(U(\chi_S)) \oplus \mathrm{Ad}(j_S)$ (on $S$) equipped with the vectors $Z_e = (x_1, H_0)$ and functionals $\lambda_e = (b\ell_1, \ell_2)$ satisfying $\lambda_e Z_e = 1$, fixed by the edge group, and detecting the edge group by $\lambda_e \rho_6(g) Z_e = 1 \iff g \in P_e$. This 6-dimensional detector satisfies **Wu–Ye Theorem 2.3(iv)** directly with $n = 6$, immediately yielding an embedding into $\mathrm{GL}_{n+1}(\mathbb{C}) = \mathrm{GL}_7(\mathbb{C})$ (hence $\mathrm{GL}_{14}(\mathbb{R})$ after choosing a countable ground field and embedding the required finitely many transcendental parameters into $\mathbb{C}$). Note two essential points: (i) Wu–Ye's theorem does *not* supply the geometric vertex data (Axis Condition F, the simultaneous filling representation $\sigma_H$, the additive Seifert character, or the discrete Klein ping-pong representation $j_S$); and (ii) for the closed identity double (Theorem C) when unglued $H$-cusps are doubled, the new $H$–$H$ edges carry markers supported solely on the first $\mathrm{Ad}$ block (where $\ell_1(x_1) = 0$, not $1$), so those edges are handled directly by Wise's shear or Wu–Ye Theorem 1.4 rather than Theorem 2.3.
3. **Shalen (*J. Pure Appl. Algebra* 15 (1979), 187–197, Prop. 1.3, §3 Thm. 2)** and **Button (`arXiv:1610.03712`, §2.2 Prop. 2.5)**: Classical historical origin of transcendental conjugation for amalgamated products with diagonal edge groups and corner-entry detection (Button §2.2 Prop. 2.5 restates and extends Shalen's single-parameter leading-degree mechanism). Because complete rank-two parabolic cusp groups are unipotent and non-diagonalizable, Shalen's diagonal hypothesis does not apply verbatim without passing to rank-one unipotent shears.
4. **Douba–Tsouvalas (`arXiv:2603.23969`, Thm. 2.1(1))**: Direct background for adding one neutral dimension to a representation in which a matrix entry equals $1$ precisely on the amalgamated subgroup (formulated for two-factor amalgams).
5. **Ballas–Cooper–Leitner (`arXiv:2008.09553`, Thm. 1.1, §2 Thm. 2.15 & Prop. 2.17; `arXiv:1710.03132`, Thm. 0.1)**: Complete classification of marked generalized cusps and their projective classes of positive-definite quadratic forms; the Euclidean similarity invariant of an ordinary hyperbolic cusp is classical. Theorem P extends this local rigidity systematically to external $\mathrm{GL}(V)$-conjugacy across *all* nontrivial finite-dimensional real-algebraic representations of $\mathrm{Res}_{\mathbb{C}/\mathbb{R}}\mathrm{SL}_2$.
6. **Culler (*Adv. Math.* 59 (1986), 64–70, Thm. 3.1)**, **Menal-Ferrer–Porti (`arXiv:1110.3718`, §2 Cor. 2.3, §3 Prop. 3.2 & Cor. 3.4; `arXiv:1111.4338` / *Ann. Math. Blaise Pascal* 20 (2013), Thm. 1.1, Cor. 1.2, Eq. (3))**, and **Lackenby (*Math. Ann.* 371 (2018), Thm. 2.1)**: Exact foundations for $\mathrm{SL}_2(\mathbb{C})$ lifting, 1-cusped spin-lift positivity obstructions, symmetric-power peripheral local rigidity, and multi-cusp hyperbolic Dehn surgery with short geodesic cores.

### 1.3 Precisely Delimited Contribution

Given the precedents above, the specific original contributions of this paper are:
- **Theorem P**: the concise single-power ($N = \max(a+b)$) rank-drop two-line invariant and real-invertible intertwiner argument characterizing marked-cusp conjugacy for *arbitrary* nontrivial finite-dimensional real-algebraic representations of $\mathrm{Res}_{\mathbb{C}/\mathbb{R}}\mathrm{SL}_2$ (including distinct-functor necessity and the Jordan-partition non-sufficiency check in §2.3);
- **Geometric 6-dimensional dual-block detector & Axis Condition F**: the explicit vertex construction combining complete holonomy $\mathrm{Ad}$, single-representation simultaneous filling holonomy $\mathrm{Ad}(\sigma_H)$ (via Lackenby Thm. 2.1 or rational-longitude additive characters), exact Seifert rational-root additive characters, and discrete faithful Klein ping-pong orbifold representations $j_S$ with arbitrary cone orders, verified against all peripheral malnormality and single-endpoint constraints; and
- **Topological families with uniform dimension bounds**: the uniform $\mathrm{GL}_4(\mathbb{R})$ bound for arbitrary marked-similarity hyperbolic graphs (including non-orientable pieces via $\mathrm{O}^+(3,1)$) and the uniform $\mathrm{GL}_{14}(\mathbb{R})$ / $\mathrm{GL}_{28}(\mathbb{R})$ bounds for axis-matched bipartite mixed 3-manifolds and their identity doubles (via the boundary-collar base-orientation double cover), cleanly bypassing the Menal-Ferrer–Porti 1-cusped positive spin-lift obstruction.

---

## 2. Marked Hyperbolic Cusps: Theorem P and the Spin-Lift / Jordan Obstructions

### 2.1 Real-Algebraic Holonomy Functors and Theorem P

Let $E := \mathbb{Z}^2$, and let $\tau_1, \tau_2 : E \otimes_{\mathbb{Z}} \mathbb{R} \xrightarrow{\sim} \mathbb{C}$ be $\mathbb{R}$-linear isomorphisms describing two Euclidean markings of a rank-two cusp lattice. Write $A := \tau_2 \circ \tau_1^{-1} \in \mathrm{GL}_{\mathbb{R}}(\mathbb{C})$. Every $\mathbb{R}$-linear endomorphism of $\mathbb{C}$ decomposes uniquely as
$$A(w) = \alpha w + \beta \bar{w}, \qquad \alpha = \frac{A(1) - i A(i)}{2}, \quad \beta = \frac{A(1) + i A(i)}{2},$$
with $\det_{\mathbb{R}}(A) = |\alpha|^2 - |\beta|^2 \neq 0$. Note that $A$ is a Euclidean **similarity** ($w \mapsto c w$, $c \in \mathbb{C}^\times$) if and only if $\beta = 0$, and an **anti-similarity** ($w \mapsto c \bar{w}$, $c \in \mathbb{C}^\times$) if and only if $\alpha = 0$.

Let $G := \mathrm{Res}_{\mathbb{C}/\mathbb{R}}\mathrm{SL}_2$ be the real algebraic group obtained from $\mathrm{SL}_2$ by Weil restriction of scalars from $\mathbb{C}$ to $\mathbb{R}$, and let
$$U(w) := \begin{pmatrix} 1 & w \\ 0 & 1 \end{pmatrix} \in \mathrm{SL}_2(\mathbb{C}) = G(\mathbb{R}), \qquad w \in \mathbb{C},$$
be its upper-triangular unipotent subgroup. A *real-algebraic representation* of $G$ is a morphism of real algebraic groups $R : \mathrm{Res}_{\mathbb{C}/\mathbb{R}}\mathrm{SL}_2 \to \mathrm{GL}(V)$ on a finite-dimensional real vector space $V$. (We deliberately avoid calling general $(a, b)$-type representations *holomorphic*, as complex conjugation acts non-trivially on the anti-holomorphic factor.)

**Theorem P (Exact Marked-Cusp Wall for Real-Algebraic Functors).**
*Let $R : \mathrm{Res}_{\mathbb{C}/\mathbb{R}}\mathrm{SL}_2 \to \mathrm{GL}(V)$ be a nontrivial finite-dimensional real-algebraic representation, and let $\tau_1, \tau_2 : E \otimes \mathbb{R} \xrightarrow{\sim} \mathbb{C}$ be two marked cusp lattices with $A = \tau_2 \tau_1^{-1}$.*
1. *(Same functor)* *There exists $T \in \mathrm{GL}(V)$ such that $T R(U(\tau_1(e))) T^{-1} = R(U(\tau_2(e)))$ for all $e \in E$ if and only if $A$ is a Euclidean similarity or anti-similarity ($\beta = 0$ or $\alpha = 0$).*
2. *(Distinct functors)* *If $R_1 : G \to \mathrm{GL}(V_1)$ and $R_2 : G \to \mathrm{GL}(V_2)$ are two nontrivial finite-dimensional real-algebraic representations, then existence of an invertible real intertwiner $T : V_1 \xrightarrow{\sim} V_2$ with $T R_1(U(\tau_1(e))) T^{-1} = R_2(U(\tau_2(e)))$ for all $e \in E$ still requires $A$ to be a similarity or anti-similarity; sufficiency additionally requires matching isomorphism types and multiplicities of the restricted unipotent edge modules.*
3. *(Signed $\mathrm{SL}_2(\mathbb{C})$ lifts)* *If a cusp group is embedded via a signed spin lift $e \mapsto \epsilon(e) U(\tau(e))$ ($\epsilon : E \to \{\pm 1\}$), restricting to the index-$4$ sublattice $2E$ eliminates signs and yields the exact same similarity-or-anti-similarity necessity. At the $\mathrm{SL}_2(\mathbb{C})$ group level, sufficiency further requires matching the sign characters $\epsilon_1, \epsilon_2$ (whereas representations factoring through $\mathrm{PSL}_2(\mathbb{C})$, such as $\mathrm{Ad}$ and $\mathrm{SO}^+(3,1)$, carry no sign obstruction).*

*Proof.*
Since $U(\mathbb{C})$ is unipotent, $R(U(w)) - I$ is nilpotent for every $w \in \mathbb{C}$, so the logarithm
$$L_R(w) := \log R(U(w)) = \sum_{k=1}^{\dim V} \frac{(-1)^{k-1}}{k} \bigl(R(U(w)) - I\bigr)^k$$
is a finite polynomial in $R(U(w))$ and an $\mathbb{R}$-linear map $\mathbb{C} \to \mathrm{End}_{\mathbb{R}}(V)$. A matrix $T \in \mathrm{GL}(V)$ conjugates $R(U(\tau_1(e)))$ to $R(U(\tau_2(e)))$ on a basis of $E$ if and only if $T L_R(\tau_1(e)) T^{-1} = L_R(\tau_2(e))$ on that basis, which by $\mathbb{R}$-linearity is equivalent to conjugating the entire real pencil:
$$T L_R(w) T^{-1} = L_R(A(w)) \qquad \forall w \in \mathbb{C}.$$

Extend scalars to $\mathbb{C}$. The complexification of $G$ is
$$G_{\mathbb{C}} = \bigl(\mathrm{Res}_{\mathbb{C}/\mathbb{R}}\mathrm{SL}_2\bigr) \times_{\mathbb{R}} \mathbb{C} \;\cong\; \mathrm{SL}_2(\mathbb{C}) \times \mathrm{SL}_2(\mathbb{C}),$$
with the real structure $\sigma$ swapping the two $\mathrm{SL}_2(\mathbb{C})$ factors and acting by complex conjugation on entries. Over $\mathbb{C}$ (characteristic zero), $V_{\mathbb{C}} = V \otimes_{\mathbb{R}} \mathbb{C}$ is completely reducible:
$$V_{\mathbb{C}} \;\cong\; \bigoplus_{a, b \ge 0} \bigl(\mathrm{Sym}^a(\mathbb{C}^2) \otimes \mathrm{Sym}^b(\mathbb{C}^2)\bigr)^{\oplus m(a, b)},$$
and invariance under the real structure enforces the exact multiplicity symmetry
$$m(a, b) = m(b, a) \qquad \forall a, b \ge 0.$$
Introduce complexified coordinates $(x, y) \in \mathbb{C}^2$ on $\mathbb{C} \otimes_{\mathbb{R}} \mathbb{C}$ such that on the real slice $\mathbb{C} \subset \mathbb{C} \otimes_{\mathbb{R}} \mathbb{C}$ one has $x = w$ and $y = \bar{w}$ (after complexification, $x$ and $y$ are independent complex variables). On each irreducible summand $\mathrm{Sym}^a(\mathbb{C}^2) \otimes \mathrm{Sym}^b(\mathbb{C}^2)$, the complexified logarithm pencil acts as
$$L_{a,b}(x, y) = x X + y Y,$$
where $X = \mathrm{dSym}^a\bigl(\begin{smallmatrix} 0 & 1 \\ 0 & 0 \end{smallmatrix}\bigr) \otimes I$ and $Y = I \otimes \mathrm{dSym}^b\bigl(\begin{smallmatrix} 0 & 1 \\ 0 & 0 \end{smallmatrix}\bigr)$ commute and satisfy $X^{a+1} = 0$, $Y^{b+1} = 0$, while $X^a Y^b$ has exact rank $1$ (interpreting $0$-th powers as identity operators).

Since $R$ is nontrivial, the maximal total degree
$$N := \max\bigl\{a + b : m(a, b) > 0\bigr\}$$
satisfies $N \ge 1$. Consider the single fixed $N$-th power $L_R(x, y)^N$ on $V_{\mathbb{C}}$:
- On every summand with $a + b < N$, every monomial $X^r Y^{N-r}$ has either $r > a$ or $N - r > b$, so $(x X + y Y)^N = 0$.
- On every summand with $a + b = N$, the binomial expansion collapses to a single nonzero term:
  $$(x X + y Y)^N = \binom{N}{a} x^a y^b\, X^a Y^b.$$

Because rank is strictly additive across direct sums (no lower-degree or other summand can mask a rank drop), we obtain for every $(x, y) \in \mathbb{C}^2$:
$$\operatorname{rk}\bigl(L_R(x, y)^N\bigr) = \sum_{\substack{a + b = N \\ x^a y^b \neq 0}} m(a, b).$$
Set $r_{\max} := \sum_{a+b=N} m(a, b) \ge 1$. Then:
- Whenever $x y \neq 0$, every highest-degree summand contributes rank $1$, so $\operatorname{rk}(L_R(x, y)^N) = r_{\max}$.
- On the line $x = 0, y \neq 0$, only summands with $(a, b) = (0, N)$ survive. Because $N \ge 1$ and $m(a, b) = m(b, a)$, there exists at least one highest-degree summand with $a > 0$ (if $m(0, N) > 0$, then $m(N, 0) = m(0, N) > 0$; otherwise every highest-degree summand has both $a > 0$ and $b > 0$). Hence $\operatorname{rk}(L_R(0, y)^N) = m(0, N) < r_{\max}$.
- Symmetrically, on $y = 0, x \neq 0$, $\operatorname{rk}(L_R(x, 0)^N) = m(N, 0) < r_{\max}$, and at $(0, 0)$ the rank is $0$.

Therefore, the algebraic rank-drop locus
$$\mathcal{D}(R) := \bigl\{(x, y) \in \mathbb{C}^2 : \operatorname{rk}\bigl(L_R(x, y)^N\bigr) < r_{\max}\bigr\} = \{x = 0\} \cup \{y = 0\}$$
is **canonically** the unordered pair of coordinate lines $\{x = 0\} \cup \{y = 0\}$, independent of $R$. Note that adding finite direct sums, tensor products, trivial summands, or higher symmetric powers never erases these two lines.

Any invertible intertwiner $T$ between $L_{R_1}$ and $L_{R_2} \circ A$ (for $R_1 = R_2$ or distinct $R_1, R_2$) preserves the maximal nilpotency degree $N$ and the rank-drop locus $\mathcal{D}$ of the $N$-th power. In complexified coordinates $(x, y)$, the $\mathbb{C}$-linear extension of $A(w) = \alpha w + \beta \bar{w}$ has matrix
$$A_{\mathbb{C}} = \begin{pmatrix} \alpha & \beta \\ \bar{\beta} & \bar{\alpha} \end{pmatrix}.$$
An invertible $2 \times 2$ matrix preserves the unordered union $\{x = 0\} \cup \{y = 0\}$ if and only if it is diagonal ($\beta = 0$, so $A(w) = \alpha w$, a similarity) or anti-diagonal ($\alpha = 0$, so $A(w) = \beta \bar{w}$, an anti-similarity). This proves necessity in both (1) and (2), and passing to $2E$ immediately gives (3).

For sufficiency in (1):
- **Similarity ($A(w) = c w$, $c \in \mathbb{C}^\times$)**: Choose $s \in \mathbb{C}^\times$ with $s^2 = c$ and set $g = \mathrm{diag}(s, s^{-1}) \in \mathrm{SL}_2(\mathbb{C}) = G(\mathbb{R})$. Then $g U(w) g^{-1} = U(c w)$, so $T := R(g) \in \mathrm{GL}(V)$ is a real invertible intertwiner.
- **Anti-similarity ($A(w) = c \bar{w}$)**: Composing with a similarity reduces to complex conjugation $A(w) = \bar{w}$. Pulling $R$ back by the real-algebraic outer automorphism $\kappa : \mathrm{SL}_2(\mathbb{C}) \to \mathrm{SL}_2(\mathbb{C})$, $g \mapsto \bar{g}$, produces a real representation $R^\kappa$ whose complexification swaps the two $\mathrm{SL}_2(\mathbb{C})$ factors, sending $\mathrm{Sym}^a \otimes \mathrm{Sym}^b$ to $\mathrm{Sym}^b \otimes \mathrm{Sym}^a$. Since $m(a, b) = m(b, a)$, the complexifications $R_{\mathbb{C}}$ and $R^\kappa_{\mathbb{C}}$ are isomorphic over $\mathbb{C}$, so there exists $T_{\mathbb{C}} \in \mathrm{GL}(V_{\mathbb{C}})$ satisfying $T_{\mathbb{C}} R(g) = R(\bar{g}) T_{\mathbb{C}}$ for all $g \in G(\mathbb{R})$ (in particular for all $U(w)$).

  To obtain a **real** invertible intertwiner (note that simply taking $\operatorname{Re}(T_{\mathbb{C}})$ can lose invertibility), view the intertwining equations $X R(g) - R(\bar{g}) X = 0$ ($g \in G(\mathbb{R})$) as a homogeneous system of real linear equations on the finite-dimensional real vector space $\mathrm{End}_{\mathbb{R}}(V)$. Its row space is finite-dimensional, so the complex solution space $W_{\mathbb{C}} \subset \mathrm{End}_{\mathbb{C}}(V_{\mathbb{C}})$ equals $W_{\mathbb{R}} \otimes_{\mathbb{R}} \mathbb{C}$, where $W_{\mathbb{R}} \subset \mathrm{End}_{\mathbb{R}}(V)$ is the real solution space. The determinant $\det : W_{\mathbb{R}} \to \mathbb{R}$ is a real polynomial on $W_{\mathbb{R}}$ whose complexification does not vanish identically (since $\det(T_{\mathbb{C}}) \neq 0$). Because $\mathbb{R}$ is an infinite field, a nonzero polynomial on $W_{\mathbb{R}}$ cannot vanish at every real point; hence there exists $T_{\mathbb{R}} \in W_{\mathbb{R}} \cap \mathrm{GL}(V)$. $\square$

### 2.2 Explicit Low-Dimensional Witnesses and Integral Slope Mismatches

1. **Standard 4D realification and adjoint 6D realification**: In the realification of the standard 2D complex module ($\mathrm{Sym}^1 \otimes \mathrm{Sym}^0 \oplus \mathrm{Sym}^0 \otimes \mathrm{Sym}^1$), the quotient-to-image block of $L(w)$ is multiplication by $w \in \mathbb{C}$; normalizing $\tau(m) = 1$, the second generator acts as multiplication by $\tau(\ell)$. Comparing $(1, i)$ with $(1, 2i)$ yields $A(w) = \tfrac{3}{2} w - \tfrac{1}{2} \bar{w}$ ($\alpha = \tfrac{3}{2}, \beta = -\tfrac{1}{2}$), yet the relative squares are $-I_2$ versus $-4 I_2$ (and in the 6D realified $\mathrm{Ad}$ representation, $L(\ell)^2 = -L(m)^2$ versus $-4 L(m)^2$), proving non-conjugacy directly.
2. **Lorentz 4D representation**: In the parabolic subgroup of $\mathrm{SO}^+(3,1)$ stabilizing a future null ray (explicitly $N(x, y)$ in the null basis of $\mathbb{R}^{3,1}$), one has $N(x, y)^2 = (x^2 + y^2) K$ for a fixed nonzero rank-one matrix $K$. Hence simultaneous real conjugacy scales the positive-definite Euclidean quadratic form $u \mapsto \|u\|^2$ by a positive real scalar, directly recovering Euclidean similarity/anti-similarity.
3. **Actual unimodular integral cusp mismatch**: Given *any* complete hyperbolic cusp with lattice $(1, t)$ ($\operatorname{Im} t \neq 0$), gluing two copies of the same hyperbolic manifold via the determinant-$-1$ integral matrix sending $(1, t) \mapsto (1, m - t)$ for any integer $m \neq 2\operatorname{Re}(t)$ produces a marked ratio $m - t \notin \{t, \bar{t}\}$, violating Theorem P without needing a square cusp lattice.

### 2.3 Jordan Partition Non-Sufficiency and the Centralizer Commutator Obstruction

Single-element Jordan data cannot substitute for marked $\mathbb{Z}^2$-edge module isomorphism. Consider the Heisenberg group $\mathrm{UT}_3(\mathbb{Z})$ with central commutator $z = [I + E_{12}, I + E_{23}] = I + E_{13}$. In $\mathrm{Sym}^2(\mathbb{C}^3)$, ordering basis elements into Jordan chains $(e_3^2, e_1 e_3, e_1^2)$, $(e_2 e_3, e_1 e_2)$, and $(e_2^2)$ gives $U := \mathrm{Sym}^2(z) - I$ with exact nilpotent rank sequence $(\operatorname{rk} U, \operatorname{rk} U^2, \operatorname{rk} U^3) = (3, 1, 0)$ and Jordan partition $(3, 2, 1)$.

- First, this specifies only the Jordan type of *one* central element $z$; in a one-parameter parabolic cusp action both the length-3 and length-2 chains are driven by the same period $\tau$, whereas auxiliary $H^1$-extension chains generally carry unrelated periods.
- Second, whenever a nilpotent operator $N$ on a finite-dimensional vector space $V$ over a field $k$ of characteristic zero has maximal Jordan block size $s \ge 2$ and **no** Jordan block of size $s - 1$, passing to the quotient $\overline{V} := V / \ker(N^{s-2})$ annihilates all blocks of size $\le s - 2$ and truncates every block of size $s$ to size $2$. On $\overline{V}$, the operator $N$ satisfies $N^2 = 0$ and has only equal-length blocks of size $2$ (say $r \ge 1$ blocks). Identifying $\overline{V} \cong k^r \oplus k^r$ with $N = \bigl(\begin{smallmatrix} 0 & I_r \\ 0 & 0 \end{smallmatrix}\bigr)$, the centralizer algebra of $N$ on $\overline{V}$ is the dual-number matrix algebra $\{A + \varepsilon B : A, B \in M_r(k),\; \varepsilon^2 = 0\}$, whose unit group admits the additive first-order trace homomorphism
  $$\phi(A + \varepsilon B) := \operatorname{tr}(A^{-1} B) \in (k, +)$$
  (verified by $(A_1 + \varepsilon B_1)(A_2 + \varepsilon B_2) = A_1 A_2 + \varepsilon(A_1 B_2 + B_1 A_2)$ and cyclicity of trace: $\operatorname{tr}(A_2^{-1} A_1^{-1} (A_1 B_2 + B_1 A_2)) = \operatorname{tr}(A_2^{-1} B_2) + \operatorname{tr}(A_1^{-1} B_1)$). Since $\exp(N)$ acts on $\overline{V}$ as $I + \varepsilon I_r$ with $\phi(I + \varepsilon I_r) = r \neq 0$ in characteristic zero, $\exp(N)$ **cannot** lie in the commutator subgroup of the centralizer of $N$ on $V$. (This is a representation-theoretic obstruction in characteristic zero; it does not assert that every Seifert fiber with boundary is a commutator.)

### 2.4 Obstruction to All-Positive $\mathrm{SL}_2(\mathbb{C})$ Spin Lifts on 1-Cusped Hyperbolic Manifolds

By **Culler (1986, Thm. 3.1)**, the complete discrete holonomy $\bar{\rho} : \pi_1(H) \to \mathrm{PSL}_2(\mathbb{C})$ of a torsion-free complete finite-volume orientable hyperbolic 3-manifold $H$ lifts to $\mathrm{SL}_2(\mathbb{C})$, and lifts correspond to spin structures on $H$. However, Culler's theorem does *not* ensure that every peripheral parabolic element lifts with trace $+2$.

By **Menal-Ferrer–Porti (`arXiv:1110.3718`, §3 Definitions, Prop. 3.2, and Cor. 3.4)**, a spin structure (lift) is called *positive* if **every** peripheral element has trace $+2$, and *nonpositive* otherwise (i.e. at least one peripheral element has trace $-2$; nonpositive does not mean all traces are $-2$). Their Corollary 3.4 proves that whenever the mod-$2$ homology map $H_1(T_i; \mathbb{Z}/2) \to H_1(H; \mathbb{Z}/2)$ has nontrivial kernel on every cusp torus $T_i$, every spin structure on $H$ is acyclic and hence **nonpositive**. For every **1-cusped** complete finite-volume orientable hyperbolic 3-manifold $H$, half-lives/half-dies guarantees $\dim_{\mathbb{F}_2}\ker(H_1(\partial H; \mathbb{Z}/2) \to H_1(H; \mathbb{Z}/2)) = 1$, so **no** $\mathrm{SL}_2(\mathbb{C})$ lift of the complete holonomy is positive on $\partial H$.

Consequently, any gluing construction requiring all peripheral curves of a 1-cusped complete finite-volume hyperbolic piece to lift as unsigned upper-triangular translations $U(\tau(e))$ has an **empty** hypothesis set. (This obstruction is specific to the stated homology hypothesis—in particular all 1-cusped manifolds—and is not asserted unconditionally for every multi-cusped manifold.) Both positive theorems in this paper—Theorem A via $\mathrm{O}^+(3,1)$ and Theorems B–C via $\mathrm{Ad}(\rho_{\mathrm{comp}}) \oplus \mathrm{Ad}(\sigma_H) \oplus \mathbb{C}$—factor completely through $\mathrm{PSL}_2(\mathbb{C})$ / $\mathrm{Isom}(\mathbb{H}^3)$, carry no $\pm 1$ spin sign, and bypass this obstruction entirely.

---

## 3. Dimension-Preserving Combinatorial Gluing and Oriented Edge Transport

This section records the exact rank-one shear machinery—directly crediting **Wise (`arXiv:2610.13801v1`, §4, Lemma 3, Eqs. (3)–(4) and leading-degree induction)** and **Wu–Ye (`arXiv:2610.17608v1`, Def. 1.3(iv)–(v) & Thm. 1.4)**—with explicit left-action matrix conventions, all four signed turn pairings, and scalar bookkeeping.

### 3.1 Graph-of-Groups Setup and Matched Half-Edge Markers

Let $\mathcal{G} = (\Gamma_{\mathrm{gr}}, \{G_v\}, \{P_e\})$ be a finite graph of countable groups with finite vertex set $V(\Gamma_{\mathrm{gr}})$ and oriented geometric edge set $E^+(\Gamma_{\mathrm{gr}})$ (choose one positive orientation for each undirected edge $a$). Each oriented edge $a$ has negative endpoint $a^- \in V$ and positive endpoint $a^+ \in V$ (allowing $a^- = a^+$ for self-loops and parallel edges), edge group $P_a$, and monomorphisms $\iota_a^\pm : P_a \hookrightarrow G_{a^\pm}$ identifying $P_a$ with peripheral subgroups $P_{a^\pm} \le G_{a^\pm}$.

Fix a field $\mathbb{K} \in \{\mathbb{R}, \mathbb{C}\}$ and a single dimension $d \ge 1$. Suppose we are given:
1. **(Faithful vertex modules)** For each vertex $v$, a faithful representation $\rho_v : G_v \hookrightarrow \mathrm{GL}(V_v)$ on a $d$-dimensional $\mathbb{K}$-vector space $V_v$ (we act from the left on column vectors).
2. **(Edge intertwiners)** For each oriented edge $a$, an invertible linear map $C_a : V_{a^-} \xrightarrow{\sim} V_{a^+}$ intertwining the marked edge group:
   $$C_a \, \rho_{a^-}(\iota_a^-(p)) \, C_a^{-1} = \rho_{a^+}(\iota_a^+(p)) \qquad \forall p \in P_a.$$
3. **(Transported half-edge markers)** For each oriented edge $a$, a nonzero column vector $u_a \in V_{a^+}$ and a nonzero row covector $p_a \in V_{a^+}^*$ at the positive end, with the negative-end markers **defined by transport** via $C_a$:
   $$v_a := C_a^{-1} u_a \in V_{a^-}, \qquad q_a := p_a C_a \in V_{a^-}^*,$$
   satisfying:
   - *(Nilpotency)* $p_a u_a = 0$ (equivalently $q_a v_a = 0$);
   - *(Edge-group invariance)* for every $p \in P_a$, the rank-one endomorphism $P_a^{\mathrm{rk1}} := u_a p_a \in \mathrm{End}(V_{a^+})$ commutes with $\rho_{a^+}(\iota_a^+(p))$ (in our geometric applications, $\rho_{a^+}(\iota_a^+(p))$ fixes $u_a$ and $p_a$ individually);
   - *(Vertex separation / non-vanishing turns)* at every vertex $v$, for every pair of incident half-edges $i, j$ at $v$ (writing $\mathrm{row}_i \in \{p_a, q_a\}$ for the row covector at half-edge $i$ and $\mathrm{col}_j \in \{u_d, v_d\}$ for the column vector at half-edge $j$) and every $g \in G_v$,
     $$\mathrm{row}_i \, \rho_v(g) \, \mathrm{col}_j = 0 \quad \Longleftrightarrow \quad i = j \text{ and } g \in P_i.$$
   *(Scalar bookkeeping remark)* If markers are pre-chosen independently at both ends so that $C_a v_a^{\mathrm{pre}} = \lambda_a u_a^{\mathrm{pre}}$ and $p_a^{\mathrm{pre}} C_a = \mu_a q_a^{\mathrm{pre}}$ with $\lambda_a, \mu_a \in \mathbb{K}^\times$, replacing $(v_a^{\mathrm{pre}}, q_a^{\mathrm{pre}})$ by $(v_a, q_a) = (\lambda_a^{-1} v_a^{\mathrm{pre}}, \mu_a^{-1} q_a^{\mathrm{pre}})$ multiplies every incident pairing by a nonzero scalar and leaves the zero/nonzero dichotomy invariant. What is essential is that **the same** set of half-edge markers simultaneously obeys edge transport (up to nonzero scalars) and vertex separation.

### 3.2 Single-Parameter Rank-One Shear and the Four-Turn Table

Let $t$ be an indeterminate. For each positively oriented edge $a$, put $N_a := u_a p_a$ (so $N_a^2 = u_a (p_a u_a) p_a = 0$) and define the forward and reverse edge transports in $\mathrm{GL}_d(\mathbb{K}[t])$:
$$T_a^+(t) := (I + t N_a) C_a = C_a + t \, u_a q_a, \qquad T_a^-(t) := C_a^{-1} (I - t N_a) = C_a^{-1} - t \, v_a p_a.$$
Because $N_a^2 = 0$, we have the exact inverse identities
$$T_a^+(t) T_a^-(t) = (I + t N_a) C_a C_a^{-1} (I - t N_a) = I - t^2 N_a^2 = I, \qquad T_a^-(t) T_a^+(t) = C_a^{-1}(I - t^2 N_a^2) C_a = I.$$
Note carefully that the linear term of $T_a^-(t)$ is $-v_a p_a$, **not** $-u_a q_a$. Because $N_a$ commutes with $\rho_{a^+}(\iota_a^+(P_a))$ and $C_a$ intertwines $\iota_a^-$ with $\iota_a^+$, we have
$$T_a^+(t) \, \rho_{a^-}(\iota_a^-(p)) \, T_a^-(t) = (I + t N_a) \, \rho_{a^+}(\iota_a^+(p)) \, (I - t N_a) = \rho_{a^+}(\iota_a^+(p)) \qquad \forall p \in P_a.$$
Thus the assignments $v \mapsto V_v \otimes \mathbb{K}[t]$, $g \in G_v \mapsto \rho_v(g)$, $a \mapsto T_a^+(t)$, $\bar{a} \mapsto T_a^-(t)$ define a matrix representation $\Phi_t$ of the fundamental path groupoid of $\mathcal{G}$ (Bass–Serre normal-form relations hold identically). Restricting $\Phi_t$ to the automorphism group of a base vertex $v_0$ yields a representation $\Phi_t : \pi_1(\mathcal{G}, v_0) \to \mathrm{GL}_d(\mathbb{K}[t])$. (Equivalently, choosing a maximal spanning tree $T_0 \subset \Gamma_{\mathrm{gr}}$ and conjugating each vertex space $V_v$ along the unique $T_0$-path from $v_0$ to $v$ trivializes all tree-edge transports to $I$ and expresses non-tree edges as standard HNN stable letters.)

**Four Signed Turn Pairings.** Consider two consecutive edge steps $a^{\varepsilon_1}$ (on the left) and $d^{\varepsilon_2}$ (on the right) in a left-acting matrix product $T_a^{\varepsilon_1}(t) \, G \, T_d^{\varepsilon_2}(t)$, where $\varepsilon_1, \varepsilon_2 \in \{+, -\}$ and $G := \rho_v(g)$ is the vertex group matrix at the intermediate vertex $v$ joining the input half-edge of $a^{\varepsilon_1}$ to the output half-edge of $d^{\varepsilon_2}$. Expanding the $t^2$ coefficient yields the exact four-case table:

| Signs $(\varepsilon_1, \varepsilon_2)$ | $t^2$ coefficient of $T_a^{\varepsilon_1}(t)\, G \, T_d^{\varepsilon_2}(t)$ | Intermediate vertex pairing (scalar) |
|:---:|:---:|:---:|
| $(+, +)$ | $+u_a \bigl(q_a G u_d\bigr) q_d$ | $q_a G u_d$ (half-edges $a^-$, $d^+$) |
| $(+, -)$ | $-u_a \bigl(q_a G v_d\bigr) p_d$ | $q_a G v_d$ (half-edges $a^-$, $d^-$) |
| $(-, +)$ | $-v_a \bigl(p_a G u_d\bigr) q_d$ | $p_a G u_d$ (half-edges $a^+$, $d^+$) |
| $(-, -)$ | $+v_a \bigl(p_a G v_d\bigr) p_d$ | $p_a G v_d$ (half-edges $a^+$, $d^-$) |

Every bracketed scalar is precisely the pairing at the intermediate vertex $v$ between the input half-edge of the left transport and the output half-edge of the right transport. A cancellation (pinch) occurs if and only if $a = d$, $\varepsilon_1 = -\varepsilon_2$ (same half-edge incidence traversed immediately back—note that for a self-loop, $a^+$ and $a^-$ are *distinct* half-edge incidences, so $(+, +)$ and $(-, -)$ are not pinches), and $g$ lies in that half-edge's peripheral subgroup.

**Proposition 3.1 (Faithfulness after Transcendental Specialization; cf. Wise `2610.13801v1` §4, Lemma 3; Wu–Ye `2610.17608v1` Thm. 1.4).**
*Under hypotheses (1)–(3) of §3.1, let $K \subset \mathbb{C}$ be the countable subfield generated over $\mathbb{Q}$ by all matrix entries of $\rho_v(G_v)$, $C_a$, $u_a$, $p_a$ across all vertices $v$ and edges $a$ (since each $G_v$ is countable and $\Gamma_{\mathrm{gr}}$ is finite). For every real number $t_0 \in \mathbb{R}$ transcendental over $K$, the specialized representation $\Phi_{t_0} : \pi_1(\mathcal{G}, v_0) \to \mathrm{GL}_d(\mathbb{K})$ is faithful.*

*Proof.*
Represent a nontrivial element $\gamma \in \pi_1(\mathcal{G}, v_0)$ in Bass–Serre reduced normal form:
$$\gamma = g_0 \, e_1^{\varepsilon_1} \, g_1 \, e_2^{\varepsilon_2} \cdots e_k^{\varepsilon_k} \, g_k, \qquad k \ge 0,$$
where no subword $e_r^{\varepsilon_r} g_r e_{r+1}^{\varepsilon_{r+1}}$ is a pinch (i.e., never $e_r = e_{r+1}$, $\varepsilon_r = -\varepsilon_{r+1}$, and $g_r \in P_{e_r^{\mathrm{in}}}$).
- If $k = 0$, then $\gamma = g_0 \in G_{v_0} \setminus \{1\}$, so $\Phi_{t_0}(\gamma) = \rho_{v_0}(g_0) \neq I$ by faithfulness of $\rho_{v_0}$.
- If $k \ge 1$, then $\Phi_t(\gamma) \in \mathrm{GL}_d(\mathbb{K}[t])$ has degree at most $k$ in $t$, and its coefficient of $t^k$ arises uniquely by choosing the degree-$1$ term from every single edge factor $T_{e_r}^{\varepsilon_r}(t)$:
  $$[t^k]\,\Phi_t(\gamma) = (-1)^{m_-} \, \rho_{v_0}(g_0)\, \mathrm{col}_{\mathrm{out}}(e_1^{\varepsilon_1}) \left(\prod_{r=1}^{k-1} \mathrm{row}_{\mathrm{in}}(e_r^{\varepsilon_r})\, \rho_{v_r}(g_r)\, \mathrm{col}_{\mathrm{out}}(e_{r+1}^{\varepsilon_{r+1}})\right) \mathrm{row}_{\mathrm{in}}(e_k^{\varepsilon_k})\, \rho_{v_0}(g_k),$$
  where $m_-$ is the count of negative signs among $\varepsilon_1, \dots, \varepsilon_k$ (and the empty product for $k = 1$ equals $1$). By non-pinch reducedness and hypothesis (3), every factor in the interior product is a nonzero scalar in $K^\times$. Since $\mathrm{col}_{\mathrm{out}}(e_1^{\varepsilon_1}) \neq 0$, $\mathrm{row}_{\mathrm{in}}(e_k^{\varepsilon_k}) \neq 0$, and $\rho_{v_0}(g_0), \rho_{v_0}(g_k)$ are invertible, the outer product $[t^k]\,\Phi_t(\gamma)$ is a nonzero rank-one matrix over $K$. (Notice that no trace closure between the two ends is needed, and repeated edges cause no cancellation in the unique top-degree monomial $t^k$.)

Hence $\Phi_t(\gamma) - I$ is a nonzero matrix polynomial over $K[t]$ of degree $k \ge 1$. Evaluating at any real $t_0 \in \mathbb{R}$ transcendental over the countable field $K$ makes every nonzero entry polynomial in $K[t]$ evaluate to a nonzero value, so $\Phi_{t_0}(\gamma) \neq I$. $\square$

*(Remark on discreteness)* Transcendental specialization guarantees algebraic faithfulness, not discreteness of the image $\Phi_{t_0}(\pi_1(\mathcal{G}, v_0))$.

---

## 4. Proof of Theorem A: All-Hyperbolic Marked-Similarity Graphs in $\mathrm{GL}_4(\mathbb{R})$

Let $M$ be a compact connected 3-manifold decomposed along disjoint incompressible tori into finitely many compact hyperbolic pieces $H_v$, each having complete finite-volume hyperbolic interior and only torus boundary components (allowing arbitrary self-loops, parallel edges, and unglued tori). Assume every JSJ gluing edge $a$ induces a Euclidean similarity or anti-similarity between the marked cusp lattices of the two incident boundary tori.

1. **Vertex representations ($\mathrm{SO}^+(3,1)$ and $\mathrm{O}^+(3,1)$)**: Let $\mathbb{R}^{3,1}$ carry the Minkowski bilinear form $B(u, w) = -u_0 w_0 + u_1 w_1 + u_2 w_2 + u_3 w_3$, and let $\mathrm{O}^+(3,1) = \operatorname{Isom}(\mathbb{H}^3)$ be the orthochronous Lorentz group (preserving $B$ and the future light cone $\mathcal{C}^+ = \{v \in \mathbb{R}^{3,1} : B(v, v) = 0,\; v_0 > 0\}$). Each piece $H_v$ has a faithful complete finite-volume hyperbolic holonomy $\rho_v : \pi_1(H_v) \hookrightarrow \mathrm{O}^+(3,1) \subset \mathrm{GL}_4(\mathbb{R})$; when $H_v$ is orientable, $\rho_v(\pi_1(H_v)) \subset \mathrm{SO}^+(3,1)$, while non-orientable hyperbolic pieces (still with torus cusps) require full $\mathrm{O}^+(3,1)$.
2. **Cusp markers and Lorentz edge intertwiners**: Every cusp $i$ of $H_v$ corresponds to a parabolic fixed point on $\partial_\infty \mathbb{H}^3 = \mathbb{P}(\mathcal{C}^+)$. Choose a representative future null column vector $x_i \in \mathcal{C}^+$ and define its dual row covector $f_i \in (\mathbb{R}^{3,1})^*$ by $f_i(w) := B(x_i, w)$. Then $f_i(x_i) = B(x_i, x_i) = 0$.
   - Because each peripheral group $P_i \le \pi_1(H_v)$ acts as a Euclidean translation lattice on the horosphere centered at $[x_i]$, every element of $\rho_v(P_i)$ is a parabolic isometry preserving the horosphere and therefore fixes the vector $x_i$ **pointwise** (not merely its ray), hence also fixes $f_i$ pointwise.
   - For any two future null vectors $u = (r, r \hat{u})$ and $w = (s, s \hat{w})$ ($r, s > 0$, $\hat{u}, \hat{w} \in S^2$), $B(u, w) = rs(\hat{u} \cdot \hat{w} - 1) = 0$ if and only if $\hat{u} = \hat{w}$ (parallel rays). Because $P_i$ is the **full** stabilizer in $\rho_v(\pi_1(H_v))$ of the parabolic fixed point $[x_i]$, and distinct torus boundary components of $H_v$ correspond to distinct $\pi_1(H_v)$-orbits of parabolic fixed points, we have $f_i \rho_v(g) x_j = B(x_i, \rho_v(g) x_j) = 0$ if and only if $i = j$ and $g \in P_i$.
   - Along any JSJ edge $a$ joining cusp $a^-$ to cusp $a^+$, conjugate both parabolic points to $\infty$ in the upper half-space model $\mathbb{H}^3 = \mathbb{C} \times (0, \infty)$. By hypothesis, the gluing map between the marked cusp lattices is a Euclidean similarity $w \mapsto c w$ or anti-similarity $w \mapsto c \bar{w}$ ($c \in \mathbb{C}^\times$). Every such transformation extends to a full hyperbolic isometry of upper half-space:
     $$(w, h) \longmapsto (c w, |c| h) \quad \text{or} \quad (w, h) \longmapsto (c \bar{w}, |c| h),$$
     the latter reversing spatial orientation when anti-similar but still belonging to $\mathrm{O}^+(3,1)$ and preserving both $B$ and the future light cone $\mathcal{C}^+$. Conjugating back produces an edge intertwiner $C_a \in \mathrm{O}^+(3,1)$ satisfying $C_a \rho_{a^-}(\iota_a^-(p)) C_a^{-1} = \rho_{a^+}(\iota_a^+(p))$ for all $p \in P_a$, and mapping the future null ray $\mathbb{R}_{>0} x_{a^-}$ to $\mathbb{R}_{>0} x_{a^+}$: $C_a x_{a^-} = \lambda_a x_{a^+}$ with $\lambda_a > 0$, whence $f_{a^+} C_a = \lambda_a^{-1} f_{a^-}$ (since $B(x_{a^+}, C_a w) = B(C_a^{-1} x_{a^+}, w) = \lambda_a^{-1} B(x_{a^-}, w)$).

3. **Conclusion**: Rescaling negative-end markers by the positive constants $\lambda_a^{\pm 1}$ yields transported markers satisfying hypotheses (1)–(3) of §3.1 over $\mathbb{K} = \mathbb{R}$ in dimension $d = 4$. Proposition 3.1 immediately produces a faithful representation $\pi_1(M) \hookrightarrow \mathrm{GL}_4(\mathbb{R})$. Note that no global choice of complex orientation around graph cycles is required when anti-similarities occur. Conversely, within this fixed Lorentz geometric functor, Theorem P (and the formula $N(u)^2 = \|u\|^2 K$) shows that the marked similarity/anti-similarity condition is strictly necessary on every edge. $\square$

---

## 5. Proof of Theorems B and C: Axis-Matched Mixed 3-Manifolds and Identity Doubles in $\mathrm{GL}_{14}(\mathbb{R})$ / $\mathrm{GL}_{28}(\mathbb{R})$

We first treat the case where every Seifert piece $S$ has an **orientable** base 2-orbifold ($\mathrm{GL}_{14}(\mathbb{R})$), then handle the closed identity double $D(M)$, and finally deduce the general orientable total space case ($\mathrm{GL}_{28}(\mathbb{R})$) via an index-2 cover.

### 5.1 Axis Condition F and Two Independent Sufficient Criteria

Let $H$ be a compact hyperbolic piece with complete finite-volume hyperbolic interior and torus boundary components, and let $T_1, \dots, T_m \subset \partial H$ be the JSJ tori glued to Seifert pieces. On each attached torus $T_i$, let $z_i \in \pi_1(T_i)$ be the primitive slope identified with the regular fiber of the adjacent Seifert piece, and choose a complementary primitive slope $c_i \in \pi_1(T_i)$ so that $\langle z_i, c_i \rangle = \pi_1(T_i)$ (an integral basis, $\det = \pm 1$).

**Axis Condition F.** *There exists a **single** homomorphism $\sigma_H : \pi_1(H) \to \mathrm{PSL}_2(\mathbb{C})$ such that for every attached torus $T_i$ ($i = 1, \dots, m$), $\sigma_H(z_i) = 1$ and $L_i := \sigma_H(c_i)$ is a nontrivial loxodromic element of $\mathrm{PSL}_2(\mathbb{C})$.*

Observe that $\sigma_H$ is **not** required to be faithful, and distinct $H$-pieces choose their $\sigma_H$ completely independently. We record two independent, easily verifiable sufficient conditions ensuring Axis Condition F:

1. **Multi-cusp hyperbolic Dehn surgery (all sufficiently long fiber slopes)**:
   **Proposition 5.1.** *Fix a horoball cusp section on each attached torus $T_1, \dots, T_m$ of $H$. There exists a constant $\Lambda(H) > 0$ such that whenever every attached regular fiber slope $z_i$ ($i = 1, \dots, m$) has cusp length $> \Lambda(H)$, simultaneous Dehn filling along $(z_1, \dots, z_m)$ produces a complete finite-volume hyperbolic manifold $H(z_1, \dots, z_m)$ in which every filling solid-torus core is a closed geodesic; taking $\sigma_H$ to be the composition $\pi_1(H) \twoheadrightarrow \pi_1(H(z_1, \dots, z_m)) \hookrightarrow \mathrm{PSL}_2(\mathbb{C})$ satisfies Axis Condition F.*

   *Proof.* Suppose for contradiction that no such threshold $\Lambda(H)$ exists. Then there exists a sequence of slope tuples $(z_1^{(n)}, \dots, z_m^{(n)})$ with $\min_{1 \le i \le m} \ell(z_i^{(n)}) \to \infty$ for which the conclusion fails. Because only finitely many primitive slopes on a cusp torus have bounded length, passing to a subsequence ensures that for each coordinate $i \in \{1, \dots, m\}$ the slopes $z_i^{(n)}$ are pairwise distinct. By **Lackenby (*Math. Ann.* 371 (2018), Thm. 2.1)**—which explicitly allows filling any subset $\{T_1, \dots, T_m\}$ of the cusps of $H$, leaving unglued boundary tori as complete rank-two cusps—for all sufficiently large $n$, the Dehn filling $H(z_1^{(n)}, \dots, z_m^{(n)})$ is hyperbolic and **every** attached filling solid-torus core is a closed geodesic whose length tends to $0$ (and is strictly positive). Since $\langle z_i^{(n)}, c_i^{(n)} \rangle = \pi_1(T_i)$ is an integral basis ($\det = \pm 1$), the image of $c_i^{(n)}$ generates the fundamental group of the $i$-th filling solid torus, i.e. represents its core geodesic (up to orientation). Hence its holonomy $\sigma_H(c_i^{(n)})$ is a nontrivial loxodromic element, while $\sigma_H(z_i^{(n)}) = 1$ by construction, contradicting failure along the sequence. $\square$

   *(Remark)* The length threshold $\Lambda(H)$ may depend on $H$, whereas the representation dimensions $14$ and $28$ do not. Notice also that no homological alignment of $z_i$ is needed, and we do not merely assert that an arbitrary hyperbolic filling automatically makes every topological core a geodesic—Lackenby Thm. 2.1 specifically delivers the geodesic-core conclusion.

2. **Rational-longitude additive character (1-cusped or rational-kernel case)**:
   Suppose $H$ admits a real additive homomorphism $\psi : \pi_1(H) \to (\mathbb{R}, +)$ with $\psi(z_i) = 0$ and $\psi(c_i) \neq 0$ for all $i = 1, \dots, m$. Setting $\sigma_H(g) := \mathrm{diag}(e^{\psi(g)}, e^{-\psi(g)}) \in \mathrm{PSL}_2(\mathbb{C})$ immediately sends each $z_i$ to $1$ and each $c_i$ to a hyperbolic (hence loxodromic, never elliptic) element. In particular, when $H$ is a 1-cusped orientable hyperbolic 3-manifold, $\ker\bigl(H_1(\partial H; \mathbb{Q}) \to H_1(H; \mathbb{Q})\bigr)$ is a canonical 1-dimensional line spanned by the **rational longitude**; if $z_1$ lies on this rational-longitude line, then $c_1$ has nonzero image in $H_1(H; \mathbb{R})$, so a linear functional $\psi$ on $H_1(H; \mathbb{R})$ exists automatically. (Note explicitly that for a knot exterior in $S^3$, the knot meridian does **not** lie in this kernel line—the canonical longitude does—so generic non-longitudinal slopes rely on Proposition 5.1 rather than additive characters.)

### 5.2 Vertex Modules on $H$-Pieces and Orientable-Base $S$-Pieces

On every vertex of the bipartite JSJ graph, we fix the **same** 7-dimensional complex vector space
$$V := \mathfrak{sl}_2(\mathbb{C}) \oplus \mathfrak{sl}_2(\mathbb{C}) \oplus \mathbb{C} \;\cong\; \mathbb{C}^7 \quad (\text{realification } \mathbb{R}^{14}).$$

#### 5.2.1 Hyperbolic Pieces $H$

Let $\rho_{\mathrm{comp}} : \pi_1(H) \hookrightarrow \mathrm{PSL}_2(\mathbb{C})$ be the faithful complete finite-volume hyperbolic holonomy of $H$, and let $\sigma_H : \pi_1(H) \to \mathrm{PSL}_2(\mathbb{C})$ be a representation satisfying Axis Condition F. Define $\rho_H : \pi_1(H) \to \mathrm{GL}(V)$ by
$$\rho_H(g) := \mathrm{Ad}(\rho_{\mathrm{comp}}(g)) \;\oplus\; \mathrm{Ad}(\sigma_H(g)) \;\oplus\; 1.$$
Because $\mathrm{Ad} : \mathrm{PSL}_2(\mathbb{C}) \to \mathrm{SL}(\mathfrak{sl}_2(\mathbb{C}))$ is faithful and carries no $\pm 1$ lift ambiguity, the first summand already makes $\rho_H$ faithful. On each attached torus $T_i = \langle z_i, c_i \rangle$:
- In a cusp-adapted basis of $\mathbb{C}^2$ sending the parabolic fixed point of $T_i$ to $\infty$, $\rho_{\mathrm{comp}}(p) = U(\tau_i(p))$ for $p \in \pi_1(T_i)$, where $\tau_i : \pi_1(T_i) \otimes \mathbb{R} \xrightarrow{\sim} \mathbb{C}$ is the marked cusp lattice ($\tau_i(z_i) \neq 0$).
- In the second summand, $\sigma_H(z_i) = 1$ and $\sigma_H(c_i) = L_i$ is loxodromic.

#### 5.2.2 Seifert Pieces $S$ with Orientable Base Orbifold

Let $S$ be a standard Seifert piece with orientable base 2-orbifold $\mathcal{O}_S$ of genus $g \ge 0$, $r \ge 0$ cone points of orders $\alpha_1, \dots, \alpha_r \ge 2$, and $b \ge 1$ boundary components, satisfying $\chi^{\mathrm{orb}}(\mathcal{O}_S) = 2 - 2g - b - \sum_{j=1}^r (1 - 1/\alpha_j) < 0$. By hypothesis, at least one boundary component $T_0 \subset \partial S$ is **free** (not glued to any $H$-piece); label the boundary components $T_0, T_1, \dots, T_{b-1}$ so that all attached $H$-edges lie among $T_1, \dots, T_{b-1}$.

With standard orientable Seifert conventions, $\pi_1(S)$ is presented with central regular fiber $z$, handle lifts $a_k, b_k$ ($1 \le k \le g$), cone-point lifts $d_j$ ($1 \le j \le r$), and boundary lifts $c_0, c_1, \dots, c_{b-1}$ (where on each attached torus $T_i$ the chosen lift $c_i$ matches the complementary slope in §5.1, absorbing any $z$-shift into the Seifert Euler integer $h \in \mathbb{Z}$):
$$\pi_1(S) = \Bigl\langle z, a_k, b_k, d_j, c_i \;\Big|\; z \text{ central},\; d_j^{\alpha_j} = z^{a_j},\; \prod_{k=1}^g [a_k, b_k] \prod_{j=1}^r d_j \prod_{i=0}^{b-1} c_i = z^h \Bigr\rangle.$$
The base orbifold group $\Gamma_S := \pi_1(S) / \langle z \rangle = \pi_1^{\mathrm{orb}}(\mathcal{O}_S)$ is obtained by setting $z = 1$.

1. **First summand (exact normalized additive character $\chi_S : \pi_1(S) \to (\mathbb{C}, +)$)**:
   Set
   $$\chi_S(z) := 1, \qquad \chi_S(a_k) = \chi_S(b_k) := 0, \qquad \chi_S(d_j) := \frac{a_j}{\alpha_j} \in \mathbb{Q}.$$
   For every attached torus $T_i$ ($i \ge 1$ glued to some $H$-piece with marked lattice $\tau_i$), set the normalized cusp ratio
   $$\chi_S(c_i) := \frac{\tau_i(c_i)}{\tau_i(z_i)} \in \mathbb{C} \qquad (\tau_i(z_i) \neq 0).$$
   For every remaining unglued torus $T_i$ with $i \neq 0$, assign $\chi_S(c_i) \in \mathbb{C}$ arbitrarily (e.g. $0$). Finally, define $\chi_S(c_0)$ on the designated free boundary $T_0$ by the exact balancing equation
   $$\chi_S(c_0) := h - \sum_{j=1}^r \frac{a_j}{\alpha_j} - \sum_{i=1}^{b-1} \chi_S(c_i).$$
   Every defining relation of $\pi_1(S)$ holds identically in the abelian group $(\mathbb{C}, +)$: commutators vanish, $\alpha_j \chi_S(d_j) = a_j = a_j \chi_S(z)$, and $\sum_{j=1}^r \chi_S(d_j) + \sum_{i=0}^{b-1} \chi_S(c_i) = h = h \chi_S(z)$. Define the first summand on $S$ by $\mathrm{Ad}(U(\chi_S(\cdot)))$.
   *(Remark)* If $S$ had no free boundary ($T_0$ absent) and all boundary ratios $\tau_i(c_i)/\tau_i(z_i)$ were prescribed, the single linear relation $\sum_{i} \tau_i(c_i)/\tau_i(z_i) = h - \sum_j a_j/\alpha_j$ would be the sole compatibility constraint *within this additive ansatz*; we do not assert that this constraint is an obstruction to arbitrary representations of $M$.

2. **Second summand (discrete faithful Klein ping-pong representation $j_S : \Gamma_S \hookrightarrow \mathrm{PSL}_2(\mathbb{C})$)**:
   Eliminating the free boundary generator $c_0$ via $c_0 = \bigl(\prod_{k=1}^g [a_k, b_k] \prod_{j=1}^r d_j \prod_{i=1}^{b-1} c_i\bigr)^{-1}$ exhibits $\Gamma_S$ as a free product of cyclic groups:
   $$\Gamma_S \;\cong\; \Bigl(\Asterisk_{j=1}^r C_{\alpha_j}\Bigr) \ast F_{2g + b - 1},$$
   in which **every** attached boundary generator $c_i$ ($i \ge 1$ glued to an $H$-piece) is an independent infinite cyclic free factor $\langle c_i \rangle \cong \mathbb{Z}$. (It is crucial that the eliminated generator $c_0$ is a *free* boundary, never an attached one.)

   **Lemma 5.2 (Discrete Faithful Klein Ping-Pong with Prescribed Loxodromic Factors and Torsion).**
   *Given any finite family of nontrivial loxodromic elements $L_i \in \mathrm{PSL}_2(\mathbb{C})$ (one for each attached boundary $T_i$), there exists a discrete faithful representation $j_S : \Gamma_S \hookrightarrow \mathrm{PSL}_2(\mathbb{C})$ such that:*
   - *for every attached boundary $T_i$, $j_S(c_i)$ is conjugate in $\mathrm{PSL}_2(\mathbb{C})$ to $L_i$;*
   - *every cone generator $d_j$ maps to an elliptic element of exact order $\alpha_j$; and*
   - *every infinite-order element of $\Gamma_S$ (in particular every boundary generator $c_0, c_1, \dots, c_{b-1}$, including the eliminated free boundary $c_0$) maps to a loxodromic element.*

   *Proof.* Assign to each free factor $A_\nu$ of $\Gamma_S$ an initial elementary discrete faithful model $j_\nu : A_\nu \hookrightarrow \mathrm{PSL}_2(\mathbb{C})$:
   - on each attached boundary factor $\langle c_i \rangle$, set $j_\nu(c_i) := L_i$;
   - on each remaining infinite cyclic factor (handles $a_k, b_k$ and any other free boundary $c_i$, $i \neq 0$), pick any loxodromic element;
   - on each finite cyclic cone factor $C_{\alpha_j} = \langle d_j \rangle$, pick an elliptic rotation of exact order $\alpha_j$.

   For each factor $A_\nu$, its group $j_\nu(A_\nu)$ acts properly discontinuously on the open ordinary set $\Omega_\nu \subset \widehat{\mathbb{C}}$ ($\Omega_\nu = \widehat{\mathbb{C}} \setminus \{\mathrm{Fix}\}$ has 2 points removed in both the finite elliptic case and the infinite loxodromic case). Choose a point $w_\nu \in \Omega_\nu$ and a sufficiently small closed round disk $D_\nu \subset \Omega_\nu$ centered at $w_\nu$ such that $g(D_\nu) \cap D_\nu = \emptyset$ for every $g \in j_\nu(A_\nu) \setminus \{1\}$ (for finite elliptic $C_{\alpha_j}$, there are $\alpha_j - 1$ disjoint orbit points of $w_\nu$; for loxodromic $\langle L \rangle$, proper discontinuity on $\widehat{\mathbb{C}} \setminus \{\mathrm{Fix}(L)\}$ yields an open neighborhood disjoint from all its nontrivial translates). Replacing $D_\nu$ by a slightly smaller concentric closed disk ensures a uniform positive gap: $g(D_\nu)$ is contained in the open complement $\widehat{\mathbb{C}} \setminus D_\nu$ for all $g \in j_\nu(A_\nu) \setminus \{1\}$.

   Choose pairwise disjoint small closed Euclidean disks $B_\nu \subset \mathbb{C}$ (one for each factor $A_\nu$) and a common basepoint $p_0 \in \mathbb{C} \setminus \bigcup_\nu B_\nu$. For each $\nu$, pick a Möbius transformation $M_\nu \in \mathrm{PSL}_2(\mathbb{C})$ mapping the interior point $w_\nu \in \operatorname{int}(D_\nu)$ to $\infty$ and sending the **closed complement** $\widehat{\mathbb{C}} \setminus \operatorname{int}(D_\nu)$ onto the closed disk $B_\nu$ (achievable by sending $w_\nu \mapsto \infty$ and applying a Euclidean scaling and translation). Then $M_\nu$ sends the closed disk $D_\nu$ onto the closed exterior $\widehat{\mathbb{C}} \setminus \operatorname{int}(B_\nu)$ and sends the open exterior $\widehat{\mathbb{C}} \setminus D_\nu$ onto $\operatorname{int}(B_\nu)$ ($M_\nu$ is not a spherical isometry, so spherical area ratios pose no obstruction). Conjugating $j_\nu$ by $M_\nu$ gives $\tilde{j}_\nu(g) := M_\nu j_\nu(g) M_\nu^{-1}$. For every $g \in A_\nu \setminus \{1\}$, disjointness $j_\nu(g)(D_\nu) \cap D_\nu = \emptyset$ means $j_\nu(g)(D_\nu) \subset \widehat{\mathbb{C}} \setminus D_\nu$; applying $M_\nu$ yields the strict inclusion
   $$\tilde{j}_\nu(g)\bigl(\widehat{\mathbb{C}} \setminus \operatorname{int}(B_\nu)\bigr) \;\subset\; \operatorname{int}(B_\nu).$$

   Assemble the free product homomorphism $j_S := \Asterisk_\nu \tilde{j}_\nu : \Gamma_S \to \mathrm{PSL}_2(\mathbb{C})$. By standard Klein ping-pong, any nonempty reduced word $w = g_1 g_2 \cdots g_s$ ($g_k \in A_{\nu_k} \setminus \{1\}$, $\nu_k \neq \nu_{k+1}$) moves $p_0 \notin \bigcup_\nu B_\nu$ sequentially into $\operatorname{int}(B_{\nu_s}), \dots, \operatorname{int}(B_{\nu_1})$. Hence $j_S(w)(p_0) \in \operatorname{int}(B_{\nu_1})$, which stays at a uniform positive distance from $p_0$. Thus $j_S$ is both **faithful** and **discrete**.

   It remains to verify that every infinite-order element $\gamma \in \Gamma_S$ has **loxodromic** image $j_S(\gamma)$. After conjugating $\gamma$ to a cyclically reduced word $w = g_1 \cdots g_s$:
   - If $s = 1$, then $w \in A_{\nu_1}$ has infinite order, so $A_{\nu_1}$ is one of the infinite cyclic free factors and $j_S(w)$ is a nonzero power of a conjugate of a loxodromic element, hence loxodromic.
   - If $s \ge 2$, then $\nu_1 \neq \nu_s$, so $B_{\nu_1} \subset \widehat{\mathbb{C}} \setminus \operatorname{int}(B_{\nu_s})$ and $B_{\nu_s} \subset \widehat{\mathbb{C}} \setminus \operatorname{int}(B_{\nu_1})$. Applying the strict inclusions step by step yields
     $$j_S(w)(B_{\nu_1}) \;\subset\; \operatorname{int}(B_{\nu_1}) \qquad \text{and} \qquad j_S(w)^{-1}(B_{\nu_s}) \;\subset\; \operatorname{int}(B_{\nu_s}).$$
     In particular $j_S(w)$ has a fixed point $z_+ \in \operatorname{int}(B_{\nu_1})$ (by the Brouwer fixed-point theorem) and a distinct fixed point $z_- \in \operatorname{int}(B_{\nu_s})$ (since $B_{\nu_1} \cap B_{\nu_s} = \emptyset$). To rule out elliptic transformations (which also have two distinct fixed points), conformally identify the closed disk $B_{\nu_1}$ with the closed unit disk $\overline{\mathbb{D}}$ via a Möbius map sending $z_+ \mapsto 0$. The conjugated transformation $f$ is holomorphic on $\overline{\mathbb{D}}$, satisfies $f(0) = 0$, and maps $\overline{\mathbb{D}}$ strictly into $\mathbb{D}$ ($f(\overline{\mathbb{D}}) \subset \mathbb{D}$ is compact, so $\sup_{|z| \le 1} |f(z)| < 1$). By the **Schwarz lemma**, $|f'(0)| < 1$. Hence the multiplier of $j_S(w)$ at $z_+$ has modulus strictly less than $1$, proving $j_S(w)$ is **loxodromic**.

   Finally, on a compact 2-orbifold $\mathcal{O}_S$ with $\chi^{\mathrm{orb}}(\mathcal{O}_S) < 0$ and no mirror edges, every boundary loop $c_0, c_1, \dots, c_{b-1}$ has infinite order in $\Gamma_S$ (indeed, realizing the punctured orbifold as a complete finite-area hyperbolic Fuchsian surface maps every boundary loop to a nontrivial parabolic element of infinite order). Hence every $j_S(c_i)$, including $j_S(c_0)$, is loxodromic. $\square$

3. **Full Seifert vertex module and faithfulness**: Define $\rho_S : \pi_1(S) \to \mathrm{GL}(V)$ by
   $$\rho_S(g) := \mathrm{Ad}\bigl(U(\chi_S(g))\bigr) \;\oplus\; \mathrm{Ad}\bigl(j_S(\bar{g})\bigr) \;\oplus\; 1,$$
   where $\bar{g}$ is the image of $g$ in $\Gamma_S = \pi_1(S)/\langle z \rangle$. If $\rho_S(g) = I$, then $\mathrm{Ad}(j_S(\bar{g})) = I$, so $\bar{g} = 1$ (since both $j_S$ and $\mathrm{Ad}$ are faithful), forcing $g = z^n$; then $\mathrm{Ad}(U(\chi_S(z^n))) = \mathrm{Ad}(U(n)) = I$ forces $n = 0$. Hence $\rho_S$ is **faithful**.

### 5.3 Exact Edge Matching, Neutral-Line Markers, and Peripheral Separation

#### 5.3.1 Edge Intertwiners

Consider any JSJ edge $a$ connecting an $H$-piece to an orientable-base $S$-piece along torus $T_i = \langle z_i, c_i \rangle$:
- **First block**: On $H$, $\rho_{\mathrm{comp}}(z_i^p c_i^q) = U(p \tau_i(z_i) + q \tau_i(c_i))$; on $S$, $U(\chi_S(z_i^p c_i^q)) = U(p + q \tau_i(c_i)/\tau_i(z_i))$. Setting $s_a \in \mathbb{C}^\times$ with $s_a^2 = \tau_i(z_i)^{-1}$ gives inner conjugation $\mathrm{diag}(s_a, s_a^{-1}) U(w) \mathrm{diag}(s_a, s_a^{-1})^{-1} = U(w / \tau_i(z_i))$, so $\mathrm{Ad}(\mathrm{diag}(s_a, s_a^{-1}))$ intertwines the entire marked $\mathbb{Z}^2$-action on the first block exactly.
- **Second block**: On $H$, $\sigma_H(z_i) = 1$ and $\sigma_H(c_i) = L_i$; on $S$, $j_S(\bar{z}_i) = 1$ and $j_S(\bar{c}_i) = M_a L_i M_a^{-1}$ for the conjugator $M_a \in \mathrm{PSL}_2(\mathbb{C})$ from Lemma 5.2. Hence $\mathrm{Ad}(M_a)$ intertwines the entire marked $\mathbb{Z}^2$-action on the second block exactly. (Note that distinct edges $T_i$ on $H$ or $S$ use independent conjugators $M_a$; we never require different loxodromic axes to coincide.)
- **Third block**: The 1-dimensional constant line $\mathbb{C}$ acts trivially on both sides, intertwined by $1$.

Thus $C_a := \mathrm{Ad}(\mathrm{diag}(s_a, s_a^{-1})) \oplus \mathrm{Ad}(M_a) \oplus 1$ is a block-diagonal intertwiner matching the full marked $\mathbb{Z}^2$-representations on $T_i$ (not merely single-element Jordan types or traces).

#### 5.3.2 Half-Edge Markers and Adjoint Formulas

Choose the positive orientation of every $H$–$S$ edge $a$ to point from $H$ to $S$ ($a^- = H$, $a^+ = S$). Let
$$E_+ := \begin{pmatrix} 0 & 1 \\ 0 & 0 \end{pmatrix} \in \mathfrak{sl}_2(\mathbb{C}), \qquad H_0 := \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix} \in \mathfrak{sl}_2(\mathbb{C}),$$
and define linear functionals $\ell_1, \ell_2 \in \mathfrak{sl}_2(\mathbb{C})^*$ by
$$\ell_1\!\begin{pmatrix} p & q \\ r & -p \end{pmatrix} := r, \qquad \ell_2(X) := \frac{1}{2}\operatorname{tr}(H_0 X).$$
Observe that $\ell_1(E_+) = 0$ and $\ell_2(H_0) = 1$.

For any $g = \begin{pmatrix} a & b' \\ c & d \end{pmatrix} \in \mathrm{SL}_2(\mathbb{C})$ ($a d - b' c = 1$), direct matrix multiplication gives:
$$g E_+ g^{-1} = \begin{pmatrix} -a c & a^2 \\ -c^2 & a c \end{pmatrix}, \qquad g H_0 g^{-1} = \begin{pmatrix} a d + b' c & -2 a b' \\ 2 c d & -(a d + b' c) \end{pmatrix}.$$
Both expressions are invariant under $g \mapsto -g$, hence well-defined on $\mathrm{PSL}_2(\mathbb{C})$, and yield the two exact scalar pairings:
$$A(g) := \ell_1\bigl(\mathrm{Ad}(g) E_+\bigr) = -c^2, \qquad B(g) := \ell_2\bigl(\mathrm{Ad}(g) H_0\bigr) - 1 = (a d + b' c) - 1 = 2 b' c.$$

Let us fix a single nonzero real parameter $b \in \mathbb{R}^\times$ (to be chosen shortly to avoid a countable bad set). For each attached edge $a$ (on $H$, in the cusp-adapted basis for block 1 and in an ordered eigenbasis of $L_a$ for block 2, so that $L_a = \mathrm{diag}(\mu_a, \mu_a^{-1})$ with $|\mu_a| > 1$):
- At the $H$-end ($a^-$), set the column vector $v_a := (E_+, H_0, 1) \in V$ and row covector $q_a := (b \ell_1, \ell_2, -1) \in V^*$.
- Transport to the $S$-end ($a^+$) by $u_a := C_a v_a$ and $p_a := q_a C_a^{-1}$.

Let us verify the three marker axioms of §3.1:
1. **Nilpotency**: $q_a v_a = b \ell_1(E_+) + \ell_2(H_0) + (-1)(1) = 0 + 1 - 1 = 0$, hence also $p_a u_a = 0$. (The neutral constant line $\mathbb{C}$ cancels $\ell_2(H_0) = 1$ cleanly without requiring the two independent blocks' zero sets to intersect.)
2. **Edge-group invariance**: On $H$, every element of $\pi_1(T_a)$ acts on block 1 by $\mathrm{Ad}(U(w))$ (fixing $E_+$ and $\ell_1$ pointwise), on block 2 by $\mathrm{Ad}(L_a^k)$ (diagonal in the ordered eigenbasis, hence fixing $H_0$ and $\ell_2$ pointwise), and on block 3 by $1$. By intertwining, $\rho_S(\iota_a^+(P_a))$ fixes $u_a$ and $p_a$ pointwise as well.
3. **Vertex separation at $S$-vertices (one-way endpoint implication and punctured Fuchsian malnormality)**:
   On the first block of $S$, every edge $a$ has its transported $E_+$-vector equal to a nonzero scalar multiple of the *same* upper-triangular nilpotent vector $E_+$ (since $\mathrm{Ad}(\mathrm{diag}(s_a, s_a^{-1})) E_+ = s_a^2 E_+$), and the entire first-block image $\mathrm{Ad}(U(\chi_S(\pi_1(S))))$ stabilizes the line $\mathbb{C} E_+$ and lies in $\ker \ell_1$ on $E_+$. Therefore, for **every** pair of edges $i, j$ incident to $S$ and **every** $g \in \pi_1(S)$, the first-block contribution to $p_i \rho_S(g) u_j$ is **identically zero**.

   Hence at an $S$-vertex, the total pairing equals the second-block-plus-constant pairing:
   $$p_i \rho_S(g) u_j = \ell_2\bigl(\mathrm{Ad}(M_i^{-1} j_S(\bar{g}) M_j) H_0\bigr) - 1 = 2 b' c,$$
   where $\begin{pmatrix} a & b' \\ c & d \end{pmatrix} \in \mathrm{SL}_2(\mathbb{C})$ represents $M_i^{-1} j_S(\bar{g}) M_j \in \mathrm{PSL}_2(\mathbb{C})$.

   **One-way endpoint implication**: Notice that if $g$ swaps the two endpoints $0$ and $\infty$ (e.g. $\begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$), then $b' c = -1$ and $B = -2 \neq 0$; we do **not** claim "$B = 0 \iff$ shared endpoint". What we need—and what holds unconditionally—is the **one-way implication**:
   $$2 b' c = 0 \;\Longrightarrow\; (b' = 0 \text{ or } c = 0) \;\Longrightarrow\; M_i^{-1} j_S(\bar{g}) M_j \text{ fixes } 0 \text{ or } \infty,$$
   meaning that the loxodromic element $j_S(\bar{g}) j_S(c_j) j_S(\bar{g})^{-1}$ shares **at least one** fixed point on $\widehat{\mathbb{C}}$ with $j_S(c_i)$.

   **Lemma 5.3 (Discrete Kleinian Endpoint Sharing Forces Commensurability, and Punctured Fuchsian Malnormality).**
   *If $2 b' c = 0$ for some $g \in \pi_1(S)$ and incident boundary tori $T_i, T_j$ of $S$, then $i = j$ and $g \in \pi_1(T_i)$.*

   *Proof.* Set $\gamma_1 := j_S(c_i)$ and $\gamma_2 := j_S(\bar{g} c_j \bar{g}^{-1})$, two loxodromic elements in the **discrete** Kleinian group $j_S(\Gamma_S) \le \mathrm{PSL}_2(\mathbb{C})$ sharing at least one fixed point on $\widehat{\mathbb{C}}$. Conjugate this shared fixed point to $\infty$.
   - *Step 1 (Same pair of endpoints)*: Suppose $\gamma_1, \gamma_2$ do not share their other fixed point. Conjugating the second fixed point of $\gamma_1$ to $0$, we write $\gamma_1(z) = \mu z$ ($|\mu| > 1$, replacing $\gamma_1$ by $\gamma_1^{-1}$ if needed) and $\gamma_2(z) = \nu z + d$ with $d \neq 0$. Their commutator is the nontrivial parabolic translation
     $$[\gamma_1, \gamma_2](z) = z + (\mu - 1) d \neq z.$$
     Conjugating by $\gamma_1^{-n}$ yields $\gamma_1^{-n} [\gamma_1, \gamma_2] \gamma_1^n(z) = z + \mu^{-n}(\mu - 1) d$, a sequence of nontrivial elements converging to the identity in $\mathrm{PSL}_2(\mathbb{C})$, contradicting discreteness of $j_S(\Gamma_S)$.
   - *Step 2 (Commensurability of stabilizers, allowing torsion)*: Thus $\gamma_1$ and $\gamma_2$ share **both** endpoints $0$ and $\infty$. The pointwise stabilizer $G_{0,\infty}$ of $\{0, \infty\}$ in $j_S(\Gamma_S)$ is a discrete subgroup of $\mathbb{C}^\times$ (identifying $z \mapsto \lambda z$ with $\lambda \in \mathbb{C}^\times$). Under $\log|\cdot| : \mathbb{C}^\times \to \mathbb{R}$, the preimage of any compact interval $[-R, R]$ is a compact annulus in $\mathbb{C}^\times$, whose intersection with the discrete subgroup $G_{0,\infty}$ is finite. Hence $\log|G_{0,\infty}|$ is a discrete subgroup of $\mathbb{R}$ (thus infinite cyclic, since $|\mu| > 1$) with finite kernel (finite cyclic rotations). Raising $\gamma_1, \gamma_2$ to nonzero integers $p, q$ to equalize their translation lengths puts $\gamma_1^p \gamma_2^{-q}$ in this finite kernel; raising to the order $m$ of that finite kernel yields $\gamma_1^{mp} = \gamma_2^{mq} \neq 1$. (No torsion-free assumption on $\Gamma_S$ is used.)
   - *Step 3 (Malnormality via a complete finite-area Fuchsian realization)*: Since $j_S : \Gamma_S \hookrightarrow \mathrm{PSL}_2(\mathbb{C})$ is faithful, $\bar{g} c_j^{mq} \bar{g}^{-1} = c_i^{mp} \neq 1$ in $\Gamma_S$. Now realize the *same* negative-Euler-characteristic, mirror-free 2-orbifold $\mathcal{O}_S$—with all boundary circles pinched to punctures—by a complete finite-area hyperbolic Fuchsian metric $\rho_{\mathrm{Fuchs}} : \Gamma_S \hookrightarrow \mathrm{PSL}_2(\mathbb{R})$. In this Fuchsian representation, the boundary cyclic groups $\langle c_1 \rangle, \dots, \langle c_b \rangle$ are the **full** maximal rank-one parabolic stabilizers of pairwise distinct $\Gamma_S$-orbits of cusps on $\partial_\infty \mathbb{H}^2$. Because the nontrivial parabolic element $\rho_{\mathrm{Fuchs}}(c_i^{mp}) = \rho_{\mathrm{Fuchs}}(\bar{g}) \rho_{\mathrm{Fuchs}}(c_j^{mq}) \rho_{\mathrm{Fuchs}}(\bar{g})^{-1}$ has a unique parabolic fixed point, the cusps for $c_i$ and $c_j$ lie in the same $\Gamma_S$-orbit—forcing $i = j$—and $\rho_{\mathrm{Fuchs}}(\bar{g})$ fixes that parabolic point, forcing $\bar{g} \in \langle c_i \rangle$. Lifting from $\Gamma_S = \pi_1(S)/\langle z \rangle$ back to $\pi_1(S)$ gives $g \in \langle z, c_i \rangle = \pi_1(T_i)$. $\square$

4. **Vertex separation at $H$-vertices (choosing a single real $b \neq 0$)**:
   At any $H$-vertex, for any two incident edges $i, j$ and any $g \in \pi_1(H)$ that is not the peripheral exception ($i = j$ and $g \in \pi_1(T_i)$), the complete holonomy $\rho_{\mathrm{comp}}(g)$ does **not** send the parabolic fixed point of $T_j$ to that of $T_i$. In the cusp-adapted bases for $T_i$ and $T_j$, the lower-left entry $c$ of the change-of-basis holonomy matrix is therefore nonzero, so the first-block pairing
   $$A_{i,j}(g) = -c^2 \neq 0.$$
   (Note that the second-block pairing $B_{i,j}(g)$ at $H$ might vanish or accidentally cancel $-A_{i,j}(g)$ if $b$ were fixed arbitrarily.) The total pairing is
   $$q_i \rho_H(g) v_j = b \, A_{i,j}(g) + B_{i,j}(g).$$
   Since $A_{i,j}(g) \neq 0$, this linear function of $b$ vanishes for at most one value $b = -B_{i,j}(g) / A_{i,j}(g) \in \mathbb{C}$. Across all finitely many $H$-vertices, all pairs of incident edges $(i, j)$, and all countably many elements $g \in \pi_1(H)$ outside the peripheral exception, the set of forbidden values of $b$ is **countable**. Choose a single nonzero real number $b \in \mathbb{R}^\times$ outside this countable forbidden set (first fix $b$, then take the countable ground field $K \subset \mathbb{C}$ containing $b$ and all matrix entries, and finally pick a real $t_0 \in \mathbb{R}$ transcendental over $K$).

   Then $q_i \rho_H(g) v_j \neq 0$ for every non-peripheral turn at every $H$-vertex, while $p_i \rho_S(g) u_j \neq 0$ (independent of $b$) for every non-peripheral turn at every $S$-vertex.

#### 5.3.3 Completion of the Orientable-Base Case of Theorem B ($\mathrm{GL}_{14}(\mathbb{R})$)

All hypotheses (1)–(3) of §3.1 hold over $\mathbb{K} = \mathbb{C}$ in dimension $d = 7$. Proposition 3.1 gives a faithful representation $\pi_1(M) \hookrightarrow \mathrm{GL}_7(\mathbb{C})$. Standard realification $\mathrm{GL}_7(\mathbb{C}) \hookrightarrow \mathrm{GL}_{14}(\mathbb{R})$ has trivial kernel and yields $\pi_1(M) \hookrightarrow \mathrm{GL}_{14}(\mathbb{R})$.

*(Cross-check with Wu–Ye `2610.17608v1`, Thm. 2.3)* On this undoubled bipartite graph, deleting the constant line leaves the 6-dimensional complex representation $\rho_6$ with $Z_a = (E_+, H_0)$ and $\lambda_a = (b\ell_1, \ell_2)$ satisfying $\lambda_a Z_a = 1$, edge-invariant, and satisfying $\lambda_i \rho_6(g) Z_j = 1 \iff (i = j \text{ and } g \in P_i)$ for our chosen $b$. Hence Wu–Ye Theorem 2.3(iv) with $n = 6$ directly reproduces $\mathrm{GL}_{6+1}(\mathbb{C}) = \mathrm{GL}_7(\mathbb{C}) \hookrightarrow \mathrm{GL}_{14}(\mathbb{R})$ once our geometric 6-dimensional data has been constructed.

### 5.4 Proof of Theorem C: Closed Identity Doubles in $\mathrm{GL}_{14}(\mathbb{R})$

Let $M$ satisfy the hypotheses of Theorem B with orientable $S$-bases, and form the **closed** mixed 3-manifold $D(M) := M \cup_{\mathrm{id}_{\partial M}} \overline{M}$ by gluing $M$ to an identical copy $\overline{M}$ along **all** remaining free torus boundary components (both free $S$-tori and free $H$-tori) via the identity map with identical boundary markings.

Represent $\pi_1(D(M))$ as the fundamental group of the doubled graph of groups (combining two copies of the JSJ graph of $M$ by adding one identity edge $e_T$ for each free boundary torus $T \subset \partial M$). Note that even if two adjacent copies of an $S$-piece share regular-fiber directions across a doubled $S$–$S$ torus and merge into a larger Seifert piece in the minimal JSJ decomposition of $D(M)$, the unreduced torus decomposition still represents the exact same fundamental group $\pi_1(D(M))$ by van Kampen's theorem, and every original $H$–$S$ JSJ torus remains essential.

Assign to every vertex of $\overline{M}$ the **exact same** 7-dimensional complex representation and marked data as its twin in $M$, and set the edge intertwiner on every new identity edge $e_T$ to be $C_{e_T} := I_7$. Define markers on the new edges as follows:

1. **Free $S$-torus $T_k \subset \partial S$**: By Lemma 5.2, even though $\chi_S(c_k)$ may be $0$, the second-block image $j_S(c_k)$ is still a **loxodromic** element of $j_S(\Gamma_S)$ corresponding to a distinct peripheral boundary cusp in the punctured Fuchsian realization of $\mathcal{O}_S$. In an ordered eigenbasis of $j_S(c_k)$, take the exact same marker form: $v_{e_k} := (E_+, H_0, 1)$, $q_{e_k} := (b\ell_1, \ell_2, -1)$ (transported by $I_7$ to the mirror twin). On the first block, $E_+$ is still the same common nilpotent vector, so **all** turns at $S$ (old–old, old–new, new–old, new–new) have zero first-block pairing and exact second-block-plus-constant pairing $2 b' c$. By Lemma 5.3 applied to the full peripheral family $\{T_0, T_1, \dots, T_{b-1}\}$ of $\mathcal{O}_S$, every non-peripheral turn at $S$ is strictly nonzero.
2. **Free $H$-torus $T_\ell \subset \partial H$**: Crucially, Axis Condition F imposes **no** loxodromic condition on $\sigma_H$ along unglued $H$-cusps $T_\ell$ (in Proposition 5.1, unglued cusps remain rank-two parabolic). Therefore, on any new $H$–$H$ edge $e_\ell$, we support the markers **solely on the first (complete-holonomy) block**: in a cusp-adapted basis for $T_\ell$, set
   $$v_{e_\ell} := (E_+, 0, 0), \qquad q_{e_\ell} := (b\ell_1, 0, 0)$$
   (with all second-block and constant-line entries set to $0$, transported by $I_7$ to the mirror twin). Then $q_{e_\ell} v_{e_\ell} = b \ell_1(E_+) = 0$, and $\rho_H(\pi_1(T_\ell))$ fixes both $v_{e_\ell}$ and $q_{e_\ell}$ pointwise. For any turn at $H$ involving at least one new $H$-edge (old–new, new–old, or new–new), the second-block and constant-line pairings vanish identically, leaving solely $b \, A_{i,j}(g) = -b c^2$ from the first block, which is nonzero for every non-peripheral turn (and every $b \neq 0$) because $\rho_{\mathrm{comp}}$ separates all cusps of $H$. Meanwhile, old–old turns at $H$ are unchanged and stay nonzero for the same avoided countable set of $b$.

Applying Proposition 3.1 yields a faithful representation $\pi_1(D(M)) \hookrightarrow \mathrm{GL}_7(\mathbb{C}) \hookrightarrow \mathrm{GL}_{14}(\mathbb{R})$.

**Explicit Non-Empty Infinite Closed Family.** Take any 1-cusped complete finite-volume hyperbolic knot exterior $H$ (for example, the figure-eight knot exterior) and any orientable-base Seifert piece $S$ over a once-punctured torus with two boundary circles (genus $1$, $b = 2$) and arbitrarily many cone points of arbitrary orders $\alpha_1, \dots, \alpha_r \ge 2$. Glue one boundary of $S$ to $\partial H$ along any fiber slope $z$ exceeding Lackenby's threshold $\Lambda(H)$ (no homological alignment needed); the other boundary of $S$ remains free. Identity doubling along that free $S$-torus yields an infinite family of **closed** orientable mixed 3-manifolds containing two copies of $H$ and an intermediate Seifert piece with arbitrary cone orders, all embedding uniformly into $\mathrm{GL}_{14}(\mathbb{R})$.

### 5.5 General Orientable Total Space with Non-Orientable Base Orbifolds ($\mathrm{GL}_{28}(\mathbb{R})$)

Now drop the assumption that every Seifert base orbifold $\mathcal{O}_S$ is orientable, retaining the standing hypotheses of Theorems B and C: $M$ is a compact, connected, **orientable** 3-manifold and every Seifert piece $S$ is standard with **no mirror edges** and $\chi^{\mathrm{orb}}(\mathcal{O}_S) < 0$.

1. **Global base-orientation character $\varepsilon : \pi_1(M) \to \mathbb{Z}/2\mathbb{Z}$ via boundary collars**:
   On each Seifert piece $S$, consider the composition
   $$\varepsilon_S : \pi_1(S) \twoheadrightarrow \pi_1^{\mathrm{orb}}(\mathcal{O}_S) \xrightarrow{\,w_1\,} \mathbb{Z}/2\mathbb{Z},$$
   where $w_1$ is the orientation character of the 2-orbifold $\mathcal{O}_S$. Every boundary torus $T_i \subset \partial S$ projects to a boundary circle $\partial_i \mathcal{O}_S$ of $\mathcal{O}_S$. Because $\mathcal{O}_S$ has no mirror edges, each boundary circle $\partial_i \mathcal{O}_S$ possesses an **annular collar neighborhood** $\partial_i \mathcal{O}_S \times [0, 1) \subset \mathcal{O}_S$; traversing $\partial_i \mathcal{O}_S$ therefore **preserves local orientation of $\mathcal{O}_S$**, so $w_1([\partial_i \mathcal{O}_S]) = 0$. Moreover, the regular fiber $z_i$ maps to $1 \in \pi_1^{\mathrm{orb}}(\mathcal{O}_S)$. Consequently,
   $$\varepsilon_S\bigl|_{\pi_1(T_i)} \equiv 0 \qquad \text{for every boundary torus } T_i \subset \partial S.$$
   (Notice that this relies specifically on the boundary collar in $\mathcal{O}_S$ and triviality on the fiber, not on any false general claim that every $\mathbb{Z}/2$-character vanishes on an orientable torus.)

   Define a global homomorphism $\varepsilon : \pi_1(M) \to \mathbb{Z}/2\mathbb{Z}$ on the graph of groups by setting $\varepsilon|_{G_v} := \varepsilon_S$ on each $S$-vertex, $\varepsilon|_{G_v} := 0$ on each $H$-vertex, and $\varepsilon(t_e) := 0$ on every HNN stable letter. Every edge relation and HNN conjugation relation maps to $0 = 0$, so $\varepsilon$ is well-defined on $\pi_1(M)$.

2. **Uniform index-$\le 2$ cover and preservation of all hypotheses**:
   Let $\widetilde{M} \to M$ be the regular covering corresponding to $\ker \varepsilon \triangleleft \pi_1(M)$ (of degree $1$ or $2$; we never pass to a high-index cover killing cone points).
   - Because $\varepsilon$ vanishes identically on every $H$-piece and every JSJ torus, each $H$-piece lifts to disjoint isometric copies of $H$ with identical boundary markings and unchanged Axis Condition F.
   - Each orientable-base $S$-piece lifts to disjoint copies of itself; each non-orientable-base $S$-piece lifts to its connected double cover $\widetilde{S}$ whose base orbifold $\widetilde{\mathcal{O}}_S$ is the orientable double cover of $\mathcal{O}_S$, with $\chi^{\mathrm{orb}}(\widetilde{\mathcal{O}}_S) = 2 \chi^{\mathrm{orb}}(\mathcal{O}_S) < 0$ and no mirror edges. Because $\varepsilon_S$ vanishes on every boundary torus, every free boundary torus $T_0 \subset \partial S$ lifts to **two** disjoint free boundary tori in $\partial \widetilde{S}$, preserving the free-boundary hypothesis.
   - For the closed identity double $D(M)$, applying $\varepsilon$ identically on both copies $M$ and $\overline{M}$ (and sending every doubled identity edge to $0$) gives a global $\mathbb{Z}/2$-character on $\pi_1(D(M))$ whose index-$\le 2$ cover is precisely the identity double $D(\widetilde{M})$ of $\widetilde{M}$.

3. **Coset induction to $\mathrm{GL}_{28}(\mathbb{R})$**:
   By the orientable-base cases of Theorems B and C, $\ker \varepsilon = \pi_1(\widetilde{M})$ (resp. $\pi_1(D(\widetilde{M}))$) admits a faithful representation $\rho_0 : \ker \varepsilon \hookrightarrow \mathrm{GL}_{14}(\mathbb{R})$. If $[\pi_1 : \ker \varepsilon] = 1$, we already have a faithful 14-dimensional representation (which embeds in $\mathrm{GL}_{28}(\mathbb{R})$). If $[\pi_1 : \ker \varepsilon] = 2$, form the induced representation
   $$\rho := \mathrm{Ind}_{\ker\varepsilon}^{\pi_1}(\rho_0) : \pi_1 \longrightarrow \mathrm{GL}_{28}(\mathbb{R}).$$
   Every element $g \notin \ker \varepsilon$ nontrivially swaps the two 14-dimensional coset summands, so $\rho(g) \neq I_{28}$; every nontrivial element $g \in \ker \varepsilon \setminus \{1\}$ acts as $\rho_0(g) \neq I_{14}$ on the identity-coset summand, so $\rho(g) \neq I_{28}$. Hence $\rho$ is faithful. This completes the proofs of Theorems B and C. $\square$

---

## 6. Scope of Mechanical Verification

The companion script [`verify_mixed_3mfd_linearity.py`](verify_mixed_3mfd_linearity.py) uses only Python 3.9 standard-library exact integer and `Fraction` arithmetic (zero floats, zero bare `assert`, pure 7-bit ASCII, pure LF, $\le 115$ columns, zero `/`, `\`, `**`, zero `.bit_count()`). It mechanically certifies finite exact witnesses for every local algebraic and geometric ingredient of the proof—including the fixed-$N$ mixed-multiplicity rank-drop theorem, complexified cusp pencils and real-intertwiner existence, the $\mathrm{Sym}^2(\mathrm{UT}_3)$ Jordan rank sequence and dual-number trace obstruction, $\mathrm{O}^+(3,1)$ Lorentz parabolic norms and orientation-reversing light-cone reflections, exact forward/reverse rank-one polynomial shears and all $8$ signed 3-edge turn combinations via third finite differences, the $\mathrm{Ad}$ pairings $A = -c^2$ and $B = 2 b' c$ (including endpoint swap $B = -2 \neq 0$) and bad-$b$ avoidance, Seifert rational cone roots ($101, 1031, 8191$) and full 14-dimensional mixed-edge intertwining, strict Möbius closed-disk ping-pong inequalities for order-$3$ elliptic and loxodromic factors plus a loxodromic two-syllable word, discrete endpoint commutator shrinking, and index-$2$ coset induction—together with 32 single-point physical source mutations killed cleanly in both `-B -S` and `-B -S -O` modes.

**Honest Boundary**: Finite exact witnesses cannot certify universal topological statements, Kleinian discreteness in full generality, Thurston/Lackenby hyperbolic Dehn surgery, or non-existence of intertwiners over all real matrices; those universal claims rest strictly on the proofs in Sections 2–5.

---

## References

1. M. Aschenbrenner, S. Friedl, and H. Wilton, *3-Manifold Groups*, EMS Series of Lectures in Mathematics, European Mathematical Society, 2015, Question 7.3.1(1)–(2), pp. 120–121.
2. R. İ. Baykur, R. Kirby, and D. Ruberman (eds.), *Problems in Low-Dimensional Topology* (K3 Problem List), Problem 3.37(a)–(b), p. 157.
3. D. T. Wise, *Linearity of graph manifold groups*, `arXiv:2610.13801v1` (Thm. 1, Lemma 3, §4 Eqs. (3)–(4), Lemma 4, Cor. 5–6).
4. H. Wu and S. Ye, *Uniform linearity of finite covers of non-geometric graph manifolds*, `arXiv:2610.17608v1` (Thm. 0.1, Rem. 0.3, Def. 1.3(iv)–(v), Thm. 1.4, Thm. 2.3).
5. P. B. Shalen, *Linear representations of certain amalgamated products*, J. Pure Appl. Algebra **15** (1979), 187–197 (Prop. 1.3, §3 Thm. 2).
6. J. O. Button, *Minimal faithful representation degrees of RAAGs and amalgamated products*, `arXiv:1610.03712` (§2.2 Prop. 2.5).
7. J. O. Button, *A closed 3-manifold group which is not 4-dimensional linear*, `arXiv:1210.3068` (Intro & §5 Cor. 5.2).
8. S. Douba and K. Tsouvalas, *Linearity of amalgamated free products*, `arXiv:2603.23969` (Thm. 2.1(1)).
9. P. Przytycki and D. T. Wise, *Mixed 3-manifolds are virtually special*, J. Amer. Math. Soc. **31** (2018), 319–347, `doi:10.1090/jams/886` (`arXiv:1205.6742`, Thm. 1.1, Cor. 1.2).
10. I. Agol, *The virtual Haken conjecture*, Doc. Math. **18** (2013), 1045–1087 (`arXiv:1204.2810`, Thms. 1.1, 9.1, 9.2).
11. Q. Guo, *A uniform bound for the real linear dimension of Seifert manifold groups*, `arXiv:2612.33821v1` (Main Theorem, §§3–5).
12. W. Liu, *Uniform real linearity of orientable irreducible graph manifolds*, `hexagon:2612.04159v1` (Thm. A, §2 Prop. 2.1, §§3–5; flagged AI-generated preprint, cited for context only).
13. M. Culler, *Lifting representations to covering groups*, Adv. Math. **59** (1986), 64–70 (Thm. 3.1).
14. P. Menal-Ferrer and J. Porti, *Twisted cohomology for hyperbolic three manifolds*, Osaka J. Math. **49** (2012), 741–769 (`arXiv:1110.3718`, §2 Cor. 2.3, §3 Prop. 3.2 & Cor. 3.4).
15. P. Menal-Ferrer and J. Porti, *Local coordinates for $\mathrm{SL}(n, \mathbb{C})$ character varieties of finite-volume hyperbolic 3-manifolds*, Ann. Math. Blaise Pascal **20** (2013), 1–27, `doi:10.5802/ambp.306` (`arXiv:1111.4338`, Thm. 1.1, Cor. 1.2, Eq. (3)).
16. M. Lackenby, *Every knot has characterising slopes*, Math. Ann. **371** (2018), 1007–1040, `doi:10.1007/s00208-018-1757-x` (Thm. 2.1).
17. S. Ballas, J. Danciger, and G.-S. Lee, *Convex projective structures on nonhyperbolic three-manifolds*, Geom. Topol. **22** (2018), 1593–1646 (`arXiv:1508.04794`, Thms. 1.1, 1.3–1.5).
18. S. Ballas, D. Cooper, and A. Leitner, *Generalized cusps in real projective manifolds: a classification*, J. Topol. **13** (2020), 1455–1496 (`arXiv:1710.03132`, Thm. 0.1).
19. S. Ballas, D. Cooper, and A. Leitner, *The moduli space of marked generalized cusps*, `arXiv:2008.09553` (Thm. 1.1, §2 Thm. 2.15 & Prop. 2.17).
20. D. D. Long and A. W. Reid, *Free products with amalgamation and $p$-adic Lie groups*, Canad. Math. Bull. **41** (1998), 445–457 (Thm. 1.1, Cor. 5.5).
21. D. Cooper, D. D. Long, and M. B. Thistlethwaite, *Flexing closed hyperbolic manifolds*, Geom. Topol. **11** (2007), 2413–2440 (Thms. 1.1 & 2.2).
22. T. Hsu and D. T. Wise, *On linear and residual properties of graph products*, Michigan Math. J. **46** (1999), 251–259, `doi:10.1307/mmj/1030132408` (Def. 2.1, Thm. 3.2); and *Cubulating graphs of free groups with cyclic edge groups*, Invent. Math. **199** (2015), 793–842.
23. P. Derbez, Y. Liu, and S. Wang, *Chern–Simons theory, Chern–Simons invariants, and representation volumes of 3-manifolds*, `arXiv:1401.0073` (Thm. 1.11).
24. P. Derbez, Y. Liu, H. Sun, and S. Wang, *Volume of representations and mapping degree*, Geom. Topol. **21** (2017), 3159–3190 (Thm. 5.1).

# Normal Subset Squaring in Finite Classical Groups: Unitary, Centerless Orthogonal, and Binary Linear Bounds for Larsen's ICM 2022 Section 4 Problem

## Abstract

In his ICM 2022 lecture (*Character estimates for finite simple groups and applications*, Section 4, *Products of conjugacy classes*, pp. 1629–1630), Michael Larsen asks whether, for every sufficiently dense normal (conjugacy-invariant) subset $S$ of a finite simple group $G$, the square $S^2$ covers all non-identity elements of $G$, i.e., $S^2 \cup \{1\} = G$. Working in the fixed-field, unbounded-rank regime (which is fundamentally distinct from the bounded-rank, large-field regime), we establish quantitative non-covering lower bounds and exact small-rank extremal densities across three families of finite classical groups:

1. **Projective Unitary Groups $\mathrm{PSU}_n(q)$ ($q + 1 \nmid n$)**: For every fixed prime power $q$ and every $n \ge 2$ with $q + 1 \nmid n$, we construct an **inverse-closed**, center-saturated normal subset $S \subset \mathrm{PSU}_n(q)$ whose square omits a non-identity element (across all projective lifts) with an explicit $n$-independent rational density lower bound. Over $\mathbb{F}_2$ ($3 \nmid n$), enlarging the fixed scalar block to allow arbitrary Jordan structure with geometric eigenspace dimension at least $2$ yields a uniform density $s_n = |S|/|\mathrm{PSU}_n(2)| \ge 1/99$ for **all** $n \ge 2$ with $3 \nmid n$ (giving finite simple groups $\mathrm{PSU}_n(2)$ for $n \ge 4$, while $n = 2$ is the non-simple group $\mathrm{PSU}_2(2) \cong S_3$). Using an exact $C_3$ determinant Fourier sieve $s_n = \sum_{j=0}^n a_j D_{n-j}$ with $D_m = B_m + 2 b_m$ (where $D_0 = 3$ and $0 \le D_m \le 1$ for $m > 0$), uniform domination by $3 a_j$ establishes existence of the limit along $3 \nmid n$:
   $$\lim_{\substack{n \to \infty \\ 3 \nmid n}} s_n = F_2(1) \sum_{j \ge 2} a_j \;\ge\; \frac{F_2(1)}{18} \;>\; \frac{1}{98}.$$
2. **Centerless Odd-Characteristic Orthogonal Groups**: Across all four centerless odd-characteristic families—$\Omega_{2n+1}(q)$ ($n \ge 4$), $\Omega^+_{2n}(q)$ ($q \equiv 3 \pmod 4$, odd $n \ge 5$), $\Omega^-_{2n}(q)$ ($q \equiv 3 \pmod 4$, even $n \ge 6$), and $\Omega^-_{2n}(q)$ ($q \equiv 1 \pmod 4$, $n \ge 5$)—we construct **inverse-closed** normal subsets omitting an element $h \in \Omega(V)$ with $\operatorname{rank}(h + I) \le 2$ and prove a uniform, finite-dimensional explicit rational density lower bound $c_\Omega(q) > 0$. The proof combines a direct Cayley-transform avoidance bound $b \ge 19/864$ on $O_{2r}^\epsilon(q)$ ($2r \ge 6$), a self-contained $4$-dimensional dual-spinor hyperbolic calibrator $P = D \oplus D^\vee$, a Burnside/Witt-extension second-moment multiplicity bound over possibly degenerate spans inside non-degenerate complements, and explicit trace-norm constructions for small codimensions $3 \le s \le 4$.
3. **Binary Linear Groups $\mathrm{GL}_n(2)$**: Letting $\alpha(G) = \max \{ |S|/|G| : S \trianglelefteq_{\mathrm{set}} G,\; S^2 \cup \{1\} \neq G \}$ (without imposing inverse closure), we first review derangement covering $D_n^2 = \mathrm{GL}_n(2)$ for all $n \ge 3$ (via Nielsen's theorem for $n \ge 5$, elementary transvection induction for all $n \ge 3$, and exact small-rank census for $n = 3, 4$). We then compute the exact extremal densities across all non-identity targets for $n = 3, 4, 5, 6$:
   $$\alpha(\mathrm{GL}_3(2)) = \frac{25}{168}, \qquad \alpha(\mathrm{GL}_4(2)) = \frac{1457}{20160}, \qquad \alpha(\mathrm{GL}_5(2)) = \frac{6607}{1249920}, \qquad \alpha(\mathrm{GL}_6(2)) = \frac{7367077}{447971328},$$
   revealing a strict **non-monotone jump** from $n = 5$ ($\approx 0.005286$) to $n = 6$ ($\approx 0.016445$). The computations are independently verified via bit-matrix enumeration ($n = 3, 4, 5$) and lossless splitting-prime Frobenius reconstruction from CTblLib 1.3.4 `ctoline5.tbl` ($n = 5, 6$). Finally, specializing Sheinfeld's reciprocal-block polynomial-rank obstruction to two companion blocks of $p(X) = X^3 + X + 1$ with an unrestricted avoiding complement and applying a six-line first-moment bound on simple-module embeddings yields
   $$\alpha(\mathrm{GL}_n(2)) \;\ge\; \frac{5}{24696} \qquad \text{for every } n \ge 6,$$
   so $\liminf_{n \to \infty} \alpha(\mathrm{GL}_n(2)) \ge 5/24696 > 0$.

**Honest Scope Boundaries and Delimited Attribution**:
- We explicitly adopt a **three-tier prior-art attribution** (Section 1.2): (i) classical cycle-index, determinant-coset, and derangement counting precedents of Fulman, Fulman–Neumann–Praeger, Britnell, Fulman–Garzoni–Guralnick, Fulman–Guralnick, Neumann–Praeger, Burness–Fusari, Larsen–Shalev–Tiep, and Nielsen; (ii) the polynomial-rank Lipschitz bound and reciprocal companion-block mechanism of O. Sheinfeld (`arXiv:2609.22004v1`); and (iii) the specific finite-dimensional uniform bounds, self-contained calibration proofs, exact extremal densities for $\mathrm{GL}_3(2)$–$\mathrm{GL}_6(2)$, and all-$n \ge 6$ explicit density $5/24696$ established here.
- For $\mathrm{GL}_n(2)$, the bound $\alpha(\mathrm{GL}_n(2)) \ge 5/24696$ answers the specialization of Larsen's ICM 2022 Section 4 question to **non-inverse-closed** normal subsets in $\mathrm{GL}_n(2)$ negatively; it does **not** prove existence of $\lim_{n \to \infty} \alpha(\mathrm{GL}_n(2))$, does **not** claim to be the first counterexample to Larsen's general problem (earlier negative results exist for other families and for $S \cdot T$), and leaves the **inverse-closed** ($S = S^{-1}$) variant in $\mathrm{GL}_n(2)$ completely open.
- The projective rank barriers when $q + 1 \mid n$ in $\mathrm{PSU}_n(q)$, when $-I \in \Omega_{2n}^\epsilon(q)$ ($q^n \equiv \epsilon \pmod 4$), or in odd-characteristic $\mathrm{PSp}_{2n}(q)$ document limitations of this specific rank-obstruction method and do **not** claim impossibility of other constructions in those families.

---

## 1. Problem Formulation, Definitions, and Three-Tier Prior-Art Attribution

### 1.1 Definitions and Quantifier Discipline

Let $G$ be a finite group. A subset $S \subseteq G$ is called **normal** (written $S \trianglelefteq_{\mathrm{set}} G$) if $g S g^{-1} = S$ for all $g \in G$, i.e., $S$ is a union of conjugacy classes of $G$. We do **not** assume $S = S^{-1}$ automatically; when $S = S^{-1}$ holds we explicitly call $S$ **inverse-closed**. Notice that if $S$ is inverse-closed, then $S^2 = S S^{-1}$, whereas for general normal subsets $S^2$ and $S S^{-1}$ behave very differently (for instance, $S = C$ a single non-real class can have $1 \notin S^2$ while $1 \in S S^{-1}$, and reciprocal companion blocks separate $S^2$ from $S S^{-1}$).

Define the **extremal non-covering normal density** of $G$ (without forcing inverse closure) by
$$\alpha(G) \;:=\; \max \left\{ \frac{|S|}{|G|} \;:\; S \subseteq G \text{ is normal and } S^2 \cup \{1\} \neq G \right\}, \tag{1.1}$$
with the convention that the maximum is over all normal subsets $S$ for which there exists a non-identity target $h \in G \setminus \{1\}$ such that $h \notin S^2$ (note that $|G| > 1$ is needed for a non-identity target to exist). Similarly, let $\alpha_{\mathrm{inv}}(G)$ denote the analogous maximum restricted to **inverse-closed** normal subsets $S = S^{-1}$. Clearly $\alpha_{\mathrm{inv}}(G) \le \alpha(G)$.

Two structural distinctions govern all statements in this monograph:
1. **Universal vs. existential quantifiers over normal subsets**: Results of Thompson-conjecture type (e.g., Larsen–Tiep `arXiv:2403.09046`, `arXiv:2403.09047v2`; Guralnick–Malle `arXiv:1005.3756`; Guralnick–Tiep `arXiv:1302.0333`) prove that there *exists* a conjugacy class $C$ (or pair of classes) covering $G \setminus \{1\}$. Larsen's ICM 2022 Section 4 question has the opposite quantifier: whether *every* sufficiently dense normal subset $S$ satisfies $S^2 \cup \{1\} = G$. Existence of a covering class is therefore completely compatible with the existence of another positive-density normal subset whose square omits a non-identity element.
2. **Fixed field, unbounded rank vs. bounded rank, large field**: Throughout this monograph, the base field $\mathbb{F}_q$ is **fixed** while the Lie rank / dimension $n \to \infty$. Bounded-rank covering or growth theorems as $q \to \infty$ (such as Skresanov `arXiv:2406.12506`) lie in an orthogonal asymptotic regime.

### 1.2 Three-Tier Prior-Art Attribution

To maintain strict scholarly separation between classical foundations, direct mechanisms in prior literature, and the incremental theorems proved in Sections 2–4, we organize all prior art into three distinct tiers:

#### Tier 1: Counting, Cycle-Index, Determinant-Coset, and Derangement Precedents

- **Classical cycle indices & generating-function matrix enumeration**: **J. Fulman** (`arXiv:math/9712239`, Thms. 10 and 18) and **J. Fulman, P. M. Neumann, and C. E. Praeger** (*Mem. Amer. Math. Soc.* **176**, 2005, no. 830) establish the cycle-index framework and primary-component generating functions for finite unitary, orthogonal, symplectic, and general linear groups; earlier eigenvalue-free matrix counts appear in **P. M. Neumann and C. E. Praeger** (*J. London Math. Soc.* **58**, 1998, 564–586). None of the local primary factors or standard cycle indices used in Sections 2 and 4 are original to this work.
- **Special unitary determinant Fourier sieve & eigenvalue-avoidance limits**: **J. R. Britnell** (*J. Group Theory* **9**, 2006, 547–569, `doi:10.1515/JGT.2006.037`) develops the cycle index of $\mathrm{SU}_n(q)$ incorporating the discrete Fourier transform over determinant characters. **J. Fulman, D. Garzoni, and R. M. Guralnick** (`arXiv:2403.17291`, Thms. 2.4, 2.6, §5, and Appendix) analyze determinant cosets in $\mathrm{SU}_n(q)$, unit-norm scalar rotation across cosets, and the asymptotic density of matrices avoiding small-degree irreducible factors; in particular, their $q = 2, t = 1$ determinant-coset limit coincides directly with $F_2(1)$ in Section 2.3, and the nontrivial-character Euler product $b_m$ specializes from their Appendix. (For general $q$, avoiding all base-field linear factors is strictly stronger than avoiding $\mu_{q+1}$, and the asymptotic limit alone does not establish the finite-dimensional uniform $s_n \ge 1/99$ bound across all $n \ge 2, 3 \nmid n$.)
- **Odd-$q$ orthogonal eigenvalue-avoidance asymptotics**: **J. Fulman and R. M. Guralnick** (`subspace04_13_2015v2.pdf`, Thm. 9.24(1)) prove that for fixed odd $q$ and $n \to \infty$, the limiting proportion in $\Omega_{2n}^\pm(q)$ of elements that are regular semisimple and have *no* eigenvalues in $\mathbb{F}_q$ is at least $0.348$. Attaching a fixed $k$-space $U$ immediately yields a qualitative large-rank positive density lower bound for $\Omega_{2n}^\pm(q)$ as $n \to \infty$; however, that asymptotic theorem does not by itself supply an explicit threshold-free rational lower bound $c_\Omega(q) > 0$ valid at every finite dimension down to $n = 4, 5, 6$.
- **Derangement covering & permutation-action precedents**: **M. Larsen, A. Shalev, and P. H. Tiep** (*Forum Math. Sigma*, *Products of derangements in simple permutation groups*, Thm. A) prove that in every sufficiently large simple transitive permutation group, every element is a product of two derangements (yielding $D_n^2 = \mathrm{GL}_n(2)$ for all sufficiently large $n$). **T. C. Burness and M. Fusari** (`arXiv:2409.01043`, Thm. E, Rem. 1.8, Rem. 3.17, Lem. 3.18) treat derangements and covering bounds while explicitly identifying the point-stabilizer $P_1$ exclusion clause and cataloging earlier small- and large-rank derangement results. Most directly, **K. Nielsen** (`arXiv:2606.17885v2`, Thm. 1.4) proves that over any field $K$, for $n \ge 4$ ($n \ge 5$ if $K = \mathbb{F}_3$), the product of two $(m, n - m)$-cyclic invertible conjugacy classes contains all non-scalar matrices of compatible determinant; taking $K = \mathbb{F}_2$ and a single $(2, n - 2)$-cyclic derangement class immediately gives $D_n^2 = \mathrm{GL}_n(2)$ for every $n \ge 5$.
- **Distinct two-subset precedents**: **M. Larsen, A. Shalev, and P. H. Tiep** (*Products of normal subsets*, Thm. A and Thm. 5.3) construct two *distinct* positive-density normal subsets $S, T$ (defined via two distinct fixed-space dimensions, including over $\mathbb{F}_2$) whose product $ST$ omits transvections; this does not directly yield a single-subset square $S^2$ counterexample.

#### Tier 2: Polynomial-Rank Lipschitz Obstruction and Reciprocal-Block Mechanism

- **O. Sheinfeld** (`arXiv:2609.22004v1`, §§2.5, 5–8) introduces the exact algebraic rank mechanism utilized in Section 4.3:
  - **Lemma 6.1 & Theorem 6.2**: the polynomial-rank Lipschitz inequality $\operatorname{rank}(p(A) - p(D)) \le (\deg p)\operatorname{rank}(A - D)$ and the obstruction created by repeating a companion block of an irreducible polynomial $p$ while excluding its reciprocal $p^\vee$;
  - **§2.5**: the centralizer order formula for repeated irreducible companion blocks;
  - **§5**: results on $S S^{-1}$ for large classes (which cannot be conflated with $S^2$);
  - **§8, Theorem 8.2 & Remark 8.3**: an inverse-closed normal subset of density $1/960$ in $\mathrm{SL}_n(5)$ for odd $n \ge 5$ omitting $\operatorname{diag}(1, -I)$, extended in Remark 8.3 to fixed $q \ge 3$ with $\gcd(n, q - 1) = 1$.

The polynomial-rank lemma, the reciprocal-block idea, and the repeated-block centralizer formula are entirely due to Sheinfeld.

#### Tier 3: Delimited Contributions of This Monograph

Building transparently upon Tiers 1 and 2, the specific contributions proved and mechanically verified in this monograph are:
1. **Unitary family (Section 2)**: The center-saturated inverse-closed construction across all projective lifts for $q + 1 \nmid n$, the explicit all-$q$ finite-dimensional rational lower bound, and—for $q = 2$—the enlarged $\dim \ker \ge 2$ construction with exact $C_3$ Fourier deconvolution yielding the uniform finite-dimensional bound $s_n \ge 1/99$ for all $n \ge 2$ with $3 \nmid n$ (simple $\mathrm{PSU}_n(2)$ for $n \ge 4$), exact rational values $s_2, \dots, s_{20}$, exact tail gap at $m = 18$, and corrected dominated-convergence limit $> 1/98$.
2. **Centerless odd-characteristic orthogonal families (Section 3)**: A self-contained, threshold-free explicit rational density lower bound $c_\Omega(q) > 0$ valid at every specified finite dimension across all four centerless families, via the elementary Cayley-transform bound $b \ge 19/864$, the $4$-dimensional dual-spinor hyperbolic calibrator $P = D \oplus D^\vee$, the Burnside/Witt-extension second-moment argument (including full degenerate-span Witt extension inside non-degenerate $W_0$), and explicit trace-norm models for $3 \le s \le 4$.
3. **Binary linear groups $\mathrm{GL}_n(2)$ (Section 4)**: Exact extremal densities $\alpha(\mathrm{GL}_n(2))$ for $n = 3, 4, 5, 6$ across all non-identity targets (exposing the strict increase from $n = 5$ to $n = 6$), certified independently by bit-matrix enumeration and lossless splitting-prime Frobenius reconstruction from CTblLib 1.3.4; together with the six-line first-moment density bound $\alpha(\mathrm{GL}_n(2)) \ge 5/24696$ for every $n \ge 6$ obtained by pairing Sheinfeld's two fixed reciprocal cubic blocks with an unrestricted avoiding complement $W \in \mathrm{GL}_{n-6}(2)$.

### 1.3 Summary of Main Results and Scope Boundaries

| Group Family | Parameters | Inverse-Closed? | Omitted Target $h$ | Proven Quantitative Density Bound / Exact Value | Scope Boundary / Open Variant |
|---|---|---|---|---|---|
| $\mathrm{PSU}_n(q)$ | Any prime power $q$, $n \ge 2$, $q + 1 \nmid n$ (simple for $n \ge 4$) | Yes ($S = S^{-1}$) | $\operatorname{diag}(\omega, \dots, \omega, \omega^{1-n}) Z$, $\operatorname{rank}(h - \omega I) = 1$ | Explicit all-$q$ rational constant $\min\{L_q/(2|U_{q+2}|), 1/|U_{M+q+2}|\} > 0$ | Method requires $q + 1 \nmid n$ so $Z \subsetneq \mu_{q+1}$; $n = 2$ non-simple |
| $\mathrm{PSU}_n(2)$ | $q = 2$, $n \ge 2$, $3 \nmid n$ (simple for $n \ge 4$) | Yes ($S = S^{-1}$) | Same ($\omega \in \mu_3 \setminus \{1\}$) | $s_n \ge 1/99$ for all $n \ge 2, 3 \nmid n$; $\lim_{3 \nmid n} s_n \ge F_2(1)/18 > 1/98$ | $3 \mid n$ gives $\mathrm{SU}_n(2)$ eigenvalue-$1$ slice only; $1/99$ not claimed optimal for enlarged $S$ |
| Centerless odd-$q$ $\Omega(V)$ | $\Omega_{2n+1}$ ($n \ge 4$); $\Omega^+_{2n}$ ($q \equiv 3(4)$, odd $n \ge 5$); $\Omega^-_{2n}$ ($q \equiv 3(4)$, even $n \ge 6$); $\Omega^-_{2n}$ ($q \equiv 1(4)$, $n \ge 5$) | Yes ($S = S^{-1}$) | $h = I_L \perp (-I_W) \in \Omega(V)$, $\dim L \le 2$ | $c_\Omega(q) = b_W / (4 q^6) > 0$, $b_W = \min\{(4 q^{28})^{-1}, (19/(864|O_4^+(q)|))^2 / q^{100}\}$ | Centerless cases only; $-I \in \Omega$ or $\mathrm{PSp}$ blocks this rank lift; provable bound, not numerical estimate |
| $\mathrm{GL}_n(2)$ (small rank) | $n = 3, 4, 5, 6$ | No (unrestricted normal $S$) | All non-identity targets optimized globally | $25/168$, $1457/20160$, $6607/1249920$, $7367077/447971328$ (strict jump at $n = 6$) | Also $\alpha(\mathrm{GL}_2(2)) = 1/2$ via $A_3 \subset S_3$; finite table does not prove asymptotics |
| $\mathrm{GL}_n(2)$ (all $n \ge 6$) | $q = 2$, every $n \ge 6$ | No ($S \neq S^{-1}$) | Entire transvection class $t$ ($\operatorname{rank}(t - I) = 1$) | $\alpha(\mathrm{GL}_n(2)) \ge 5/24696$; family limit $\prod_{j \ge 1}(1 - 8^{-j})^2 / 3528$ | Does not prove $\lim \alpha(\mathrm{GL}_n(2))$ exists; **inverse-closed** $\alpha_{\mathrm{inv}}(\mathrm{GL}_n(2))$ remains open |

---

## 2. Projective Unitary Groups $\mathrm{PSU}_n(q)$ ($q+1 \nmid n$) and Exact Characteristic-$2$ Bounds

### 2.1 Center-Saturated Rank Obstruction Across All Projective Lifts

Let $q$ be a prime power and let $V = \mathbb{F}_{q^2}^n$ carry a non-degenerate Hermitian form with isometry group $U_n = \mathrm{GU}_n(q)$ (the isometry group, not the similarity group). Let $K = \mu_{q+1} = \{ \lambda \in \mathbb{F}_{q^2}^\times : \lambda^{q+1} = 1 \}$ be the group of unit-norm scalars, and let $Z = Z(\mathrm{SU}_n(q)) = \{ \alpha I_n : \alpha \in K,\; \alpha^n = 1 \} \cong \mu_d$, where $d = |Z| = \gcd(n, q + 1)$.

Assume $n \ge 2$ and $q + 1 \nmid n$, so $d < q + 1$ and $Z$ is a proper subgroup of $K$. Fix a generator $\omega$ of $K$; then $\omega \notin Z$. In an orthonormal basis of $V$, define the diagonal matrix
$$h \;=\; \operatorname{diag}(\omega, \omega, \dots, \omega, \omega^{1 - n}) \;\in\; \mathrm{SU}_n(q). \tag{2.1}$$
Because $\omega \notin Z$ implies $\omega^n \neq 1$, we have $\omega^{1-n} \neq \omega$, so $h$ is non-scalar (hence $h Z \neq 1$ in $\mathrm{PSU}_n(q)$), $\det(h) = \omega^{n-1} \cdot \omega^{1-n} = 1$, and $\operatorname{rank}(h - \omega I_n) = 1$.

Now define $\widetilde{S} \subset \mathrm{SU}_n(q)$ to be the set of all $g \in \mathrm{SU}_n(q)$ such that:
1. there exists a scalar $\alpha \in Z$ for which $\dim_{\mathbb{F}_{q^2}} \ker(g - \alpha I_n) \ge 2$; and
2. $g$ has **no** eigenvalue in $K \setminus \{\alpha\}$.

Note that condition (2) ensures the scalar $\alpha \in Z$ is uniquely determined by $g$, so $\widetilde{S}$ partitions into $d$ pairwise disjoint branches indexed by $\alpha \in Z$.

**Proposition 2.1 (Inverse-Closed Projective Non-Covering).**
*For every prime power $q$ and every $n \ge 2$ with $q + 1 \nmid n$, the set $\widetilde{S} \subset \mathrm{SU}_n(q)$ is normal, inverse-closed, and $Z$-saturated (i.e., $Z \widetilde{S} = \widetilde{S}$). Its image $S = \widetilde{S}/Z \subset \mathrm{PSU}_n(q)$ is a normal, inverse-closed subset satisfying $h Z \notin S^2$.*

*Proof.* Conjugation preserves eigenvalues and eigenspace dimensions, so $\widetilde{S}$ is normal. Taking inverses maps every eigenvalue $\lambda \in K$ to $\lambda^{-1} \in K$ with the same geometric eigenspace dimension, and maps $Z$ to $Z$; hence $\widetilde{S}^{-1} = \widetilde{S}$. Multiplying $g \in \widetilde{S}$ by $z \in Z$ shifts its unique $K$-eigenvalue from $\alpha \in Z$ to $z\alpha \in Z$ while preserving $\ker(zg - z\alpha I_n) = \ker(g - \alpha I_n)$ and avoiding $K \setminus \{z\alpha\}$; hence $Z \widetilde{S} = \widetilde{S}$ and $|S|/|\mathrm{PSU}_n(q)| = |\widetilde{S}|/|\mathrm{SU}_n(q)|$.

Suppose for contradiction that $h Z \in S^2 = S S^{-1}$. Since $\widetilde{S}$ is $Z$-saturated and inverse-closed, there exist $A, B \in \widetilde{S}$ and a central lift $z \in Z$ such that $A B^{-1} = z h$. Let $\alpha \in Z$ be the unique $K$-eigenvalue of $A$, and put $W_A = \ker(A - \alpha I_n)$, so $\dim W_A \ge 2$. Consider the linear map $A - z \omega B$ restricted to $W_A$. If $v \in W_A$ satisfies $(A - z \omega B)v = 0$, then $z \omega B v = A v = \alpha v$, hence
$$B v \;=\; \frac{\alpha}{z \omega}\, v.$$
Because $\alpha, z \in Z$ while $\omega \in K \setminus Z$, the scalar $\alpha/(z\omega)$ lies in $K \setminus Z$. By definition of $\widetilde{S}$, every $K$-eigenvalue of $B$ lies in $Z$, so $B$ has no eigenvalue equal to $\alpha/(z\omega)$, forcing $v = 0$. Therefore $(A - z \omega B)|_{W_A}$ is injective, which yields
$$\operatorname{rank}(z h - z \omega I_n) \;=\; \operatorname{rank}(A B^{-1} - z \omega I_n) \;=\; \operatorname{rank}(A - z \omega B) \;\ge\; \dim W_A \;\ge\; 2.$$
On the other hand, $\operatorname{rank}(z h - z \omega I_n) = \operatorname{rank}(h - \omega I_n) = 1$, a contradiction. Every projective lift $z h$ ($z \in Z$) is excluded simultaneously. $\square$

**Remark 2.2 (Parameter Boundaries).**
- When $q + 1 \mid n$, we have $d = q + 1$ and $Z = K$; there is no scalar $\omega \in K \setminus Z$, and the matrix $h$ in (2.1) becomes scalar. This is a barrier to the present rank-obstruction strategy, not a proof that no non-covering dense subset exists in $\mathrm{PSU}_n(q)$ when $q + 1 \mid n$.
- Dimension $n = 1$ is trivial ($\mathrm{PSU}_1(q) = 1$). At $(q, n) = (2, 2)$, $\mathrm{PSU}_2(2) \cong S_3$ is non-simple (and $(q, n) = (2, 3)$ has $3 \mid n$ and is solvable); for $q = 2$, finite simple groups $\mathrm{PSU}_n(2)$ occur for all $n \ge 4$.

### 2.2 Local Primary Factors, Coprime Coset Rotation, and Uniform All-$q$ Lower Bounds

We recall from Fulman (`arXiv:math/9712239`, Thm. 18) and Fulman–Neumann–Praeger (*AMS Memoir* 176(830)) the cycle-index decomposition of $U_n = \mathrm{GU}_n(q)$. The group order is
$$|U_j| \;=\; q^{j(j-1)/2} \prod_{i=1}^j \bigl(q^i - (-1)^i\bigr). \tag{2.2}$$
For a fixed unit-norm scalar $\lambda \in K$, the $\lambda$-primary component of a unitary matrix is classified by a partition $\pi \vdash j$ giving the Jordan block sizes of $(g - \lambda I)$ on the $\lambda$-primary subspace (necessarily non-degenerate and orthogonal to all other primary blocks because $\lambda \bar{\lambda} = 1$). The centralizer order of a unipotent element of Jordan type $\pi$ in $U_j$ is
$$c_U(\pi) \;=\; q^{\sum_{i \ge 1} (\pi'_i)^2} \prod_{h \ge 1} \prod_{i=1}^{m_h(\pi)} \bigl(1 - (-q)^{-i}\bigr), \tag{2.3}$$
where $\pi'$ is the conjugate partition and $m_h(\pi)$ is the multiplicity of part $h$ in $\pi$. Summing $1/c_U(\pi)$ over all $\pi \vdash j$ counts all unipotent elements in $U_j$ divided by $|U_j|$; since the number of unipotent elements in $U_j$ is $q^{j(j-1)}$, the local primary mass at dimension $j$ is
$$p_j \;:=\; \sum_{\pi \vdash j} \frac{1}{c_U(\pi)} \;=\; \frac{q^{j(j-1)}}{|U_j|} \;=\; \frac{q^{-j}}{\prod_{i=1}^j (1 - r^i)}, \qquad r := -\frac{1}{q}. \tag{2.4}$$
Its generating function $P(u) = \sum_{j \ge 0} p_j u^j$ satisfies the $q$-binomial identity $P(u)(1 - u/q) = P(ru)$ (verified term-by-term from $p_j - q^{-1} p_{j-1} = r^j p_j$) with $P(0) = 1$, uniquely forcing the Euler product
$$P(u) \;=\; \prod_{i \ge 0} \left(1 - \frac{u r^i}{q}\right)^{-1} \;=\; \prod_{i \ge 1} \left(1 - \frac{(-1)^{i-1} u}{q^i}\right)^{-1}. \tag{2.5}$$

Because distinct primary components decompose $V$ orthogonally (each $K$-primary block is self-dual and non-degenerate) and centralizers factor multiplicatively across primary components, the total probability mass over $U_n$ is $1 = [u^n](1 - u)^{-1}$, and removing all $q + 1$ linear primary factors indexed by $\lambda \in K$ gives the exact proportion $B_m$ of elements in $U_m$ having **no** eigenvalues in $K$:
$$B_m \;=\; [u^m] \frac{F_q(u)}{1 - u}, \qquad F_q(u) \;:=\; P(u)^{-(q+1)} \;=\; \prod_{i \ge 1} \left(1 - \frac{(-1)^{i-1} u}{q^i}\right)^{q+1}. \tag{2.6}$$

**Lemma 2.3 (Exact Stratum Density Under $\gcd(m, q + 1) = 1$ and Sharp Non-Coprime Counter-Stratum).**
*Fix $k \ge 2$ and put $m = n - k \ge 0$. Consider the exact stratum $\widetilde{S}_{n, k} \subset \widetilde{S}$ consisting of elements $g \in \mathrm{SU}_n(q)$ having a non-degenerate scalar $k$-block $\alpha I_k$ for some $\alpha \in Z$ and a $K$-avoiding orthogonal complement $g|_{W} \in U_m$.*
1. *In the full unitary group $U_n$, the analogous stratum for a fixed $\alpha \in Z$ has exact proportion $B_m / |U_k|$.*
2. *Whenever **$\gcd(m, q + 1) = 1$**, the restriction of this stratum to $\mathrm{SU}_n(q)$ has the exact same conditional density $B_m / |U_k|$ for each $\alpha \in Z$, and hence the $d$ disjoint branches give*
   $$\frac{|\widetilde{S}_{n, k}|}{|\mathrm{SU}_n(q)|} \;=\; \frac{|\widetilde{S}_{n, k} / Z|}{|\mathrm{PSU}_n(q)|} \;=\; \frac{d \, B_m}{|U_k|} \qquad \bigl(\gcd(m, q + 1) = 1\bigr). \tag{2.7}$$
3. *The coprimality hypothesis $\gcd(m, q + 1) = 1$ in (2.7) is **essential** and cannot be dropped: at the sharp counter-stratum $(q, n, k, m) = (2, 5, 2, 3)$, the $\mathrm{GU}_5(2)$ stratum has density $B_3 / |U_2| = (2/9)/18 = 1/81$, whereas the $\mathrm{SU}_5(2)$ stratum density is **$0$**, reflecting the exact $\mathrm{GU}_3(2)$ determinant-coset avoidance counts $(0, 72, 72)$ out of $(216, 216, 216)$ for $\det = 1, t, t + 1$.*

*Proof.*
1. The fixed scalar $k$-space $\ker(g - \alpha I)$ is non-degenerate and uniquely determined by $g$ because $g$ has no other $K$-eigenvalues (and no higher Jordan blocks for $\alpha$). By Witt's theorem, $U_n$ acts transitively on non-degenerate $k$-subspaces with stabilizer $U_k \times U_m$, so the number of such subspaces is $|U_n| / (|U_k| |U_m|)$. On each subspace, the scalar action $\alpha I_k$ is unique ($1$ choice) and the complement has $B_m |U_m|$ $K$-avoiding choices, giving $|U_n| B_m / |U_k|$.
2. For $\lambda \in K$, the bijection $x \mapsto \lambda x$ on $U_m$ (a set bijection, not a group homomorphism) preserves $K$-avoidance and multiplies $\det(x)$ by $\lambda^m$. When $\gcd(m, q + 1) = 1$, $\lambda \mapsto \lambda^m$ is a bijection of $K = \mu_{q+1}$, so all $q + 1$ determinant cosets of $U_m$ contain the exact same number of $K$-avoiding matrices, namely $B_m |U_m| / (q + 1)$. Restricting to $\det(g) = 1$ forces $\det(g|_W) = \alpha^{-k}$, picking out a single coset of size $|U_m|/(q+1)$ with conditional density $B_m$. Dividing by $|\mathrm{SU}_n(q)| = |U_n|/(q + 1)$ gives $B_m / |U_k|$ per branch; summing over the $d$ disjoint $\alpha \in Z$ branches yields (2.7).
3. For $(q, n, k, m) = (2, 5, 2, 3)$, we have $d = 1$, $Z = \{1\}$, $|U_2| = 2 \cdot 3 \cdot 3 = 18$, and $\det(g) = 1$ forces $\det(g|_W) = 1$, i.e., $g|_W \in \mathrm{SU}_3(2)$. Exhaustive enumeration of all $648$ ordered orthonormal bases of $\mathbb{F}_4^3$ (and independently the $C_3$ Fourier formula $D_3 = B_3 + 2 b_3 = 2/9 + 2(-1/9) = 0$ in Section 2.3) shows that the three determinant cosets of $\mathrm{GU}_3(2)$ ($\det \in \{1, t, t + 1\}$, each of size $216$) contain $0, 72, 72$ matrices avoiding $\mu_3$. Thus $B_3 = 144/648 = 2/9$ and the $\mathrm{GU}_5(2)$ stratum has density $(2/9)/18 = 1/81$, while the $\mathrm{SU}_5(2)$ stratum is empty. $\square$

**Theorem 2.4 (Uniform All-$q$ Explicit Rational Lower Bound for $\mathrm{PSU}_n(q)$, $q + 1 \nmid n$).**
*For every fixed prime power $q$, define*
$$L_q \;:=\; \left[\left(1 - \frac{1}{q}\right)\left(1 - \frac{1}{q(q - 1)}\right)\right]^{q+1} \;>\; 0, \tag{2.8}$$
*and choose an integer $M = M(q) \ge 1$ such that $729 / 2^{M+1} < L_q / 2$. Then for every $n \ge 2$ with $q + 1 \nmid n$, the inverse-closed normal subset $S = \widetilde{S}/Z \subset \mathrm{PSU}_n(q)$ of Proposition 2.1 satisfies*
$$\frac{|S|}{|\mathrm{PSU}_n(q)|} \;\ge\; \min\left\{ \frac{L_q}{2 \, |U_{q+2}|},\; \frac{1}{|U_{M + q + 2}|} \right\} \;>\; 0. \tag{2.9}$$

*Proof.* In the infinite product $F_q(1) = \prod_{i \ge 1} (1 - (-1)^{i-1} q^{-i})^{q+1}$, the even-$i$ factors $(1 + q^{-i})^{q+1}$ exceed $1$ and may be dropped below, while the odd-$i$ factors satisfy
$$\prod_{r \ge 0} \bigl(1 - q^{-(2r+1)}\bigr) \;=\; \bigl(1 - q^{-1}\bigr) \prod_{r \ge 1} \bigl(1 - q^{-(2r+1)}\bigr) \;\ge\; \bigl(1 - q^{-1}\bigr)\left(1 - \sum_{r \ge 1} q^{-(2r+1)}\right) \;=\; \bigl(1 - q^{-1}\bigr)\left(1 - \frac{1}{q(q^2 - 1)}\right),$$
which is strictly larger than $(1 - q^{-1})(1 - 1/(q(q - 1)))$ for all $q \ge 2$. Raising to the $(q+1)$-st power gives $F_q(1) \ge L_q > 0$.

For the tail bound on $B_m = \sum_{j=0}^m [u^j] F_q(u)$, write $f_j = [u^j] F_q(u)$. Using $\log(1 + x) \le x$, the radius-$2$ coefficient norm satisfies
$$\sum_{j \ge 0} |f_j| \, 2^j \;\le\; \prod_{i \ge 1} \left(1 + \frac{2}{q^i}\right)^{q+1} \;\le\; \exp\left( (q + 1) \sum_{i \ge 1} \frac{2}{q^i} \right) \;=\; \exp\left(\frac{2(q + 1)}{q - 1}\right) \;\le\; e^6 \;<\; 729,$$
since $(q + 1)/(q - 1) \le 3$ for all $q \ge 2$ and $e^6 < 403.5 < 729$. Consequently, for every $m \ge M$,
$$|B_m - F_q(1)| \;=\; \left| \sum_{j > m} f_j \right| \;\le\; \frac{1}{2^{m+1}} \sum_{j > m} |f_j| \, 2^j \;<\; \frac{729}{2^{M+1}} \;<\; \frac{L_q}{2},$$
and hence $B_m > F_q(1) - L_q / 2 \ge L_q / 2$.

Now let $n \ge 2$ with $q + 1 \nmid n$.
- If $n \ge M + q + 2$, the $q + 1$ consecutive integers $k \in \{2, 3, \dots, q + 2\}$ cover all residue classes modulo $q + 1$, so we may choose $k \in [2, q + 2]$ such that $m = n - k \equiv 1 \pmod{q + 1}$. Then $\gcd(m, q + 1) = 1$ and $m \ge M$. By Lemma 2.3(2), the stratum $\widetilde{S}_{n, k} \subseteq \widetilde{S}$ contributes at least $d B_m / |U_k| \ge B_m / |U_{q+2}| \ge L_q / (2 |U_{q+2}|)$.
- For the finitely many remaining dimensions $2 \le n < M + q + 2$, the identity matrix $I_n$ itself lies in $\widetilde{S}$ (since $\dim \ker(I_n - I_n) = n \ge 2$ and $I_n$ has no eigenvalue in $K \setminus \{1\}$), giving $|S|/|\mathrm{PSU}_n(q)| \ge 1 / |\mathrm{PSU}_n(q)| \ge 1 / |U_{M + q + 2}|$.
Combining the two regimes establishes (2.9). $\square$

### 2.3 Characteristic $2$ ($\mathrm{PSU}_n(2)$, $3 \nmid n$): Enlarged Block, Exact $C_3$ Fourier Sieve, and Dominated Convergence

When $q = 2$ and $3 \nmid n$, we have $d = \gcd(n, 3) = 1$, $Z = \{1\}$, and $\mathrm{PSU}_n(2) = \mathrm{SU}_n(2)$ (which is simple for all $n \ge 4$, while $n = 2$ gives the non-simple group $\mathrm{SU}_2(2) \cong S_3$). Notice that restricting to the *exact scalar $2$-block* stratum $\widetilde{S}_{n, 2}$ gives density $0$ at $n = 4$ (where $m = 2, B_2 = 0$) and at $n = 5$ (where $m = 3, D_3 = 0$ by Lemma 2.3(3)), and equals $B_5 / 18 = (2/11)/18 = 1/99$ at $n = 7$.

Instead, we evaluate the **full** inverse-closed subset $S = \widetilde{S} \subset \mathrm{SU}_n(2)$ of Proposition 2.1, where the $1$-primary block may have **any** dimension $j \ge 2$ and **any** Jordan partition $\pi \vdash j$ whose number of parts (geometric eigenspace dimension $\dim \ker(g - I)$) satisfies $\ell(\pi) \ge 2$, while the orthogonal complement $g|_W \in U_{n-j}$ avoids all three scalars in $K = \mu_3 \cong C_3$. Define the local mass
$$a_j \;:=\; \sum_{\substack{\pi \vdash j \\ \ell(\pi) \ge 2}} \frac{1}{c_U(\pi)}, \qquad j \ge 0. \tag{2.10}$$
Clearly $a_0 = a_1 = 0$, $a_2 = 1/c_U((1, 1)) = 1/|U_2| = 1/18$, and $0 \le a_j \le p_j = [u^j] P(u)$ for every $j \ge 0$.

To sieve the determinant condition $\det(g) = 1$ in $\mathrm{GU}_n(2)$ (following the determinant Fourier structure of Britnell 2006 and Fulman–Garzoni–Guralnick `arXiv:2403.17291`), let $\chi : K \to \mathbb{C}^\times$ be either of the two nontrivial characters of $K = \mu_3 \cong C_3$, and weight each $x \in U_m$ by $\chi(\det(x))$.
- For $m > 0$, $\det : U_m \to K$ is surjective, so the group-average weight vanishes: $|U_m|^{-1} \sum_{x \in U_m} \chi(\det(x)) = 0$. At $m = 0$, $U_0 = \{1\}$ has average weight $1$. Thus the total $\chi$-weighted generating function over all dimensions is identically $1$.
- On a $\lambda$-primary block of dimension $j$, every matrix has determinant $\lambda^j$, contributing a factor $\chi(\lambda)^j$ to $u^j$; hence the $\lambda$-primary generating function becomes $P(\chi(\lambda) u)$.
- Removing the three $K$-primary factors divides $1$ by $\prod_{\lambda \in K} P(\chi(\lambda) u)$. Because $\chi$ runs bijectively over the cube roots of unity $\{1, \zeta_3, \zeta_3^2\}$, we have $\prod_{\lambda \in K} (1 - \chi(\lambda) x) = 1 - x^3$, and therefore the $\chi$-weighted $K$-avoiding series is
  $$H(u^3) \;:=\; \sum_{m \ge 0} b_m u^m \;=\; \prod_{\lambda \in K} P(\chi(\lambda) u)^{-1} \;=\; \prod_{i \ge 1} \left(1 - \frac{(-1)^{i-1} u^3}{8^i}\right). \tag{2.11}$$

Putting $v = u^3$ and $H(v) = \sum_{r \ge 0} h_r v^r$, the functional equation $H(v) = (1 - v/8) H(-v/8)$ with $h_0 = 1$ yields $h_r = (-1)^r (h_r + h_{r-1}) / 8^r$, i.e., $h_r / h_{r-1} = (-1)^r / (8^r - (-1)^r)$. By induction, the exact twisted coefficients are
$$b_m \;=\; \begin{cases} \displaystyle \frac{(-1)^{r(r+1)/2}}{\prod_{j=1}^r \bigl(8^j - (-1)^j\bigr)}, & m = 3r \;\;(r \ge 0), \\[10pt] 0, & 3 \nmid m, \end{cases} \tag{2.12}$$
with $b_0 = 1$, $b_3 = -1/9$, $b_6 = -1/567$, and the conjugate character $\bar{\chi}$ yields the identical real sequence $b_m$.

Now define for every integer $m \ge 0$:
$$D_m \;:=\; B_m + 2 b_m. \tag{2.13}$$

**Lemma 2.5 (Exact Convolution Formula and Endpoint Separation at $m = 0$).**
*For every $n \ge 2$, let $s_n$ denote the proportion in $\mathrm{SU}_n(2)$ of elements whose $1$-primary block has geometric eigenspace dimension $\ge 2$ and whose complement avoids $K = \mu_3$ (when $3 \nmid n$, this equals $|S|/|\mathrm{PSU}_n(2)|$ for the inverse-closed subset $S$ of Proposition 2.1; when $3 \mid n$, it is strictly the eigenvalue-$1$ slice of $\mathrm{SU}_n(2)$ and does not yield a projective counterexample).*
1. *For every $m > 0$, $D_m$ is the exact conditional probability in the $\det = 1$ coset $\mathrm{SU}_m(2)$ of avoiding $K = \mu_3$; in particular, $0 \le D_m \le 1$ for all $m \ge 1$.*
2. *At $m = 0$, however, $B_0 = 1$ and $b_0 = 1$, so **$D_0 = 1 + 2 = 3$** (reflecting the fact that $|\mathrm{GU}_n(2)|/|\mathrm{SU}_n(2)| = 3$ even when the complement has dimension $0$ and $|\mathrm{GU}_0(2)| = 1$).*
3. *For every $n \ge 0$, the exact convolution identity holds:*
   $$s_n \;=\; \sum_{j=0}^n a_j \, D_{n-j} \;=\; 3 a_n + \sum_{j=0}^{n-1} a_j \, D_{n-j}. \tag{2.14}$$
   *In particular, $s_2 = 3 a_2 = 1/6$ (replacing $D_0 = 3$ by $1$ would falsely give $1/18$ and corrupt every $j = n$ boundary term).*

*Proof.* Every matrix in the $1$-primary block has determinant $1$, so $\det(g) = \det(g|_W)$ where $g|_W \in U_m$ ($m = n - j$). By character orthogonality on $C_3$, the indicator $\mathbf{1}_{\det(x) = 1}$ equals $\frac{1}{3}(1 + \chi(\det x) + \bar{\chi}(\det x))$. Averaging over $U_m$ gives the $U_m$-measure of $K$-avoiding elements of determinant $1$ as $\frac{1}{3}(B_m + 2 b_m) = \frac{1}{3} D_m$ for all $m \ge 0$ (including $m = 0$, where the unique element $1 \in U_0$ has determinant $1$ and measure $1 = \frac{1}{3}(1 + 2)$). Because the $1$-primary block of dimension $j$ has $U_n$-measure $a_j$ and decomposes orthogonally from $U_{n-j}$, the $U_n$-measure of our set in $\mathrm{SU}_n(2)$ is $\sum_{j=0}^n a_j \cdot \frac{1}{3} D_{n-j}$. Dividing by $|\mathrm{SU}_n(2)| / |U_n| = 1/3$ (for every $n \ge 1$) cancels the factor $1/3$ uniformly across all $0 \le j \le n$, yielding (2.14). For $m > 0$, $\det : U_m \to C_3$ is surjective with fibers of size $|U_m|/3$, so $D_m = 3 \cdot (\text{measure in } U_m \text{ with } \det = 1)$ is precisely the conditional probability inside $\mathrm{SU}_m(2)$, hence $0 \le D_m \le 1$. For $m = 0$, $D_0 = B_0 + 2 b_0 = 3$. $\square$

**Theorem 2.6 (Uniform Characteristic-$2$ Unitary Lower Bound and Limit Existence).**
*For every integer $n \ge 2$ with $3 \nmid n$, the inverse-closed normal subset $S \subset \mathrm{PSU}_n(2)$ satisfies $h \notin S^2$ and*
$$s_n \;=\; \frac{|S|}{|\mathrm{PSU}_n(2)|} \;\ge\; \frac{1}{99} \qquad (\text{in fact } s_n > 1/98 \text{ for all } n \ge 2,\; 3 \nmid n). \tag{2.15}$$
*Moreover, the limit along $3 \nmid n$ exists and satisfies*
$$\lim_{\substack{n \to \infty \\ 3 \nmid n}} s_n \;=\; F_2(1) \sum_{j \ge 2} a_j \;\ge\; \frac{F_2(1)}{18} \;>\; \frac{1}{98}. \tag{2.16}$$

*Proof.*
1. **Analytic tail estimates**: Write $F_2(u) = \prod_{i \ge 1}(1 - (-1)^{i-1} u / 2^i)^3 = \sum_{j \ge 0} f_j u^j$. At radius $R = 3$,
   $$\sum_{j \ge 0} |f_j| \, 3^j \;\le\; \prod_{i \ge 1} \left(1 + \frac{3}{2^i}\right)^3 \;\le\; \exp\left(3 \sum_{i \ge 1} \frac{3}{2^i}\right) \;=\; e^9 \;<\; 19683 \;=\; 3^9.$$
   Hence for every $m \ge 0$,
   $$|B_m - F_2(1)| \;=\; \left|\sum_{j > m} f_j\right| \;\le\; \frac{1}{3^{m+1}} \sum_{j > m} |f_j| \, 3^j \;<\; 3^{8 - m}. \tag{2.17}$$
   In particular, for every $m \ge 18$, $|B_m - B_{18}| \le |B_m - F_2(1)| + |B_{18} - F_2(1)| < 2 \cdot 3^{-10}$. Furthermore, from (2.12), for any $m = 3r \ge 18$ ($r \ge 6$), each factor $8^j - (-1)^j \ge 7$ gives $|b_m| \le 7^{-r} \le 7^{-6}$ (and $b_m = 0$ when $3 \nmid m$). Therefore, for every $m \ge 18$,
   $$D_m \;=\; B_m + 2 b_m \;>\; B_{18} - 2 \cdot 3^{-10} - 2 \cdot 7^{-6}.$$
2. **Exact rational verification at $m = 18$**: Exact rational deconvolution of (2.6) gives
   $$B_{18} \;=\; \frac{101083141870045717029585702718501136}{549580685634000602526103267002307875} \;\approx\; 0.183928,$$
   and subtracting $2 \cdot 3^{-10} + 2 \cdot 7^{-6} + 18/98$ leaves the exact positive rational gap
   $$B_{18} - \frac{2}{3^{10}} - \frac{2}{7^6} - \frac{18}{98} \;=\; \frac{38345177122866843624550381823223023}{188506175172462206666453420581791601125} \;>\; 0. \tag{2.18}$$
   Hence for every $n \ge 20$ with $3 \nmid n$, keeping solely the non-negative $j = 2$ term $a_2 D_{n-2}$ ($a_2 = 1/18$, $m = n - 2 \ge 18$) already proves $s_n \ge a_2 D_{n-2} > (1/18)(18/98) = 1/98 > 1/99$.
3. **Finite range $2 \le n \le 20$**: Exact rational evaluation of (2.14) (tabulated below and verified independently via group-ring $\mathbb{Q}[C_3]$ deconvolution) confirms $s_n > 1/98 > 1/99$ for every $2 \le n \le 20$ with $3 \nmid n$ (the minimum in this range is $s_5 = 3019/213840 \approx 0.014118$).
4. **Existence of the limit via uniform domination $0 \le D_m \le 3$**: By (2.17) and (2.12), $D_m = B_m + 2 b_m \to F_2(1)$ as $m \to \infty$. By Lemma 2.5, $0 \le D_m \le 3$ for **all** $m \ge 0$ (combining $D_0 = 3$ with $0 \le D_m \le 1$ for $m \ge 1$). Therefore every term $a_j D_{n-j}$ in (2.14) is dominated by $3 a_j$. Since $0 \le a_j \le p_j$ and $\sum_{j \ge 0} p_j = P(1) = \prod_{i \ge 1}(1 - (-1)^{i-1} 2^{-i})^{-1} < \infty$, the dominating series $\sum_{j \ge 0} 3 a_j$ converges (equivalently, isolating the $j = n$ boundary term gives $3 a_n \to 0$ and the remaining terms satisfy $0 \le a_j D_{n-j} \le a_j$). By the discrete dominated convergence theorem,
   $$\lim_{\substack{n \to \infty \\ 3 \nmid n}} s_n \;=\; \sum_{j \ge 2} a_j \lim_{n \to \infty} D_{n-j} \;=\; F_2(1) \sum_{j \ge 2} a_j \;\ge\; \frac{F_2(1)}{18} \;>\; \frac{1}{98},$$
   where the last inequality follows from $F_2(1) > B_{18} - 3^{-10} > 18/98$ by (2.18). $\square$

*Note on optimality*: For the narrower exact $k = 2$ scalar-block stratum, $n = 7$ attains $B_5/18 = 1/99$ with equality; we do **not** claim $1/99$ is attained with equality or optimal for the enlarged set $S$.

#### Exact Rational Values for $q = 2$

First, the initial avoidance coefficients $B_m$, twisted coefficients $b_m$, and determinant-$1$ normalized coefficients $D_m = B_m + 2 b_m$ ($m = 0, \dots, 7$):

| $m$ | $B_m$ | $b_m$ | $D_m = B_m + 2 b_m$ | Remark |
|---|---|---|---|---|
| $0$ | $1$ | $1$ | **$3$** | Endpoint $D_0 = 3 \notin [0, 1]$ (contributes $3 a_n$) |
| $1$ | $0$ | $0$ | $0$ | Every $1 \times 1$ unitary matrix has a $\mu_3$ eigenvalue |
| $2$ | $0$ | $0$ | $0$ | Every $2 \times 2$ unitary matrix over $\mathbb{F}_4$ has a $\mu_3$ eigenvalue |
| $3$ | $2/9$ | $-1/9$ | **$0$** | Sharp counter-stratum: $\mathrm{GU}_3(2)$ cosets avoid `0, 72, 72` / `216` |
| $4$ | $1/5$ | $0$ | $1/5$ | $\gcd(4, 3) = 1 \implies D_4 = B_4$ |
| $5$ | $2/11$ | $0$ | $2/11$ | $\gcd(5, 3) = 1 \implies D_5 = B_5$ ($B_5 / 18 = 1/99$) |
| $6$ | $104/567$ | $-1/567$ | $34/189$ | $3 \mid 6$: $D_6 \neq B_6$ |
| $7$ | $356/1935$ | $0$ | $356/1935$ | $\gcd(7, 3) = 1 \implies D_7 = B_7$ |

Next, the complete exact convolution values $s_2, \dots, s_{20}$ (rows with $3 \mid n$ are explicitly marked as $\mathrm{SU}_n(2)$ eigenvalue-$1$ slice densities only, not projective counterexamples):

| $n$ | Group Status | Exact $s_n = \sum_{j=0}^n a_j D_{n-j}$ | Approx. ($6$ d.p.) |
|---|---|---|---|
| $2$ | $3 \nmid n$, **non-simple** ($\mathrm{PSU}_2(2) \cong S_3$) | `1/6` | `0.166667` |
| $3$ | $3 \mid n$ ($\mathrm{SU}_3(2)$ eigenvalue-$1$ slice only) | `5/108` | `0.046296` |
| $4$ | $3 \nmid n$, simple $\mathrm{PSU}_4(2)$ | `107/3240` | `0.033025` |
| $5$ | $3 \nmid n$, simple $\mathrm{PSU}_5(2)$ | `3019/213840` | `0.014118` |
| $6$ | $3 \mid n$ ($\mathrm{SU}_6(2)$ eigenvalue-$1$ slice only) | `505957/26943840` | `0.018778` |
| $7$ | $3 \nmid n$, simple $\mathrm{PSU}_7(2)$ | `117272933/6951510720` | `0.016870` |
| $8$ | $3 \nmid n$, simple $\mathrm{PSU}_8(2)$ | `59847054107/3545270467200` | `0.016881` |
| $9$ | $3 \mid n$ ($\mathrm{SU}_9(2)$ eigenvalue-$1$ slice only) | `61364018451739/3637447499347200` | `0.016870` |
| $10$ | $3 \nmid n$, simple $\mathrm{PSU}_{10}(2)$ | `125566959661175269/7442217583664371200` | `0.016872` |
| $11$ | $3 \nmid n$, simple $\mathrm{PSU}_{11}(2)$ | `514572912056562653669/30498207657856593177600` | `0.016872` |
| $12$ | $3 \mid n$ ($\mathrm{SU}_{12}(2)$ eigenvalue-$1$ slice only) | `4214351533561550905206299/249780320717845498124544000` | `0.016872` |
| $13$ | $3 \nmid n$, simple $\mathrm{PSU}_{13}(2)$ | `69056366608090816424201483803/4092900335282616332268777984000` | `0.016872` |
| $14$ | $3 \nmid n$, simple $\mathrm{PSU}_{14}(2)$ | `2262700908222997581559251795532261/134107972385870206743118779423744000` | `0.016872` |
| $15$ | $3 \mid n$ ($\mathrm{SU}_{15}(2)$ eigenvalue-$1$ slice only) | `148292892123738096833572878546551200229/8789168294225161609530518565873334272000` | `0.016872` |
| $16$ | $3 \nmid n$, simple $\mathrm{PSU}_{16}(2)$ | `2776678481519853014015160125391880076934221/164570898332013133165880724061288274718720000` | `0.016872` |
| $17$ | $3 \nmid n$, simple $\mathrm{PSU}_{17}(2)$ | `391943546193501939868369325496474879593084488903/23230093769154415665255444463722564034684231680000` | `0.016872` |
| $18$ | $3 \mid n$ ($\mathrm{SU}_{18}(2)$ eigenvalue-$1$ slice only) | `2671376682774882698692748035885766397820945485565811173/158329768244113595629163507429394226697349942177546240000` | `0.016872` |
| $19$ | $3 \nmid n$, simple $\mathrm{PSU}_{19}(2)$ | `2801146819270720939519048555781231929925393353637403914164709/166021111725876145877637012293299339441853807668647081246720000` | `0.016872` |
| $20$ | $3 \nmid n$, simple $\mathrm{PSU}_{20}(2)$ | `19516362299114924977786520884473524058476057237157832431549677927/1156714865302063652250121130667417640234165158645525669224448000000` | `0.016872` |

---

## 3. Centerless Odd-Characteristic Orthogonal Groups: Uniform Finite-Dimensional Rational Lower Bounds

### 3.1 Center Triviality, Spinor Norms, Target Elements, and Rank Obstruction

Let $q$ be an odd prime power and let $(V, Q)$ be a non-degenerate quadratic space over $\mathbb{F}_q$ with associated symmetric bilinear form $B(u, v) = Q(u + v) - Q(u) - Q(v)$. Throughout Section 3, $\det(W) \in \mathbb{F}_q^\times / (\mathbb{F}_q^\times)^2$ denotes the square class of the **Gram determinant** of a non-degenerate subspace $W$ (not the signed discriminant). Let $\delta \in \mathbb{F}_q^\times \setminus (\mathbb{F}_q^\times)^2$ denote the non-square class, $H$ a hyperbolic plane ($\det H = -1$), and $A$ an anisotropic plane ($\det A = -\delta$). Thus an even-dimensional space of dimension $2s$ has Gram determinant class $(-1)^s$ in plus-type ($H^s$) and $(-1)^s \delta$ in minus-type ($H^{s-1} \perp A$).

In odd characteristic, the commutator subgroup is $\Omega(V) = \ker(\theta|_{\mathrm{SO}(V)})$, where $\theta : O(V) \to \mathbb{F}_q^\times / (\mathbb{F}_q^\times)^2$ is the spinor norm normalized so that the reflection $R_v$ along a non-isotropic vector $v$ satisfies $\theta(R_v) = Q(v) \bmod (\mathbb{F}_q^\times)^2$ (multiplying $Q$ by $2$ does not change the square class of $\theta$ on even products of reflections). Writing $-I_W$ on any even-dimensional non-degenerate subspace $W$ as the product of reflections along an orthogonal basis yields
$$\theta(-I_W) \;=\; \det(W) \bmod (\mathbb{F}_q^\times)^2. \tag{3.1}$$

Because the natural module $V$ is absolutely irreducible, any central element of $\Omega(V)$ is a scalar $\pm I_V$. In the four families below, $-I_V \notin \Omega(V)$ (in odd dimension $\det(-I_V) = -1 \neq 1$; in the three even-dimensional families $\theta(-I_V) = \det(V)$ is non-square), so $Z(\Omega(V)) = 1$ and $\mathrm{P}\Omega(V) = \Omega(V)$ with no projective lift ambiguity. In each case, decompose $V = L \perp W$ with $\dim L \le 2$, $\dim W$ even, and $\det(W) \in (\mathbb{F}_q^\times)^2$, and set
$$h \;=\; I_L \perp (-I_W) \;\in\; \Omega(V), \qquad \operatorname{rank}(h + I_V) \;=\; \dim L \;\le\; 2. \tag{3.2}$$

| Family and Parameters | Center Check ($-I_V \notin \Omega$) | Decomposition $V = L \perp W$ and $\theta(-I_W) = \det(W)$ | Fixed-Space Choice $U$ and Complement $W_0 = U^\perp$ |
|---|---|---|---|
| $\Omega_{2n+1}(q)$, $n \ge 4$ | $\det(-I_V) = -1$ | Choose non-singular line $L$ with $\det(L) = \det(V)$ (exists since $H$ represents every $a \in \mathbb{F}_q^\times$); $\det(W) = 1$ ($W$ need not be plus-type) | Non-degenerate $3$-space $U$ ($k = 3$); $\dim W_0 = 2s = 2n - 2 \ge 6$ |
| $\Omega^+_{2n}(q)$, $q \equiv 3 \pmod 4$, odd $n \ge 5$ | $\det(V) = (-1)^n = -1 \notin \square$ | $L = H$, $W$ plus-type of dim $2n - 2$, $\det(W) = (-1)^{n-1} = 1 \in \square$ | Plus-type $4$-space $U = H^2$ ($k = 4$); $\dim W_0 = 2s = 2n - 4 \ge 6$ |
| $\Omega^-_{2n}(q)$, $q \equiv 3 \pmod 4$, even $n \ge 6$ | $\det(V) = (-1)^n \delta = \delta \notin \square$ | $L = H$, $W$ minus-type of dim $2n - 2$, $\det(W) = (-1)^{n-1}\delta = -\delta \in \square$ | Plus-type $4$-space $U = H^2$ ($k = 4$); $\dim W_0 = 2s = 2n - 4 \ge 6$ |
| $\Omega^-_{2n}(q)$, $q \equiv 1 \pmod 4$, $n \ge 5$ | $\det(V) = (-1)^n \delta = \delta \notin \square$ | $L = A$, $W$ plus-type of dim $2n - 2$, $\det(W) = (-1)^{n-1} = 1 \in \square$ | Plus-type $4$-space $U = H^2$ ($k = 4$); $\dim W_0 = 2s = 2n - 4 \ge 6$ |

Fix an embeddable isometry type of a non-degenerate $k$-dimensional subspace $U \subset V$ as in the rightmost column ($k = 3$ for $\Omega_{2n+1}(q)$; $k = 4$ of plus-type $H^2$ for the three even-dimensional families), so that $W_0 = U^\perp$ has even dimension $2s \ge 6$. (In odd dimension $2n + 1$, taking $k = 2$ would leave an odd-dimensional orthogonal complement $W_0$, on which reciprocal eigenvalue pairing forces a $\pm 1$ eigenvalue and renders the avoiding set empty; thus $k = 3$ is the minimal parity-compatible fixed-space dimension.)

Define $S \subset \Omega(V)$ to be the set of all $g \in \Omega(V)$ such that:
1. the fixed-point subspace $\operatorname{Fix}(g) = \ker(g - I_V)$ is non-degenerate of the chosen isometry type $U$; and
2. $g|_{\operatorname{Fix}(g)^\perp}$ has **neither $+1$ nor $-1$** as an eigenvalue.

**Proposition 3.1 (Inverse-Closed Orthogonal Non-Covering).**
*In all four centerless families above, $S \subset \Omega(V)$ is normal and inverse-closed, and $h \notin S^2$.*

*Proof.* Conjugation and inversion preserve $\operatorname{Fix}(g)$, its isometry type, and avoidance of $\pm 1$ on $\operatorname{Fix}(g)^\perp$, so $S$ is normal and inverse-closed. Suppose $A, B \in S$ satisfy $A B^{-1} = h$. By definition of $S$, $-1$ is not an eigenvalue of $B$ on all of $V$ (on $\operatorname{Fix}(B)$ it acts as $+1 \neq -1$, and on $\operatorname{Fix}(B)^\perp$ it avoids $\pm 1$). Restricting $A + B$ to $\operatorname{Fix}(A)$ gives $(A + B)|_{\operatorname{Fix}(A)} = (I_V + B)|_{\operatorname{Fix}(A)}$, which is injective because $\ker(I_V + B) = 0$. Therefore
$$\operatorname{rank}(h + I_V) \;=\; \operatorname{rank}(A B^{-1} + I_V) \;=\; \operatorname{rank}(A + B) \;\ge\; \dim \operatorname{Fix}(A) \;=\; k \;>\; \dim L \;=\; \operatorname{rank}(h + I_V),$$
a contradiction. Hence $h \notin S^2$. $\square$

### 3.2 Finite-Dimensional Cayley-Transform Bound $b \ge 19/864$

**Lemma 3.2 (Cayley Avoidance Density in $O_{2r}^\epsilon(q)$).**
*Let $q$ be an odd prime power and let $E$ be a non-degenerate quadratic space over $\mathbb{F}_q$ of even dimension $2r \ge 6$ and type $\epsilon \in \{+, -\}$. The proportion $b$ of elements $g \in O(E)$ having neither $+1$ nor $-1$ as an eigenvalue satisfies*
$$b \;\ge\; \frac{19}{864}, \tag{3.3}$$
*and every element counted by this Cayley construction lies in $\mathrm{SO}(E)$.*

*Proof.* Let $B$ be the Gram matrix of the bilinear form on $E$. A linear operator $X \in \operatorname{End}(E)$ is skew-adjoint with respect to $B$ (i.e., $X^T B + B X = 0$) if and only if $Y = B X$ is alternating ($Y^T = -Y$). Since $B$ is invertible, the uniform distribution on skew-adjoint operators $X$ corresponds bijectively to the uniform distribution on $2r \times 2r$ alternating matrices $Y$ over $\mathbb{F}_q$, of which there are $q^{r(2r-1)}$.

1. **Nonsingularity probability ($\det X \neq 0$)**: For uniform alternating $Y$, the first row (excluding its zero diagonal entry) is nonzero with probability $1 - q^{-(2r-1)}$. Conditioning on a nonzero first row, pick the first column $j$ with $Y_{1j} \neq 0$ and use $\{e_1, e_j\}$ as a symplectic pair to perform alternating row/column elimination; the resulting $(2r - 2) \times (2r - 2)$ Schur complement equals the original lower-right alternating block shifted by a fixed alternating matrix determined solely by rows $1$ and $j$, and is therefore conditionally uniform among alternating $(2r - 2) \times (2r - 2)$ matrices. By induction,
   $$\Pr(\det X \neq 0) \;=\; \prod_{j=1}^r \bigl(1 - q^{-(2j-1)}\bigr) \;\ge\; 1 - \sum_{j=1}^\infty q^{-(2j-1)} \;=\; 1 - \frac{q}{q^2 - 1}. \tag{3.4}$$
2. **Probability that $-1$ is an eigenvalue of $X$**: If $X v = -v$ with $v \neq 0$, then $B(v, v) = -B(X v, v) = B(v, X v) = -B(v, v)$; since $q$ is odd, $B(v, v) = 0$, so $v$ is **isotropic**. For any fixed nonzero isotropic vector $v$, the linear functional $u \mapsto Y(v, u) = B(X v, u)$ kills $v$ (since $Y$ is alternating) and is uniformly distributed over the $q^{2r-1}$-element space of all linear functionals on $E$ vanishing on $v$. Thus $\Pr(X v = -v) = q^{-(2r-1)}$ for each isotropic line $\mathbb{F}_q v$.
   Let $N_{2r}^\epsilon$ denote the number of isotropic vectors in $E$ (including $0$). Appending a hyperbolic plane $H$ to any $d$-dimensional space $E_0$ solves $Q(w) + xy = 0$, yielding $N_{d+2} = q N_d + (q - 1) q^d$ ($x = 0$ gives $q N_d$ choices; $x \neq 0$ fixes $y = -Q(w)/x$ uniquely for each of $(q - 1) q^d$ pairs $(x, w)$). Starting from $N_0^+ = 1$ (plus-type) or $N_2^- = 1$ (anisotropic plane), induction gives $N_{2r}^\epsilon = q^{2r-1} + \epsilon(q - 1) q^{r-1}$. Dividing $N_{2r}^\epsilon - 1$ by $q - 1$ gives the number of isotropic lines, so by the union bound (requiring no independence assumption):
   $$\Pr\bigl(\det(I + X) = 0\bigr) \;\le\; \frac{N_{2r}^\epsilon - 1}{(q - 1) q^{2r-1}} \;=\; \frac{q^{2r-1} - 1 + \epsilon(q - 1) q^{r-1}}{(q - 1) q^{2r-1}} \;<\; \frac{1}{q - 1} + q^{-r}. \tag{3.5}$$
3. **Cayley map and normalization**: Combining (3.4) and (3.5) for $q \ge 3$ and $r \ge 3$ (worst case $q = 3, r = 3$),
   $$\Pr\bigl(\det(X) \neq 0 \text{ and } \det(I + X) \neq 0\bigr) \;\ge\; 1 - \frac{q}{q^2 - 1} - \frac{1}{q - 1} - q^{-r} \;\ge\; 1 - \frac{3}{8} - \frac{1}{2} - \frac{1}{27} \;=\; \frac{19}{216}.$$
   Whenever $X$ and $I + X$ are both invertible, the Cayley transform $g = (I - X)(I + X)^{-1}$ satisfies $g^T B g = B$ (since $(I + X^T) B (I - X) = B - X^T B X = (I - X^T) B (I + X)$), is **injective** (since $X = (I - g)(I + g)^{-1}$ recovers $X$), has $\det(g) = \det(I - X)/\det(I + X) = \det(I + X^T)/\det(I + X) = 1$, and satisfies $g + I = 2(I + X)^{-1}$ and $g - I = -2 X (I + X)^{-1}$, so both $g + I$ and $g - I$ are invertible. Finally, the standard orthogonal group order satisfies
   $$|O_{2r}^\epsilon(q)| \;=\; 2 q^{r(2r-1)} (1 - \epsilon q^{-r}) \prod_{j=1}^{r-1} (1 - q^{-2j}) \;<\; 2 q^{r(2r-1)} \cdot 2 \;=\; 4 q^{r(2r-1)}, \tag{3.6}$$
   whence $b \ge (19/216) \cdot q^{r(2r-1)} / (4 q^{r(2r-1)}) = 19/864$. $\square$

### 3.3 Four-Dimensional Dual-Spinor Hyperbolic Calibrator and Burnside/Witt-Extension Second Moment

Lemma 3.2 produces $\pm 1$-avoiding elements in $\mathrm{SO}(E)$ without yet controlling their spinor norm $\theta \in \mathbb{F}_q^\times / (\mathbb{F}_q^\times)^2$. A single $2$-dimensional anisotropic rotation (e.g., on $A = \mathbb{F}_{q^2}$ with $Q(x) = N(x)$, where $R_v R_1$ acts as multiplication by $v/\bar{v}$ of order $q + 1$ with spinor norm $N(v) \notin \square$, such as $\bigl(\begin{smallmatrix} 0 & 1 \\ 2 & 0 \end{smallmatrix}\bigr)$ over $\mathbb{F}_3$) has a fixed non-trivial spinor norm; taking a direct sum of two copies has trivial spinor norm, so a single fixed-spinor $2$-plane cannot simultaneously calibrate complements of unknown spinor norm. We replace it by a single $4$-dimensional plus-type hyperbolic block carrying **both** spinor classes.

**Lemma 3.3 (Four-Dimensional Dual-Spinor Hyperbolic Calibrator).**
*Let $P = D \oplus D^\vee \cong H^2$ be a $4$-dimensional plus-type orthogonal space over $\mathbb{F}_q$ ($q$ odd), realized with $D = \mathbb{F}_{q^2}$ as a totally isotropic $2$-space paired dually with $D^\vee$. For every $M \in \mathrm{GL}_2(\mathbb{F}_q)$, the block-diagonal isometry $\iota(M) = \operatorname{diag}(M, M^{-T}) \in \mathrm{SO}(P)$ satisfies*
$$\theta(\iota(M)) \;=\; \det(M) \bmod (\mathbb{F}_q^\times)^2. \tag{3.7}$$
*In particular, taking $M_1, M_2 \in \mathrm{GL}_2(\mathbb{F}_q)$ to be multiplication on $\mathbb{F}_{q^2}$ by a primitive root $\gamma \in \mathbb{F}_{q^2}^\times$ and by $\gamma^2$, both $\iota(M_1)$ and $\iota(M_2)$ avoid $\pm 1$ and carry opposite spinor norms (non-square $N(\gamma)$ and square $N(\gamma)^2$, respectively).*

*Proof.* The map $\iota : \mathrm{GL}_2(\mathbb{F}_q) \to \mathrm{SO}(P)$ is a group homomorphism, so $\theta \circ \iota : \mathrm{GL}_2(\mathbb{F}_q) \to \mathbb{F}_q^\times / (\mathbb{F}_q^\times)^2$ is a homomorphism into a group of order $2$. Every elementary unipotent transvection in $\mathrm{SL}_2(\mathbb{F}_q)$ has odd prime order $p = \operatorname{char}(\mathbb{F}_q)$ and therefore lies in $\ker(\theta \circ \iota)$; since elementary transvections generate $\mathrm{SL}_2(\mathbb{F}_q)$, $\theta \circ \iota$ factors through $\det : \mathrm{GL}_2(\mathbb{F}_q) \to \mathbb{F}_q^\times$. For a diagonal scaling $\operatorname{diag}(a, 1)$ ($a \in \mathbb{F}_q^\times$), $\iota(\operatorname{diag}(a, 1))$ acts trivially on the second hyperbolic plane and as $(e, f) \mapsto (ae, a^{-1}f)$ on the first hyperbolic plane $\langle e, f \rangle$ ($Q(x e + y f) = xy$). Direct calculation shows that the product of reflections $R_{e + f} R_{e + af}$ sends $e \mapsto a e$ and $f \mapsto a^{-1} f$ (or its inverse depending on convention), with $Q(e + f) = 1$ and $Q(e + a f) = a$; hence $\theta(\iota(\operatorname{diag}(a, 1))) = 1 \cdot a = a \bmod (\mathbb{F}_q^\times)^2$, proving (3.7).

For $M_1 = \text{mult}(\gamma)$ and $M_2 = \text{mult}(\gamma^2)$, we have $\det(M_1) = N_{\mathbb{F}_{q^2}/\mathbb{F}_q}(\gamma)$, which generates $\mathbb{F}_q^\times$ and is therefore non-square, whereas $\det(M_2) = N(\gamma)^2$ is square. The eigenvalues of $\iota(M_1)$ and $\iota(M_2)$ are $\gamma^{\pm 1}, \gamma^{\pm q}$ and $\gamma^{\pm 2}, \gamma^{\pm 2q}$, whose multiplicative orders are at least $(q^2 - 1)/2 \ge 4$ (since $q \ge 3$), so neither has $+1$ or $-1$ as an eigenvalue. $\square$

We now combine Lemmas 3.2 and 3.3 inside $W_0 = U^\perp$ (of even dimension $2s \ge 6$ and arbitrary type $\epsilon_0 \in \{+, -\}$) when $s \ge 5$, controlling the multiplicity of decompositions $W_0 = P \perp E$ via Burnside's lemma and Witt extension.

**Proposition 3.4 (Burnside/Witt-Extension Second-Moment Spinor Bound for $s \ge 5$).**
*Let $W_0$ be a non-degenerate quadratic space over $\mathbb{F}_q$ ($q$ odd) of even dimension $2s \ge 10$. Then the proportion $b_{W_0}$ of elements $g \in O(W_0)$ that avoid $\pm 1$ and lie in $\Omega(W_0)$ satisfies*
$$b_{W_0} \;\ge\; \frac{1}{q^{100}} \left( \frac{19}{864 \, |O_4^+(q)|} \right)^2. \tag{3.8}$$

*Proof.* Since $2s \ge 10$, $W_0$ contains a plus-type $4$-space $P \cong H^2$ whose orthogonal complement $E = P^\perp$ has even dimension $2r = 2s - 4 \ge 6$. Let $\mathcal{P}$ be the set of all plus-type $4$-subspaces of $W_0$; by Witt's theorem, $O(W_0)$ acts transitively on $\mathcal{P}$ with stabilizer $O(P) \times O(E)$, so $|\mathcal{P}| = |O(W_0)| / (|O_4^+(q)| |O(E)|)$.

For a uniformly random $g \in O(W_0)$, let $Y(g)$ be the number of $P \in \mathcal{P}$ stabilized by $g$, and let $X_{\mathrm{good}}(g)$ be the number of $P \in \mathcal{P}$ stabilized by $g$ such that:
- $g|_{P^\perp}$ avoids $\pm 1$ (and lies in $\mathrm{SO}(P^\perp)$); and
- $g|_P$ equals the calibrator $\iota(M_1)$ or $\iota(M_2)$ (in some fixed identification $P \cong H^2$) whose spinor norm matches $\theta(g|_{P^\perp})$.

Notice that whenever $X_{\mathrm{good}}(g) > 0$, we have $\det(g) = \det(g|_P)\det(g|_{P^\perp}) = 1$, $\theta(g) = \theta(g|_P)\theta(g|_{P^\perp}) = 1$ (so $g \in \Omega(W_0)$), and $g$ avoids $\pm 1$ on $W_0 = P \perp P^\perp$.

1. **First moment $\mathbb{E}[X_{\mathrm{good}}]$**: For each fixed $P \in \mathcal{P}$, conditioning on $g$ stabilizing $P$ makes $(g|_P, g|_{P^\perp})$ uniformly distributed on $O(P) \times O(E)$. For each of the at least $b |O(E)|$ elements $g|_{P^\perp} \in \mathrm{SO}(E)$ avoiding $\pm 1$ provided by Lemma 3.2, at least one choice of $g|_P \in \{\iota(M_1), \iota(M_2)\}$ matches its spinor norm by Lemma 3.3. Summing over all $P \in \mathcal{P}$ yields
   $$\mathbb{E}[X_{\mathrm{good}}] \;=\; |\mathcal{P}| \cdot \frac{|O(P)| |O(E)|}{|O(W_0)|} \cdot \Pr\bigl(\text{good at } P \mid g(P) = P\bigr) \;\ge\; \frac{b}{|O_4^+(q)|} \;\ge\; \frac{19}{864 \, |O_4^+(q)|}. \tag{3.9}$$
2. **Second moment $\mathbb{E}[X_{\mathrm{good}}^2] \le \mathbb{E}[Y^2]$ via Burnside and Witt extension for degenerate spans**: By Burnside's lemma applied to the diagonal action of $O(W_0)$ on $\mathcal{P} \times \mathcal{P}$,
   $$\mathbb{E}[X_{\mathrm{good}}^2] \;\le\; \mathbb{E}[Y^2] \;=\; \frac{1}{|O(W_0)|} \sum_{g \in O(W_0)} |\{ (P_1, P_2) \in \mathcal{P}^2 : g(P_1) = P_1,\; g(P_2) = P_2 \}| \;=\; \#\bigl(O(W_0) \backslash (\mathcal{P} \times \mathcal{P})\bigr).$$
   To bound the number of $O(W_0)$-orbits on $\mathcal{P} \times \mathcal{P}$, choose an ordered basis of each $4$-space to lift $(P_1, P_2)$ to an $8$-tuple of vectors $\mathbf{v} = (v_1, \dots, v_8) \in W_0^8$; forgetting bases is an $O(W_0)$-equivariant surjection onto $\mathcal{P} \times \mathcal{P}$ and cannot increase the number of orbits. To each $8$-tuple $\mathbf{v}$, associate two invariants:
   - its symmetric $8 \times 8$ Gram matrix $G(\mathbf{v}) = (B(v_i, v_j))_{1 \le i, j \le 8}$ (at most $q^{\binom{9}{2}} = q^{36}$ possibilities); and
   - its linear-relation kernel $K(\mathbf{v}) = \ker(f_{\mathbf{v}}) \subseteq \mathbb{F}_q^8$, where $f_{\mathbf{v}} : \mathbb{F}_q^8 \to U := \operatorname{span}(v_1, \dots, v_8) \le W_0$ sends $e_i \mapsto v_i$ (every subspace of $\mathbb{F}_q^8$ is the row space of an $8 \times 8$ matrix, giving at most $q^{64}$ possibilities).

   **Justification of Witt extension for possibly degenerate spans $U \le W_0$**: Suppose two $8$-tuples $\mathbf{v}^{(1)}, \mathbf{v}^{(2)} \in W_0^8$ share the same Gram matrix $G$ and the same relation kernel $K = \ker f_1 = \ker f_2$. Then $\varphi : U_1 \to U_2$ defined by $\varphi(f_1(c)) = f_2(c)$ ($c \in \mathbb{F}_q^8$) is a well-defined vector-space isomorphism preserving $B$ (hence $Q$, since $q$ is odd). Crucially, $U_1$ and $U_2$ may be **degenerate**, yet the ambient space $W_0$ is **non-degenerate**. Notice that $K \subseteq \ker G$ automatically, and $\operatorname{rad}(U_i) = f_i(\ker G)$, so $\varphi$ maps $\operatorname{rad}(U_1)$ isomorphically onto $\operatorname{rad}(U_2)$ (no assumption on how $\operatorname{rad}(U_i)$ intersects $\operatorname{rad}(W_0)$ is needed because $\operatorname{rad}(W_0) = 0$). Explicitly, split $U_1 = U_1^{\mathrm{nd}} \perp \operatorname{rad}(U_1)$ and set $U_2^{\mathrm{nd}} = \varphi(U_1^{\mathrm{nd}})$, so $U_2 = U_2^{\mathrm{nd}} \perp \operatorname{rad}(U_2)$. Since $W_0$ is non-degenerate, $(U_i^{\mathrm{nd}})^\perp$ is non-degenerate and contains the totally isotropic subspace $\operatorname{rad}(U_i)$; choosing dual isotropic bases inside $(U_i^{\mathrm{nd}})^\perp$ embeds $\operatorname{rad}(U_i)$ into an orthogonal direct sum of $\dim \operatorname{rad}(U_i)$ hyperbolic planes $H_i \le (U_i^{\mathrm{nd}})^\perp$, extending $\varphi$ to an isometry $\tilde{\varphi} : U_1^{\mathrm{nd}} \perp H_1 \xrightarrow{\sim} U_2^{\mathrm{nd}} \perp H_2$ between **non-degenerate** subspaces of $W_0$. By Witt cancellation on the non-degenerate complements $(U_i^{\mathrm{nd}} \perp H_i)^\perp$, $\tilde{\varphi}$ extends to an isometry in $O(W_0)$ mapping $\mathbf{v}^{(1)}$ to $\mathbf{v}^{(2)}$.

   Therefore the pair $(G(\mathbf{v}), K(\mathbf{v}))$ uniquely determines the full $O(W_0)$-orbit of $\mathbf{v}$, whence
   $$\mathbb{E}[X_{\mathrm{good}}^2] \;\le\; \mathbb{E}[Y^2] \;\le\; q^{36} \cdot q^{64} \;=\; q^{100}. \tag{3.10}$$
3. **Cauchy–Schwarz**: Since $X_{\mathrm{good}} \ge 0$, Cauchy–Schwarz gives
   $$b_{W_0} \;\ge\; \Pr(X_{\mathrm{good}} > 0) \;\ge\; \frac{(\mathbb{E}[X_{\mathrm{good}}])^2}{\mathbb{E}[X_{\mathrm{good}}^2]} \;\ge\; \frac{1}{q^{100}} \left( \frac{19}{864 \, |O_4^+(q)|} \right)^2,$$
   completing the proof (note that Witt extension is used solely in the full orthogonal group $O(W_0)$, never in $\mathrm{SO}$ or $\Omega$). $\square$

### 3.4 Small Codimensions $3 \le s \le 4$, Unified Explicit Bound $c_\Omega(q)$, and Projective Limitations

**Lemma 3.5 (Existence of $\pm 1$-Avoiding Elements in $\Omega(W_0)$ for $3 \le s \le 4$).**
*Let $W_0$ be a non-degenerate quadratic space over $\mathbb{F}_q$ ($q$ odd) of even dimension $2s$ with $s \in \{3, 4\}$. Then $\Omega(W_0)$ contains at least one element avoiding $\pm 1$, and consequently*
$$b_{W_0} \;\ge\; \frac{1}{|O(W_0)|} \;>\; \frac{1}{4 q^{28}}. \tag{3.11}$$

*Proof.*
- **Plus-type ($W_0 \cong H^s$)**: Identify $W_0 = \mathbb{F}_{q^s} \oplus (\mathbb{F}_{q^s})^\vee$ with the canonical hyperbolic pairing, let $\alpha \in \mathbb{F}_{q^s}^\times$ be a primitive root, and let $g_0 = \operatorname{diag}(\text{mult}(\alpha), \text{mult}(\alpha)^{-T}) \in \mathrm{SO}(W_0)$. Set $g = g_0^2 \in \Omega(W_0)$ (squaring kills both determinant and spinor norm). Its eigenvalues are $\alpha^{\pm 2 q^i}$, each of multiplicative order $(q^s - 1)/2 \ge (3^3 - 1)/2 = 13 > 2$, so $g$ avoids $\pm 1$.
- **Minus-type ($W_0 \cong H^{s-1} \perp A$)**: Consider the field extension $E = \mathbb{F}_{q^{2s}} / K = \mathbb{F}_{q^s} / \mathbb{F}_q$ with the quadratic form
  $$Q(x) \;=\; \operatorname{Tr}_{K / \mathbb{F}_q}\bigl(N_{E / K}(x)\bigr) \;=\; \operatorname{Tr}_{K / \mathbb{F}_q}\bigl(x^{q^s + 1}\bigr) \qquad (x \in \mathbb{F}_{q^{2s}}). \tag{3.12}$$
  Its associated bilinear form $B(x, y) = \operatorname{Tr}_{K / \mathbb{F}_q}(x y^{q^s} + x^{q^s} y)$ is non-degenerate because both the Hermitian pairing $(x, y) \mapsto x y^{q^s} + x^{q^s} y$ (with $q$ odd) and the outer separable trace pairing $\operatorname{Tr}_{K/\mathbb{F}_q} : K \times K \to \mathbb{F}_q$ are non-degenerate (this does not require $\operatorname{Tr}_{K/\mathbb{F}_q}(1) \neq 0$). To verify the isometry type, count zero vectors $Q(x) = 0$: the element $x = 0$ gives $1$ vector, and every nonzero $y \in K$ with $\operatorname{Tr}_{K/\mathbb{F}_q}(y) = 0$ (there are $q^{s-1} - 1$ such elements) has exactly $q^s + 1$ preimages under $N_{E/K} : E^\times \to K^\times$. Thus the number of isotropic vectors (including $0$) is
  $$1 + (q^{s-1} - 1)(q^s + 1) \;=\; q^{2s - 1} - (q - 1) q^{s - 1} \;=\; N_{2s}^-,$$
  proving $(E, Q)$ has minus-type. Now let $\beta \in E^\times$ be a generator of the norm-$1$ torus $\ker(N_{E/K})$ (order $q^s + 1$), so multiplication by $\beta$ preserves $N_{E/K}$ and hence lies in $O(E, Q)$ (in fact $\mathrm{SO}(E, Q)$). Put $g = \text{mult}(\beta^2) \in \Omega(W_0)$. Its eigenvalues are $\beta^{2 q^i}$ of order $(q^s + 1)/2 \ge (3^3 + 1)/2 = 14 > 2$, so $g$ avoids $\pm 1$.

Finally, by (3.6) with $s \le 4$, $|O(W_0)| < 4 q^{s(2s-1)} \le 4 q^{28}$, giving (3.11). $\square$

**Theorem 3.6 (Uniform Finite-Dimensional Explicit Bound Across All Four Centerless Orthogonal Families).**
*For every odd prime power $q$, set*
$$b_W(q) \;:=\; \min\left\{ \frac{1}{4 q^{28}},\; \frac{1}{q^{100}}\left(\frac{19}{864 \, |O_4^+(q)|}\right)^2 \right\}, \qquad c_\Omega(q) \;:=\; \frac{b_W(q)}{4 q^6} \;>\; 0, \tag{3.13}$$
*where $|O_4^+(q)| = 2 q^2 (q^2 - 1)^2$. Then for every group $\Omega(V)$ in the four centerless families of Section 3.1 (at every specified dimension $n$), the inverse-closed normal subset $S \subset \Omega(V)$ of Proposition 3.1 satisfies $h \notin S^2$ and*
$$\frac{|S|}{|\Omega(V)|} \;\ge\; c_\Omega(q) \;>\; 0. \tag{3.14}$$

*Proof.* Every $g \in S$ determines its fixed-point space $U = \operatorname{Fix}(g)$ uniquely (so there is no overcounting across subspaces). By Witt's theorem, $O(V)$ acts transitively on subspaces of the fixed isometry type $U$ with stabilizer $O(U) \times O(W_0)$, giving $|O(V)| / (|O(U)| |O(W_0)|)$ such subspaces. For each such $U$, every element $g_0 \in \Omega(W_0)$ avoiding $\pm 1$ extends uniquely to $I_U \perp g_0 \in S$ (since $I_U \perp g_0$ has determinant $1$ and spinor norm $1$). By Proposition 3.4 ($s \ge 5$) and Lemma 3.5 ($s \in \{3, 4\}$), there are at least $b_W(q) |O(W_0)|$ such choices of $g_0$ per subspace $U$. Hence
$$\frac{|S|}{|\Omega(V)|} \;\ge\; \frac{|S|}{|O(V)|} \;\ge\; \frac{b_W(q)}{|O(U)|}.$$
Since $|O_3(q)| = 2 q (q^2 - 1) < 4 q^6$ and $|O_4^+(q)| = 2 q^2 (q^2 - 1)^2 < 4 q^6$, we have $|O(U)| < 4 q^6$ in all four families, yielding (3.14). (As stressed in Section 1.3, $c_\Omega(q)$ is a threshold-free provable rational constant, not a numerical estimate of the true density of $S$.) $\square$

**Remark 3.7 (Projective Limitations for Central Families and Characteristic $2$).**
An eigenspace for an eigenvalue $\lambda$ with $\lambda^2 \neq 1$ is totally isotropic and hence has dimension at most $\frac{1}{2} \dim V$, so a large non-degenerate fixed-space rank obstruction must use $\pm 1$. In odd-characteristic $\mathrm{Sp}_{2n}(q)$ and in $\Omega_{2n}^\epsilon(q)$ when $q^n \equiv \epsilon \pmod 4$, the center contains $-I_V$; replacing $h$ by the second projective lift $-h$ swaps the large $(-1)$-eigenspace of $h$ with a large $(+1)$-eigenspace, defeating the single-lift rank barrier. In characteristic $2$, $+1$ and $-1$ coincide. These are structural boundaries of the present rank-obstruction method, not impossibility proofs for those families.

---

## 4. Binary Linear Groups $\mathrm{GL}_n(2)$: Derangement Covering, Exact Extremal Densities, and the Bound $\alpha(\mathrm{GL}_n(2)) \ge 5/24696$

### 4.1 Derangement Covering $D_n^2 = \mathrm{GL}_n(2)$ for All $n \ge 3$

Let $G_n = \mathrm{GL}_n(2)$ act naturally on $\mathbb{F}_2^n \setminus \{0\}$, and let $D_n = \{ g \in G_n : \det(g - I_n) \neq 0 \}$ be the normal, inverse-closed subset of derangements (matrices with no eigenvalue $1$). Because $D_n$ is a natural large inverse-closed normal subset of density $\sim \prod_{j \ge 1}(1 - 2^{-j}) \approx 0.2888$, it is natural to ask whether $D_n^2$ can omit a transvection or any other element. The answer is negative for every $n \ge 3$:

1. **Elementary self-contained transvection induction (all $n \ge 3$)**: Encode an $n \times n$ binary matrix by its $n$ row bitmasks $(r_0, \dots, r_{n-1})$ where bit $j$ of $r_i$ is entry $(i, j)$ (so $I_n$ has rows $1, 2, 4, \dots, 2^{n-1}$, and the elementary transvection $I_n + E_{01}$ has row $0$ equal to $3 = 1 \oplus 2$). Direct binary matrix multiplication verifies:
   - $n = 3$: $A = (7, 5, 1)$, $B = (4, 1, 6)$ satisfy $A, B, A \oplus I_3, B \oplus I_3 \in \mathrm{GL}_3(2)$ and $A B = I_3 + E_{01}$;
   - $n = 4$: $A = (9, 7, 13, 6)$, $B = (10, 15, 7, 9)$ satisfy $A, B, A \oplus I_4, B \oplus I_4 \in \mathrm{GL}_4(2)$ and $A B = I_4 + E_{01}$;
   - $2 \times 2$ induction block: $C = (2, 3)$ and $C^{-1} = (3, 1)$ both lie in $D_2$ and satisfy $C C^{-1} = I_2$.
   Appending direct-sum blocks $C$ to $A$ and $C^{-1}$ to $B$ inductively produces $A_n, B_n \in D_n$ with $A_n B_n = I_n + E_{01}$ for every $n \ge 3$, covering the entire transvection class by conjugacy.
2. **Full covering $D_n^2 = \mathrm{GL}_n(2)$ (all $n \ge 3$) via Nielsen's theorem and small-rank census**: While Larsen–Shalev–Tiep (*Forum Math. Sigma*, Thm. A) already covers sufficiently large $n$, **K. Nielsen** (`arXiv:2606.17885v2`, Thm. 1.4) directly proves that over $\mathbb{F}_2$ for every $n \ge 4$, the product of two invertible $(m, n - m)$-cyclic conjugacy classes contains all non-scalar elements. For every **$n \ge 5$**, choose irreducible binary polynomials of distinct degrees $2$ and $n - 2$ (necessarily coprime, hence their companion direct sum is $(2, n - 2)$-cyclic and lies in $D_n$); squaring this single conjugacy class covers every non-identity element of $\mathrm{GL}_n(2)$, and $1 = g g^{-1} \in D_n^2$. (At $n = 4$, two degree-$2$ blocks cannot be coprime over $\mathbb{F}_2$, since there is only one irreducible quadratic $X^2 + X + 1$.) For $n = 3, 4$ (and independently $n = 5$), summing the exact class-multiplication tensors of Section 4.2 over all pairs $(i, j) \in D_n \times D_n$ gives strictly positive minimum representation counts across every target $h \in \mathrm{GL}_n(2)$:
   $$\min_{h \in \mathrm{GL}_n(2)} \#\{(a, b) \in D_n^2 : ab = h\} \;=\; \begin{cases} 12 & (n = 3), \\ 1568 & (n = 4), \\ 807168 & (n = 5). \end{cases} \tag{4.1}$$
   Thus $D_n^2 = \mathrm{GL}_n(2)$ holds for **every** $n \ge 3$ (the large-$n$ result is a direct corollary of Nielsen's theorem, not an original theorem of this work).

### 4.2 Exact Class-Multiplication Tensors and Extremal Densities $\alpha(\mathrm{GL}_n(2))$ for $n = 3, 4, 5, 6$

For a finite group $G$ with conjugacy classes $C_0 = \{1\}, C_1, \dots, C_{k-1}$ and fixed target representative $h \in C_h$, define the **per-element class-multiplication tensor**
$$T_{h, i, j} \;:=\; \#\bigl\{ a \in C_i : a^{-1} h \in C_j \bigr\} \;=\; \#\bigl\{ (a, b) \in C_i \times C_j : a b = h \bigr\}. \tag{4.2}$$
Because class sums lie in the center of $\mathbb{C}[G]$, $T_{h, i, j} = T_{h, j, i}$, $\sum_{j=0}^{k-1} T_{h, i, j} = |C_i|$, and $\sum_{h=0}^{k-1} |C_h| T_{h, i, j} = |C_i| |C_j|$. Fix a non-identity target $h \neq 0$. A normal subset $S = \bigcup_{i \in I} C_i$ avoids $h$ in $S^2$ if and only if $T_{h, i, j} = 0$ for all $i, j \in I$. Equivalently, deleting every vertex $i$ with a self-loop ($T_{h, i, i} > 0$) and placing an edge $\{i, j\}$ whenever $T_{h, i, j} > 0$ produces a weighted graph $\Gamma_h$ with vertex weights $w_i = |C_i|$; normal subsets avoiding $h$ in $S^2$ correspond bijectively to **independent sets** of $\Gamma_h$ (without imposing inverse closure). Exact branch-and-bound / recursive minimum-vertex independent-set search computes both a rigorous upper bound and an explicit attaining witness for **every** non-identity target $h \in \{1, \dots, k - 1\}$, and maximizing over $h$ determines $\alpha(G)$ exactly.

#### Exact Extremal Results for $\mathrm{GL}_3(2)$, $\mathrm{GL}_4(2)$, $\mathrm{GL}_5(2)$, and $\mathrm{GL}_6(2)$

| Group $G$ | Order $|G|$ | Classes $k$ | Max Weight $W_{\max}$ | Exact $\alpha(G) = W_{\max}/|G|$ | Approx. ($6$ d.p.) | Optimal Target(s) and Attaining Witness (0-indexed) |
|---|---|---|---|---|---|---|
| $\mathrm{GL}_3(2)$ | $168$ | $6$ | $25$ | **`25/168`** | `0.148810` | Matrix order: target `3`, witnesses `{0, 4}` and `{0, 5}` (mutually inverse classes of size $24$ plus $\{1\}$: $1 + 24 = 25$) |
| $\mathrm{GL}_4(2)$ | $20,160$ | $14$ | $1,457$ | **`1457/20160`** | `0.072272` | Matrix order: target `13`, witness `{0, 6, 11}` |
| $\mathrm{GL}_5(2)$ | $9,999,360$ | $27$ | $52,856$ | **`6607/1249920`** | `0.005286` | All $8$ derangement classes (matrix `18..25` / ATLAS `19..26`, total size $2,887,680$ as targets); shared witness matrix `{0, 1, 5, 17, 26}` = ATLAS `{0, 1, 2, 3, 5}` ($1 + 6510 + 26040 + 19840 + 465 = 52856$) |
| $\mathrm{GL}_6(2)$ | $20,158,709,760$ | $60$ | $331,518,465$ | **`7367077/447971328`** | `0.016445` | ATLAS order: **unique** optimal target `1` (transvection class `2A`, size $1953$); witness `{0, 4, 19, 20, 26}` ($1 + 111104 + 5713920 + 5713920 + 319979520 = 331518465$) |

Notably, $\alpha(\mathrm{GL}_n(2))$ is **not monotone decreasing**: it drops from $n = 3$ through $n = 5$, and then jumps **upward by more than a factor of $3$** at $n = 6$—precisely the first dimension admitting the reciprocal-cubic two-block transvection obstruction of Section 4.3! (For completeness, $\mathrm{GL}_2(2) \cong S_3$ has $\alpha(\mathrm{GL}_2(2)) = 1/2$, attained by $A_3$, since any subset of size $> |G|/2$ squares to $G$.)

#### Complete $\mathrm{GL}_5(2)$ Target Spectrum and Ordering Identification

In matrix canonical order (identity first, then remaining classes sorted by minimal packed bitmask $\sum_{i=0}^{n-1} r_i 2^{ni}$), the exact maximum-weight independent-set optimum across all $26$ non-identity targets $h = 1, \dots, 26$ of $\mathrm{GL}_5(2)$ is
$$(1,\; 466,\; 466,\; 466,\; 1,\; 466,\; 466,\; 466,\; 466,\; 6976,\; 6976,\; 6976,\; 6976,\; 6976,\; 6976,\; 466,\; 1,\; \underbrace{52856,\; \dots,\; 52856}_{8\text{ derangement targets}},\; 1). \tag{4.3}$$
A tensor-preserving permutation mapping matrix class index $i \in \{0, \dots, 26\}$ to ATLAS/CTblLib class index is
$$(0, 2, 9, 7, 6, 5, 10, 8, 13, 14, 17, 18, 11, 12, 15, 16, 4, 3, 19, 20, 21, 22, 23, 25, 24, 26, 1) \tag{4.4}$$
(unique up to Galois automorphisms of the character table). Notice carefully that the $8$ derangement classes of total size $2,887,680$ are the **omitted targets** at $n = 5$, whereas the attaining **source** set has weight $52,856$.

#### Two Independent Exact Reconstruction Methods

1. **Direct bit-matrix enumeration ($n = 3, 4, 5$)**: Enumerate $\mathrm{GL}_n(2)$ via packed row bitmasks and conjugacy orbits (for $n = 3, 4$ inside the standalone verifier directly; for $n = 5$, all $9,999,360$ elements per target slice), accumulating $( \operatorname{class}(z^{-1}), \operatorname{class}(z h) )$ across all $z \in G$, and verifying symmetry, row marginals, weighted mass, and identity slice.
2. **Exact splitting-prime Frobenius reconstruction from CTblLib 1.3.4 ($n = 5, 6$)**: By Frobenius's formula,
   $$T_{h, i, j} \;=\; \frac{|C_i| \, |C_j|}{|G|} \sum_{\chi \in \operatorname{Irr}(G)} \frac{\chi(C_i) \, \chi(C_j) \, \overline{\chi(C_h)}}{\chi(1)}. \tag{4.5}$$
   We take as public input the ordinary character tables `L5(2)` and `L6(2)` from GAP CTblLib 1.3.4 (`gap-character-tables_1.3.4-1_all.deb`, unpacked file `ctoline5.tbl`, SHA-256 `d8645054fc7b255254be683c8a50dcc88d73a7b1bcbb9f6db2aca4b7dc604009`), parsing strictly numerical cyclotomic entries and `GALOIS` references without running GAP or re-deriving Green polynomials. Let $L$ be the least common multiple of all root-of-unity orders appearing in the table, and select a prime $p > |G|$ with $p \equiv 1 \pmod L$ (verified prime by exact trial division). Choosing a primitive $L$-th root of unity $\zeta \in \mathbb{F}_p^\times$ embeds the cyclotomic field into $\mathbb{F}_p$ consistently (complex conjugation sends $\zeta \mapsto \zeta^{-1}$ **prior** to evaluation). We verify both $\sum_\chi \chi(1)^2 = |G|$ and full row orthogonality $\sum_c |C_c| \chi_i(c) \overline{\chi_j(c)} \equiv |G| \delta_{ij} \pmod p$. Because every true integer coefficient satisfies $0 \le T_{h, i, j} \le \min(|C_i|, |C_j|) < |G| < p$, reducing (4.5) modulo $p$ recovers every integer $T_{h, i, j}$ **losslessly and uniquely** (never guessing zero from a residue).
   - For $\mathrm{GL}_5(2)$, splitting prime $p = 10,005,871$ reproduces all $27^3 = 19,683$ exact integers with **zero discrepancy** against bit-matrix enumeration under the permutation (4.4), and verifies the complete $26$-target spectrum (4.3) and minimum derangement coverage $807,168$.
   - For $\mathrm{GL}_6(2)$, two independent splitting primes $p_1 = 20,158,885,531$ and $p_2 = 20,159,373,781$ yield byte-identical $60^3 = 216,000$-entry tensors (target-major, source row-major, little-endian `uint32` SHA-256 `1884edcaa1bbe6cdfae04c7cdc8367c1d0364e31d6bcdbcc5f57fab2fda5aee8`), confirming row marginals, unique optimal target `1` (`2A`, size $1953$), witness `(0, 4, 19, 20, 26)`, and $\alpha(\mathrm{GL}_6(2)) = 7367077/447971328$.

### 4.3 Six-Line First-Moment Lower Bound $\alpha(\mathrm{GL}_n(2)) \ge 5/24696$ ($n \ge 6$) and Open Variants

We now prove that $\alpha(\mathrm{GL}_n(2))$ does not decay to zero as $n \to \infty$, without relying on any extrapolation from finite ranks. As attributed in Section 1.2, the polynomial-rank Lipschitz lemma and repeated reciprocal companion-block idea are due to Sheinfeld (`arXiv:2609.22004v1`, §§2.5, 6); the increment proved here is fixing only two companion blocks while letting the avoiding complement $W \in \mathrm{GL}_{n-6}(2)$ vary freely and bounding its avoidance density unconditionally across **all** $n \ge 6$ by a six-line first-moment argument.

Consider the pair of mutually reciprocal irreducible cubic polynomials over $\mathbb{F}_2$:
$$p(X) \;=\; X^3 + X + 1, \qquad p^\vee(X) \;=\; X^3 + X^2 + 1. \tag{4.6}$$
Neither polynomial has a root in $\mathbb{F}_2$, so both are irreducible of degree $3$ and distinct ($p \neq p^\vee$). Let $C \in \mathrm{GL}_3(2)$ be the companion matrix of $p(X)$. For every $n \ge 6$, define $S_n \subset \mathrm{GL}_n(2)$ to be the set of all matrices whose rational canonical form (primary decomposition) is
$$C \oplus C \oplus W, \qquad W \in \mathrm{GL}_{n - 6}(2), \quad W \text{ has neither } p \text{ nor } p^\vee \text{ as a primary factor}. \tag{4.7}$$
Because inversion replaces the $p$-primary component by a $p^\vee$-primary component, $S_n$ is **normal** but **not inverse-closed**.

**Theorem 4.1 (Uniform All-$n \ge 6$ Binary Linear Non-Covering Lower Bound).**
*For every integer $n \ge 6$, the normal subset $S_n \subset \mathrm{GL}_n(2)$ defined by (4.7) omits the entire transvection class from $S_n^2$ and satisfies*
$$\alpha(\mathrm{GL}_n(2)) \;\ge\; \frac{|S_n|}{|\mathrm{GL}_n(2)|} \;\ge\; \frac{5}{24696}. \tag{4.8}$$
*Consequently, $\liminf_{n \to \infty} \alpha(\mathrm{GL}_n(2)) \ge 5/24696 > 0$.*

*Proof.*
1. **Transvection exclusion (Sheinfeld's polynomial-rank Lipschitz lemma)**: For any matrices $A, D \in M_n(\mathbb{F}_2)$ (not assumed to commute) and any polynomial $p(X) = \sum_{r=0}^d c_r X^r$ of degree $d$, telescoping each power $A^r - D^r = \sum_{j=0}^{r-1} A^{r-1-j}(A - D) D^j$ and grouping by the rightmost factor $D^j$ yields
   $$p(A) - p(D) \;=\; \sum_{j=0}^{d-1} f_j(A)(A - D) D^j \quad \implies \quad \operatorname{rank}\bigl(p(A) - p(D)\bigr) \;\le\; d \, \operatorname{rank}(A - D). \tag{4.9}$$
   Suppose $A, B \in S_n$ satisfy $A B = t$ for a transvection $t$ ($\operatorname{rank}(t - I_n) = 1$). Put $D = B^{-1}$. Then $\operatorname{rank}(A - D) = \operatorname{rank}((t - I_n) D) = 1$, so (4.9) with $d = \deg p = 3$ gives $\operatorname{rank}(p(A) - p(D)) \le 3$. On the other hand, $A \in S_n$ contains $C \oplus C$, so $\dim \ker p(A) = 6$; meanwhile, $B \in S_n$ has no $p^\vee$-primary component, so $D = B^{-1}$ has no $p$-primary component and $p(D)$ is invertible on $\mathbb{F}_2^n$. Restricting $p(A) - p(D)$ to $\ker p(A)$ therefore coincides with $-p(D)|_{\ker p(A)}$, which is injective of rank $6$, contradicting $\operatorname{rank}(p(A) - p(D)) \le 3$. Thus $S_n^2$ contains no transvection.
2. **Exact density factorization**: In the rational canonical form (4.7), the $p$-primary subspace $V_p = \ker p(g) \cong \mathbb{F}_8^2$ and the complementary $(p, p^\vee)$-avoiding subspace $V' = \operatorname{im} p(g)$ are uniquely canonically determined by $g$ with no cross-homomorphisms between them. The centralizer of $C \oplus C$ in $\mathrm{GL}_6(2)$ is $\operatorname{Aut}_{\mathbb{F}_2[X]}(\mathbb{F}_8^2) = \mathrm{GL}_2(8)$, whose order is
   $$|\mathrm{GL}_2(8)| \;=\; (8^2 - 1)(8^2 - 8) \;=\; 63 \cdot 56 \;=\; 3528.$$
   Counting choices of the pair $(V_p, V')$ and the conjugacy class of $C \oplus C$ on $V_p$ gives the exact ratio
   $$\frac{|S_n|}{|\mathrm{GL}_n(2)|} \;=\; \frac{\Pr\bigl(W \in \mathrm{GL}_m(2) \text{ has neither } p \text{ nor } p^\vee \text{ as a primary factor}\bigr)}{3528}, \qquad m := n - 6. \tag{4.10}$$
3. **Six-line first-moment avoidance bound ($\ge 5/7$ for every $m \ge 0$)**: If $m < 3$, no matrix in $\mathrm{GL}_m(2)$ can have a degree-$3$ primary factor, so the avoidance probability is $1 \ge 5/7$. Assume $m \ge 3$, let $W \in \mathrm{GL}_m(2)$ be uniformly random, and let $N_p(W)$ count all injective linear maps $f : \mathbb{F}_2^3 \hookrightarrow \mathbb{F}_2^m$ intertwining $C$ and $W$ (i.e., $W f = f C$). Because $\mathrm{GL}_m(2)$ acts transitively on the set $\operatorname{Inj}(\mathbb{F}_2^3, \mathbb{F}_2^m)$ of all linear embeddings, for each fixed $f \in \operatorname{Inj}(\mathbb{F}_2^3, \mathbb{F}_2^m)$ the random image $W f$ is uniformly distributed over $\operatorname{Inj}(\mathbb{F}_2^3, \mathbb{F}_2^m)$, so $\Pr(W f = f C) = 1 / |\operatorname{Inj}(\mathbb{F}_2^3, \mathbb{F}_2^m)|$. Summing over all $f$ (linearity of expectation, requiring no independence) yields
   $$\mathbb{E}[N_p(W)] \;=\; 1. \tag{4.11}$$
   Whenever $W$ has a nontrivial $p$-primary component, it contains at least one simple $\mathbb{F}_2[X]/(p)$-submodule (isomorphic to $\mathbb{F}_8$); precomposing a single embedding with $\operatorname{Aut}_{\mathbb{F}_2[X]}(\mathbb{F}_8) = \mathbb{F}_8^\times$ produces at least $7$ distinct embeddings $f$ with $W f = f C$, so $N_p(W) \ge 7$. By Markov's inequality, $\Pr(W \text{ has a } p\text{-factor}) = \Pr(N_p(W) \ge 7) \le 1/7$. By identical reasoning, $\Pr(W \text{ has a } p^\vee\text{-factor}) \le 1/7$. Hence by the union bound,
   $$\Pr\bigl(W \text{ avoids both } p \text{ and } p^\vee\bigr) \;\ge\; 1 - \frac{1}{7} - \frac{1}{7} \;=\; \frac{5}{7}. \tag{4.12}$$
   (Note that at $m = 3$, the two classes of $p$ and $p^\vee$ in $\mathrm{GL}_3(2)$ each have size $24$ and are disjoint, leaving $168 - 48 = 120$ avoiding matrices, so $120/168 = 5/7$ is **exact** at $m = 3$.) Substituting (4.12) into (4.10) gives $|S_n|/|\mathrm{GL}_n(2)| \ge (5/7)/3528 = 5/24696$ for every $n \ge 6$. $\square$

**Remark 4.2 (Asymptotic Density of $S_n$, Logical Framing of Larsen's Question, and Open Variants).**
1. By the $\mathrm{GL}_m(2)$ cycle index (Fulman `arXiv:math/9712239`), the exact generating function for avoiding both degree-$3$ irreducibles $p, p^\vee$ is $(1 - u)^{-1} \prod_{j \ge 1}(1 - u^3 / 8^j)^2$, so the specific family $S_n$ satisfies $\lim_{n \to \infty} |S_n|/|\mathrm{GL}_n(2)| = \frac{1}{3528} \prod_{j \ge 1}(1 - 8^{-j})^2$. This is the limit of the constructed family $S_n$, **not** a proof that $\lim_{n \to \infty} \alpha(\mathrm{GL}_n(2))$ itself exists.
2. Theorem 4.1 answers the specialization of Larsen's ICM 2022 Section 4 question to **non-inverse-closed** normal subsets in $\mathrm{GL}_n(2)$: $\alpha(\mathrm{GL}_n(2))$ does **not** tend to $0$ as $n \to \infty$. We neither invent a formally named "zero-limit conjecture" in the literature nor claim this as a first counterexample to Larsen's general problem.
3. Because inversion exchanges $p$ and $p^\vee$, $S_n$ is not inverse-closed; determining whether $\liminf_{n \to \infty} \alpha_{\mathrm{inv}}(\mathrm{GL}_n(2)) > 0$ for **inverse-closed** normal subsets $S = S^{-1}$ in $\mathrm{GL}_n(2)$ remains an open problem.

---

## 5. Comprehensive Literature Comparison

The following table aligns every primary source consulted against its exact technical scope and relationship to Sections 2–4 (distinct versions of the same preprint are not double-counted):

| Primary Source & Verified Location | Exact Scope and Established Result | Relationship to This Monograph |
|---|---|---|
| **Larsen**, ICM 2022 (§4, pp. 1629–1630) | Formulates the question of whether $S^2 \cup \{1\} = G$ for every sufficiently dense normal subset $S$ of a finite simple group $G$ (without forcing inverse closure) | Problem source. Sections 2–3 give inverse-closed negative bounds for $\mathrm{PSU}_n(q)$ ($q+1 \nmid n$) and centerless odd-$q$ $\Omega$; Section 4 treats non-inverse-closed $\alpha(\mathrm{GL}_n(2))$ while leaving inverse-closed $\alpha_{\mathrm{inv}}(\mathrm{GL}_n(2))$ open |
| **Larsen–Shalev–Tiep**, *Products of normal subsets* (Thm. A, Thm. 5.3) | Distinguishes $ST$ from $S^2$; Thm. 5.3 constructs two *distinct* positive-density sets (via fixed-space dimensions $8$ and $10$, including over $\mathbb{F}_2$) omitting transvections | Two-set precedent; does not directly yield single-subset $S^2$ non-covering bounds |
| **Larsen–Shalev–Tiep**, *Products of derangements in simple permutation groups* (Thm. A) | In every sufficiently large simple transitive permutation group, $D^2 = G$ | Implies $D_n^2 = \mathrm{GL}_n(2)$ for sufficiently large $n$ (§4.1); does not control arbitrary normal subsets |
| **Sheinfeld**, `arXiv:2609.22004v1` (§§2.5, 5–8; Lem. 6.1, Thm. 6.2, Thm. 8.2, Rem. 8.3) | Polynomial-rank Lipschitz bound, repeated reciprocal companion blocks, centralizer order (§2.5), $SS^{-1}$ results (§5), and inverse-closed density $1/960$ in $\mathrm{SL}_n(5)$ (odd $n \ge 5$; extended to $q \ge 3, \gcd(n, q-1) = 1$) | Direct Tier-2 mechanism for Section 4.3. Our increment is fixing two cubic blocks over $\mathbb{F}_2$ with a free avoiding complement and six-line first-moment bound $5/24696$ for all $n \ge 6$ |
| **Nielsen**, `arXiv:2606.17885v2` (Thm. 1.4) | Product of two $(m, n - m)$-cyclic classes covers all compatible-determinant non-scalars ($n \ge 4$, $n \ge 5$ over $\mathbb{F}_3$) | Directly implies $D_n^2 = \mathrm{GL}_n(2)$ for all $n \ge 5$ via $(2, n - 2)$-cyclic derangements (§4.1) |
| **Fulman**, `arXiv:math/9712239` (Thms. 10, 18) & **Fulman–Neumann–Praeger**, *AMS Memoir* 176(830) | Classical-group cycle indices, unitary and linear local primary factors, matrix generating-function framework | Classical Tier-1 inputs for Sections 2.2 and 4.3; not original here |
| **Britnell**, *J. Group Theory* **9** (2006), 547–569 | Special unitary cycle index incorporating the discrete Fourier transform over determinant characters | Direct Tier-1 precedent for the determinant Fourier structure of Section 2.3 |
| **Fulman–Garzoni–Guralnick**, `arXiv:2403.17291` (Thms. 2.4, 2.6, §5, Appendix) | $\mathrm{SU}_n(q)$ determinant cosets, unit-norm scalar rotation, and eigenvalue-avoidance limits; $q = 2, t = 1$ matches $F_2(1)$ and Appendix specializes to $b_m$ | Direct Tier-1 counting precedent for Section 2.3. Our increment is the finite-dimensional uniform bound $s_n \ge 1/99$ for all $n \ge 2, 3 \nmid n$ and exact $s_2 \dots s_{20}$ with corrected $D_0 = 3$ domination |
| **Fulman–Guralnick**, `subspace04_13_2015v2.pdf` (Thm. 9.24(1)) | Asymptotic proportion $\ge 0.348$ of regular semisimple elements without $\mathbb{F}_q$-eigenvalues in odd-$q$ $\Omega_{2n}^\pm(q)$ as $n \to \infty$ | Direct Tier-1 asymptotic precedent for Section 3 (giving qualitative large-rank density). Our increment is the threshold-free finite-dimensional rational bound $c_\Omega(q)$ via Cayley + 4D calibrator + Burnside/Witt |
| **Neumann–Praeger**, *J. London Math. Soc.* **58** (1998), 564–586 | Foundational enumeration of derangements and eigenvalue-free elements in classical groups | Classical Tier-1 counting background |
| **Burness–Fusari**, `arXiv:2409.01043` (Thm. E, Rem. 1.8, Rem. 3.17, Lem. 3.18) | Derangement and covering bounds noting the point-stabilizer $P_1$ exception and small-/large-rank derangement precedents | Tier-1 precedent clarifying $P_1$ exclusions and small-rank derangement coverage |
| **Larsen–Tiep**, `arXiv:2403.09046` & `arXiv:2403.09047v2` (*Character estimates for finite classical groups and the asymptotic Thompson Conjecture*; v1 *Thompson's Conjecture for Large Unitary Groups*) | Exponential character-ratio bounds and existence of covering conjugacy classes in large classical/unitary simple groups | Opposite quantifier ($\exists$ covering class vs. $\forall$ dense normal set) |
| **Larsen–Taylor–Tiep** (`2204.09262`), **Guralnick–Malle** (`1005.3756`), **Guralnick–Tiep** (`1302.0333`) | Covering by selected regular semisimple classes and effective Waring theorems | Opposite quantifier (selected classes, not arbitrary dense normal subsets) |
| **Skresanov** (`2406.12506`), **Dona–Maróti–Pyber** (`2401.12128`), **Larsen–Tiep** (`2305.04806`), **Guralnick–Malle–Tiep** (`1202.2627`), **Liebeck–Shalev** (*Ann. Math.* **154**, 2001) | Bounded-rank growth, conditional product growth, alternating groups, Arad–Herzog single-class products, Cayley-graph diameters | Distinct regimes, group families, or multi-step / single-class questions (likewise for recent multi-factor or opposite-quantifier studies such as `arXiv:2608.17891`, `arXiv:2408.10127`, and `doi:10.1112/jlms.70534`) |
| **Fulman–Guralnick** (`0902.2238`) & **Larsen–Shalev–Tiep** (`2101.02682`) | Class-number/size bounds and characteristic covering numbers | Background tools; do not provide exact $\alpha(\mathrm{GL}_n(2))$ tensors |
| **Breuer**, GAP CTblLib 1.3.4 (`ctoline5.tbl`, `L5(2)`, `L6(2)`) | Public ordinary character tables of $\mathrm{GL}_5(2)$ and $\mathrm{GL}_6(2)$ | Input data (SHA-256 `d8645054...`), not a prior extremal result |

---

## 6. Reproducible Mechanical Verification and Boundaries

The standalone verification script [`verify_larsen_s4_classical_groups.py`](verify_larsen_s4_classical_groups.py) uses exclusively the Python 3.9 standard library with exact integer and `Fraction` arithmetic (pure 7-bit ASCII, pure LF, maximum line width $107 \le 115$ columns, no shebang, zero floats, zero bare `assert`, zero `ast.Div`, zero `Path.write_text`, Python 3.9 AST-validated, with `sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))` and `sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))` as the first two statements of `main()`). It executes offline by default (and optionally accepts `--source <path/to/ctoline5.tbl>` to verify the CTblLib 1.3.4 input file digest directly) across seven exact algebraic verification modules plus a full dual-mode source-mutation test harness:

1. **`unit`**: Partition-by-partition evaluation of $p_k, a_k$ up to $N = 20$ verified against (2.4); independent $\mathbb{Q}[C_3]$ determinant-group-ring deconvolution cross-checked against $B_k$ and the closed-form Fourier twist $b_k$ in (2.12); explicit verification of $D_0 = 3$, $0 \le D_m \le 1$ ($1 \le m \le 20$), the sharp counter-stratum $B_3/18 = 1/81$ vs. $D_3 = 0$, the exact $k = 2$ value $B_5/18 = 1/99$, the endpoint-corrected convolution $s_n = \sum a_j D_{n-j}$ ($s_2 = 1/6, s_4 = 107/3240, s_5 = 3019/213840$), exact $B_{18}$, exact positive tail gap (2.18), and $\min_{2 \le n \le 20, 3 \nmid n} s_n \ge 1/99$.
2. **`gu`**: Exhaustive enumeration of all $648$ ordered orthonormal bases of $\mathbb{F}_4^3$, confirming $\mathrm{GU}_3(2)$ determinant-coset sizes `[216, 216, 216]` and $\mu_3$-avoidance counts `[0, 72, 72]`.
3. **`gl` (`GL_3(2)` and `GL_4(2)`)**: Exhaustive bit-matrix enumeration of all $168$ and $20,160$ invertible matrices, conjugacy classes, transvection base pairs and $2 \times 2$ derangement induction block, full class-multiplication tensors, minimum derangement coverage counts (`12` and `1568`), and exact global independent-set optima (`25/168` and `1457/20160`) with witnesses.
4. **`recip`**: Complete check over $\mathrm{GL}_3(2)$ of the two reciprocal cubic classes $p(X) = X^3 + X + 1$ and $p^\vee(X) = X^3 + X^2 + 1$ (sizes $24, 24$, mutually inverse, disjoint), exact $m = 3$ avoidance ratio $120/168 = 5/7$, $|\operatorname{Aut}(\mathbb{F}_8)| = 7$, $\mathbb{E}[N_p(W)] = 1$, two-block rank lower bound $6$ against Lipschitz upper bounds $\{6, 12, 18\}$, and $|\mathrm{GL}_2(8)| = 3528 \implies 5/24696$.
5. **`orth`**: Exhaustive Cayley-transform check over all $729$ alternating $4 \times 4$ matrices in $\mathbb{F}_3$ (both Gram signs: `252` and `288` good elements) plus $729$ deterministic $6 \times 6$ samples per Gram sign (`262` and `266` good elements), verifying isometry, $\det = 1$, $\pm 1$-avoidance, and injectivity; verification of both $4$-dimensional hyperbolic calibrators via Zassenhaus's formula $\det((I + g)/2) \bmod \square$; and exact arithmetic for $1 - 3/8 - 1/2 - 1/27 = 19/216$ and $(19/216)(1/4) = 19/864$.
6. **`extra`**: Full reflection-generator BFS of $O_4^+(3)$ (order $1152$, spinor-$1$ subgroup order $576$), proving path-independent spinor norm consistency and verifying that the two calibrators have reflection spinor norms $2$ and $1$; plus exact verification of the minus-type trace-norm quadratic spaces over $\mathbb{F}_3$ in dimensions $6$ and $8$ (isotropic counts $225$ and $2133$).
7. **`ct5` and `ct6`**: Exact splitting-prime Frobenius reconstruction from embedded CTblLib 1.3.4 numerical tables (`L5(2)` at $p = 10005871$; `L6(2)` at two independent primes $p = 20158885531$ and $p = 20159373781$), verifying primitive roots, degree squares, full row orthogonality, lossless integer bounds, row marginals, full $26$-target spectrum (4.3) and $D_5^2$ minimum `807168` for $\mathrm{GL}_5(2)$, and identical `GL_6(2)` tensor SHA-256 `1884edcaa1bbe6cdfae04c7cdc8367c1d0364e31d6bcdbcc5f57fab2fda5aee8`, unique optimal target `1` (`2A`), witness `(0, 4, 19, 20, 26)`, and $\alpha(\mathrm{GL}_6(2)) = 7367077/447971328$.
8. **`mutants`**: Built-in self-hygiene AST check plus **30 physical temporary-file source mutants** targeting every module, each executed as a fresh subprocess in **both** `-B -S` and `-B -S -O` modes ($60$ child process runs), verifying exit code `1`, $0$ bytes on `stderr`, and exact expected `FAIL <tag>` semantic rejection.

**Verified Execution Record (Windows x86-64, CPython 3.9.13, `PYTHONUTF8=0` and `PYTHONUTF8=1`)**:
- Source file `verify_larsen_s4_classical_groups.py`: `29,343` bytes, SHA-256 `d67dd788bfd73e2bd2ff192c4438dd4c8780ef9ff7c2376c4a1794c0c87795b2`.
- Across all $4$ flag/encoding combinations (`PYTHONUTF8=0` / `1` $\times$ `-B -S` / `-B -S -O`): runtime `13.5s`–`17.2s`, exit code `0`, `0` bytes on `stderr`, `30/30` physical semantic source mutants killed in both `-B -S` and `-B -S -O` modes, and byte-identical `2,463`-byte ASCII/LF `stdout`:
  - `stdout` SHA-256: `78a5a750163bcbac981ad280f936d11ad40c1258f0e7399ff4ffab93cb8e4f4d`.

**Honest Verification Boundary**: Finite exact arithmetic tests certify the exact small-rank tensors, independent-set optima, finite unitary convolution terms, explicit tail gap, small-field Cayley/reflection/trace-norm sanity checks, and verifier mutation sensitivity. They do **not** replace the infinite-rank analytic, representation-theoretic, and Witt-extension proofs in Sections 2–4, nor do they independently re-derive the CTblLib 1.3.4 ordinary character tables of `L5(2)` and `L6(2)`.

---

## References

1. M. Larsen, *Character estimates for finite simple groups and applications*, Proc. ICM 2022, Vol. 3, EMS Press, §4 (*Products of conjugacy classes*), pp. 1629–1630, `https://ems.press/books/standalone/275/5442` (`https://ems.press/content/book-chapter-files/33173`).
2. M. Larsen, A. Shalev, and P. H. Tiep, *Products of normal subsets* (published version), `https://par.nsf.gov/servlets/purl/10527973` (Thm. A, Thm. 5.3).
3. M. Larsen, A. Shalev, and P. H. Tiep, *Products of derangements in simple permutation groups*, Forum Math. Sigma, `https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/products-of-derangements-in-simple-permutation-groups/04856B5DB1DCA1EE4CF62A15BC54946D` (Thm. A).
4. O. Sheinfeld, `arXiv:2609.22004v1`, `https://arxiv.org/html/2609.22004v1` (§§2.5, 5–8; Lemma 6.1, Thm. 6.2, Thm. 8.2, Rem. 8.3).
5. K. Nielsen, `arXiv:2606.17885v2`, `https://arxiv.org/html/2606.17885v2` (Thm. 1.4).
6. M. Larsen and P. H. Tiep, `arXiv:2403.09046`, `https://arxiv.org/abs/2403.09046` (character-ratio bounds and Thompson-type covering classes).
7. M. Larsen and P. H. Tiep, *Character estimates for finite classical groups and the asymptotic Thompson Conjecture*, `arXiv:2403.09047v2`, `https://arxiv.org/abs/2403.09047v2` (v1 titled *Thompson's Conjecture for Large Unitary Groups*, `https://arxiv.org/abs/2403.09047v1`).
8. J. Fulman, *Cycle indices for the finite classical groups*, `arXiv:math/9712239`, `https://arxiv.org/pdf/math/9712239` (Thms. 10, 18).
9. J. Fulman, P. M. Neumann, and C. E. Praeger, *A generating function approach to the enumeration of matrices in classical groups over finite fields*, Mem. Amer. Math. Soc. **176** (2005), no. 830, `https://research-repository.uwa.edu.au/en/publications/a-generating-function-approach-to-the-enumeration-of-matrices-in-/`.
10. J. R. Britnell, J. Group Theory **9** (2006), 547–569, `doi:10.1515/JGT.2006.037` (special unitary cycle index and determinant discrete Fourier structure).
11. J. Fulman, D. Garzoni, and R. M. Guralnick, `arXiv:2403.17291`, `https://arxiv.org/pdf/2403.17291` (Thms. 2.4, 2.6, §5, and Appendix: $\mathrm{SU}$ determinant coset sieve and $q = 2, t = 1$ avoidance limit).
12. J. Fulman and R. M. Guralnick, preprint `subspace04_13_2015v2.pdf`, `https://dornsife.usc.edu/jason-fulman/wp-content/uploads/sites/224/2023/06/subspace04_13_2015v2.pdf` (Thm. 9.24(1): odd-$q$ $\Omega^\pm$ regular semisimple eigenvalue-avoidance limit $\ge 0.348$).
13. P. M. Neumann and C. E. Praeger, J. London Math. Soc. **58** (1998), 564–586, `doi:10.1112/S0024610798006772` (eigenvalue-free elements in finite classical groups).
14. T. C. Burness and M. Fusari, `arXiv:2409.01043`, `https://arxiv.org/abs/2409.01043` (Thm. E, Rem. 1.8, Rem. 3.17, Lem. 3.18).
15. M. Larsen, J. Taylor, and P. H. Tiep, `arXiv:2204.09262`, `https://arxiv.org/abs/2204.09262` (regular semisimple source classes and support conditions).
16. S. V. Skresanov, `arXiv:2406.12506`, `https://arxiv.org/abs/2406.12506` (bounded-rank covering and growth).
17. D. Dona, A. Maróti, and L. Pyber, `arXiv:2401.12128`, `https://arxiv.org/abs/2401.12128` (product growth under size conditions).
18. M. Larsen and P. H. Tiep, `arXiv:2305.04806`, `https://arxiv.org/abs/2305.04806` (conjugacy-class squares and normal subsets in alternating groups).
19. R. M. Guralnick, G. Malle, and P. H. Tiep, `arXiv:1202.2627`, `https://arxiv.org/abs/1202.2627` (Arad–Herzog single-class product questions).
20. R. M. Guralnick and G. Malle, `arXiv:1005.3756`, `https://arxiv.org/abs/1005.3756` (existence of two classes covering non-identity elements).
21. R. M. Guralnick and P. H. Tiep, `arXiv:1302.0333`, `https://arxiv.org/abs/1302.0333` (effective Waring bounds and selected regular semisimple covering).
22. M. W. Liebeck and A. Shalev, Ann. of Math. **154** (2001), `https://annals.math.princeton.edu/articles/11021` (diameters of normal Cayley graphs).
23. J. Fulman and R. M. Guralnick, `arXiv:0902.2238`, `https://arxiv.org/abs/0902.2238` (class counts, class sizes, and derangement proportions); together with M. Larsen, A. Shalev, and P. H. Tiep, *Characteristic covering numbers*, `arXiv:2101.02682`, `https://arxiv.org/abs/2101.02682`.
24. T. Breuer, *The GAP Character Table Library (CTblLib)*, version 1.3.4, Debian distribution package `gap-character-tables_1.3.4-1_all.deb`, `https://deb.debian.org/debian/pool/main/g/gap-ctbllib/gap-character-tables_1.3.4-1_all.deb`, ordinary character tables `L5(2)` and `L6(2)` in `ctoline5.tbl` (unpacked SHA-256 `d8645054fc7b255254be683c8a50dcc88d73a7b1bcbb9f6db2aca4b7dc604009`; HTML tables `https://www.math.rwth-aachen.de/homes/Thomas.Breuer/ctbllib/ctbltoc/data/L5%282%29.html` and `https://www.math.rwth-aachen.de/homes/Thomas.Breuer/ctbllib/ctbltoc/data/L6%282%29.html`).

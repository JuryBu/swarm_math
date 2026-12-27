# Sharpness of the Uniform Real Linear Dimension Bound 10 for Seifert Manifold Groups and a Tightened Bound 5 for Closed Non-Orientable Hyperbolic Bases (`arXiv:2612.33821v1`)

## Target Problem, Exact Citations & Honest Scope Boundaries

- **Primary Source**: **Qilong Guo**, *A uniform bound for the real linear dimension of Seifert manifold groups*, `arXiv:2612.33821v1` (21 Dec 2026, v1, 10 pages, `math.GT`), Theorem 1 (pp. 1–2), **Conjecture (p. 2)**, Theorem 2 (p. 2), and **Corollary 3(1)(iii) (pp. 2 & 9)**.
  - Guo's Theorem 1 proves $\operatorname{ldim}_{\mathbb{R}}(\pi_1(M)) \le 10$ for every compact connected Seifert 3-manifold $M$, and $\le 5$ whenever the **total space $M$ is non-orientable**.
  - On p. 2, Guo states verbatim:
    > **Conjecture.** *The uniform upper bound $10$ in Theorem 1 is sharp.*
    followed by a remark identifying the Brieskorn homology sphere $\Sigma(2,3,7)$ as the smallest orientable-base triangle-orbifold candidate (since Theorem 2 leaves the odd-$r$ triangle family $(2,3,r)$ with $r \ge 7$ at upper bound $10$).
  - Corollary 3(1)(iii) (pp. 2 & 9) gives upper bound $10$ when the **total space $M$ is orientable** and the base orbifold is **closed, non-orientable, and hyperbolic** (which, as verified on Guo p. 9, has cone points only and no mirror boundary).
- **Broader Classical Context**: **Matthias Aschenbrenner, Stefan Friedl, and Henry Wilton**, *3-Manifold Groups*, EMS Series of Lectures in Mathematics, 2015, **Question 7.3.1(2) (p. 121)** asks whether there exists a uniform bound on the real linear dimension of **all** compact 3-manifold groups, with the accompanying remark singling out the Seifert subclass.

**Main Theorems**:
1. **Theorem 1 (Sharpness of Uniform Bound $10$)**: For the Brieskorn homology 3-sphere $G := \pi_1(\Sigma(2,3,7))$,
   $$\operatorname{ldim}_{\mathbb{R}}\bigl(\pi_1(\Sigma(2,3,7))\bigr) = 10$$
   (equivalently, $\pi_1(\Sigma(2,3,7))$ admits no faithful representation into $\mathrm{GL}_9(\mathbb{R})$). Combined with Guo's Theorem 1 upper bound $10$, this settles Guo's Conjecture affirmatively and determines the exact optimal uniform real linear dimension constant $10$ across all compact connected Seifert 3-manifold groups.
2. **Theorem 2 (Tightened Upper Bound $5$ for Closed Non-Orientable Hyperbolic Bases)**: For every compact connected **orientable** Seifert 3-manifold $M$ whose base orbifold $\mathcal{O}$ is **closed, non-orientable, and hyperbolic**,
   $$\operatorname{ldim}_{\mathbb{R}}\bigl(\pi_1(M)\bigr) \le 5,$$
   improving Guo's Corollary 3(1)(iii) upper bound from $10$ to $5$.

**Strict Scope Boundaries & Prior-Art Attribution**:
- **AFW Question 7.3.1(2)**: The full question for **all** compact 3-manifolds remains **open**. Existence of a uniform bound for the Seifert subclass was already proved by Guo (and earlier coarser bounds appear in Wenbiao Liu (`hexagon:2612.04159v1`, distinct from the unrelated ICML 2026 paper `arXiv:2612.04159v1`) on graph manifolds). Our contribution is specifically the **exact sharp constant $10$** for Seifert manifold groups (Theorem 1) and the **improved upper bound $5$** for orientable total spaces over closed non-orientable hyperbolic bases (Theorem 2).
- **Theorem 2 is an upper bound $5$**: We do **not** claim that $5$ is the minimal uniform constant for the orientable-total / closed-non-orientable-hyperbolic-base subclass, and this bound must be kept strictly distinct from Guo Theorem 1's bound $5$ for *non-orientable total space* $M$.
- **Prior-art attribution**: The presentation and perfection of $\pi_1(\Sigma(2,3,7))$ come from Milnor (1975, Lemma 3.1 & Cor. 6.5); Seifert exact sequences from Scott (1983); the cohomology dimension formula from Weil (1964); symplectic pairings on surface/orbifold cohomology from Goldman (1984); virtual unipotence of fiber elements from Douba (Obs. 1.7); and the orientable trivial-coefficient upper-triangular cup-product construction from Guo (Lemma 8). What is new here is (i) the $N^2$-quotient trace-cup-product filtration forcing a repeated-factor budget $2\dim P + \dim Q \le 9$ on **arbitrary** (not assumed semisimple) 9-dimensional real representations, combined with spectral exhaustion, explicit finite-group class-sum certification, and a direct Weil-formula exclusion of $V_6$, and (ii) the twisted-coefficient $(1,3,1)$ construction with anti-symplectic deck splitting that realizes arbitrary real Euler classes in $\mathrm{GL}_5(\mathbb{R})$ without doubling dimension via an index-2 cover. No claim of external publication or peer sign-off is made.

---

## 1. Complete Proof of Theorem 1: $\operatorname{ldim}_{\mathbb{R}}(\pi_1(\Sigma(2,3,7))) = 10$

### 1.1 Presentation and Perfection

By Milnor (*On the 3-dimensional Brieskorn manifolds $M(p,q,r)$*, 1975, Lemma 3.1 and Cor. 6.5), the fundamental group $G = \pi_1(\Sigma(2,3,7))$ is presented as a central $\mathbb{Z}$-extension of the centerless hyperbolic triangle group $\Delta = \Delta(2,3,7)$:
$$G = \langle x, y, z, h \mid x^2 = h^{-1},\; y^3 = z^7 = h,\; xyz = 1,\; h \text{ central} \rangle$$
(obtained from Milnor's $u^2 = v^3 = w^7 = uvw = h$ by $x = u h^{-1}, y = v, z = w$), where $\langle h \rangle \cong \mathbb{Z}$ is infinite cyclic. Ordering generators as $(x, y, z, h)$, the abelianization relation matrix has rows $(2, 0, 0, 1)$, $(0, 3, 0, -1)$, $(0, 0, 7, -1)$, $(1, 1, 1, 0)$, whose determinant equals $-1$. Therefore $G = [G, G]$ is **perfect**, so every homomorphism $G \to (\mathbb{C}, +)$ or $G \to \mathbb{C}^\times$ is trivial.

### 1.2 Non-Semisimple Central Filtration and the $2\dim P + \dim Q \le 9$ Budget

Suppose for contradiction that $\rho : G \to \mathrm{GL}_9(\mathbb{R})$ is faithful (padding with trivial summands if $\dim < 9$). We do **not** assume $\rho$ is semisimple. On every complex simple composition factor of $\rho_{\mathbb{C}}$, Schur's lemma and perfection force $\rho(h)$ to act as a scalar $\lambda$ satisfying $\lambda^d = 1$ (where $d$ is the factor's complex dimension). Because there are finitely many composition factors, if $\rho(h)$ were semisimple it would have finite order, contradicting faithfulness on $\langle h \rangle \cong \mathbb{Z}$.

Hence some generalized eigenspace $V_\lambda$ of $\rho(h)$ has $\rho(h)|_{V_\lambda} = \lambda(I + N)$ with $N \neq 0$ nilpotent. Pass to the quotient $\bar{V} := V_\lambda / N^2 V_\lambda$. On any Jordan chain of length $\ell$ for $N$, quotienting by $\operatorname{im}(N^2)$ retains the $\min(2, \ell)$ terminal basis vectors, preserving every $\ell \ge 2$ chain as a nontrivial length-2 arrow; thus $N \neq 0$ and $N^2 = 0$ on $\bar{V}$ (never assuming the original chains had length 2).

Form the canonical $G$-invariant 3-step filtration
$$0 \subset I := \operatorname{im}(N) \subseteq K := \ker(N) \subset \bar{V},$$
and put $M := K / I$ and $U := \bar{V} / K$. Then $N$ induces a $G$-equivariant isomorphism $U \xrightarrow{\sim} I$. Choosing arbitrary **vector-space** complements (never assuming module splittings) and identifying $U \cong I$ via $N$, $\rho|_{\bar{V}}$ takes the block upper-triangular form
$$\bar{\rho}(g) = \begin{pmatrix} A(g) & B(g) & C(g) \\ 0 & D(g) & E(g) \\ 0 & 0 & A(g) \end{pmatrix}, \qquad \bar{\rho}(h) = \begin{pmatrix} \lambda I_U & 0 & \lambda I_U \\ 0 & \lambda I_M & 0 \\ 0 & 0 & \lambda I_U \end{pmatrix}.$$
Here $h$ acts as $\lambda I$ on both $A$ and $D$ (note that $A$ and $D$ need not descend individually to $\Delta$ when $\lambda \neq 1$). Define $\alpha(g) := B(g) D(g)^{-1}$, $\beta(g) := E(g) A(g)^{-1}$, and $t(g) := \operatorname{tr}(C(g) A(g)^{-1})$. From the block multiplication laws $B(gg') = A(g)B(g') + B(g)D(g')$, $E(gg') = D(g)E(g') + E(g)A(g')$, and $C(gg') = A(g)C(g') + B(g)E(g') + C(g)A(g')$:
1. Conjugation on $\operatorname{Hom}(M, U)$ and $\operatorname{Hom}(U, M)$ cancels the common central scalar $\lambda$, and $\alpha(h) = \beta(h) = 0$; hence $\alpha$ and $\beta$ descend to genuine 1-cocycles of $\Delta$ with values in the genuine $\Delta$-modules $\operatorname{Hom}(M, U)$ and $\operatorname{Hom}(U, M)$, respectively.
2. Taking the trace of $C(gg')A(gg')^{-1}$ yields the exact coboundary identity
   $$\delta t(g, g') := t(g) + t(g') - t(gg') = -\operatorname{tr}\!\bigl(\alpha(g)\, D(g)\, \beta(g')\, A(g)^{-1}\bigr), \qquad t(h) = \dim U \neq 0.$$
If the trace cup product class $[\alpha \cup \beta] \in H^2(\Delta, \mathbb{C})$ vanished, subtracting the pullback to $G$ of a normalized 1-cochain on $\Delta$ would adjust $t$ into an additive homomorphism $G \to (\mathbb{C}, +)$ still taking the nonzero value $\dim U$ on $h$, contradicting $G = [G, G]$. In particular, $[\beta] \neq 0$ in $H^1(\Delta, \operatorname{Hom}(U, M))$.

Filtering $U$ and $M$ by Jordan–Hölder series and applying the cohomology long exact sequence shows that there exist simple $G$-composition factors $P$ (of $U$, hence appearing in **both** $U$ and $I$) and $Q$ (of $M$), sharing the central scalar $\lambda$, such that $\operatorname{Hom}(P, Q)$ is a genuine $\Delta$-module with
$$H^1\bigl(\Delta, \operatorname{Hom}(P, Q)\bigr) \neq 0 \qquad \text{and} \qquad 2\dim P + \dim Q \le 9.$$
All other composition factors and quotiented-out layers of $N^2 V_\lambda$ remain inside the total dimension budget $9$ and can only tighten this inequality.

If $\lambda \notin \mathbb{R}$, then $\lambda$ has order $n \ge 3$; by $\lambda^d = 1$ every complex simple factor in $V_\lambda$ has dimension divisible by $n$, and the complex-conjugate generalized eigenspace $V_{\bar{\lambda}}$ is independent, forcing real dimension at least $2(2n + n) = 6n \ge 18 > 9$. Therefore $\lambda \in \{+1, -1\}$, the generalized eigenspace $V_\lambda$, the $N^2$-quotient, and the filtration $0 \subset I \subseteq K \subset \bar{V}$ are all defined over $\mathbb{R}$, and $P, Q$ may be chosen **real irreducible** $G$-modules with $2\dim_{\mathbb{R}} P + \dim_{\mathbb{R}} Q \le 9$. When passing to complex constituents for spectral checks, real-type ($S$), complex-type ($S \oplus \bar{S}$), and quaternionic-type ($S \oplus S$) simple real modules carry real dimension costs $\dim_{\mathbb{C}} S$, $2\dim_{\mathbb{C}} S$, and $2\dim_{\mathbb{C}} S$, respectively.

### 1.3 Weil's Formula, Rigidity Index, and Necessary Spectral Sieve

Let $S, T$ be complex simple $G$-modules of dimensions $d, e$ sharing the **same** central scalar $\lambda \in \{+1, -1\}$. Although in the $\lambda = -1$ branch $S$ and $T$ themselves are projective (not genuine) $\Delta$-modules, the tensor product $\operatorname{Hom}(S, T) \cong S^* \otimes T$ is always a **genuine** $\Delta$-module, and its $\Delta$-invariants coincide with $\operatorname{Hom}_G(S, T)$. For $s \in \{x, y, z\}$, let $m_S(s), m_T(s)$ denote the eigenvalue multiplicity vectors of $s$ (using exponents $j/m$ for $\lambda = +1$ and $(2j+1)/(2m)$ for $\lambda = -1$, $j = 0, \dots, m-1$, $m \in \{2, 3, 7\}$), and set $F(S, T) := \sum_{s \in \{x,y,z\}} m_S(s) \cdot m_T(s)$. Weil's cohomology formula (*Remarks on the cohomology of groups*, 1964) yields
$$h^1\bigl(\Delta, \operatorname{Hom}(S, T)\bigr) = de - F(S, T) + \dim\operatorname{Hom}_G(S, T) + \dim\operatorname{Hom}_G(T, S).$$
Explicitly separating the two isomorphism regimes:
- **Non-isomorphic factors ($S \not\cong T$, in particular distinct spectra)**: both $\operatorname{Hom}_G$ terms vanish, giving
  $$h^1\bigl(\Delta, \operatorname{Hom}(S, T)\bigr) = de - F(S, T).$$
- **Isomorphic factors ($S \cong T$, same spectrum)**: both $\operatorname{Hom}_G$ terms equal $1$, giving
  $$h^1\bigl(\Delta, \operatorname{End}(S)\bigr) = d^2 - F(S, S) + 2 \ge 0,$$
  so every complex simple $G$-module satisfies the rigidity inequality $\operatorname{idx}(S) := F(S, S) - d^2 \le 2$.

Crucially, if two non-isomorphic simple modules shared a spectrum with $\operatorname{idx} = 2$, the non-isomorphic case of Weil's formula would give $h^1 = d^2 - F = -2 < 0$, a contradiction. Therefore, any spectrum with $\operatorname{idx} = 2$ admits **at most one** isomorphism class of complex simple $G$-modules (uniqueness holds automatically once existence is separately proved).

Enumerating weak partitions (eigenvalue multiplicity vectors) for $(m_x, m_y, m_z) = (2, 3, 7)$ subject only to necessary conditions—determinant $1$ ($\det(x) = \det(y) = \det(z) = 1$ by perfection), no scalar generator when $d > 1$ (which would make the other two inverses up to a central scalar and yield an abelian image), $\operatorname{idx}(S) \le 2$, and for $\lambda = +1, d > 1$ the non-negativity of $h^1(\Delta, S) = d - \sum_s m_S(s)_0 \ge 0$ against the trivial module—gives the following counts of **necessary candidate spectra** (total complex / row-wise self-conjugate; these are upper bounds on spectra, not counts of irreducible representations):

| Complex dimension $d$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\lambda = +1$ (all / self-conj.) | 1 / 1 | 0 / 0 | 5 / 3 | 3 / 3 | 3 / 3 | 2 / 2 | 2 / 2 | 16 / 4 | 11 / 3 |
| $\lambda = -1$ (all / self-conj.) | 0 / 0 | 3 / 3 | 0 / 0 | 5 / 3 | 0 / 0 | 16 / 4 | 0 / 0 | 17 / 5 | 0 / 0 |

### 1.4 Complete Elimination of the $\lambda = -1$ Branch

Since $\lambda = -1$ forces $\det(\rho(h)) = (-1)^d = 1$, every complex simple factor has **even** dimension; with $2\dim_{\mathbb{R}} P + \dim_{\mathbb{R}} Q \le 9$, only $(p, q) \in \{(2, 2), (2, 4)\}$ can fit.

1. **Classification of 2D simple factors ($\lambda = -1$)**: Every 2D candidate spectrum has eigenvalues $\pm i$ on $x$, $e^{\pm \pi i/3}$ on $y$, and $e^{\pm \nu\pi i/7}$ on $z$ for $\nu \in \{1, 3, 5\}$. Putting $t := 2\cos(\nu\pi/7)$ (equivalently $v := -2t$), $t$ is a root of $f(t) = t^3 - t^2 - 2t + 1$ (equivalently $Q(v) = v^3 + 2v^2 - 8v - 8 = -8 f(t)$), whose three roots are strictly isolated by the rational intervals $(-5/4, -6/5)$, $(2/5, 1/2)$, and $(9/5, 19/10)$ for $\nu = 5, 3, 1$ respectively (or $v \in (-4, -3), (-1, 0), (2, 3)$). Choosing an eigenbasis for $x$ yields the normalized realization
   $$A = \begin{pmatrix} i & 0 \\ 0 & -i \end{pmatrix}, \qquad B = \begin{pmatrix} \frac{1 - it}{2} & 1 \\ l & \frac{1 + it}{2} \end{pmatrix}, \qquad Z = (AB)^{-1}, \qquad l := \frac{t^2 - 3}{4} \neq 0,$$
   which satisfies $\operatorname{tr} B = 1$, $\det B = 1$, $\operatorname{tr}(AB) = t$, and proves uniqueness of the representation for each $\nu$. The antilinear operator $J := \begin{pmatrix} 0 & 1 \\ l & 0 \end{pmatrix} \circ \operatorname{conj}$ commutes with $A$ and $B$ and satisfies $J^2 = l I$. Since $t^2 < 3$ on the first two intervals ($\nu = 5, 3$) and $t^2 > 3$ on the third ($\nu = 1$), $\nu = 1$ has real type ($\mathrm{SL}_2(\mathbb{R})$) while $\nu = 3, 5$ have quaternionic type ($\mathrm{SU}(2)$, since diagonal rescaling puts $B$ in $\mathrm{SU}(2)$ when $l < 0$). By Schur's lemma, any two nonzero commuting antilinear maps differ by a positive real scalar on their squares, so a module cannot be simultaneously real and quaternionic. Thus the only real 2D simple module is $P := \rho_{\nu=1}$.
2. **Density of $\rho_{\nu=3}(G)$ in $\mathrm{SU}(2)$**: The closure $\overline{\rho_{\nu=3}(G)} \le \mathrm{SU}(2)$ cannot be a positive-dimensional proper closed subgroup (whose identity component is a circle, placing its normalizer in a solvable group, contradicting perfection of $G$), nor a finite subgroup (binary cyclic/dihedral groups are solvable, and binary tetrahedral/octahedral/icosahedral groups of orders $24, 48, 120$ cannot contain the order-$14$ element $\rho_{\nu=3}(z)$). Hence $\overline{\rho_{\nu=3}(G)} = \mathrm{SU}(2)$, so $\operatorname{Sym}^3(\rho_{\nu=3})$ is **absolutely irreducible** as a $G$-module.
3. **Elimination of all $(2, 2)$ and $(2, 4)$ pairs**: Pairing $P$ ($\nu = 1$) with itself gives $h^1 = 4 - 6 + 2 = 0$; pairing $P$ with $\nu \in \{3, 5\}$ gives $h^1 = 4 - 4 = 0$. Hence neither $(2, 2)$ nor a split 4D module $Q$ produces positive $h^1$. Exhaustive screening of all self-conjugate 4D spectra against $P$ leaves a **unique** spectrum with positive $h^1$:
   $$x: (2, 2), \qquad y: (1, 2, 1), \qquad z: (0, 1, 1, 0, 1, 1, 0), \qquad \operatorname{idx} = 2.$$
   Weights $\{3, 1, -1, -3\}$ of $\operatorname{Sym}^3(\rho_{\nu=3})$ realize this exact spectrum! Because $\operatorname{idx} = 2$ enforces uniqueness, every complex simple module with this spectrum is isomorphic to $\operatorname{Sym}^3(\rho_{\nu=3})$. Its induced antilinear structure $J^{\otimes 3}$ satisfies $(J^{\otimes 3})^2 = (-I)^{\otimes 3} = -I$, so it is **quaternionic** and requires real dimension $8 > 4$. Hence $\lambda = -1$ is completely impossible.

### 1.5 Elimination of $\lambda = +1$, Explicit Class-Sum Certification, and Return to the Original 9D Module

For $\lambda = +1$, exhaustively checking all pairs $(p, q)$ with $2p + q \le 9$ over real-type and double-cost complex constituents (retaining every pair whose Weil upper bound is $> 0$):
- $p = 2$: no 2D complex candidate exists.
- $p = 3$: the three self-conjugate 3D spectra have $x = (1, 2)$, $y = (1, 1, 1)$, and $z$ consisting of $0$ plus a conjugate pair; same-spectrum pairing gives $9 - 11 + 2 = 0$, distinct-spectrum pairing gives $9 - (5 + 3 + 1) = 0$, and pairing with the trivial module gives $0$.
- $p = 4$: forces $q = 1$, where all candidate 4D spectra have $h^1 = 0$ against $\mathbb{R}$.

Thus $p = 1$ ($P = \mathbb{R}$) and $q \le 7$, leaving **exactly three spectral types** for $Q$:

| Real budget for $Q$ | Complex constituent | $x$ mult. | $y$ mult. | $z$ exponents (mod 7) | $\operatorname{idx}$ | $h^1(\Delta, \text{const.})$ |
|---:|---|---|---|---|---:|---:|
| 6 | Hypothetical $V_6$ (dim 6) | $(2, 4)$ | $(2, 2, 2)$ | $\{1, 2, 3, 4, 5, 6\}$ | 0 | 2 |
| 6 | $W_3$ or $\overline{W_3}$ (dim 3) | $(1, 2)$ | $(1, 1, 1)$ | $\{1, 2, 4\}$ or $\{3, 5, 6\}$ | 2 | 1 |
| 7 | $M_7$ (dim 7) | $(3, 4)$ | $(1, 3, 3)$ | $\{0, 1, 2, 3, 4, 5, 6\}$ | 2 | 2 |

**Explicit Generator Construction & Full Class-Sum Certification of $W_3$ and $M_7$**:
- **$\mathrm{PSL}_2(7)$ (order 168)**: Act on $\mathbb{P}^1(\mathbb{F}_7)$ by $x = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}$ and $y = \begin{pmatrix} 0 & -1 \\ 1 & 1 \end{pmatrix}$, with $z = (xy)^{-1}$. Direct permutation closure has exact orders $(2, 3, 7)$, group order $168$, element-order counts `{1:1, 2:21, 3:56, 4:42, 7:48}`, and 6 conjugacy classes of sizes `1, 21, 24, 24, 42, 56`. Over $\mathbb{Z}[u]$ ($u = \zeta_7 + \zeta_7^2 + \zeta_7^4$, $u^2 = -u - 2$, $\bar{u} = -1 - u$), define the class function $\chi_3$ taking values $3, -1, 0, 1$ on orders $1, 2, 3, 4$, $u$ on $[z]$, and $-1 - u$ on the other order-$7$ class.
- **$\mathrm{PSL}_2(8)$ (order 504)**: Over $\mathbb{F}_8 = \mathbb{F}_2[t]/(t^3 + t + 1)$, act on $\mathbb{P}^1(\mathbb{F}_8)$ by $x = \begin{pmatrix} 1 & t \\ 0 & 1 \end{pmatrix}$ and $y = \begin{pmatrix} 0 & 1 \\ 1 & 1 \end{pmatrix}$, with $z = (xy)^{-1}$. Direct closure gives orders $(2, 3, 7)$, group order $504$, element-order counts `{1:1, 2:63, 3:56, 7:216, 9:168}`, and 9 conjugacy classes of sizes `1, 56, 56, 56, 56, 63, 72, 72, 72`. Define the integer class function $\chi_7$ taking values $7, -1, -2, 0, 1$ on orders $1, 2, 3, 7, 9$.

For both groups, we verify element-by-element across **all** $6^2 = 36$ and $9^2 = 81$ class pairs $(C, T)$ (picking $s \in T$ and $g_0 \in C$):
$$d \sum_{g \in C} \chi(g^{-1} s) = |C|\, \chi(g_0^{-1})\, \chi(s),$$
together with $\langle \chi, \chi \rangle = 1$ (sum of $|\chi(g)|^2$ equals $|G|$), $\chi(1) = d > 0$, faithfulness ($\chi(g) = d \iff g = 1$), Frobenius–Schur indicators $\frac{1}{|G|}\sum_g \chi(g^2) = 0$ (non-self-conjugate complex) for $\chi_3$ and $+1$ (real) for $\chi_7$, and exact eigenvalue-spectrum recovery across **all powers** $x^k, y^k, z^k$ (modulo $\Phi_7(\zeta_7) = 0$ for order $7$). Because class sums span the center of $\mathbb{C}[H]$ and act diagonally with distinct simultaneous eigenvalues on irreducible characters, being a unit-norm common eigenvector with positive degree rigorously certifies $\chi_3$ and $\chi_7$ as genuine faithful irreducible characters realizing $W_3$ and $M_7$.

**Direct Weil-Formula Exclusion of $V_6$**:
Suppose a complex irreducible 6D $\Delta$-module $V_6$ with the spectrum above existed. Since $\dim W_3 = 3 \neq 6 = \dim V_6$, Schur's lemma gives $\operatorname{Hom}_G(W_3, V_6) = \operatorname{Hom}_G(V_6, W_3) = 0$. The fixed-space dimensions of $x, y, z$ in $\operatorname{Hom}(W_3, V_6)$ are $1\cdot 2 + 2\cdot 4 = 10$, $1\cdot 2 + 1\cdot 2 + 1\cdot 2 = 6$, and $3$. By Weil's formula,
$$h^1\bigl(\Delta, \operatorname{Hom}(W_3, V_6)\bigr) = 3 \cdot 6 - (10 + 6 + 3) + 0 + 0 = -1 < 0,$$
a contradiction! (Note: this eliminates this specific irreducible spectrum $V_6$, not all 6D representations.)

**Returning to the Full Original 9-Dimensional Representation**:
Only $Q = W_3 \oplus \overline{W_3}$ (real dimension $6$) and $Q = M_7$ (real dimension $7$) remain. Because $\operatorname{idx}(W_3) = \operatorname{idx}(\overline{W_3}) = \operatorname{idx}(M_7) = 2$, any simple constituent realizing these spectra is uniquely isomorphic to the certified finite-quotient representation factoring through $\mathrm{PSL}_2(7)$ or $\mathrm{PSL}_2(8)$ (and the realification $W_3 \oplus \overline{W_3}$ has kernel $\ker W_3 \cap \ker \overline{W_3} = \ker W_3$ of finite index $168$).

Now account for the **entire original 9-dimensional representation $\rho$** (not only the quotient $\bar{V}$): the two copies of $P = \mathbb{R}$ (in $I$ and $U$) plus $Q$ consume real dimension $1 + 1 + 6 = 8$ (leaving $1$ remaining dimension) or $1 + 1 + 7 = 9$ (leaving $0$). Even if that single leftover dimension in the $6+1+1$ case comes from the quotiented-out layer $N^2 V_\lambda$, from another generalized eigenspace, or from another graded piece, it can only be a **1-dimensional real composition factor**, which perfection of $G$ forces to be **trivial**.

Consequently, the finite-index normal subgroup $H := \ker(Q) \le G$ acts trivially on **every** composition factor of the original 9-dimensional representation $\rho$. Choosing a basis adapted to a real Jordan–Hölder series of $\rho$ conjugates $\rho(H)$ into the group of upper-unitriangular matrices in $\mathrm{GL}_9(\mathbb{R})$, which is nilpotent (hence solvable). If $\rho$ were faithful, $H$ and its quotient image $\pi(H) \le \Delta(2,3,7)$ would be solvable. Yet $\pi(H)$ has finite index in $\Delta(2,3,7)$, so its intersection with the torsion-free finite-index normal closed hyperbolic surface subgroup $\ker(\Delta(2,3,7) \twoheadrightarrow \mathrm{PSL}_2(7))$ (which has Euler characteristic $168 \cdot (-1/42) = -4$, since all three elliptic stabilizers inject into $\mathrm{PSL}_2(7)$ and every torsion element of $\Delta$ is conjugate into them) is again a closed hyperbolic surface group of negative Euler characteristic, hence non-solvable—contradiction!

Thus $\pi_1(\Sigma(2,3,7)) \not\hookrightarrow \mathrm{GL}_9(\mathbb{R})$. Combining with Guo's Theorem 1 upper bound $10$ gives $\operatorname{ldim}_{\mathbb{R}}(\pi_1(\Sigma(2,3,7))) = 10$. $\square$

---

## 2. Complete Proof of Theorem 2: Upper Bound $5$ for Closed Non-Orientable Hyperbolic Bases

Let $M$ be a compact connected **orientable** Seifert 3-manifold over a closed **non-orientable** hyperbolic 2-orbifold $\mathcal{O}$ of non-orientable genus $k \ge 1$ with $s \ge 0$ cone points of orders $m_1, \dots, m_s \ge 2$ (and no mirror curves, as total orientability forbids mirror boundary components; see Guo p. 9). Since $M$ is orientable, the action of $\Gamma := \pi_1^{\mathrm{orb}}(\mathcal{O})$ on the regular fiber subgroup $\langle h \rangle \cong \mathbb{Z}$ is given by the orientation character $\varepsilon : \Gamma \to \{\pm 1\}$ of $\mathcal{O}$:
$$g h g^{-1} = h^{\varepsilon(\gamma)} \qquad \text{for } g \in \pi_1(M) \text{ projecting to } \gamma \in \Gamma.$$
Thus $\pi_1(M)$ is a **twisted** $\mathbb{Z}$-extension of $\Gamma$.

### 2.1 Adjoint Module, Anti-Symplectic Deck Involution, and Dimension Lower Bound

Let $\operatorname{hol} : \Gamma \hookrightarrow \mathrm{PGL}_2(\mathbb{R}) = \operatorname{Isom}(\mathbb{H}^2)$ be a faithful discrete hyperbolic holonomy, and set $D := \operatorname{Ad} \circ \operatorname{hol} : \Gamma \to \mathrm{SL}_3(\mathbb{R})$ acting on $\mathfrak{sl}_2(\mathbb{R})$. Note that $\operatorname{Ad}$ preserves the non-degenerate Killing form $K$ on $\mathfrak{sl}_2(\mathbb{R})$, has trivial kernel on $\mathrm{PGL}_2(\mathbb{R})$ (only scalar matrices act trivially by conjugation), and satisfies $\det D(\gamma) = +1$ identically (conjugation by $g \in \mathrm{GL}_2(\mathbb{R})$ on $\operatorname{End}(\mathbb{R}^2) = \mathbb{R}I \oplus \mathfrak{sl}_2(\mathbb{R})$ has determinant $(\det g)^2 (\det g^{-1})^2 = 1$ and fixes $\mathbb{R}I$ pointwise). Thus orientation reversal is never read off $\det D$; it enters strictly via $\varepsilon(\gamma)$.

Pass to the orientable double cover $\widetilde{\mathcal{O}}$ of genus $k - 1$ with $2s$ cone points and fundamental group $\widetilde{\Gamma} = \ker\varepsilon \triangleleft \Gamma$. Because $\widetilde{\Gamma}$ is a non-elementary lattice, $H^0(\widetilde{\Gamma}, D) = H^0(\widetilde{\Gamma}, D^*) = 0$. Every nontrivial elliptic cone generator in $\mathrm{PSL}_2(\mathbb{R})$ (including order $2$) has a $1$-dimensional fixed subspace in $\mathfrak{sl}_2(\mathbb{R})$. By Weil's formula,
$$\dim H^1(\widetilde{\Gamma}, D) = \bigl(2(k - 1) - 2\bigr) \cdot 3 + 2s(3 - 1) = 6k - 12 + 4s.$$
The Killing form and the orientation class of $\widetilde{\mathcal{O}}$ induce a non-degenerate alternating cup-product pairing on $H^1(\widetilde{\Gamma}, D)$ (rigorously defined in the presence of cone points by pulling back to a torsion-free normal finite-index surface cover and averaging over the finite deck group). The orientation-reversing deck involution $\tau$ squares to the identity on $H^1(\widetilde{\Gamma}, D)$ (since any lift $\tilde{\tau}^2 \in \widetilde{\Gamma}$ acts trivially on cohomology), preserves the Killing form, and reverses the fundamental class of $\widetilde{\mathcal{O}}$; hence $\tau$ is an **anti-symplectic involution**. Consequently its $+1$ and $-1$ eigenspaces are complementary Lagrangian subspaces of equal dimension. By index-2 transfer/restriction, $H^1(\Gamma, D) \cong H^1(\widetilde{\Gamma}, D)^{\tau = +1}$ has exact dimension
$$\dim H^1(\Gamma, D) = 3k - 6 + 2s.$$
Hyperbolicity $\chi^{\mathrm{orb}}(\mathcal{O}) = 2 - k - \sum_{i=1}^s (1 - 1/m_i) < 0$ splits into three regimes:
- $k = 1 \implies \sum (1 - 1/m_i) > 1 \implies s \ge 2 \implies 3k - 6 + 2s \ge 1$;
- $k = 2 \implies \sum (1 - 1/m_i) > 0 \implies s \ge 1 \implies 3k - 6 + 2s \ge 2$;
- $k \ge 3 \implies s \ge 0 \implies 3k - 6 + 2s \ge 3$.

Hence $\dim H^1(\Gamma, D) \ge 1$ in **every** closed non-orientable hyperbolic case.

### 2.2 Realizing Arbitrary Real Euler Classes and Twisted $(1, 3, 1)$ Embedding

Choose a cocycle $\beta \in Z^1(\Gamma, D)$ that is a **representative of a nonzero cohomology class** $[\beta] \in H^1(\Gamma, D)$ (not merely an arbitrary nonzero 1-cocycle, which could be a coboundary). By twisted orbifold Poincaré duality, the pairing
$$H^1(\Gamma, \mathbb{R}_\varepsilon \otimes D^*) \times H^1(\Gamma, D) \longrightarrow H^2(\Gamma, \mathbb{R}_\varepsilon) \cong \mathbb{R}$$
is non-degenerate. Fixing $[\beta] \neq 0$, the linear functional $[\alpha] \mapsto [\alpha \cup \beta]$ is surjective onto $\mathbb{R}$, so we can hit **any** real Euler class $e_{\mathbb{R}} \in H^2(\Gamma, \mathbb{R}_\varepsilon)$ (and when $e_{\mathbb{R}} = 0$, taking $\alpha = \beta = 0$ suffices without requiring the integral extension to split).

Choose a normalized set-theoretic section $s : \Gamma \to \pi_1(M)$ with $s(1) = 1$, writing every element uniquely as $h^n s(\gamma)$ with integer twisted 2-cocycle $s(\gamma) s(\delta) = h^{c(\gamma, \delta)} s(\gamma\delta)$ ($c(1, \cdot) = c(\cdot, 1) = 0$). Writing $\alpha$ as a row-vector 1-cocycle with twisted right action $u \cdot \gamma := \varepsilon(\gamma) u D(\gamma)^{-1}$, matching $[c] = [\alpha \cup \beta]$ in $H^2(\Gamma, \mathbb{R}_\varepsilon)$ yields a normalized real 1-cochain $f : \Gamma \to \mathbb{R}$ ($f(1) = 0$) satisfying
$$f(\gamma\delta) - f(\gamma) - \varepsilon(\gamma) f(\delta) = \alpha(\gamma) D(\gamma) \beta(\delta) - c(\gamma, \delta).$$
Set $B_\gamma := \alpha(\gamma) D(\gamma)$ and $E_\gamma := \beta(\gamma)$, so $B_{\gamma\delta} = \varepsilon(\gamma) B_\delta + B_\gamma D_\delta$ and $E_{\gamma\delta} = D_\gamma E_\delta + E_\gamma$. Define $\Phi : \pi_1(M) \to \mathrm{GL}_5(\mathbb{R})$ by the $(1, 3, 1)$ block matrix
$$\Phi\bigl(h^n s(\gamma)\bigr) := \begin{pmatrix} \varepsilon(\gamma) & \alpha(\gamma) D(\gamma) & n + f(\gamma) \\ 0 & D(\gamma) & \beta(\gamma) \\ 0 & 0 & 1 \end{pmatrix}.$$

- **Exact Group Law**: Multiplying $\Phi(h^n s(\gamma)) \Phi(h^m s(\delta))$ produces diagonal blocks $(\varepsilon(\gamma\delta), D(\gamma\delta), 1)$, off-diagonal blocks $(B_{\gamma\delta}, E_{\gamma\delta})$, and top-right entry
  $$n + f(\gamma) + \varepsilon(\gamma)(m + f(\delta)) + \alpha(\gamma) D(\gamma) \beta(\delta) = n + \varepsilon(\gamma)m + c(\gamma, \delta) + f(\gamma\delta),$$
  matching $\Phi(h^{n + \varepsilon(\gamma)m + c(\gamma, \delta)} s(\gamma\delta))$ identically for all elements.
- **Arbitrary-Order Cone-Point Lifts (All $m \ge 2$, Odd or Even)**: For any cone generator $r \in \Gamma$ of order $m \ge 2$, we have $\varepsilon(r) = 1$, and any lift $Q = h^b s(r)$ satisfies $Q^m = h^p$ with $p = m b + \sum_{j=0}^{m-1} c(r^j, r)$. Iterating the already-proved group law directly yields $\Phi(Q)^m = \Phi(h^p)$, which has diagonal $I_5$, zero $(1,2)$ and $(2,3)$ blocks, and top-right entry exactly $p$. (Note: $H^1(C_m, D) = 0$ alone does not determine $p$, and vanishing of real cohomology of $C_m$ does not conflict with rational $p/m$ fiber twists.)
- **Faithfulness**: If $\Phi(h^n s(\gamma)) = I_5$, then $D(\gamma) = I_3$, forcing $\gamma = 1$ since both $\operatorname{hol}$ and $\operatorname{Ad}$ are faithful; normalization $f(1) = 0$ then gives $n = 0$.

Therefore $\Phi$ is a faithful representation of $\pi_1(M)$ into $\mathrm{GL}_5(\mathbb{R})$, proving $\operatorname{ldim}_{\mathbb{R}}(\pi_1(M)) \le 5$. $\square$

---

## 3. Independent Exact Verification

[`verify_guo_2612_33821_seifert.py`](verify_guo_2612_33821_seifert.py) is a standalone pure-Python 3.9+ exact verifier (zero external packages, zero floats, zero bare `assert`, zero `bit_count`, pure 7-bit ASCII / LF) certifying:
1. **Perfection, Jordan Quotient & Trace Cup-Product Identity (`flag`)**: Milnor abelianization determinant $|\det| = 1$; all **87 nontrivial Jordan partitions** across dimensions $1 \le d \le 9$ (verifying $N \neq 0$, $N^2 = 0$, and exact ranks on $\bar{V} = V_\lambda / N^2 V_\lambda$); and an explicit non-commuting 6D block matrix check of the 3-block trace cocycle identity;
2. **Exhaustive $\pm 1$ Spectral Sieve, Weil Rigidity, $\operatorname{Sym}^3$ & Cosine Isolation (`spec`)**: full necessary-spectrum counts for $d = 1,\dots,9$; positive-pair exhaustion for $2p + q \le 9$ yielding $\{(1,6,W_3), (1,6,\overline{W_3}), (1,6,V_6), (1,7,M_7)\}$ for $\lambda = +1$ and $\{(2,4,\operatorname{Sym}^3(\nu=3))\}$ for $\lambda = -1$; Weil exclusion $h^1(\Delta, \operatorname{Hom}(W_3, V_6)) = 18 - (10 + 6 + 3) = -1$; exact rigidity $\operatorname{idx} = 2$ on $W_3, \overline{W_3}, M_7, \operatorname{Sym}^3$; and exact rational root isolation of $f(t) = t^3 - t^2 - 2t + 1$ (and $Q(-2t) = -8f(t)$) resolving $t^2 - 3 \lessgtr 0$;
3. **Generator-Built $\mathrm{PSL}_2(7)$ and $\mathrm{PSL}_2(8)$ Full Class-Sum Character Proofs (`psl7`, `psl8`)**: permutation closure from explicit Möbius generators (orders $168$ and $504$, exact element-order and conjugacy-class distributions); all **$36 + 81$ element-by-element class-sum central equations** over exact $\mathbb{Z}[u]$ and $\mathbb{Z}$; unit norm, faithfulness ($\ker = \{1\}$), Frobenius–Schur indicators $0$ and $+1$, and full cyclic-power spectrum recovery for all powers of $x, y, z$;
4. **Twisted $(1, 3, 1)$ Group Law, Arbitrary-Order Cone Powers & Deck Bounds (`top`)**: $\det\operatorname{Ad} = 1$ and Killing-form invariance; twisted block multiplication with genuine nonzero coboundaries and cross-term; $16$ exact cone-lift power checks across $m \in \{2, 3, 4, 6\}$ and $p \in \{-3, -1, 1, 2\}$; and orbifold Euler characteristic / anti-symplectic dimension bounds for $k = 1, 2, 3$;
5. **19 true-source physical mutations**: each mutant modifies a single mathematical line in an isolated temporary copy and is killed with its exact named `CHECK:<tag>` failure identically in both `-B -S` and `-B -S -O` modes.

---

## Priority & Attribution Note

- **External Priority Audit (verified 2026-12-27 UTC)**: Across all 14 audited mathematical and AI-preprint registries, no prior or competing proof of Q. Guo's Conjecture ($\operatorname{ldim}_{\mathbb{R}}(\pi_1(\Sigma(2,3,7))) = 10$) or of the tightened upper bound $5$ for orientable Seifert 3-manifolds over closed non-orientable hyperbolic base orbifolds (improving Corollary 3(1)(iii) of `arXiv:2612.33821v1`) was found prior to or after commit `79f830a3136e` (`2026-12-25T18:23:26Z`). Q. Guo's source paper `arXiv:2612.33821v1` (`2026-12-21T01:38:21Z`) is also mirrored on HexagonMath as `hexagon:2612.05284v1` and indexed on aiXiv as `aixiv:2612.08073` / `2612.08993`.
- **Cross-Registry Disambiguation & Classical Precedents**: The earlier uniform bound ($1372$) on graph manifold groups is the HexagonMath preprint `hexagon:2612.04159v1` (sponsored by Wenbiao Liu, `2026-12-19`, distinct from `arXiv:2612.04159v1`). Classical lower-bound precedent excluding $\mathrm{GL}_4$-linearity for certain 3-manifold groups is due to J. O. Button (2014), while general linearity of graph and 3-manifold groups builds on Przytycki–Wise (2018), D. T. Wise (`arXiv:2610.13801`), and X. Wu and S. Ye (`arXiv:2610.17608`).

## References

1. M. Aschenbrenner, S. Friedl, and H. Wilton, *3-Manifold Groups*, EMS Series of Lectures in Mathematics, 2015, Question 7.3.1(2) (p. 121), DOI `10.4171/154`.
2. J. O. Button, *A 3-manifold group which is not four dimensional linear*, J. Pure Appl. Algebra **218** (2014), no. 9, 1604–1619, DOI `10.1016/j.jpaa.2013.12.011`.
3. S. Douba, *Virtually unipotent curves in some non-NPC graph manifolds*, Int. J. Algebra Comput. **33** (2023), no. 5, 1057–1063, DOI `10.1142/S0218196723500455` (`arXiv:2101.07693`, Obs. 1.7).
4. W. M. Goldman, *The symplectic nature of fundamental groups of surfaces*, Adv. Math. **54** (1984), no. 2, 200–225, DOI `10.1016/0001-8708(84)90040-9`.
5. Q. Guo, *Uniform linearity of Seifert manifold groups*, preprint (21 December 2026), `arXiv:2612.33821v1 [math.GT]` (mirrored as `hexagon:2612.05284v1`).
6. W. Liu (sponsor), *Uniform linearity of graph manifold groups*, HexagonMath preprint `hexagon:2612.04159v1` (19 December 2026; distinct from `arXiv:2612.04159v1`).
7. J. Milnor, *On the 3-dimensional Brieskorn manifolds $M(p,q,r)$*, in *Knots, Groups, and 3-Manifolds* (Ann. of Math. Stud. **84**), Princeton Univ. Press, 1975, pp. 175–225, DOI `10.1515/9781400881512-014`.
8. P. Przytycki and D. T. Wise, *Mixed 3-manifolds are virtually special*, J. Amer. Math. Soc. **31** (2018), 319–347; see also D. T. Wise, `arXiv:2610.13801` (2026), and X. Wu and S. Ye, `arXiv:2610.17608` (2026).
9. P. Scott, *The geometries of 3-manifolds*, Bull. London Math. Soc. **15** (1983), no. 5, 401–487, DOI `10.1112/blms/15.5.401`.
10. A. Weil, *Remarks on the cohomology of groups*, Ann. of Math. (2) **80** (1964), no. 1, 149–157, DOI `10.2307/1970495`.

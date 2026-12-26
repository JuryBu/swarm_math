# Rational Singularities of the Rank-2 Incidence Variety: All-Genera $r = 1$ Stratum and a Complete Crepant-Blowup Proof for Hyperelliptic Genus 3

## Abstract

Let $C$ be a smooth projective connected complex curve of genus $g \ge 2$, and let $E$ be a stable vector bundle of rank $2$ and degree $2g - 1$ on $C$. Consider the relative projective-kernel incidence variety $\mathscr{F}_E \to J(C)$ whose fiber over $L \in J(C)$ is $\mathbf{P} H^0(E \otimes L)$, studied by Braverman-Kazhdan (ICM 2022, Conjecture 3.6(3)), Kazhdan-Polishchuk, and Debarre. Using Debarre's normality, LCI, and pure-dimension theorem together with exact all-order local algebra, we establish two main results:

1. **Theorem 1 (All genera, unconditional $r = 1$ stratum).** For *any* smooth projective complex curve $C$ of arbitrary genus $g \ge 2$ and *any* stable rank-$2$ bundle $E$ of degree $2g - 1$, every point $x = (L_0, [s]) \in \mathscr{F}_E$ lying above a base point $L_0 \in J(C)$ with $r = h^1(E \otimes L_0) \le 1$ is either smooth or a rational singularity. While Kazhdan-Polishchuk Lemma 4.18 combined with Debarre Lemma 7 already covers the locus where the nonzero functional $G \to K$ has non-vanishing scalar contraction on $H^0(G)$, Theorem 1 removes that kernel hypothesis completely (including genuine residual bundles such as genus-$3$ extensions $0 \to H \to G \to H(q) \to 0$ with nondegenerate connecting form where both sections vanish under $G \to K$). The proof saturates $s$ into $0 \to A \to G \to B \to 0$, builds an exact all-order two-term model for the derived pushforward, and shows that when the mixed second-order pairing vanishes ($J_0 \subset I$), the connecting map induces a *symmetric* quadratic form of full rank $\operatorname{rk}\delta_e = n \ge 2$, requiring no non-vanishing hypothesis on the scalar-contraction Petri map.
2. **Theorem 2 (All stable bundles on hyperelliptic genus-3 curves).** For *any* hyperelliptic curve $C$ of genus $g = 3$ and *any* stable rank-$2$ bundle $E$ of degree $5$, the entire incidence variety $\mathscr{F}_E$ has only canonical, hence rational, singularities (extending Kazhdan-Polishchuk Lemma 4.28, which covers the $E_{T,p}$ family with $h^0(T+p) = 1$, to all remaining hyperelliptic strata). Combined with Kazhdan-Polishchuk's Theorem 4.34 for non-hyperelliptic curves and Debarre's Theorem 2, this supplies a complete, step-by-step proof of the genus-$3$ case announced by Braverman-Kazhdan. The unique remaining exceptional stratum $A = H$, $B = H(q)$, $(s) = p + q$ (for $\operatorname{rk}\delta_e = 1$) is handled without truncating higher-order Massey/theta terms: a synchronized two-term model of $H \to H(q) \to H(q)|_q$ yields an all-order factorization along the smooth codimension-$2$ center $S = (b_0 = b_1 = 0)$, whose single blowup $\pi: Y \to X$ is crepant ($K_Y = \pi^* K_X$) with reduced simple normal crossing divisor $D' = Y|_T$ on the smooth ambient exceptional threefold $T$, controlling all divisorial valuations via inversion of adjunction and finiteness of exceptional points for fixed $E$.

We also include an independent elementary proof of $r \le 3$ for $g = 4$ (which already follows from Debarre Theorem 2), an upper list of three unhandled $(d, h)$ strata for $g = 4$, an explicit binary-form genus-$6$ realization of $h^0(F) = 5 > \lfloor(6+2)/2\rfloor$ (realizing Debarre Remark 11), and corrected local-model pitfalls (non-normality of $ac^2 - b^k d$ for $k \ge 2$ and strict-positive single-blowup counter-models).

---

## 1. Statements, Invariants, and Priority Boundaries

We work exclusively over $\mathbf{C}$ with smooth projective connected curves $C$ of genus $g \ge 2$ and rank-$2$ bundles. Throughout, "rational" refers strictly to rational singularities, not rationality of the variety.

**Literature and priority boundaries.**
- **Braverman-Kazhdan** (`arXiv:2112.08139v2`, p. 9, Conjecture 3.6; ICM 2022 DOI `10.4171/ICM2022/167`) formulate the conjecture that $\mathscr{F}_E$ has rational singularities; the parenthetical remark immediately preceding Conjecture 3.6 announces genera $2$ and $3$ without a non-hyperelliptic restriction, without giving a detailed proof. Theorem 2 supplies a complete, checkable proof of that announced genus-$3$ result rather than a first announcement, and we make no absolute claim about unpublished literature.
- **Debarre** (`arXiv:2411.02069`, Theorem 2, Propositions 3-4, Lemma 7, and Remark 11) proves for every stable rank-$2$ bundle $E$ of degree $2g - 1$ that $\mathscr{F}_E$ is irreducible, normal, local complete intersection (LCI), pure-dimensional of dimension $g$, globally smooth for a general stable bundle $E$ (Proposition 4), and satisfies the expected-codimension condition on $B_1(E)$ everywhere (Lemma 7). Because the fiber $\mathbf{P}^r$ is a proper closed subset of the irreducible $g$-fold $\mathscr{F}_E$, Debarre's Theorem 2 already implies $r \le g - 1$ for every $g \ge 2$ (including $g = 3, 4$), and Debarre's Remark 11 already implies the existence of hyperelliptic bundles attaining $r = g - 1$ (in particular $r = 5$ at $g = 6$).
- **Kazhdan-Polishchuk** (`arXiv:2408.10551v3`, Section 4: Lemmas 4.4, 4.17, 4.18, 4.23, 4.24, 4.28 and Theorems 4.20, 4.34) already prove: (i) via Lemma 4.18 + Debarre Lemma 7, rationality at every $r = 1$ point where the nonzero functional $G \to K$ satisfies $h^0(\ker(G \to K)) \le 1$ (i.e. non-vanishing scalar contraction on $H^0(G)$); (ii) via Theorem 4.20, genus $2$; (iii) via Lemmas 4.23-4.24(ii), the classification of $r > 1$ bundles in genus $3$ (proving $r = 2$ there); (iv) via Lemma 4.28, rationality for the $E_{T,p}$ family with $h^0(T+p) = 1$ (including on hyperelliptic curves); and (v) via Theorem 4.34, non-hyperelliptic genus $3$. Relative to these published results, Theorem 1 resolves the genuinely non-vacuous $r = 1$ zero-contraction residual locus (witnessed already in genus $3$ by a stable extension $0 \to H \to G \to H(q) \to 0$ with nonsingular symmetric connecting form, where $h^0(G) = h^0(H) = 2, r = 1$ and both sections vanish under $G \to K$), and Theorem 2 closes the entire hyperelliptic genus-$3$ locus.
- **Adjunction and canonical vs. rational singularities.** In characteristic $0$, a normal Gorenstein variety (in particular, a normal LCI variety) has rational singularities if and only if it has canonical singularities (by Grothendieck duality on a resolution and Grauert-Riemenschneider vanishing). In Section 6 we invoke Kawakita's inversion of adjunction (`arXiv:math/0511254`; analytic form in Fujino, Theorem 1.1) strictly on a smooth ambient space along a smooth Cartier divisor, followed by forward adjunction to a normal Cartier hypersurface.

**Saturated section invariants.** Fix a point $x = (L_0, [s]) \in \mathscr{F}_E$, set $G = E \otimes L_0$ ($\deg G = 2g - 1$) and $K = \omega_C$, and translate the Jacobian $J = J(C)$ so that $L_0$ sits at $0 \in J$. Saturating the nonzero section $s: \mathcal{O}_C \to G$ gives a short exact sequence of vector bundles
$$
0 \longrightarrow A = \mathcal{O}_C(D) \longrightarrow G \longrightarrow B \longrightarrow 0, \qquad d = \deg D \le g - 1, \quad \deg B = 2g - 1 - d,
$$
where $D = (s)$ is the exact zero divisor of $s$ (stability of $G$ gives $d \le g - 1$). We denote by $s$ also the canonical section of $A$. Set
$$
r = h^1(G), \quad k = h^0(A), \quad m = h^1(A), \quad n = h^0(B), \quad h = h^1(B),
$$
and let $\delta_e: H^0(B) \to H^1(A)$ be the connecting homomorphism of the extension class $e \in \mathrm{Ext}^1(B, A)$. Riemann-Roch and the long exact sequence yield
$$
m = k + g - 1 - d, \qquad n = g - d + h, \qquad r = h + m - \operatorname{rk}\delta_e, \qquad r + 1 = k + n - \operatorname{rk}\delta_e.
$$
Crucially, the minimal embedding codimension of $\mathscr{F}_E$ at $x$ is $h = h^1(B)$, **not** necessarily $r = h^1(G)$.

---

## 2. Exact All-Order Local Ring at an Arbitrary Point

Choose a Poincaré line bundle $\mathcal{P}$ on $C \times J$ near $0 \in J$. For $T \in \{A, B, G\}$, pick a single sufficiently ample effective divisor $N$ on $C$ such that $H^1(C, T \otimes \mathcal{P}_t(N)) = 0$ near $t = 0$. Pushing forward $0 \to T \otimes \mathcal{P} \to T \otimes \mathcal{P}(N) \to T \otimes \mathcal{P}(N)|_N \to 0$ yields a two-term complex of free $\mathcal{O}_{J,0}$-modules in degrees $0$ and $1$ representing $R\pi_*(T \otimes \mathcal{P})$. Splitting off contractible summands (invertible sub-blocks at $t = 0$) via analytic row and column operations gives minimal matrices $U(t)$ ($m \times k$) for $A$ and $V(t)$ ($h \times n$) for $B$, both vanishing at $t = 0$.

A morphism $B^\bullet \to A^\bullet[1]$ between two-term free models concentrated in degrees $0, 1$ lifts to a chain representative (since a bounded free complex is $K$-projective over $\mathcal{O}_{J,0}$) whose sole possibly nonzero component is a matrix $M(t): B^0 \to A^1$ with $M(0) = \delta_e$. Note that $M(t)$ is not uniquely determined on the nose by the derived morphism: any two chain representatives differ by a chain homotopy $U(t)L(t) + R(t)V(t)$ (with signs absorbed into $L, R$), and applying the corresponding invertible upper-triangular source and target shears $\binom{I\ L}{0\ I}$ and $\binom{I\ -R}{0\ I}$ to the block differential realizes this exact shift. Hence the resulting kernel functors are **naturally isomorphic via convergent analytic coordinate changes** (fixing the $A$-summand section at $t = 0$). Equivalently, splitting the short exact sequence degreewise for the same $N$ (using $R^1\pi_* A(N) = 0$) and performing convergent unit cancellations yields an exact two-term free model for $R\pi_*(G \otimes \mathcal{P})$ with differential
$$
\begin{pmatrix} U(t) & M(t) \\ 0 & V(t) \end{pmatrix}, \qquad M(0) = \delta_e,
$$
where every entry is an actual convergent local holomorphic function on $(J, 0)$, with **no** higher-order terms discarded.

Over any local Artin $\mathbf{C}$-algebra, a lift of $x = (L_0, [s])$ is a generator of a rank-$1$ free direct summand of the ambient degree-$0$ module lying in the kernel and reducing to $(s, 0)$ modulo the maximal ideal, taken modulo units. Choosing a basis of $H^0(A)$ starting with $s$, the first $A$-coordinate reduces to a nonzero scalar and is therefore a unit over any Artin base, hence can be normalized uniquely to $1$. Therefore the completed local ring $\widehat{\mathcal{O}}_{\mathscr{F}_E, x}$ is **exactly**
$$
\mathbf{C}[[t_1, \dots, t_g, z_1, \dots, z_{k-1}, b_1, \dots, b_n]] \Big/ \bigl(U(t)(1, z)^t + M(t)b,\; V(t)b\bigr). \tag{1}
$$
To compute the linear terms, twisting transition functions by $1 + \epsilon \tau_{ij}$ gives the first-order obstruction $[\tau_{ij} a]$ to extending a section $a$, so $dU(t)(a) = t \cup a$ and $dV(t)(b) = t \cup b$, whose Serre duals are the multiplication (Petri) maps. The linear map $t \mapsto t \cup s: H^1(\mathcal{O}_C) \to H^1(A)$ is surjective because its dual is multiplication by the nonzero section $s: H^0(K A^{-1}) \hookrightarrow H^0(K)$. By the analytic implicit function theorem, the top $m$ equations in (1) eliminate $m$ of the base coordinates $t_i$ **exactly** in a small complex-analytic neighborhood of $x$, leaving $h$ equations in a smooth $(g + h)$-dimensional ambient space whose linear terms all vanish. Since $\mathscr{F}_E$ is pure-dimensional of dimension $g$ (Debarre), these $h$ equations form a regular sequence (for $h = 0$, $x$ is smooth). All implicit-function eliminations take place in the convergent analytic category, so analytic inversion of adjunction applies directly without assuming algebraization of formal deformations.

---

## 3. Complete Second-Order Pairing for $h = 1$ and Proof of Theorem 1

Assume $h = h^1(B) = 1$, and fix a nonzero Serre-dual map $\alpha: B \to K$ with zero divisor $P = (\alpha)$ of degree $\deg P = d - 1$ and $h^0(\mathcal{O}_C(P)) = 1$. Inside $H^0(K)$, consider the two subspaces
$$
I = s H^0(K A^{-1}) = H^0(K(-D)), \qquad J_0 = \alpha H^0(B) = H^0(K(-P)).
$$
After eliminating the top $m$ equations in (1), let $p \in I^\perp \subset H^1(\mathcal{O}_C)$ parametrize the remaining base tangent directions. To first order, the original base tangent vector is $t = p + t_b$, where $t_b \cup s = -\delta_e(b)$ determines $t_b$ linearly in $b$ (the variable $z$ does not enter to first order since $U(0) = 0$). Up to a nonzero scalar, the exact quadratic part of the remaining hypersurface equation in (1) is
$$
Q(p, z, b) = \langle p + t_b,\, \alpha b \rangle. \tag{2}
$$
This uses only first derivatives of $U, V$ yet gives the **exact** degree-$2$ homogeneous part of the true local hypersurface equation.

- **Case 1: $J_0 \not\subset I$.** Then there exist $p \in I^\perp$ and $b \in H^0(B)$ with $\langle p, \alpha b \rangle \ne 0$, while $Q$ has no pure $p^2$-term. Restricted to the $2$-plane $\mathrm{span}(p, b)$, the Hessian of $Q$ has a nondegenerate $2 \times 2$ block $\binom{0\ c}{c\ *}$ with determinant $-c^2 \ne 0$. By the analytic Morse/splitting lemma, in suitable local holomorphic coordinates the hypersurface equation takes the form $uv + f(\text{remaining variables}) = 0$. If $f$ has a nonzero linear term then $x$ is smooth; $f \equiv 0$ is impossible since $uv = 0$ is reducible, contradicting analytic local normality of the normal complex algebraic variety $\mathscr{F}_E$. Choosing a generic line through the origin in the remaining parameter space along which the leading homogeneous part of $f$ does not vanish gives a surface section $uv = \tau^j \cdot (\text{unit})$ (an $A_{j-1}$ rational double point, or smooth if $j = 1$). Releasing the transverse linear coordinates one at a time gives flat Cartier deformations over smooth $1$-dimensional bases (each coordinate is a non-zero-divisor because $uv$ is present), so Elkik's deformation theorem for rational singularities (equivalently Kazhdan-Polishchuk Lemma 4.17(i)) proves that $x$ is a rational singularity. Note that this requires only $\operatorname{rk}(\mathrm{Hess}\,Q) \ge 2$, not that the hypersurface be a quadratic cone.
- **Case 2: $J_0 \subset I$ and $k = 2$.** Then $\dim J_0 = n = g - d + 1$ and $\dim I = m = k + g - 1 - d = g - d + 1$, so $J_0 = I$. Hence dividing by $s$ gives a well-defined isomorphism
$$
j : H^0(B) \xrightarrow{\;\sim\;} H^0(K A^{-1}), \qquad j(b) = \frac{\alpha b}{s}.
$$
For any $b, c \in H^0(B)$, the product $b \cdot j(c) = c \cdot j(b)$ holds in $H^0(B \otimes K A^{-1})$ (check over the function field and extend by torsion-freeness). Therefore, using $t_b \cup s = -\delta_e(b)$, the bilinear form
$$
\langle t_b,\, \alpha c \rangle = \langle t_b,\, s\, j(c) \rangle = \langle t_b \cup s,\, j(c) \rangle = -\langle \delta_e(b),\, j(c) \rangle = -\langle e,\, b \cdot j(c) \rangle
$$
is **symmetric** in $(b, c)$! Consequently, $Q(p, z, b) = -\langle \delta_e(b), j(b) \rangle$ is a genuine symmetric quadratic form on $H^0(B)$ whose Hessian rank equals $\operatorname{rk}\delta_e$ (with no cancellation under symmetrization). Whenever $\operatorname{rk}\delta_e \ge 2$, the splitting lemma and Case 1 again yield a rational singularity.

**Proof of Theorem 1.** If $r = 0$, then $h \le r = 0$, so $x$ is smooth. Suppose $r = 1$. From the long exact sequence, $h \le r = 1$. If $h = 0$, $x$ is smooth. If $h = 1$ and $J_0 \not\subset I$, Case 1 applies. If $h = 1$ and $J_0 \subset I$, comparing dimensions gives $g - d + 1 = \dim J_0 \le \dim I = k + g - 1 - d$, so $k \ge 2$; on the other hand $k = h^0(A) \le h^0(G) = r + 1 = 2$, forcing $k = 2$. Then $h^0(G) = h^0(A)$ forces $\delta_e: H^0(B) \to H^1(A)$ to be injective, so $\operatorname{rk}\delta_e = n = g - d + 1 \ge 2$ (as $d \le g - 1$). Case 2 applies and gives a rational singularity. Notice that the scalar-contraction Petri map of $G$ can be identically zero here (unlike in Kazhdan-Polishchuk Lemma 4.18, where $h^0(\ker(G \to K)) \le 1$ is required); we never assume it has rank $\ge 2$. $\square$

---

## 4. Exhaustive Genus-3 Analysis and Finiteness of Exceptional Points

Now let $g = 3$ and $C$ be hyperelliptic with hyperelliptic pencil $H$ ($\deg H = 2, h^0(H) = 2, K = 2H$) and involution $\iota$. Let $F = G^\vee \otimes K$ ($\deg F = 3, h^0(F) = r$).

**Bundle stratification (for completeness).** For $r = 1$, saturating the unique section of $F$ gives $0 \to \mathcal{O}(T) \to F \to Q \to 0$ with $t = \deg T \in \{0, 1\}$, $\deg Q = 3 - t$, subject to injectivity of $H^0(Q) \to H^1(\mathcal{O}(T))$ and non-vanishing of $e|_{Q(-R)}$ for all effective $R$ of degree $\le 1 - t$ (stability). For $r \ge 2$, Kazhdan-Polishchuk Lemma 4.23-4.24(ii) yields precisely two families (we verify exhaustiveness directly: two independent sections of $F$ cannot be generically dependent without sitting in a line subbundle of degree $\le 1$, impossible; their determinant is a nonzero section of $\det F$ of degree $3$, so some linear combination vanishes at a point $p$, giving a quotient $G \to K(-p)$ with kernel $A'$ of degree $2$; either $h^0(A') = 1$ giving $A' = K(-T)$ with $\deg T = 2, h^0(T) = 1$ and $e$ splitting on $K(-p-T)$, or $h^0(A') = 2$ giving $A' = H, K(-p) = H(q)$ ($q = \iota p$) and $e \in H^1(\mathcal{O}(-q)) \simeq H^0(K)^* \simeq (\mathrm{Sym}^2 H^0(H))^*$ of rank $1$). In both families $r = 2$, and every non-split extension is stable because any destabilizing line subbundle of degree $\ge 3$ must project isomorphically onto the degree-$3$ quotient. In particular $r \le 2$ unconditionally for every stable degree-$5$ bundle on any genus-$3$ curve.

**Exhaustive check of all sections $s$ in any bundle fiber.** Regardless of which family $G$ belongs to, the zero divisor $D = (s)$ has $d \in \{0, 1, 2\}$, and the point $x$ is controlled by $h = h^0(K B^{-1})$:
- $d = 0$: $\deg(K B^{-1}) = 4 - 5 = -1$, so $h = 0$ (smooth).
- $d = 1$: $\deg(K B^{-1}) = 0$; non-smooth requires $h = 1$, hence $P = 0$ and $J_0 = H^0(K)$. Since $|K|$ is base-point-free and $D$ is a single point, $I = H^0(K(-D)) \subsetneq H^0(K) = J_0$, so Section 3 Case 1 applies.
- $d = 2$: $\deg(K B^{-1}) = 1$; non-smooth requires $h = 1$, hence $P = p$ is a single point and $B = K(-p) = H(q)$ with $q = \iota p$. Because $K = 2H$ and $|H|$ is base-point-free, the **base locus** of $J_0 = H^0(K(-p)) = H^0(H(q))$ inside $H^0(K)$ is precisely $p + q = p + \iota p$ (including $2p$ when $p$ is a Weierstrass point). Thus $J_0 \subset I = H^0(K(-D))$ implies $D \le p + q$, and since $\deg D = 2$, we must have $D = p + q$!

Hence the **unique** stratum not already proved rational by Section 3 is
$$
A = H, \qquad B = H(q), \qquad q = \iota p, \qquad (s) = p + q. \tag{3}
$$
Here $h = 1$ always, while $\operatorname{rk}\delta_e$ may be $2$ ($r = 1$, already covered by Theorem 1) or $1$ ($r = 2$, the sole remaining hyperelliptic genus-$3$ case requiring Sections 5-6). The argument in Sections 5-6 handles both ranks uniformly without assuming any genericity of the kernel of $\delta_e$.

**Lemma 4.1 (Finiteness of exceptional points for fixed $E$).** For any fixed stable rank-$2$ bundle $E$ of degree $5$ on a hyperelliptic genus-$3$ curve $C$, the set of points $x = (L_0, [s]) \in \mathscr{F}_E$ satisfying (3) is **finite**.

**Proof.** Any such point yields a degree-$2$ line subbundle $A_0 = H \otimes L_0^{-1} \subset E$. If no such subbundle exists, the set is empty. Otherwise fix one such subbundle $A_* \subset E$ with quotient $B_* = E/A_*$ ($\deg B_* = 3$) and nonzero extension class $e_* \in H^1(A_* B_*^{-1}) \simeq H^0(K B_* A_*^{-1})^*$. Any other degree-$2$ line subbundle $A_0 \subset E$ with distinct image projects onto $B_*(-w)$ for some point $w \in C$; lifting $B_*(-w) \hookrightarrow B_*$ to $E$ is equivalent to $e_*$ mapping to $0$ in $H^1(A_* B_*^{-1}(w))$, which by Serre duality says that $e_*$ lies on the evaluation line $\mathrm{ev}_w \in \mathbf{P} H^0(K B_* A_*^{-1})^*$. Since evaluation at a base point is zero (and $e_* \ne 0$), removing the fixed part of $|K B_* A_*^{-1}|$ (a degree-$5$ line bundle, hence $h^0 = 3$ by Riemann-Roch, mobile dimension $2$) yields a nonconstant morphism from $C$ to a projective space, so the fiber over $[e_*]$ is finite. Thus only finitely many isomorphism classes $A_0$ can occur. For each such $A_0$, $L_0 = H \otimes A_0^{-1}$ is uniquely determined; moreover $h^0(E \otimes A_0^{-1}) = 1$ (from $0 \to \mathcal{O}_C \to E A_0^{-1} \to B_0 A_0^{-1} \to 0$ with $\deg(B_0 A_0^{-1}) = 1$: if $h^0(B_0 A_0^{-1}) = 0$ this is immediate, while if $B_0 A_0^{-1} \simeq \mathcal{O}_C(w)$ then the connecting map sends the unique section of $\mathcal{O}_C(w)$ to the image of $e_0 \ne 0$ under the isomorphism $H^1(\mathcal{O}_C(-w)) \xrightarrow{\sim} H^1(\mathcal{O}_C)$). Finally $q$ is uniquely determined by $B/H = \mathcal{O}_C(q)$ and $(s) = p + q$ fixes $[s]$. Hence the exceptional set in $\mathscr{F}_E$ is finite. $\square$

---

## 5. Synchronized All-Order Local Model and Crepant Blowup

At an exceptional point $x$ of type (3), choose a basis $(s, y)$ of $H^0(H)$, and identify $H^0(H(q)) = H^0(H)$ via the canonical inclusion $H \hookrightarrow H(q)$ (since $h^0(H(q)) = 2$ by Riemann-Roch and $h^1(H(q)) = h^0(H(-q)) = 1$). Rather than choosing independent two-term complexes for $A = H$ and $B = H(q)$, we model the exact sequence
$$
0 \longrightarrow H \otimes \mathcal{P} \longrightarrow H(q) \otimes \mathcal{P} \longrightarrow (H(q)|_q) \otimes \mathcal{P}|_{\{q\} \times J} \longrightarrow 0
$$
**simultaneously** over $(J, 0)$ using the same ample divisor $N$ (with $q \notin \mathrm{supp}\,N$). The degree-$1$ terms on $N$ are isomorphic, while the cokernel in degree $0$ is the invertible evaluation-at-$q$ bundle on the base. Canceling the **same** contractible identity blocks from both complexes (and subtracting their pivot-row entries from the extra column) produces minimal $2 \times 2$ presentation $U_0(t)$ for $A = H$ together with augmented $2 \times 3$ presentation $(U_0(t) \mid w(t))$ for $B = H(q)$, where $w(0) \ne 0$ spans $\ker(H^1(H) \to H^1(H(q)))$ since $H^0(H) \xrightarrow{\sim} H^0(H(q))$ at $t = 0$.

To keep the linear terms unchanged by subsequent variable row operations, we perform the **constant** residue basis choice first: choose the constant row basis of $H^1(H)$ dual to $(s, y)$ (since $\ker(H^1(H) \to H^1(H(q)))^\perp = H^0(H(-q)) = \mathbf{C} \cdot s$, the first coordinate $w_1(0) = 0$ while $w_2(0) \ne 0$) and rescale the extra-column generator so that $w(0) = (0, 1)^t$. Because $w_2(t)$ is a unit in $\mathcal{O}_{J,0}$, the variable analytic row change with matrix
$$
P(t) = \begin{pmatrix} 1 & -w_1(t)/w_2(t) \\ 0 & 1/w_2(t) \end{pmatrix}, \qquad P(0) = I_2,
$$
straightens $w(t)$ to $(0, 1)^t$ identically. Applying $P(t)$ simultaneously to both complexes, subtracting the lower row times the extra column from each of the first two columns of $(P U_0 \mid (0, 1)^t)$ leaves the **upper row unchanged**, and splitting off the terminal unit pivot $(0, 1)^t$ leaves the exact all-order minimal models
$$
U(t) = \begin{pmatrix} a(t) & b(t) \\ c(t) & d'(t) \end{pmatrix}, \qquad V(t) = \bigl(a(t),\; b(t)\bigr), \tag{4}
$$
with the inherited basis $(s, y)$ of $H^0(H(q))$ at $t = 0$ intact. Now representing the extension $0 \to H \to G \to H(q) \to 0$ with these fixed endpoint models yields a chain representative $M(t)$ as in Section 2 without disturbing either $U(t)$ or $V(t)$. Because $U_0(0) = 0$ and $P(0) = I_2$, differentiation gives $d(P U_0)_0 = P(0)\, d(U_0)_0 = d(U_0)_0$, so choosing local coordinates $x_0, x_1, x_2$ on $(J, 0)$ dual to the basis $(s^2, sy, y^2)$ of $H^0(K) = \mathrm{Sym}^2 H^0(H)$, Section 2 gives
$$
a = x_0 + O(t^2), \qquad b = x_1 + O(t^2), \qquad c = x_1 + O(t^2), \qquad d' = x_2 + O(t^2). \tag{5}
$$
In particular, $(a, c, d')$ is a local analytic coordinate system on $(J, 0)$ and $b - c \in (a, c, d')^2$. **We do not assume $b = c$ identically or that theta functions are purely quadratic.**

The exact local equations (1) are
$$
\begin{pmatrix} a(t) & b(t) \\ c(t) & d'(t) \end{pmatrix} \begin{pmatrix} 1 \\ z \end{pmatrix} + M(t) \begin{pmatrix} b_0 \\ b_1 \end{pmatrix} = 0, \qquad a(t) b_0 + b(t) b_1 = 0. \tag{6}
$$
Use the first two equations to eliminate $(a, c)$ exactly, obtaining a smooth $4$-dimensional ambient space $W$ with analytic coordinates $(\lambda = d', z, b_0, b_1)$, inside which $X = \mathscr{F}_E$ is the hypersurface defined by $F(\lambda, z, b_0, b_1) = a b_0 + b b_1 = 0$.

Consider the smooth codimension-$2$ center $S = (b_0 = b_1 = 0) \subset W$. Clearly $S \subset X$ (geometrically, sections projecting to $0$ in $H(q)$). On $S$, the first two equations of (6) read
$$
a|_S = -b|_S \cdot z, \qquad c|_S = -\lambda z.
$$
Because $t = 0$ solves these two equations identically along $\lambda = 0$ for every $z$, and the implicit function theorem gives a unique solution near $\lambda = 0$, every coordinate function of $t$ (namely $a, c, d'$) restricted to $S$ is divisible by $\lambda$ in $\mathbf{C}\{\lambda, z\}$. Therefore the quadratic remainder $(b - c)|_S \in (a|_S, c|_S, \lambda)^2$ is divisible by $\lambda^2$, giving the **exact all-order factorization**
$$
b|_S = c|_S + (b - c)|_S = \lambda\bigl[-z + \lambda H(\lambda, z)\bigr] \tag{7}
$$
for a convergent power series $H(\lambda, z) \in \mathbf{C}\{\lambda, z\}$. In particular $b|_S \not\equiv 0$, and the leading term of $F = a b_0 + b b_1$ modulo $I_S^2$ has coefficients $(a|_S, b|_S) = (-z b|_S, b|_S)$, which is not identically zero along $S$. Thus **$X$ has exact multiplicity $1$ along the generic point of $S$**.

Now let $\pi_W : \widetilde{W} \to W$ be the blowup along the smooth codimension-$2$ center $S$, with smooth exceptional divisor $T \subset \widetilde{W}$, let $Y \subset \widetilde{W}$ be the strict transform of $X$, $\pi: Y \to X$ the induced birational morphism, and $D' = Y \cap T$ the scheme-theoretic restriction of $T$ to $Y$. On the two standard affine charts:
- **Chart 1:** $(b_0, b_1) = (u, uv)$. Eliminating $a, c$ via (6) and dividing $a b_0 + b b_1 = 0$ by $u$ once gives the strict transform equation $\widetilde{F}_1 = a + b v = 0$. Its restriction to $u = 0$ (the smooth $3$-dimensional chart $(\lambda, z, v)$ of $T$) is $a|_S + b|_S v = b|_S(v - z)$, i.e.
$$
\lambda\bigl[-z + \lambda H(\lambda, z)\bigr](v - z) = 0. \tag{8a}
$$
- **Chart 2:** $(b_0, b_1) = (uv, u)$. Dividing by $u$ once gives $\widetilde{F}_2 = a v + b = 0$, whose restriction to $u = 0$ is $a|_S v + b|_S = b|_S(1 - v z)$, i.e.
$$
\lambda\bigl[-z + \lambda H(\lambda, z)\bigr](1 - v z) = 0. \tag{8b}
$$

Because neither $\widetilde{F}_1|_{u=0}$ nor $\widetilde{F}_2|_{u=0}$ vanishes identically, $u$ divides $F$ exactly once (no vertical spurious components), and $(u, \widetilde{F}_i)$ is a regular sequence in each chart. On the fiber over $x = (0, 0, 0, 0)$:
- In Chart 1, the three factors $\lambda$, $-z + \lambda H(\lambda, z)$, and $v - z$ meet at $(\lambda, z, v) = (0, 0, 0)$ with differentials $d\lambda$, $-dz + H(0,0)d\lambda$, and $dv - dz$, which are linearly independent; all other points of the fiber lie on at most two factors intersecting transversely;
- In Chart 2 near $v = 0$ (the point at infinity of the fiber), $1 - vz = 1$ is a unit and the two factors $\lambda$, $-z + \lambda H$ meet transversely.

Hence **$D' = Y|_T$ is a reduced simple normal crossing (SNC) divisor on the smooth exceptional threefold $T$** in an open neighborhood of $\pi^{-1}(x)$ (note that this is SNC on $T$, not an assertion that $Y$ itself is smooth or a resolution of $X$).

---

## 6. Controlling All Divisorial Valuations and Proof of Theorem 2

**Proof of Theorem 2.** Keep the notation of Section 5.
1. **Normality and crepancy of $\pi: Y \to X$.** Away from $D'$, $Y \setminus D' \simeq X \setminus S$ is normal (Debarre). Along every irreducible component of $D'$, equation (8) shows $D' = Y|_T$ is reduced, so $\widetilde{F}_i|_{u=0}$ has a nonzero gradient at the generic point of each component of $D'$; hence $Y$ is smooth at the generic point of every component of $D'$. Being a hypersurface in the smooth $4$-fold $\widetilde{W}$, $Y$ is $S_2$ and $R_1$, hence **normal** by Serre's criterion. Because $S \subset W$ is smooth of codimension $2$, $K_{\widetilde{W}} = \pi_W^* K_W + T$, and because $\operatorname{mult}_S(X) = 1$, $\pi_W^* X = Y + T$. By adjunction on $\widetilde{W}$ and $W$,
$$
K_Y = (K_{\widetilde{W}} + Y)|_Y = (\pi_W^*(K_W + X))|_Y = \pi^* K_X.
$$
Thus $\pi: Y \to X$ is **crepant**.
2. **All valuations centered in $\pi^{-1}(x)$.** Since $(T, Y|_T) = (T, D')$ is a reduced SNC pair in a neighborhood of $\pi^{-1}(x)$ inside the smooth ambient $3$-fold $T$, the pair $(T, D')$ is log canonical (lc) near $\pi^{-1}(x)$. Applying Kawakita's inversion of adjunction (in its analytic form) to the smooth Cartier divisor $T \subset \widetilde{W}$ yields that $(\widetilde{W}, T + Y)$ is lc in a neighborhood of $\pi^{-1}(x)$. Now applying forward adjunction from the smooth $4$-fold $\widetilde{W}$ to the normal Cartier hypersurface $Y$ (the different of $T|_Y$ is simply $D'$) yields that $(Y, D')$ is lc near $\pi^{-1}(x)$. Therefore, for every prime divisor $P$ over $Y$ whose center on $Y$ is contained in $\pi^{-1}(x) \subset D'$, we have $\mathrm{ord}_P(D') \ge 1$ and $a(P; Y, D') \ge -1$, whence by crepancy
$$
a(P; X, 0) = a(P; Y, 0) = a(P; Y, D') + \mathrm{ord}_P(D') \ge -1 + 1 = 0.
$$
3. **All valuations centered elsewhere on $X$.** By Lemma 4.1, the set $\Sigma_E \subset X = \mathscr{F}_E$ of exceptional points of type (3) is **finite**. Choose disjoint analytic neighborhoods around the points of $\Sigma_E$. Let $P$ be any prime divisor over $X$ with center $Z = c_X(P) \subset X$. If $Z \not\subset \Sigma_E$, then the generic point of $Z$ lies in the open locus $X \setminus \Sigma_E$, which is already known to have only canonical (rational) singularities by Section 3 and Section 4; hence $a(P; X, 0) \ge 0$. If $Z \subset \Sigma_E$, then $Z = \{x\}$ is a single closed point of $\Sigma_E$; by properness of $\pi: Y \to X$, the center of $P$ on $Y$ lies inside $\pi^{-1}(x)$, so Step 2 gives $a(P; X, 0) \ge 0$.

Thus every prime divisor over $X$ has discrepancy $\ge 0$, so $X = \mathscr{F}_E$ has canonical singularities everywhere. Because $\mathscr{F}_E$ is normal and LCI (hence Gorenstein), it has rational singularities everywhere. $\square$

---

## 7. Genus 4, Remaining Narrow Strata, and a Genus-6 Counter-Calibration

**Proposition 7.1 (Elementary verification of $r \le 3$ for $g = 4$).** On any smooth projective curve $C$ of genus $4$ and any stable rank-$2$ bundle $E$ of degree $7$, $r = h^1(G) \le 3$ at every $L_0 \in J(C)$. *(Priority note: $r \le g - 1$ for every $g \ge 2$ already follows immediately from Debarre Theorem 2 because the fiber $\mathbf{P}^r$ is a proper closed subset of the irreducible $g$-fold $\mathscr{F}_E$; we include the short direct argument below as an independent elementary verification.)*

**Proof.** Let $F = G^\vee \otimes K$ ($\deg F = 5, h^0(F) = r$). Suppose for contradiction that $h^0(F) \ge 4$, and pick a $4$-dimensional subspace $V \subset H^0(F)$.
- If no line subbundle of $F$ contains a $2$-dimensional subspace of $V$, then the decomposable locus $\mathrm{Gr}(2, V) \subset \mathbf{P}(\bigwedge^2 V) \simeq \mathbf{P}^5$ (dimension $4$) does not meet $\mathbf{P}\ker(\bigwedge^2 V \to H^0(\det F))$. By projective dimension counting, $\dim \operatorname{im}(\bigwedge^2 V \to H^0(\det F)) \ge 5$; however $\deg(\det F) = 5$, so Clifford's theorem and Riemann-Roch give $h^0(\det F) \le 3$, contradiction.
- If some line subbundle $L' \subset F$ satisfies $h^0(L') \ge 2$, stability forces $\deg L' \le 2$, so $C$ is hyperelliptic and $L' = H$. The quotient $Q = F/H$ has degree $3$. To obtain $h^0(F) \ge 4$, we must have $h^0(Q) = 2$ and $\delta = 0: H^0(Q) \to H^1(H)$. On a hyperelliptic genus-$4$ curve, any degree-$3$ line bundle having a pencil of sections has the form $H(q)$ (otherwise a base-point-free $g^1_3$ together with $|H|$ would give a birational map to a curve of bidegree $(2, 3)$ in $\mathbf{P}^1 \times \mathbf{P}^1$, of arithmetic genus $2 < 4$). Thus $Q = H(q)$ and $e \in H^1(\mathcal{O}_C(-q))$. From $0 \to \mathcal{O}_C(-q) \to \mathcal{O}_C \to \mathcal{O}_q \to 0$, surjectivity of $H^0(\mathcal{O}_C) \to H^0(\mathcal{O}_q)$ induces an isomorphism $H^1(\mathcal{O}_C(-q)) \xrightarrow{\sim} H^1(\mathcal{O}_C) \simeq H^0(K)^*$. The connecting pairing $H^0(H) \otimes H^0(K H^{-1}) = H^0(H) \otimes H^0(2H) \to H^0(3H) = H^0(K)$ is surjective (multiplication of binary linear and quadratic forms spans binary cubics). Hence the nonzero functional $e \in H^0(K)^*$ cannot annihilate $H^0(H) \cdot H^0(2H) = H^0(K)$, contradicting $\delta = 0$. $\square$

**Upper list of unhandled $g = 4$ strata.** By Section 3, $h = 0$ (including $d = 0$) and $d = 1, h = 1$ (since $|K|$ is base-point-free) are already rational, as is the entire $r \in \{0, 1\}$ locus by Theorem 1. Exhausting $(d, h)$ with $d \in \{2, 3\}$ yields an upper list of three unhandled numerical types (neither claiming realizability of every tuple nor asserting any non-canonical point exists in them):
1. $d = 2, h = 1$ (hyperelliptic only): on a non-hyperelliptic genus-$4$ curve, the canonical map separates length-$2$ subschemes, so $H^0(K(-p))$ has base locus $p$ only and $J_0 \not\subset I$. On hyperelliptic $C$, $D = p + \iota p$ leaves $k = 2, m = n = 3$, $r = 4 - \operatorname{rk}\delta_e$; $\operatorname{rk}\delta_e \ge 2$ is handled by Section 3 Case 2, leaving only $r = 3, \operatorname{rk}\delta_e = 1$.
2. $d = 3, h = 1$: $P$ is immobile of degree $2$; $J_0 \subset I$ forces $k = 2$ (Clifford excludes $k = 3$), $m = n = 2$, $I = J_0$, and $\operatorname{rk}\delta_e \le 1$, i.e. $r \in \{2, 3\}$ (on non-hyperelliptic $C$, both $A$ and $K/A$ are base-point-free $g^1_3$'s and $I = J_0 \iff P \le D$, covering both rulings of a smooth canonical quadric and a quadric cone).
3. $d = 3, h = 2$ (hyperelliptic only): possible only when $\mathcal{O}(P) = H$ and $B = K/H = 2H$, giving two local obstruction equations and $r \in \{2, 3\}$.

**Explicit genus-6 realization (matching Debarre Remark 11).** On a hyperelliptic curve of genus $g = 6$ ($K = 5H$), consider a non-split extension $0 \to 2H \to F \to 2H(p) \to 0$ with $e \in H^1(\mathcal{O}_C(-p)) \simeq H^0(5H)^*$ taking the top coefficient $[x^5]$ of binary quintics. Since $h^0(3H(-p)) = 3$ (Riemann-Roch), $h^0(2H(p)) = 3 = h^0(2H)$, and the connecting pairing $H^0(2H) \otimes H^0(3H) \to H^0(5H)$ composed with $[x^5]$ has rank $1$. Thus $h^0(F) = 3 + 3 - 1 = 5$. Because the subbundle and quotient have adjacent degrees $4$ and $5$, any destabilizing line subbundle of degree $\ge 5$ must map isomorphically onto $2H(p)$, splitting $e$; hence $F$ is stable of degree $9$ with $h^0(F) = 5 > \lfloor(6+2)/2\rfloor = 4$ (dualizing gives $G = F^\vee K$ of degree $11$ with $h^1(G) = 5$, providing an explicit binary-form realization of Debarre Remark 11 and refuting the naive linear bound $\lfloor(g+2)/2\rfloor$).

---

## 8. Two Local-Model Pitfalls to Avoid

1. **Non-normality of $f = a c^2 - b^k d$ ($k \ge 2$).** Assigning weights $w = (2k, 2, 1, 2)$ makes both monomials weighted-homogeneous of degree $2k + 2$ with ambient pair adjunction coefficient $\sum w_i - 1 - (2k+2) = +2$. However, for every $k \ge 2$, all four partial derivatives of $f$ vanish along the codimension-$1$ plane $b = c = 0$ inside the $3$-fold $f = 0$, violating Serre's condition $R_1$: the hypersurface is **not normal**, hence not a rational singularity, and the ambient pair coefficient $+2$ does not represent an intrinsic canonical discrepancy. Even at $k = 1$, on the chart $a \ne 0$ the hypersurface is $A_1 \times \mathbf{G}_m$, whose ordinary blowup along $(b, c, d)$ has discrepancy $0$ (canonical, not terminal).
2. **Insufficiency of a single blowup with nonnegative or strictly positive discrepancy.** Checking a single blowup is never sufficient for canonicity, and one must carefully distinguish ambient adjunction coefficients on a potentially nonnormal strict transform from intrinsic discrepancies:
   - *Zero vs. negative on $f = x^2 + y^6 + z w^6 = 0 \subset \mathbf{C}^4$*: This hypersurface is singular only along the $z$-axis $(x = y = w = 0)$, hence normal ($S_2$ and $R_1$, primitive linear in $z$). Blowing up the singular $z$-axis ordinarily gives ambient adjunction coefficient $3 - 1 - 2 = 0$ (nonnegative, not strictly positive; the ordinary $w$-chart is $X^2 + w^4(Y^6 + z)$). Taking instead the transverse weighted blowup with weights $(3, 1, 1)$ in $(x, y, w)$ yields $w$-chart strict transform $X^2 + Y^6 + z = 0$ (generically smooth and reduced on the exceptional divisor) and genuine discrepancy $3 + 1 + 1 - 1 - 6 = -2 < 0$ (non-canonical).
   - *Strict-positive vs. negative on the same equation*: Changing the ordinary center to the $w$-axis $(x = y = z = 0)$, $f$ has generic order $1$ along this center (smooth generically), so the ordinary codimension-$3$ blowup yields an actual exceptional divisor of **strictly positive** discrepancy $3 - 1 - 1 = +1$; yet weighting $(x, y, z, w)$ by $(3, 1, 1, 1)$ at the origin gives $w$-chart $X^2 + Y^6 + w Z = 0$, whose reduced exceptional divisor $X^2 + Y^6 = (X - i Y^3)(X + i Y^3)$ yields two genuine divisors of discrepancy $6 - 1 - 6 = -1 < 0$.
   - *Strict-positive blowup of an entire singular line vs. negative weighted blowup*: In $\mathbf{C}^6$, the normal hypersurface $x^3 + y^3 + a^{12} + b^{12} + z c^{12} = 0$ is singular precisely along the $z$-axis $(x = y = a = b = c = 0)$. Blowing up the entire singular $z$-axis ordinarily (codimension $5$, order $3$) gives generically reduced exceptional components of **strictly positive** discrepancy $5 - 1 - 3 = +1$; yet the transverse weighted blowup with weights $(4, 4, 1, 1, 1)$ in $(x, y, a, b, c)$ yields $c$-chart $X^3 + Y^3 + A^{12} + B^{12} + z = 0$ with reduced exceptional divisor of discrepancy $11 - 1 - 12 = -2 < 0$.

   This illustrates why Section 6 proves crepancy of a normal strict transform and controls **all** divisorial valuations simultaneously via SNC inversion of adjunction on $T$ and Lemma 4.1.

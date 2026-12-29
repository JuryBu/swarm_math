# A First-Degree Obstruction to Purity for Finite Lattices

## Abstract

We prove over every field the finite-lattice Conjecture of T. Gottesman, V. Klász, M. Kleinau, and R. Marczinzik (*Pure minimal injective resolutions and perfect modules for lattices*, `arXiv:2511.03385v2`, p. 7): if the incidence algebra $A = KL$ of a finite lattice $L$ has a pure minimal injective coresolution, then $L$ is distributive. For any nondistributive finite lattice $L$, we locate a meet-irreducible element $x$ that is not meet-prime, set $U = L \setminus \downarrow x$ and $b = \bigwedge U \le x$, and show that the nonzero closed-interval representation $K[[b, x]]$ embeds into the first injective term $I^1(A)$ while satisfying $\operatorname{Hom}_A(K[[b, x]], A) = \operatorname{Ext}^1_A(K[[b, x]], A) = 0$. Combined with Theorem 5.4 of [1], this yields a complete classification of all finite lattices whose incidence algebras admit pure minimal injective coresolutions: precisely the order-ideal lattices $J(P)$ of finite posets $P$ in which every element has at most one upper cover.

For general finite-dimensional algebras $A$ of finite global dimension (not assumed split basic), we further establish that right purity of the minimal injective coresolution of $A_A$ forces every simple right module to be perfect ($\operatorname{pd}_A(S) = \operatorname{grade}(S)$), makes $\operatorname{grade}(M)$ equal the minimum grade of the composition factors of $M$, forces $I^0(A_A)$ to be projective, and implies standard (two-sided) Auslander regularity whenever $\operatorname{gldim}(A) \le 2$ (answering Question 3.10 of [1] affirmatively for $\operatorname{gldim}(A) \le 2$, while leaving $\operatorname{gldim}(A) \ge 3$ open).

---

## 1. Conventions and the First-Degree Interval Obstruction

Let $K$ be an arbitrary field and $L$ a nonempty finite lattice. Let $A = KL$ be the incidence algebra of $L$ over $K$, with path basis $e_{xy}$ ($x \le y$ in $L$) multiplying by $e_{xy} e_{yz} = e_{xz}$. Following [1, Section 2], finitely generated right $A$-modules identify with finite-dimensional covariant representations of $L$ (arrows pointing upwards: $x \le y$ acts from $M e_x$ to $M e_y$). For any convex subset $V \subseteq L$, write $K[V]$ for the thin representation having $1$-dimensional $K$-spaces at each $v \in V$, identity maps along comparable pairs in $V$, and zero outside $V$. Denote the indecomposable projective, indecomposable injective, and simple right $A$-modules at $y \in L$ by
$$P(y) = e_y A \cong K[\uparrow y], \qquad I(y) = D(A e_y) \cong K[\downarrow y], \qquad S(y) = K[\{y\}].$$
For a nonzero finitely generated right $A$-module $M$, its **grade** is
$$\operatorname{grade}(M) = \inf\{j \ge 0 : \operatorname{Ext}^j_A(M, A) \ne 0\}.$$
Following [1, Definitions 1.1 and 3.1], a minimal injective coresolution $0 \to A_A \to I^0 \to I^1 \to \dots \to I^r \to 0$ of $A_A$ is **pure** (right pure) if for every $i \ge 0$ and every nonzero finitely generated submodule $X \subseteq I^i$, one has $\operatorname{grade}(X) = i$.

**Lemma 1.** *If $x \in L$ is meet-irreducible (i.e., $x < \top$ has a unique upper cover $c$), then $I(x)$ occurs as a direct summand of $I^1(A_A)$.*

*Proof.* Every $z > x$ lies above some upper cover of $x$ by finiteness of $L$, hence $z \ge c$; conversely $z \ge c \implies z > x$. Thus $\uparrow x \setminus \{x\} = \uparrow c$, giving the exact sequence of right $A$-modules
$$0 \longrightarrow P(c) \longrightarrow P(x) \longrightarrow S(x) \longrightarrow 0.$$
Since $c > x$, evaluation gives $\operatorname{Hom}_A(P(x), P(c)) \cong P(c) e_x = 0$ and $\operatorname{End}_A(P(c)) \cong K$. Applying $\operatorname{Hom}_A(-, P(c))$ yields $\operatorname{Ext}^1_A(S(x), P(c)) \cong K \ne 0$. Because $P(c)$ is a direct summand of $A_A$, we obtain $\operatorname{Ext}^1_A(S(x), A) \ne 0$.

In any minimal injective coresolution $0 \to A \to I^0 \xrightarrow{d^0} I^1 \xrightarrow{d^1} \dots$, each $\ker d^i$ is an essential submodule of $I^i$, so every simple submodule of $I^i$ lies in $\ker d^i$. Hence all differentials in the complex $\operatorname{Hom}_A(S(x), I^\bullet)$ vanish, so $\operatorname{Ext}^1_A(S(x), A) \cong \operatorname{Hom}_A(S(x), I^1) \ne 0$. Thus $S(x)$ embeds into $I^1$; by injectivity of $I^1$ and essentiality of $S(x) \subseteq I(x)$, this embedding extends to a split monomorphism $I(x) \hookrightarrow I^1$. $\square$

**Lemma 2.** *Let $U \subseteq L$ be a nonempty upper set and let $b = \bigwedge U$. Then $U \subseteq \uparrow b$ and restriction along the natural inclusion $K[U] \hookrightarrow P(b)$ induces an isomorphism*
$$\operatorname{Hom}_A(P(b), A) \xrightarrow{\;\sim\;} \operatorname{Hom}_A(K[U], A).$$

*Proof.* Because $L$ is finite and $U$ is a nonempty upper set, the top element $\top$ lies in $U$, and $U \subseteq \uparrow b$ is an upper subset, so $K[U]$ is a submodule of $P(b) = K[\uparrow b]$. Since $A_A = \bigoplus_{y \in L} P(y)$, it suffices to verify the isomorphism into each $P(y)$.

Let $f : K[U] \to P(y)$ be a right $A$-module homomorphism. For every $u \in U$, naturality along $u \le \top$ gives:
- if $u \in \uparrow y$, then $f_u = f_\top$ (both structure maps are identities on $K$);
- if $u \notin \uparrow y$, then $P(y) e_u = 0$ while the source map $K[U] e_u \to K[U] e_\top$ is the identity, forcing $f_\top = 0$ and hence $f = 0$.

Conversely, if $U \subseteq \uparrow y$ (equivalently $y \le \bigwedge U = b$), assigning any single scalar $\lambda \in K$ to every $u \in U$ defines a valid homomorphism $K[U] \to P(y)$. Thus $\operatorname{Hom}_A(K[U], P(y))$ is $1$-dimensional (parametrized by $f_\top$) when $y \le b$ and $0$ otherwise. The same characterization holds for $\operatorname{Hom}_A(P(b), P(y))$ (with $b \in \uparrow y \iff y \le b$), and restriction preserves the scalar at $\top$. Hence restriction is an isomorphism on every summand $P(y)$, and therefore on $A$. $\square$

**Theorem 3 (Affirmative Resolution of the Finite-Lattice Conjecture).** *Let $L$ be a finite nondistributive lattice. Then there exist a meet-irreducible element $x \in L$ and an element $b \le x$ such that the nonzero closed-interval module $K[[b, x]]$ embeds into $I^1(A_A)$ and satisfies*
$$\operatorname{Hom}_A(K[[b, x]], A) = 0 \qquad \text{and} \qquad \operatorname{Ext}^1_A(K[[b, x]], A) = 0.$$
*Consequently, $\operatorname{grade}(K[[b, x]]) \ge 2 \ne 1$, so the minimal injective coresolution of $A_A = KL$ is not pure. In particular, every finite lattice whose incidence algebra has a pure minimal injective coresolution is distributive.*

*Proof.* Recall that a meet-irreducible element $x \in L$ is **meet-prime** if $u \wedge v \le x \implies u \le x \text{ or } v \le x$. Setting $U = L \setminus \downarrow x$ (a nonempty upper set since $x < \top$) and $b = \bigwedge U$, meet-primality of $x$ is equivalent to closure of $U$ under binary meets, which for finite nonempty $U$ holds if and only if $b \in U$, i.e., $b \not\le x$.

We recall that if every meet-irreducible element of $L$ is meet-prime, then $L$ is distributive. Indeed, consider the map
$$\Phi : L \longrightarrow \mathcal{P}(\mathcal{M}(L)), \qquad \Phi(z) = \{x \in \mathcal{M}(L) : z \not\le x\},$$
where $\mathcal{M}(L)$ is the set of meet-irreducible elements of $L$. By definition of join, $z_1 \vee z_2 \not\le x \iff z_1 \not\le x \text{ or } z_2 \not\le x$, so $\Phi$ preserves joins; by meet-primality, $z_1 \wedge z_2 \not\le x \iff z_1 \not\le x \text{ and } z_2 \not\le x$, so $\Phi$ preserves meets. Moreover, $\Phi$ is injective: if $u \not\le v$, choose an element $x \in L$ maximal with respect to $v \le x$ and $u \not\le x$. Clearly $x < \top$; if $x$ had two distinct upper covers $c_1 \ne c_2$, then by maximality $u \le c_1$ and $u \le c_2$, contradicting $u \not\le x = c_1 \wedge c_2$. Hence $x \in \mathcal{M}(L)$ separates $u$ and $v$. Thus $\Phi$ embeds $L$ into a Boolean lattice, forcing distributivity.

Because $L$ is nondistributive, there exists $x \in \mathcal{M}(L)$ that is not meet-prime, so $b = \bigwedge U \le x$ for $U = L \setminus \downarrow x$. Since $U \subseteq \uparrow b$ is an upper subset and $\uparrow b \setminus U = \uparrow b \cap \downarrow x = [b, x]$, we obtain a pointwise exact sequence of right $A$-modules
$$0 \longrightarrow K[U] \longrightarrow P(b) \longrightarrow K[[b, x]] \longrightarrow 0.$$
Since $b \le x$, the interval $[b, x]$ is nonempty, so $K[[b, x]] \ne 0$. Crucially, $[b, x]$ is an **upper subset of $\downarrow x$** (if $u \in [b, x]$ and $u \le v \le x$, then $b \le v \le x$), so $K[[b, x]]$ is a submodule of $I(x) = K[\downarrow x]$, and hence embeds into $I^1(A_A)$ by Lemma 1.

Applying $\operatorname{Hom}_A(-, A)$ to the short exact sequence above gives the exact sequence
$$0 \longrightarrow \operatorname{Hom}_A(K[[b, x]], A) \longrightarrow \operatorname{Hom}_A(P(b), A) \xrightarrow{\;\mathrm{res}\;} \operatorname{Hom}_A(K[U], A) \longrightarrow \operatorname{Ext}^1_A(K[[b, x]], A) \longrightarrow \operatorname{Ext}^1_A(P(b), A) = 0,$$
where the final term vanishes because $P(b)$ is projective. By Lemma 2, the restriction map $\mathrm{res}$ is an isomorphism, forcing $\operatorname{Hom}_A(K[[b, x]], A) = \operatorname{Ext}^1_A(K[[b, x]], A) = 0$. $\square$

**Corollary (Complete Classification of Finite Lattices with Pure Minimal Injective Coresolution).** *Combining Theorem 3 with [1, Theorem 5.4] (and [2, Theorem 2.2]), the incidence algebra $KL$ of a finite lattice $L$ has a pure minimal injective coresolution if and only if $L \cong J(P)$ is the order-ideal lattice of a finite poset $P$ in which every element has at most one upper cover (including the one-element lattice $J(\varnothing)$).*

*Relation to antecedents.* In [1, Example 3.11, p. 7], Gottesman–Klász–Kleinau–Marczinzik already noted an explicit grade-two submodule $I(3) \subseteq I^1$ for the pentagon lattice $N_5$ (beyond the projective-dimension obstruction of Iyama–Marczinzik [2, Theorem 5.4]). In the Auslander–Gorenstein setting, Klász–Kleinau–Marczinzik–Marquardt [3, Section 3.2, Lemmas 3.3–3.4, Theorem 3.5] also combined the dual irreducible/prime criterion, complementary principal sets, and length-one resolutions by invoking surjectivity of an Auslander–Reiten map under the Auslander–Gorenstein hypothesis. Theorem 3 bypasses all Auslander–Gorenstein or Auslander–Reiten hypotheses and exhibits a uniform first-degree interval submodule obstruction directly from right purity alone, without transferring purity to a forbidden sublattice.

---

## 2. Consequences of One-Sided Purity Beyond Lattices

Now let $A$ be any finite-dimensional algebra over a field $K$ (not assumed split basic) of finite global dimension $d = \operatorname{gldim}(A) < \infty$. All modules below are finitely generated right $A$-modules unless stated otherwise. Write $E(S)$ for the injective envelope of a simple right module $S$, and $g(S) = \operatorname{grade}(S)$.

Recall that every nonzero finitely generated right $A$-module $M$ of finite projective dimension $p = \operatorname{pd}_A(M)$ satisfies $\operatorname{Ext}^p_A(M, A) \ne 0$. Indeed:
- if $p = 0$, then $M$ is a nonzero finitely generated projective module, hence embeds as a direct summand into a finite free module $A^r$; projecting onto a coordinate on which $M$ is nonzero yields a nonzero map in $\operatorname{Hom}_A(M, A)$;
- if $p > 0$, let $0 \to P_p \xrightarrow{f_p} P_{p-1} \to \dots \to P_0 \to M \to 0$ be a minimal projective resolution of $M$ by finitely generated projectives. Dualizing via $(-)^* = \operatorname{Hom}_A(-, A)$ gives finitely generated projective left $A$-modules with natural biduality $P_j^{**} \cong P_j$. If $\operatorname{Ext}^p_A(M, A) = 0$, then $f_p^* : P_{p-1}^* \to P_p^*$ would be surjective onto the projective module $P_p^*$, hence split; dualizing back would split $f_p : P_p \to P_{p-1}$, contradicting minimality ($f_p(P_p) \subseteq \operatorname{rad}(P_{p-1})$) for $P_p \ne 0$.

**Proposition 4.** *Suppose the right minimal injective coresolution $0 \to A_A \to I^0 \to I^1 \to \dots \to I^d \to 0$ of $A_A$ is pure. Then:*
1. *Every simple right $A$-module $S$ is perfect of projective dimension $\operatorname{pd}_A(S) = g(S)$, and $E(S)$ occurs as a direct summand of $I^j$ for $j = g(S)$ and for no other degree $j$.*
2. *For every nonzero finitely generated right $A$-module $M$, $\operatorname{grade}(M)$ equals the minimum of $g(S)$ over all composition factors $S$ of $M$ (in particular, right grade is exact on short exact sequences).*
3. *Every indecomposable summand of $I^0$ is projective (hence $I^0$ is projective).*

*Proof.* (1) By minimality of $I^\bullet$, the differentials on $\operatorname{Hom}_A(S, I^\bullet)$ vanish, so $\operatorname{Ext}^j_A(S, A) \ne 0$ if and only if $E(S)$ occurs as a direct summand of $I^j$. Purity of $I^j$ forces $g(S) = j$ whenever $E(S) \mid I^j$. Hence $\operatorname{Ext}^j_A(S, A)$ is concentrated in the single degree $j = g(S)$. Since $\operatorname{Ext}^{\operatorname{pd}_A(S)}_A(S, A) \ne 0$, it follows that $\operatorname{pd}_A(S) = g(S)$.

(2) Let $m = \min\{g(S) : S \text{ composition factor of } M\}$. By induction on composition length using the long exact sequence for $\operatorname{Ext}^*_A(-, A)$, any module whose composition factors all have grade $\ge m$ has grade $\ge m$. Conversely, pick a composition factor $S = M_j / M_{j-1}$ of $M$ with $g(S) = m$. By injectivity of $E(S)$, the composition $M_j \twoheadrightarrow S \hookrightarrow E(S)$ extends to a nonzero homomorphism $\phi : M \to E(S)$. Its image $Y = \operatorname{im}(\phi)$ is a nonzero submodule of $E(S)$, hence embeds into $I^m$ by (1), so $\operatorname{grade}(Y) = m$ by purity of $I^m$. Meanwhile, $H = \ker(\phi)$ has all composition factors of grade $\ge m$, so $\operatorname{Ext}^{m-1}_A(H, A) = 0$ when $m > 0$ (and for $m = 0$, $\operatorname{Hom}_A(Y, A) \hookrightarrow \operatorname{Hom}_A(M, A)$ by left exactness). Thus $\operatorname{Ext}^m_A(Y, A) \ne 0$ injects into $\operatorname{Ext}^m_A(M, A)$, proving $\operatorname{grade}(M) = m$.

(3) Let $E(S)$ be an indecomposable summand of $I^0$. By (1), $g(S) = 0$ and $S$ is projective. By purity of $I^0$, $\operatorname{Hom}_A(E(S), A) \ne 0$; pick a nonzero map $f : E(S) \to A$. Choose a simple submodule $T \subseteq \operatorname{im}(f) \subseteq A$. Since $T$ embeds in $A$, $g(T) = 0$, so $T$ is projective by (1). Projectivity of $T$ lifts the inclusion $T \hookrightarrow \operatorname{im}(f)$ along $E(S) \twoheadrightarrow \operatorname{im}(f)$ to a monomorphism $T \hookrightarrow E(S)$ whose image intersects $\ker(f)$ trivially. Since the simple socle $S$ of $E(S)$ is essential in $E(S)$, every two nonzero submodules of $E(S)$ intersect nontrivially; hence $\ker(f) = 0$. Thus $f : E(S) \hookrightarrow A$ is a monomorphism from an injective module, which splits, proving $E(S)$ is projective. $\square$

**Theorem 5 (Auslander Regularity in Global Dimension at Most Two).** *Let $A$ be a finite-dimensional algebra with $\operatorname{gldim}(A) \le 2$ whose right minimal injective coresolution is pure. Then $A$ is Auslander regular.*

*Proof.* By Proposition 4(3), $\operatorname{pd}_A(I^0) = 0$. If $\operatorname{gldim}(A) \le 1$, then $\operatorname{pd}_A(I^1) \le 1$ is automatic. Assume now that $\operatorname{gldim}(A) = 2$, and set $C = I^0 / A$. From the exact sequence $0 \to A \to I^0 \to C \to 0$ with $A$ and $I^0$ projective, we have $\operatorname{pd}_A(C) \le 1$. For every submodule $Y \subseteq C$ and every right $A$-module $N$, the exact sequence $0 \to Y \to C \to C/Y \to 0$ gives
$$\operatorname{Ext}^2_A(C, N) \longrightarrow \operatorname{Ext}^2_A(Y, N) \longrightarrow \operatorname{Ext}^3_A(C/Y, N).$$
Both outer groups vanish ($\operatorname{pd}_A(C) \le 1$ and $\operatorname{gldim}(A) = 2$), so $\operatorname{pd}_A(Y) \le 1$ for every submodule $Y \subseteq C$.

We prove by induction on composition length that every submodule $X \subseteq I^1$ satisfies $\operatorname{pd}_A(X) \le 1$. For $X = 0$ this is trivial. For nonzero $X \subseteq I^1$, purity gives $\operatorname{Ext}^1_A(X, A) \ne 0$. Applying $\operatorname{Hom}_A(X, -)$ to $0 \to A \to I^0 \to C \to 0$ yields the surjection $\operatorname{Hom}_A(X, C) \twoheadrightarrow \operatorname{Ext}^1_A(X, A)$ (as $\operatorname{Ext}^1_A(X, I^0) = 0$). Hence there exists a nonzero homomorphism $\psi : X \to C$. Its image $Y = \operatorname{im}(\psi) \subseteq C$ satisfies $\operatorname{pd}_A(Y) \le 1$, and its kernel $\ker(\psi) \subseteq I^1$ has strictly smaller length than $X$, so $\operatorname{pd}_A(\ker(\psi)) \le 1$ by induction. Since modules of projective dimension $\le 1$ are closed under extensions, $\operatorname{pd}_A(X) \le 1$.

Taking $X = I^1$ gives $\operatorname{pd}_A(I^1) \le 1$, while $\operatorname{pd}_A(I^2) \le \operatorname{gldim}(A) = 2$ and $I^j = 0$ for $j > 2$. Thus $\operatorname{pd}_A(I^i) \le i$ holds for every $i \ge 0$ in the right minimal injective coresolution of $A_A$. Because $A$ is a finite-dimensional (hence two-sided Noetherian) algebra of finite global dimension, both right and left self-injective dimensions are finite and flat dimension equals projective dimension; by Auslander's left–right symmetry theorem (Fossum–Griffith–Reiten [4, Theorem 3.7]; see also Huang [5, Remark 4.2(2)]), these right injective-term bounds are equivalent to full two-sided Auslander regularity, without assuming purity on the left. $\square$

*(Remark: In global dimension $d \ge 3$, $\operatorname{Ext}^3_A(C/Y, N)$ need not vanish, nor does right grade exactness supply the two-sided hypotheses of Ajitabh–Smith–Zhang [6, Theorem 4.4]; Question 3.10 of [1] remains open in unrestricted global dimension $d \ge 3$. Theorem 3 on finite lattices is completely unconditional and does not depend on Question 3.10.)*

---

## References

1. T. Gottesman, V. Klász, M. Kleinau, and R. Marczinzik, *Pure minimal injective resolutions and perfect modules for lattices*, `arXiv:2511.03385v2` (2025).
2. O. Iyama and R. Marczinzik, *Distributive lattices and Auslander regular algebras*, `arXiv:2009.07170` (2020).
3. V. Klász, M. Kleinau, R. Marczinzik, and M. Marquardt, `arXiv:2608.03856v2` (2026), Section 3.2 (Lemmas 3.3–3.4 and Theorem 3.5).
4. R. M. Fossum, P. A. Griffith, and I. Reiten, *Trivial Extensions of Abelian Categories*, Lecture Notes in Mathematics **456**, Springer (1975), Theorem 3.7.
5. Z. Huang, *Syzygy modules for quasi $k$-Gorenstein rings*, `arXiv:1012.1703`, Remark 4.2(2).
6. K. Ajitabh, S. P. Smith, and J. J. Zhang, *Auslander–Gorenstein rings*, Communications in Algebra **26** (1998), 2159–2180, Theorem 4.4.

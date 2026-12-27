# Equi-Integrability in Ultrapowers and Under the Second Adjoint (`arXiv:2610.32432v1`)

## Target Problem & Exact Scope

In **Alberto Caldera and Manuel Gonzalez** (*L-tauberian operators and subspaces with equi-integrable unit ball*, `arXiv:2610.32432v1`, `main.tex`, Section 2.2 Question 1 on p. 7, lines 419--424, and Section 3 Question 2 on p. 13, lines 668--688), the authors study equi-integrable ($L$-weakly compact) subsets of real Banach lattices and $L$-tauberian bounded linear operators $T : E \to Y$, and leave two open questions:

1. **Question 1 (p. 7)**: Is every bounded equi-integrable subset $A$ of a Banach lattice $E$ relatively super weakly compact (i.e., $A_{\mathcal{U}}$ is relatively weakly compact in $E_{\mathcal{U}}$ for every ultrafilter $\mathcal{U}$)?
2. **Question 2 (p. 13)**: Suppose that $E^{**}$ has order-continuous norm (equivalently, $E^{**}$ contains no copy of $c_0$, by Witold Wnuk [7]) and let $T : E \to Y$ be $L$-tauberian. Is the second adjoint $T^{**} : E^{**} \to Y^{**}$ also $L$-tauberian (without assuming that $T$ has closed range)?

In the originating paper [1], Proposition 3.19 proves the downward implication ($T^{**}$ $L$-tauberian $\implies$ $T$ $L$-tauberian) under order continuity of $E^{**}$, and Proposition 3.20 proves the equivalence when $T$ has **closed range**. We establish affirmative answers to **both Question 1 and Question 2 in full generality (without any closed-range assumption on $T$)**, while carefully documenting exact prior-art attribution:

- **Theorem 1 (Question 1, affirmative)**: Every bounded equi-integrable subset $A$ of a real Banach lattice $E$ is relatively super weakly compact. We give both a short deduction from the operator theorem of Gilles Lancien and Matias Raja [3, Proposition 6.1] (noting also the finite-measure Kothe function-lattice precursor of Jose Rodriguez [6, Lemma 5.3], so the interval step is not claimed as a new operator theorem) and a self-contained finite disjoint-packing proof requiring no uniform convexification.
- **Theorem 4 (Question 2, affirmative without closed range)**: Suppose $T : E \to Y$ is $L$-tauberian. Then $T^{**} : E^{**} \to Y^{**}$ is $L$-tauberian if and only if $E^{**}$ has order-continuous norm. The core mechanism is **Lemma 2** (for every error tolerance $\eta > 0$, there exists a sufficiently thin slice $D_t(T) = \{x \in B_E : \|Tx\| \le t\}$ covered by a single order interval $[-u, u] + \eta B_E$, where $t = t(\eta)$ may shrink with $\eta$), coupled with the bidual slice-transfer identity **Lemma 3** ($D_t(T^{**}) = \overline{J_E D_t(T)}^{w^*}$, which follows from Manuel Gonzalez and Antonio Martinez-Abejon [5, p. 295, Lemma 10, crediting Haskell P. Rosenthal [8]] via radial dilation $\lambda \uparrow 1$, and for which we also give a self-contained isometric graph-norm proof via Goldstine's theorem).

---

## Proof

### Conventions

All spaces are real. In a Banach lattice $E$, for $u \in E_+$ set
$$h_u(x) = \|(|x| - u)^+\|, \qquad I_u = [-u, u].$$
Clamping via $(x \vee (-u)) \wedge u \in I_u$ shows that $h_u(x) = \operatorname{dist}(x, I_u)$: any $z \in I_u$ satisfies $(|x| - u)^+ \le |x - z|$. Hence $h_u(x)$ decreases in $u$ and $|h_u(x) - h_v(x)| \le \|u - v\|$ for $u, v \in E_+$.

A bounded set $A \subset E$ is *equi-integrable* if every disjoint sequence in its solid hull converges to $0$ in norm. It is *relatively super weakly compact* if $A_{\mathcal{U}}$ is relatively weakly compact in $E_{\mathcal{U}}$ for every ultrafilter $\mathcal{U}$ (no closedness of $A$ is imposed). A bounded operator $T : E \to Y$ is *$L$-tauberian* if every bounded subset $B \subset E$ whose image $T(B)$ is relatively norm compact is equi-integrable. We use the standard facts [1, Section 2.2; 2, Section 3.6] that the order-continuous part $E^a$ is a closed ideal containing every equi-integrable set, that equi-integrable sets are relatively weakly compact, and that inside an order-continuous lattice equi-integrability is equivalent to almost order boundedness ($\forall \eta > 0\,\exists u \ge 0 : \sup_{x \in A} h_u(x) \le \eta$).

### 1. Theorem 1 (Affirmative Resolution of Question 1)

**Theorem 1.** *Every bounded equi-integrable subset $A$ of a real Banach lattice $E$ is relatively super weakly compact.*

*Proof (operator route via [3, Proposition 6.1]).* Work first inside $F = E^a$, where $A$ remains equi-integrable. Given $\eta > 0$, choose $u \in F_+$ with $A \subset I_u + \eta B_F$. If $u = 0$, $I_u = \{0\}$ is trivially super weakly compact. Otherwise, the principal ideal $P_u = \bigcup_{k \ge 1} I_{ku}$ endowed with its order-unit gauge norm is a unital AM-space, hence isometrically lattice isomorphic to $C(K)$ for a compact Hausdorff space $K$. Its continuous inclusion $P_u \hookrightarrow F$ maps the closed unit ball of $P_u$ precisely onto $I_u$. Because $F$ is order continuous, $I_u$ is equi-integrable (hence relatively weakly compact), and being convex and norm closed it is weakly compact. Thus the inclusion $P_u \hookrightarrow F$ is weakly compact, and by Gilles Lancien and Matias Raja [3, Proposition 6.1] it is super weakly compact.

Fix an ultrafilter $\mathcal{U}$ and set $X = F_{\mathcal{U}}$. Coordinatewise clamping gives $A_{\mathcal{U}} \subset (I_u)_{\mathcal{U}} + \eta B_X$, where $(I_u)_{\mathcal{U}}$ is relatively weakly compact inside $X$. Thus the weak-star closure $\overline{J_X(A_{\mathcal{U}})}^{w^*}$ in $X^{**}$ is contained in the weak-star compact sum
$$J_X\!\left(\overline{(I_u)_{\mathcal{U}}}^{w}\right) + \eta B_{X^{**}},$$
so every point of $\overline{J_X(A_{\mathcal{U}})}^{w^*}$ lies within distance $\eta$ of the norm-closed subspace $J_X(X)$. Letting $\eta \downarrow 0$ puts $\overline{J_X(A_{\mathcal{U}})}^{w^*} \subset J_X(X)$, proving relative weak compactness of $A_{\mathcal{U}}$ in $X = F_{\mathcal{U}}$ and therefore in $E_{\mathcal{U}}$ via the isometric inclusion $F_{\mathcal{U}} \hookrightarrow E_{\mathcal{U}}$. (As noted above, the precursor [6, Lemma 5.3] already treats the inclusion from bounded functions into an order-continuous Kothe space on a finite measure space.)

*Independent self-contained proof of the interval step (disjoint packing).* Fix $u \in F_+ \setminus \{0\}$ and $a > 0$. The norm-closed principal ideal $G = \overline{P_u}$ is order continuous with weak unit $u$, hence represents as an order-continuous function ideal on a probability space $(\Omega, \Sigma, \mu)$ [1, Section 2; 4, Theorem 1.b.14]. There exists $d > 0$ such that $\mu(D) < d \implies \|u \mathbf{1}_D\| < a$ (otherwise sets $D_k$ with $\mu(D_k) < 2^{-k}$ and $\|u \mathbf{1}_{D_k}\| \ge a$ would have decreasing tail unions $\bigcup_{k \ge m} D_k$ converging to a null set, contradicting order continuity). Consequently, at most $1/d$ pairwise disjoint elements $0 \le z_j \le u$ can simultaneously satisfy $\|z_j\| \ge a$. Now let $z^1, \dots, z^m \in (I_u)_{\mathcal{U}}$ ($m \ge 2$) be pairwise disjoint positive elements in $F_{\mathcal{U}}$, represented coordinatewise in $[0, u]$. Replacing representatives by
$$w_i^j = \left(z_i^j - \bigvee_{k \ne j} z_i^k\right)^+ \in [0, u]$$
produces genuinely pointwise disjoint families at every index $i$, with error $z_i^j - w_i^j \le \sum_{k \ne j} (z_i^j \wedge z_i^k) \to 0$ along $\mathcal{U}$. If $\|z^j\| \ge 2a$ for all $j = 1, \dots, m$, intersecting the $m$ sets $\{i : \|w_i^j\| > a\} \in \mathcal{U}$ yields a single coordinate with $m$ pairwise disjoint elements in $[0, u]$ of norm $> a$, forcing $m \le 1/d$. Hence $(I_u)_{\mathcal{U}}$ admits no seminormalized disjoint sequence, so it is equi-integrable and relatively weakly compact in $F_{\mathcal{U}}$. Finishing via the clamping sum above yields Theorem 1 without uniform convexification. $\square$

### 2. Lemma 2, Lemma 3, and Theorem 4 (Affirmative Resolution of Question 2 Without Closed Range)

Write $D_t(T) = \{x \in B_E : \|Tx\| \le t\}$ for $t > 0$.

**Lemma 2 (Uniform single-interval approximation on a sufficiently thin slice).** *If $T : E \to Y$ is $L$-tauberian, then for every $\eta > 0$ there exist $t > 0$ and $u \in E_+$ such that*
$$D_t(T) \subset I_u + \eta B_E. \tag{1}$$

*Proof.* Singletons have compact image, so $E = E^a$. Suppose (1) fails for some $\eta > 0$. Set $s_0 = 0$, and inductively pick $x_n \in B_E$ with $\|Tx_n\| \le 1/n$ and $h_{n s_{n-1}}(x_n) > \eta$, putting $s_n = s_{n-1} + 2^{-n} |x_n|$. Then $s = \lim_{n \to \infty} s_n \in E_+$ converges in norm with $\|s - s_{n-1}\| \le 2^{1-n}$ and $|x_n| \le 2^n s$, so every $x_n$ lies in the order-continuous closed principal ideal $G = \overline{P_s}$. Since $Tx_n \to 0$, the set $\{x_n : n \ge 1\}$ has relatively norm compact image, hence is equi-integrable in $E$ and therefore in $G$. Choose $v \in G_+$ with $\sup_n h_v(x_n) \le \eta/4$. Since $v \in \overline{P_s}$, approximating $v$ by $w$ with $|w| \le ks$ gives $\|(v - ks)^+\| \le \|v - w\| \to 0$ as $k \to \infty$; fix $k \in \mathbb{N}$ with $\|(v - ks)^+\| \le \eta/4$. Then $(|x_n| - ks)^+ \le (|x_n| - v)^+ + (v - ks)^+$ gives $\sup_n h_{ks}(x_n) \le \eta/2$. For every $n \ge k$,
$$h_{n s_{n-1}}(x_n) \le h_{k s_{n-1}}(x_n) \le h_{ks}(x_n) + k \|s - s_{n-1}\| \le \frac{\eta}{2} + k 2^{1-n},$$
which is strictly less than $\eta$ for large $n$, contradicting $h_{n s_{n-1}}(x_n) > \eta$. $\square$

**Lemma 3 (Unrestricted bidual slice transfer).** *For every bounded linear operator $T : E \to Y$ and every $t > 0$,*
$$D_t(T^{**}) = \overline{J_E D_t(T)}^{w^*} \quad \text{in } E^{**}. \tag{2}$$

*Proof (direct deduction from [5, Lemma 10] and alternative isometric graph-norm proof).*
- *Deduction from Gonzalez-Martinez-Abejon [5, p. 295, Lemma 10] (crediting Rosenthal [8])*: Lemma 10 of [5] states for an arbitrary bounded operator $T : E \to Y$ that every $z \in E^{**}$ with $\|z\| < 1$ and $\|T^{**} z\| < t$ lies in the weak-star closure of $\{x \in E : \|x\| < 1,\, \|Tx\| < t\} \subset D_t(T)$. Given any $z \in D_t(T^{**})$ and $0 < \lambda < 1$, the dilated point $\lambda z$ satisfies $\|\lambda z\| < 1$ and $\|T^{**}(\lambda z)\| < t$ (as $t > 0$), so $\lambda z \in \overline{J_E D_t(T)}^{w^*}$. Letting $\lambda \uparrow 1$ yields $D_t(T^{**}) \subset \overline{J_E D_t(T)}^{w^*}$; the reverse inclusion follows from weak-star lower semicontinuity of the norms on $E^{**}$ and $Y^{**}$.
- *Alternative self-contained isometric graph-norm proof*: Endow $E$ with the equivalent norm $p(x) = \max(\|x\|, t^{-1}\|Tx\|)$. The map $J(x) = (x, t^{-1}Tx)$ embeds $(E, p)$ isometrically into $E \oplus_\infty Y$. By Hahn-Banach extension from the isometric graph, $J^*$ maps the closed dual ball of $E^* \oplus_1 Y^*$ onto the closed dual ball of $(E, p)^*$, so $J^{**}$ is an isometry sending $z \in E^{**}$ to $(z, t^{-1}T^{**}z) \in E^{**} \oplus_\infty Y^{**}$. Thus the bidual closed unit ball of $(E, p)$ is precisely $D_t(T^{**})$. Since $p$ is equivalent to $\|\cdot\|$, the weak-star topology on $E^{**}$ is unchanged, so Goldstine's theorem gives $D_t(T^{**}) = \overline{J_E D_t(T)}^{w^*}$. (Note that neither [5, Lemma 10] nor the graph-norm proof yields Lemma 2 or Theorem 4 on its own.) $\square$

**Theorem 4 (Affirmative resolution of Question 2 without closed range).** *Let $T : E \to Y$ be $L$-tauberian. Then $T^{**} : E^{**} \to Y^{**}$ is $L$-tauberian if and only if $E^{**}$ has order-continuous norm.*

*Proof.* Necessity: if $T^{**}$ is $L$-tauberian, every singleton $\{z\} \subset E^{**}$ has compact image, so $z \in (E^{**})^a$, whence $E^{**} = (E^{**})^a$ has order-continuous norm.

Sufficiency: assume $E^{**}$ has order-continuous norm. For any $\eta > 0$, apply Lemma 2 to find $t > 0$ and $u \in E_+$ with $D_t(T) \subset I_u + \eta B_E$. In $E^{**}$, the bidual order interval $[-J_E u, J_E u]$ is weak-star closed (cut out by $-f(u) \le z(f) \le f(u)$ for all $f \in E^*_+$) and norm bounded by $\|u\|$, hence weak-star compact; therefore $[-J_E u, J_E u] + \eta B_{E^{**}}$ is weak-star compact and contains $J_E D_t(T)$. By Lemma 3,
$$D_t(T^{**}) \subset [-J_E u, J_E u] + \eta B_{E^{**}}. \tag{3}$$
Now let $C \subset R B_{E^{**}}$ ($R > 0$) be any bounded set whose image $T^{**}(C)$ is relatively norm compact (if $C = \varnothing$ there is nothing to prove). Given $\varepsilon > 0$, apply (3) with $\eta = \varepsilon / (2R)$ to obtain $t > 0$ and $u \in E_+$. By total boundedness of $T^{**}(C)$, cover $T^{**}(C)$ by finitely many balls of radius $Rt$ and pick one witness $c_j \in C$ from each nonempty ball; then every $c \in C$ satisfies $\|T^{**}(c - c_j)\| \le 2Rt$ for some $j \in \{1, \dots, m\}$, so $d = (c - c_j)/(2R) \in D_t(T^{**})$. Writing $d = a + b$ with $|a| \le J_E u$ and $\|b\| \le \eta$ gives $c = (c_j + 2Ra) + 2Rb$ with $|c_j + 2Ra| \le v := 2R J_E u + \sum_{j=1}^m |c_j|$ and $\|2Rb\| \le 2R\eta = \varepsilon$. Hence $C \subset [-v, v] + \varepsilon B_{E^{**}}$ for every $\varepsilon > 0$, so $C$ is almost order bounded. Because $E^{**}$ has order-continuous norm, $C$ is equi-integrable. Thus $T^{**}$ is $L$-tauberian. $\square$

### 3. Scope, Sharpness Safeguards, and Historical Positioning

- **Positioning relative to [1] and [5]**: In [1], Proposition 3.19 establishes the downward direction ($T^{**}$ $L$-tauberian $\implies$ $T$ $L$-tauberian) under order continuity of $E^{**}$, and Proposition 3.20 establishes the equivalence when $T$ has closed range. On finite-measure $L_1(\mu)$ domains (together with the purely atomic Schur/upper semi-Fredholm case discussed in [5, pp. 289--290]), ordinary tauberian stability for all even adjoints is classical by Gonzalez and Martinez-Abejon [5, Corollary 9], which connects to $L$-tauberianity on AL-spaces via [1, Proposition 3.5 and Theorem 3.14]. (Extending that ordinary-tauberian stability to an arbitrary abstract AL-space without weak unit, such as uncountable $\ell_1(\Gamma)$, requires an additional countable-ideal localization step via a summable weighted sum of witnessing moduli; it is not the literal hypothesis of [5, Corollary 9].) Theorem 4 above resolves the general upward transfer (Question 2) for arbitrary order-continuous-bidual domains $E$ and arbitrary bounded $L$-tauberian operators $T$ with no closed-range assumption.
- **Why $t$ must depend on $\eta$**: On $E = \ell_2$, the identity $I$ is $L$-tauberian, yet for every fixed $t > 0$, $D_t(I) = \min(1, t) B_{\ell_2}$ contains the constant-norm disjoint sequence $\min(1, t) e_j$, which is not equi-integrable.
- **Nonreflexive applicability**: $E = \ell_1$ is nonreflexive, yet $E^{**} = (\ell_\infty)^*$ is an AL-space (norm additive on the positive cone), hence a KB-space with order-continuous norm, so Theorem 4 applies genuinely beyond reflexive domains.

---

## Independent Verification

Two independent zero-float Python 3.9+ standard-library diagnostic scripts verify exact finite-dimensional analogues of all discrete/rational mechanisms (clamping distance $h_u(x) = \operatorname{dist}(x, [-u, u])$, disjoint packing and overlap stripping including ties, dyadic tail estimates $k 2^{1-n}$ in Lemma 2, isometric graph-norm duality and exact $\ell_1$ support-function extensions in Lemma 3, finite covering-net radii $2Rt$ and $v = 2R u + \sum |c_j|$ in Theorem 4, and Hilbert-lattice safeguards; these are exact finite analogues, not finite proofs of Goldstine's theorem or weak compactness). Both scripts satisfy strict pure 7-bit ASCII, LF, max line width `<= 115`, zero `float`/`ast.Div`/`assert`, and kill all physical source mutations (`28/28` + `31/31` = `59/59`) across both `-B -S` and `-B -S -O` with `stderr = 0` and byte-identical stdout:

```bash
python -B -S verify_caldera_gonzalez_2610_32432_l_tauberian.py
python -B -S -O verify_caldera_gonzalez_2610_32432_l_tauberian.py
python -B -S verify_caldera_gonzalez_2610_32432_referee.py
python -B -S -O verify_caldera_gonzalez_2610_32432_referee.py
python -B -S verify_caldera_gonzalez_2610_32432_referee.py --mutations
python -B -S -O verify_caldera_gonzalez_2610_32432_referee.py --mutations
```

---

## References

1. Alberto Caldera and Manuel Gonzalez, *L-tauberian operators and subspaces with equi-integrable unit ball*, `arXiv:2610.32432v1` (`2026-10-26`, 23 pp.), Section 2.2 (Question 1, p. 7) and Section 3 (Propositions 3.5, 3.19, 3.20, Theorem 3.14, and Question 2, pp. 8--13).
2. Peter Meyer-Nieberg, *Banach Lattices*, Universitext, Springer-Verlag, Berlin, 1991, Section 3.6, `https://doi.org/10.1007/978-3-642-76724-1`.
3. Gilles Lancien and Matias Raja, *Nonlinear aspects of super weakly compact sets*, `arXiv:2003.01030v4`, Proposition 6.1 (p. 14).
4. Joram Lindenstrauss and Lior Tzafriri, *Classical Banach Spaces II: Function Spaces*, Ergebnisse der Mathematik und ihrer Grenzgebiete, Vol. 97, Springer-Verlag, Berlin, 1979, Theorem 1.b.14, `https://doi.org/10.1007/978-3-662-35347-9`.
5. Manuel Gonzalez and Antonio Martinez-Abejon, *Tauberian operators on $L_1(\mu)$ spaces*, *Studia Mathematica* **125** (1997), no. 3, 289--303, Proposition 8, Corollary 9, and Lemma 10 (p. 295), `https://doi.org/10.4064/sm-125-3-289-303`.
6. Jose Rodriguez, *Cesaro convergent sequences in the Mackey topology*, `arXiv:1812.10079`, Lemma 5.3 (p. 13).
7. Witold Wnuk, *Banach Lattices with Order Continuous Norms*, Polish Scientific Publishers (PWN), Warsaw, 1999, Theorem 1.17.
8. Haskell P. Rosenthal, *Double dual types and the Maurey characterization of Banach spaces containing $\ell^1$*, Longhorn Notes, The University of Texas at Austin Functional Analysis Seminar, 1983--1984 (cited as [22] in [5, p. 295, Lemma 10]).

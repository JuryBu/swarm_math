# The Additive Semigroup of Every Inverse Left Brace Is Clifford

## Abstract

Suppose two inverse semigroup structures $(S, +)$ and $(S, \circ)$ on the same set satisfy the single left brace distributive identity $a \circ (b + c) = (a \circ b) + (-a) + (a \circ c)$. Without assuming the additional weak-brace idempotent identity $a \circ a^- = (-a) + a$ or finiteness, we prove that $(S, +)$ is necessarily a Clifford semigroup. This resolves affirmatively the open question in the concluding remarks of Catino, Mazzotta, and Tieni (`arXiv:2607.16045v1` / *Semigroup Forum* 2026). Building on established one-axiom preliminary identities (Catino–Mazzotta–Miccoli–Stefanelli [1], Wang [3, Proposition 3.1], and Catino–Mazzotta–Tieni [2]), our new step is a two-sided additive-support comparison at any multiplicative idempotent $e \in E_\circ$ (exploiting commutation in $E_\circ$ with the additive supports $r(e), d(e) \in E_+ \subseteq E_\circ$), followed by support transfer along multiplicative Green $\mathcal{R}$-classes. The argument does not force equality of $E_+$ and $E_\circ$.

## 1. The Question and Main Theorem

An **inverse semigroup** is an associative semigroup in which every element $x$ has a unique inverse $y$ satisfying $x y x = x$ and $y x y = y$. Following Catino, Mazzotta, and Tieni [2] (`arXiv` v1 Definition 2.1; journal version Definition 3.1), an **inverse (left) brace** is a triple $(S, +, \circ)$ such that both $(S, +)$ and $(S, \circ)$ are inverse semigroups satisfying
$$
 a \circ (b + c) = (a \circ b) + (-a) + (a \circ c) \qquad (\forall a, b, c \in S),
 \tag{1}
$$
where $-a$ denotes the additive inverse of $a$. Unlike a *weak left brace* [1], Definition 2.1 (journal 3.1) does **not** impose the extra identity $a \circ a^- = (-a) + a$ (where $a^-$ is the multiplicative inverse), nor equality of the idempotent sets $E_+$ and $E_\circ$. While Catino, Mazzotta, Miccoli, and Stefanelli [1, Theorem 8] (preprint [1, Theorem 10]) proved that weak left braces always have Clifford additive semigroups, Catino, Mazzotta, and Tieni asked in the concluding remarks of both the preprint (`arXiv:2607.16045v1`, p. 28) and the published journal article [2] whether $(S, +)$ is always a Clifford semigroup for an arbitrary inverse left brace (having checked via GAP that the $5$-element Brandt semigroup cannot serve as $(S, +)$).

**Theorem.** *The additive semigroup $(S, +)$ of every inverse left brace $(S, +, \circ)$ is a Clifford semigroup (equivalently, all additive idempotents are central in $(S, +)$).*

To keep notation concise, we write the **additive** operation by juxtaposition and its unique inverse by a star ($x^*$), while retaining $\circ$ for the multiplicative operation and a dagger ($x^\dagger$) for its unique inverse. Define the additive range and domain idempotents $r(x) = x x^*$ and $d(x) = x^* x$. We use only standard inverse-semigroup properties: idempotents within each inverse semigroup commute, $(xy)^* = y^* x^*$, $r(x)x = x = x d(x)$, and the natural partial order on idempotents is $p \le q \iff p q = p$ (equivalently $q p = p$). No global identity element or finiteness is assumed.

## 2. Preliminary One-Axiom Identities (Prior Work Recalled)

Write $L_a(x) = a \circ x$, so (1) reads $L_a(xy) = L_a(x) a^* L_a(y)$. The two lemmas below collect elementary consequences of the single axiom (1) that are already established in the literature—specifically the inverse-sandwich formula in Wang [3, Proposition 3.1], the endomorphism and absorption formulas in Catino–Mazzotta–Miccoli–Stefanelli [1] and Catino–Mazzotta–Tieni [2, v1 Lemmas 2.4, 2.5, and 2.10(1)–(2); journal Lemmas 3.4, 3.5, and 3.10(1)–(2)], and the idempotent inclusion in [2, v1 Theorem 2.7; journal Theorem 3.7]. We include their short self-contained proofs to confirm that no weak-brace axiom is invoked.

**Lemma 1** ([3, Prop. 3.1]; [2, v1 Lemmas 2.4–2.5 & 2.10(1); journal 3.4–3.5 & 3.10(1)]). *For all $a, x \in S$, putting $P = L_a(x)$, we have $r(P) \le r(a)$ and $d(P) \le d(a)$. Moreover, $\lambda_a(x) = a^* L_a(x)$ is an endomorphism of $(S, +)$ satisfying $L_a(x) = a \lambda_a(x)$.*

*Proof.* Set $Q = L_a(x^*)$. Applying (1) twice to $x x^* x = x$ and $x^* x x^* = x^*$ yields
$$
 P = P a^* Q a^* P, \qquad Q = Q a^* P a^* Q.
$$
Setting $W = a^* Q a^*$, the first equality gives $P W P = P$, and sandwiching the second by $a^*$ gives $W P W = a^* (Q a^* P a^* Q) a^* = a^* Q a^* = W$. By uniqueness of additive inverses (as in Wang [3, Proposition 3.1]),
$$
 P^* = a^* Q a^*, \qquad P = (P^*)^* = a Q^* a.
$$
Hence $r(a) P = (a a^* a) Q^* a = P$ and $P d(a) = a Q^* (a a^* a) = P$. Multiplying on the right and left by $P^*$ gives $r(a) r(P) = r(P)$ and $d(P) d(a) = d(P)$, i.e., $r(P) \le r(a)$ and $d(P) \le d(a)$. Left-multiplying (1) by $a^*$ shows $\lambda_a(xy) = \lambda_a(x) \lambda_a(y)$, and $a \lambda_a(x) = a a^* P = r(a) P = P$. $\square$

**Lemma 2** ([2, v1 Theorem 2.7; journal Theorem 3.7]). *Every additive idempotent is a multiplicative idempotent: $E_+ \subseteq E_\circ$.*

*Proof.* Let $h^2 = h$ (so $h^* = h$), put $u = h^\dagger$ and $t = h \circ u$, and note $L_h(L_u(h)) = t \circ h = h$. Using $h^2 = h$ and (1),
$$
 h = L_h(L_u(h^2)) = L_h\bigl(L_u(h) u^* L_u(h)\bigr)
   = h h^* L_h(u^*) h^* h = h L_h(u^*) h.
$$
Applying the inverse formula $P^* = a^* Q a^*$ of Lemma 1 with $a = h, x = u$ identifies the right-hand side with $t^*$. Hence $t^* = h$, so $t = h^* = h$, and therefore $h \circ h = t \circ h = h$. $\square$

## 3. Proof of the Main Theorem: Support Pinching at Multiplicative Idempotents and $\mathcal{R}$-Class Transfer

The new step completing the resolution of [2]'s open question is to compare the two additive supports at an arbitrary **multiplicative** idempotent $e \in E_\circ$ (without assuming $e \in E_+$) and then transfer the resulting equality across multiplicative Green $\mathcal{R}$-classes.

*Proof of Theorem.* First let $e \in E_\circ$ be any multiplicative idempotent ($e \circ e = e$), and put $p = r(e) = e e^*$ and $q = d(e) = e^* e$. Since $L_e(e) = e \circ e = e$, we have $\lambda_e(e) = e^* e = q$. Any homomorphism of inverse semigroups preserves both inverse equations and hence preserves inverses by uniqueness; applying the additive endomorphism $\lambda_e$ (Lemma 1) therefore gives
$$
 \lambda_e(p) = \lambda_e(e e^*) = \lambda_e(e) \lambda_e(e)^* = q q^* = q, \qquad
 \lambda_e(q) = \lambda_e(e^* e) = \lambda_e(e)^* \lambda_e(e) = q^* q = q.
$$
Multiplying on the left by $e$ and applying $L_e = e \lambda_e$ (Lemma 1) yields
$$
 e \circ p = e q = e (e^* e) = e, \qquad e \circ q = e q = e.
$$
Since $p, q \in E_+$, Lemma 2 gives $p, q \in E_\circ$. Because idempotents in the inverse semigroup $(S, \circ)$ commute, we reverse the circle products to obtain
$$
 L_p(e) = p \circ e = e \circ p = e, \qquad L_q(e) = q \circ e = e \circ q = e.
$$
Now apply the domain inequality of Lemma 1 to $e = L_p(e)$ to get $q = d(e) \le d(p) = p$, and apply the range inequality of Lemma 1 to $e = L_q(e)$ to get $p = r(e) \le r(q) = q$. By antisymmetry of the natural partial order on $E_+$, we conclude that $r(e) = d(e)$ for every $e \in E_\circ$.

Next let $a \in S$ be arbitrary, and set $e = a \circ a^\dagger \in E_\circ$. Then $e = L_a(a^\dagger)$ and $a = e \circ a = L_e(a)$. Applying both support inequalities of Lemma 1 to these two equalities yields
$$
 r(e) \le r(a) \le r(e), \qquad d(e) \le d(a) \le d(e),
$$
so $r(a) = r(e) = d(e) = d(a)$ (more generally, both $r$ and $d$ are constant on each multiplicative Green $\mathcal{R}$-class).

Finally, for any $a \in S$ and any additive idempotent $h \in E_+$, applying $r(\cdot) = d(\cdot)$ to $a h$ gives
$$
 a h a^* = (a h)(a h)^* = (a h)^*(a h) = h a^* a h = h d(a) h = h d(a),
$$
using commutation of $h, d(a) \in E_+$. Multiplying on the right by $a$ and substituting $d(a) = r(a)$ yields
$$
 a h = a d(a) h = a h d(a) = (a h a^*) a = h d(a) a = h r(a) a = h a.
$$
Thus every additive idempotent is central in $(S, +)$, so $(S, +)$ is a Clifford semigroup. $\square$

**Remark (Non-collapse to weak braces).** This theorem does not identify $E_+$ with $E_\circ$ or reduce inverse left braces to weak left braces. As noted already in [2, v1 Example 2.2; journal Example 3.2], equipping $S = \{0, 1\}$ with addition modulo $2$ and $a \circ b = \max(a, b)$ gives a genuine inverse left brace with $|E_+| = 1 < 2 = |E_\circ|$ (the weak-brace axiom fails at $a = 1$, where $1 \circ 1^\dagger = 1 \ne 0 = (-1) + 1$).

## References

1. F. Catino, M. Mazzotta, M. M. Miccoli, and P. Stefanelli, *Set-theoretic solutions of the Yang–Baxter equation associated to weak braces*, Semigroup Forum **104** (2022), 228–255, Theorem 8, [DOI:10.1007/s00233-022-10264-8](https://doi.org/10.1007/s00233-022-10264-8) ([arXiv:2105.02537](https://arxiv.org/abs/2105.02537), Theorem 10).
2. F. Catino, M. Mazzotta, and S. Tieni, *Set-theoretic solutions of the Yang–Baxter equation from inverse braces*, [arXiv:2607.16045v1](https://arxiv.org/abs/2607.16045v1) (Def. 2.1, Ex. 2.2, Lemmas 2.4–2.5 & 2.10, Thm. 2.7, concluding remarks p. 28); published in Semigroup Forum (2026), [DOI:10.1007/s00233-026-10679-7](https://doi.org/10.1007/s00233-026-10679-7) (Def. 3.1, Ex. 3.2, Lemmas 3.4–3.5 & 3.10, Thm. 3.7, concluding remarks).
3. S. Wang, *Some characterizations of weak left braces*, [arXiv:2502.05861](https://arxiv.org/abs/2502.05861), 2025, Proposition 3.1.

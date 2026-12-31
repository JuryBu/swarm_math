# Wild Polynomials with the Same Berkovich Julia Set and Trivial Affine Symmetry

## Abstract

We construct two degree-nine polynomials inducing separable morphisms over the completed algebraic closure of the Laurent series field $\mathbb{F}_3((t))$ in characteristic three. Their Berkovich Julia sets coincide and form an infinite compact set of classical points, the group of affine linear symmetries of that Julia set is trivial, and the two polynomials have no common positive iterate (although they commute). The construction descends an additive Drinfeld-module Cantor repeller through the squaring map, and a third-order inverse-branch calculation rules out all non-$\mathbb{F}_3$ scalar endomorphisms of the additive repeller. This disproves the finite-symmetry rigidity conjecture of Gong and Yap (arXiv:2607.19252v2, Conjecture 1.9, `\label{IntroConjecture2}`). Every polynomial of degree at least two sharing this Julia set is wild of degree a positive power of nine, so the construction does not touch their separate tame-polynomial rigidity conjecture (Conjecture 1.8).

## 1. The Construction and Main Theorem

Write $K = \widehat{\overline{\mathbb{F}_3((t))}}$ for the completed algebraic closure of $\mathbb{F}_3((t))$, normalize the valuation by $v(t) = 1$, and put $r = |t| < 1$. Let $C = \mathbb{F}_{3^7} \subset K$, and fix any element $u \in C \setminus \mathbb{F}_3$; since $7$ is prime, $u$ has degree $7$ over $\mathbb{F}_3$ (for concreteness, one may take a root of the irreducible polynomial $X^7 + X^2 - 1 \in \mathbb{F}_3[X]$, though nothing depends on this choice). Set
$$
D := \mathbb{F}_3 + \mathbb{F}_3 u, \qquad h := u^3 - u \in C^\times, \qquad E := h^{-2}, \qquad B := -(1 + E),
$$
and define
$$
P(X) := X + B X^3 + E X^9, \qquad Q(X) := \frac{P(X)}{t}, \qquad Q_1(X) := Q(X) + X,
$$
$$
F_c(Y) := Y \left(\frac{1 + B Y + E Y^4}{t} + c\right)^2, \qquad c \in \{0, 1\}.
$$

Write $A_c(Y) := t^{-1}(1 + B Y + E Y^4) + c$ and $s_c := A_c(0) = t^{-1} + c \neq 0$, so $F_c(Y) = Y A_c(Y)^2$ has leading term $E^2 t^{-2} Y^9 \neq 0$. In characteristic $3$, we have $A_c(Y) + 2 Y A_c'(Y) = s_c$, and therefore
$$
F_c'(Y) = A_c(Y)\bigl(A_c(Y) + 2 Y A_c'(Y)\bigr) = s_c A_c(Y) \not\equiv 0.
$$
Hence both $F_0$ and $F_1$ induce *separable* polynomial morphisms $\mathbb{A}^1_K \to \mathbb{A}^1_K$ (note that as polynomials they are *not* square-free: since $A_c(0) = s_c \neq 0$ and $2y A_c'(y) = s_c \neq 0$ whenever $A_c(y) = 0$, each $F_c$ has a simple root at $0$ and four distinct nonzero roots of multiplicity two).

**Theorem 1.** Over $K = \widehat{\overline{\mathbb{F}_3((t))}}$, the degree-nine polynomials $F_0$ and $F_1$ induce separable morphisms sharing the same Berkovich Julia set $J$. The set $J$ is an infinite compact set of classical points (so neither map has potential good reduction), its affine linear stabilizer $\operatorname{Aut}(J) = \{z \mapsto a z + b : a \in K^\times, b \in K, aJ + b = J\}$ is trivial, and $F_0$ and $F_1$ admit no common positive iterate (although $F_0 \circ F_1 = F_1 \circ F_0$). In particular, Conjecture 1.9 (`\label{IntroConjecture2}`) of Gong and Yap [1]—which predicts that for any complete algebraically closed non-Archimedean field (possibly of positive characteristic), whenever $|\operatorname{Aut}(J)| < \infty$ every polynomial of degree $\ge 2$ with Julia set $J$ takes the form $\sigma \circ g^{\circ n}$ for a fixed minimal-degree generator $g$ and $\sigma \in \operatorname{Aut}(J)$—is false.

**Context and provenance.** In [1, Section 1.4], Gong and Yap already noted wild examples sharing a Julia set (such as $J = \mathbb{Z}_p$) without common iterates, but those sets carry an infinite group of affine translations and therefore do not contradict Conjecture 1.9. On the lifting side, setting $\phi_T = Q$ and $\phi_{T+1} = Q + I$ (corresponding to $T \mapsto t^{-1}$) identifies $Q$ and $Q_1$ as endomorphisms of a rank-$2$ Drinfeld $\mathbb{F}_3[T]$-module; the equality of their full Berkovich filled Julia sets and the compact module structure of the classical repeller are covered by Ingram [3, Lemma 3.1 and Proposition 3.2] (we include a brief self-contained derivation in Section 2 for completeness). The essential new ingredient here is the third-order scalar obstruction after descending through $\pi(X) = X^2$, which eliminates all nontrivial affine symmetries of $J$ and yields a genuine counterexample to Conjecture 1.9. Section 5 proves that the minimal degree among all polynomials with Julia set $J$ is $9$ and that none of them is tame, confirming that Conjecture 1.8 of [1] (the tame-polynomial rigidity conjecture) remains untouched.

## 2. The Additive Repeller and Its Squaring Quotient

Notice that $P$ is $\mathbb{F}_3$-additive and factors as
$$
P(X) = \frac{(X^3 - X)^3 - h^2 (X^3 - X)}{h^2}.
$$
For $X = i + j u$ ($i, j \in \mathbb{F}_3$), we have $X^3 - X = j h$, so $P$ vanishes at all nine distinct elements of $D$, which therefore exhaust its roots in $K$: $P(X) = E \prod_{d \in D} (X - d)$. Every nonzero difference of elements of $D$, every nonzero root of $P$, and every nonzero coefficient of $P$ lies in $C^\times$ and hence has norm $1$.

Let $\mathcal{A} = \overline{\mathcal{D}}(0, 1)$ be the closed Berkovich unit disk. For any multiplicative seminorm $\zeta \in \mathbb{A}^{1,\mathrm{an}}_K$ with $|X|_\zeta > 1$, the leading term dominates and $|Q(X)|_\zeta = r^{-1} |X|_\zeta^9$, so orbits outside $\mathcal{A}$ escape to $\infty$. Inside $\mathcal{A}$, at most one factor $|X - d|_\zeta$ ($d \in D$) can be strictly less than $1$ (otherwise the difference of two distinct digits would have norm $< 1$); hence $Q^{-1}(\mathcal{A})$ consists precisely of the nine pairwise disjoint closed Berkovich disks $|X - d| \le r$ ($d \in D$).

On the closed disk $|y| \le 1$, solving $P(x) = t y$ by iterating $x \mapsto t y - B x^3 - E x^9$ on $|x| \le r$ is a uniform contraction of Lipschitz constant at most $r^2$ in the Gauss norm of $K\langle y \rangle$. This yields an analytic inverse branch $T : \mathcal{A} \to \overline{\mathcal{D}}(0, r)$ with $Q \circ T = \mathrm{id}$ on $\mathcal{A}$ and $T \circ Q = \mathrm{id}$ on $\overline{\mathcal{D}}(0, r)$. Moreover, $|P(x) - P(z)| = |x - z|$ on $|x|, |z| \le r$, so $T$ is $\mathbb{F}_3$-additive and multiplies classical distances by $r$, and its translates $y \mapsto d + T(y)$ ($d \in D$) supply all nine analytic inverse branches of $Q$ on $\mathcal{A}$. Composing $n$ branches maps $\mathcal{A}$ onto a closed disk of radius $r^n$. Along any infinite chain of nested disks, completeness of $K$ makes the centers converge to a unique classical point $x \in K$; any Berkovich seminorm in the intersection satisfies $|X - x|_\zeta \le r^n$ for all $n$ and therefore coincides with the classical evaluation point $x$ (ruling out any surviving type II, III, or IV points without requiring spherical completeness). Thus the full Berkovich filled Julia set of $Q$ is
$$
V = \left\{\sum_{n=0}^{\infty} T^n(d_n) : d_n \in D\right\},
$$
with $T^0 = \mathrm{id}$. Digit addresses are unique: if two points first differ at index $m$, their distance is exactly $r^m$. Because the contraction starting from $0$ preserves $C[[t]]$ (closed in $K$), $V$ is a compact $\mathbb{F}_3$-additive subgroup of $C[[t]]$ with $V = -V$ and nonzero distance spectrum $\{r^m : m \ge 0\}$ at every point.

In the composition ring of $\mathbb{F}_3$-additive polynomials, $Q$ and the identity $I$ commute, so $(Q + I)^{\circ n} = \sum_{j=0}^n \binom{n}{j} Q^{\circ j}$ and $Q^{\circ n} = \sum_{j=0}^n (-1)^{n-j} \binom{n}{j} (Q + I)^{\circ j}$ with coefficients in $\mathbb{F}_3$ (of norm $\le 1$). By the ultrametric inequality at every multiplicative seminorm, $Q$ and $Q_1 = Q + I$ have the exact same full Berkovich filled Julia set $V$ (consistent with Ingram [3, Lemma 3.1 and Proposition 3.2]).

Now let $\pi(X) = X^2$. Direct polynomial expansion gives the semiconjugacy $\pi \circ (Q + c I) = F_c \circ \pi$ for $c \in \{0, 1\}$. Since $\pi$ is a finite surjective morphism on the Berkovich affine line satisfying $|Y|_{\pi(\zeta)} = |X|_\zeta^2$, both $F_0$ and $F_1$ have full Berkovich filled Julia set
$$
K_{F_c} = J := \pi(V) = \{x^2 : x \in V\}.
$$
Because $V$ is an infinite compact set of classical points and $\pi$ is finite-to-one, $J$ is an infinite compact set of classical points (containing $0$ and $1$). Every Berkovich neighborhood of a classical point contains nonclassical points along the path toward $\infty$, so $J$ has empty Berkovich interior; hence $J_{F_c} = \partial K_{F_c} = K_{F_c} = J$. Since $J$ is not a singleton, neither $F_0$ nor $F_1$ has potential good reduction. Moreover, since $Q$ and $Q_1$ commute and $\pi$ is surjective, $F_0 \circ F_1 = F_1 \circ F_0$.

## 3. The Third-Order Scalar Obstruction

**Lemma 2.** If $a \in K$ satisfies $a V \subseteq V$, then $a \in \mathbb{F}_3$.

*Proof.* Since $1 \in V$, we have $a \in V \subseteq C[[t]]$. Suppose first $v(a) = 0$ with residue $\alpha \in C^\times$. Multiplying constant digits $d \in D \subseteq V$ by $a$ and reducing modulo $t$ yields $\alpha D \subseteq D$, hence $\alpha D = D$ by finiteness. Writing $\alpha = i + j u$ ($i, j \in \mathbb{F}_3$), the condition $\alpha u = i u + j u^2 \in D = \mathbb{F}_3 + \mathbb{F}_3 u$ forces $j = 0$ because $1, u, u^2$ are $\mathbb{F}_3$-linearly independent (as $[\mathbb{F}_3(u) : \mathbb{F}_3] = 7 > 2$). Thus $\alpha \in \mathbb{F}_3^\times$. Subtracting $\alpha \in \mathbb{F}_3$ preserves $a V \subseteq V$ and reduces the proof to ruling out any nonzero $a \in C[[t]]$ of valuation $e := v(a) \ge 1$.

Write
$$
a = \alpha t^e + \gamma t^{e+1} + \beta t^{e+2} + O(t^{e+3}), \qquad \alpha \in C^\times,\ \gamma, \beta \in C.
$$
We first determine the expansion of $T^n(d)$ through order $n + 2$. For $d \in D$, substituting $T(d) = t d + O(t^3)$ into $T(d) + B T(d)^3 + E T(d)^9 = t d$ gives $T(d) = t d - B t^3 d^3 + O(t^4)$. For $n \ge 1$ and any $x \in C[[t]]$ with $v(x) \ge n$, the equation $T(x) = t x - B T(x)^3 - E T(x)^9$ gives $T(x) = t x + O(t^{3n+3})$; since $3n + 3 \ge n + 4$ for every $n \ge 1$, induction on $n$ yields
$$
T^n(d) = t^n d - B t^{n+2} d^3 + O(t^{n+3}) \qquad (\forall n \ge 1,\ \forall d \in D).
$$
For any element $x = \sum_{m \ge 0} T^m(d_m) \in V$ with $v(x) \ge e \ge 1$, uniqueness of addresses forces $d_0 = \cdots = d_{e-1} = 0$, so the coefficients of $x$ at $t^e, t^{e+1}, t^{e+2}$ are respectively
$$
d_e, \qquad d_{e+1}, \qquad d_{e+2} - B d_e^3, \qquad (d_e, d_{e+1}, d_{e+2} \in D).
$$
Applying this to $x = a d \in V$ for every $d \in D$ first gives $\alpha d \in D$ for all $d \in D$, hence $\alpha \in \mathbb{F}_3^\times$ as above (so $\alpha^3 = \alpha$). Comparing the coefficient of $t^{e+2}$ then requires
$$
\beta d + B (\alpha d)^3 = \beta d + B \alpha d^3 \in D \qquad (\forall d \in D).
$$
Evaluating at $d = u$ and subtracting $u$ times the condition at $d = 1$ eliminates $\beta$ and yields
$$
B \alpha (u^3 - u) \in D + u D = \operatorname{span}_{\mathbb{F}_3}(1, u, u^2).
$$
Since $\alpha \in \mathbb{F}_3^\times$ and $h = u^3 - u$, this says $B h = -h - h^{-1} = S(u)$ for some polynomial $S(X) \in \mathbb{F}_3[X]$ of degree at most $2$. Clearing the denominator $h = u^3 - u$ implies that the monic degree-$6$ polynomial $(X^3 - X)^2 + S(X)(X^3 - X) + 1 \in \mathbb{F}_3[X]$ vanishes at $u$, contradicting $[\mathbb{F}_3(u) : \mathbb{F}_3] = 7$. This excludes every $e \ge 1$ simultaneously and proves Lemma 2. $\square$

## 4. Trivial Affine Stabilizer and Absence of Common Iterates

The point $0 \in J$ is canonically distinguished by the local metric structure of $J$. At $0$, the set of nonzero distances $\{|y^2 - 0| : y \in V \setminus \{0\}\}$ is precisely $\{r^{2n} : n \ge 0\}$, skipping all odd powers of $r$. At any nonzero point $w^2 \in J$ ($w \in V \setminus \{0\}$, $k := v(w) \ge 0$), suppose $y \in V$ satisfies $0 < |y^2 - w^2| < r^{2k}$. Because $(y - w) - (y + w) = -2w$ has norm $r^k$ (as $|2| = 1$ in characteristic $3$) and $|(y - w)(y + w)| < r^{2k}$, one factor has norm strictly less than $r^k$ and the other has norm exactly $r^k$; the smaller factor is a nonzero element of $V$, hence has norm $r^n$ for some integer $n > k$, giving $|y^2 - w^2| = r^{n+k}$. Conversely, setting $y = w + T^n(1) \in V$ realizes every distance $r^{n+k}$ for all $n > k$. Thus near every nonzero point of $J$, the nonzero distance spectrum contains all sufficiently small *consecutive* integral powers of $r$.

Since $J$ has finite positive diameter $1$ (containing $0$ and $1$ inside the closed unit disk), any affine linear symmetry $\sigma(Y) = \lambda Y + \mu$ preserving $J$ must satisfy $|\lambda| = 1$, hence is an isometry of $J$. By the local distance spectrum, $\sigma$ must fix the unique point $0$ lacking odd powers, so $\mu = 0$. Pick $b \in K$ with $b^2 = \lambda$. For every $x \in V$, $(bx)^2 = \lambda x^2 \in J = \pi(V)$, so $bx \in \pi^{-1}(\pi(V)) = V \cup (-V) = V$. Lemma 2 forces $b \in \mathbb{F}_3^\times = \{\pm 1\}$, whence $\lambda = b^2 = 1$ and $\sigma = \mathrm{id}$. Therefore $\operatorname{Aut}(J) = \{\mathrm{id}\}$.

At their common fixed point $0$, the multipliers of $F_0$ and $F_1$ are $F_0'(0) = t^{-2}$ and $F_1'(0) = (t^{-1} + 1)^2$, whose ratio is $(1 + t)^2$. If $F_0^{\circ m} = F_1^{\circ n}$ for positive integers $m, n$, comparing degrees gives $9^m = 9^n$, hence $m = n$; comparing multipliers at $0$ then forces $(1 + t)^{2n} = 1$, impossible because $(1 + t)^{2n} \in \mathbb{F}_3[t]$ is monic of degree $2n \ge 2$ (even when $3 \mid n$).

Finally, let $g \in K[Y]$ be any polynomial of minimal degree $\ge 2$ with $J_g = J$. If Conjecture 1.9 held, triviality of $\operatorname{Aut}(J)$ would force $F_0 = g^{\circ m}$ and $F_1 = g^{\circ n}$ for some $m, n \ge 1$; since $\deg F_0 = \deg F_1 = 9$, we would obtain $m = n$ and hence $F_0 = F_1$, a contradiction. This proves Theorem 1.

## 5. Minimal Degree Nine and Separation from the Tame Conjecture

We verify that the minimal degree among all polynomials $R \in K[Y]$ of degree $d \ge 2$ with $J_R = J$ is $9$ and that every such $R$ is wild, so Conjecture 1.8 of [1] (which assumes $J$ is the Julia set of at least one tame polynomial without potential good reduction) is unaffected.

Let $R \in K[Y]$ have degree $d \ge 2$ and $J_R = J$. In the Berkovich affine line $\mathbb{A}^{1,\mathrm{an}}_K$ (an $\mathbb{R}$-tree whose classical points are endpoints), deleting the compact set of endpoints $J$ leaves a path-connected complement (no arc between two points passes through a third endpoint). On $\mathbb{A}^{1,\mathrm{an}}_K \setminus J$, the filled Julia set $K_R$ is relatively clopen and misses escaping points near $\infty$, forcing $K_R = \partial K_R = J$. By potential theory on $\mathbb{P}^{1,\mathrm{an}}_K$ [2, Theorem 10.91], the canonical invariant measure $\mu_R$ equals the equilibrium probability measure $\mu$ of $K_R = J$ relative to $\infty$, so all polynomials sharing $J$ share the same balanced probability measure $\mu$ ($R^* \mu = d \mu$).

For $Q$, every inverse branch is univalent, so its canonical measure $\nu$ is the uniform product probability on digit addresses (assigning mass $9^{-N}$ to each level-$N$ cylinder). For any nonexceptional classical $z \in V \setminus \{0\}$ outside the countable grand orbits of $0$ and exceptional points, $\pi$ maps $Q^{-\circ n}(z)$ bijectively onto $F_0^{-\circ n}(z^2)$ without ramification (since $Q' = t^{-1}$ and the two opposite signs in each $\pi$-fiber lift to $z$ and $-z$ respectively); taking the equidistribution limit (or checking directly that $\pi_* \nu$ has constant logarithmic potential on $J$) gives $\mu = \pi_* \nu$.

At any nonzero $w^2 \in J$, for $0 < s < |w|^2$ the preimage $\pi^{-1}(\overline{B}(w^2, s)) \cap V$ consists of two disjoint opposite closed balls in $V$ centered at $\pm w$ of radius $s/|w|$, hence two opposite cylinders of equal integer depth $N$, giving $\mu(\overline{B}(w^2, s)) = 2 \cdot 9^{-N}$.

Now factor $R(Y) = S(Y^e)$ where $e = 3^j$ ($j \ge 0$) and $S' \not\equiv 0$. Pick $x \in J$ with $x \neq 0$, $R(x) \neq 0$, and $S'(x^e) \neq 0$ (excluding finitely many points). On a sufficiently small closed ball $U$ about $x$, $S$ is an analytic isomorphism near $x^e$ and Frobenius $Y \mapsto Y^e$ is bijective on classical points of $K$, so $R$ maps $U$ onto a closed ball about $R(x)$ transforming small distances by $s \mapsto |S'(x^e)| s^e$; by complete invariance of $J$, $R$ restricts to a bijection between $U \cap J$ and $R(U) \cap J$. Since the small distance spectra at both $x$ and $R(x)$ contain all consecutive sufficiently small powers of $r$, the transformed ratio $r^e$ forces $e = 1$. Shrinking $U$ so that $R|_U$ is univalent of local degree $1$, balance yields $\mu(R(U)) = d\,\mu(U)$. Since both $\mu(U)$ and $\mu(R(U))$ equal $2$ times an integral power of $9$ and $d \ge 2$, we obtain $d = 9^m$ for some integer $m \ge 1$. Thus the minimal degree is $9$ (attained by $F_0, F_1$). Moreover, on any sufficiently large disk the Weierstrass degree of $R$ equals $d = 9^m$, which is divisible by the residue characteristic $3$, so by the disk criterion for tameness [1, Section 4] no polynomial sharing $J$ is tame.

## 6. A Parallel Necessary Degree Condition for a Tame Family

For contrast, over any algebraically closed complete non-Archimedean field of odd residue characteristic $p \ge 3$ and $0 < |a| < 1$, the quadratic map $L(X) = (X^2 - 1)/a$ is tame ($\deg L = 2 < p$). Its filled Julia set is a classical two-branch Cantor set in the unit disk, with consecutive distance spectrum $\{|a|^n : n \ge 0\}$ at every point and uniform cylinder masses $2^{-N}$. Applying the exact same local distance-spectrum and balance argument as in Section 5 shows that every polynomial sharing $J_L$ induces a separable morphism and has degree a power of two (automatically separable in characteristic $0$). Thus the numerical degree restriction predicted by the tame conjecture holds for this family even without assuming the second map is tame, though matching degrees alone does not establish equality up to symmetry.

## References

[1] C. Gong and J. W. Yap, *Non-Archimedean rigidity and uniformity for common preperiodic points*, arXiv:2607.19252v2 (2026), Section 1.4, Conjectures 1.8 and 1.9 (`\label{IntroConjecture2}`).

[2] M. Baker and R. Rumely, *Potential Theory and Dynamics on the Berkovich Projective Line*, Mathematical Surveys and Monographs 159, American Mathematical Society, 2010.

[3] P. Ingram, *The filled Julia set of a Drinfeld module and uniform bounds for torsion*, arXiv:1210.3059v2 (v1 2012-10-10; v2 2013-08-08), Lemma 3.1 and Proposition 3.2.

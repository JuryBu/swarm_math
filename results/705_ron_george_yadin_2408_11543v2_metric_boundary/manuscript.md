# Finite metric-functional boundaries force virtual cyclicity

## Abstract

Let an infinite finitely generated group carry a proper, left-invariant, integer-valued metric. If the pointwise closure of its normalized distance functions contains only finitely many nonprincipal functions, the group is virtually infinite cyclic. This gives a negative answer to Question 2.17 of Ron-George and Yadin. We do not assume geodesicity, quasi-isometry to a word metric, or unboundedness of the boundary functions. Outside a finite set in a finite-index subgroup, the metric length has exactly constant discrete gradient on each of finitely many connected components.

## 1. Statement and motivation

For a group $G$ with a left-invariant metric $d$, write $1$ for its identity, $L(x)=d(1,x)$, and
$$
 b_x(y)=d(x,y)-L(x),\qquad X=\overline{\{b_x:x\in G\}}\subseteq\mathbb R^G,
 \qquad D=X\setminus\{b_x:x\in G\}.
$$
Here the closure is taken in the topology of pointwise convergence. Normalization $f(1)=0$ and the pairwise $1$-Lipschitz inequalities are closed conditions, so taking the closure inside the full product space $\mathbb R^G$ yields the same compact space as in the space of normalized $1$-Lipschitz functions. Thus $D$ is the *entire* metric-functional boundary, not just its subset of limits along geodesic rays.

**Theorem.** Let $G$ be an infinite finitely generated group and $d$ a left-invariant metric taking integer values, with every ball finite. If $D$ is finite, then $G$ contains an infinite cyclic subgroup of finite index.

Ron-George and Yadin [1, Definition 2.4] impose two further conditions on a Banach metric: quasi-isometry to a Cayley graph, and unboundedness of every element of $D$. Thus the theorem rules out precisely the example asked for in [1, Question 2.17].

Prior work established the word-metric theory and laid out the joint-kernel strategy that we generalize here:

- In [2, Theorem 1.3], Ron-George and Yadin characterized virtual cyclicity by finiteness of the boundary for *all* Cayley graphs. Crucially, in the discussion following [2, Proposition 2.3] and surrounding [2, Question 2.4] (pp. 545–546), they already introduced the finite-index action kernel $K$, the joint kernel $F$, and the integer coordinate homomorphism $\Psi$ (corresponding to $H$, $N$, and $\Phi$ below in the word-metric case), together with the program of proving that the joint kernel is finite, deducing virtual abelianness, and ruling out higher rank.
- In [3, Theorem 1.1], Bodart, Ron-George, and Yadin proved that finiteness of even the *Busemann* boundary for a *single* Cayley word metric forces virtual cyclicity (and in [3, Theorem 1.2] handled rank reduction for virtually abelian groups with word metrics). For general proper, left-invariant, integer-valued metrics, [3, §1.3, Proposition 1.6, Corollary 1.8] and the proof of Theorem 1.1 in [3, §5] study the full-boundary annihilator $K_D=\{g\in G : h(g)=0 \text{ for all } h\in D\}$ (so that our $N = H\cap K_D$ is a finite-index subgroup of $K_D$). However, [3, Proposition 1.6] only establishes that $K_D$ is *locally finite* for general proper integer-valued metrics (which does not imply finiteness of $K_D$ or $N$), and [3, Corollary 1.8] bounds $|K_D|\le [G:B]$ only under an a priori finite-index lattice $B\cong\mathbb Z^d$ without forcing $d=1$.

The new contribution of the present note is a single elementary *component formula* (Section 2) that requires no geodesic or Cayley structure and simultaneously resolves both steps of the [2, pp. 545–546] program—proving finiteness of $N = H\cap K_D$ and obstructing rank $\ge 2$—for arbitrary proper, left-invariant, integer-valued metrics. (As an immediate consequence of the theorem, $K_D$ itself is also finite since $[K_D : K_D\cap H]\le [G:H]$. Moreover, applying the component formula to $\langle t\rangle$ shows that each tail of $L(t^n)$ is eventually affine with positive outward slope by properness and symmetry, hence $L(t^n)=a|n|+O(1)$ for some $a>0$. Because $\langle t\rangle$ has finite index in $G$, left-invariance yields a uniform bound $d(t^n,t^n r)\le L(r)$ on each right coset $\langle t\rangle r$, so $d$ turns out a posteriori to be quasi-isometric to a word metric, and every boundary limit—being a limit along a tail of one such coset—differs by at most $2L(r)$ from $k\mapsto\mp ak$ on $\langle t\rangle$ and is therefore unbounded; nevertheless, $d$ still need not be geodesic, e.g., $d(x,y)=2|x-y|$ on $\mathbb Z$.)

## 2. Isolated principal functions and exact gradients

Assume for the rest of the proof that $D$ is finite. Since $|b_x(y)|\le L(y)$ and the values are integers, $X$ is a closed subset of a countable product of finite discrete sets. It is compact and metrizable. Each $b_x$ has its unique minimum at $x$ (since $b_x(x)=-L(x)$ and $d(x,y)\ge 1$ for $y\ne x$), so the principal functions are distinct. There is a continuous action by homeomorphisms
$$
 (g\cdot f)(y)=f(g^{-1}y)-f(g^{-1}),\qquad g\cdot b_x=b_{gx},
$$
preserving the principal orbit, its closure $X$, and hence $D$.

We first show that **every principal point is isolated in $X$**. The space $X$ is countable because its dense principal orbit and its finite remainder $D$ are countable. By the Baire category theorem, this nonempty compact metrizable space has an isolated point: otherwise it would be the union of countably many nowhere dense singletons. A dense subset contains every isolated point, so one principal point is isolated. Transitivity on the principal orbit gives the assertion. In particular $D\ne\varnothing$; otherwise $X$ would be infinite, compact, and discrete. Any compact subset of $X$ disjoint from $D$ is finite. This avoids assuming, for an arbitrary nongeodesic metric, that an escaping sequence cannot converge to a principal function.

Put $H=\ker(G\to\operatorname{Sym}(D))$ (the analog of $K$ in [2, pp. 545–546]). It is normal of finite index in $G$, hence infinite and finitely generated by Schreier's lemma. For $h\in D$ write $\chi_h=h|_H$. For $s\in H$ we have $s^{-1}\cdot h=h$, which gives $h(sy)=h(s)+h(y)$ for all $y\in G$. Thus each $\chi_h:H\to\mathbb Z$ is a group homomorphism (character). This observation is part of the boundary-action argument in [1, §2.3] and [2, pp. 545–546].

**Lemma (component formula).** Let $J\le H$ be any infinite finitely generated subgroup and choose a finite symmetric generating set $T$ of $J$. Consider the auxiliary graph on $J$ with edges from $x$ to $s x$ for $s\in T$. There is a nonempty finite set $E\subset J$ such that on each connected component $C$ of $J\setminus E$ there are $h_C\in D$ and $c_C\in\mathbb Z$ satisfying
$$
 L(x)+\chi_{h_C}(x)=c_C\qquad(x\in C).
$$
There are only finitely many such components.

*Proof.* Choose a finite set of coordinates in $G$ separating the finitely many elements of $D$ (the empty choice suffices if $|D|=1$). For each $h\in D$, let $U_h$ be the cylinder in $X$ of functions agreeing with $h$ on these coordinates. The $U_h$ are pairwise disjoint and clopen. Define $V_h$ to consist of the $f\in U_h$ such that for each $s\in T$,
$$
 s\cdot f\in U_h,\qquad f(s^{-1})=h(s^{-1}).
$$
The set $V_h$ is clopen: $s\cdot(\cdot)$ is a homeomorphism, and exact equality of a coordinate is open because its possible values are integers. It contains $h$ because every $s\in T\subseteq H$ fixes $h$. Consequently $X\setminus\bigcup_{h\in D}V_h$ is compact and disjoint from $D$, hence finite. Because $x\mapsto b_x$ is injective, only finitely many $x\in J$ have $b_x$ in this exceptional set; let $E\subset J$ be this finite set together with $1$.

For $x\in J\setminus E$, color $x$ with the unique $h\in D$ for which $b_x\in V_h$. If $sx\in J\setminus E$ as well (with $s\in T$), then $b_{sx}=s\cdot b_x\in U_h$ while $b_{sx}\in V_{h'}\subseteq U_{h'}$ for its color $h'$, so disjointness of the $U_h$ forces $h'=h$. Further,
$$
 L(sx)-L(x)=d(x,s^{-1})-L(x)=b_x(s^{-1})=h(s^{-1})=-\chi_h(s),
$$
so $(L(sx)+\chi_h(sx))-(L(x)+\chi_h(x))=0$. Thus $h$ and $L+\chi_h$ are constant along every edge in $J\setminus E$ and hence on each connected component $C$. There are only finitely many components: in the connected graph on $J$, a path from any vertex of $C$ to $1\in E$ must cross an edge from $C$ to $E$, and there are at most $|E||T|$ edges incident to $E$. $\square$

The use of *left* multiplication in this auxiliary graph is essential to the displayed increment identity. The auxiliary graph is not asserted to induce the metric $d$, and the lemma always uses the ambient boundary $D$ of $(G,d)$, never an induced subgroup boundary.

## 3. The joint kernel and the rank obstruction

Following the strategy of [2, pp. 545–546] and relating to the annihilator $K_D$ of [3, §1.3, §5], apply the component formula to $J=H$ and form the homomorphism
$$
 \Phi:H\longrightarrow\mathbb Z^{D},\qquad
 x\longmapsto(\chi_h(x))_{h\in D}
$$
(corresponding to $\Psi$ in [2, pp. 545–546]). Its kernel is the **joint character kernel**
$$
 N=\ker\Phi = H \cap K_D,
$$
which should be distinguished from both $H$ and $K_D$. Unlike [3, Proposition 1.6], which yields only local finiteness of $K_D$ for general proper integer-valued metrics, the component formula bounds $L$ globally on $N$: for $x\in N\setminus E$, $\chi_{h_C}(x)=0$ gives $L(x)=c_C$ (one of finitely many values), and $E$ contributes finitely many further values. Since every ball of $d$ is finite, $N$ is finite.

The image $A=\Phi(H)\le \mathbb Z^D$ is free abelian of finite rank $r$. Its rank is positive because $H$ is infinite and $N$ is finite. Suppose $r\ge 2$. Lift two linearly independent elements of $A$ to $a,b\in H$. Because $N\trianglelefteq H$ is finite, conjugation induces a homomorphism $H\to\operatorname{Aut}(N)$ with finite image. Replacing $a$ and $b$ by suitable positive powers, we may assume that both centralize $N$; their images in $A$ remain linearly independent. Since $H/N\cong A$ is abelian, the commutator $c=aba^{-1}b^{-1}$ lies in $N$, hence commutes with $a$. By induction $a^k b a^{-k} = c^k b$ for all $k\ge 1$. Letting $m\ge 1$ be the order of $c$ in $N$, we obtain $[a^m,b]=1$. Because $\Phi(a^m)=m\Phi(a)$ and $\Phi(b)$ are $\mathbb Z$-linearly independent, $a^m$ and $b$ generate a subgroup $J\cong\mathbb Z^2$ inside $H$.

Apply the component formula a second time, now to this subgroup $J\cong\mathbb Z^2$ with its two coordinate generators and their inverses (keeping the ambient boundary $D$ of $G$). Enclose its finite exceptional set $E\subset J$ in a square $[-R,R]^2$. All lattice points outside $[-R,R]^2$ belong to a single connected component of $J\setminus E$: each square shell $\max(|u|,|v|)=k$ ($k>R$) is a connected cycle, and successive shells are joined by edges. Therefore there are a single $h\in D$ and a single constant $c\in\mathbb Z$ such that $L(x)=c-\chi_h(x)$ for every $x\in J\setminus[-R,R]^2$. For every exterior point $x$, its inverse $-x$ is exterior as well, so
$$
 L(x)+L(-x)=(c-\chi_h(x))+(c+\chi_h(x))=2c.
$$
Nonnegativity gives $0\le L(x)\le 2c$ on the infinite set $J\setminus[-R,R]^2$, contradicting properness of $d$. Thus $r=1$. (Note that [3, Theorem 1.2] assumes a Cayley word metric, while [3, Corollary 1.8] applies to proper integer-valued metrics only as an index bound $|K_D|\le[G:B]$ given a finite-index lattice $B\cong\mathbb Z^d$ and does not rule out $d\ge 2$.)

Finally, take $t\in H$ such that $\Phi(t)$ generates $A\cong\mathbb Z$; then $t$ has infinite order and $N\cap\langle t\rangle=\{1\}$. For every $x\in H$ there is $k\in\mathbb Z$ with $\Phi(x)=k\Phi(t)$, so $xt^{-k}\in N$ and $H=N\langle t\rangle$. Hence $[H:\langle t\rangle]=|N|<\infty$, and consequently $[G:\langle t\rangle]=[G:H]|N|<\infty$. This proves the theorem. $\square$

## References

1. L. Ron-George and A. Yadin, *Detecting virtual homomorphisms via Banach metrics*, Geometriae Dedicata **220** (2026), no. 1, Article 4 (21 pp.). DOI: [10.1007/s10711-025-01067-6](https://doi.org/10.1007/s10711-025-01067-6); [arXiv:2408.11543v2](https://arxiv.org/abs/2408.11543v2).
2. L. Ron-George and A. Yadin, *Groups with finitely many Busemann points*, Groups, Geometry, and Dynamics **20** (2026), no. 2, 541–553. DOI: [10.4171/GGD/824](https://doi.org/10.4171/GGD/824); [arXiv:2305.02303](https://arxiv.org/abs/2305.02303).
3. C. Bodart, L. Ron-George, and A. Yadin, *Groups with a finite Busemann boundary are virtually cyclic*, Bulletin of the London Mathematical Society **58** (2026), no. 8, e70462. DOI: [10.1112/blms.70462](https://doi.org/10.1112/blms.70462); [arXiv:2511.20495v2](https://arxiv.org/abs/2511.20495v2).

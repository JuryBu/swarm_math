# A six-vertex criterion for interpolation in monoid nerves

**Abstract.** The two-fold cocycle nerve of a commutative monoid is span complete precisely when the monoid is cancellative and admits refinement. For the automorphism 2-category of an arbitrary monoid, the criterion is cancellativity of the graded intertwiner monoid and interpolation in its group of fractions. Both criteria are detected by a single pair of facets of a 5-simplex. When the underlying monoid $M$ is finite, the answer depends only on its center.

## 1. Statements and conventions

Write $B_{pq}(n)$ for the assertion that any two $(n-1)$-simplices $u_p,u_q$ with $d_pu_q=d_{q-1}u_p$ are respectively the $p$th and $q$th facets of a common $n$-simplex. An SS-complex satisfies this for every $n\ge2$ and $0\le p<q\le n$. This is the basic-span description of span completeness [2, §5], not merely inner span completeness, and follows Definition 1 of [1]. (We note that the literal quantifiers in [1, Proposition 4] across all three arXiv versions quantify over all edges including the missing edge $f_{pq}$; a rhombus in Definition 1 does not supply $f_{pq}$, and prescribing $f_{pq}$ fails already for $n=2,(p,q)=(0,2)$ in the discrete 2-category nerve of $C_2$ with both successive edges equal to the identity. Here we follow the existential missing edge of Definition 1.)

For a monoid $M$ let $H=\mathrm{Aut}(M)$, with maps composed right to left. In $\mathcal A(M)$ there is one object; arrows are in $H$, and a 2-cell $f\to g$ is labelled by $a\in M$ such that $af(m)=g(m)a$ for every $m$. Vertical composition multiplies labels, later on the left; left whiskering by $h$ applies $h$ and right whiskering leaves labels unchanged. Introduce
\[
 P=\{(a,h)\in M\times H: ax=h(x)a\text{ for all }x\in M\},\quad \partial(a,h)=h .
\]
Multiply componentwise, and set $k\cdot(a,h)=(k(a),khk^{-1})$. These operations preserve $P$ and satisfy
\[
 \partial(k\cdot x)=k\partial(x)k^{-1},\qquad xy=(\partial(x)\cdot y)x. \tag{1}
\]
A 2-cell starting at $f$ amounts to $x\in P$ ending at $\partial(x)f$. Forgetting the degree need not preserve that information.

**Theorem.** The following are equivalent:

1. $N\mathcal A(M)$ is an SS-complex.
2. It satisfies $B_{03}(5)$.
3. $P$ is cancellative and the preorder $s\le t\iff ts^{-1}\in P$ in its group of fractions $G$ has interpolation: for $l_1,l_2\le u_1,u_2$ (all four comparisons) there exists $l_1,l_2\le t\le u_1,u_2$.

The same equivalence holds for $K(M,2)$ with commutative $M$ upon taking $P=M$ and $G=M^{\rm gp}$. In this case condition 3 says exactly that $M$ is a cancellative refinement monoid.

We prove both statements for any $P,H,\partial$ and action by automorphisms as in (1), with $\partial$ a homomorphism. On increasing indices the nerve data are edges $f_{ij}\in H$ and triangle labels $a_{ijk}\in P$ satisfying
\[
 \partial(a_{ijk})f_{ij}f_{jk}=f_{ik},\qquad
 a_{ikl}a_{ijk}=a_{ijl}(f_{ij}\cdot a_{jkl}). \tag{2}
\]
These are precisely the type and tetrahedron laws of the Duskin nerve [3, 4]. Faces delete indices; repeating a vertex inserts identity edges and unit labels on repeated-index triangles. Setting $H=1$ yields the ordinary normalized commutative triangle cocycle, i.e. the one-arrow nerve $K(M,2)$, not the full automorphism nerve. On the union of facets $p,q$ the edge $pq$ itself and every triangle containing both vertices are missing. All other data are given, subject to (2) on the visible faces.

## 2. Recovering cancellation without assuming it

Suppose $B_{03}(5)$ and $cw=dw$. Put $h=\partial c=\partial d$, $k=\partial w$, $D=h\cdot w$, $C=cw=dw$. Give all visible edges value 1 except
\[
 f_{12}=k^{-1},\quad f_{23}=f_{24}=f_{25}=h^{-1},\quad f_{45}=(\partial D)^{-1}.
\]
Give all visible triangles value 1 except
\[
 a_{012}=w,\quad a_{024}=c,\quad a_{025}=d,\quad
 a_{045}=a_{145}=a_{345}=D,\quad a_{123}=a_{124}=a_{125}=C,\quad a_{245}=w .
\]
The type equations follow from $\partial C=hk,\partial D=hkh^{-1}$. In vertex order the nine visible tetrahedra require
\[
\begin{array}{c|l@{\quad}c|l@{\quad}c|l}
0124&cw=C&0125&dw=C&0145&D=D\\
0245&Dc=dw&1245&DC=C(k^{-1}\cdot w)&1234&C=C\\
1235&C=C&1345&D=D&2345&w=h^{-1}\cdot D .
\end{array}
\]
Here $Dc=cw$ and $w(k^{-1}\cdot w)=ww$ by (1). In a filler let $y_j=a_{0j3},\,z_i=a_{03i}$ for $j=1,2$, $i=4,5$. The mixed tetrahedra give
\[
 z_4y_1=z_5y_1=1,\quad z_4y_2=c,\quad z_5y_2=d.
\]
By (1), $xP=Px$ for every $x$ since $\partial x$ acts bijectively. Thus if $ab=1$ then $1\in Pb=bP$, and $b$ has a two-sided inverse. Consequently $z_4=z_5$ and $c=d$. This proves right cancellation. In $wx=wy$ move $w$ to the right using (1), cancel and undo its action to get left cancellation.

## 3. Fraction coordinates

For cancellative $P$, $xP=Px$ gives both Ore conditions (the product $xy$ is a common left and right multiple). By classical Ore localization (see e.g. [5, Theorem 1.2.2]), $P\hookrightarrow G=PP^{-1}=P^{-1}P$. The action and $\partial$ extend by the universal property. Equation (1) on generators, then on inverses, identifies the action of $\partial g$ with conjugation by $g$ on $G$. Thus $P$ is invariant under conjugation and $\le$ is a two-sided invariant preorder. Any two elements have common upper and lower bounds: translate one to the identity and use the two fraction decompositions of the other. Binary interpolation implies interpolation for finite sets of bounds: for two lower bounds merge two upper bounds into one below both, iterating; then merge lower bounds two at a time using this result. Duplicate singleton entries if needed. If one side is empty use directedness instead.

Fix a rhombus and a vertex $r\ne p,q$. The frame change $f_{ij}\mapsto s_i^{-1}f_{ij}s_j,\ a_{ijk}\mapsto s_i^{-1}\cdot a_{ijk}$ preserves (2) reversibly. Use $s_r=1$, $s_i=f_{ir}$ for $i<r$, $s_i=f_{ri}^{-1}$ for $i>r$. Now all edges incident to $r$ are identities. Give the visible edges coordinates $g_{ij}\in G$: set spokes equal to 1; take $a_{rij}^{-1}$ for $r<i<j$, $a_{ijr}^{-1}$ for $i<j<r$, and $a_{irj}$ for $i<r<j$. Then
\[
 f_{ij}=\partial g_{ij},\qquad a_{ijk}=g_{ik}(g_{ij}g_{jk})^{-1}. \tag{3}
\]
The first identity follows from the types on triangles at $r$. The labels proposed in the second always satisfy (2): the two paths reduce to $g_{il}(g_{ij}g_{jk}g_{kl})^{-1}$. They agree by construction on triangles through $r$; for any other visible triangle adjoining $r$ gives a visible tetrahedron, where three labels determine the fourth uniquely in the group since each action is an automorphism.

To fill, choose $t=g_{pq}$ so all new right sides of (3) lie in $P$. The exact constraints, by two-sided invariance, are
\[
 g_{pj}g_{jq}\le t\quad(p<j<q),\qquad t\le g_{ip}^{-1}g_{iq}\quad(i<p),\qquad
 t\le g_{pk}g_{qk}^{-1}\quad(k>q).
\]
Every lower bound is below every upper bound: use $g_{ip}g_{pj}g_{jq}\le g_{ij}g_{jq}\le g_{iq}$ or $g_{pj}g_{jq}g_{qk}\le g_{pj}g_{jk}\le g_{pk}$ from the visible triangles. Interpolate; assign $f_{pq}=\partial t$, fill by (3) and undo the frames. This proves sufficiency including endpoints, adjacent missing vertices and $n=2$.


### Fraction construction used above

For completeness, we recall the standard Ore fraction construction [5, §1.2]: represent a right fraction by a pair $(a,b)$ and identify two pairs when they have a common expansion $(ax,bx)=(cy,dy)$. Common right multiples show that this is an equivalence relation: two expansions through a shared pair admit a common further expansion by equalizing their right multipliers. To multiply $(a,b)$ and $(c,d)$ choose $bx=cy$ and use $(ax,dy)$. For two choices, equalize the common multiples by further right factors; cancellation by $b$ and $c$ makes the resulting expansions identical. Replacing the left pair by its expansion with multiplier $u$ is harmless: equalize $u$ and $x$ by $uv=xw$ and use $v,yw$ in the new product. Replacing the right pair by its expansion with multiplier $u$ works by equalizing $u$ and $y$. Thus the product is well defined. For a third pair $(e,f)$, choose $bx=cy$ and $dys=et$; both bracketings give $(axs,ft)$ (in the right bracketing use $d(ys)=et$ first). The unit is $(1,1)$ and the inverse swaps the entries. The map $a\mapsto(a,1)$ is injective by right cancellation. Each pair is $ab^{-1}$; common left multiples likewise express every right fraction as a left fraction. Any homomorphism from $P$ to a group extends uniquely by division, proving the universal property used in the chart argument.

## 4. Detecting arbitrary interpolation failures

Assume the single test, hence cancellation. Given $L_1,L_2\le U_4,U_5$, set
\[
 g_{0j}=g_{3k}=1,\quad g_{j3}=L_j,\quad g_{0k}=g_{jk}=U_k
 \quad(j=1,2;\ k=4,5).
\]
Choose $g_{12}$ below $1$ and $L_1L_2^{-1}$, and $g_{45}$ below $1$ and $U_4^{-1}U_5$, by downward directedness alone. Then $g_{ij}g_{jk}\le g_{ik}$ on each visible triangle: those through $12$ or $45$ use the chosen bounds, triangles $j3k$ use $L_j\le U_k$, and otherwise there is equality. Formula (3) gives valid visible data. Any filler necessarily satisfies
\[
 z_k y_j=a_{0jk}(f_{0j}\cdot a_{j3k})=U_k L_j^{-1}.
\]
Thus $y_j L_j=z_k^{-1}U_k$ is independent of both indices and interpolates. This does not assume that a filler agrees with our chosen edge coordinates. The implication from all tests to the single test is immediate.

## 5. Consequences

For commutative cancellative $M$, interpolation is classically equivalent to refinement of every $a+b=c+d$ into a matrix with the indicated row and column sums (cf. [6, §7, p. 6] for the partially ordered case; the direct calculation below also accommodates nontrivial units, where $\le$ is a preorder). Interpolate $0,c-b\le x\le a,c$. Use rows $(x,a-x)$ and $(c-x,b-c+x)$. Conversely put $A=U_1-L_1$, $B=U_2-L_2$, $C=U_2-L_1$, $D=U_1-L_2$. Refine $A+B=C+D$ as $A=x+y,B=z+w,C=x+z,D=y+w$. Then $L_1+x=U_1-y=U_2-z=L_2+w$ interpolates.

* The nonnegative integers, their finite products and any free commutative monoid interpolate coordinatewise, using finite unions of supports. Additive $\mathbb Z[x]$ is a group, whereas the multiplicative monoid of all integer polynomials has a zero and fails cancellation.
* The cancellative $\langle2,3\rangle=\mathbb N\setminus\{1\}$ fails: choose lower bounds $0,1$ and upper bounds $3,4$. Each candidate between 1 and 3 makes one required difference equal to 1. In §4 one can take $g_{12}=-3,g_{45}=-2$. The mixed right sides are $3,4,2,3$ in row order, impossible as row-plus-column labels in this monoid, although there are three factorizations over the nonnegative integers.
* No noncancellative commutative example works. Every nontrivial semilattice fails, including the two-element chain, which has refinement. Any three-element commutative monoid with a nonidentity idempotent fails. Every abelian group works, including the group of order two.
* When the underlying monoid $M$ is finite, $N\mathcal A(M)$ is SS precisely if its center $Z(M)$ is a group. Finite cancellative $P$ is a group, and its degree-one kernel is then a group identified with the center. Conversely if central elements are units, for $(a,h)\in P$ the power $a^{\mathrm{ord}(h)}$ is central and hence a unit, so $a$ is a unit and $(a^{-1},h^{-1})\in P$. The preorder for a group as its own cone is indiscrete. In the finite-$M$ case the SS nerve is therefore Kan. (As a remark, this finite-$M$ characterization can also be seen directly without general cone interpolation by replacing the zero in the checkerboard of [1, Example 1] with a nonidentity central idempotent power of a central nonunit and invoking the 2-groupoid Kan criterion [1, Proposition 3]; the general equivalence in §§2–4 is needed for infinite monoids.)
* Merely assuming $\mathrm{Aut}(M)$ is finite does not make the answer a function of $Z(M)$. For instance, let $M=\{(1,0)\}\cup(S_3\times\mathbb Z_{>0})$ with componentwise multiplication. Its center is $\mathbb N$ and its six atoms $(s,1)$ generate $M$, so $\mathrm{Aut}(M)\cong S_3$ is finite; moreover $P\simeq M$ with fraction group $S_3\times\mathbb Z$ in which distinct elements at height $0$ and distinct elements at height $1$ admit no interpolant, so $N\mathcal A(M)$ is not SS, whereas $\mathbb N$ has the same center $\mathbb N$, trivial automorphism group, and an SS automorphism nerve.
* A free monoid on at least two letters has no twisted intertwiner of positive length: its first letter cannot agree with $h(x)$ for every letter $x$, since automorphisms permute letters. Hence $P=1$ and the automorphism nerve is Kan even though the underlying monoid is not a group. For $M=S_3\times\mathbb N$ the degree associated with $(b,j)$ is forced by cancellation in $S_3\times\mathbb Z$ to act by conjugation by $b$ on $S_3$ and trivially on the second coordinate. Here $P\simeq S_3\times\mathbb N$ and its fraction preorder only compares integer coordinates. This gives an SS nerve with noninvertible 2-cells.

### References

1. G. Chakhvashvili, *Beck-Chevalley Conditions in Simplicial Sets*, [arXiv:2507.15341v3](https://arxiv.org/abs/2507.15341v3), 2025. Source of Definition 1, the questions, and the natural-number and two-element examples.
2. C. Constantin, T. Fritz, P. Perrone and B. Shapiro, *Weak cartesian properties of simplicial sets*, [arXiv:2105.04775](https://arxiv.org/abs/2105.04775), especially §5.
3. J. W. Duskin, *Simplicial matrices and the nerves of weak n-categories I*, Theory Appl. Categ. **9** (2001), 198–308.
4. R. Street, *The algebra of oriented simplexes*, J. Pure Appl. Algebra **49** (1987), 283–335.
5. T. Gobet, *Garside monoids*, lecture notes (2023), §1.2, Theorem 1.2.2 (classical Ore localization for cancellative monoids).
6. K. R. Goodearl, *Partially ordered abelian groups with interpolation*, Córdoba lectures, §7, p. 6 (classical equivalence of Riesz interpolation and refinement).

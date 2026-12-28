# Isotropy induction over a single quasi-orbit

**Abstract.** For a minimal homeomorphism of an infinite compact metrizable space, let the lamplighter group act through its infinite cyclic quotient. The units form one quasi-orbit, and the stabilizer map is constant. Nevertheless, the primitive ideals induced over a set of units are very dense precisely when that set meets every actual orbit; in that case induction is surjective. Thus both assertions asked about in Question 1.10 of Christensen and Neshveyev have negative answers. The obstruction is detected by a closed two-point subspace of the primitive spectrum, obtained from a single moving coordinate in the dual of the stabilizer.

## 1. The example

Let $T$ be a minimal homeomorphism of an infinite compact metrizable space $X$. Write
$$
 A=\bigoplus_{j\in\mathbb Z}\mathbb F_2 e_j,\quad
 \sigma e_j=e_{j+1},\quad L=A\rtimes_\sigma\mathbb Z .
$$
Let $(a,n)x=T^nx$, and put $G=L\ltimes X$ and $B=C^*(G)$. For $\Omega\subset X$ write $Y(\Omega)$ for all kernels induced from irreducible representations of the stabilizers at points of $\Omega$. A subset of a topological space is *very dense* if its intersection with each closed subspace is dense in that subspace.

**Theorem.** The following conditions are equivalent:
1. $\Omega$ meets every $T$-orbit.
2. $Y(\Omega)=\operatorname{Prim}B$.
3. $Y(\Omega)$ is very dense in $\operatorname{Prim}B$.

By contrast, $Y(\Omega)$ is dense whenever $\Omega\ne\varnothing$. In particular one may take $X=\mathbb R/\mathbb Z$, $Tz=z+\sqrt 2$ modulo $1$, and $\Omega=\{1/2\}$. Its image is the entire unit quasi-orbit space, but (2) and (3) are false.

Here the groupoid has countably many open bisections $\{g\}\times X$ covering it, with source the identity on $X$ and range the homeomorphism $z\mapsto gz$ in these coordinates. Thus it is locally compact, Hausdorff, second countable and étale. The group $L$ is countable and amenable, being an extension of abelian groups, so its transformation groupoid is amenable and full and reduced crossed products coincide. A periodic point of $T$ would have a finite closed invariant orbit, contrary to our assumptions. Hence at every unit the full stabilizer is $A$, and the isotropy bundle $A\times X$ is both open and closed. The issue is not discontinuity of stabilizers.

## 2. Primitive ideals and their closures

Let $K=\widehat A=\{0,1\}^{\mathbb Z}$, in additive bit coordinates, so $c\in K$ represents the character $a\mapsto(-1)^{\sum_j a_jc_j}$. The dual action is $Sc=(c_{j-1})_{j\in\mathbb Z}$, i.e., $(S^n c)(a)=c(\sigma^{-n}a)$. Denote by $v_a\in C(K)$ the Fourier image $v_a(c)=c(a)$ of the lamp unitary $u_a$; then
$$
 v_a\circ S^{-1}=v_{\sigma a},\qquad
 U(f\otimes v_a)U^*=(f\circ T^{-1})\otimes v_{\sigma a}=(f\otimes v_a)\circ D^{-1},
$$
where $E=X\times K$, $D=T\times S$, and $U$ is the implementing shift unitary for $t=(0,1)\in L$. Since $A$ acts trivially on $X$, the covariance relations, followed by Fourier transform on $A$, give
$$
 B=C(X)\rtimes L
   \cong (C(X)\otimes C^*(A))\rtimes\mathbb Z
   \cong C(E)\rtimes_D\mathbb Z .
$$
Indeed the commuting copies of $C(X)$ and $C^*(A)$ generate the tensor product before taking the final crossed product, and the displayed generator identity shows that conjugation by $U$ acts on every coefficient $F\in C(E)$ by $F\mapsto F\circ D^{-1}$, matching $u_{(0,1)}u_a u_{(0,1)}^*=u_{\sigma a}$. Conversely $(a,n)\mapsto v_a U^n$ satisfies the defining covariances of $C(X)\rtimes L$, and the two universal maps fix the generators under composition. The lifted $\mathbb Z$-action is free because $T$ is free.

For closed invariant $H\subset E$, denote by $I_H$ the kernel of restriction from $C(E)\rtimes\mathbb Z$ onto $C(H)\rtimes\mathbb Z$; set $I_\varnothing=B$. Write $H_p=\overline{\{D^np:n\in\mathbb Z\}}$. The entire primitive spectrum, with its equality, inclusion and closure relations, is
$$
 \begin{aligned}
 \operatorname{Ind}(z,\ker c)&=I_{H_{(z,c)}},&
 \operatorname{Prim} B&=\{I_{H_p}:p\in E\},\\
 I_{H_p}\subset I_{H_q}&\iff H_q\subset H_p,&
 \overline{\{I_{H_p}:p\in V\}}
  &=\{I_{H_q}:H_q\subset\overline{\textstyle\bigcup_{p\in V}H_p}\}.
 \end{aligned}                                                    \tag{1}
$$
In particular equality means equality of the indicated orbit closures. This abstract description is a special case of the classical Mackey-type orbit-space theory [W, Corollaries 5.10--5.12, pp. 356--357] (where Corollary 5.12 explicitly covers constant normal stabilizers with conjugation action on the primitive spectrum of the common stabilizer), as well as the abelian-isotropy groupoid parametrizations [CN-a, Corollary 2.7] and [vWW, Theorem 7.3 and Remark 7.4]. We include its direct verification to keep visible which unit gives each induced ideal.

In the coset basis $\delta_j$ of $\ell^2(L/A)=\ell^2(\mathbb Z)$, the representation induced from $(z,c)$ has
$$
 f\delta_j=f(T^jz)\delta_j,\qquad
 u_a\delta_j=(S^jc)(a)\delta_j,\qquad
 u_{(0,1)}\delta_j=\delta_{j+1}.
$$
The middle formula uses $t^{-j}at^j=\sigma^{-j}a$, $t=(0,1)$. These are the defining formulas for isotropy induction from the transversal $t^j$; equivalently $C(E)$ acts by diagonal evaluations at $D^j(z,c)$, and for any finite crossed-product polynomial $b=\sum_n f_n U^n$ one has $\pi_p(b)\delta_j=\sum_n f_n(D^{j+n}p)\delta_{j+n}$. The points of this orbit are pairwise distinct. A matrix commuting with all the diagonal evaluations has zero off-diagonal entries, by separation of points by continuous functions; commuting with the bilateral shift then makes it scalar. The representation is irreducible. Conversely every primitive ideal is such a kernel by the generalized Effros–Hahn theorem [IW], and the characters above exhaust the irreducible representations of $A$.

Let $E_0$ denote the canonical coefficient-at-zero expectation in the crossed product, faithful in each restriction to a nonempty closed invariant set because $\mathbb Z$ is amenable. For $b\in B$ and $p=(z,c)$ the squared norm of the image of $b$ on $\delta_j$ is $E_0(b^*b)(D^jp)$: verify it on crossed-product polynomials via the formula above, then pass to the norm closure. The restriction of $E_0$ commutes with restriction of coefficients. Consequently $b$ belongs to the kernel exactly when the continuous function $E_0(b^*b)$ vanishes on $H_p$, exactly when $b\in I_{H_p}$. The same expectation test gives $\bigcap_i I_{H_i}=I_{\overline{\cup_i H_i}}$. Finally $I_H\cap C(E)$ consists of the functions vanishing on $H$; thus $I_H\subset I_{H'}$ implies $H'\subset H$, with the converse from restriction. This proves (1) directly from the hull-kernel topology.

For nonempty $\Omega$, the saturation of $\Omega\times K$ in $E$ is $(\bigcup_nT^n\Omega)\times K$, which is dense by minimality. Equation (1) proves the assertion about ordinary density. This agrees with Proposition 1.9 in [CN-q].

## 3. The missing generic point

Let $o\in K$ denote the zero sequence, and let $m_j$ be one at coordinate $j$ and zero elsewhere. For $y\in X$ put
$$
 Z=X\times\{o\},\qquad
 O_y=\{(T^jy,m_j):j\in\mathbb Z\},\qquad
 F_y=O_y\cup Z .
$$
Then $H_{(y,m_0)}=F_y$. Indeed $m_j\to o$ as $|j|\to\infty$. The orbit of $y$ visits each nonempty open set infinitely often: the orbit is dense, $X$ has no isolated points (otherwise minimality would make the compact space discrete and finite), and deleting finitely many points from a nonempty open set leaves a nonempty open set. A countable neighbourhood basis therefore gives, for each $z\in X$, integers $|j_i|\to\infty$ with $T^{j_i}y\to z$. These facts give both inclusions in the closure formula: any convergent sequence of marked points either admits a constant subsequence or has a subsequence with marks tending to $o$. The fiber of $F_y$ over $z$ consists of $o$ alone unless $z=T^jy$, in which case it contains also $m_j$.

There are exactly two primitive ideals in the hull of $I_{F_y}$:
$$
 \operatorname{hull}(I_{F_y})=\{I_{F_y},I_Z\},\qquad I_{F_y}\subsetneq I_Z .
$$
Indeed an orbit closure contained in $F_y$ is $Z$ or $F_y$ according as an orbit point has zero or nonzero mark. The diagonal projection $p_0(z,c)=c_0=(1-u_{e_0})/2$ belongs to $I_Z$ but not to $I_{F_y}$. By (1) the point $I_Z$ is closed, and $I_{F_y}$ is the generic point of this two-point space. One may also see the distinction through the ideal of the open discrete orbit $O_y$ in the restricted crossed product: $C_0(O_y)\rtimes\mathbb Z$ is the compact operators on $\ell^2(\mathbb Z)$, with matrix units furnished by the shifts of point projections. The complementary quotient is the simple crossed product of the minimal free base system.

If $\Omega$ misses the orbit of $y$, no lift of a unit in $\Omega$ has orbit closure $F_y$. If $\Omega\ne\varnothing$, its contribution to this hull is exactly $\{I_Z\}$, which is not dense there; if it is empty, the intersection is empty. Alternatively, for any $z$ off that orbit and any $c_j=1$, choose nonnegative $h\in C(X)$ with $h(T^jy)=0$ and $h(z)>0$. The diagonal element $(w,d)\mapsto h(w)d_j$ vanishes on $F_y$ but not at $(z,c)$. Thus the induced kernel at $(z,c)$ does not even contain $I_{F_y}$. This proves (3)$\Rightarrow$(1). If $\Omega$ meets every orbit, any $D$-orbit can be moved to have first coordinate in $\Omega$. Equation (1) proves (1)$\Rightarrow$(2), and (2)$\Rightarrow$(3) is immediate. For the stated circle example, $0$ and $1/2$ cannot be in one orbit of an irrational rotation.

## 4. Where the centrality hypothesis enters

The section $Z$ lies over the entire base, whereas a transitive point of $F_y$ must project into the single countable orbit of $y$. Equality of projected orbit closures loses precisely the information used in the proof. For this example meeting actual orbits, rather than merely meeting unit quasi-orbits, is the sharp condition. This is not a claim that failure of centrality characterizes failure of very density in general.

In the natural grading to $L$, $t e_j t^{-1}=e_{j+1}$ prevents the open isotropy from having central image. In fact the circle example admits **no** grading to any discrete group with the essential centrality of [CN-q, Definition 2.1]. On each connected slice $\{g\}\times X$ a continuous grading is constant, hence is given by a group homomorphism $\phi:L\to\Lambda$. Every orbit closure is $X$, so the essential isotropy at every point is all of $A$. A central image of $A$ forces $\phi(e_j)=\phi(e_{j+1})$; its restriction to $A$ cannot then be injective. The positive results of [CN-q, Corollaries 2.11 and 2.16] are therefore unaffected. A split extension with trivial conjugation action on $A$, in contrast, gives $D=T\times\mathrm{id}$: every lifted orbit closure is $X\times\{c\}$ and any single base point suffices.

For $p=2$ and the $2$-adic odometer on $\mathbb Z_2$, the **same underlying transformation groupoid** was studied by Otero Sánchez [OS, §4, Lemma 4.1 and Theorem 4.2]. His theorem concerns a Steinberg algebra over a field of characteristic $p$, where the augmentation ideal of the lamp group lies in the Jacobson radical and annihilates all simple isotropy modules, yielding a primitive ideal not induced from *any* unit. Here the algebra is the completed complex groupoid $C^*$-algebra, complex characters of $A$ separate its points, and every primitive ideal *is* induced from some unit; the failure is solely that of prescribing the base units, detected by the single-marker character and its orbit closure.

**References**

[CN-q] J. Christensen and S. Neshveyev, *The ideal structure of Exel–Pardo algebras and their higher rank analogues*, [arXiv:2605.23728v1](https://arxiv.org/abs/2605.23728v1), 2026.

[CN-a] J. Christensen and S. Neshveyev, *The primitive spectrum of C*-algebras of étale groupoids with abelian isotropy*, [arXiv:2405.02025v3](https://arxiv.org/abs/2405.02025v3), 2025, Corollary 2.7.

[IW] M. Ionescu and D. P. Williams, *The generalized Effros–Hahn conjecture for groupoids*, Indiana Univ. Math. J. **58** (2009), 2489–2508, [preprint](https://arxiv.org/abs/0807.4683).

[OS] A. Otero Sánchez, *Two counterexamples to Exel's Effros–Hahn conjecture for ample groupoid algebras*, [arXiv:2612.28467v1](https://arxiv.org/abs/2612.28467v1), 2026, Lemma 4.1 and Theorem 4.2.

[vWW] D. W. van Wyk and D. P. Williams, *The primitive ideal space of groupoid C*-algebras for groupoids with abelian isotropy*, [arXiv:2108.02277v2](https://arxiv.org/abs/2108.02277v2), 2022, Theorem 7.3 and Remark 7.4.

[W] D. P. Williams, *The topology on the primitive ideal space of transformation group C*-algebras and C.C.R. transformation group C*-algebras*, Trans. Amer. Math. Soc. **266** (1981), 335–359, Corollaries 5.10--5.12 (pp. 356--357), [doi:10.2307/1998427](https://doi.org/10.2307/1998427).

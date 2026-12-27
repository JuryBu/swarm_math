# Quantum dimensions in the pointed liftings of type $A_2$ at minus one

## Abstract

For the spherical structure of Garcia Iglesias and Rodriguez, the quantum dimension of a finite-dimensional indecomposable is zero in even dimension and belongs to $\{1,-1\}$ in odd dimension. The only weight orbits not possessing the explicit invertible odd operators used here have a four-vertex algebra whose socle quotient is a string algebra. A vertex colouring then calculates the pivotal trace on every string and every band, irrespective of Loewy length.

## 1. Statement and conventions

Let $k$ be algebraically closed of characteristic zero. Let $N,M$ be positive integers, with $N$ odd, and $\lambda=(\lambda_1,\lambda_2,\lambda_3)\in k^3$. In [1], Section 2 first introduces the presentation for $N,M\ge 1$ and then imposes the standing convention $N,M\ge 2$ (p. 3), while Section 7 restricts to odd $N$ (so Question 7.6 is formulated for odd $N\ge 3$ and $M\ge 2$; Theorem 4.5 in Section 4 explicitly allows $N,M\ge 1$). The proof below applies uniformly to the same presentation for all odd $N\ge 1$ and $M\ge 1$, thereby covering both the standing range of [1] and the boundary cases $N=1$ or $M=1$. We write $X$ for a module to avoid using $M$ twice. The presentation [1, (1)-(2)] has commuting generators $g_1,g_2$ with $g_1^{2N}=g_2^{2M}=1$, and generators $x=a_1,y=a_2$. Conjugation by $g_1$ negates both $x,y$; conjugation by $g_2$ fixes $x$ and negates $y$. The other relations are
$$
x^2=\lambda_1(1-g_1^2),\qquad y^2=\lambda_2(1-g_2^2),\qquad
xyxy+yxyx=\lambda_3(1-g_1^2g_2^2)-2\lambda_1\lambda_2(1+g_2^2)(1-g_1^2).
$$
The involution $\omega=g_1^N$ is the spherical pivot in [1, Lemma 7.1]; it is not being assumed central.

**Theorem.** For every finite-dimensional indecomposable $H_\lambda$-module $X$, the trace $\operatorname{qdim}X=\operatorname{tr}_X(g_1^N)$ is zero when $\dim X$ is even, and is $1$ or $-1$ when $\dim X$ is odd. Thus [1, Question 7.6] has an affirmative answer. In the spherical semisimplification the surviving indecomposables are exactly the odd-dimensional ones. This concerns survival, not the multiplication table of the quotient.

## 2. The deformed orbits

The joint weights of $g_1,g_2$ are pairs of roots of unity. The operation of $x$ on weights is $h(u,v)=(-u,v)$, and that of $y$ is $t(u,v)=(-u,-v)$. These permutations generate a free four-element action. The sum of the weight spaces in any orbit is a submodule. Thus an indecomposable is supported inside a single orbit $O$ [1, Lemma 3.1]. The sign at $w=(u,v)\in O$ is $s(w)=u^N=\pm1$; both moves reverse it, by oddness of $N$.

Let $a,b,c$ be the scalars obtained by evaluating the three displayed right-hand sides at a weight of $O$; the squares of its coordinates are constant on $O$. These are $\alpha_1,\alpha_2,\alpha_3$ of [1, §3]. If $a\ne0$ or $b\ne0$, then $x$ or $y$, respectively, is invertible. If $a=b=0$ but $c\ne0$, expansion using $x^2=y^2=0$ gives $(x+y)^4=xyxy+yxyx=c\,1$. In each case an invertible map interchanges the two eigenspaces of $\omega$. They have equal dimensions, proving the assertion on these orbits even for decomposable modules. On $\mathcal O_2\cup\mathcal O_4$, vanishing for indecomposable modules was already established in [1, Corollary 7.3] (while [1, Corollary 7.4] treated dimensions $2$ and $4$ and [1, Remark 7.5] recorded the parity formula on the explicit chain families); the argument above gives a unified direct operator proof on all non-zero-deformation fibres. The orbits remaining are exactly the ones whose weights belong to $\mathcal O_1$ in [1], where all higher-dimensional and continuous families of indecomposables remained open.

## 3. The undeformed orbit and its socle

Fix an orbit on which $a=b=c=0$. Form a quiver on its four vertices with arrows $x_w:w\to h(w)$ and $y_w:w\to t(w)$. Letters are composed as operators (rightmost first), with unique subscripts understood after fixing the initial weight. Let $A$ be the path algebra modulo the lifts at every vertex of
$$
x^2=0,\qquad y^2=0,\qquad xyxy+yxyx=0 .
$$
A module supported in $O$ is exactly an $A$-module: restrict $x,y$ to its weight spaces in one direction; in the other let $g_i$ act by the $i$-th coordinates and sum the respective arrow maps. All defining relations then hold. The constructions preserve underlying vector spaces, morphisms and direct sums.

This is an explicit presentation isomorphism of the $32$-dimensional orbit component (whose dimension is noted in [1, Remark 3.2]), not just a Morita identification. In $k\Gamma$ set $E_w=|\Gamma|^{-1}\sum_{g\in\Gamma}w(g)^{-1}g$ and $E=\sum_{w\in O}E_w$. Then $E$ is central in $H_\lambda$ since both arrow permutations preserve the orbit. The map $A\to EH_\lambda$ takes $e_w$ to $E_w$ and the arrows to $xE_w,yE_w$. Its inverse is induced by $g_i\mapsto\sum_{w\in O}w_i e_w$, $x\mapsto\sum_w x_w$, $y\mapsto\sum_w y_w$. The presentation shows that the latter defines an algebra homomorphism $H_\lambda\to A$ and it sends $E$ to $1$. Orthogonality of finite abelian characters verifies the inverse formulas on idempotents; the formulas on arrows and on $Eg_i,Ex,Ey$ follow immediately. The underlying square is connected and its arrows survive modulo the radical squared, so this basic algebra is a single block. Indeed, a central idempotent has value $0$ or $1$ at each vertex modulo the radical; commutation with each nonzero arrow modulo the radical squared forces equality along the arrows, and the radical is nilpotent.

Write $e_w$ for a vertex idempotent and $P_w=Ae_w$. A basis of paths out of $w$ is given by
$$
1;\qquad x,y;\qquad xy,yx;\qquad xyx,yxy;\qquad xyxy .
$$
Indeed, in degrees below four only the monomial square relations intervene. In degree four the two alternating words are identified with opposite signs by the single relation at $w$; both end at $w$. Every length-five alternating word vanishes by substituting the quartic relation, which creates a square. Homogeneity precludes further dependence. This recovers the undeformed instance of the eight-dimensional projective cover of each one-dimensional simple module identified in [1, §4 and Corollary 4.7(a)].

Let $J$ be the arrow ideal in $A$. It is the radical since $J^5=0$ and the quotient is the product of the four vertex fields. The space $D=J^4$ is spanned by $z_w=xyxy e_w$.

**Lemma.** The socle of $P_w$ is the essential simple submodule $kz_w$, and $P_w$ is injective.

*Proof.* The radical annihilates $z_w$. Every nonzero vector in $P_w$ generates a submodule containing $z_w$. Choose a word with nonzero coefficient in its least nonzero homogeneous degree $d$. For $0<d<4$, prepend the unique alternating word of length $4-d$ continuing it (the appropriate arrow indices are determined by the endpoint). This kills the other word of degree $d$, since that word begins with the other letter, and kills all higher terms. The result is a nonzero multiple of $z_w$. For $d=0$ use $xyxy$, and for $d=4$ use the identity. Thus every nonzero submodule contains $kz_w$, proving the first assertion.

For injectivity, define $\ell:A\to k$ to take value $1$ on each $z_w$ and $0$ on the other displayed basis elements. The form $(p,q)\mapsto\ell(pq)$ is nonsingular. In complementary degrees $d$ and $4-d$ its matrix is a signed permutation matrix: for each path the uniquely continuing alternating word must start at its endpoint, and the closed product contributes $1$ or $-1$. Conversely each complement has a unique partner, obtained by extending backwards. Degrees $0$ and $4$ pair a vertex with its length-four loop. Noncomplementary degrees pair to zero. Thus $A\to A^*,\,q\mapsto[p\mapsto\ell(pq)]$, is a left-module isomorphism, where $(af)(p)=f(pa)$. The left module $A^*$ is injective since $\operatorname{Hom}_A(Y,A^*)\simeq\operatorname{Hom}_k(Y,k)$ by evaluation at $1$, with inverse $f\mapsto[y\mapsto(p\mapsto f(py))]$. The direct summands $P_w$ of $A$ are consequently injective. Each also has simple top at $w$ (quotient by $Je_w$), confirming in this explicit presentation the projective cover description of [1, Corollary 4.7(a)]. $\square$

In fact $A$ is symmetric: reweight the functional by setting $\ell_s(z_w)=s(w)$ and keeping the other basis values zero. This does not affect nondegeneracy. In a nonzero pairing, interchanging the factors cyclically rotates a length-four alternating word by $d$ places, changing its coefficient relative to $xyxy$ by $(-1)^d$; the new base vertex is $d$ steps from the old one and changes its sign by the same factor. A product contributing zero in one order contributes zero in the other: a complementary alternating closed word remains such under rotation, and a product cannot newly become of length four by rotation. Thus $\ell_s(pq)=\ell_s(qp)$. The unweighted form suffices for splitting and need not itself be symmetric.

Suppose $DX\ne0$. Choose $m\in e_wX$ with $z_wm\ne0$. The map $P_w\to X,\,p\mapsto pm$, is injective because its kernel misses the essential socle. It splits by injectivity. For indecomposable $X$ it is thus an isomorphism. The basis by degree has four even and four odd paths, so $\operatorname{tr}_{P_w}\omega=0$. This splitting argument justifies discarding the binomial relation on the remaining indecomposables: imposing two separate quartic zero relations from the outset would lose the projective modules.

## 4. Strings, bands and signs

If $DX=0$, use $B=A/D$. Its relations are monomial: two successive equal letters vanish, as do both alternating words of length four at each vertex. Each vertex has two arrows in and two out. Each arrow admits at most one nonzero successor and at most one nonzero predecessor (of the other letter). The ideal is admissible, since it contains all paths of length four and is contained in the square of the arrow ideal. Thus $B$ is a finite-dimensional string algebra. Inflation preserves both dimension vectors and indecomposability.

By the classical string-band classification [2, §3, unnumbered theorem on p. 161], also stated in [3, §2, Theorem 0], every finite-dimensional indecomposable of a string algebra over an algebraically closed field is a string or a band. A string of $L$ letters has a one-dimensional summand at each of its $L+1$ walk positions, *including repeats of a vertex*. A band on a cyclic word of length $L>0$ has a fibre $k^r$ at each of its $L$ positions; the invertible indecomposable monodromy changes a gluing map, not these multiplicities. Trivial strings are allowed.

Every edge reverses $s$, even when traversed backwards. On a string starting at $w$ the trace is $s(w)\sum_{j=0}^{L}(-1)^j$. It vanishes for even module dimension and equals $s(w)$ for odd dimension. A closed walk returns to its initial sign, so $L$ is even. A band has dimension $rL$ even and trace $r\,s(w)\sum_{j=0}^{L-1}(-1)^j=0$. Together with Section 2 (covering the deformed orbits already treated in [1, Corollary 7.3]) and Section 3 (covering the $8$-dimensional projectives), this completes the proof of the theorem for every finite-dimensional indecomposable module, extending [1, Corollaries 7.3-7.4 and Remark 7.5] to arbitrary Loewy length and all continuous band families. The assertion about survival follows from [1, §7], which identifies the simples of the quotient with the non-negligible indecomposables.

## References

1. A. Garcia Iglesias and A. A. Rodriguez, *Irreducible representations of pointed Hopf algebras of type $A_2$*, [arXiv:2507.21978v2](https://arxiv.org/abs/2507.21978v2), §§2-4 and 7.
2. M. C. R. Butler and C. M. Ringel, *Auslander-Reiten sequences with few middle terms and applications to string algebras*, Communications in Algebra **15** (1987), 145-179, [DOI](https://doi.org/10.1080/00927878708823416), [original scan, p. 161](https://noah.nrw/ubbihs/download/pdf/5107693#page=17).
3. B. Huisgen-Zimmermann and S. O. Smalo, *The homology of string algebras I*, [author's text](https://web.math.ucsb.edu/~birge/strings.pdf), §2, Theorem 0.

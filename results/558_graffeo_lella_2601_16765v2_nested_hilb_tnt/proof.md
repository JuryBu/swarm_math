# Two quadrics and a flag of linear forms on the nested Hilbert scheme

**Abstract.** We determine when the translated Hilbert–Samuel stratum of pairs with Hilbert functions $((1,s),(1,k,2))$ is a generically reduced elementary component over the complex numbers. The answer is precisely $4\le k\le n$ and $2\le s\le k-2$. We diagonalize a pencil of quadrics, express the negative tangent equations as equations for two symmetric cubic tensors, and eliminate their Cauchy residues using two evaluation flags in duality. A four-column Vandermonde determinant finishes the calculation. On the complementary strata we give actual nontranslation tangent vectors at a general point.

## The statement and the ambient dimension

Let the ground field be $\mathbb C$, let $n\ge4$, and write $H$ for the locus of pairs supported at the origin with the indicated Hilbert functions, the shorter subscheme having length $s+1$. The possible parameters satisfy $2\le k\le n$ and $0\le s\le k$: the dimensions in degrees one and two are dimensions of quotients of a space of linear forms and its symmetric square. Write $V$ for the closure of all translates of $H$. An elementary component parametrizes pairs with a single support point.

**Theorem.** The variety $V$ is a generically reduced elementary component of the nested Hilbert scheme if and only if $4\le k\le n$ and $2\le s\le k-2$.

This resolves Conjecture 3.8 of Graffeo and Lella [1] across all parameters over $\mathbb C$. Three prior benchmarks should be distinguished clearly:
1. For the lowest-dimensional interior point $(n,k,s)=(4,4,2)$, F. Giovenzana, L. Giovenzana, M. Graffeo, and P. Lella [2, Theorem C and Theorem 6.2] already proved that $V$ is a generically reduced elementary component and identified its reduced model as $\mathrm{Gr}(2,4)\times\mathrm{Gr}(2,10)\times\mathbb A^4$.
2. In [1], Theorem A (Theorem 3.6) establishes the existence of a primitive elementary component for $k=n$ in the interior $2\le s\le n-2$ (existence alone does not identify the translated stratum closure as generically reduced), and Proposition 3.9 verifies Conjecture 3.8 for $n\le 15$ by direct computation on a cyclic-minor ideal representative.
3. The present paper proves the full equivalence for all $n\ge 4$, $2\le k\le n$, and $0\le s\le k$ uniformly over $\mathbb C$ (positive characteristic is not treated).

It suffices to work in embedding dimension $k$. Indeed, project onto any $k$ linear coordinates which span the cotangent space of the longer algebra at the point under consideration. On an open neighborhood where these coordinates generate the longer algebra, projection identifies the nested Hilbert functor with the total space of $n-k$ copies of the tautological rank-$(k+3)$ bundle over the nested Hilbert scheme in dimension $k$. For a family the inverse chooses the images of the remaining variables as arbitrary sections of the longer algebra, and their images in the shorter algebra are forced. Surjectivity of the projected coordinate algebra is open (choose a monomial basis in a fiber and use the basis locus); generation at a fat fiber follows by Nakayama or the maximal-ideal filtration. Graph formation preserves the abstract pair and its support cardinality. On this chart the translated stratum is therefore exactly the inverse image of the translated stratum downstairs. Projection charts after linear changes cover the locus in question. This proves the reduction for both assertions and both directions; irreducibility follows also by varying the linear coordinates in the connected general linear group. At a graph whose extra coordinates are zero the new weight minus one directions are precisely the constants in those coordinates.

We now use $k$ variables $x_i$ and their duals $y_i$. Write $E=\langle y_1,\dots,y_k\rangle$, and identify coordinate columns using these bases and the standard pairing (not conjugation). In embedding dimension $k$ both ideals at the origin are homogeneous: the longer ideal lies in $\mathfrak m^2$ and contains $\mathfrak m^3$; the shorter contains $\mathfrak m^2$. Thus the stratum is the product of Grassmannians of planes $W\subset\mathrm{Sym}^2E$ and of $s$-planes $U\subset E$. The corresponding dual spaces under the differential pairing are
$$
 M=\mathbb C\oplus E\oplus W,\qquad N=\mathbb C\oplus U\subset M.
$$
The two ideals, in that order, are the annihilators of $M,N$; denote them by $I_B\subset I_A$.

## A quadratic presentation and its relations

Work on the dense locus of regular pencils with distinct eigenvalues. Such a pencil contains a nonsingular form; the second form gives a self-adjoint operator relative to it with simple spectrum. Its eigenbasis is orthogonal, no eigenvector is isotropic, and rescaling gives
$$
 Q=\tfrac12\sum_i y_i^2,\qquad P=\tfrac12\sum_i\lambda_i y_i^2,\qquad W=\langle Q,P\rangle .
$$
This includes the explicit pencil used below. For any flag chosen below one may complete a basis of its annihilator to a linear coordinate system; in those coordinates the shorter ideal has the usual form $(x_1,\ldots,x_s)^2+(x_{s+1},\ldots,x_k)$, with the longer ideal transformed by the same coordinate change. For $k\ge3$ generators of $I_B$ are the mixed quadrics $o_{ij}=x_ix_j$, $i<j$, and
$$
 d_l=(\lambda_2-\lambda_l)x_1^2+(\lambda_l-\lambda_1)x_2^2+(\lambda_1-\lambda_2)x_l^2,
 \qquad 3\le l\le k.
$$
These form a basis of the quadratic annihilator. They generate every cubic: mixed cubics are multiples of mixed quadrics, and for each $i$ some $d_l$ has nonzero coefficient at $x_i^2$, giving $x_i^3$ after multiplication by $x_i$ and subtraction of mixed cubics.

For clarity there is the following full uniform list of *linear* syzygies, redundant but without any omitted cubic relations. Let $g$ run over the displayed generators and let $e_g$ be basis symbols mapping to them. Choose a linear section $L$ of multiplication from the space spanned by $x_h e_g$ onto the cubics as follows. For a mixed cubic $m$ choose the lexicographically first distinct pair $i<j$ dividing it and put $L(m)=(m/o_{ij})e_{o_{ij}}$. For $m=x_i^3$ choose the smallest $l$ with coefficient $v_i\ne0$ at $x_i^2$ in $d_l=\sum v_jx_j^2$, and set
$$
 L(m)=v_i^{-1}\left(x_i e_{d_l}-\sum_{j\ne i}v_j L(x_ix_j^2)\right).
$$
All the elements $x_he_g-L(x_hg)$ span precisely the kernel of multiplication on degree-one syzygies, since their defining operator is the identity minus a section composed with multiplication. Its dimension is $k(\binom{k+1}{2}-2)-\binom{k+2}{3}$. Higher-degree syzygies of $I_B$ impose no constraints on weight $-1$ maps from quadratic generators because their images land in degree $\ge 3$ where $R/I_B$ vanishes. On the shorter side take coordinates $z_\alpha$ for $U^\perp$ and complementary linear variables $w_a$; then $I_A=(z_\alpha,w_aw_b: a\le b)$. All its syzygies are generated by the pairwise monomial least-common-multiple relations: in each multidegree the images of existing monomial multiples coincide and their differences generate all relations. The primal nesting equations are $\pi\varphi_B(g)=\varphi_A(g)$ on every quadratic generator, with the right side obtained by expressing it in this smaller presentation; here $\pi:R/I_B\to R/I_A$. We solve these equations in their equivalent dual form below.

For $k\ge4$, a degree minus two map from $I_B$ takes mixed generators to constants; the relations $x_h o_{ij}=x_i o_{hj}$ for three distinct indices force each constant to vanish by independence of the linear variables. For each three-term $d_l$ choose $h$ outside its support. Then $x_hd_l$ is a sum of mixed-generator multiples, so its vanishing image forces the constant image of $d_l$ to be zero. A map from $I_A$ in this degree takes the linear generators to zero and the quadratic generators to constants. When $s\ge2$, the relations $w_i(w_jw_l)=w_j(w_iw_l)$ for $i\ne j$ kill all such constants. Still smaller degrees give no maps. This proves the required lower-weight vanishing in the interior.

## Cubic tensors and compatibility

The differential pairing identifies an infinitesimal change of an ideal with a change of its orthogonal space. More explicitly, in each degree the first-order change of a subspace is its graph modulo that subspace; transposing the graph of an ideal gives the negative transpose graph of its orthogonal. Multiplication by $x_i$ is dual to $\partial_i$. The condition that the graph be a module is thus commutation with all $\partial_i$ modulo the original subspace. These graph identities are necessary and sufficient, since commuting with the variables suffices. This argument applies degree by degree, or after truncation beyond the highest degree required by the graphs. An ideal map of weight minus one gives a graph on its dual of degree plus one. For nested subspaces the two graph maps agree modulo the larger subspace on the smaller one.

On $M$ the image of $1$ vanishes modulo $E$. The images of $Q,P$ are unique cubics $F,G$ since $M_3=0$. The map on $y_i$ is $\partial_iF\bmod W$, and therefore the full set of constraints is
$$
 \partial_i G-\lambda_i\partial_i F\in W\qquad(1\le i\le k).
$$
All lower derivative constraints are automatic. Write cubic components as third derivatives, so repeated indices carry no factorials. For each $j$ the diagonal entries of the Hessian of the last quadratic are $a_j+b_j\lambda_i$. The off-diagonal entries vanish. For three distinct indices this forces $F_{ijh}=G_{ijh}=0$, by using two different differentiations. For $i\ne j$, differentiating in direction $i$ gives $G_{iij}=\lambda_iF_{iij}$; differentiating in direction $j$ gives $(\lambda_i-\lambda_j)F_{iij}=a_j+b_j\lambda_i$. Thus
$$
 F_{iij}=b_j+\frac{c_j}{\lambda_i-\lambda_j},\quad c_j=a_j+\lambda_jb_j,\qquad
 G_{jjj}=\lambda_j F_{jjj}+c_j .
$$
These formulas and symmetry are sufficient. They remain valid when $k=2$ since two diagonal entries still determine a linear function of $\lambda_i$. The parameters are $b,c$ and the pure diagonal of $F$. Translation by the linear form $L=\sum b_jy_j$ has graph given by multiplication by $L$ on the duals: commutators with derivatives are scalars times the old space. Equivalently this is the dual of directional differentiation on ideals, up to the common sign convention. Its cubics are $LQ,LP$ and its parameters are $b_j$, $c_j=0$, $F_{jjj}=3b_j$. Subtract it from both graphs. Henceforth $b=0$; write $r_i=F_{iii}$ for the remaining diagonal.

On $N$, let the image of $1$ be $h\bmod U$. For $u\in U$ its image is a quadratic $H_u$, and $H_u-uh\in\mathrm{Sym}^2 U$: the derivative condition is precisely that all first derivatives of this difference lie in $U$. Put $K=U^\perp$; write $F(u)$ for the directional derivative using the coordinate column of $u$, and $F(u,z)_i=\sum_{l,j}F_{ilj}u_lz_j$. The graph containment is
$$
 H_u\equiv F(u)\pmod W.
$$
Consequently there must be linear functionals $A,D$ on $U$ with
$$
 F(u,z)_i-u_i h(z)=(A(u)+D(u)\lambda_i)z_i
 \quad(u\in U,\ z\in K,\ 1\le i\le k). \tag{*}
$$
Conversely, given $(F,h,A,D)$ satisfying $(*)$, the formula $H_u=F(u)-A(u)Q-D(u)P$ uniquely defines $H_u$: its difference from $uh$ is annihilated by every direction in $K$, hence lies in $\mathrm{Sym}^2 U$. When only $(F,h)$ is specified (without fixing $A,D$), two valid shorter graphs $H_u, H'_u$ differ precisely by an arbitrary linear map in $\mathrm{Hom}(U, W\cap\mathrm{Sym}^2 U)$. In general this intersection need not vanish (for example when $U=E$), so one must not discard it a priori. However, for our interior evaluation flag below, $K$ contains a vector $z$ of full support (for instance $z_j=1/p'(t_j)\ne 0$ for all $j$): if $aQ+dP\in\mathrm{Sym}^2 U$, contracting against $z$ gives $(a+d\lambda_j)z_j=0$ for every $j$, forcing $a=d=0$. Thus $W\cap\mathrm{Sym}^2 U=0$ on the interior evaluation flag, so $A,D$ and the shorter graph $H_u$ are uniquely determined by $(F,h)$ there.

## A transverse evaluation flag

Take $t_i=i$, $\lambda_i=t_i^2$, $p(T)=\prod_j(T-t_j)$, and
$$
 U=\{(f(t_j))_j:\deg f<s\},\qquad
 K=\{(g(t_j)/p'(t_j))_j:\deg g<k-s\}.
$$
These are orthogonal complements: the coefficient of $T^{k-1}$ in Lagrange interpolation gives $\sum_j f(t_j)g(t_j)/p'(t_j)=0$, and their dimensions add to $k$. Suppose $2\le s\le k-2$. Fix $i$ and take $f=g=T-t_i$. Then $u_i=z_i=0$. In $(*)$ only $F_{ijj}u_jz_j$ remains, and its sum is $c_i$ times
$$
 \sum_{j\ne i}\frac{(t_j-t_i)^2}{(t_j^2-t_i^2)p'(t_j)}
 =\sum_j\frac{1-2t_i/(t_j+t_i)}{p'(t_j)}
 =\frac{2t_i}{p(-t_i)}\ne0 .
$$
The included term at $i$ in the middle expression is zero. The last equality follows from $1/p(X)=\sum_j 1/((X-t_j)p'(t_j))$ and $\sum_j1/p'(t_j)=0$. Therefore all $c_i=0$.

Now $F(u,z)_i=r_i u_i z_i$. Taking $u=(1)_j$ in $(*)$ shows that $h|_K$ vanishes on the kernel of each coordinate functional $z\mapsto z_i$. Two such coordinate functionals are independent, as is seen on $g=1,T$. It follows that $h|_K=0$; choose the representative $h=0$. As some $z\in K$ has every coordinate nonzero, $(*)$ reduces to
$$
 (r_i u_i)_i\in\langle (1)_i,(t_i^2)_i\rangle .
$$
Using $u=1,t$ gives $r_i=a+bt_i^2$ and $t_ir_i=c+dt_i^2$. A polynomial of degree at most three vanishes at all $k\ge4$ nodes, so all four coefficients are zero. Now $F=G=0$, and $(*)$ forces $A=D=0$, since $1,\lambda$ are independent and $K$ contains a vector of full support (equivalently $W\cap\mathrm{Sym}^2 U=0$). Thus $H_u=0$ as well. Before translation was removed the kernel consisted precisely of the $k$ independent translations. Their independence follows also from their $b$-parameters.

The elimination uses, successively, nonzero scalar pivots $2t_i/p(-t_i)$, two independent restrictions to the annihilator, and a Vandermonde block with columns $1,t,t^2,t^3$. It does not assume that a rank observed in finitely many dimensions persists.

## The component and the boundary

In the interior the nonnegative tangent is entirely of weight zero: the targets have top degrees two and one and the longer ideal is quadratically generated. In weight zero every map from the longer quadratic generators to its two-dimensional socle is allowed, as is every map from the shorter linear generators to its degree-one piece. The shorter quadratic generators have zero image. Both nesting maps on longer quadrics vanish in the shorter quotient. The sum of these dimensions is
$$
 2\bigl(\tbinom{k+1}{2}-2\bigr)+s(k-s)=\dim H .
$$
Together with the negative calculation this gives tangent dimension $\dim H+k$, the dimension of the irreducible family of translated pairs through our point. The latter dimension also follows from uniqueness of the support (or its barycenter). The local dimension is at least this large and at most the tangent dimension; equality makes the local ring regular. The closure is therefore the unique component there and is generically reduced. It is elementary: the single-support condition is closed, for example by the small diagonal under the Hilbert–Chow map for the longer scheme. This proves sufficiency without deducing smoothness from the mere name of the TNT condition.

To prove necessity, work at a general pair in embedding dimension $k\ge2$ with a diagonalized simple pencil. By the nested TNT criterion [1, Theorem 2.14], any generically reduced irreducible elementary component has only translation negative tangents at a general point. Equivalently, if the translated stratum $V$ were such a component, it would be generically smooth and its tangent space would agree with that of the family of translated flags; at fixed support all such flags come from the product of the two Grassmannians, so their moving-support negative tangents consist only of translations. The following constructions have $b=0$ and are nonzero, and hence are not translations. They use the dual equations, which need no quadratic-generation hypothesis.

* For $s=0$ there is no condition on a linear vector $u$; take a nonzero diagonal $r$ and $c=h=0$.
* For $s=1$ a general generator $u$ has no zero coordinate. Put $r_i=1/u_i$, $c=h=0$; then $F(u)=Q$ as quadrics and one may take $H_u=0$.
* For $s=k-1$ let $z$ generate $K$ with all coordinates nonzero. Put $c_i=z_i,\ h=0$, and
  $$
    r_i=-z_i^{-1}\sum_{j\ne i}z_j^2/(\lambda_i-\lambda_j).
  $$
  The coefficient of $u_j$ in $F(u,z)_i$ for $j\ne i$ is $(z_ic_j-z_jc_i)/(\lambda_i-\lambda_j)=0$; the coefficient of $u_i$ is zero by the choice of $r_i$. Thus $H_u=F(u)\in\mathrm{Sym}^2U$ works.
* For $s=k$ take a nonzero diagonal $r$, $c=h=0$ and $H_u=F(u)$; now $K=0$.

These cases overlap harmlessly for small $k$ and exhaust the complement. The graph charts give the assertion in any ambient dimension, proving that on the complementary strata $V$ cannot be a generically reduced elementary component (we do not claim non-smoothability of individual boundary points on other components). The proof uses a different representative from the cyclic-minor ideal of [1]; no claim about the tangent dimension at every individual point of a stratum is needed.

## References

1. M. Graffeo and P. Lella, *Components of the nested Hilbert scheme of few points*, [arXiv:2601.16765v2](https://arxiv.org/abs/2601.16765v2), November 2026, especially Theorem 2.14 and Sections 2–4.
2. F. Giovenzana, L. Giovenzana, M. Graffeo, and P. Lella, *Unexpectedly many components of the nested Hilbert scheme*, [arXiv:2507.02789v1](https://arxiv.org/abs/2507.02789v1), Theorem C and Theorem 6.2.

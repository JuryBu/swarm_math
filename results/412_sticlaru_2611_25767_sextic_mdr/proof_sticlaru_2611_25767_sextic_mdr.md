# Cubic Jacobian relations on plane sextics with six cusps

**Abstract.** An irreducible complex plane sextic with precisely six ordinary cusps has a cubic Jacobian relation if and only if it has a torus equation. In the torus case the space of cubic relations is one-dimensional; otherwise the minimum degree is four. The key is to restrict a relation to the normalization. Its coefficient must vanish at every cuspidal preimage, leaving a section of a degree-zero line bundle. Triviality of that bundle produces the conic and the cubic in the torus equation. The argument is pointwise on the equisingular locus. We also give a cyclically symmetric non-torus family with three collinear cusps.

## 1. The criterion

Let $S=\mathbb C[x,y,z]$. For a homogeneous polynomial $f$, put
$$
 A_r=\{(a,b,c)\in S_r^3: a f_x+b f_y+c f_z=0\},\qquad
 \operatorname{mdr}(f)=\min\{r:A_r\ne0\}.
$$
A torus equation is $f=g^2+h^3$, up to a nonzero scalar, with $g,h$ of degrees three and two.

**Theorem.** Suppose $C=V(f)\subset\mathbb P^2$ is an irreducible, reduced sextic whose singular locus consists of exactly six ordinary cusps. Write $\nu:X\to C$ for its normalization, $H=\nu^*\mathcal O_C(1)$ in additive notation, and $D$ for the sum of the six cuspidal preimages. The following are equivalent:

1. $A_3\ne0$.
2. $D\sim H$ on $X$.
3. $C$ has a torus equation.
4. The six cusps lie on a conic, possibly reducible.

In this case $\dim A_3=1$ and $\operatorname{mdr}(f)=3$. Otherwise $\operatorname{mdr}(f)=4$. Earlier work established the lower bound $\operatorname{mdr}(f)\ge 3$ and sharpness for torus sextics [3, Thm. 2.1 and Ex. 2.2(ii)], and separated an explicit torus/Oka pair in degree eight of the Milnor algebra—precisely the degree detecting cubic relations [4, Ex. 3.2, formulas (3.5) ff.]—while Sticlaru [1, Thm. 5.3] established the dichotomy $\operatorname{mdr}(f)\in\{3,4\}$ and $\operatorname{mdr}(f)=4$ on a dense open subset of the component containing Oka's curve. The present theorem establishes the missing necessity at **every** non-torus member and settles Conjecture 5.5 of [1]. No irreducibility assertion about a space of sextics is needed.

### Restricting a relation

For $0\le r\le 3$, there is an injection
$$
 A_r\hookrightarrow H^0\bigl(X,\mathcal O_X((r-1)H-K_X-D)\bigr).                 \tag{1}
$$
Indeed, the triple of degree-$r$ coefficients defines a section of $T_{\mathbb P^2}(r-1)$ modulo radial vectors. Explicitly on $z=1$ its coefficients are $a-xc,b-yc$, with the forms dehomogenized. The chain rule on $x_j\ne0$, or the transformation of the ratios $x_i/x_j$, gives the indicated twist. For $F(x,y)=f(x,y,1)$ this field sends $F$ to $-6cF$ by Euler's identity. It thus induces a twisted derivation on $C$, hence a rational twisted vector field on $X$.

At a cusp, trivialize the twist by a local plane frame. In analytic coordinates the branch is $u=t^2,v=t^3$; its ring is $R=\mathbb C\{t^2,t^3\}=\mathbb C+t^2\mathbb C\{t\}$. Write the derivation on the punctured branch as $b(t)\partial_t$. Its values on $u,v$ are $2tb,3t^2b\in R$. The first makes a pole worse than simple impossible. The second excludes the coefficient of $t^{-1}$ in $b$, since $R$ has no linear term. The first then excludes the constant coefficient. Conversely $b\in t\mathbb C\{t\}$ preserves $R$. Thus the field extends across each preimage and vanishes there. These are local order tests on a rational section, so they give algebraic regularity on the smooth curve $X$. Notice that the homogeneous coefficient vector need not be zero at a cusp: its projective value is what vanishes.

If the induced field is zero, then $(x,y,z)\times(a,b,c)$ vanishes on $C$. Each entry has degree $r+1<6$, so is zero as a polynomial: the homogeneous ideal of the integral hypersurface is $(f)$. The radial identities imply $(a,b,c)=(qx,qy,qz)$ for a polynomial $q$, since the variables are relatively prime. The relation becomes $6qf=0$, hence the triple is zero. This proves (1).

### The line bundle

We have
$$
 K_X\sim 3H-2D.                                                        \tag{2}
$$
Here is a local verification including the sign. On an affine chart the residue of $du\wedge dv/F$ is $du/F_v=-dv/F_u$ on the smooth part, up to a fixed sign. It is a nowhere-zero generator there, using the nonsingular coordinate. Under a change of local coordinates and multiplication of the equation by a unit the generator changes only by a unit. At a cusp $F=v^2-u^3$ its pullback is $dt/t^2$: there is a pole of order two. Globally the homogeneous numerator
$x\,dy\wedge dz-y\,dx\wedge dz+z\,dx\wedge dy$ has weight three, and division by $f$ has weight minus six. Equivalently, writing a representative in a different affine frame with scale factor $\lambda$ multiplies the numerator by $\lambda^3$ (the radial terms cancel) and $f$ by $\lambda^6$. Multiplication by a local section of $3H$ cancels the remaining weight. The residues therefore identify $3H$ with $K_X+2D$, including at the cusps. This gives (2).

Since $\deg H=6$ (restriction to a general line) and $\deg D=6$, (1) and (2) leave the bundle $(r-4)H+D$, of degree $6(r-3)$. Negative degree forbids a nonzero section; in degree zero a nonzero section has empty zero divisor and trivializes the bundle. On a connected complete smooth curve the regular functions are constant, so its space of sections then has dimension one (by the maximum principle). We conclude that $A_r=0$ for $r<3$, that $\dim A_3\le1$, and that (1) of the theorem implies (2) of the theorem.

### Descending two powers

If $D\sim H$, there is $s\in H^0(X,H)$ with divisor exactly $D$. Its square and cube descend to $C$: in a pulled-back local frame their orders are two and three at each cusp and the conductor $t^2\mathbb C\{t\}\subset R$ contains both. Away from the cusps the normalization is an isomorphism. Equivalently this is the same membership test in the completed local rings: the quotient of normalization by the cusp ring has length one, detected by the linear coefficient. Thus these are sections of $\mathcal O_C(2)$ and $\mathcal O_C(3)$, not merely of their pullbacks.

They lift uniquely to homogeneous forms $h,g$ of degrees two and three. Indeed the restriction sequence for degree $m$ has kernel $\mathcal O_{\mathbb P^2}(m-6)$, with zero $H^0$ for $m=2,3$ and zero $H^1$ for every twist. For the latter fact one can compute on the three coordinate charts: a Laurent monomial of fixed degree occurs on intersections whose index sets contain all of its negative-exponent indices. With no negative indices the corresponding complex is the simplex complex; with one it is a cone complex with dimensions $1,2,1$; with two the only terms are an edge and the face, with differential an isomorphism; with three only the face occurs. No summand has first cohomology.

The degree-six polynomial $g^2-h^3$ vanishes on $C$. It is *not* the zero polynomial. If it were, unique factorization would make $h$ a constant times the square of a linear form $L$. The pullback of $L$ would have divisor $D$. But a plane linear form vanishing at a cusp has, in the local frame, positive order in $R$, hence order at least two and never one. Therefore $g^2-h^3$ is a nonzero constant times $f$, and rescaling over $\mathbb C$ gives a torus equation. The descended conic already contains all six cusps.

Conversely, in a torus equation the cross product $\nabla g\times\nabla h$ is a cubic relation by the chain rule. It is nonzero: if the two gradients were dependent generically, Euler's identities would give $2h\,dg=3g\,dh$; then $d(g^2/h^3)=0$. A rational function with all partial derivatives zero in characteristic zero is constant, as is seen one variable at a time. Thus $g^2$ would be proportional to $h^3$, contradicting reducedness and degree six. This proves the equivalence of the first three assertions, with the dimension claim, and their implication to the fourth.

For completeness, the fourth implies the third by the classical conic criterion, stated with precisely the present complex singularities in [2, Proposition 2.1.4]. Here is a direct proof that also covers a split conic. Write $Q=0$ for a conic through the cusps. No line contains four cusps: restricting $f$ to the line would give at least eight zeros with multiplicities in degree six. Thus $Q$ is not a double line. If smooth, restricting $f$ to the parametrized conic gives a binary form of degree twelve with six zeros of order at least two. Each order is exactly two; its square root is a section of $\mathcal O_Q(3)$. If $Q$ is two lines, each must contain exactly three cusps and their intersection is not a cusp. On each line $f$ is again a square with simple zeros of the square root; the two roots can be given matching signs at the common point, where $f\ne0$, and so glue. In both cases lift this section to a cubic $g$ by the restriction sequence for $Q$, using the same $H^1$ vanishing. Write $f=g^2+Qb$. At each cusp $dg,dQ$ are independent because $g|_Q$ has a simple zero, and $df=0$ forces $b=0$ there. Hence $b|_Q/g|_Q$ is a regular section of $\mathcal O_Q(1)$, also across the node in the split case since $g$ is nonzero there. Lift it to a linear form $2l$. Replacing $g$ by $g+Ql$ yields $f=g_{\rm new}^2+Q^2c$, $c$ quadratic. The differentials $dg_{\rm new},dQ$ remain independent at each cusp. The quadratic tangent cone has rank one, so $c$ vanishes at every cusp. On a smooth conic a section of $\mathcal O_Q(2)$ has degree four; on each component of a split conic it has degree two. In either case six zeros force $c|_Q=0$. Thus $c$ is proportional to $Q$, with nonzero proportionality because $f$ is reduced. This proves the criterion.

### A degree-four relation always exists

At each cusp consider the length-two subscheme of the plane given by value and first derivative in its tangent direction. In cusp coordinates its ideal is $(v,u^2)$. The three partials of $f$ vanish on this scheme, by the rank-one quadratic term and Euler's identity; adding the equation to the two affine partials is invariant under multiplication by units and change of analytic coordinates. These six double conditions are independent in degree nine. For one cusp $p$, partition the other five by their lines through $p$; each class has at most two points. They can therefore be covered by three lines missing $p$: pair points from different classes twice and take a line through the leftover point. For an explicit pairing, list equal classes contiguously and pair positions $1,3$ and $2,4$, which necessarily belong to different classes. Let $A$ be the product of these three lines (degree $3$), and let $E$ be a linear form nonzero at $p$. Then $A^2 M E^2$ has degree $6+1+2=9$ for every linear form $M$: it vanishes to second order at all five points other than $p$, while $A^2 E^2$ is a unit at $p$ and varying $M$ realizes arbitrary value and tangent first jets at $p$. Repeat at each of the six cusps. Thus the image of the Jacobian map $S_4^3\to S_9$ has dimension at most $55-12=43$, whereas its domain has dimension $45$. In particular $\dim A_4\ge2$. This finishes the theorem. ∎

## 2. A collinear non-torus family

Let $L=x+y+z, P=xyz, V=(x-y)(y-z)(z-x)$. For every real $k\ne0$ the complex curve
$$
 F_k=(V+kP)^2+4L^3P=0
$$
has exactly six ordinary cusps and no conic through them. It is invariant under cyclic permutation of its coordinates.

On $L=0$, take $y=1,z=-x-1$. The negative of $V+kP$ there is $2x^3+(3+k)x^2+(k-3)x-2$, of discriminant $(k^2+27)^2$. It has three distinct zeros, none with $P=0$, and there is no zero in the missing chart point. Hence $L,V+kP$ are local coordinates there; taking a local cube root of the unit $4P$ gives an ordinary cusp. At each coordinate vertex, say $(1:0:0)$, the degree-two term is $(y+z)^2$. On its tangent line $z=-y$ the cubic coefficient is $4k\ne0$. This is the ordinary cusp test: splitting off a square in the nondegenerate quadratic direction shifts that coordinate by order at least two on the kernel, leaving the cubic term there unchanged; a unit times a cube in the remaining variable can be normalized by a local cube root.

It remains to exclude singularities elsewhere; this step cannot be replaced by the six local tests. Set $L=1, s=xy+yz+zx, p=xyz$. Where $p=0$ the equation forces $V=0$; apart from vertices, the points are permutations of $(1/2,1/2,0)$, at which $dF_k=4dp\ne0$. Where $p\ne0, V=0$ and precisely two coordinates coincide, displacement antisymmetric in the coincident coordinates has $dp=0, dV\ne0$; thus $dF_k\ne0$ since $kp\ne0$. The point with all three coordinates equal is not on the curve, as $k$ is real.

On the remaining locus $pV\ne0$, the map sending the ordered distinct roots $x,y,z$ to their elementary functions $s,p$ is locally invertible (its Jacobian is a signed Vandermonde). Adjoining their chosen local sign of $V$ gives $V^2=s^2-4s^3-4p-27p^2+18sp$, the discriminant identity. On $F_k=0$ set $t=(V+kp)/(2p)$. Then $t\ne0, p=-1/t^2, V=(k-2t)/t^2$. Eliminating $V,p$ and putting $u=t^2s$ gives
$$
 B=4u^3+t^2(-u^2+18u+27+k^2)-4kt^3=0.
$$
The displayed substitutions have regular inverses on this open curve, including scheme structure: the linear equation for $V$ and the unit multiple of $pt^2+1$ eliminate $V,p$; choosing the ordered roots is locally an analytic isomorphism. At a singular point $B=B_t=B_u=0$. With $r=u/t$ these equations give
$$
 -u^2+18u+27+k^2=6kt,\qquad k=-2r^3,\qquad u=6r^2+9.
$$
Since $r\ne0$, inserting $t=u/r$ yields $0=u^2+27+k^2=4(r^2+3)^3$, hence $k^2=-108$, impossible for real $k$. This excludes all further singularities.

The curve is reduced (a multiple component would be singular throughout) and irreducible: distinct plane components of positive degree meet in projective space and give multiple branches, whereas every singularity just found is unibranch. For the intersection fact, choose a point outside both curves as the center of a projection and as the last coordinate point. The two equations then have nonzero constant leading coefficients in the last variable. Their resultant is either zero or a binary homogeneous form of degree the product of their positive degrees, by the root-product formula and scaling. It has a projective zero (or vanishes identically), yielding a common root in the fiber. A conic through the three points on $L$ must contain $L$. Its residual line cannot contain all three coordinate vertices. Thus these sextics have minimum relation degree four by the theorem. At $k=-10/3$ the three points on $L$ are rational: the binary cubic, scaled by three, is $(x-2)(2x+3)(3x+1)$.

## References

1. G. Sticlaru, *Hypersurfaces attaining the Dimca–Saito–Sernesi bound and Jacobian syzygies of pencil-type and net-type hypersurfaces*, [arXiv:2611.25767v4, §5](https://arxiv.org/html/2611.25767v4#S5), Theorem 5.3 and Conjecture 5.5. The former establishes the degree range and the torus case.
2. S. Finashin and V. Kharlamov, *Apparent contours of nonsingular real cubic surfaces*, [§2.1, Proposition 2.1.4](https://webdoc.sub.gwdg.de/ebook/serien/e/mpi_mathematik/2013/21.pdf), on the complex conic criterion before the real classification.
3. A. Dimca and E. Sernesi, *Syzygies and logarithmic vector fields along plane curves*, J. Éc. polytech. Math. **1** (2014), 247–267. [doi:10.5802/jep.10](https://www.numdam.org/articles/10.5802/jep.10/), Theorem 2.1 and Example 2.2(ii).
4. A. Dimca and G. Sticlaru, *Hessian ideals of a homogeneous polynomial and generalized Tjurina algebras*, Doc. Math. **20** (2015), 689–705. [Article PDF](https://ems.press/content/serial-article-files/26282), Example 3.2, formulas (3.5) ff.

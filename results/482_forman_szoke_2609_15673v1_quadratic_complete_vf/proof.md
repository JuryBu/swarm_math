# Entire homogeneous quadratic fields and square-zero product spaces

**Abstract.** The splitting condition in Proposition 12.1 of Forman and
Szoke characterizes complex-complete homogeneous quadratic vector fields
in dimensions one and two, but not in any higher dimension. The obstruction
is a four-linear identity, not a condition on a single trajectory. A classical
nilpotent evolution algebra violates it already in dimension three. We give
a short planar proof, distinguish three notions of nilpotence, and determine
where polynomial flows meet the proposed class. In three variables the
polynomial-flow locus admits a strictly triangular linear normal form,
whereas in dimension five an explicit Suttles-type pencil separates
polynomial flows from strict linear triangularity (the four-dimensional
equality question between those two loci is left open). Entire flows outside
both loci already occur in three variables.

## 1. The splitting test and the first counterexample

Write $M=\mathbb C^n$, $F(x)=x*x$, where $x*y$ is the unique symmetric
bilinear polarization of $F$. Set $S=M^2=\operatorname{span}\{x*y\}$.
This is also the span of the values of $F$, by polarization. Completeness
throughout means that the trajectory of *every* complex initial point exists
holomorphically for *every* complex time, in affine space. Let $H$ denote this
class ($\mathcal{CHQ}_n$ in [1]) and $C$ the class in Proposition 12.1 of [1]
(the dimension subscript is suppressed when fixed); both classes include the
zero vector field by taking $V=M$, $W=0$ in [1, Section 12.1].

**Theorem 1.** $F\in C$ if and only if $S*S=0$, equivalently
$(x*y)*(u*v)=0$ for all four arguments. Moreover $C_n=H_n$ exactly for
$n=1,2$.

Indeed an admissible $V$ contains $S$, so must kill all its internal
products. Conversely take $V=S$ and any complement when $S\ne0$; for the
zero field take $V=M$. This test is invariant under simultaneous change of
basis on the domain and target. To see sufficiency for completeness, write
$x=w+v$. Then $w'=0$ and
$$v'=q(w)+L(w)v,\qquad q(w)=w*w,\quad L(w)v=2w*v.$$
This is affine linear with constant coefficients along each fiber.

For the failure of necessity consider
$$x'=0,\qquad y'=x^2,\qquad z'=y^2.$$
At $(a,b,c)$ the solution is
$$
 (a,\ b+a^2t,\ c+b^2t+ba^2t^2+a^4t^3/3).
$$
The span of products is $\langle e_2,e_3\rangle$ and
$(e_1*e_1)*(e_1*e_1)=e_3$. No larger $V$ can help. Adding stationary
coordinates preserves this four-argument witness. Thus Conjecture 12.2
of [1] is false for every $n\ge3$; it is not Proposition 12.1 that fails.

It is enough to require $F(s)=0$ for **every** $s\in S$. It is not
enough to require $F(F(x))=0$. For instance in six variables take
$$F(x,y,a,b,c,d)=(0,0,x^2,xy,y^2,ac-b^2).$$
Then $F\circ F=0$ by the binary quadratic determinant identity. Nevertheless
$S$ contains $e_a,e_c$ and $e_a*e_c=e_d/2$. In particular the apparently
weaker single-input test cannot replace polarization in Theorem 1.

## 2. A short planar proof

A nonzero idempotent $v$ gives a solution $v/(1-t)$, hence is forbidden.
Equivalently, a complete field must vanish on every invariant line through
zero. This already handles $n=1$. In dimension two the complete fields,
up to an invertible linear change, are precisely
$$ 0,\qquad (0,x^2),\qquad (0,xy). $$
Theorem 12.3 of [1] lists precisely the two nonzero orbits (not a new
classification); by the definitions in [1, Section 12.1], the zero field is
counted separately and lies in both $C_2$ and $H_2$.

Here is a proof which also describes the failure of the idempotent test.
Write $F=(P,Q)$ in variables $(x,y)$. If $\dim S=1$, choose its image line
as the second axis. Then $F=(0,q)$, and testing that axis forces the
$y^2$ coefficient of $q$ to vanish. Conversely, if $q=A x^2+Bxy$ the
field is in $C$. For $B=0$, scaling gives the shear when $A\ne0$.
For $B\ne0$ put $X=Bx$ and $Y=By+Ax$; then $Y'=XY$. The respective
flows have second coordinates $b+a^2t$ and $b\exp(at)$. The field with
exponential flow is not a nilpotent algebra: multiplying repeatedly by
the first basis vector never kills the second one. Neither algebra has
a nonzero idempotent.

Suppose now $\dim S=2$. The binary cubic $xQ-yP$ has a projective
zero unless it vanishes identically, in which case every line is invariant.
If $P,Q$ are relatively prime, they have no common projective zero, so
an invariant line gives a nonzero idempotent after rescaling. Otherwise
$F(z)=\ell(z)Bz$ with a nonzero linear form and an invertible matrix $B$:
a quadratic common divisor or singular $B$ would force rank one.
Any eigenline of $B$ not contained in $\ker\ell$ gives a nonzero
idempotent. Only a nonscalar Jordan block with its unique eigenline equal
to $\ker\ell$ remains. In this case $\ell B=\lambda\ell$ with
$\lambda\ne0$, so $s=\ell(z)$ satisfies $s'=\lambda s^2$.
For $s(0)\ne0$ there is a pole. This last field **has no idempotent**:
for example $F=(x^2,xy+x^2)$ has $xQ-yP=x^3$ and vanishes on $x=0$.
Bromberg and Medina [11, Section 5] already gave this example up to a
swap and rescaling of coordinates. Their Definition 4 and Remark 5 also
give the real affine-quadratic splitting, while their Theorem 9 concerns
real time and real initial conditions. The scalar pole rather than an
invariant ray excludes the Jordan case here. This proves the
planar and one-dimensional parts of Theorem 1.

## 3. Polynomial flows, a sharp fiber criterion, and all four possibilities

Write $P_n$ for fields whose flow is a polynomial map in $(t,x)$, and
$T_n$ for fields *linearly conjugate* to a strictly triangular system
($x_i'$ involves only $x_1,\ldots,x_{i-1}$). The latter notation avoids
using "nilpotent flow" for two potentially different properties. Put
$D=\sum F_i\partial_i$. Then $F\in P_n$ iff $D$ is locally nilpotent:
the Taylor coefficients of the $i$th coordinate are $D^j x_i/j!$, so
termination on generators is equivalent, by Leibniz, to local nilpotence.
For this homogeneous degree-two case, even polynomiality in the initial
point of a single fixed nonzero time map implies joint polynomiality if
the flow is entire: the term $t^j D^j x_i/j!$ has homogeneous degree $j+1$
in the initial point. The scaling relation
$\Phi_t(sx)=s\Phi_{st}(x)$ justifies comparison of these Taylor coefficients
at the origin. Thus no ambiguity about polynomiality for homogeneous fields
affects these examples.

**Proposition 2.** For $F\in C_n$, $F\in P_n$ iff every $L(w)$ is
nilpotent. With $r=\dim V>0$ this is the matrix identity $L(w)^r=0$
in the coordinates of $w$. In that case
$$v(t)=\sum_{j=0}^{r-1}\frac{t^jL(w)^j v_0}{j!}
       +\sum_{j=0}^{r-1}\frac{t^{j+1}L(w)^j q(w)}{(j+1)!}.$$
Indeed the difference between solutions with the same base is
$\exp(tL(w))(v_0-\widetilde v_0)$. If the difference is polynomial for
every fiber displacement, its matrix exponential terminates. Conversely
the displayed formula is polynomial. This holds for any admissible split;
no spectral assumption about $q$ is needed.

The following table gives witnesses in three variables, with extra constant
coordinates understood. Thus $C_n$ and $P_n$ are incomparable for $n\ge3$,
their intersection is nonzero, and their union is strictly smaller than $H_n$.

| Within $H_n$ | Polynomial | Not polynomial |
|---|---|---|
| In $C_n$ | $(0,x^2,0)$ | $(0,xy,0)$ |
| Outside $C_n$ | $(0,x^2,y^2)$ | $(0,x^2,yz)$ |

For the lower right cell the exact solution is
$(a,b+a^2t,c\exp(bt+a^2t^2/2))$. At $(0,1,1)$ the last coordinate is
$\exp t$; the output directions include $e_y,e_z$ with $e_y*e_z=e_z/2$.
A trigonometric example *inside* $C_3$ is $(0,-xz,xy)$: with $x=a$ the
last two coordinates are $(b\cos at-c\sin at,b\sin at+c\cos at)$. This same
harmonic-oscillator field also appears in Forman's subsequent paper
[15, Section 4, (4.4)] (which treats $i\mathbb R$-polarizations and neither
retracts nor refutes Conjecture 12.2); we include it only to contrast
periodic entire flows with polynomial flows inside $C_3$.
A nonconstant doubly periodic entire affine coordinate is impossible: its
values are bounded on a compact fundamental parallelogram and hence
everywhere. Single-valued meromorphic elliptic solutions are not counterexamples
to this observation. At $n=2$, $T_2=P_2$ consists just of the zero and shear
orbits; at $n=1$ all four classes contain only zero.

## 4. Two flags and the meaning of an index

For $1\le k\le n-1$ set $e_i*e_i=e_{i+1}$ for $1\le i\le k$ and
all other basis products zero. Coordinates beyond $k+1$ are stationary.
These are the standard chain evolution algebras, special cases of [4].
The derived spaces $S_0=M$, $S_{j+1}=S_j*S_j$ satisfy
$S_j=\langle e_{j+1},\ldots,e_{k+1}\rangle$ for $1\le j\le k$,
and $S_{k+1}=0$. Thus all depths $k=2,\ldots,n-1$ of nonzero
successive squarings are represented outside $C_n$; $k=1$ is in $C_n$.
Setting $p_1=a_1$ and
$$p_{j+1}(t)=a_{j+1}+\int_0^t p_j(s)^2\,ds$$
gives the full generic flow. Its time degree in coordinate $j+1$ is $2^j-1$:
the leading coefficient is the square of the previous nonzero coefficient
divided by twice its degree plus one. This argument is over the rational
polynomial ring in independent initial values, not a single orbit.

This depth is **not** the ordinary nonassociative nilpotency index.
Give $e_i$ weight $2^{i-1}$ on the active chain. Nonzero products preserve
the sum of weights. At most $2^k$ leaves can give nonzero output, and
balanced repeated squaring of $e_1$ attains it. Thus the index (least
length from which all bracketings vanish) is $2^k+1$. For a prescribed
ordinary index $r$ there is also the associative example
$M=u\mathbb C[u]/(u^r)$ (the ideal of positive powers in the quotient),
with $2\le r\le n+1$ and zero summands as needed. Its flow is
$z(t)=\sum_{j=1}^{r-1} t^{j-1} z_0^j$, since $z_0^r=0$.
Its square space squares to the span of powers starting at $u^4$,
nonzero iff $r\ge5$. No algebra of ordinary index $2,3$ or $4$ can
possibly separate the classes: the obstruction is itself a fourfold product.

For any $M$, the different flag $R_0=M$, $R_{j+1}=M*R_j$ detects
strict linear triangularity: $F\in T_n$ iff $R_n=0$. Since the Jacobian
satisfies $J_F(z)v=2z*v$, the condition $R_n=0$ is the homogeneous quadratic
specialization of strong nilpotence (every product of $n$ Jacobians evaluated
at arbitrary points vanishes), whose equivalence with linear triangularity
is a general theorem of van den Essen and Hubbers [14, Theorem 1.6].
Directly here, in a triangular basis multiplication with the $i$th coordinate
tail lands in the next tail; conversely the descending $R_j$ stabilize or
reach zero, and if they reach zero, choosing a basis in successive quotients
gives coordinate triangularity by bilinearity and commutativity. In particular
$T_n\subseteq P_n$ by successive integrations. Nothing here identifies an
arbitrary polynomial flow with this flag condition.

**Proposition 3.** $P_3=T_3$, whereas $T_n\subsetneq P_n$ for $n\ge5$
(the five-dimensional separation being realized by the known Suttles-type
algebra of [12, 13] inside $C_5\cap P_5$).

For three variables use Freudenburg's low-degree rank theorem [5]:
a homogeneous locally nilpotent derivation of degree less than four on
$\mathbb C[x,y,z]$ has rank at most two. Here its derivation degree is
one (with quadratic coefficient polynomials under standard grading). Thus a
polynomial coordinate is in its kernel, and its nonzero linear part is
invariant by homogeneity (a coordinate has nonzero differential at zero).
Use that linear part as $x$. On $x=1$ we obtain a planar locally nilpotent
derivation $E$ of polynomial degree at most two.

If $E$ has a quadratic part, its top homogeneous derivation is locally
nilpotent: on a homogeneous polynomial its iterates are the top possible
degree terms of the iterates of $E$. By the planar classification the top
part is a shear, since the exponential case is not locally nilpotent.
After a linear change of slice variables the equations are
$$ u'=au+bv+c,\qquad v'=u^2+du-av+e.$$
The coefficient $-a$ follows from zero divergence: a polynomial flow with
polynomial inverse has spatial Jacobian determinant a unit in
$\mathbb C[t,u,v]$, hence identically one, and differentiation at zero
gives zero divergence. Consequently
$$u''=bu^2+(a^2+bd)u+ac+be.$$
If $b\ne0$, an initial point with $u'(0)\ne0$ gives a nonconstant
polynomial $u$, impossible by comparing degrees on the two sides.
Then $b=0$ forces $a=0$ by polynomiality of the first linear ODE for
all initial data. The slice equations are strictly triangular, including
a possible constant derivative. If $E$ is only affine linear, its linear
part is nilpotent by taking differences of solutions, giving the same
conclusion by a linear change. Rehomogenizing gives $x'=0$, $u'=cx^2$,
$v'$ quadratic in $x,u$ alone. The zero slice is automatic by polynomial
identity. This proves the three-dimensional assertion.

In dimension five we apply the classical Suttles-type five-dimensional
example, written explicitly as $H=(ys,xt-zs,yt,0,0)$ by Umirbaev
[12, Section 4, p. 9] and as the $\lambda=p=q=r=0$ specialization of
Guo, de Bondt, Du, and Sun [13, Remark 3.10] (following de Bondt, 2009).
Under the coordinate identification $(x,y,z,s,t)=(p,q,-r,a,b)$, the system
consists of constant base variables $a,b$ and a three-vector
$h=(p,q,r)^t$ with derivative $Lh$, where
$$Lh=(aq,bp+ar,-bq)^t.$$
Writing $m=bp+ar$ gives $L^2h=(am,0,-bm)^t$, $L^3h=0$;
$h(t)=(I+tL+t^2L^2/2)h_0$. The fiber is square-zero, so this known example
even lands inside $C_5\cap P_5$. Write $L=aA+bB$. As $AB e_p=e_p$,
alternately multiplying the fiber vector by the two base vectors in
the Markus algebra (with the harmless factors $1/2$) produces nonzero
products of arbitrarily large length. Thus $R_n\ne0$ even after adjoining
stationary coordinates. Pointwise nilpotence of a matrix pencil need not
give a common strict flag. The question whether $T_4=P_4$ is left open here
and is not needed to settle the splitting conjecture in dimension four, as
the three-variable table already does so. Nor is a list of all
higher-dimensional entire fields asserted.

## 5. Context

Markus [2] gave the algebra correspondence and idempotent/ray obstruction.
The two nonzero planar forms appear in the orbit list of Abate and Tovena
[3, Section 9]; their precise completeness classification is already [1,
Theorem 12.3] (with the zero field included separately by the definitions of
[1, Section 12.1]). The chain multiplication is present in [4, Theorems
3.6-3.7 of the revised preprint]; the polynomial flow follows by ordinary
triangular integration. Similarly, [1, Section 12.2, Proposition 12.7(b)]
treats $i\mathbb R$-completeness for real initial points under a real
splitting; the same linear-ODE extension mechanism applies over the entire
complex time plane whenever the projected trajectories are entire, since a
linear ODE with entire coefficients and entire forcing has a single-valued
entire solution. The five-dimensional separation example and strong-nilpotence
flag criterion originate in [12, 13, 14], and the harmonic-oscillator example
in $C_3$ appears in [15, Section 4, (4.4)]. These are established mechanisms
rather than new integration methods or new non-triangularizable algebras; the
contribution here is their systematic application to refute Conjecture 12.2
of [1] in sharp dimension $n\ge3$ and to separate the classes $C_n$, $P_n$,
$T_n$, and $H_n$.

Rebelo's semicompleteness [6] does not require the time domain to be the
whole plane; $z'=z^2$ illustrates the distinction. Guillot's work [7,8]
on univalence, Kowalevski exponents, and special three-dimensional
families is not a classification of all entire affine flows. In particular
the main theorem of [8] imposes an isolated singularity and restrictions
on exponents. The standard Darboux-Halphen system displayed there
has a nonstationary diagonal ray, already precluding entire affine
completeness. The completeness theory of general polynomial fields on
the affine plane [9] and the polynomial-flow theory of Bass and Meisters
[10] address different classes and equivalence relations. The present issue
is linear equivalence and global holomorphic time, not single-valuedness
until escape, compactification, or equivalence under arbitrary polynomial
changes of coordinates.

## References

1. B. Forman and R. Szoke, *Polarization complete left invariant
   connections*, arXiv:2609.15673v1 (September 14, 2026), Sections 12.1-12.2.
2. L. Markus, *Quadratic differential equations and non-associative algebras*,
   Contributions to the Theory of Nonlinear Oscillations V (1960), 185-214.
   DOI: 10.1515/9781400882649-009.
3. M. Abate and F. Tovena, *Poincare-Bendixson theorems for meromorphic
   connections and holomorphic homogeneous vector fields*,
   J. Differential Equations 251 (2011), 2612-2684 (arXiv:0903.3485),
   Section 9.
4. J. M. Casas, M. Ladra, B. A. Omirov and U. A. Rozikov,
   *On nilpotent index and dibaricity of evolution algebras*,
   Linear Algebra Appl. 439 (2013), 90-105 (arXiv:1208.1709v2).
5. G. Freudenburg, *Actions of Ga on A3 defined by homogeneous derivations*,
   J. Pure Appl. Algebra 126 (1998), 169-181.
   DOI: 10.1016/S0022-4049(96)00143-0.
6. J. C. Rebelo, *Singularites des flots holomorphes*, Ann. Inst. Fourier
   46 (1996), 411-428, Definition 2.3. DOI: 10.5802/aif.1519.
7. A. Guillot, *Semicompleteness of homogeneous quadratic vector fields*,
   Ann. Inst. Fourier 56 (2006), 1583-1615. DOI: 10.5802/aif.2221.
8. A. Guillot, *Quadratic differential equations in three variables without
   multivalued solutions: Part I*, SIGMA 14 (2018), 122,
   Main Theorem and Sections 2.1-2.2. DOI: 10.3842/SIGMA.2018.122.
9. M. Brunella, *Complete polynomial vector fields on the complex plane*,
   Topology 43 (2004), 433-445. DOI: 10.1016/S0040-9383(03)00050-8.
10. H. Bass and G. H. Meisters, *Polynomial flows in the plane*,
    Adv. Math. 55 (1985), 173-208. DOI: 10.1016/0001-8708(85)90020-9.
11. S. Bromberg and A. Medina, *A note on the completeness of homogeneous
    quadratic vector fields on the plane*, Qual. Theory Dyn. Syst. 6 (2005),
    181-185. DOI: 10.1007/BF02972671.
12. U. Umirbaev, *Polarization algebras and their relations*,
    arXiv:1412.2365v1 (2014), Section 4, p. 9.
13. X. Guo, M. de Bondt, X. Du and X. Sun, *Some remarks on strongly
    nilpotent matrices and locally nilpotent derivations*,
    arXiv:1106.0792 (2011), Remark 3.10, pp. 13-14.
14. A. van den Essen and E. Hubbers, *A new class of invertible polynomial
    maps*, J. Algebra 187 (1997), 214-226 (preprint 1996, Theorem 1.6).
15. B. Forman, *Adapted complex polarizations on solvable Lie groups of
    dimension 3*, arXiv:2610.10937v1 (October 7, 2026), Section 4, (4.4).

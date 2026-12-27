# Three rational even powers do not compose two binary diagonal sums over a formally real field

## Abstract

For every formally real field and every even exponent $d\ge4$, the product of two generic binary sums of $d$-th powers has rational $d$-power length exactly four. There is no restriction on denominators. A count of the zeros of a plane Jacobian excludes a two-dimensional image; the ramification of a real cyclic cover excludes a one-dimensional image. For arbitrary block sizes $r,s$, regularity at the generic origin of either input block suffices for the sharp lower bound $rs$. The same bound holds under a condition on the irreducible factors of the lowest denominator form. The unrestricted question in general dimensions is left open.

## 1. Statements

Throughout, $r,s\ge1$ and $d\ge4$ is an even integer. Let $F$ be formally real, that is, admit a field ordering. Write $S_d(X)=\sum_i x_i^d$. The blocks $X,Y$ are disjoint and algebraically independent over $F$. Let $L_F(r,s;d)$ be the smallest number of nonzero rational $d$-th powers in $F(X,Y)$ with sum $S_d(X)S_d(Y)$. The $rs$ products $x_i y_j$ give the elementary upper bound.

**Theorem 1.** For every formally real $F$ and even $d\ge4$, $L_F(2,2;d)=4$.

**Theorem 2.** Let $d\ge4$ be even, and suppose $S_d(X)S_d(Y)=\sum_{i=1}^n (A_i/D)^d$, with polynomials over $F$ and $D\ne0$. In $K[X]$, $K=F(Y)$, let $Q$ be the lowest nonzero homogeneous component of $D$ in total $X$-degree. If for every irreducible factor $h$ of $Q$ the fraction field of $K[X]/(h)$ is formally real, then $n\ge rs$. This includes $D(0,Y)\ne0$, and the symmetric result holds with $X,Y$ interchanged. The bound is attained. (The restriction $d\ge4$ is essential: for $d=2$ and $r=s=2$, $(x_1y_1-x_2y_2)^2+(x_1y_2+x_2y_1)^2=S_2(X)S_2(Y)$ with $D=Q=1$ gives $n=2<4$.)

Huang, Liu, Lu and Tang [1, Thm. 4.1] obtain the sharp bound for polynomial summands; their Question 5.1 concerns rational ones. Shapiro [2, §16.A.5, A.8] reports Gude's unrestricted results over $\mathbb{Q}$ for certain exponents and sizes (in particular, $rs\le15$ when $d=4$), and his characteristic-zero exclusion of $[2,s,2]$ ($s\ge2$) for $d\ge4$ (two rational outputs). The binary one-block-linear case is in [3, Cor. 3.5]. Neither linearity nor arithmetic specialization to the rationals is assumed in Theorem 1.

## 2. Binary inputs: the dominant case

Extend $F$ to a real closure $R$; nonexistence there suffices. Set $k=R(\sqrt{-1})$. Divide the original identity by $(x_2y_2)^d$, use $x=x_1/x_2,\ y=y_1/y_2$, and specialize the independent scales $x_2,y_2$ to nonzero elements of $R$ outside the zero set of the finitely many relevant nonzero denominator coefficients. It suffices to exclude
\[
 P=(1+x^d)(1+y^d)=z_1^d+z_2^d+z_3^d,\qquad z_i\in R(x,y).
\]
Zero entries are allowed. Write $z_i=A_i/D$ with polynomial numerators and denominator having no common divisor. The $A_i$ alone have no common irreducible factor even over $k$: any such factor common also to $D$ gives a common real divisor by taking its conjugation orbit; otherwise its $d$-th power would divide the squarefree $P$. Put $a=\deg_x D$. Over the ordered field $R(y)$ the top coefficients of even powers cannot cancel. Thus $M=\max_i\deg_x A_i=a+1$.

Consider $f=[A_1:A_2:A_3]$. If its image has dimension two, then
\[
 J=\det(A,A_x,A_y),\qquad A=(A_1,A_2,A_3),
\]
is nonzero: on the chart $A_j\ne0$ this equals, up to sign, $A_j^3$ times the affine Jacobian of the two coordinate ratios, whose differentials are independent by separability. Its $x$-degree is at most $3M-2=3a+1$. Indeed the coefficient in the only higher possible degree, $3M-1$, has proportional rows, the leading coefficient row of $A_x$ being $M$ times that of $A$.

We claim, in $k[x,y]$, that
\[
                         D^{d-1}P\mid J.                      \tag{1}
\]
At an irreducible factor $h$ of $DP$, let $e=\operatorname{ord}_h D,\ t=\operatorname{ord}_h P\in\{0,1\}$. Some $A_j$ is a unit in the local ring at $h$. The ratios $u,v$ of the other entries to $A_j$ satisfy $G=1+u^d+v^d=h^{m}b$, with $m=de+t>0$ and $b$ a local unit. At least one of $u,v$, say $u$, is a unit. Using $\mathrm dG\wedge\mathrm dv=d\,u^{d-1}\mathrm du\wedge\mathrm dv$, the order of $J$ equals that of the coefficient of $\mathrm dG\wedge\mathrm dv$. Differentiation of a local regular fraction still has regular coefficients in $\mathrm dx,\mathrm dy$. The formula $\mathrm dG=h^{m-1}(mb\,\mathrm dh+h\,\mathrm db)$ gives order at least $m-1$.

When $t=1$, the curve $h=0$ is a vertical or horizontal line. Its residue map to the projective Fermat curve $U^d+V^d+W^d=0$ is constant: it extends to the smooth projective completion of the line, and Riemann–Hurwitz excludes nonconstant maps from the projective line to a smooth curve of genus $(d-1)(d-2)/2>0$. Thus $v=c+h v_1$ for a constant $c\in k$ and local regular $v_1$. In $\mathrm dG\wedge\mathrm dv$ the prospective coefficient of order $m-1$ contains $\mathrm dh\wedge\mathrm dh=0$; the order is at least $m$. When $t=0$ the lower bound is $de-1\ge(d-1)e$, and when $t=1$ it is $de+1\ge(d-1)e+1$, including $e=0$. This proves (1) even for a pole on a zero line. Consequently
\[
              (d-1)a+d\le\deg_x J\le3a+1.
\]
The difference between the left and right bounds is $(d-4)a+d-1>0$. Hence the image is not two-dimensional.

## 3. The obstruction to a one-parameter image

Choose $z_j\ne0$. If $f$ is constant, all $z_i/z_j$ are real constants and $P$ is a nonzero constant times a $d$-th power, contrary to the simple vertical zeros over $k$.

Otherwise its image field in $R(x,y)$ is $R(h)$. Indeed a general coordinate line on which one of the ratios is nonconstant dominates the image: specialize the other variable where a nonzero partial derivative numerator and the relevant denominators remain nonzero as polynomials. The resulting field embeds in $R(t)$, so Lüroth's theorem applies over $R$. Thus for some $H\in R(T)$,
\[
 H(h)=\sum_i (z_i/z_j)^d=P/z_j^d.
\]
Here $H(T)$ itself is a sum of $d$-th powers in $R(T)$ and one term is 1. The smooth projective model $W$ over $k$ of $w^d=H(T)$ is integral of genus at least two, as follows.

1. After extension by $T\mapsto h$ the equation becomes $w^d=P/z_j^d$. Rescaling $w$ by $z_j$ gives an Eisenstein polynomial at any simple vertical zero of $P$. Irreducibility after extension implies irreducibility over $k(T)$.
2. The order of $H$ at each real point of the projective line, including infinity, is a multiple of $d$: normalize by a summand of smallest order and take residues in $R$. All branch points therefore occur in conjugate pairs with equal orders. At a point of order $v$, the ramification index is $e=d/\gcd(d,v)$ and the contribution over that point is $d(1-1/e)$. In $k((t))$ the unit part of $H$ has a $d$-th root by coefficient recursion, and the remaining monomial equation splits into $\gcd(d,v)$ branches of this index.
3. Some pair has index at least 3. Otherwise every order is a multiple of $d/2$, making $H$ a $(d/2)$-th power in $k(T)$ by factorization, contrary to irreducibility. There must be a second distinct branch pair: if there were only one, its common order $v$ would satisfy $2v\equiv0\bmod d$ by the degree-zero divisor formula, giving index at most 2.
4. Riemann–Hurwitz yields $2g(W)-2\ge-2d+2d(1-1/3)+2d(1-1/2)>0$.

Let $C_x,C_y$ be the smooth projective models over $k$ of $\xi^d=1+x^d$ and $\eta^d=1+y^d$. Both are integral by the simple-zero criterion. The functions $T=h(x,y)$ and $w=\xi\eta/z_j$ give a dominant rational map $C_x\times C_y\dashrightarrow W$: the relation holds and $h$ is nonconstant.

We record a proof of the relevant rigidity. A dominant rational map from a product of two smooth projective integral curves to a curve of genus at least two in characteristic zero factors rationally through one projection. Each pulled-back regular differential is regular on the surface: properness gives extension at codimension-one points, and a locally free sheaf on a smooth surface has its sections determined there without further pole conditions (in a local trivialization intersect the height-one local rings). The cotangent bundle splits on a product, and regular functions on either complete curve are constant, so a global regular one-form is a pair $(u,v)$ of forms from the factors. Pullback of forms is injective by separability. Wedges of pulled-back one-forms vanish, giving $u\otimes v'=u'\otimes v$. If both components of one form are nonzero this forces every other form to be proportional, impossible in dimension at least two. Hence the entire pulled-back space lies in one factor (otherwise the sum of two forms would have two nonzero components). For each nonconstant function $b$ on the target, $\mathrm db$ is a rational multiple of a nonzero regular form. Its pullback has zero differential relative to the first factor if this is the factor carrying the forms. In characteristic zero the pullback of $b$ is then algebraic over that factor's field, and belongs to it: the other curve remains geometrically integral after extension to the first field. This proves the assertion, with the factors interchangeable.

But $w=\xi\eta/z_j$ lies in neither factor, since multiplying either radical alone by a primitive $d$-th root of unity fixes the other factor and changes $w$. This contradiction completes the lower bound of Theorem 1. The explicit four products give equality.

## 4. One-block tangents

Throughout Sections 4 and 5 we keep $d\ge4$ even. We use the single-block generic length statement in Grimm [4, proof of Lemma 3.8, p. 372], whose real-closed-field existence input is W. Kucharz [5, Corollary 2], while the generic-specialization and base-change step is credited there to K. J. Becher (Remark 3.9). For $m=s-1$, $1+\sum_{j=1}^m T_j^d$ is not a sum of $m$ such powers in $F(T_1,\ldots,T_m)$. Equivalently $S_d(Y)$ has length exactly $s$ in $F(Y)$: divide by $y_s^d$, put $T_i=y_i/y_s$, and specialize the free scale to a generic nonzero constant if necessary. The case $s=1$ is immediate.

In any valued field with formally real residue one has $v(\sum b_i^d)=d\min_i v(b_i)$ for a nonzero tuple: divide by a minimal term to the power $d$, then reduce. At least one residue equals 1. Apply this to $t$-order after $X\mapsto t X$ in the cleared identity, with coefficient field $K(X)$. For $e=\operatorname{ord}_tD(tX)$ the least numerator order is $e+1$. Writing $B_i$ for the component of $A_i$ of degree $e+1$, or zero if its order is higher, gives
\[
                      \sum_i B_i^d=Q^d S_d(X)S_d(Y).          \tag{2}
\]
At each irreducible $h\mid Q$ in Theorem 2 the same valuation formula applies. Since the right hand side has order at least $d\operatorname{ord}_h Q$, each $B_i$ is divisible by the full $h$-power in $Q$. Unique factorization gives $B_i=Q L_i$, where $L_i$ is linear homogeneous over $K$ or zero.

Write $L_i=\sum_j c_{ij}x_j$. For $j\ne k$, the coefficient of $x_j^{d-2}x_k^2$ in (2) after division by $Q^d$ is $\binom d2\sum_i c_{ij}^{d-2}c_{ik}^2=0$ (using $d\ge4$ so $d-2\ge2$ is positive and even). Every term is nonnegative in an ordering of $K$. Thus each nonzero row has a single nonzero entry. For each $j$, the corresponding rows express $S_d(Y)$ as a sum in $K$, requiring at least $s$ rows. The $r$ row sets are disjoint. This proves Theorem 2. The coefficient argument is the one-block version of [1, Eq. (4.2)].

In particular, the denominator of any shortened composition must vanish to order at least two at *each* generic block origin. Constant and linear lowest forms satisfy Theorem 2 (a linear hyperplane has rational function field). Hence no denominator of total degree below four works. A denominator strictly positive on every nonzero real tuple, for example $S_d(X)+S_d(Y)$, is excluded, because it does not vanish identically on a generic block axis. Mere nonnegativity gives no such conclusion.

## 5. Real valuations: descent and a sharp limitation

A real-residue specialization remains available when literal evaluation gives $0/0$. Replace a coordinate specialized to a constant by that constant plus an indeterminate $t$. If the target has nonzero specialization, the least summand order is zero, and its reduction has no more summands. Repeating this step, setting extra coordinates to zero yields $L_F(r,s;d)\ge4$ for $r,s\ge2$ by Theorem 1. Reducing one block to $(1,0,\ldots,0)$ yields the unrestricted bound $\max(r,s)$ by [4].

Extending the *constants* to $F((t))$ preserves the exact length. Give the polynomial ring in $X,Y$ the minimum valuation of its coefficients; multiplication is compatible because reductions of normalized polynomials multiply without becoming zero. Extend by subtraction to rational functions. Its residue field is $F(X,Y)$, so the preceding formula descends any identity over $F((t))$ without increasing length. Ascent is immediate. Iterating proves the same for Laurent towers.

In contrast, mapping the *variables* into an iterated Laurent field over a real closed field loses the obstruction: any nonzero sum of even $d$-th powers in that tower is one $d$-th power. Extract the minimum outer order, a multiple of $d$. The leading coefficient is a nonzero sum of such powers in the preceding field and inductively has a $d$-th root. The remaining factor $1+u$ of positive-order $u$ has root $\sum_{j\ge0}\binom{1/d}{j}u^j$. In particular $P=(1+x^d)(1+y^d)$ has rational length four but length one in $R((x))((y))$. Leading corners measured in different completions cannot simply be added.

The lower bound of Theorem 1 also holds for two binary diagonal forms whose coefficients (and any output weights) are positive in a common ordering. Pass to the real closure for that ordering and absorb their positive degree-$d$ roots into the independent variables and the summands. This is a lower bound over the original field; a weighted four-term identity with prescribed output weights over that field is not asserted.

## Scope and limitations

The binary theorem does not classify four-term identities. For the quartic signatures $[2,3,4]$ and $[3,3,5]$ Theorem 2 excludes all denominators within its hypothesis, but our arguments do not decide either signature over an arbitrary real closed field. Gude already excludes both over the rationals (as reported in [2, §16.A.5], where $rs\le15$ is covered for $d=4$). With four or more outputs the Fermat hypersurface is not a curve of positive genus; the zero-line contraction and curve-factorization arguments cannot be imported unchanged. No resolution of Question 5.1 in general, and no absolute priority, is claimed.

## References

1. H.-L. Huang, Y. Liu, H. Lu and Y. Tang, [Becker's Conjecture on Compositions of Higher Degree Diagonal Forms](https://arxiv.org/html/2611.11750v1), 2026, §§4–5.
2. D. B. Shapiro, [Compositions of Quadratic Forms, Chapter 16, Appendix A](https://bpb-us-w2.wpmucdn.com/u.osu.edu/dist/c/5162/files/2018/02/book4-1hsrbaz.pdf#page=66), de Gruyter, 2000, pp. 366–368; summarizes results from U.-G. Gude's 1988 Dortmund dissertation (German National Library record [d-nb.info/890894809](https://d-nb.info/890894809); full dissertation text not independently verified here).
3. H.-L. Huang, L. Liao, H. Lu and C. Zhang, [Harrison center and products of sums of powers](https://arxiv.org/html/2210.03401), preprint version, §3.
4. D. Grimm, [Lower bounds for Pythagoras numbers of function fields](https://doi.org/10.4171/CMH/356), Comment. Math. Helv. 90 (2015), 365–375, Lemmas 3.3 and 3.8 and Remark 3.9.
5. W. Kucharz, [Generating ideals in real holomorphy rings](https://doi.org/10.1016/0021-8693(91)90123-P), J. Algebra 144 (1991), 1–7, Corollary 2.
6. The Stacks Project, [Algebraic Curves](https://stacks.math.columbia.edu/download/curves.pdf), sections on nonsingular models, genera of plane curves and Riemann–Hurwitz.
7. G. Bergman, [Lüroth’s theorem and some related results](https://math.berkeley.edu/~gbergman/grad.hndts/Luroth.pdf), argument for arbitrary constant fields.

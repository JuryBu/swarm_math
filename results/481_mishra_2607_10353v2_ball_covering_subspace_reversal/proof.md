# A cube section requiring more covering balls than its ambient space

## Abstract

The sphere of a four-dimensional real normed space can be covered by five
open balls missing the origin, although the sphere of a norm-one complemented
hyperplane requires six balls in its induced norm. More generally, for every
$1\le k<n$ the largest possible value of $b(Y)-b(X)$ over isometric
inclusions $Y\hookrightarrow X$ with $\dim X=n$ and $\dim Y=k$ is
$2k-n-1$, attaining both simultaneous finite minimum cardinalities in the
same rational polyhedral pair. The proof gives the covering balls explicitly.
For smooth ambient norms the difference is always $k-n$.

## 1. The construction

Write $b(E)$ for the minimum number of open balls in a real normed space $E$
which avoid $0$ and cover its unit sphere. The excluded origin may be on the
boundary of an open ball. In all our upper bounds below even the closures of
the covering balls avoid $0$. For a compact sphere, open and closed
origin-free covers have the same minimum: a finite open cover has a positive
uniform slack $\min_x\max_i(r_i-\|x-c_i\|)$ on the sphere, and a finite
closed cover with $r_i<\|c_i\|$ can be enlarged slightly.

**Theorem.** Let $1\le k<n$. Put $d=n+k$, $a=2/d$, and equip
$\mathbb R^n$ with the norm
\[
 N(x)=\max\left\{\max_{1\le j\le n}|x_j|,\ a\left|\sum_{j=1}^n x_j\right|\right\}.
\]
Let $X$ be this space and $Y=\mathbb R^k\times\{0\}^{n-k}$. Then
\[
       b(X)=n+1,\qquad b(Y)=2k.
\]
The coordinate projection onto $Y$ is contractive. In particular the maximum
signed gap $b(Y)-b(X)$ for fixed dimensions is $2k-n-1$.

The unit ball is the cube intersected with the two half-spaces
$|\sum x_j|\le d/2$. It is symmetric and convex, has interior, and is
bounded; its vertices are rational since the inequalities are rational.
As $ak<1$, restriction to $Y$ gives exactly $\|y\|_\infty$, not an
approximation. Moreover $N(Px)=\max_{j\le k}|x_j|\le N(x)$, and $P$
fixes $Y$.

## 2. The missing pair of facets

Take the following oriented linear forms:
\[
 f_j(x)=x_j\quad(1\le j\le n),\qquad f_0(x)=-a\sum_j x_j .
\]
Let $D=\{\pm f_j:0\le j\le n\}$. The norm is $\max_{g\in D}g(x)$,
so by polarity the dual ball is $\operatorname{conv}D$. Define the unit
vectors $z_j=e_j$ for $j>0$ and $z_0=-d(1,\ldots,1)/(2n)$. In every
case $f_i(z_i)=1$. At $z_j$ for $j>0$ every other signed form is at most
$a<1$; at $z_0$ the corresponding bound is $d/(2n)<1$. Thus $z_i$ is
smooth and $f_i$ is exposed, not merely a point of dual norm one.
By symmetry the same holds for $-f_i$. The positivity relation
\[
              d f_0+2\sum_{j=1}^n f_j=0
\]
has strictly positive coefficients. In particular, if all the $f_i$ are
nonpositive at $x$, all vanish and the coordinate forms give $x=0$.
This already proves the covering upper bound by the exposed-functional
criterion of Cheng, Cheng, and Shi [3, Corollary 2.8] (restated in
[2, Lemma 3.21]). Here are actual balls and a uniform proof.

Set $H=4n$, $W=d+2n=3n+k$. Use the $n+1$ centers $c_i=H z_i$, all
with radius $r=H-1/W$. Every center has norm $H$, so their closed balls
miss the origin. Write $w_0=d$ and $w_j=2$ for $j>0$. For every $x$
with $N(x)=1$, there exists $j\in\{0,\ldots,n\}$ such that either
$f_j(x)=1$ or $f_j(x)=-1$ (explicitly including the negative oblique
facet $f_0(x)=-1$). In the second case, for that $j\in\{0,\ldots,n\}$,
\[
       \max_{i\ne j} f_i(x)\ \ge\ w_j/(W-w_j)> 2/W
\]
by the displayed positivity relation and $w_j\ge2$. Choose $i$ with
$f_i(x)\ge2/W$. For the active row, $f_i(c_i-x)\le H-2/W<r$.
Every other signed row $g$ satisfies
\[
    g(c_i-x)\le H\max\{a,d/(2n)\}+1 \le H-1<r.
\]
Indeed $a\le2/3$, $H\ge8$, and $H(1-d/(2n))=2(n-k)\ge2$.
Thus $N(c_i-x)<r$. This argument treats the interiors of the facets and
all their common boundaries, not just the vertices of the polytope.

The two oblique faces $f_0=\pm1$ do not meet $Y$ at all, since
$|f_0(y)|\le ak<1$ on its unit ball. In particular this example does not
satisfy the face-intersection hypothesis of [2, Proposition 3.37].
Restriction sends the exposed form $f_0$ into the **interior** of the
dual ball of $Y$: its restricted dual norm is $ak$. This explains why
simply restricting the ambient covering functionals is not enough.

## 3. Sharpness and historical scope

For a ball $B(c,r)$ excluding $0$, let $h$ be any norm-one supporting
functional at $c$. If $u\in B(c,r)$ then
$h(u)\ge\|c\|-\|c-u\|>0$. For at most $n$ such functionals on an
$n$-dimensional space one can find a nonzero $u$ on which all are
nonpositive. If their rank is less than $n$, take a common kernel vector;
otherwise there are exactly $n$ independent equations, and one may solve
$h_j(u)=-1$ for all $j$. Normalization gives a missed sphere point.
Hence $b(X)\ge n+1$ in every norm [1].

On $\ell_\infty^k$ choose a coordinate $j$ with $|c_j|=\|c\|_\infty$.
The entire ball $B(c,r)$ lies in the half-space
$\operatorname{sgn}(c_j)u_j>0$. Of the $2k$ sphere points $\pm e_i$,
at most one belongs to that half-space. Therefore $b(Y)\ge2k$.
Conversely the balls centered at $\pm2e_i$ with radius $3/2$ cover:
choose a signed coordinate equalling $1$ at the target; its distance
to the corresponding center is exactly $1$. Thus $b(Y)=2k$ (compare
[3, Corollary 2.9]).

For completeness the universal upper bound $b(E)\le2\dim E$ follows
from the exposed-functional criterion [3, Corollary 2.8]. The exposed
points of a finite-dimensional compact convex body generate it as a
closed convex hull (Straszewicz's theorem and the extreme-point theorem).
Hence the exposed points of the dual ball span the dual; choose a basis
among them. The basis and its negatives positively separate all nonzero
vectors. Together with the preceding lower bound, this proves optimality
of $2k-(n+1)$, even when that maximum is negative.

Consequently strict reversal occurs for dimension pairs exactly when
$2k>n+1$. The first one is $(4,3)$, with norm
\[
      N(x)=\max\{\|x\|_\infty,(2/7)|x_1+x_2+x_3+x_4|\}.
\]
The five centers are $16e_1,\ldots,16e_4,-14(1,1,1,1)$ and their
common radius is $239/15$. This answers Question 3.36 of [2]
affirmatively. Maximizing over proper subspaces in dimension $n\ge2$
gives $n-3$. The maximizers can all be taken to be hyperplanes. In fact
the single ambient choice $a=2/(2n-1)$ leaves all proper coordinate
sections cubic simultaneously, so it attains all fixed-rank maxima in
that dimension. This last assertion follows by taking $k=n-1$ in the
ambient construction and observing that $aj<1$ for every $j<n$.

Two classical points of comparison clarify the scope of this result.
First, Lin, Zhang, and Zhang [4] showed that an $n$-dimensional space
with $b(X)=2n-1$ admits a cubical hyperplane $Y$ with $b(Y)=2n-2$,
which goes in the opposite numerical direction ($b(Y)<b(X)$) at a
different ambient cardinality; here we realize simultaneous finite
minimum cardinalities $b(X)=n+1$ and $b(Y)=2k$ in a single isometric
inclusion. Second, Liu, Liu, Lu, and Zheng [5] established non-heredity
of the *countable* ball-covering property for norm-one complemented
subspaces in infinite dimensions, whereas every finite-dimensional
space already has a finite ball covering and the issue here is exact
finite-cardinality reversal. A separate Chinese-language single-author
article by L. Lin [6] on $n$-dimensional normed spaces with $b(X)=n+1$
was identified bibliographically without full-text verification; we make
no claim of global historical priority beyond the verified sources cited
here.

## 4. Why smoothing destroys the gap

If $X$ is smooth, a norm-one supporting functional at a nonzero
$y\in Y$ extends by Hahn--Banach to a supporting functional at $y$
in $X$. Uniqueness in $X$ forces uniqueness in $Y$. Thus $Y$ is smooth.
In a smooth real space of dimension $m$, each unit dual functional is
exposed: it attains its positive norm at a unit vector, where the
supporting functional is unique. Normalize any dual basis and the negative
of its sum to obtain $m+1$ exposed forms which positively separate points.
The exposed-functional criterion [3, Corollary 2.8] and the lower bound
yield $b=m+1$ (also [1]). It follows that smooth ambient norms always
give $b(Y)-b(X)=k-n$, including any smooth approximation whatsoever to
the polytope. For $k\ge2$ an exactly cubic section of such a norm is
impossible. This concerns the norm on the primal space, not smoothness
of its dual.

## References

1. L. Cheng, *Ball-covering property of Banach spaces*, Israel J. Math.
   156 (2006), 111-123. DOI: 10.1007/BF02773827.
2. A. Mishra, K. Paul, D. Sain and S. Sohel, *On the Ball Covering
   Property of L(X,Y)*, arXiv:2607.10353v2, 2026.
3. L. Cheng, Q. Cheng and H. Shi, *Minimal ball-coverings in Banach spaces
   and their application*, Studia Math. 192 (2009), 15-27.
   DOI: 10.4064/sm192-1-2.
4. L. Lin, W. Zhang and Z. Zhang, *On the ball-covering property of
   finite-dimensional normed spaces* (in Chinese), J. Math. Study 41(4)
   (2008), 407-415.
5. J. Liu, Z. Liu, L. Lu and B. Zheng, *On the ball-covering property
   of Banach spaces*, J. Funct. Anal. 283 (2022), 109502
   (arXiv:2111.04921). DOI: 10.1016/j.jfa.2022.109502.
6. L. Lin, *Properties of n-dimensional normed spaces with minimal ball
   covering number n+1* (in Chinese), J. Huaibei Coal Ind. Teachers Coll.
   (Nat. Sci. Ed.) 29(1) (2008), 18-22.

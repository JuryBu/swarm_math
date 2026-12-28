# A mixed-moment obstruction for the affine Bernstein coefficients of Askey--Wilson polynomials

## Abstract

For a polynomial expanded in the Bernstein basis, multiplying its control ordinates by the corresponding equally spaced abscissae reconstructs a polynomial with a simple derivative correction. We use this identity to transport orthogonality to the index set. If the control ordinates of an orthogonal basis form a discrete orthogonal system there, the degree-one and degree-two columns must satisfy a scalar moment identity independent of the Bernstein degree. For the Askey--Wilson family this scalar is generically nonzero. Consequently, on one generic parameter set, the proposed discrete representation is impossible simultaneously in every degree at least two. This proves Conjecture 4.6 in the second version of Area's paper. The obstruction already detects the distinction, in degree two, between a functional on prescribed nodes and an unrestricted Favard functional.

## 1. The two measures

Write $\Pi_n=\mathbb C[x]_{\le n}$. Fix $u<v$, set $t=(x-u)/(v-u)$, and define
\[
 B^n_k(x)={n\choose k}t^k(1-t)^{n-k},\qquad
 s_k=u+(v-u)k/n,\qquad
 f=\sum_{k=0}^n C^n_k(f) B^n_k .
\]
Unless otherwise specified, $[u,v]=[-1,1]$. In Area [1] the affine spectral coefficients are $A^{\rm sp}_k(n,m)=C^n_k(p_m)$, where $p_m$ is the Askey--Wilson polynomial. They are not the connection coefficients for the generalized-power basis. The latter has its own orthogonality theory. Classical Jacobi coefficients are characterized by a Hahn system with specified weights [3]; here the candidate weights are not specified in advance.

A finite quasi-definite orthogonal family on distinct nodes $\xi_0,\ldots,\xi_n$ means polynomials $P_m$ of degree $m$, $0\le m\le n$, mutually orthogonal with nonzero squared norms for
\[
 [F,G]=\sum_{k=0}^n w_kF(\xi_k)G(\xi_k).
\]
Weights may be complex; no positivity or conjugation is assumed. Equivalently, the functional on the algebra of functions on the nodes is quasi-definite through degree $n$. Infinite quasi-definiteness of a measure on finitely many points is neither possible nor required.

**Theorem 1.** For generic Askey--Wilson parameters, simultaneously for every $n\ge2$, there are no such nodes, nonzero factors $\kappa_k$, and polynomials $P_m$ with
\[
 C^n_k(p_m)=\kappa_k P_m(\xi_k)\qquad(0\le k,m\le n).
\]
The assertion holds on the complement of a proper algebraic exceptional set, in the natural domain of definition of the family. For each prescribed $q\in(0,1)$, the exceptional set in the four remaining parameters is proper. Both statements hold for any fixed Bernstein interval, in particular the interval $[-1,1]$ used for the spectral basis.

The theorem concerns an entire column family at each $n$, not the degree of a single interpolant. Indeed, the identity
\[
 C^n_k(t^j)=\frac{{k\choose j}}{{n\choose j}}\quad(0\le j\le n)
\]
follows from the factorial moments of the binomial expansion. Thus for every $f$ of exact degree $j\le n$, its ordinates are already the values of a polynomial of exact degree $j$ in $k$. The point at issue is the existence of *one functional on those nodes*.

## 2. A necessary scalar identity

Let $p_0=1$ and $p_1(x)=\lambda(x-\beta)$ with $\lambda\ne0$. Suppose the proposed representation holds. The constant column is identically one; since $P_0$ is a nonzero constant, all factors $\kappa_k$ coincide. The linear column is $p_1(s_k)$, so the nodes $\xi_k$ are an affine image of the $s_k$. In particular, allowing a change of nodes or a nonconstant diagonal rescaling offers no extra freedom. Since the squared norm of $P_0$ is nonzero, normalize the masses so $\sum_k w_k=1$. The columns $C^n_k(p_m)$ must then be pairwise orthogonal under the same weights.

On $\Pi_n$ define $T_n(f)=\sum_k w_k C^n_k(f)$. Orthogonality to the constant gives $T_n(p_0)=1$ and $T_n(p_m)=0$ for $1\le m\le n$. If $L$ is the original orthogonality functional normalized by $L(1)=1$, then $T_n=L$ on $\Pi_n$ whenever $p_0,\ldots,p_n$ span $\Pi_n$. In that case the weights themselves are forced:
\[
 w_k=T_n(B^n_k)=L(B^n_k).
\]
In the argument below it is enough that $T_n=L$ on $\Pi_{\min(n,3)}$; this only uses the first few columns, uniformly in $n$.

Differentiate a single Bernstein basis polynomial. Multiplying by $(x-u)(v-x)$ clears denominators, yielding
\[
 (x-u)(v-x)(B^n_k)'=n(s_k-x)B^n_k.
\]
This polynomial identity holds at the endpoints as well. Summing with coefficients $C^n_k(f)$ gives
\[
 \sum_k s_k C^n_k(f)B^n_k(x)
 =xf(x)+\frac{(x-u)(v-x)}{n}f'(x).                     \tag{1}
\]
The right side has degree at most $n$, even when $\deg f=n$: the terms of degree $n+1$ cancel. This cancellation matters for $n=2$.

Apply (1) with $f=p_2$ and subtract $\beta p_2$. The reconstructed polynomial has degree at most $\min(n,3)$. Its $T_n$ value, times $\lambda$, must vanish by orthogonality of the first two nonconstant columns. On the other hand, $L((x-\beta)p_2)=0$ by the original orthogonality. It follows that
\[
 \sum_k w_k C^n_k(p_1)C^n_k(p_2)
 =\frac{\lambda}{n}\,D_{u,v},\qquad
 D_{u,v}:=L\big((x-u)(v-x)p'_2(x)\big).                 \tag{2}
\]
In (2) it suffices to impose the constant-column conditions before testing the left side. Hence $D_{u,v}\ne0$ excludes even a normalized diagonal orthogonalizing form, not just a positive one.

For clarity about algebraic parameters, define $L$ through degree three by $L(1)=1$, $L(p_j)=0$ for $1\le j\le3$. These conditions uniquely determine its moments by triangular elimination whenever the three leading coefficients are nonzero. For Askey--Wilson polynomials, their normalized positive orthogonality functional [2] realizes these moments on a real open set inside $0<q<1$, $|a|,|b|,|c|,|d|<1$. There $L(xp_2)=0$. The latter is consequently a rational identity in the parameters and continues wherever the low-degree expressions are regular. No existence statement for a positive measure at complex parameters is used. For $n=2$, one compares $T_n$ and $L$ only after the cubic terms have cancelled; one never applies $T_2$ to a cubic in isolation.

## 3. Nonvanishing in the Askey--Wilson family

We use the normalization in [1, equation (9)]. With $x=(z+z^{-1})/2$, $(h;q)_j=\prod_{i=0}^{j-1}(1-hq^i)$ and the multi-argument product convention, it is
\[
 p_m=a^{-m}(ab,ac,ad;q)_m
 \sum_{j=0}^m
 \frac{(q^{-m},abcdq^{m-1};q)_j\,q^j}
 {(ab,ac,ad,q;q)_j}
 \prod_{i=0}^{j-1}(1-2aq^i x+a^2q^{2i}).
\]
In particular the low-degree coefficients, normalized moments and scalar $D_{u,v}$ are rational functions. It remains to exhibit nonvanishing.

Take $b=c=d=0$, retaining $a\ne0$. In this specialization the continuous big $q$-Hermite recurrence is
\[
 p_0=1,\quad p_1=2x-a,\quad
 p_{j+1}=(2x-aq^j)p_j-(1-q^j)p_{j-1}.
\]
Only $j=1,2$ are needed, and these two instances follow immediately by expanding the displayed finite sum. In particular
\[
 p_2=4x^2-2a(1+q)x+a^2q-1+q.
\]
Write $b_0=a/2$, $b_1=aq/2$ and $g_1=(1-q)/4$, the first two diagonal and first subdiagonal monic recurrence coefficients. Normalized moments are
\[
 L(x)=b_0,\qquad L(x^2)=b_0^2+g_1,\qquad
 L(x^3)=b_0^3+(2b_0+b_1)g_1 .
\]
For example, these follow by expanding $x^j$ in the monic basis and taking its constant-basis coefficient. Substitution gives
\[
 \begin{split}
 L(p'_2)&=2a(1-q),\\
 L(xp'_2)&=(1-q)(a^2+2),\\
 D_{-1,1}&=\tfrac12 a(1-q)(1-q-a^2).
 \end{split}                                               \tag{3}
\]
At $a=q=1/2$ the last scalar equals $1/32$, and $\lambda=2$. Thus the incompatible inner product is $1/(16n)$ for every $n\ge2$.

This specialization proves a rational function is nonzero; it is not a claim that vanishing parameters are generic. For another certificate wholly inside the positive parameter domain, at $(a,b,c,d,q)=(1/2,1/3,1/5,1/7,1/2)$ one finds
\[
 p_1=-23/21+(209/105)x,\qquad
 p_2=12713/35280-(66621/19600)x+(351541/88200)x^2 .
\]
Triangular elimination using $p_3$ gives $D_{-1,1}=98369/1024100$, so (2) equals $98369/(514500n)$. Either computation proves joint generic nonvanishing. More explicitly, discard the zero sets of the low-degree denominators, the leading coefficients used in triangular elimination, and the numerator of $D_{-1,1}$. Their product after clearing denominators is a single nonzero polynomial, independent of $n$. This proves the simultaneous assertion, not just one open set for each degree.

For a prescribed interval, subtract the standard-interval expression:
\[
 D_{u,v}=D_{-1,1}+(u+v)L(xp'_2)-(1+uv)L(p'_2).
\]
On the same special family, (3) shows that this is a cubic in $a$ with leading coefficient $-(1-q)/2$. It is not identically zero for any fixed $0<q<1$. One may take $0<|a|<1$ away from its finitely many roots and then perturb $b,c,d$ away from zero. This proves fixed-$q$ genericity, including for the standard interval, and completes the proof. No assertion is made that one parameter set works for every simultaneous choice of endpoints.

## 4. Why degree two is not an exception

At the first specialization above, $n=2$ and $s=(-1,0,1)$. The degree-one and degree-two control columns and normalized forced masses are
\[
 c_1=\tfrac12(-5,-1,3),\quad c_2=\tfrac18(41,-35,17),
 \quad w=\tfrac1{64}(11,26,27).
\]
The first two weighted column means are zero, but $\sum_k w_k c_{1,k}c_{2,k}=1/32$. Alternatively the matrix with rows $c_1,c_2,c_1c_2$ (entrywise product in the last row) has determinant $1$. There is no nonzero row of masses satisfying all three orthogonality conditions.

Interpolation alone has no such obstruction. The monic interpolants in $s$ are
\[
 Q_1=s-1/4,\qquad Q_2=s^2-3s/16-35/64
 =(s+1/16)Q_1-17/32.
\]
One can continue this positive-subdiagonal recurrence to an unrestricted Favard family. Its functional cannot be supported on $-1,0,1$: a functional on those three nodes also has to annihilate all multiples of $s(s^2-1)$. The existence of the unrestricted extension is therefore consistent with Theorem 1.

Genericity cannot be replaced by universality. For example, on the symmetric Bernstein interval $[-1,1]$, real parameters in opposite pairs $(a,-a,c,-c)$ with $|a|,|c|<1$ give an even Askey--Wilson weight. In degree two the linear column is odd and the quadratic column is even in $s$. The masses $L(B^2_k)$ are positive and symmetric. Constant-column orthogonality follows from reconstruction; the remaining cross term vanishes by parity. The distinct-degree interpolants have positive squared norms. This is a special parameter locus, not a counterexample to generic nonorthogonality. At the lower cutoff $n=1$, two distinct nonzero endpoint values $z_0,z_1$ of $p_1$ admit weights proportional to $(z_1,-z_0)$, orthogonalizing the constant and linear columns with nonzero norms. Thus the cutoff in the theorem is sharp.

## References

[1] I. Area, "Bernstein-type bases on q-quadratic lattices and Askey--Wilson/q-Racah connection coefficients," arXiv:2608.04802v2, 2026, Sections 2.3 and 4.2, Conjecture 4.6 (Conjecture 4.7 in v1). https://arxiv.org/abs/2608.04802v2

[2] R. Askey and J. Wilson, "Some basic hypergeometric orthogonal polynomials that generalize Jacobi polynomials," Memoirs of the American Mathematical Society 54 (1985), no. 319. https://doi.org/10.1090/memo/0319

[3] S. Waldron, "On the Bernstein-Bezier form of Jacobi polynomials on a simplex," Journal of Approximation Theory 140 (2006), 86-99. https://doi.org/10.1016/j.jat.2005.10.006

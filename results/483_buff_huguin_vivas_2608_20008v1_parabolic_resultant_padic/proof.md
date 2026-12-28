# Prime-power periods in the quadratic parabolic resultant

## Abstract

For the family $F_t(z)=tz(1-z)$ we determine the exact contribution of
an odd prime $p$ to the norm of the first resonant coefficient at a
primitive root of unity of order $p^r$. The key is to divide two
successive fixed-point polynomials before reducing to characteristic
$p$. Their orders in the special fiber differ by exactly $p^r$, so the
leading coefficient of the quotient is a local unit at $p$. A free cyclic
action on a finite ring gives the congruence of its norm.

## 1. The result

Write
$$
 F_t^{\circ n}(z)=t^n z\sum_{k\geq0}c_{n,k}(t)z^k,\qquad
 \alpha_n=\operatorname{Res}_t(\Phi_n(t),-c_{n,n}(t)),
$$
where $\Phi_n$ is the monic cyclotomic polynomial.
For a primitive $n$-th root $\xi$, the resultant is the field
norm $N_{\mathbb Q(\xi)/\mathbb Q}(-c_{n,n}(\xi))$.

**Theorem.** For every odd prime $p$, every $r\geq1$, and $n=p^r$,
$$
 v_p(\alpha_n)=p^{r-1},\qquad
 \alpha_n/p^{p^{r-1}}\equiv1\pmod {p^r}.
$$
In fact, writing $m=n/p$ and $\pi=1-\xi$, one has
$-c_{n,n}(\xi)\equiv-\pi^m\pmod {\pi^{m+1}}$.
This proves Conjecture 5.3 of Buff, Huguin and Vivas [1].
In [1], the valuation lower bound $v_p(\alpha_n)\ge\varphi(n)/(p-1)$ for
every prime $p\mid n$ is already established in Section 5.5
(Proposition 5.10), and the complete prime case $r=1$
($\alpha_p\equiv p\pmod{p^2}$) is proved in Section 5.6
(Proposition 5.16); the new content here is the exact valuation equality
and modulo-$p^r$ norm congruence for all higher prime powers $r\ge2$,
together with the signed local refinement modulo $\pi^{m+1}$.
The proof separates a characteristic-$p$ iteration calculation from an
elementary property of cyclotomic norms.

## 2. Two coefficients in the special fiber

Work over $\mathbb F_p$. Put $f(z)=z-z^2$ and
$q_s=1+p+\cdots+p^s$. Then
$$
 f^{\circ p^s}(z)-z=A_s z^{q_s+1}+O(z^{q_s+2}),
 \qquad A_s=(-1)^{s+1}.                                      \tag{1}
$$
This is the quadratic tangent-to-identity instance of the Main Lemma
of Lindahl and Rivera-Letelier [2, Section 3]. We include a proof
because the ratio of consecutive leading coefficients is useful here.

Let $g=z+a z^{q+1}+b z^{q+2}+O(z^{q+3})$, where $q\equiv1\pmod p$.
On series define $T(h)=h\circ g$ and $D=T-I$. Write
$$ D^k(z)=U_k z^{1+kq}+V_k z^{2+kq}+O(z^{3+kq}),\quad
 (U_0,V_0)=(1,0). $$
These expansions follow by induction: substitution minus the identity
raises the order of each positive-degree monomial by at least $q$.
With $d=1+kq$, the binomial expansion gives
$$
 U_{k+1}=daU_k,\qquad
 V_{k+1}=\left(db+\mathbf1_{q=1}\binom d2 a^2\right)U_k
           +(d+1)aV_k .                                       \tag{2}
$$
Only for $q=1$ can two substitutions of the first nonlinear term reach
the second tracked power. Since $d\equiv k+1$,
$U_{p-2}=(p-2)!a^{p-2}=a^{p-2}$ (the nonzero residues pair with their
inverses, giving $(p-1)!=-1$). At $k=p-2$, the $V_k$ term drops out;
at $k=p-1$, $d\equiv0$ and $\binom d2\equiv0$ since $p$ is odd.
Thus $U_p=0$ and
$$
 V_p=a^{p-1}\big(\mathbf1_{q=1}a^2-b\big).
$$
As $D^p=T^p-I$, this is the coefficient of $z^{pq+2}$ in
$g^{\circ p}-z$, with every lower coefficient zero. For $g=f$ it
equals $1$: here $q=1$, $a=-1$, $b=0$.

For the subsequent steps let $g=f^{\circ p^s}$, $q=q_s>1$, and write
$g=z+a z^{q+1}+b z^{q+2}+c z^{q+3}+O(z^{q+4})$. Because $f$ and
$g$ commute, their composites have the same coefficient at $z^{q+3}$.
In $f(g)=g-g^2$ this is $c-2b$ (the square of the nonlinear part
starts above degree $q+3$ since $q>1$). In $g(f)$ it is
$c-(q+2)b+\binom{q+1}{2}a$. Hence
$q b=\binom{q+1}{2}a$, or $b=a$ in $\mathbb F_p$.
Formula (2) now changes $a$ to $-a^p=-a$, and the new exponent is
$pq_s+2=q_{s+1}+1$. Together with $A_0=-1$, this proves (1).

## 3. The adjacent-iterate quotient

Let $O=\mathbb Z[\xi]$, $K=\mathbb Q(\xi)$, and set
$G=F_\xi^{\circ m}$. The quotient
$$
 H(z)=\frac{G^{\circ p}(z)-z}{G(z)-z}
$$
is a polynomial over $O$: in $O[z]/(G(z)-z)$ one has $G(z)=z$,
and then also $G^{\circ j}(z)=z$ for every $j$. Thus there is no
division by a nonunit in forming the integral polynomial identity.

The polynomial $F_\xi^{\circ n}$ has multiplier $1$ and is not the
identity, since its degree is $2^n$. If its first term beyond $z$ is
$h z^k$, comparing degree $k$ in the two compositions with $F_\xi$
gives $\xi h=\xi^k h$. Hence $k\equiv1\pmod n$, so $k\geq n+1$.
In particular, $c_{n,j}(\xi)=0$ for $1\leq j<n$. On the other hand
$G(z)-z=(\xi^m-1)z+O(z^2)$ has order one over $K$. Thus $H$ has no
terms below $z^n$, and, putting $u=[z^n]H$, we obtain the exact identity
$$
 -c_{n,n}(\xi)=(1-\xi^m)u.                                    \tag{3}
$$
This is the prime-power instance of the dynatomic factorization in
[1, Section 5.5] (which gives the lower bound Proposition 5.10, while
Section 5.6 Proposition 5.16 settles $r=1$ via linearization derivatives).
For all $r\ge1$, the remaining factor $u$ can be determined directly in
the residue field without finding any of the linearization denominators.

Since $O/(\pi)=\mathbb F_p$ (evaluate $\Phi_n$ at $1$), reduction
turns $G$ into $f^{\circ m}$. Neither iterate difference in the
resulting quotient is zero, by (1). The order difference is
$q_r-q_{r-1}=p^r=n$, and the leading-coefficient ratio is
$A_r/A_{r-1}=-1$. Reducing the polynomial identity for $H$ therefore
gives
$$ u\equiv-1\pmod\pi.                                          \tag{4}$$

For completeness, write $e=(p-1)m$. The factorization
$p=\Phi_n(1)=\prod_{j\in(\mathbb Z/n)^\times}(1-\xi^j)$ shows
$v_\pi(p)=e$: each quotient $(1-\xi^j)/(1-\xi)$ reduces to the nonzero
residue of $j$. Also $N(\pi)=p$. Modulo $p$ the binomial identity
$1-(1-X)^m=X^m$ holds because $m$ is a power of the odd prime $p$. As $e>m$,
$1-\xi^m\equiv\pi^m\pmod{\pi^{m+1}}$. This and (3)-(4) prove the
local refinement. Since $\xi^m$ is a primitive $p$-th root, its
conjugates in $K$ run through the primitive $p$-th roots with
multiplicity $m$, giving $N(1-\xi^m)=p^m$ exactly.

## 4. The norm of a local unit

Here is an elementary norm principle. If $u\in O$ is a local unit at
$(\pi)$ (i.e. has nonzero residue modulo $\pi$), then $N(u)>0$,
$p\nmid N(u)$ and $N(u)\equiv1\pmod n$. Positivity follows from conjugate
pairing. Moreover $O/pO\cong\mathbb F_p[X]/((X-1)^e)$, by
$\Phi_n(X)=\sum_{j=0}^{p-1}X^{mj}$, so $u$ acts invertibly modulo
$p$. Its multiplication determinant $N(u)$ is consequently prime to
$p$.

Now $O/uO$ has $N(u)$ elements by the determinant-index formula.
On its additive group multiplication by $\xi$ defines an action
of the cyclic group of order $n$. For $0<k<n$, the order of $\xi^k$
is $p^j$ for some $j\geq1$, and
$N(1-\xi^k)=\Phi_{p^j}(1)^{[K:\mathbb Q(\xi^k)]}$ is a power of $p$.
The product of all the other conjugates supplies an integral multiple
of $1-\xi^k$ equal to that power of $p$. Since multiplication by $p$
is invertible on the finite group $O/uO$, so is multiplication by
$1-\xi^k$. Thus no nonzero class is fixed by $\xi^k$; all nonzero
orbits have size $n$. Counting them proves the principle, including
the case $N(u)=1$. Finally (3) yields
$\alpha_n=p^mN(u)$, and (4) allows us to apply the principle. This
proves both claims of the theorem.

## References

1. X. Buff, V. Huguin and L. Vivas, *An arithmetic approach to parabolic
   multiplicity in complex dynamics*, arXiv:2608.20008v1 (2026),
   Sections 5.5 and 5.6, Proposition 5.10, Proposition 5.16, and Conjecture 5.3.
2. K.-O. Lindahl and J. Rivera-Letelier, *Generic parabolic points are
   isolated in positive characteristic*, arXiv:1501.03965v2 (2016),
   Section 3, Main Lemma.

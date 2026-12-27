# A single-pole theorem for the harmonic coefficients of the quicksilver expansion of $q$-Painlevé II

## Abstract

Conditional on a coefficientwise regular formal bimodal quicksilver expansion of $q$-Painlevé II, we prove that the harmonic coefficients have polynomial-geometric tails at every algebraic grade $j\ge 0$, beginning at $m\ge j+1$, with explicit leading coefficient and generic boundary obstruction at $m=j$ on both harmonic rays. We obtain this by solving the recurrence for the forward iterate in an intermediate harmonic coordinate in which both earlier iterates are Laurent polynomials at each grade. Their leading factors produce two candidate nonzero poles; one pole tends to the origin as one amplitude goes to zero with the other fixed and nonzero, and coefficientwise regularity in that limit eliminates its entire principal part at every grade. The remaining pole is the expansion of a single moving simple pole, while a scaling at infinity determines the diagonal jump at $m=j$ exactly. Section 6 gives a finite rational reconstruction of the coefficients of any such regular formal solution; these are statements about formal expansions and neither establish existence/convergence of a two-parameter analytic family nor prove consistency of every unused compatibility equation or regularity of every reconstructed rational expression.

## 1. The formal problem

Consider the $q$-Painlevé II equation of Holroyd [1, §1, (1.1)]
$$f(qt)f(t/q) = \frac{a(1+tf(t))}{f(t)(f(t)+t)},\qquad p=q^2,\quad |q|>1,\quad a\neq 0.$$
Write $\epsilon=t^{-1}$, $w=\epsilon^2$, and $u=-tf$. Along the orbit the phase variable satisfies $Z(qt)=qa\sigma t^2 Z(t)$. The bimodal quicksilver expansion [1, §3, (3.1)–(3.4)] is
$$u = -\sum_{m\in\mathbb Z,\ \ell\ge 0} c_{m,\ell}\,\epsilon^{3|m|+2\ell-2} Z^m,\qquad d_\ell = c_{0,\ell},\quad d_0=0,\quad k_1=c_{1,0},\quad k_2=c_{-1,0}.$$
Set $d=d_1$ and $\kappa=a k_1 k_2$. On the selected phase branch [1, Proposition 3.2, (3.8)–(3.12)], $\sigma=d^{-2}$, $\kappa=d^3(d+1)$, and $d(0)=-1$, so $d+1$ is a local uniformizer for the limit $\kappa\to 0$ (where one amplitude tends to zero with the other fixed and nonzero). We work under the conditional regular-branch hypothesis of [1, §3]: at fixed nonzero $k_1$, each coefficient $c_{m,j}$ is a regular analytic germ or formal power series in $\kappa$ at $\kappa=0$ (and symmetrically at the reflected endpoint with $k_2\neq 0$ fixed). Intermediate rational manipulations take place in the fraction field of these germs; rational statements specialize wherever denominators are nonzero, and removable limits are interpreted coefficientwise. Merely $C^\infty$ dependence with finite endpoint values is not the hypothesis used here.

For $m\ge 1$, set
$$r = -\frac{p k_1 d}{a},\qquad h_{m,j} = c_{m,j} r^{-m},\qquad g = -\frac{a}{pd},\qquad s = \frac{ap+1+2d(p^2+1)}{1-p}.$$
Reflection interchanges $(k_1,k_2)$, inverts $p\leftrightarrow p^{-1}$, and fixes $a,\kappa,\sigma$. Holroyd's leading-grade result [1, Proposition 3.2] proves $h_{m,0}=g$ for all $m\ge 1$ (while [1, Proposition 3.4] checks formal displaced-pole compatibility through grades $j=1,2$, and [1, Appendix A, (A.1)–(A.2)] lists calculated formal coefficients for low grades with $c_{2,2}$ explicitly omitted).

**Theorem.** *For every coefficientwise regular formal solution as above and every algebraic grade $j\ge 0$, there exists a polynomial $T_j$ of degree at most $j$ such that $h_{m,j} = T_j(m)$ for all $m\ge j+1$. Moreover,*
$$[m^j] T_j = \frac{g}{j!}\left(\frac{s}{g}\right)^j,\qquad h_{j,j} - T_j(j) = -g\left[p\left(d+\frac{pd^2}{a}\right)\right]^j, \tag{1}$$
*with the convention $h_{0,0}=0$ in the second identity. Both the degree $j$ and the onset threshold $M_j=j+1$ are sharp over the generic parameter field, and the reflected statements hold for negative harmonics $m\le -(j+1)$.*

This resolves the coefficient conjecture [1, Conjecture 3.3 (`conj:polynomial-corrections`)] for all grades $j\ge 0$ within the regular formal bimodal branch. On the special locus $s=0$ the polynomial degree drops; on $a=-pd$ the diagonal jump at $m=j$ ($j\ge 1$) vanishes and the polynomial tail extends back to $m=j$.

## 2. The intermediate coordinate

Write $r_- = -k_2 d/(ap)$, $b = pd^2/a$, $T = \kappa d^2/a^3$, and define
$$z = -\frac{k_1\epsilon Z}{d},\qquad A = u(t),\qquad B = u(t/q),\qquad G = -\frac{w}{p}u(qt).$$
With $x_\pm = r_\pm \epsilon^3 Z^{\pm 1}$ ($r_+=r$), we have $x_+ x_- = T w^3$. Direct substitution of $Z(qt)=qa\sigma t^2 Z$ yields the argument table:

| Iterate | Algebraic scale | Positive argument | Negative argument |
|:--|:--|:--|:--|
| $qt$ | $w/p$ | $z$ | $T(w/p)^3/z$ |
| $t$ | $w$ | $bwz$ | $(T/b)w^2/z$ |
| $t/q$ | $pw$ | $pb^2 w^2 z$ | $Vw/z$, $V=Tp^2/b^2=d(d+1)/a$ |

Hence at each grade $i\ge 0$, the coefficients $A_i=[w^i]A$ and $B_i=[w^i]B$ are Laurent polynomials in $z$: in $A_i$, $z^m$ ($m>0$) draws from grade $i+1-m$ and $z^{-m}$ from grade $i+1-2m$ (with the two weights interchanged in $B_i$). Therefore
$$\deg_\infty A_i \le i+1,\qquad \deg_\infty B_i \le \lfloor (i+1)/2\rfloor,$$
where $\deg_\infty$ denotes the maximal exponent of $z$. Each $G_j=[w^j]G$ has finite negative Laurent principal part at $0$ (down to $-\lfloor j/3\rfloor$), constant term $p^{-j}d_j$, and coefficient $[z^m]G_j = p^{-j}h_{m,j}$ for all $m\ge 1$.

Clearing denominators in $q$-Painlevé II gives $w u(qt) AB(1-wA) = a(A-1)$, which is *linear* in $G$:
$$G = -\frac{a}{p}\frac{A-1}{AB(1-wA)}. \tag{2}$$
At leading order $w^0$,
$$A_0 = d(z-1),\qquad B_0 = -\frac{d(z-\beta)}{z},\qquad \beta = \frac{d+1}{d},\qquad G_0 = \frac{gz}{1-z},$$
because $A_0-1 = d(z-\beta)$ cancels the factor $z-\beta$ in $B_0$ identically at order zero.

## 3. Elimination of the coalescing pole

By formal series division in (2), each $G_j(z)$ is a rational function of $z$ whose only possible finite poles lie at $0$, $1$, and $\beta$ (with $1-\beta=-1/d\neq 0$ generically). Near $z=1$, both $B_0$ and $1-wA$ are units while $A_0$ vanishes simply; expanding $A^{-1}=A_0^{-1}\sum_{n\ge 0}[-(A-A_0)/A_0]^n$ shows that every order-$j$ summand has pole order at $z=1$ at most $j+1$ (using Cauchy products of profiles, never pointwise multiplication of harmonic sequences).

Suppose for contradiction that $G_j$ has a nonzero principal part at $z=\beta$. Partial-fraction expansion over the germ fraction field gives, for all sufficiently large $m$,
$$[z^m] G_j = U(m) + \beta^{-m} W(m),$$
with polynomials $U,W$ and $W\neq 0$ (a pole of order $h$ contributes a nonzero degree-$(h-1)$ term). The $(d+1)$-adic valuations of $U(m)$ are bounded below uniformly in $m$. Letting $\nu$ be the minimal $(d+1)$-adic valuation among the coefficients of $W$, reducing $(d+1)^{-\nu} W(m)$ modulo $d+1$ yields a nonzero polynomial over a characteristic-zero field, so $v_{d+1}(W(m))=\nu$ for all but finitely many positive integers $m$. Since $v_{d+1}(\beta)=1$, we obtain $v_{d+1}([z^m]G_j)=\nu-m\to-\infty$ along all large $m$, contradicting coefficientwise regularity of $p^{-j}h_{m,j}$ as $d+1\to 0$ at fixed nonzero $k_1$ (where $r$ is a unit). Hence the entire principal part of $G_j$ at $\beta$ vanishes identically at every grade $j\ge 0$. Stripping the finitely many negative powers at $0$ leaves a rational function with its sole finite pole at $z=1$ of order at most $j+1$.

## 4. Infinity and the exceptional diagonal

The degree bounds $\deg_\infty A_i \le i+1$ and $\deg_\infty B_i \le \lfloor(i+1)/2\rfloor$ imply $\deg_\infty G_j \le j$: $A^{-1}$ starts at degree $-1$, every $A_i/A_0$, $B_i/B_0$ ($i\ge 1$), and $[w^i](wA)$ has degree at most $i$, and formal inversion and multiplication in (2) preserve this slope bound. Consequently, after stripping negative powers at $0$, $G_j(z)$ decomposes as a polynomial of degree at most $j$ plus a proper rational function with denominator $(1-z)^{j+1}$. Because a proper fraction with denominator $(1-z)^{j+1}$ has Taylor coefficients polynomial in $m$ of degree at most $j$ for all $m\ge 0$, the polynomial part affects only $0\le m\le j$, proving $h_{m,j}=T_j(m)$ (equivalently $(S_m - r I)^{j+1} c_{m,j}=0$) for all $m\ge j+1$.

To evaluate the exact boundary jump at $m=j$, rescale $w=yv$, $z=v^{-1}$ and extract $[v^0]$ (a multiplicative homomorphism on the subalgebra of slope-bounded series). From the argument table,
$$[v^0](wA) = \frac{dy}{1-by},\qquad [v^0]B = -d(1-by),$$
while $vA$ has constant term $d/(1-by)$ (a unit in $y$), so $A^{-1}=O(v)$. Rewriting (2) as $-a(1-A^{-1})/[pB(1-wA)]$ gives
$$\sum_{j\ge 0} [z^j]_\infty G_j\,y^j = \frac{-g}{1-(b+d)y}. \tag{3}$$
Neither the negative Laurent part nor the proper fraction contributes a nonnegative power at infinity, so $p^j[z^j]_\infty G_j$ equals $h_{j,j}-T_j(j)$, proving the second formula in (1).

## 5. The highest power of the harmonic number and symbolic grade-one check

Since $A_0'(1)=d\neq 0$, formal implicit division yields a unique simple root $z_*(w) = 1 - (A_1(1)/d)w + O(w^2)$ of $A(w,z)=0$ near $(0,1)$, where all other factors in (2) are units. Factoring $A=(z-z_*)U$ and subtracting the local residue yields $G = (\text{regular at }z=1) + C(w)/(1-z/z_*(w))$ with $C(0)=g$. Expanding $g\,z_*^{-m}$ in $w^j$ by the binomial theorem shows that the sole degree-$j$ term in $m$ has coefficient
$$[m^j] T_j = \frac{g}{j!}\left(\frac{p A_1(1)}{d}\right)^j.$$

Rather than treating the grade-one calculated values of [1, Appendix A, (A.1)] as unproved infinite-harmonic premises, we establish the two grade-one inputs symbolically directly from (2). Writing $D = d^2(2+3d)/a$ and $U(P) = Pd(a+1+d(P+3))/[a(P-1)]$, the argument table at order $w^1$ gives
$$A_1(z) = -D + d U(p) z + db z^2 + \frac{d^2(1+d)}{az},\qquad B_1(z) = -pD + \frac{(d+1)p U(1/p)}{z} + dbz + \frac{d(1+d)^2}{az^2}.$$
Differentiating (2) at $w^1$ yields $G_1 = G_0 A_0 - (a/p)\{A_1/(A_0^2 B_0) - (1-1/A_0)B_1/B_0^2\}$. Exact rational simplification in $\mathbb Q(p,a,d,z)$ verifies simultaneously:
1. the $\beta$-residue cancellation $A_1(\beta) + \beta B_1(\beta) = 0$ (and its reflection under $p\mapsto 1/p$),
2. the first-harmonic matching and full rational grade-one profile
$$G_1(z) = \frac{1}{p}\left(d + g U(p) z + \frac{(p+1)d\,z^2}{1-z} + \frac{s\,z^2(2-z)}{(1-z)^2}\right),$$
3. and the exact identity $p g A_1(1)/d = s$ (reproducing $d_2=D$ and $c_{1,1}/k_1=U(p)$ in [1, Appendix A] symbolically, while uniqueness follows from §6).

Substituting $p g A_1(1)/d = s$ completes the proof of (1). At $(p,a,d)=(4,3,-2)$ we have $s=55/3\neq 0$ and $b+d=10/3\neq 0$, certifying generic sharpness of both degree $j$ and onset $M_j=j+1$.

## 6. Finite rational reconstruction

Assuming lower grades (both rays) and $d_j$ are known at grade $j\ge 1$, set $D=d_{j+1}$, $u_1=c_{1,j}/k_1$, $v_1=c_{-1,j}/k_2$, and $P=p^j$. Form the provisional rational profile $K$ by zeroing $(D,u_1,v_1)$ in $A_j,B_j$ inside $L=AB(1-wA)$:
$$K = \frac{-a A_j/p - \sum_{i=1}^j L_i G_{j-i}}{L_0},$$
and analogously in the reflected chart. Because all lower $G_i$ lack a pole at $\beta$ while $L_0$ has a simple zero there, $K$ has at most a simple pole at $\beta$, and the exact correction is
$$G_j - K = \frac{az(-D + d u_1 z)}{p d^3(z-1)^2(z-\beta)} + \frac{az^2(-PD + (d+1)P v_1/z)}{p d^2(z-1)(z-\beta)}. \tag{4}$$
Setting $E = -pd^3\beta[z]K/a$, $\ell_+ = -pd\,\mathrm{Res}_\beta K/(a\beta)$, and $\ell_-$ analogously in the reflected chart, matching $[z]G_j = g u_1/P$ and enforcing $\mathrm{Res}_\beta G_j = 0$ on both rays gives the linear system
$$D + d(d+1)\left(\frac{u_1}{P} + Pv_1\right) = E,\quad -(1+\beta P)D + (d+1)(u_1+Pv_1) = \ell_+,\quad -\left(1+\frac{\beta}{P}\right)D + (d+1)\left(v_1+\frac{u_1}{P}\right) = \ell_-.$$
Eliminating gives $D = (\ell_+ - P\ell_-)/[(P-1)(1-\beta)]$, followed by $u_1+Pv_1$, $v_1$, and $u_1$, with generically nonzero denominators; moreover $\mathrm{Res}_\beta K = -\beta^{j+2}\Delta^{j+1}([z^{j+1}]K)/(\beta^{-1}-1)^{j+1}$ extracts the residue without factoring. All $96$ generic rational coefficients for $0\le j\le 5$, $0\le m\le 15$ (stored in `coefficients_0_5_by_0_15.json`) together with unshifted raw $q$-Painlevé II Laurent residuals, finite-difference annihilators, leading symbols, boundary jumps, and all printed entries of [1, Appendix A, (A.1)–(A.2)] (noting that $c_{2,2}$ is explicitly omitted in [1, Appendix A]) are independently verified in the companion pure-integer script `verify_qpainleve2_polynomial_geometric_tails.py`.

## Reference

[1] J. Holroyd, *Quicksilver Asymptotics and Pole Arrays for $q$-Painlevé II*, [arXiv:2610.27525v1](https://arxiv.org/abs/2610.27525v1), 20 October 2026 (§§1–4, Propositions 3.2 and 3.4, Conjecture 3.3, and Appendix A (A.1)–(A.2)).

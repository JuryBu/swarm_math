# Faithfulness of the mixed rank-two Shephard representation over a function field, and exceptional complex parameters

**Status.** Proof for the indeterminate parameter; the universal non-root-of-unity specialization statement is false. The complex exceptional set has an exact enumerable polynomial description, not a claimed terminating membership test. This note makes no priority claim.

## 1. Statement and source

Piedade, Scrimshaw and Tranchida [1, §6, Conjecture 6.6] ask whether their geometric representation is faithful in rank two when precisely one vertex has infinite order. Write the infinite generator as $A$ and the generator of order $p\ge2$ as $Y$, using the same letters for their matrices. An edge of finite length between distinct vertex labels must be even [1, §2.3]. An absent edge means $r=2$; the edge $r=\infty$ is also allowed. For the latter put $m=\infty$; otherwise put $r=2m$. An odd braid outside the definition conjugates its two generators by the alternating element, so does not give this mixed-order group.

**Theorem.** Over the function field of the displayed forms (equivalently, in the rational matrix model below), the representation is faithful for every such $p,r$. For complex $t\ne0$ not a root of unity:

1. For $r=2$, and also for $(m,p)=(2,2)$, every such specialization is faithful.
2. For all other pairs it is faithful at every transcendental $t$, and whenever $|t|$ is sufficiently large or sufficiently small (with an explicit bound below). Infinitely many algebraic non-roots of unity give unfaithful specializations for **each** such pair. In particular, for $r=p=4$ the positive golden ratio gives an actual linear kernel relation.
3. For $r=2$ (corresponding to $m=1$) every non-root specialization is already settled by §2 (so $E_{1,p}=\varnothing$). For every pair with $r\ne2$, the criterion in §5 describes precisely which non-root specializations fail, including on the unit circle. Its scope is set-theoretic and recursive enumeration on the negative side; it gives neither a finite search cutoff nor an assertion about discreteness of every faithful image.

The source defines the Burau action over a commutative coefficient ring, assuming enough coefficients for the mixed construction, not under the explicit hypothesis that a chosen complex number is transcendental. The comment about a parameter not being a root of unity concerns the central scalar, not injectivity of the projective quotient. We treat the potentially different readings separately.

## 2. Descent of the matrices

Let $i^2=-1$, $h=e^{\pi i/p}$, $q=h^2$, $\xi=e^{\pi i/m}$ (put $\xi=1$ if $m=\infty$), $a=\xi+\xi^{-1}$, $b=h+h^{-1}$ and $K=\mathbb Q(i,h,\xi)$. In this paragraph assume $r\ne2$. Put $s=-iht$ and $v=it/h$. In the mixed formula the replacements for sine and cosine of the infinite vertex angle are $(t+t^{-1})/2$ and $i(t-t^{-1})/2$. The symmetric off-diagonal pairing $H$ is the negative square root of
$$H^2=\frac{v+v^{-1}+a}{2(t+t^{-1})\sin(\pi/p)}.$$
This comes from the angle-difference cosine, not from setting $1/p_i=0$. In the matrix display of [1, §6] the upper and lower off-diagonals are $B=(1+t^2)H$ and $C=(1-q)H$. Using the minus sign of the earlier action-on-basis formula would change both off-diagonals and amounts to conjugation by a sign diagonal. Since $1-q=-2ih\sin(\pi/p)$, their product is
$$D=BC=s(v+v^{-1}+a)=t^2-q+sa.$$
Conjugation by $\operatorname{diag}(B,1)$ (i.e. $M\mapsto P^{-1}MP$) yields
$$A=\begin{pmatrix}-t^2&1\\0&1\end{pmatrix},\quad
Y=\begin{pmatrix}1&0\\D&q\end{pmatrix},\quad X=AY.$$
These are defined over $K[t,t^{-1}]$ and are conjugate to the source matrices over its function field with $H$ adjoined. This descent concerns the actual matrices, not just their determinants. At a non-root specialization $t$, $t+t^{-1}\ne0$ and $B\ne0$: if $v+v^{-1}=-a$, then $v=-\xi^{\pm1}$, forcing $t$ to be a root of unity. Thus this conjugation loses no parameter under consideration.

Now $Y^p=I$ since its distinct eigenvalues are $1,q$. Also $\det X=s^2$, $\operatorname{tr}X=sa$. For finite $m\ge2$, $U=s^{-1}X$ has distinct eigenvalues $\xi,\xi^{-1}$; hence
$$X^m=-s^m I=(YA)^m,$$
the second equality following from $YA=YXY^{-1}$. This proves the braid and fixes the otherwise ambiguous sign of the scalar. For $m=\infty$ there is no braid; $U$ has trace 2 and is not the identity (its upper-right entry is $q/s$). For $r=2$ use the source's *separate zero off-diagonal rule*, not the mixed radical. Its diagonal matrices give a faithful copy of $\mathbb Z\times C_p$ exactly when $-t^2$ has infinite multiplicative order.

## 3. The projective reduction

For $2\le m<\infty$, the substitution $x=AY$, $y=Y$ transforms the group presentation, with inverse substitution $A=xy^{-1}$, to
$$G=\langle x,y\mid y^p=1,\ [x^m,y]=1\rangle.$$
The element $c=x^m$ is central, has infinite order by the exponent homomorphism $x\mapsto1,y\mapsto0$ to $\mathbb Z$, and $G/\langle c\rangle=C_m*C_p$. This free product has trivial center, including $C_2*C_2$: by the reduced-word theorem the normalizer of either nontrivial factor is itself (remove the trailing syllable in that factor and conjugate a nonidentity factor letter); the two factors intersect trivially. Hence $Z(G)=\langle c\rangle$. When $m=\infty$, instead $G=\mathbb Z*C_p$ on $x,y$ and its center is trivial.

For a non-root $t$ or an indeterminate, the finite-$m$ central scalar $-s^m$ has infinite order. It follows that the linear map is faithful exactly if the projective map of the free product on $x,y$ is faithful. The converse deserves mention: if a lift of a nonidentity projective kernel element has scalar image, it is not central in $G$, so some commutator of this lift is a nonidentity element of the *linear* kernel. The same argument works for $m=\infty$ without a central quotient.

## 4. The character and the leading term

Use the generators $x,y^{-1}$ projectively. Their determinant-one lifts are $U=s^{-1}X$, $V=hY^{-1}$. Put $u=it$. Their ordered character is
$$\operatorname{tr}U=a,\quad \operatorname{tr}V=b,\quad
\operatorname{tr}(UV)=z=-(u+u^{-1}).$$
A convenient model with these traces is
$$P=\begin{pmatrix}a&-1\\1&0\end{pmatrix},\qquad Q=\begin{pmatrix}0&-u\\u^{-1}&b\end{pmatrix}.$$
The pairs are simultaneously conjugate over an algebraic closure for all the parameters in question. Indeed, a common invariant line would force the trace of their product to be $\xi h^{\pm1}+(\xi h^{\pm1})^{-1}$ (allowing inverse eigenvalue choices). Comparing with $z$ forces $u$ to be a root of unity. For either irreducible pair diagonalize the second matrix, whose eigenvalues $h,h^{-1}$ are distinct. The first and product traces uniquely specify the diagonal entries of the first matrix. Its determinant fixes the off-diagonal product; neither entry vanishes, so rescaling one basis vector matches both entries. This also proves the assertion when $a=2$.

Write $F_0=0,F_1=1,F_{j+1}=aF_j-F_{j-1}$, and $G_k$ for the same sequence with $b$. Set $F_{-j}=-F_j$. For finite $m$, $F_j=(\xi^j-\xi^{-j})/(\xi-\xi^{-1})$; for $m=\infty$, $F_j=j$. Thus $F_j\ne0$ for each nonidentity syllable $1\le j<m$ (all nonzero integers at infinity), and $G_k\ne0$ for $1\le k<p$. Direct powers give
$$P^j=\begin{pmatrix}F_{j+1}&-F_j\\F_j&-F_{j-1}\end{pmatrix},\qquad
Q^k=\begin{pmatrix}-G_{k-1}&-uG_k\\u^{-1}G_k&G_{k+1}\end{pmatrix}.$$
Every nontrivial conjugacy class of the free product is represented by a single factor syllable or, up to rotation, a cyclically reduced word $W=\prod_{d=1}^{L}P^{j_d}Q^{k_d}$. Single syllables have the correct projective order (at infinity $P$ is nonidentity unipotent). Each block has highest possible $u$-degree 1 with coefficient $-G_k(P^j e_1)e_2^T$. Multiplying these rank-one matrices and taking the trace gives the coefficient
$$[u^L]\operatorname{tr}W=(-1)^L\prod_{d=1}^L F_{j_d}G_{k_d}\ne0.$$
There is no other way to obtain degree $L$. In determinant one a scalar has trace $2$ or $-2$. Hence no mixed reduced word is scalar over the function field, or after any transcendental specialization. This proves the formal assertion, including the unbraided edge. The cyclic-word trace-degree principle for finite cyclic factors is classical [2,3]; the source-specific input here is the descent, character substitution, and central lift.

## 5. Complex fibers

### An exact enumerable exception set

Throughout §5 we restrict to $r\ne2$ (i.e. $2\le m\le\infty$); for the unlinked case $r=2$ ($m=1$), §2 already proves faithfulness for every non-root specialization, so we set $E_{1,p}=\varnothing$, and the reduced-word procedure below is applied only when $r\ne2$. In the ring $K[u,u^{-1}]$, compute $W$ for each of the cyclically reduced exponent sequences just specified using the two power displays. Remove powers of $u$ from the gcd of
$$W_{12},\quad W_{21},\quad W_{11}-W_{22}$$
and take the resulting monic polynomial $g_W\in K[u]$ (including 1). The three cannot all vanish identically, by §4. Let $E_{m,p}$ be the union of the zero sets of these explicit polynomials. For every non-root $t$, the specialization is faithful **if and only if** $it\notin E_{m,p}$. This follows from the normal form, the scalar test and §3, without a false inference from trace $\pm2$ to scalar. Each word contributes a finite set, so the bad parameters are a countable set of algebraic numbers. This criterion requires only cyclotomic Laurent arithmetic and may fail to terminate when trying to certify an individual *good* algebraic input by enumeration.

### A uniform exterior and interior region

Let $M\ge1$ bound the absolute values of $F_{j\pm1}/F_j$ and $G_{k\pm1}/G_k$ over the syllables above. Such an explicit finite maximum exists (for $m=\infty$ use 2 for the $F$ ratios). Put $R=4(M+1)$. On the projective coordinate $w$, each $P^j$ sends $|w|\ge R$ strictly into $|w|<R$, since its modulus is bounded by $(M|w|+1)/(|w|-M)$, also at infinity by a limit. For $|u|>4R(M+1)$ each $Q^k$ sends $|w|\le R$ strictly to $|w|>R$ or infinity: divide numerator and denominator by $G_k$ to bound their moduli below by $|u|-MR$ and above by $R/|u|+M$, respectively. Every mixed cyclically reduced word starting with $P^j$ and ending with $Q^k$ therefore sends the boundary of the disk strictly inside and cannot act trivially. Since $u$ and $u^{-1}$ give the same ordered character, irreducibility also gives faithfulness for $0<|u|<[4R(M+1)]^{-1}$. These are coarse but uniform explicit constants covering all mixed pairs (including $m=\infty$ and small orders), distinct from sharper classical exterior-region results for projective free-product character varieties: setting $\gamma=\operatorname{tr}[P,Q]-2=z^2-abz+a^2+b^2-4$, we see that $|\gamma|\to\infty$ as $|u|\to\infty$ or $|u|\to0$, and in the order range covered by Elzenaar–Gong–Martin–Schillewaert [6, Theorem 1.1 and §6] (for instance finite $m,p\ge3$, via $\rho(\rho-4\sin(\pi/m)\sin(\pi/p))=\gamma$) their results already yield bounded exceptional loci and discrete faithful exterior regions. Our role here is to combine a single uniform bound with the specific Shephard linear-lift decoupling of §3, without extrapolating [6] beyond its stated hypotheses.

**Overlap with the $B_3$ Burau family at $(m,p)=(2,3),(3,2)$.** For $(m,p)=(2,3)$ (and $(3,2)$ by swapping factors, since $\operatorname{tr}(PQ)=\operatorname{tr}(QP)$), the non-root faithfulness locus coincides with that of the reduced Burau representation of $B_3$ analyzed by Morier-Genoud–Ovsienko–Veselov [5, Theorems 1–2] (and refined in [6, §6, Corollary 6.5]). Explicitly, in $B_3$ put $S=\sigma_1\sigma_2$ and $R=\sigma_1\sigma_2\sigma_1$; modulo the center, $R$ and $S^{-1}$ have orders $2$ and $3$, while $RS^{-1}=S\sigma_1S^{-1}$ has Burau eigenvalue ratio $-\mu^{\pm1}$, so its determinant-one lift has trace squared $2-\mu-\mu^{-1}$. Matching $z^2=2-t^2-t^{-2}$ by setting $\mu=t^2$ aligns the three traces (the trace-$0$ lift may switch sign without changing the first two traces), so irreducibility in §4 gives projective equivalence; for non-root $\mu=t^2$ the central generator of $B_3$ acts by $\mu^3 I$, whence linear faithfulness on both sides is equivalent to the same projective faithfulness, even though $B_3$ and our group $G$ are distinct central extensions. The general mixed pairs $(m,p)\notin\{(2,3),(3,2)\}$ are not resolved by this specialization.

### Infinitely many non-root failures, and the one dihedral exception

For $(m,p)=(2,2)$, mixed cyclically reduced words are powers of $PQ$. Its eigenvalues are $-u,-u^{-1}$, with non-torsion ratio for non-root $t$. Thus all these specializations are faithful.

For every other $(m,p)$ in §4 at least one of $a,b$ is nonzero. The determinant-one commutator $J=[P,Q]$ has trace
$$\kappa=a^2+b^2+z^2-abz-2.$$
This is the elementary Fricke identity (substitute $P^{-1}=aI-P$, $Q^{-1}=bI-Q$ and apply Cayley–Hamilton). Choose $\kappa_n=-2\cos(\pi/n)$ for large integers $n$. The discriminant of the quadratic for $z$ tends to
$$a^2b^2-4a^2-4b^2=(4-a^2)(4-b^2)-16<0.$$
Consequently its two roots are nonreal, while $u$ of modulus 1 would give real $z$. Solving $u+u^{-1}=-z$ thus gives algebraic $t=u/i$ off the unit circle. The distinct eigenvalues of $J$ are $-e^{\pm\pi i/n}$, so $J^{2n}=I$. It is the source commutator $[X,Y^{-1}]$ up to conjugacy, as scalar lifts cancel. Its word to this power is cyclically reduced and nonempty in the free product. The $\kappa_n$ are distinct, so these give infinitely many bad non-root parameters, although the central scalar still has infinite order whenever present.

For a particularly small certificate take $r=4,p=4$. Here $a=0,b=\sqrt2$, so $\operatorname{tr}J=z^2=-(t-t^{-1})^2$. At $t=(1+\sqrt5)/2$, the trace is $-1$, and $J^2+J+I=0$, hence $J^3=I$. In $C_2*C_4$ the projected cube of $[x,y^{-1}]$ has reduced length 12. Equivalently $[x,y]^3$ is in the linear kernel, since $[x,y^{-1}]$ is conjugate to $[x,y]^{-1}$. No choice of square-root branch changes this relation.

**About roots and poles.** At any root of unity with $-t^2\ne1$ at which the source matrices exist, $A$ is diagonalizable with finite order whereas the abstract $A$ has infinite order. For $r=2$ this holds with the obvious identity case too. At $t=\pm i$ the mixed radical has a zero denominator; the raw formula must not be silently evaluated. Where the singularity of $H^2$ is removable, a finite value of $H$ gives $A=I$ in the literal source basis. A Laurent lattice chosen after singular conjugation can have a different limiting representation; no such limit is needed for the non-root statement.

## References and scope

1. C. A. Piedade, T. Scrimshaw, P. Tranchida, [*Coset Geometries and Tameness of Certain Classes of Shephard Groups*](https://arxiv.org/html/2611.15415v1), §§2.3,6, arXiv:2611.15415v1, 11 Nov 2026; [versioned TeX](https://arxiv.org/src/2611.15415v1).
2. G. Baumslag, J. W. Morgan, P. B. Shalen, [*Generalized triangle groups*](https://doi.org/10.1017/S0305004100067013), Math. Proc. Cambridge Philos. Soc. 102 (1987), 25–31, Lemma 1 (trace-polynomial leading coefficient). We give the finite cyclic mechanism directly and do not claim it as a new method.
3. J. Howie and O. Konovalov, [*Generalised triangle groups of type (2,3,2) with no cyclic essential representations*](https://research-repository.st-andrews.ac.uk/handle/10023/30698), discussion of trace polynomials. J. Lehner and M. Newman, [*Real two-dimensional representations of the free product of two finite cyclic groups*](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/abs/real-twodimensional-representations-of-the-free-product-of-two-finite-cyclic-groups/AF67EE433A6FC12A34A7B31135099F80), concern real discrete representations; not a classification of all faithful complex fibers.
4. C. C. Squier, [*Matrix representations of Artin groups*](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/squier2.pdf), Proc. Amer. Math. Soc. 103 (1988), 49–53, Thm. 2. The Artin case has two infinite-order vertex generators, not the source family studied here.
5. S. Morier-Genoud, V. Ovsienko, A. Veselov, [*Burau representation of braid groups and $q$-rationals*](https://arxiv.org/abs/2309.04240), Theorems 1–2: gives the full non-root faithfulness criterion for the $(m,p)=(2,3)$ and $(3,2)$ subfamilies via $\mu=t^2$ (see §5); does not address general $(m,p)$.
6. A. Elzenaar, J. Gong, G. Martin, J. Schillewaert, [arXiv:2405.15970v3](https://arxiv.org/abs/2405.15970v3), Theorem 1.1 and §6 (including Corollary 6.5): proves bounded exceptional loci and discrete faithful exterior regions for free-product character families in its covered order ranges.

All computations are optional finite cross-checks. No experiment replaces the unrestricted reduced-word argument.

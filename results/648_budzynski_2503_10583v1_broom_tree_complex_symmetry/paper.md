# Complex symmetry on a two-level infinite broom with nondensely defined square

## Abstract

For the two-level infinite broom of Budzyński, every densely defined weighted shift with nonzero edge weights whose square has nondense domain is complex symmetric. None is complex selfadjoint. The construction uses a projection of the inverse of the diagonal second-generation weight operator: the polar factor is an isometry onto the orthogonal complement of the first-generation weight vector and symmetrizes the diagonal on its natural domain. No lower bound on the edge weights is required. We give an explicit example in the sine basis and exhibit a second kind of conjugation whose image of the leaf space exhausts the adjoint kernel.

## 1. The shift and the answer

The directed tree has one root, countably many children, and one terminal child of each child. For positive first- and second-generation weights \(a_n,d_n\), respectively, put \(H=\ell^2(\mathbb N)\), \(a=(a_n)\), and \(D=\operatorname{diag}(d_n)\) on its maximal domain. Write the tree space as \(\mathbb C\oplus H\oplus H\), in order of generation. Inner products are linear in the first argument; \(J\) is coordinatewise conjugation. We call an isometric antilinear involution a conjugation. A densely defined operator \(S\) is complex symmetric when \(S\subseteq CS^*C\) for some conjugation \(C\); equality defines complex selfadjointness. We consider the maximal tree shift, not its action on an invariant smaller domain.

**Theorem 1.** Suppose
\[
 a\in H,\qquad \sum_{n=1}^{\infty}d_n^2a_n^2=\infty .
\]
Then there is a conjugation \(C\) with \(S\subsetneq CS^*C\). Thus, among the positive weights in Example 6 of [1], there is no further condition for complex symmetry. This conclusion also holds for nonzero complex weights after taking their moduli.

Indeed the maximal shift and its adjoint are
\[
 S(r,x,y)=(0,ra,Dx),\quad \mathcal D(S)=\mathbb C\oplus\mathcal D(D)\oplus H,
 \qquad S^*(s,u,v)=(\langle u,a\rangle,Dv,0),\quad
 \mathcal D(S^*)=\mathbb C\oplus H\oplus\mathcal D(D).
\]
These formulas follow from the parent rule for the shift [2] and the selfadjointness of \(D\). In particular \(S\) is closed and densely defined. Its square is zero on its domain, but that domain is precisely \(0\oplus\mathcal D(D)\oplus H\), since \(a\notin\mathcal D(D)\). It is not the everywhere-defined zero operator. The kernels of \(S,S^*\) are the leaf space and \(\mathbb C\oplus a^\perp\oplus0\), respectively.

## 2. A polar factor with a prescribed missing direction

**Lemma 2.** Let \(D\) be a positive, injective, selfadjoint operator on a complex Hilbert space with a conjugation \(J\) commuting with \(D\) (including its domain). Let \(F\) be a finite-dimensional \(J\)-invariant complex subspace with \(F\cap\mathcal D(D)=0\). There is a linear isometry \(V\), commuting with \(J\), with range \(F^\perp\), such that \(VD\) on \(\mathcal D(D)\) is symmetric.

When \(B=D^{-1}\) is bounded (i.e. \(D\) is bounded below), the existence of an isometry \(V\) with range \(F^\perp\) and \(BV\ge 0\) follows from the general missing-subspace correspondence of Niemiec [4, Proposition 1] (which allows arbitrary closed \(F\) disjoint from \(\operatorname{ran}B\); see also Martin [5, Theorem D] on restrictions of the inverse). Here \(D\) is not assumed bounded below, so \(B=D^{-1}\) may be unbounded and a closed-graph argument for \(A=PB\) is needed.

*Proof.* The inverse \(B=D^{-1}\) on \(\operatorname{ran}D\) is positive, selfadjoint and densely defined; its range is \(\mathcal D(D)\). Let \(P\) project onto \(F^\perp\) and put \(A=PB\) on \(\mathcal D(B)\). The graph of \(B\) plus the finite-dimensional space \(0\oplus F\) is closed. Its intersection with \(H\oplus F^\perp\) is exactly the graph of \(A\), so \(A\) is closed. It has zero kernel, as \(Bx\in F\cap\mathcal D(D)\) implies \(Bx=0\). Its range is dense in \(F^\perp\), as \(P\mathcal D(D)\) is dense there.

Write \(A=V|A|\) by the closed-operator polar decomposition [3]. Its initial space is the whole space, its final space \(F^\perp\). Realness of \(A\) implies that of \(|A|\) by the spectral calculus and that of \(V\) by uniqueness. The adjoint of \(PB\) is \(BP\), on the set where \(Px\in\mathcal D(B)\). Since \(A^*=|A|V^*\) on its natural domain, for \(x\in\mathcal D(B)=\mathcal D(|A|)\) one has \(Vx\in\mathcal D(B)\) and
\[
 BVx=A^*Vx=|A|x.
\]
Thus for \(u,v\in\mathcal D(D)\), putting \(x=Du,\ z=Dv\) gives
\[
 \langle VDu,v\rangle=\langle Vx,Bz\rangle=\langle |A|x,z\rangle
 =\langle x,|A|z\rangle=\langle Bx,Vz\rangle=\langle u,VDv\rangle .
\]
No expression in this calculation applies \(D\) to a vector in \(F\). \(\square\)

*Proof of Theorem 1.* Set \(g=a/\|a\|\). Apply Lemma 2 with \(F=\mathbb Cg\). Every middle-level vector can be written uniquely as \(tg+Vz\). Define
\[
 C(r,tg+Vz,y)=(\overline t,\overline r\,g+VJy,Jz).
 \tag{1}
\]
The orthogonal decompositions on the two sides show at once that \(C\) is an isometric antilinear involution. If \(p=(r,x,y)\) and \(q=(s,u,v)\) belong to \(\mathcal D(S)\), then
\[
 \langle Sp,Cq\rangle
    =rs\|a\|+\langle VDx,Ju\rangle .
\]
This expression is unchanged on interchanging \(p,q\), since \(VD\) is real and symmetric on \(\mathcal D(D)\). For fixed \(q\), the identity \(\langle Sp,Cq\rangle=\langle Sq,Cp\rangle=\langle p,CSq\rangle\) is exactly the adjoint-domain criterion: \(Cq\in\mathcal D(S^*)\) and \(S^*Cq=CSq\). On the other hand \((0,g,0)\notin\mathcal D(S)\), whereas \(C(0,g,0)=(1,0,0)\in\mathcal D(S^*)\). The inclusion is strict. Budzyński [1, Example 6] proved that no alternative conjugation can give equality. For complex weights choose one unimodular phase per vertex recursively from the root, making each weight positive under diagonal unitary equivalence. Transporting (1) by that unitary proves the final assertion. \(\square\)

There is a short independent explanation for the existence conclusion, extending the polar-block mechanism known for bounded square-zero operators [6, 7] to an unbounded closed extension (note that the bounded results of [6, 7] do not apply directly to the unbounded shift \(S\) or to its unbounded extension \(N\)). Enlarge the graph of \(S\) by the single vector \(((0,g,0),0)\). The sum is a closed operator graph, because its new input direction is outside \(\mathcal D(S)\). The extension \(N\) annihilates \(K=\mathbb Cg\oplus H_{\rm leaf}\), has kernel \(K\), and has range dense in \(K\). In particular its domain contains \(K\). On \(K^\perp\oplus K\) it has the form \(N(h,k)=(0,Lh)\) where \(L:\mathcal D(L)\subset K^\perp\to K\) is closed, densely defined, injective, real and has dense range. The polar factor \(U\) of \(L=U|L|\) is a real unitary between the two spaces. With \(J_0\) coordinate conjugation restricted to \(K^\perp\), the conjugation \((h,k)\mapsto(J_0U^*k,UJ_0h)\) gives \(N=CN^*C\), including domains, since \(L^*=|L|U^*\). Hence \(S\subsetneq N=CN^*C\subseteq CS^*C\). The extension is no longer the maximal weighted shift with the prescribed edge action. Extending the domain is essential before applying this square-zero block argument.

## 3. An elementary model without operator square roots

Fix \(c>0\) and identify each copy of \(H\) with \(L^2(0,1)\) through \(s_n(t)=\sqrt2\sin(n\pi t)\). Write \(R h(t)=h(1-t)\), and take
\[
 d_n=\sqrt{(n\pi)^2+c^2},\qquad
 a_n=\frac{\sqrt2\,n\pi\,[1-(-1)^n e^{-c}]}{(n\pi)^2+c^2}.
 \tag{2}
\]
These are positive. The sequence \(a\) consists of the sine coefficients of \(f(t)=e^{-ct}\). It belongs to \(H\), but \(d_na_n\) is bounded below for large \(n\). In this representation \(\mathcal D(D)=H^1_0(0,1)\), by the Dirichlet sine expansion. Define \(T=R(\partial_t+c)\) on that domain. Integration by parts, the vanishing endpoint traces, and \(\partial_t R=-R\partial_t\) give \(\langle Tu,v\rangle=\langle u,Tv\rangle\). Moreover
\[
 \langle Tu,Tv\rangle=\langle u',v'\rangle+c^2\langle u,v\rangle .
\]
It follows either from this form or directly on the sine basis that \(Vs_n=Ts_n/d_n\) defines an isometry with \(VD=T\). Its range is \(f^\perp\): a vector \(h\) orthogonal to \(R(\partial_t+c)H^1_0\) satisfies \((Rh)'=cRh\) distributionally and is a multiple of \(f\), and the converse follows by integration by parts. Equivalently
\[
 Vs_n(t)=\frac{\sqrt2}{d_n}\big[n\pi\cos(n\pi(1-t))+c\sin(n\pi(1-t))\big].
\]
Taking \(g=f/\|f\|\) gives every quantity in (1) by elementary functions and Fourier expansion.

## 4. The image of the leaf space is not dimensionally prescribed

The construction (1) maps the leaf space onto \(g^\perp\) in the middle level: its codimension in \(\ker S^*\) is one. Every finite positive codimension \(m\) is attainable for the same shift. Partition the indices into \(m\) sets on each of which \(\sum d_n^2a_n^2\) diverges (assign consecutive finite blocks of mass at least one in round-robin order). The restrictions of \(a\) to these sets span a \(J\)-invariant complex subspace \(F\) of complex dimension \(m\), spanned by real vectors, which is disjoint from \(\mathcal D(D)\) except at zero. Use Lemma 2, interchange the root and \(g\) as before, interchange the leaf space with \(F^\perp\), and use \(J\) on \(F\ominus\mathbb Cg\). The same bilinear proof applies; the extra component is orthogonal to \(a\).

Codimension zero is also possible, though it requires a different construction. Suppose in addition that \(h=D^{-1}a\) is a unit vector and \(h\notin\operatorname{ran}D\). For example, for \(n\ge1\) take
\[
 d_{2n}=n,\ d_{2n-1}=n^{-1},\qquad a_{2n}=b/n,\ a_{2n-1}=b/n^2
\]
with \(b=(\sum_{n\ge1}(n^{-4}+n^{-2}))^{-1/2}\). Then \(Da\notin H\) in the coordinate sense, while \(D^{-1}h\) would have constant nonzero odd coordinates. Put \(Q=I-P_h\), where \(P_h\) is projection onto \(\mathbb Ch\). The operator \(QD\) on \(\mathcal D(D)\) is closed by the finite-dimensional graph argument above, injective since \(h\notin\operatorname{ran}D\), and has range dense in \(h^\perp\). Its polar decomposition is \(QD=U L\), with \(U\) a real isometry onto \(h^\perp\) and \(L=|QD|\) real, positive and injective on \(\mathcal D(D)\). In particular \(UU^*=Q\), hence \(U^*=U^*Q\) and \(U^*D=U^*QD=L\) on \(\mathcal D(D)\). Since \(a\notin\mathcal D(L)\), Lemma 2 yields a real isometry \(V\) onto \(g^\perp\) with \(VL\) symmetric. Write \(W=VU^*\). Its kernel is \(\mathbb Ch\); it maps \(h^\perp\) isometrically onto \(g^\perp\), and \(WD=VU^*D=VU^*QD=VL\) on \(\mathcal D(D)\).

Define a conjugation by real orthogonal swaps: interchange the root with \(h\) in the leaf level, fix \(g\) in the middle level, and interchange \(h^\perp\) in the leaf level with \(g^\perp\) in the middle level using \(W\) and \(W^*\), conjugating all coefficients. For \(p=(r,x,y),q=(s,u,v)\) in the shift domain its bilinear form is
\[
 \langle Sp,Cq\rangle =
 r\langle u,a\rangle+s\langle x,a\rangle+\langle WDx,Ju\rangle.
\]
Here \(Dh=a\) and \(a,h\) are real. Symmetry proves the inclusion. Now \(C(H_{\rm leaf})=\ker S^*\) and \(C\) still gives strict inclusion, since the middle vector \(g\) is fixed by \(C\) and belongs to \(\mathcal D(S^*)\setminus\mathcal D(S)\). Equality of the mapped kernels alone is therefore insufficient for complex selfadjointness.

## References

1. P. Budzyński, On complex symmetric weighted shifts. II, *Ann. Funct. Anal.* **16** (2025), article 46. [DOI](https://doi.org/10.1007/s43034-025-00429-1); [preprint](https://arxiv.org/abs/2503.10583).
2. Z. J. Jabłoński, I. B. Jung, J. Stochel, Weighted shifts on directed trees, *Mem. Amer. Math. Soc.* **216** (2012), no. 1017. [DOI](https://doi.org/10.1090/S0065-9266-2011-00644-1).
3. M. Reed, B. Simon, *Methods of Modern Mathematical Physics, I: Functional Analysis*, revised and enlarged edition, Academic Press, 1980, Theorem VIII.32.
4. P. Niemiec, Positive Hankel operators, positive definite kernels and related topics, *Adv. Oper. Theory* **5** (2020), 1254–1294. [DOI](https://doi.org/10.1007/s43036-020-00058-6).
5. R. T. W. Martin, Symmetric operators and reproducing kernel Hilbert spaces, [preprint](https://arxiv.org/abs/2205.15925).
6. S. R. Garcia, W. R. Wogen, Complex symmetric partial isometries, *J. Funct. Anal.* **257** (2009), 1251–1260. [Preprint](https://arxiv.org/abs/0907.3761).
7. S. R. Garcia, W. R. Wogen, Some new classes of complex symmetric operators, *Trans. Amer. Math. Soc.* **362** (2010), 6065–6077; see also *Two remarks on complex symmetric operators*, [preprint](https://arxiv.org/abs/1206.5523).

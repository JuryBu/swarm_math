# A one-dimensional obstruction to canonical trace decomposition for graded fiber products

## Abstract

The trace of the canonical module of a one-dimensional graded fiber product need not be the direct sum of the modified canonical traces of its nonregular factors. Over any field, the product of \(k[z,x]/(x^3,zx^2)\) and \(k[w,y]/(y^2)\) has trace \((z,x)^2\oplus(w,y)\), although both modified traces are the respective maximal ideals. The lost two-dimensional space is detected by a connecting homomorphism on the first branch alone. We give a necessary and sufficient finite-dimensional rank test for arbitrary branches. Kumashiro and Miyashita [KM, Remark 3.18] already prove the graded decomposition for two one-dimensional Cohen–Macaulay generically Gorenstein branches not both regular; we remove the generic Gorensteinness assumption and determine precisely how embedded torsion can invalidate the decomposition, while also recovering the unconditional mixed-dimension formula.

## 1. Statement

All rings are commutative, Noetherian and positively graded over a field \(k\), with degree-zero part \(k\). Write \(\mathfrak m_X=X_{>0}\). The two factors in \(R=A\times_k B\) are not fields. We identify their positive ideals with their two axis ideals in \(R\). Shifts are \(M(b)_i=M_{i+b}\); Hom without a degree subscript includes maps of all degrees. For a finite graded source this gives the ordinary Hom module. Write \(\operatorname{ev}(M,H)=\sum_{f\in H}f(M)\) for a family of maps with common source \(M\). The modified trace \(I_X=\operatorname{tr}^{\dagger}_X(\omega_X)\) is the ordinary trace if proper, and \(\mathfrak m_X\) otherwise.

Kumashiro and Miyashita [KM, Theorem 3.11] give a direct-sum formula outside dimension one and ask in Conjecture 3.14 whether it remains valid when \(\dim R=1\) and neither factor is regular of dimension one. Already in [KM, Remark 3.18], the graded trace identity is established when both branches are one-dimensional Cohen–Macaulay, generically Gorenstein, and not both regular (with [KM, Fact 3.13] citing the analogous local fractional-ideal calculation inside the proof of [EGI, Theorem 5.2], and [KM, Proposition 3.6(2),(3)] handling the mixed-dimension trace computation once the finite-length kernel identifies the canonical module). Our contribution removes generic Gorensteinness from the Cohen–Macaulay case and determines exactly how embedded torsion can obstruct the decomposition via a single-branch invariant, yielding an arbitrary-field counterexample to Conjecture 3.14. The obstruction below involves only *one branch at a time*; in particular it does not require constructing the product or computing its canonical module.

For a one-dimensional branch \(X\), set
\[
T=H^0_{\mathfrak m_X}(X),\quad S=X/T,\quad \mathfrak n=\mathfrak m_S,\quad
C=\omega_S,\quad N=(0:_X T)\cap\mathfrak m_X,\quad H=\operatorname{Hom}_S(C,N).
\]
Both \(N\) and its subideals below are \(S\)-modules. The ring \(S\) is one-dimensional Cohen–Macaulay. Put \(U=\operatorname{Hom}_S(\mathfrak n,C)\); multiplication gives a canonical exact sequence
\[
             0\longrightarrow C\longrightarrow U\longrightarrow k\longrightarrow0. \tag{1}
\]
Choosing an identification of the last quotient with \(k\) only changes a scalar. The following single-branch test defines an integer \(d(X)\):

* If \(S\) is regular, set \(d(X)=0\).
* Otherwise form \(I=\operatorname{ev}(C,H)\) and the connecting map \(\delta:H\to\operatorname{Ext}^1_S(k,N)\) from (1). Put \(L=(\ker\delta)/\mathfrak nH\). Evaluation induces a \(k\)-linear map
\[
  \epsilon_X:(C/\mathfrak n C)\otimes_k L\longrightarrow I/\mathfrak n I.
\]
Set \(d(X)=\dim_k\operatorname{coker}\epsilon_X\).

Concretely, take generators \(s_1,\ldots,s_e\) of \(\mathfrak n\) and a homogeneous lift \(u\in U\) of \(1\). The condition on \(f\in H\) to represent a member of \(L\) is solvability of the simultaneous system
\[
       s_i v=f(s_i u)\qquad(1\le i\le e),\qquad v\in N. \tag{2}
\]
Thus one computes a single kernel modulo \(\mathfrak nH\) and takes the rank of evaluations on minimal generators of \(C\), modulo \(\mathfrak n I\). No vanishing of the entire connecting homomorphism is required. All modules in these operations are finitely presented; the domain and target of the rank test are finite-dimensional, including with nonstandard weights.

**Theorem 1.** Suppose \(\dim R=1\).

1. If \(\dim A=1,\dim B=0\), then
   \[
   \operatorname{tr}_R(\omega_R)=I_A\oplus\operatorname{Soc}(B).
   \]
   The symmetric assertion holds with the roles interchanged.
2. If both branches have dimension one and are regular, then \(\operatorname{tr}_R(\omega_R)=R\), not \(\mathfrak m_R\).
3. In every other equal-dimensional case put \(J_X=\operatorname{ev}(U,\operatorname{Hom}_S(U,N))\) for each branch, using its own \(S,U,N\). Then
   \[
   \operatorname{tr}_R(\omega_R)=J_A\oplus J_B,\qquad
   \mathfrak m_X I_X\subseteq J_X\subseteq I_X,\qquad
   \dim_k(I_X/J_X)=d(X).
   \]
   Consequently the proposed decomposition holds **if and only if** \(d(A)=d(B)=0\). Every Cohen–Macaulay branch has \(d(X)=0\) (removing generic Gorensteinness from [KM, Remark 3.18]); the same is true of a non-Cohen–Macaulay branch whose saturated quotient \(S\) is regular.

The criterion is an obstruction on generators of the *factor* ideals: a failure loses no part of their products by the maximal ideals. In particular, choosing another nonregular one-dimensional partner never repairs a failure on a given axis. Using an Artinian partner always repairs it.

## 2. Canonical modules and an extension of the maximal ideal dual

For a locally finite graded vector space write \(D(V)_i=\operatorname{Hom}_k(V_{-i},k)\). The graded injective envelope of \(k\) is \(D(X)\): graded Hom into it identifies by evaluation at 1 with \(D\), and its degree-zero socle is essential (a homogeneous functional nonzero on \(X_n\) can be multiplied into that socle). The graded canonical module in dimension \(d\) is \(D(H^d_{\mathfrak m_X}(X))\). In dimension zero this gives \(D(X)\), not the dual of its maximal ideal.

In dimension one \(T\subset\mathfrak m_X\) is finite length and \(H^1_{\mathfrak m_X}(X)\cong H^1_{\mathfrak n}(S)\). The saturation \(S\) has positive depth, since any element annihilated modulo \(T\) by a power of \(\mathfrak m_X\) already belongs to \(T\). Thus \(\omega_X=C\) with its quotient action. In particular every map from \(\omega_X\) to \(X\) lands in \((0:_X T)\).

Here are useful details of the graded duality used below. For a one-dimensional Cohen–Macaulay algebra \(S\) over an arbitrary field \(k\) (possibly finite) with arbitrary positive weights, a homogeneous regular parameter \(t\) of some degree \(h>0\) exists without enlarging \(k\): for each homogeneous minimal prime \(\mathfrak p_i\) of \(S\), choose a positive-degree homogeneous product of elements lying in all other minimal primes but outside \(\mathfrak p_i\) (or any positive-degree homogeneous element outside the unique minimal prime), raise these products to a common positive degree, and sum them so that modulo each \(\mathfrak p_i\) only its designated term survives. Then \(S/(t)\) has finite length, \(t\) is a nonzerodivisor, and \(S\) is finite free over \(P=k[t]\). The Čech quotient \(S_t/S=S\otimes_P(P_t/P)\) and \(D(P_t/P)=P(-h)\) give \(C=\operatorname{Hom}_P(S,P(-h))\): check on homogeneous free summands of \(S\), with the dual action induced by multiplication. For finite \(M\),
\[
        M^\vee=\operatorname{Hom}_S(M,C)\simeq\operatorname{Hom}_P(M,P(-h)).
\]
The same adjunction holds on Ext, by taking an \(S\)-free resolution, which is \(P\)-free. Hence \(M\to M^{\vee\vee}\) is an isomorphism if \(M\) is maximal Cohen–Macaulay (finite free over \(P\)); then \(\operatorname{Ext}^1_S(M,C)=0\). We also have \(\operatorname{End}_S(C)=S\), canonically via scalar multiplication, and \(\operatorname{Ext}^1_S(k,C)=k\) in degree zero, from the two-term \(P\)-resolution of \(k\). For a finite Cohen–Macaulay quotient branch \(S'\) of dimension one, \(\operatorname{Hom}_S(S',C)\) is its normalized canonical module by the same \(P\)-description. Dualizing \(0\to\mathfrak n\to S\to k\to0\) now proves (1), including its degrees.

We shall use everywhere the identity
\[
                      I_X=\operatorname{ev}(C,H). \tag{3}
\]
Indeed if the ordinary trace is proper it lies in \(\mathfrak m_X\) by grading. Otherwise some homogeneous map onto \(X\) splits off a shift of \(X\) from \(C\): if a sum of evaluations has nonzero constant term, at least one homogeneous evaluation is a nonzero scalar. Then \(T=0\), and \(\operatorname{End}_X(C)=X\) has no nontrivial idempotent (e.g. compare the least positive degree of an idempotent with constant term zero, or use its complement). Hence \(C\) itself is a shift of \(X\), and evaluation into \(\mathfrak m_X=N\) gives \(\mathfrak m_X\).

**Lemma 2.** If \(S\) is not regular and \(Q\) is its total ring of fractions, put \(E=(\mathfrak n:\mathfrak n)\subset Q\). Inside \(C_Q\) one has \(U=EC\), and \(E\ne S,\; S:E=\mathfrak n\).

*Proof.* Since \(\mathfrak n\) contains a nonzerodivisor, \(\operatorname{Hom}_S(\mathfrak n,S)=S:\mathfrak n\), and \(\operatorname{End}_S(\mathfrak n)=E\). An image of a homogeneous map \(\mathfrak n\to S\) containing a unit would split off a free summand in the ideal \(\mathfrak n\). Such a summand, being a faithful principal ideal, annihilates the complementary ideal, so the complement is zero. The ideal \(\mathfrak n\) would be principal, forcing a one-dimensional connected graded algebra to be \(k[t]\) with a positive weight. (Its homogeneous generator generates the algebra, and a relation would give dimension zero.) Thus \(E=S:\mathfrak n\). Applying \(\operatorname{Hom}_S(-,S)\) to the residue sequence shows \(E/S=\operatorname{Ext}^1_S(k,S)\ne0\), the last nonvanishing following from depth one at the homogeneous maximal ideal. Since \(\mathfrak nE\subseteq\mathfrak n\), the conductor \(S:E\) contains \(\mathfrak n\); it is proper, hence equals \(\mathfrak n\).

Identifying \(U\) with \(\{c\in C_Q:\mathfrak n c\subseteq C\}\), we have \(EC\subseteq U\). The module \(EC\) is finite, contains \(C\), and is torsion-free with respect to the nonzerodivisors of \(S\); it is thus maximal Cohen–Macaulay. Its canonical dual inside \(\operatorname{End}_Q(C_Q)=Q\) is \(S:E\): the condition \(qEC\subseteq C\) means \(qE\subseteq\operatorname{End}_S(C)=S\). Dualizing the inclusion \(EC\subset U\) therefore gives the identity of \(\mathfrak n\). Biduality proves the equality. This argument does not identify \(C_Q\) with \(Q\); the generic local rings may have any type. ∎

## 3. Proof of the trace criterion

If \(B\) is Artinian, \(\mathfrak m_B\) is a nonzero finite-length kernel of \(R\to A\). Thus \(\omega_R=\omega_A=C\) (at which point [KM, Proposition 3.6(2),(3)] also applies directly). As \(\mathfrak m_B C=0\), images in \(R\) have zero residue: their annihilation by the nonzero ideal \(\mathfrak m_B\) precludes a homogeneous unit. Their two coordinates land in \(N_A\) and \(\operatorname{Soc}(B)\), respectively. Conversely all branch maps to \(N_A\) extend along that axis, and all socle vectors are hit by maps \(C\to C/\mathfrak m_A C\to k\to\operatorname{Soc}(B)\), allowing shifts. This proves part 1 via (3).

Now suppose both dimensions are one. Write \(S_i=X_i/T_i\), \(C_i=\omega_{S_i}\), and \(\mathfrak n_i=\mathfrak m_{S_i}\). The torsion of \(R\) equals \(T_A\oplus T_B\) by componentwise multiplication. Set \(S_*=S_A\times_k S_B\). This quotient is Cohen–Macaulay: one can pair homogeneous regular parameters of equal degree (replace each by a power). Its canonical module \(W\) is \(\omega_R\).

Apply canonical duality over \(S_*\) to \(0\to\mathfrak n_A\oplus\mathfrak n_B\to S_*\to k\to0\) (compare [KM, Proposition 2.18(2)] for the equal-dimension canonical sequence). The duals of the branch ideals are \(U_i\), by the quotient adjunction of Section 2. We get \(W\subset U_A\oplus U_B\) with quotient \(k\). Each coordinate projection from \(W\) is onto by dualizing \(0\to\mathfrak n_i\to S_*\to S_j\to0\), since \(\operatorname{Ext}^1_{S_*}(S_j,W)=0\). Its kernel is \(C_j\), embedded by multiplication as in (1) (the dual of the quotient map restricts to the dual of \(\mathfrak n_j\hookrightarrow S_j\)). Hence after compatible scalar choices
\[
                      W=U_A\times_k U_B. \tag{4}
\]
In particular, \(\mathfrak n_jW=\mathfrak n_j U_j\subset C_j\) on axis \(j\). As an \(S_i\)-module,
\[
        W/\mathfrak n_jW \simeq U_i\oplus (C_j/\mathfrak n_j U_j). \tag{5}
\]
Indeed the kernel is the displayed vector space, and a section takes \(u\) to \((u,\bar u\,u_j)\) in the relevant order, for a degree-zero lift \(u_j\) of 1. Multiplication by \(a\in S_i\) on the opposite coordinate acts by its residue, proving linearity.

If \(T_A\oplus T_B\ne0\), there is no homogeneous map from \(W\) onto \(R\). Otherwise \(R=S_*\); if \(W\) has a free summand it must be cyclic by \(\operatorname{End}_R(W)=R\), as in (3). Modulo \(\mathfrak m_R W\), formula (4) has dimension \(1+\sum_i\dim_k(C_i/\mathfrak n_i U_i)\). Thus cyclicity implies \(C_i=\mathfrak n_i U_i\), so (1) and graded Nakayama make each \(U_i\) cyclic. It is faithful because it contains \(C_i\), and would therefore have endomorphism ring \(S_i\). For a nonregular \(S_i\), Lemma 2 embeds \(E_i\supsetneq S_i\) as scalar endomorphisms of \(U_i\), contradicting cyclicity (the scalar action on \(C_{i,Q}\) is faithful). Conversely for two regular factors the product is \(k[z,w]/(zw)\), with the two positive generator weights arbitrary. Its canonical module is unshifted \(R\) by the hypersurface formula. This proves part 2 and shows that in part 3 all homogeneous images land in \(\mathfrak m_R\).

We may therefore project each map \(W\to R\) into its two positive axes and conversely add the two maps. On axis \(i\) the target must lie in \(N_i\), and (5) computes the possible images. Its vector-space summand contributes at most \(\operatorname{Soc}(X_i)\), which is already obtained from \(U_i\): use a nonzero homogeneous functional on \(U_i/\mathfrak n_i U_i\) followed by a map into the desired socle degree. Thus the trace on axis \(i\) is precisely \(J_{X_i}\).

It remains to evaluate the possible loss. If \(S\) is regular then \(\mathfrak n\cong S\) up to shift and \(U\cong C\) up to shift, so \(J=I\). If \(S\) is not regular, the restrictions of maps \(U\to N\) to \(C\) form \(H_0=\ker\delta\). Conversely their evaluations on \(C\) already exhaust **all** their evaluations on \(U\): by Lemma 2, each \(u\in U\) is a sum of \(ec\), and multiplication by each \(e\in E\) is an endomorphism of \(U\). Precompose with these endomorphisms. Thus \(J=\operatorname{ev}(C,H_0)\). The quotient \(H/H_0\) is annihilated by \(\mathfrak n\) because it embeds in \(\operatorname{Ext}^1_S(k,N)\). Equivalently \(s f\) extends by \(u\mapsto f(su)\) for each \(s\in\mathfrak n\). Hence \(\mathfrak n I\subset J\subset I\), and \(J/\mathfrak n I=\operatorname{im}\epsilon_X\). Equation (2) follows because \(U=C+S u\) and \(a u\in C\) precisely when \(a\in\mathfrak n\). Finally when \(X=S\) is Cohen–Macaulay nonregular, every \(f:C\to N=\mathfrak n\) extends: its localization \(f_Q:C_Q\to Q\) takes \(EC\) into \(E\mathfrak n\subseteq\mathfrak n\). Thus \(d(X)=0\). This completes the proof. ∎

**Corollary 3 (the double-line test).** Suppose the one-dimensional Cohen–Macaulay quotient of \(X\) is \(S=k[z,x]/(x^2)\) with the standard grading. Then a test using only multiplication on \(N\) is
\[
 d(X)=\dim_k\frac{xN}{xN\cap z(0:_N x)}.
\]
In particular the axis is correct precisely when \(xN\subseteq z(0:_N x)\).

*Proof.* Here \(C=S\), and \(U\) has \(k[z]\)-basis \(1,x/z\). In an \(S\)-map \(U\to N\), if \(1\mapsto p\) and \(x/z\mapsto v\), the necessary and sufficient conditions are \(zv=xp\), \(xv=0\). Thus \(p\) runs through \(\{p\in N:xp\in z(0:_N x)\}\), and all possible \(v\)'s also belong to this set (their products by \(x\) are zero). Now \(I=N\); the stated quotient is the image of \(p\mapsto xp\bmod z(0:_N x)\). ∎

## 4. A minimal-size obstruction

Give every variable degree one and take
\[
 A=k[z,x]/(x^3,zx^2),\qquad B=k[w,y]/(y^2).
\]
Here \(T_A=kx^2,\ S_A=k[z,x]/(x^2)\), \(T_B=0,\ S_B=B\). Both quotients are quadratic hypersurfaces in two variables, so \(C_A=S_A\), \(C_B=B\), with no degree shift. Since \((0:_A x^2)=\mathfrak m_A\),
\[
  \operatorname{Hom}_A(\omega_A,A)=\mathfrak m_A,\quad
  I_A=\mathfrak m_A;\qquad
  \operatorname{Hom}_B(\omega_B,B)=B,\quad I_B=\mathfrak m_B .
\]
On the first quotient \(U_A=k[z]\cdot1+k[z]\cdot(x/z)\), and \(U_B\) has the analogous basis \(1,y/w\). For instance \(za\) and \(xa\) both lie in \(S_A\) exactly when \(a\in S_A+k\cdot(x/z)\) in its total fractions. The residue functionals in (4) record the constant coefficient of \(x/z,\ y/w\). Hence \(\omega_R\) is the module of pairs with those coefficients equal, acting through \(S_*\). It is generated in degree zero by
\[
                p=(1,0),\quad q=(0,1),\quad e=(x/z,y/w).
\]
The branch-supported \(p,q\) generate copies of \(S_A,B\); the remaining relations are \(ze=xp,\ xe=0,\ we=yq,\ ye=0\). These suffice by reducing positive multiples of \(e\) and using the quotient by the span of \(p,q\), which is \(k\).

For completeness the **entire ordinary Hom module** is the space of maps specified by the following triples, with coordinatewise addition and scalar multiplication on the images:
\[
\begin{aligned}
f(p)&=(z^2 a+zx b+\beta x^2,\ 0),\\
f(q)&=(\gamma x^2,\ w c+y d),\\
f(e)&=(zx a+\alpha x^2,\ y c),
\end{aligned}
\qquad a,b\in k[z],\quad c,d\in k[w],\quad \alpha,\beta,\gamma\in k.
\]
Indeed the image of \(p\) on the second axis is in its zero socle; the image of \(q\) on the first axis is in \(kx^2\). The first coordinate of \(f(e)\) must be killed by \(x\), so in \(\mathfrak m_A\) it lies in \(zx k[z]+kx^2\). The equality \(zf(e)_A=xf(p)_A\) then gives the formula for \(f(p)_A\). The other two equations give the second coordinates; substitution checks the converse. It follows at once that
\[
    \operatorname{tr}_R(\omega_R)=(z^2,zx,x^2)A\ \oplus\ (w,y)B
    =\mathfrak m_A^2\oplus\mathfrak m_B .
\]
Both \(x\) and \(z\) are missing on the first axis. Equivalently, Corollary 3 gives \(xN=zx k[z]\oplus kx^2\), \(z(0:_N x)=z^2x k[z]\), so the obstruction is represented by \(zx,x^2\). This works in every characteristic. Minimality here has a specific meaning: each nonregular one-dimensional connected graded factor needs embedding dimension at least two, at least one factor must have nonzero \(H^0\) by Theorem 1, and positive finite length is at least one. This example attains all three lower bounds simultaneously; no uniqueness of its presentation is claimed.

## 5. Boundary examples

* For \(E=k[z,x]/(x^2,zx)\) and a second copy, the saturated branches (quotients by zeroth local cohomology) are polynomial rings and \(\omega_E=k[z](-1)\). The saturated product is the node \(P=k[z,w]/(zw)\), so \(\omega_R=P\), \(\operatorname{Hom}_R(\omega_R,R)=(0:_R H^0(R))=\mathfrak m_R\), and the trace is \(\mathfrak m_R\), as predicted. Gorensteinness of the saturated quotient does not lift a unit across the embedded torsion.
* For \(V=k[z,x,y]/(x,y)^2\), localizing at \((x,y)\) gives an Artinian ring of type two. Over \(k[z]\), its canonical basis dual to \(1,x,y\) has degrees \(1,0,0\); call it \(\eta,\xi,\upsilon\). The nonzero radical actions are \(x\xi=y\upsilon=\eta\). For a map to \(V\), \(y\xi=x\upsilon=0\) forces both images of \(\xi,\upsilon\) into \((x,y)\), then \(\eta\) maps to zero. All such choices work. Thus \(I_V=(x,y)\), not \(\mathfrak m_V\), and this same ideal occurs on its axis in every one-dimensional nonexceptional product.
* A double line \(k[z,x]/(x^2)\) paired with another double line or the cusp \(k[t^2,t^3]\) has both maximal ideals on its axes, since both branches are Cohen–Macaulay Gorenstein. This includes nonreduced rings. For the Artinian partners \(k[u]/(u^2)\), \(k[u,v]/(u,v)^2\), \(k[u]/(u^3)\), the second coordinate in part 1 is respectively \((u),(u,v),(u^2)\), whether the first branch is Cohen–Macaulay, of generic type two, or the obstructed branch in Section 4.

## References and relationship to previous results

[KM] S. Kumashiro and S. Miyashita, *Canonical traces of graded fiber products: applications to disconnected Stanley–Reisner rings*, [arXiv:2506.04899v5](https://arxiv.org/abs/2506.04899v5), especially Proposition 2.18(2), Proposition 3.6(2),(3), Theorem 3.11, Example 3.12, Fact 3.13, Conjecture 3.14 and Remark 3.18. Their Remark 3.18 already establishes the graded trace decomposition for two one-dimensional Cohen–Macaulay generically Gorenstein branches not both regular; their Example 3.12(2) of two regular branches is retained as an exception rather than a counterexample to Conjecture 3.14; and their results in dimensions other than one are unaffected.

[EGI] N. Endo, S. Goto and R. Isobe, *Almost Gorenstein rings arising from fiber products*, Canadian Mathematical Bulletin **64** (2021), 383–400, [arXiv:1904.07051](https://arxiv.org/abs/1904.07051). Theorem 5.2 itself characterizes near-Gorensteinness of the fiber product in terms of both factors, while the formula inside its proof computes the canonical trace via fractional canonical ideals in the one-dimensional Cohen–Macaulay generically Gorenstein local setting. Theorem 1 uses the canonical dual of the maximal ideal instead, so neither fractional canonical ideals nor generic Gorensteinness is needed.

[HHS] J. Herzog, T. Hibi and D. I. Stamate, *The trace of the canonical module*, Israel Journal of Mathematics **233** (2019), 133–165, [arXiv:1612.02723](https://arxiv.org/abs/1612.02723). They develop the canonical trace and the nearly Gorenstein condition.

[MV] S. Miyashita and M. Varbaro, *The canonical trace of Stanley–Reisner rings that are Gorenstein on the punctured spectrum*, International Mathematics Research Notices (2025), no. 12, doi:10.1093/imrn/rnaf176, [arXiv:2412.12860](https://arxiv.org/abs/2412.12860). Their results address Stanley–Reisner rings under hypotheses distinct from embedded torsion in one-dimensional fiber products.

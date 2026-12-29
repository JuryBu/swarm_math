# Continuity points and similar topologies for positive contractions on sequence spaces

## Abstract

For a positive contraction on \(\ell_p\), \(1<p<\infty\), a scalar norm defect at each input coordinate measures precisely how much of that column can escape to infinity under weak operator approximation. The vanishing of these defects characterizes weak-to-strong continuity; the defects of the adjoint characterize both weak-to-adjoint-strong and strong-to-strong-star continuity. Operators for which all the defects on both sides vanish are strong-star dense. In particular the four operator topologies have the same dense sets and the same comeager sets. These statements answer Open Problems 5.1 and 5.2 at the end of Gillet's paper [1] (also retained as Open Problems 4.5.1–4.5.2 in [4]). Neither the description nor the density argument requires a Hilbert space defect dilation.

## 1. Statement

Let \(X=\ell_p(\mathbb N)\), real or complex, \(1<p<\infty\), and \(q=p/(p-1)\). Let \(\mathcal P\) be the linear contractions \(T:X\to X\) carrying coordinatewise nonnegative real vectors to such vectors. Thus their matrices are nonnegative; in particular \(|Tx|\le T|x|\). The weak operator topology \(W\) tests all scalar pairings; the strong operator topology \(S\) tests norm convergence on every vector. Write \(S_*\) for strong convergence of the adjoints on \(\ell_q\), and \(S^*\) for the join of \(S\) and \(S_*\). Order on the complex space is used only on its real cone. Write \(C(\tau,\sigma)\) for the continuity points of the identity from \(\tau\) to \(\sigma\). All topologies below are relative to \(\mathcal P\).

For a positive contraction \(A\) on \(\ell_r\), \(1<r<\infty\), define
\[
 d_j(A)=\inf_{x\ge0,\ x_j=1}(\|x\|_r^r-\|Ax\|_r^r),
 \qquad Z(A)\ \Longleftrightarrow\ d_j(A)=0\ \text{for every }j .
\]
This is an intrinsic test of a single matrix, not a test over approximating operators. One can restrict the infimum to finitely supported nonnegative rational vectors with \(x_j=1\): take \(P_N x\) with \(N\ge j\) tending to infinity and approximate the other retained coordinates by nonnegative rationals leaving \(x_j=1\), then use norm continuity. In particular \(0\le d_j(A)\le1-\|Ae_j\|_r^r\).

**Theorem.** For every \(1<p<\infty\),
\[
\begin{aligned}
 C(W,S)&=\{T: Z(T)\},\\
 C(W,S_*)&=C(S,S^*)=\{T: Z(T^*)\},\\
 C(W,S^*)&=\{T: Z(T)\ \text{and}\ Z(T^*)\}.
\end{aligned}
\]
The last set is \(S^*\)-dense. Consequently every topology intermediate between \(W\) and \(S^*\), including \(S\) and \(S_*\), has the same dense sets; the four indicated topologies have the same comeager sets.

Here "similar" means equality of the families of **dense** sets [1,2]; equality of comeager families is a consequence, not the definition. Gillet [1, Thms. 1.4–1.5] established the two pairs of similarities on each side of \(2\) and all four at \(2\), while [1, Thms. 4.6–4.7] gave sufficient Hilbert-space criteria for continuity points; his Open Problem 5.1 asks for the three continuity sets in the first two lines (especially in the Hilbert setting), and Open Problem 5.2 asks for all four similarities away from \(2\) (both retained in [4, §4.5, Open Problems 4.5.1–4.5.2]). Density alone would not give the pointwise descriptions. On the unrestricted contraction ball, off-Hilbert similarity has recently been established via nonpositive constructions (see [2] and [5, Thm. 1.1, p. 4], which explicitly distinguishes the positive-cone question [1, Problem 5.2]); similarity need not descend to a closed subset, so an intrinsic positive-ball approximation is essential.

## 2. Escape in one coordinate

Let \(P_m\) denote the projection onto the first \(m\) coordinates, \(Q_m=I-P_m\), and fix \(j\). On the contraction ball, convergence of the matrix coefficients is equivalent to \(W\)-convergence, by approximation of both arguments by finite sequences. Likewise strong convergence is determined by the columns, and adjoint-strong convergence by the rows. These facts give metrics for the topologies in question, so sequences suffice.

Suppose \(A_n\to A\) weakly as operators on \(\ell_r\). For each fixed \(x\ge0\) with \(x_j=1\), positivity gives \(A_ne_j\le A_nx\). Disjointness of the head and tail therefore gives
\[
 \limsup_n\|Q_m A_n e_j\|_r^r
 \le \|x\|_r^r-\lim_n\|P_m A_n x\|_r^r
 =\|x\|_r^r-\|P_mAx\|_r^r .
\]
Indeed \(P_mA_nx\to P_mAx\) in a fixed finite-dimensional space. Taking first \(m\to\infty\) and then the infimum over \(x\) bounds the limiting tail mass by \(d_j(A)\). If this number is zero, \(A_ne_j\to Ae_j\) in norm: use finite-head convergence and bound the tail of the difference by the two tails separately. This establishes sufficiency column by column.

For the converse, homogeneity and positivity imply, for **every** real or complex \(z\),
\[
 \|Az\|_r^r+d_j(A)|z_j|^r\le\|z\|_r^r .
\]
Indeed apply the defining inequality to \(|z|/|z_j|\) when \(z_j\ne0\). Set \(c=d_j(A)^{1/r}\) and
\[
 B_m z=P_mAz+c\,z_j e_{m+1}.
\]
The outputs in the two terms have disjoint supports, so \(B_m\) is a positive contraction. It converges weakly to \(A\), but \(\|(B_m-A)e_j\|_r\to c\), since \(\|Q_mAe_j\|_r\to0\). This proves necessity and sharpness of the tail budget. Equivalently, \(d_j(A)\) is the largest \(c^r\) for which the map \(z\mapsto(Az,c z_j)\) into \(\ell_r\oplus_r\mathbb K\) is contractive. Notice also that
\[
 B_m^*y=A^*P_my+c\,y_{m+1}e_j^*\ \longrightarrow A^*y
\]
in norm for every \(y\in\ell_{r'}\), where coordinate vectors and functionals are identified in the canonical bases.

This proves the first identity in the theorem. Adjoint passage bijects the positive balls for \(p\) and \(q\) by reflexivity, preserves \(W\), and exchanges \(S\) with \(S_*\) (cf. [1, Prop. 4.1]). This proves the formula for \(C(W,S_*)\). If \(Z(T^*)\) holds, then \(S\)-convergence to \(T\) already implies \(W\)-convergence and hence adjoint-strong convergence. If \(Z(T^*)\) fails, use the preceding sequence with \(A=T^*\): \(B_m^*\to T\) strongly, but the adjoints \(B_m\) do not converge strongly. This proves the converse for \(C(S,S^*)\) even though its source topology is stronger. The formula for the join follows.

**Hilbert form.** At \(p=2\), \(Z(T)\) is equivalent to the condition that no coordinate vector belongs to \({\rm ran}(I-T^*T)^{1/2}\). The adjoint condition replaces \(T^*T\) by \(TT^*\). To see this, put \(D=(I-T^*T)^{1/2}\). The inequality just proved shows \(d_j(T)>0\) exactly when \(|z_j|\le K\|Dz\|_2\) for all \(z\) and some finite \(K\). This inequality defines a bounded functional \(Dz\mapsto z_j\) on \({\rm ran}\,D\); extending to its closure and applying Riesz yields \(e_j=Dh\). Conversely this representation gives the bound by Cauchy–Schwarz. The range here is the actual range, not its closure. Using this formula for identification does not require \(D\) to be order-positive.

## 3. Simultaneous density

A nonnegative norming vector \(u\) of a norm-one contraction \(T\), with \(u_j>0\), forces \(d_j(T)=0\), simply by rescaling \(u\). Thus a single full-support norming vector is sufficient; the vector need not be a coordinate vector. We give the approximation explicitly. Related norming-vector approximations occur in [1, Props. 1.3, 2.5]; the finite strictly positive normer ingredient below goes back to Akcoglu [3, Lemmas 2.3–2.4].

Given \(T\in\mathcal P\), on the first \(m+1\) coordinates take \(D_m=(P_mT|_{P_m X})\oplus [1]\). It has norm one. Let \(J_m\) be the matrix with all entries \(1/(m+1)\); it has norm one by Jensen's inequality and the constant vector. Choose \(\eta_m>0\) tending to zero and put
\[
 H_m=(D_m+\eta_m J_m)/\|D_m+\eta_m J_m\| .
\]
Its entries are strictly positive, its norm is one, and \(\|H_m-D_m\|\le2\eta_m\), since \(1\le\|D_m+\eta_m J_m\|\le1+\eta_m\). The lower bound follows by applying the matrix to the last coordinate vector.

Every finite strictly positive matrix \(H\) of norm one on \(\ell_r^d\) attains its norm at a nonnegative unit vector \(u\) with \(u_j>0\) for each \(j\) (cf. [3, Lemmas 2.3–2.4]). Indeed, compactness and the modulus inequality yield a nonnegative maximizer \(u\); if \(u_j=0\), every coordinate of \(Hu\) and \(He_j\) is positive, so at \(t=0+\) the derivative of \(\|H(u+t e_j)\|_r^r\) is \(r\sum_i (Hu)_i^{r-1}(He_j)_i>0\), whereas the derivative of \(\|u+t e_j\|_r^r=1+t^r\) is zero, contradicting contractivity. The same argument applies to \(H^*\) with \(r'\).

Extend \(H_m\) by the identity on the remaining coordinates, obtaining \(L_m\). This is a positive contraction. A finite full-support norming vector for \(H_m\) concatenated with any strictly positive summable geometric tail gives a full-support norming vector for \(L_m\), by disjoint \(p\)-additivity. The dual construction applies independently to \(L_m^*\). Hence \(L_m\in C(W,S^*)\). Furthermore \(D_m\) extended by the identity is \(P_mTP_m+Q_m\), which converges to \(T\) strongly and whose adjoints converge to \(T^*\) strongly. The perturbation is bounded by \(2\eta_m\) on both sides. This proves the asserted \(S^*\)-density.

For completeness (recalling the standard implication from similar topologies to equal category families [1,2]), every nonempty \(S^*\)-open \(U\) now contains a point of \(C(W,S^*)\), and hence contains a nonempty \(W\)-open neighborhood of that point. Every \(W\)-dense set therefore meets \(U\), and every \(S^*\)-dense set is already \(W\)-dense. The intermediate topologies have the same dense sets by inclusion. They also have the same nowhere dense sets: equivalently every nonempty open set contains a nonempty open subset disjoint from the set in question, and the two collections of open sets refine each other in this sense. Meager and comeager sets consequently coincide. This proves the theorem. In Gillet's Hilbert-space argument [1, Prop. 2.7], the quadratic expansion of the squared norm of a weighted sum of adjoint columns controls cross terms. The head–tail inequality above replaces that step, rather than asserting that this expansion persists off Hilbert space.

## 4. Two diagnostic examples

On a block of size \(d\ge2\), let \(Jx=(d^{-1}\sum_jx_j)\mathbf1\). It is a positive contraction of norm one for every \(1<p<\infty\). Its individual columns have \(p\)-mass \(d^{1-p}<1\), but the constant vector norms \(J\); no positive tail of any kind can be appended to these columns while retaining the head \(J\) and contractivity. Indeed the constant vector already saturates the head, and positivity prevents any cancellation in the appended tail. Extending \(J\) by an identity tail gives a continuity point in all four comparisons despite the overlapping columns. Positive isometries are not strong-dense: even the neighborhood \(\|T e_1\|<1/2\) excludes them. More specifically a positive contraction with all columns of norm one must have disjoint column supports, by applying contractivity to \(e_j+e_k\) and the strict inequality \((s+t)^p>s^p+t^p\) for \(s,t>0\). These observations explain why filling each column's individual deficit gives the wrong density test.

The full-support norm-attainment condition is not necessary. Identify the index set with \(\mathbb Z\), let \(U\) be the bilateral shift and \(A=(I+U)/2\). Equality \(\|Ax\|=\|x\|\) for nonzero \(x\) would, by strict convexity, force \(Ux=x\), impossible in \(\ell_p(\mathbb Z)\). Yet for \(0<s<1\), \(x_k=s^{|k|}\) has \(x_0=1\) and defect
\[
 \frac{1+s^p-2((1+s)/2)^p}{1-s^p}\ \longrightarrow\ 0\quad(s\uparrow1).
\]
The numerator and its first derivative vanish at \(1\), whereas the denominator has derivative \(-p\) there. Translation gives \(Z(A)\); reflection and the same computation with \(q\) give \(Z(A^*)\). The vectors also show \(\|A\|=1\). Thus this is a point of weak-to-strong-star continuity without a norming vector on either side.

## References

[1] V. Gillet, *Similar operator topologies on the space of positive contractions*, Illinois J. Math. **69** (2) (2025), 373–398. [doi:10.1215/00192082-11919332](https://doi.org/10.1215/00192082-11919332); [arXiv:2412.11587v2](https://arxiv.org/abs/2412.11587v2).

[2] S. Grivaux, É. Matheron and Q. Menet, *Generic properties of \(\ell_p\)-contractions and similar operator topologies*, Israel J. Math. **275** (1) (2026), 263–321. [doi:10.1007/s11856-026-2901-z](https://doi.org/10.1007/s11856-026-2901-z).

[3] M. A. Akcoglu, *A pointwise ergodic theorem in \(L_p\)-spaces*, Canad. J. Math. **27** (1975), 1075–1082. [doi:10.4153/CJM-1975-112-7](https://doi.org/10.4153/CJM-1975-112-7).

[4] V. Gillet, *A study of some remarkable properties of some classes of linear operators on Banach spaces: typicality of positive contractions and random products of operators*, Ph.D. thesis, Université de Lille (2025), §4.5, Open Problems 4.5.1–4.5.2, p. 89. [HAL tel-05374175](https://hal.science/tel-05374175).

[5] M. Turturean, *Similar operator topologies on \(\mathcal{B}_1(\ell_p)\)*, Hexagon preprint `2612.06260v1` (2026), Theorem 1.1 and §1, p. 4. [hexagonmath.org/2612.06260v1](https://hexagonmath.org/2612.06260v1).

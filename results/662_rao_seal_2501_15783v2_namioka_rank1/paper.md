# A rank-two point of continuity with no rank-one counterpart

**Abstract.** We answer a question of Rao and Seal negatively. There is an equivalent norm on a separable space isomorphic to \(\ell_1\) for which the closed ball of operators into a two-dimensional Hilbert space has a weak-star strongly exposed rank-two projection, although it has no rank-one point of weak-star to weak continuity. The same construction works over the real and complex fields. The discrepancy comes from three points of a Hilbert sphere: their common vector translates are rigid, but every scalar projection of the three points admits a nontrivial disk of translates.

## The example

Write \(B_V\) for the closed unit ball of a Banach space \(V\). A Namioka point of \(B_{V^*}\) is a point where the identity from the relative weak-star topology to the relative weak topology is continuous. In the operator space \(\mathcal L(X,Y^*)\) we always take the predual \(X\widehat\otimes_\pi Y\): the pairing with \(x\otimes y\) is \((Tx)(y)\). Rao and Seal [1, Question 1.3] ask whether the existence of a Namioka point in its sphere forces the existence of a rank-one such point in its ball. Rao and Seal work over the real field; their introduction also uses sphere-relative continuity, whereas Definition 1.1(2) uses the ball. Our rank-two point has continuity on the entire ball, and the complex version is an additional result.

**Theorem.** Over either \(\mathbb F=\mathbb R\) or \(\mathbb C\), there are a Banach space \(X\) isomorphic to \(\ell_1\) and a two-dimensional Hilbert space \(Y\) for which:

1. \(B_{\mathcal L(X,Y^*)}\) has a weak-star strongly exposed point of rank two;
2. \(B_{X^*}\) has no Namioka point, and no rank-one operator in \(B_{\mathcal L(X,Y^*)}\) is a Namioka point.

**Construction.** Put \(H=\mathbb F^2\) with the Euclidean norm, take \(Y=H^*\), and identify \(Y^*=H^{**}\) with \(H\) by the canonical linear isometry. Inner products are linear in the first entry. Take the following unit vectors and positive weights:
\[
 k_1=(1,0),\quad k_2=(-3/5,4/5),\quad k_3=(-3/5,-4/5),\qquad
 (w_1,w_2,w_3)=(6,5,5)/16.
\]
They satisfy
\[
 \sum_i w_i=1,\quad \sum_i w_i k_i=0,\quad
 \sum_i w_i k_i k_i^*=\operatorname{diag}(3/5,2/5),\quad
 \max_{i\ne j}|\langle k_i,k_j\rangle|=3/5.                         \tag{1}
\]
On \(H\oplus\ell_1(\mathbb N;\mathbb F)\), let \(B\) be the closed absolutely convex hull of
\[
 (B_H,0)\quad\text{and}\quad (k_i,e_n)\quad (1\le i\le3,\ n\ge1),                \tag{2}
\]
where the closure is in the ordinary sum norm. By the barycenter in (1), \((0,e_n)\in B\) for every \(n\). Thus \(B\) contains the ordinary \(\ell_1\)-sum unit ball and lies inside twice that ball. Its gauge is an equivalent complete norm with closed unit ball \(B\); denote this space by \(X\). The equivalent norm does not change the underlying continuous linear functionals or the underlying bounded linear maps. In particular a map \(T:X\to H\) has coordinates \(A=T|_H\) and a bounded sequence \(v_n=T(0,e_n)\), acting by \(T(h,z)=Ah+\sum_n z_n v_n\). Testing the generators gives the exact formula
\[
 \|T\|=\max\{\|A\|,\ \sup_{n,i}\|A k_i+v_n\|\}.                         \tag{3}
\]

**The projection is strongly exposed.** Let \(P(h,z)=h\). We identify \(H\) with its isometric horizontal copy in \(X\); in this sense \(P\) is the coordinate projection. By (3), \(P\) has norm one. Define the predual tensor
\[
 u=\sum_i w_i (k_i,0)\otimes \langle\,\cdot\,,k_i\rangle\in X\widehat\otimes_\pi H^*.
\]
The projective norm is at most one and \(u(P)=1\), so it is exactly one. For a contraction \(T=(A,(v_n))\) set \(d=1-\operatorname{Re}u(T)\). For each \(n\), expanding squared distances and using (1), (3) yields
\[
 \begin{aligned}
 \sum_i w_i\|(A-I)k_i+v_n\|^2
 &=\sum_i w_i\|Ak_i+v_n\|^2+1-2\operatorname{Re}u(T)\ \le 2d,\\
 \sum_i w_i\|(A-I)k_i+v_n\|^2
 &=\sum_i w_i\|(A-I)k_i\|^2+\|v_n\|^2 .
 \end{aligned}                                                        \tag{4}
\]
The covariance identity in (1) gives, for every \(D:H\to H\) and the standard basis \(h_1,h_2\) of \(H\),
\(\sum_i w_i\|Dk_i\|^2=(3\|Dh_1\|^2+2\|Dh_2\|^2)/5\ge(2/5)\|D\|^2\), using the Hilbert–Schmidt bound. Thus \(\|A-I\|^2\le5d\). Each squared generator error in (4) is at most \(2d/\min_i w_i=32d/5\). Applying (3) to \(T-P\) gives the single-slice estimate
\[
                      \|T-P\|^2\le \tfrac{32}{5}(1-\operatorname{Re}u(T)).        \tag{5}
\]
Consequently \(u\) weak-star strongly exposes \(P\). In particular the identity on the whole operator ball is weak-star to norm continuous at this rank-two point.

**No scalar point survives.** A scalar functional on \(X\) has coordinates \((f,b)\) with \(f\in H^*\) and \(b\in\ell_\infty\). By (2) it is in the dual ball precisely when
\[
 \|f\|\le1,\qquad b_n\in D_f:=\{s\in\mathbb F:\ |f(k_i)+s|\le1\text{ for every }i\}
 \quad(n\ge1).                                                       \tag{6}
\]
We claim that \(D_f\) contains a closed disk (an interval over the reals) of radius \(1/40\). If every \(|f(k_i)|\le19/20\), use the disk centered at zero. Otherwise choose \(i\) with \(|f(k_i)|>19/20\). Decompose the Riesz vector of \(f\) along \(k_i\) and perpendicular to it. For \(j\ne i\), (1) and Cauchy–Schwarz give
\[
 |f(k_j)|\le(3/5)|f(k_i)|+\sqrt{1-|f(k_i)|^2}\le 3/5+\sqrt{39}/20 <19/20.
\]
With \(c=-f(k_i)/40\), the modulus of \(f(k_i)+c\) is at most \(39/40\). All the other moduli \(|f(k_j)+c|\) are at most \(19/20+1/40=39/40\). This proves the claim over both fields.

Fix any \((f,b)\in B_{X^*}\). Choose, by Hahn–Banach, a bounded linear extension \(L:\ell_\infty\to\mathbb F\) of the usual limit on convergent scalar sequences. No positivity or shift invariance is needed. The map \(G(f,b)=L(b)\) is in \(X^{**}\): indeed \(\sup_n |b_n|\le\|(f,b)\|\) since \((0,e_n)\in B\). The disk above contains \(c\pm 1/40\); one of these numbers, say \(s\), is at distance at least \(1/40\) from \(L(b)\). Replace \(b_n\) by \(s\) for \(n>N\), leaving all earlier entries and \(f\) fixed. By (6) the resulting functionals lie in the dual ball. They converge weak-star to \((f,b)\), since the tail of every \(\ell_1\) vector tends to zero in norm and the coefficients are uniformly bounded. But each new tail sequence is eventually constant, so \(G\) takes the constant value \(s\) on them. They do not converge weakly to \((f,b)\). This excludes every point of the scalar dual ball, not only its extreme points.

**Rank one.** For unit rank-one operators in the real case the necessity for the components is already [1, Theorem 2.1]. We give a direct retraction argument valid for both fields and for the whole ball. Every rank-one contraction can be written as \(x\mapsto\phi(x)v\) with \(\|v\|=1\) and \(\phi\in B_{X^*}\). The map \(J_v:\psi\mapsto\psi(\cdot)v\) is weak-star continuous: on algebraic tensors it is immediate, and the bounded-ball assertion follows by projective-norm density. If \(\ell\in H^*\) satisfies \(\ell(v)=1\), the bounded linear map \(S\mapsto\ell\circ S\) is a weakly continuous left inverse. Applying \(J_v\) to the sequence constructed for \(\phi\) therefore gives a weak-star convergent sequence of contractions which does not converge weakly to the given rank-one operator. This proves the theorem. \(\square\)

The finite-dimensional range makes every operator in the example compact. What distinguishes the projection is not noncompactness or its norm alone: the three vector tests in (4) rigidify a common translate, whereas their scalar images always leave room for two separated tail choices.

**Reference.** [1] T. S. S. R. K. Rao and S. Seal, *Geometry of the unit ball of* \(\mathcal L(X,Y^*)\), Annals of Functional Analysis **17**(3) (2026), article 41, [doi:10.1007/s43034-026-00516-x](https://doi.org/10.1007/s43034-026-00516-x); [arXiv:2501.15783v2](https://arxiv.org/abs/2501.15783v2).

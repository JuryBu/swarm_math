# Compact operators, the numerical radius and the Asplund property

## Abstract

Let \(X\) be a real or complex Banach space of positive numerical index. If the compact operators form an M-ideal in the bounded operators for the numerical radius, then \(X\) is M-embedded, is Asplund, and has the net property \((M^*)\). This answers Question 2.10 of Han and Kim [1]. A shear on \(c_0\) shows that the shrinking basic inequality for arbitrary equivalent operator-space norms in Theorem 2.7 of Han and Kim in arXiv:2502.10821v2 is false. For the actual numerical radius, the possible real obstruction is an infinitesimal isometry of the bidual. We first retain that drift, rather than assuming it vanishes. On the fourth dual, compact generators move one coordinate and leave the complementary coordinate fixed. A uniformly timed chain of rank-one contractions in moving coordinates yields radiality and then removes the drift.

## 1. Statement and the distinction between two basic inequalities

Write \(J_U:U\to U^{**}\) for the canonical embedding. For nonzero \(X\), let
\[
 \Pi(X)=\{(x,f)\in S_X\times S_{X^*}: f(x)=1\},\quad
 v(T)=\sup_{\Pi(X)}|f(Tx)|,\qquad n(X)=\inf_{\|T\|=1}v(T).
\]
Duals consist of scalar-linear functionals. The subscript \(v\) denotes the numerical-radius norm, equivalent to operator norm when \(n(X)>0\). An M-ideal \(J\subset E\) is a closed subspace for which \(E^*=J^\#\oplus_1 J^\perp\); restriction identifies \(J^\#\) isometrically with \(J^*\). Indeed restriction is the quotient by \(J^\perp\), and Hahn–Banach gives the quotient norm. In particular a functional whose norm equals its restriction norm belongs to \(J^\#\).

**Theorem 1.** Suppose \(J=\mathcal K_v(X)\) is an M-ideal in \(E=\mathcal L_v(X)\), with \(n(X)>0\). Put \(H=X^*\), \(Y=X^{**}\), and \(X^\perp=\{s\in X^{***}:s(J_X X)=0\}\). Then
\[
 \|J_H h+s\|=\|h\|+\|s\|\qquad(h\in H,\ s\in X^\perp).                 \tag{1}
\]
Moreover \(X\) is Asplund and, for every bounded weak-star-null net \((u_b)\) in \(H\), the function \(h\mapsto\limsup_b\|h+u_b\|\) depends only, and nondecreasingly, on \(\|h\|\). There exists one bounded net of compact operators \(K_a\) tending strongly to \(I\) on \(X\), with \(K_a^*\to I\) strongly on \(H\), such that
\[
 \limsup_a v(I+S-K_a)\le1\qquad(S\in J,\ v(S)\le1).                  \tag{2}
\]
The zero and finite-dimensional conclusions follow directly (take \(K_a=I\)). We work in infinite dimension. The positive-index hypothesis is automatic in the complex case by the Bohnenblust–Karlin bound.

**Proposition 2 (the general equivalent-norm statement in arXiv:2502.10821v2 fails).** Over either field put \(P x=e_1^*(x)e_1\) on \(c_0\). The identity is not compact; by Hahn–Banach on the quotient there is \(b\in\mathcal L(c_0)^*\) vanishing on the compacts with \(b(I)=1\). The invertible shear \(U(T)=T-b(T)P\) has inverse \(T\mapsto T+b(T)P\). Thus \(N(T)=\|U(T)\|\) gives an isometric copy of the ordinary operator-space pair, fixing the compacts. The ordinary compact operators on \(c_0\) form an M-ideal: for the three-ball criterion, take any three compact contractions \(A_i\) and any contraction \(T\), and subtract \(Q_m T\), where \(Q_m\) truncates the output after \(m\) coordinates. The first \(m\) rows of \(A_i+T-Q_mT\) have norm at most one, and the remaining rows have norm at most \(1+\|(I-Q_m)A_i\|\to1\), uniformly over the three indices. The latter convergence is uniform convergence on a compact set. This verifies the criterion.

Now \(N(I)=N(-P)=1\). For every compact \(K\),
\[
 N(-P+I-K)=\|I-2P-K\|\ \ge\ |-1-e_1^*(Ke_1)|.
\]
Even weak operator convergence to \(I\) forces the lower limit to be at least two. Thus (1) does not imply (3) in Han–Kim [1, Theorem 2.7] in arXiv:2502.10821v2 **for arbitrary equivalent norms** (our primary check of the quantifiers in Theorem 2.7 is against arXiv:2502.10821v2). This is not a counterexample with \(N=v\). The distinction matters: Werner [2, Theorem 3.1] uses the ordinary operator norm, for which every matrix entry \(T\mapsto z(T^*h)\) has the same norm on all and on compact operators (use rank-one contractions). Under an arbitrary renorming, continuity of the entry is not the required equality of extension norms. See also Nygaard–Põldvere [5] on projection and elementary extension properties.

## 2. What the abstract net actually provides

Werner [2, Proposition 2.3(iii)], applied to \(I\in B_E\), gives a single net \(L_a\in J\) such that \(L_a\to I\) in \(\sigma(E,J^\#)\) and
\[
 \limsup_a v(I+S-L_a)\le1\quad(S\in B_J).                            \tag{3}
\]
Using \(S=0\) and discarding an initial part, we have a uniform ordinary norm bound since \(v\ge n(X)\|\cdot\|\). We have not asserted any ordinary operator convergence. Product weak-star compactness gives a subnet with \(L_a^{**}z\to Cz\) weak-star in \(Y=H^*\) for every \(z\in Y\). Linearity and boundedness pass to the limit. Write \(D=C-I_Y\).

For \((h,z)\in\Pi(H)\), the entry \(T\mapsto z(T^*h)\) has \(v\)-dual norm at most one. Indeed approximate \(z\) weak-star by elements of \(B_X\) (Goldstine), so their \(h\)-values tend to one and their \(T^*h\)-values tend to \(z(T^*h)\). Normalization followed by the Bishop–Phelps–Bollobás theorem perturbs these near-norming pairs by quantities tending to zero into exact states on \(X\). Thus \(|z(T^*h)|\le v(T)\). On compact contractions the norm is at least one: use \(x\mapsto g(x)y\) with \(g\in B_H,\ y\in B_X\) and \(z(g),h(y)\to1\). The entry belongs to \(J^\#\), so
\[
                         (Dz)(h)=0\quad ((h,z)\in\Pi(H)).             \tag{4}
\]
For an arbitrary unit \(z\) select unit \(h_j\) with \(\operatorname{Re}z(h_j)\to1\). Apply Bishop–Phelps–Bollobás on \(H\) to find exact pairs \((k_j,z_j)\) at distances tending to zero from \((h_j,z)\). Equation (4) yields \((Dz)(h_j)\to0\). For any scalar \(\lambda\) of modulus one, and any small \(u>0\), testing against the \(h_j\) gives \(\|(I-u\lambda D)z\|\ge1\). Invert for \(u\|D\|<1\); taking powers with \(u=t/m\) and the norm Euler limit gives \(\|\exp(t\lambda D)\|\le1\) for \(t\ge0\). The real signs therefore give the surjective isometry group \(\exp(tD)\), \(t\in\mathbb R\). Over the complex field \(\exp(wD)\) is bounded for every complex \(w\); scalar Liouville and separation imply it is constant, hence \(D=0\). This complex argument applies to every cluster map. Over the reals the group conclusion alone cannot kill a rotation.

For later use set \(\mu(B)=\sup_{\Pi(X)}\operatorname{Re} f(Bx)\). The Dahlquist–Lozinskii logarithmic norm estimate [7] gives
\[
 \|\exp(tB)\|\le e^{t\mu(B)},\qquad \mu(B)\le v(I+B)-1.              \tag{5}
\]
Indeed \(\|(I-uB)x\|\ge1-u\mu(B)\) by testing at a norming functional of each unit vector. Invert for small \(u=t/m\) and take Euler powers; the second inequality is immediate at states. These Euler limits follow by the norm power series for \(-m\log(I-tB/m)\to tB\).

## 3. A real fourth-dual argument

In this section scalars are real. Define \(W=Y^{**}=X^{****}\), \(r=J_X^*:Y^*\to H\), \(j=r^*:Y\to W\), and \(\pi=J_H^*:W\to Y\). Since \(rJ_H=I\), both maps \(j,\pi\) are contractions, \(j\) is an isometry and \(\pi j=I\). In particular \(j\) is weak-star to weak-star continuous for preduals \(H,Y^*\), respectively. This \(j\) need not be the canonical embedding \(J_Y\). Write \(w=jz+q\) with \(z=\pi w\), \(q\in\ker\pi\).

If \(B\) is compact, \(B^{**}Y\subset J_X X\): a bounded Goldstine net for any \(z\) has a norm-convergent subnet after application of \(B\), identifying its limit by weak-star convergence. Hence \(B^{***}=J_H B^*r\), as follows by evaluation at \(z\); consequently
\[
                            B^{****}=j B^{**}\pi.                     \tag{6}
\]
For each rank-one contraction \(S\) on \(X\), put \(B_a=S-L_a\). By (3),(5), \(\limsup_a\|\exp(uB_a)\|\le1\) for each \(u\ge0\). If \(0\le u\le1\), the difference between \(\exp(uB_a)\) and \(I+uB_a\) is bounded by \(c u^2\), with a single \(c\) for all \(a,S\), by the uniform norm bound and the series. Fourth adjoints have the same norms. By (6), weak-star lower semicontinuity and the definition of \(C\),
\[
                    \|I_W+u j(S^{**}-C)\pi\|\le1+c u^2.             \tag{7}
\]
Only the *linear* term passed through the weak-star operator limit.

This inequality holds with any rank-one contraction \(R\) on \(Y\) in place of \(S^{**}\). In fact write \(Rz=k(z)y\) with \(k\in B_{Y^*},y\in B_Y\); approximate \(k,y\) weak-star by elements of \(B_H,B_X\), respectively, by Goldstine. On the product directed set the resulting \(S^{**}z\) converge weak-star to \(Rz\) for each \(z\); use weak-star continuity of \(j\) and the uniform \(c\). Zero is allowed. Iterating (7) with \(u=t/m\) now gives
\[
       \|\exp(t\,j(R-I-D)\pi)\|\le1\quad (t\ge0).                    \tag{8}
\]
The operators in (8) act as \(\exp(t(R-I-D))\) on the \(Y\) coordinate and as identity on \(q\).

**Lemma 3 (moving coordinates).** Write \(V(t)=\exp(-tD)\). Fix a rank-one contraction \(P\) of \(Y\) and times \(a\le t\). The block map
\[
 jz+q\ \longmapsto\ j V(t)\exp((t-a)(P-I))V(a)^{-1}z+q              \tag{9}
\]
has norm at most one.
Indeed the \(Y\)-block solves the evolution with generator \(R(t)-I-D\), \(R(t)=V(t)PV(t)^{-1}\), and initial value \(I\) at \(a\). The latter \(R(t)\) is a rank-one contraction since \(V\) is a surjective isometry. On \(W\) the generator is \(j(R(t)-I-D)\pi\), norm continuous. Freeze it at the left endpoints of successively finer partitions: the propagators are products of contractions by (8). For clarity, the explicit solution in (9) is norm continuously differentiable in \(t\); on a compact interval its one-step residual relative to the corresponding frozen exponential is \(o(\Delta)\) uniformly, by uniform continuity of its derivative and boundedness of the generators. Telescoping using the contractive factors yields norm convergence to (9). This argument applies successively on intervals with different \(P\)'s. The intervening \(V(a)^{-1}V(a)\) cancel.

**Lemma 4 (uniform travel on real norm spheres).** In any real normed space \(Y\) of dimension at least two, fix unit vectors \(x,y\). For every integer \(m\ge1\) and \(\tau>0\), there is a time schedule with total duration \(T=5m\tau\) of factors \(\exp(t(P-I))\), \(P\) a norm-one rank-one projection, whose product sends \(x\) within
\[
                            20/m+10m e^{-\tau}                        \tag{10}
\]
of \(y\). These constants do not depend on the plane of the two vectors.

*Proof.* Work in a real plane containing \(x,y\), with an Auerbach basis: maximize the absolute determinant of two vectors in the unit ball of the plane. The maximizing pair is a basis of unit vectors, and replacing either column proves its coordinate functionals have norm one. Thus in these coordinates \(\|w\|_\infty\le\|w\|\le\|w\|_1\). Send \(x,y\) radially to the boundary of the coordinate unit square, and connect the resulting points along at most five straight edge portions of its boundary, without an extra circuit. A constant portion can be omitted. On one portion let \(w(t)=w_0+td,\ 0\le t\le1\). Then \(\|d\|\le2\) and \(f(t)=\|w(t)\|\ge1\). At \(t_i=i/m\) select a real norming functional \(g_i\) for \(w_i=w(t_i)\) and put \(u_i=w_i/f(t_i)\). Each \(a_i=g_i(d)\) is a subgradient of the convex \(f\) on the real line, so \(a_i\) are nondecreasing and \(|a_i|\le2\). With \(\Delta=1/m\),
\[
 0\le1-g_i(u_{i-1})
 =\frac{f(t_{i-1})-f(t_i)+\Delta a_i}{f(t_{i-1})}
 \le \Delta(a_i-a_{i-1}).
\]
Extend \(g_i\) isometrically to \(Y\) and let \(P_i z=g_i(z)u_i\) (\(i\ge1\)). The sum of one-step errors \(\|P_i u_{i-1}-u_i\|\) is at most \(4/m\) per edge. Since projections are contractions, errors add under composition; the normalized endpoints on adjacent portions coincide. Finally
\(\exp(\tau(P_i-I))=P_i+e^{-\tau}(I-P_i)\) is a contraction within \(2e^{-\tau}\) of \(P_i\). There are at most \(5m\) steps. Prepend any unused time with a norm-one projection fixing the initial \(x\); it does not affect \(x\). This gives (10), including coincident endpoints. \(\square\)

For fixed \(q\in\ker\pi\), put \(p_q(z)=\|jz+q\|\). Take \(z,z'\) of the same nonzero norm \(b\). In Lemma 4 take \(x=z/b\) and **choose the target before running the schedule** as \(y=V(T)^{-1}z'/b\). Lemma 3 allows every scheduled factor in the moving coordinates of (9), so \(p_q(V(T)A z)\le p_q(z)\) for their undrifted product \(A\). The final point is within \(b(20/m+10me^{-\tau})\) of \(z'\). Taking \(\tau=m\) and \(m\to\infty\), then interchanging \(z,z'\), shows \(p_q\) is constant on each sphere. No recurrence of \(V\) and no weak-star continuity of \(D\) was needed.

Duality now gives radiality in the **third** dual. For \(s\in X^\perp\), \(jz(s)=0\) and \(q(J_Hh)=0\); hence
\[
 \|J_Hh+s\|=\sup_{\|jz+q\|\le1}|z(h)+q(s)|.
\]
For each feasible \(q\) and radius \(b=\|z\|\), all directions at that radius are feasible. Supremizing over them gives \(b\|h\|+|q(s)|\). The resulting expression depends on \(h\) only through its norm. For any such radial profile its value at radius \(d\) equals \(d+\|s\|\): take unit \(z\in Y\) with \(|s(z)|\) arbitrarily near \(\|s\|\), then choose \(h'\) of norm \(d\) with \(z(h')\) arbitrarily near \(d\) in modulus and of matching sign (matching phase in the complex case). Test \(J_Hh'+s\) on \(z\); the reverse bound is the triangle inequality. This proves (1) over the reals.

**Corollary 5 (the real drift vanishes a posteriori).** For every cluster map \(C\) above, \(D=0\).
Once (1) is established, the descent of this group also follows from the stronger rigidity theorem of Harmand–Werner–Werner [3, Theorem III.2.2] (every surjective linear isometry of \(X^{**}\) for an M-embedded \(X\) is a second adjoint of an isometry of \(X\)); we give a direct proof for a bounded generator (note that before (1) is obtained via the fourth-dual argument above, [3, Theorem III.2.2] cannot be invoked to kill the drift without circularity). Indeed (1) makes \(P_0=J_H r\) an L-projection on \(Y^*\), meaning \(\|F\|=\|P_0F\|+\|(I-P_0)F\|\). L-projections commute: if \(P,Q\) are two, decompose \(QF\) and \(F-QF\) by \(P\) for \(F\in\operatorname{ran}P\). In the sum of norms, their two opposite \(\ker P\) components contribute twice their common norm, whereas the \(\operatorname{ran}P\) components already contribute at least \(\|F\|\). Both kernel components are therefore zero. The same reasoning on \(\ker P\) proves commutation. Distinct commuting projections have distance at least one: one of \(P(I-Q), (I-P)Q\) has nonzero range, on which \(P-Q\) is plus or minus the identity. The conjugates of \(P_0\) by the norm-continuous group \(V(t)^*\) are L-projections. They must thus all equal \(P_0\). Both \(J_H H\) and \(X^\perp\) are invariant under \(V(t)^*\) and its infinitesimal generator, hence under \(D^*\). The first invariance makes \(D\) weak-star continuous on \(Y\) (restrict \(D^*\) to \(J_H H\) to obtain the preadjoint). The second implies \(D(J_X X)\subset J_X X\) by Hahn–Banach. The restriction there has numerical radius zero by (4) at \(z=J_Xx\), \(h(x)=1\). Since \(n(X)>0\), the restriction vanishes. Goldstine and weak-star continuity imply \(D=0\) on \(Y\). In fact the same L-projection argument rules out every nonzero bounded generator of a norm-continuous real isometry group on \(Y\): its restriction to \(X\) generates isometries, so each real norming evaluation has zero derivative at its maximum. It rules out such a generator on \(H\) as well, by taking adjoints. This is a kernel statement, not a uniform positive lower bound for the numerical index of either dual.

## 4. The shrinking net, the complex splitting, and the net property

Every weak-star operator cluster of the bounded net \(L_a^{**}\) is \(I\) by Section 2 (complex) or Corollary 5 (real). Compactness of the product used there implies convergence of the entire net. Thus \(L_a^*h\to h\) weakly, not just weak-star, for each \(h\); also \(L_ax\to x\) weakly. For finite lists of primal and dual vectors, form the corresponding tuple of images in the finite product of the spaces. Its limit belongs to the norm-closed convex hull of each tail, by Hahn–Banach separation. Direct the choices by increasing finite lists, later tail indices and decreasing tolerances. Choose finite convex combinations in those tails approximating all the limiting images within tolerance. The resulting compact operators \(K_a\) have both asserted strong convergences. Each fixed test in (3) persists by convexity and the tail condition. This is (2) on one and the same net.

For completeness we prove the remaining radiality conclusions, over either field. For a fixed compact contraction \(S\), put \(B_a=S-K_a\). By (2),(5), for \(t\ge0\),
\[
 \limsup_a\|\exp(tB_a)\|\le1,\qquad
 \exp(tB_a^*)h\longrightarrow \exp(t(S^*-I))h.
\]
For the second claim use the uniform bound on \(B_a^*\): induction gives strong convergence of each power, and the exponential tails are uniformly summable for fixed \(t\). For \(s\in X^\perp\), equation (6)'s third-adjoint identity is valid over either field, hence
\(\exp(tB_a)^{***}(J_Hh+s)=J_H\exp(tB_a^*)h+s\). It follows that \(p(h)=\|J_H h+s\|\) satisfies
\[
                   p(\exp(t(S^*-I))h)\le p(h).                        \tag{11}
\]
The same is true for \(p(h)=\limsup_b\|h+u_b\|\) with a fixed bounded weak-star-null net. Indeed \(\exp(tB_a)-I\) is compact as a norm limit of compact polynomials with zero constant term. Its adjoint sends \(u_b\) to zero in norm: bounded weak-star convergence is uniform on compact subsets of \(X\) by finite norm nets. First take the \(b\)-limsup at fixed \(a,t\), obtaining \(p(\exp(tB_a^*)h)\le\|\exp(tB_a)\|p(h)\), and only then let \(a\) vary. Both profiles are convex and 1-Lipschitz (for the second use the triangle inequality and subadditivity of the limsup of bounded real nets).

At \(h\ne0\) let \(\ell\) be any real subgradient of \(p\) on the underlying real space. It exists by Hahn–Banach for continuous convex functions on the whole space. Taking the derivative at zero from the right in the supporting inequality for (11) gives \(\ell(S^*h)\le\ell(h)\). As \(S\) ranges through rank-one contractions, \(S^*h\) approximates each \(w\in\|h\| B_H\): take \(Sx=w(x)y/\|h\|\) with \(y\in B_X\), \(h(y)\to\|h\|\). Thus \(\ell\) supports this ball at \(h\).

Join two points of a positive sphere by normalized linear segments in a finite-dimensional real subspace, using a third noncollinear point if they are antipodal. The segments being normalized avoid zero, so their normalizations are Lipschitz. Along each such path \(\gamma\), both \(\gamma\) and \(p\circ\gamma\) are differentiable almost everywhere. At a common differentiability point choose a subgradient \(\ell\) there. The scalar \(\ell\circ\gamma\) has a maximum there and \((p-\ell)\circ\gamma\) a minimum there. Thus the derivative of \(p\circ\gamma\) is zero. Absolute continuity gives constancy on the sphere. The first profile therefore gives (1) in the complex case by the matching-phase argument at the end of Section 3. The second profile is nondecreasing in the radius by convexity on each diameter. This proves the claimed net property.

Finally (1) makes \(J_X X\) an M-ideal in \(Y\), since \(X^\perp\) is an L-summand of \(Y^*\). Here is the Asplund implication explicitly. If \(Z\) is a closed subspace of \(X\), identify \(Z^{**}\) with its isometric image in \(Y\). Extend any \(F\in Z^{***}\) isometrically to \(Y^*\); restrict its canonical decomposition (1) back to \(Z^{**}\). The parts are the canonical image of \(F|_Z\) and a functional annihilating \(Z\). Their norms sum to at most \(\|F\|\) and hence, by the triangle inequality, exactly \(\|F\|\). For separable nonzero \(Z\), the closed span \(A\subset Z^*\) of norming functionals at a countable dense subset of its sphere is separable and norming. Its unit ball is weak-star dense in \(B_{Z^*}\) by the bipolar theorem. For a unit \(f\in Z^*\), take a net in \(B_A\) tending weak-star to \(f\), and a weak-star cluster point in \(B_{Z^{***}}\) of its canonical images. This point restricts to \(f\) on \(Z\), so the inherited norm identity forces it to be \(J_{Z^*} f\). Every element of \(Z^{**}\) annihilating \(A\) therefore annihilates \(f\); Hahn–Banach gives \(A=Z^*\). This proves separability of each such dual, as required.

## 5. Scope

The independent input for (2) is the abstract Banach-space result [2, Proposition 2.3], not [1, Proposition 2.4, Theorem 2.7 or Proposition 2.8]. The last of those propositions has a numerical-index loss; the answer here has none. In the classical operator-norm setting compare [3, VI.4.4, VI.4.5 and VI.4.15]. Martín–Payá [6] compute indices for absolute sums and function spaces; those computations alone do not transfer an M-ideal to another operator norm. In particular the real step cannot be obtained by inferring \(n(X^{**})>0\) from \(n(X)>0\): [4, Examples 3.3(a)] gives \(n(X)=1,\ n(X^*)=0\), and \(n(X^{**})\le n(X^*)\) by the usual adjoint equality of numerical radii (the state approximation in Section 2 gives the upper bound and canonical states the reverse). This example neither supplies a counterexample to Theorem 1 nor asserts that a zero infimum is attained. No passage of M-ideals to a complexification is required.

There is also a direct caution about **norm** spans of state tensors. A general existence mechanism producing real index-one spaces with a prescribed separable dual summand (and hence nonzero infinitesimal rotations of the dual, such as on a Hilbert plane, giving the same annihilator obstruction) is already provided by Martín [8, Theorem 3.3, Remark 3.4 and Example 4.1]. Below we record an elementary, explicit sequence-space model. Choose unit vectors \(u_n\) in the real Euclidean plane such that every tail is dense in its circle, and put \(Aa=(\langle u_n,a\rangle)_n\). Let \(X_0=c_0+A\mathbb R^2\subset\ell_\infty\) with the inherited norm. The distance of \(Aa\) to \(c_0\) equals \(\|a\|_2\) (it is the limsup of the absolute coordinates); this gives a unique quotient coordinate \(a\) and shows \(X_0\) is closed. For every operator \(T\) on \(X_0\), \(\|T\|=\sup_n\|e_n^*T\|\). In evaluating any one of these row norms it suffices to take unit vectors with \(n\)-th coordinate \(+1\) or \(-1\): each ball point is a convex combination of its two modifications at that coordinate. The signed coordinate functional is then norming. Thus \(n(X_0)=1\).

Every functional on \(X_0\) is uniquely \((b,h)\in\ell_1\oplus_1(\mathbb R^2)^*\), acting by \(b(x)+h(a)\): first restrict to \(c_0\) and subtract the corresponding coordinate functional. For the lower bound on the norm choose a unit \(a\) norming \(h\) with positive sign (arbitrary if \(h=0\)), start at \(Aa\), and replace the first \(m\) coordinates by signs norming the first \(m\) entries of \(b\). The tail error tends to zero and the modified vector stays in the unit ball. The opposite norm estimate is immediate. A nonzero rotation generator \(G\) on the Euclidean dual summand, extended by zero on \(\ell_1\), has \(v(G)=0\): its exponential is a two-sided isometry and every real norming evaluation on its orbit has derivative zero at a maximum. Consequently \(G^*J_{X_0}:X_0\to X_0^{**}\) annihilates all tensors \(x\otimes f\) with \(f(x)=\|x\|=\|f\|=1\), but is nonzero since \(G\ne0\). It separates their closed linear span from the whole projective tensor product. No assertion is made here about the norm span after a different completion. Indeed \(X_0\) lies outside the M-ideal hypothesis: in \(X_0^{**}=\ell_\infty\oplus_\infty\mathbb R^2\), \(J_{X_0}x=(x,a)\); \(G^*(x,a)=(0,G_2^*a)\) need not belong to that graph. The continuous-isometry invariance of \(J_{X_0}X_0\) for M-embedded spaces (Corollary 5 and [3, Theorem III.2.2])—or independently Martín [9, Proposition 3.1], showing that every M-embedded index-one space has dual index one—excludes M-embeddedness. Thus this is an obstruction to a tensor-density shortcut, not to Theorem 1.

### Finite-dimensional boundary examples

On the real or complex plane set \(\|(a,b)\|=\max\{|a|,\,|a|/2+|b|\}\). Its positive modulus profile has outer vertices \((1,0),(1,1/2),(0,1)\). Write \(E(a,b)=(b,0)\) and let \(|\theta|=1\). Then \(\|\theta E\|=1\) and \(v(\theta E)=1/2\). Indeed the dual ball is the convex hull of the two compact sets of functionals with coefficient moduli respectively bounded by \((1,0)\) and \((1/2,1)\); this follows by taking polars of the defining intersection of balls. A norming functional is a mixture of functionals that individually norm the point with matching phase. On the first active set \(|a|=1\) forces \(|b|\le1/2\), and on the second the first coefficient has modulus at most \(1/2\). At \((0,1)\) the functional \((\overline{\theta}/2,1)\) gives equality. In the real plane the index is strictly positive: a zero-radius operator maps each vertex to a vector annihilated by both independent incident supporting rows, and so vanishes. Compactness of the unit operator sphere finishes. In the complex case the positive-index bound is general. Thus a bound \(n(X)>1/2\) would exclude even these norms.

For \(B=-I+\theta E\) one has \(\mu(B)=-1/2\); the same state attains the upper bound. If \(u=t/m\) and \(k=(1+u)^{-1}\), nilpotence gives
\[
 (I-uB)^{-m}=k^m I+m u k^{m+1}\theta E.
\]
For \(d,a\ge0\), the norm of \(dI+a\theta E\) is \(\max(d+a/2,a)\): align phases in the first output coordinate, then maximize the two defining rows over the positive profile vertices. This fits (5)'s inverse estimate \((1+u/2)^{-m}\). By contrast a nonzero quarter-turn generator of the **Euclidean real** plane has all diagonal state values zero. The corresponding complex matrix has an eigenvector \((1,i)\) for \(-i\), and the complex states detect it. Neither plane provides a counterexample to the infinite-dimensional result.

## References

1. M. Han and S. K. Kim, *Geometry of the space of compact operators endowed with the numerical radius norm*, Linear and Multilinear Algebra **74**(8) (2026), 995–1013, [DOI](https://doi.org/10.1080/03081087.2026.2661801); theorem numbering and verified quantifiers of Theorem 2.7: [arXiv:2502.10821v2](https://arxiv.org/pdf/2502.10821v2).
2. D. Werner, *M-ideals and the “basic inequality”*, Journal of Approximation Theory **76** (1994), 21–30, [DOI](https://doi.org/10.1006/jath.1994.1002). Proposition 2.3 and Theorem 3.1.
3. P. Harmand, D. Werner and W. Werner, *M-Ideals in Banach Spaces and Banach Algebras*, Lecture Notes in Mathematics **1547**, Springer, 1993. [Author-hosted text](https://page.mi.fu-berlin.de/werner99/mideals.html). Especially Theorem III.2.2 and Chapter VI.
4. K. Boyko, V. Kadets, M. Martín and D. Werner, *Numerical index of Banach spaces and duality*, Math. Proc. Cambridge Philos. Soc. **142** (2007), 93–102. [Preprint](https://arxiv.org/abs/math/0509374).
5. O. Nygaard and M. Põldvere, *Johnson's projection, Kalton's property (M*) and M-ideals of compact operators*, Studia Math. **195** (2009), 243–255, [DOI](https://doi.org/10.4064/sm195-3-4).
6. M. Martín and R. Payá, *Numerical index of vector-valued function spaces*, Studia Math. **142** (2000), 269–280, [DOI](https://doi.org/10.4064/sm-142-3-269-280).
7. G. Söderlind, *The logarithmic norm. History and modern theory*, BIT Numer. Math. **46** (2006), 631–652, [DOI](https://doi.org/10.1007/s10543-006-0069-9).
8. M. Martín, *The group of isometries of a Banach space and duality*, Journal of Functional Analysis **255**(11) (2008), 2966–2976, [DOI](https://doi.org/10.1016/j.jfa.2008.06.004) ([arXiv:0809.3644](https://arxiv.org/abs/0809.3644)).
9. M. Martín, *Positive and negative results on the numerical index of Banach spaces and duality*, Proceedings of the American Mathematical Society **137**(9) (2009), 3067–3075, [DOI](https://doi.org/10.1090/S0002-9939-09-09837-2).

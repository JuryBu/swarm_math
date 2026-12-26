# Quadratic-size rational witnesses for rank loss in the real elliptope

## Abstract

How many unit vectors are needed before imposing a real rank limit \(r\) costs a fixed multiple of \(1/r\) in a positive semidefinite quadratic objective? With the multiple specified, we prove an order-sharp quadratic bound. A sum of integer squares on \(d^2\) vertices gives relative loss at least \(36(d-r)/(625r(d-1))\), for any \(d>r\). Its incidence structure comes from the pair tests in the \(\mathrm{CHSH}(d)\) family. A second proof uses only the Gram matrix of a sparse, rational, weighted tight frame. An extreme-point rank bound gives the matching lower exponent. For the explicit loss target \(9/(5000r)\) we obtain exact minimum matrix orders \(T_{r+1}=(r+1)(r+2)/2\) for \(1\le r\le16\) (using \((3,4,5)\) through \(r=15\) and \((20,21,29)\) at \(r=16\)). We explicitly compare against a quadratic-order corollary deducible from Vértesi--Pál's 2008 distance-sum extrema (whose PSD lift saturates below \((17\sqrt{2}-24)/2\approx0.0208\)) and show how our elementary Welch-bound and tight-frame constructions cover the entire range \(0<c<1/16\) (including \(18/625=0.0288\)) without universal-optimality machinery. The results concern *every* rank-constrained feasible point, not merely a suboptimal critical point. For comparison we give exact second-order and local-optimality certificates at the known, different, linear threshold for local traps.

## 1. Which dimension question?

Let \(\mathcal E_m=\{X\in\mathbb S^m:X\succeq0,\ X_{ii}=1\}\), and write
\[
 v_r(A)=\max_{\|y_i\|=1,\ y_i\in\mathbb R^r}\langle A,YY^\top\rangle,\qquad
 v_\infty(A)=\max_{X\in\mathcal E_m}\langle A,X\rangle .
\]
The maximum exists in both cases; \(v_\infty=v_m\). Define, for \(c>0\),
\[
 N_c(r)=\min\{m:\exists\,0\ne A\succeq0,\quad
             1-v_r(A)/v_\infty(A)\ge c/r\}.
\tag{1}
\]
An empty minimum is infinity. The denominator is positive because the identity is feasible and \(\mathrm{tr}\,A>0\).

Liu, Ma and Zhang [1, §5, eq. (18), Lemma 5.1] use \(m=M(r)\) for an *existential witness size*, leaving both the positive constant \(c_0\) and the sufficiently large starting rank unspecified. Following Proposition 5.2, they ask about polynomial witness size and its order. They do not define a minimum over local extrema, state a previously proved optimal exponent, or prescribe a best possible coefficient. Equation (1) makes the minimum and its coefficient explicit. The results below answer the existential polynomial-size question and pin down the minimum's order for the stated range of coefficients. They do not assert the same upper bound for every attainable coefficient, in particular at the sharp Grothendieck constant.

**Theorem 1.** Put \(\kappa=36/625\). For integers \(d>r\ge1\) there is an explicit integer PSD cost of order \(d^2\) with
\[
   1-\frac{v_r}{v_\infty}\ \ge\ \kappa\,\frac{d-r}{r(d-1)}.
\tag{2}
\]
In particular \(N_{18/625}(r)\le4r^2\). More generally \(N_c(r)=\Theta_c(r^2)\) for every fixed \(0<c<1/16\). If \(c=9/5000\), one may use \(d=\max\{r+1,\lceil(32r-1)/31\rceil\}\). For that same \(c\), \(N_c(r)=(r+1)(r+2)/2\) for \(1\le r\le16\) (with \((3,4,5)\) certifying \(1\le r\le15\) and \((20,21,29)\) certifying \(r=16\), \(N_{9/5000}(16)=153\)). All bounds concern the **matrix order** \(m\), not bit complexity of dense inputs or runtime of nonconvex solvers.

The manuscript gives proofs, rather than treating finite computations as grounds for the asymptotic claim. The constant \(1/16\) bounds the reach of one argument, not the best possible coefficient.

## 2. An integer sum of squares on paired observations

Use \(d\) primary unit vectors \(x_i\) and two auxiliary unit vectors \(y_{ij}^+,y_{ij}^-\) for every unordered pair \(i<j\). There are \(d+2\binom d2=d^2\) vectors. Maximize the sum over pairs and signs of
\[
 \|3x_i+s4x_j+5y_{ij}^s\|^2,\qquad s\in\{-1,1\}.
\tag{3}
\]
Writing the coefficient rows as \(b_{ijs}=3e_i+s4e_j+5e_{ijs}\), the cost on the elliptope is \(A=\sum b_{ijs}b_{ijs}^\top\succeq0\). This is a weighted, PSD-completed version of a familiar pair-incidence test: both signs compare the same two primary vectors to two independent responses. That signed pair-incidence pattern and its two-root orthogonality principle have direct antecedents: Vértesi and Pál [12, §III eqs. (17b,c), §IV eq. (19)] introduced the opposite-sign \(Y\) family and pair-distance \(Z\) family prior to Slofstra [11, Proposition 7.1] and Ostrev [8] (see §7 for an explicit quantitative comparison against the PSD lift of [12, p. 6]). We use real vector rank, not Hilbert-space dimension of an implementation.

**Exact unrestricted dual certificate.** Replace \(+5e_{ijs}\) in \(b_{ijs}\) by \(-5e_{ijs}\), obtaining \(h_{ijs}\). The matrix \(A+\sum hh^\top\) is diagonal: each pair contributes \(36,64\) to its two primary coordinates and \(50,50\) to its two auxiliary coordinates. Its trace is \(200\binom d2\). The slack is thus a rational sum of squares. This bound is attained at \(x_i=e_i,\ y_{ij}^s=(3e_i+s4e_j)/5\): every row of the slack factor annihilates this feasible factor. In particular, \(v_\infty=200\binom d2\).

**All low-rank vectors.** Fix the primary vectors and let \(t=\langle x_i,x_j\rangle\). The best auxiliary vectors align with \(3x_i+s4x_j\), which are nonzero. The two terms for this pair sum to
\[
 100+50\{\sqrt{1+\beta t}+\sqrt{1-\beta t}\},\qquad \beta=24/25 .
\]
For \(|z|\le1\), let \(u=(\sqrt{1+z}+\sqrt{1-z})/2\). Twice using \(\sqrt{1-v}\le1-v/2\) gives \(u^2=(1+\sqrt{1-z^2})/2\le1-z^2/4\), then \(u\le1-z^2/8\). The relative loss against 200 is at least \(\beta^2t^2/16\). This is a pointwise bound, before any optimization over the primary vectors.

Let \(G\) be their \(d\times d\) Gram matrix. Its trace is \(d\), and its rank is at most \(r\). Cauchy–Schwarz on the eigenvalues gives \(\operatorname{tr}(G^2)\ge d^2/r\); subtracting the \(d\) diagonal contributions shows that the average \(t^2\) over unordered pairs is at least \((d-r)/(r(d-1))\). This is the real frame-potential or Welch bound [9]. Combining the estimates gives (2). Choosing \(d=2r\) proves the first uniform coefficient. Choosing \(32(d-r)\ge d-1\) gives the displayed \(d\) for \(9/5000\).

**Other coefficients.** Replace \(3,4,5\) by positive integers \(a,b,h\) with \(a^2+b^2=h^2\). Exactly the same normalizations give \(\kappa=(2ab/h^2)^2/16\): the full score per pair is \(8h^2\), and the fraction of that score depending on the two square roots is unchanged. Rational unit vectors are dense on the circle by \(((1-t^2)/(1+t^2),2t/(1+t^2))\), \(t\in\mathbb Q\). Make \(a/h,b/h\) as close as desired to \(1/\sqrt2\), ensuring \(\kappa>c\). For instance, \(d=\max\{r+1,\lceil(\kappa r-c)/(\kappa-c)\rceil\}\) then suffices. This argument gives explicit costs after choosing a triple for the fixed \(c\).

**One auxiliary per pair.** A simpler variant cuts the vertex count to \(T_d=d(d+1)/2\). Let \(l_{ij}=3e_i+4e_j-5e_{ij}\). Embed the diagonal \(D_{ij}=\mathrm{Diag}(36,48,60)\) on these three coordinates. The cost \(A=\sum(D_{ij}-l_{ij}l_{ij}^\top)\) is PSD: weighted Cauchy–Schwarz with weights \(3,4,5\) gives \((3a+4b-5c)^2\le12(3a^2+4b^2+5c^2)\). The full optimum is \(144\binom d2\); the slack \(\sum l_{ij}l_{ij}^\top\) vanishes on \(x_i=e_i,\ y_{ij}=(3e_i+4e_j)/5\). For primary inner product \(t\), the least possible squared residual on a pair is
\[
 (\sqrt{25+24t}-5)^2=\frac{576t^2}{(\sqrt{25+24t}+5)^2}\ \ge\ 4t^2 .
\]
The last inequality uses \(\sqrt{25+24t}\le7\). The same trace argument thus gives
\[
 1-v_r/v_\infty\ge\frac{d-r}{36r(d-1)},\qquad m=T_d .
\tag{3a}
\]
At \(d=r+1\) the right side is \(1/(36r^2)\). This is at least \(9/(5000r)\) for every \(r\le15\), giving \(N_{9/5000}(r)=T_{r+1}\) for \(1\le r\le15\) upon application of the lower bound in §4. Replacing \((3,4,5)\) by a general Pythagorean triple \((a,b,h)\) with diagonal \((a+b+h)\mathrm{Diag}(a,b,h)\) yields relative loss coefficient \((2ab)^2/(a+b+h)^4\) before the Welch factor; for \((20,21,29)\) this equals \(36/1225\), which at \(r=16\) gives \(36/(1225\cdot 16^2)=9/78400 > 9/(5000\cdot 16)\) and certifies \(N_{9/5000}(16)=T_{17}=153\). Thus the cutoff at \(r=15\) (or \(r=16\)) reflects only the chosen Pythagorean triple rather than any discontinuity in the problem. For arbitrary \(r\) and this fixed \(c\), \(d=\max\{r+1,\lceil(r-36c)/(1-36c)\rceil\}\) suffices in (3a), with leading witness size \(r^2/[2(1-36c)^2]\). Equation (3a) quantifies the rigidity of the older single-pair-direction construction rather than claiming priority for that configuration.

## 3. A sparse tight-frame proof without response variables

For an independent construction, let \(d=2r+1\) and index coordinates cyclically modulo \(d\). Give the \(d\) coordinate axes total mass \(1/2\), equally. For every arc \(i\to i+k\), \(1\le k\le r\), take \((3e_i\pm4e_{i+k})/5\) and give each resulting vector mass \(1/(2d(d-1))\). The arcs orient all unordered pairs exactly once. Write \(U\) for the matrix of these \(d^2\) unit rows, \(W\) for the positive diagonal of their masses, and \(\mathbb E\) for weighted average. Opposite signs cancel mixed moments, and each vertex occurs \(r\) times in each role, so
\[
       U^\top WU=I_d/d,\qquad A=dWUU^\top W.
\]
The full score is 1: \(X=UU^\top\) attains it. The diagonal dual \(W\) is feasible since
\[
 W-A=(I-dUU^\top W)^\top W(I-dUU^\top W)\succeq0,\qquad (W-A)U=0 .
\]

**Lemma 2 (factor-norm duality).**
\[
   v_r(A)=\max_{\substack{Q\succeq0,\ {\rm tr}\,Q=d\\{\rm rank}\,Q\le r}}
                  (\mathbb E\sqrt{u^\top Q u})^2 .
\tag{4}
\]
Indeed the square root of the primal score at \(Y\) is \(\sqrt d\|U^\top WY\|_F\). Dualize the Frobenius norm against a \(d\times r\) matrix \(B\) of unit Frobenius norm and interchange two maxima on compact sets. For fixed \(B\), each row of \(Y\) can attain its support value \(\|B^\top u\|\) independently, including the zero case. Set \(Q=dBB^\top\); every admissible \(Q\) has such a factor.

Put \(q=u^\top Q u\), \(s=\mathbb E\sqrt q\). Isotropy gives \(\mathbb E q=1\), hence \(1-s^2\ge1-s=\tfrac12\mathbb E(\sqrt q-1)^2\). Let \(J=\{i:Q_{ii}\le4\}\) and \(k=|J|\); trace gives \(k\ge3d/4\). For retained axes, \((\sqrt q+1)^2\le9\). For observations on retained pairs, \(|Q_{ij}|\le\sqrt{Q_{ii}Q_{jj}}\) implies \(q\le4(3/5+4/5)^2<8\), so \((\sqrt q+1)^2\le16\). On a retained pair the two observations equal \(\mu\pm\beta Q_{ij}\) for a common \(\mu\); the sum of their squared deviations from 1 is at least \(2\beta^2Q_{ij}^2\).

It follows that
\[
 \mathbb E(\sqrt q-1)^2
 \ge {1\over18d}\sum_{i\in J}(Q_{ii}-1)^2+
      {\beta^2\over16d(d-1)}\sum_{i<j\in J}Q_{ij}^2
 \ge {\beta^2\over32d(d-1)}\|Q_{JJ}-I_k\|_F^2 .
\]
The principal block has rank at most \(r\), so its distance squared to the identity is at least \(k-r\ge d/4\) by its nullity. Combining with (4) and \(d-1=2r\) proves the relative gap \(9/(5000r)\). In particular there is no need for random sampling, an epsilon-net argument or asymptotic quadrature. The axes and signed pairs need not constitute a spherical design of degree four.

## 4. Dimension lower bound and a finite sharp range

Put \(T_k=k(k+1)/2\). If \(X=UU^\top\) is an extreme point of \(\mathcal E_m\) of rank \(k\), the \(m\) forms \(H\mapsto u_i^\top H u_i\) separate symmetric \(k\times k\) matrices. Otherwise nonzero \(H\) in their common kernel gives the distinct feasible perturbations \(U(I\pm\epsilon H)U^\top\) for sufficiently small \(\epsilon>0\). Thus \(T_k\le m\), the elliptope instance of Pataki's extreme-point bound [2]. Maximizing a linear function on this compact convex set produces an extreme maximizer. If \(m<T_{r+1}\), there is always a maximizer of rank at most \(r\), for every cost; \(N_c(r)\ge T_{r+1}\). This completes the order estimate and, with (3a), the exact small-order assertion of Theorem 1.

The qualitative positive-gap threshold \(T_{r+1}\) is classical via extreme correlation matrices, not itself a quantitative bound [3]. The following conditioning estimate supplies an explicit quantitative guarantee at that order. Take \(d=r+1,\ m=T_d\); the rows of \(U\) are \(e_i\) and \((3e_i+4e_j)/5\) for \(i<j\). Use as the cost the unweighted orthogonal projector \(P=U(U^\top U)^{-1}U^\top\). It is rational; \(I-P\) is a dual slack, and \(v_\infty(P)=m\). Equality for a factor means \(Y=UZ\); its unit constraints force the diagonal of \(ZZ^\top\) to be one and then each off-diagonal entry to be zero. Hence equality requires rank \(d\).

For arbitrary width \(r\), write \(UZ=PY,\ R=(I-P)Y,\ E=\|R\|_F^2=m-\langle P,YY^\top\rangle\). The symmetric matrix \(H=ZZ^\top-I_d\) has \(\|H\|_F^2\ge1\) because \(ZZ^\top\) is singular. Let \(b_i=u_i^\top H u_i\) denote its measurements, labeling them \(b_i\) on axes and \(b_{ij}\) on pairs. With \(\alpha=3/5,\ \eta=4/5,\ \beta=2\alpha\eta\),
\[
 \beta H_{ij}=b_{ij}-\alpha^2 b_i-\eta^2 b_j .
\]
Applying \((p-q)^2\le2p^2+2q^2\) and
\((\alpha^2 b_i+\eta^2 b_j)^2\le\alpha^2 b_i^2+\eta^2 b_j^2\) yields
\[
 \|H\|_F^2\le K_r\bigg(\sum_i b_i^2+\sum_{i<j}b_{ij}^2\bigg),
 \qquad K_r=\max\{625/144,\ 1+25r/9\}.
\tag{5}
\]
Indeed, every axis is incident to \(r\) pairs with coefficient at most \(16/25\); the coefficient of the pair-measurement sum is \(4/\beta^2\).

Since the rows of \(Y\) have norm one, \(|\|u_i^\top Z\|-1|\le\|R_i\|\). If \(E<1/100\), the second factor \(\|u_i^\top Z\|+1\) is at most \(21/10\). Hence \(\sum b^2\le(441/100)E\), giving
\[
 E\ \ge\ \min\{1/100,\ 100/(441K_r)\}.
\tag{6}
\]
For \(r=1,\ldots,7\), \(cT_{r+1}/r<1/100\) and \((441/100)K_rcT_{r+1}/r<1\) at \(c=9/5000\). For an explicit uniform check, \(T_{r+1}/r=(r+3+2/r)/2\le36/7\) throughout this range and \(K_r\le184/9\). Thus (6) implies \(E/m\ge c/r\) for all such factors. This gives an independent proof for the first seven orders, \(3,6,10,15,21,28,36\) (the cutoff at \(r=7\) is purely an artifact of the conditioning inequality (6), not of the theorem). The one-auxiliary proof extends exactness through \(r=15\) with \((3,4,5)\) and to \(r=16\) (\(N_{9/5000}(16)=153\)) with \((20,21,29)\). Neither argument determines the exact order for all larger ranks or for an unspecified coefficient.

## 5. Constraint graphs and diagonal inequalities

Here the graph encodes constraints on entries, not the support of the objective. As in [1, Prop. 5.2], put one of the costs above on an independent set of a prescribed simple graph, zero elsewhere, and impose \(X_{ij}=0\) on edges. Extend the unrestricted solution by an identity block; every width-\(r\) solution restricts to unit vectors on the independent set and obeys the same gap. If \(r\ge\Delta+1\), a proper coloring gives a feasible width-\(r\) factor by assigning distinct coordinate vectors to colors. More precisely, any assignment on the independent set extends: process remaining vertices one at a time and choose a unit vector orthogonal to their at most \(\Delta\) assigned neighbors. For \(d=2r\), an independent set of size \(4r^2\) suffices. Greedy deletion guarantees such a set if \(n\ge4(\Delta+1)r^2\). Taking \(r=\Delta+1\) gives the explicit sufficient condition \(n\ge4(\Delta+1)^3\). It is a sufficient degree regime, not a necessary threshold for each graph.

One can replace unit diagonals by \(0\le X_{ii}\le1\) in these examples. In the unrestricted anchor block a linear objective with PSD cost is a convex quadratic in each individual vector on its unit ball, with the others fixed. One may maximize successively on the boundary without decreasing the score; this holds at every fixed positive width. Thus ball and sphere optimum values coincide there (also directly by the dual certificates). With graph constraints the anchor restriction still bounds the width-\(r\) value and the preceding full solution remains feasible. This addresses one specific diagonal relaxation, not arbitrary diagonal polyhedra. For example, with only trace one and no edges, a top eigenvector always gives a rank-one optimum.

## 6. Why a local minimum is a different certificate

For minimization of cost \(C\) over the unit-row factor \(Y\), let \(S=C-\operatorname{Diag}\lambda\); the critical equations are \(SY=0\) and the second-order test is \(2\operatorname{tr}(D^\top SD)\ge0\) for every \(D\) with \(\langle D_i,Y_i\rangle=0\). For maximization flip the sign of the objective, or use \(S=\operatorname{Diag}\lambda-A\) and test the negative objective Hessian. This is the smooth equality case of [1, Defs. 2.1–2.2]; with inequalities their critical cone also uses active sets and multiplier signs. A tangent-semidefinite Hessian does not in itself prove local optimality.

There are three distinct results. Pataki's bound gives an *optimum of low rank*; it makes no assertion about local algorithms. Boumal, Voroninski and Bandeira [4] give generic optimality for smooth regular problems, in particular for the elliptope with \(T_r>n\); their deterministic Max-Cut result gives optimality for *all* costs if \(2r>n\). Waldspurger and Waters [5] exhibit positive-measure families of bad Max-Cut costs when \(T_r+r\le n\), even with a rank-one SDP optimum. O'Carroll, Srinivas and Vijayaraghavan [6] obtain bad local minima for every \(2\le r\le n/2\), without a positive-measure assertion throughout that range. Consequently the smallest order for existence of a bad local optimum is \(2r\) for \(r\ge2\). It is not (1).

For clarity one can prove the deterministic \(2r>n\) bound directly. If \(Y\) has deficient column rank, test \(D=zv^\top\) with \(Yv=0,\ v\ne0\); the second-order test forces \(S\succeq0\). If \(Y\) has full column rank, the map \(B\mapsto\mathrm{diag}(YBY^\top)\) on symmetric \(B\) has image of dimension at least \(r\): the outer products of \(r\) independent rows are independent by a change of basis. Were \(Su=\lambda_-u,\ \lambda_-<0\), the map \(v\mapsto\mathrm{diag}(u)Yv\) modulo that image would have a nonzero kernel since \(n-r<r\). Choose a symmetric \(B\) and a nonzero \(v\) with \(\mathrm{diag}(YBY^\top)=-\mathrm{diag}(u)Yv\) (only \(v\) needs to be nonzero). Then \(D=YB+uv^\top\) is tangent and has negative curvature because \(SY=0\), impossible. Thus \(S\succeq0\), a global dual certificate.

**An exact certificate at the known boundary.** Take \(n=2r,\ r\ge2,\ a=2/(2r-1)\), \(L=I_r-a\mathbf1\mathbf1^\top\), \(B=[I_r;-I_r]\), \(S=BLB^\top\), \(A=2I_{2r}-S\succeq0\). Maximize \(\langle A,YY^\top\rangle\). This is an instance of the axial construction [6], up to vertex sign changes and a diagonal shift. At \(Y_0=[I_r;I_r]\), all multipliers are 2, \(SY_0=0\), and the score is \(4r\). In the tangent quadratic form for minimization of the negative objective take the differences of the top and bottom row variations. Column \(k\) has its \(k\)-th entry zero; the block on the remaining indices is \(I_{r-1}-a\mathbf1\mathbf1^\top\). Its leading minor of size \(j\) is \(1-ja>0\) for \(1\le j\le r-1\), so its exact \(LDL^\top\) pivots are \((1-ja)/(1-(j-1)a)\). Symmetric row variations are flat. In an orthonormal sum/difference basis the full negative-objective Hessian has eigenvalues \(0,\ 4,\ 4(1-(r-1)a)\) of multiplicities \(r(r-1),\,r(r-2),\,r\) respectively.

To check **local** optimality, for unit pairs \((p_i,q_i)\) sufficiently near \((e_i,e_i)\) put \(z_i=p_i-q_i\), \(h_i=(p_i+q_i)/\|p_i+q_i\|\); then \(z_i\perp h_i\). With \(\Pi_i=I-h_ih_i^\top\), Cauchy–Schwarz or the adjoint of the sum map gives \(\|\sum z_i\|^2\le\|\sum\Pi_i\|_{\rm op}\sum\|z_i\|^2\). At the center the operator norm is \(r-1<1/a\), and the strict inequality persists in a neighborhood. Thus \(\langle S,YY^\top\rangle=\sum\|z_i\|^2-a\|\sum z_i\|^2\ge0\) there. This is a genuine, non-strict, local maximum of the positive-cost problem, hence a local minimum for its negative.

The global optimizer is rank one: \(z=(\mathbf1_r,-\mathbf1_r)\), and \(zz^\top\) attains \(2r[2+2(ar-1)]\). Indeed \(S\) acts by zero on symmetric pairs and by \(2L\) on antisymmetric pairs. Thus \(A\succeq0\) and \([2+2(ar-1)]I-A\succeq0\) annihilates \(z\). The local point's relative loss is exactly \(1/(2r)\) but the **representation loss at width \(r\) is zero**. Conversely, the witnesses in Theorem 1 separate every width-\(r\) feasible point, including the global maximizers of the factor problem, from the SDP optimum. That statement alone does not identify a nonglobal local maximizer relative to the factor problem. A width-\(r\) global maximizer for a positive-gap instance has rank exactly \(r\): compact smooth spheres supply the second-order condition, and a rank-deficient such point would be globally SDP-optimal by the test above.

**A rational low-rank KKT certificate on a genuine representation-gap instance.** Unlike the preceding trap, the following instance has no width-\(r\) solution attaining the unrestricted optimum. It also specifies the actual low-rank point, rather than invoking existence by compactness. Fix \(r\ge2,\ d=r+1\), one auxiliary per pair, and put
\[
 a=r,\quad b=2,\quad h=r+1/r,\quad
 \ell_{ij}=a e_i+b e_j-h e_{ij},\qquad K=\sum_{i<j}\ell_{ij}\ell_{ij}^{\top}.
\]
Minimize \(\langle K,X\rangle\). Equivalently, maximize the PSD cost \(D-K\), where \(D\) is the sum of three-coordinate diagonals \((a+b+h)\mathrm{Diag}(a,b,h)\); PSD follows by the weighted inequality used in (3a). Its unrestricted optimum is \(\mathrm{tr}\,D\): take primary inner products \(t_0=(h^2-a^2-b^2)/(2ab)=(-2+r^{-2})/(4r)\) for distinct indices, then take \(y_{ij}=(ax_i+bx_j)/h\). The primary Gram has eigenvalues \(1-t_0\) and \(1+rt_0>1/2\), and the slack factor annihilates this assignment. Conversely, zero residual forces exactly this full-rank Gram, impossible at width \(r\). Indeed every width-\(r\) assignment loses at least \((2ab)^2/[8\binom d2(a+b+h)^4]\) in relative score: subtract the target Gram from the rank-deficient primary Gram and test on a unit null vector to see that the squared Frobenius error exceeds \(1/4\); its off-diagonal square sum over unordered pairs therefore exceeds \(1/8\). On each pair the squared residual is at least \((2ab)^2(t-t_0)^2/(a+b+h)^2\).

At the low-rank point take the \(d\) vertices of the regular unit simplex, inner product \(t_*=-1/r\), and set \(y_{ij}=(ax_i+bx_j)/r\); these are unit because the numerator has norm \(r\). The residual per pair is \((h-r)^2=1/r^2\). Here is an exact second-order check. Upon optimizing out each auxiliary the per-pair residual is \(g(t)=(\sqrt{a^2+b^2+2ab t}-h)^2\); its derivatives at \(t_*\) are
\[
  g'=-4/r,\qquad g''=8(1+r^{-2}).
\]
Tangential first derivatives vanish since \(\sum_{i<j}t_{ij}=(\|\sum x_i\|^2-d)/2\) has stationary value at the centered simplex. For row-tangent velocities \(D_i\), put \(s_{ij}=D_i^\top x_j+x_i^\top D_j\). The reduced Hessian is
\[
 g''\sum_{i<j}s_{ij}^2+g'\|\sum_iD_i\|^2 .
\]
The simplex is a tight frame: \(\sum x_i x_i^\top=(d/r)I_r\). Since \(\sum_{j\ne i}s_{ij}=x_i^\top\sum_jD_j\), Cauchy–Schwarz gives \(\|\sum D_i\|^2\le 2r^2/d\sum_{i<j}s_{ij}^2\). Thus the reduced quadratic form is at least \(8r^{-2}\sum s_{ij}^2\). Its kernel consists exactly of common infinitesimal rotations: if all \(s_{ij}=0\), the row sums imply \(\sum D_i=0\), and then the first \(r\) independent primary vectors define a linear map \(x_i\mapsto D_i\) respecting the unique sum relation; vanishing Gram derivative makes it skew-symmetric.

For arbitrary unit \(y\) and \(p=ax_i+bx_j\ne0\) the identity
\[
 \|p-hy\|^2=(\|p\|-h)^2+h\|p\|\,\|y-p/\|p\|\|^2
\]
adds a positive quadratic penalty for any auxiliary velocity not following its primary pair. The full Hessian consequently has only the \(r(r-1)/2\) rotational zero modes. The action is free at the full-rank configuration; fixing a smooth orthogonal gauge on the first \(r\) rows gives positive Hessian on the slice and a strict local minimum there. In the unfixed space the orbit consists of equal-value minima. We do not assert that this point is nonglobal *within* width \(r\) or that its relative loss has the larger rate of (2).

No irrational input is needed for the finite certificate. Use the first \(r\) simplex vertices as the coordinate basis with rational Gram matrix \(G_{kk}=1,\ G_{k\ell}=-1/r\); the last vertex is minus their sum. With rows \(V\) in these coordinates, the local multipliers for minimizing \(K\) are \(\lambda_i=(KV)_i G V_i^\top\). The ordinary rank-\(r\) Euclidean factor is obtained by any isometry from this rational metric, which preserves all bilinear certificates. A rational tangent basis for row \(i\), using any nonzero coordinate \(j\) of \(w=V_iG\), consists of \(e_k-(w_k/w_j)e_j,\ k\ne j\). Hence the Hessian entry for row-basis directions \((i,p),(j,q)\) is \(2(K-\operatorname{Diag}\lambda)_{ij}\,pGq^\top\), a rational number. For \(r=2,3,4\) its dimensions are \(6,20,45\), with nullities \(1,3,6\) respectively. This permits direct rational semidefinite elimination on the entire tangent matrix.

## 7. Context and limits

Briët, de Oliveira Filho and Vallentin [7] treat the PSD Grothendieck problem and its limiting constant \(\gamma(r)=\tfrac{2}{r}(\Gamma((r+1)/2)/\Gamma(r/2))^2\). Their finite-instance asymptotic sharpness and the spherical model of Briët, Buhrman and Toner [10] are the backdrop for [1]. In the 2009 preprint of [7], Theorem 1.4 and §6 discuss sharpness; theorem numbering changes between versions. We do not purport to attain the optimal asymptotic coefficient. The sparse coordinate geometry has antecedents in the extreme-correlation constructions of Li and Tam [3, §2.1, pp. 905–906]; the pair test and frame-potential bound have direct antecedents in Vértesi and Pál [12, 13], Slofstra [11, Prop. 7.1], Ostrev [8], and Welch [9]. **Explicit comparison with the Vértesi–Pál distance-sum corollary.** Setting \(n=2r\), \(b=\binom{n}{2}\), and lifting the \(Z\)-family of [12, §V, p. 6] to the integer PSD objective \(F=\sum_{i<j}\|x_i-x_j+y_{ij}\|^2\) on \(n+b=2r^2+r\) vertices gives unrestricted optimum \(n^2+b+2n\sqrt{n(n-1)/2}\) (attained by the centered regular simplex) and width-\(r\) optimum \(n^2+b+4r[1+(r-1)\sqrt{2}]\) (attained by the centered cross-polytope; see [12, p. 6] and the universal optimality framework of Cohn and Kumar [14, Table 1, Thm. 1.2]). Expanding in \(1/r\) yields the limiting relative-gap coefficient \(\lim_{r\to\infty} r(1-F_r/F_\infty)=(17\sqrt{2}-24)/2\approx0.020815 > 9/5000\). Thus the qualitative quadratic exponent \(O(r^2)\) for sufficiently small positive \(c < (17\sqrt{2}-24)/2\) already follows as a corollary of [12] via this PSD lift (though [12] did not state the LMZ problem or Theorem 1). The distinct contributions of the present paper beyond that corollary are: (i) extending quadratic-size explicit rational PSD witnesses across the entire coefficient range \(0<c<1/16=0.0625\) (in particular \(18/625=0.0288 > (17\sqrt{2}-24)/2\)), (ii) giving elementary all-\(r\) proofs (both paired-response Welch and response-free sparse tight-frame duality) that require no universal optimality theorem, (iii) establishing exact sharp minimum orders \(N_{9/5000}(r)=T_{r+1}\) for \(1\le r\le16\) and explicit graph/ball extensions matching [1, Prop. 5.2], and (iv) supplying exact rational full-tangent KKT/Hessian certificates on a genuine positive-representation-gap instance.

As a control, the PSD centering cost \(I-\mathbf1\mathbf1^\top/n\) at odd \(n\) has \(v_\infty=n\) and \(v_1=n-1/n\): a regular simplex centers the unrestricted unit vectors; signs have minimum absolute sum 1. Thus relative gaps \(1/9,1/25,1/49\) occur already at *fixed* width one and orders 3, 5, 7. At width two a regular polygon attains the full score. Such numbers alone cannot identify the rank or establish a rate for growing rank.

The best leading constant in witness order, exact \(N_c(r)\) beyond the certified range, and the cost in order of approaching the sharp Grothendieck coefficient remain unresolved here. No claim about a landscape for all sparse cost matrices, or about polynomial-time computation of a global factor optimizer, is needed.

## References

1. Z. Liu, B. Ma and J. Zhang, [The Grothendieck Landscape for a Class of SDPs](https://arxiv.org/pdf/2612.40367v1), 24 December 2026, especially definitions on pp. 4–5 and §5 on pp. 16–17.
2. G. Pataki, [On the rank of extreme matrices in semidefinite programs and the multiplicity of optimal eigenvalues](https://doi.org/10.1287/moor.23.2.339), Math. Oper. Res. 23 (1998), Theorem 2.1.
3. C.-K. Li and B.-S. Tam, [A note on extreme correlation matrices](https://doi.org/10.1137/S0895479892240683), SIAM J. Matrix Anal. Appl. 15 (1994), 903–908, §2.1, pp. 905–906.
4. N. Boumal, V. Voroninski and A. S. Bandeira, [The non-convex Burer–Monteiro approach works on smooth semidefinite programs](https://arxiv.org/abs/1606.04970), NeurIPS 2016 (corrected version); and [Deterministic guarantees for Burer–Monteiro factorizations of smooth semidefinite programs](https://arxiv.org/pdf/1804.02008), Comm. Pure Appl. Math. (2020), Corollary 5.11.
5. I. Waldspurger and A. Waters, [Rank optimality for the Burer–Monteiro factorization](https://doi.org/10.1137/19M1255318), SIAM J. Optim. 30 (2020), Max-Cut specialization.
6. L. O'Carroll, V. Srinivas and A. Vijayaraghavan, [The Burer–Monteiro SDP method can fail even above the Barvinok–Pataki bound](https://proceedings.neurips.cc/paper_files/paper/2022/file/ca92ff06d973ece92cecc561757d500e-Paper-Conference.pdf), NeurIPS 2022, Theorem 1, Propositions 5–6 and Lemma 1.
7. J. Briët, F. M. de Oliveira Filho and F. Vallentin, [The positive semidefinite Grothendieck problem with rank constraint](https://arxiv.org/abs/0910.5765), ICALP 2010; [October 2009 version with Theorem 1.4](https://optimization-online.org/wp-content/uploads/2009/10/2443.pdf).
8. D. Ostrev, [The structure of nearly-optimal quantum strategies for the CHSH(n) XOR games](https://www.rintonpress.com/xxqic16/qic-16-1314/1191-1211.pdf), Quantum Inf. Comput. 16 (2016), 1191–1211.
9. L. R. Welch, [Lower bounds on the maximum cross correlation of signals](https://doi.org/10.1109/TIT.1974.1055219), IEEE Trans. Inf. Theory 20 (1974), 397–399.
10. J. Briët, H. Buhrman and B. Toner, [A generalized Grothendieck inequality and nonlocal correlations that require high entanglement](https://doi.org/10.1007/s00220-011-1280-3), Comm. Math. Phys. 305 (2011).
11. W. Slofstra, [Lower bounds on the entanglement needed to play XOR non-local games](https://arxiv.org/abs/1007.2248), J. Math. Phys. 52 (2011), §7.1, Proposition 7.1.
12. T. Vértesi and K. F. Pál, [Generalized Clauser–Horne–Shimony–Holt inequalities maximally violated by higher-dimensional systems](https://arxiv.org/pdf/0712.4225), Phys. Rev. A 77 (2008), 042106, §§III–V.
13. T. Vértesi and K. F. Pál, [Bounding the dimension of bipartite quantum systems](https://arxiv.org/pdf/0812.1572), Phys. Rev. A 79 (2009), 042106, §III.
14. H. Cohn and A. Kumar, [Universally optimal distribution of points on spheres](https://arxiv.org/pdf/math/0607446), J. Amer. Math. Soc. 20 (2007), 99–148, Table 1 and Theorem 1.2.

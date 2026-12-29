# A two-scale compactness test for differences of weighted composition operators

## Abstract

For two individually bounded weighted composition operators from the Hardy-Hilbert space of the disk to a weighted Bergman space, we prove that their difference is compact exactly when the two integrals in Conjecture 5.3 of Du, Tong and Yang tend to zero. The nonlocal step concerns pairs whose pseudohyperbolic distance is bounded below but whose Euclidean separation can be arbitrarily small. A kernel test controls the mass of endpoints in a window **provided the separation is at least a fixed multiple of the window size**. We turn this truncated window estimate into compactness by stopping a dyadic martingale at relative changes. No radial majorant of the weights is required.

## 1. Statement and preliminaries

Let \(\mathbb D\) be the open unit disk, \(m\) normalized arclength on its boundary, and \(dA=dx\,dy/\pi\). For \(\alpha>-1\) use the measure \(d\nu=(1+\alpha)(1-|w|^2)^\alpha dA(w)\). The weighted Bergman space \(A_\alpha^2\) consists of analytic functions in \(L^2(\nu)\). Write \(H^2\) for the analytic functions with \(\sup_{0<r<1}\int |f(r\zeta)|^2dm(\zeta)<\infty\). By Parseval this norm squared is \(\sum_{n\ge0}|a_n|^2\) for \(f(z)=\sum a_n z^n\), and identifies \(f\) isometrically with its \(L^2(m)\) boundary series \(F\). Let \(\varphi,\psi:\mathbb D\to\mathbb D\) be analytic and \(u,v\) analytic on \(\mathbb D\). Throughout, \(p=\varphi(w),q=\psi(w),d=|p-q|\), and \(\rho=d/|1-\bar p q|\). We use the same letters \(u,v\) for their values at \(w\). Set
\[
Tf(w)=u f(p)-v f(q),\quad b=1-|z|^2,\quad A=1-\bar z p,\quad B=1-\bar z q.
\]
Define
\[
 P(z)=\int \frac{d^2 b^3}{|A|^2|B|^2}
          \left(\frac{|u|^2}{|A|^2}+\frac{|v|^2}{|B|^2}\right)d\nu,\qquad
 Q(z)=\int \frac{|u-v|^2 b^3}{|A|^2|B|^2}d\nu.                  \tag{1}
\]

**Theorem.** Suppose \(f\mapsto uf\circ\varphi\) and \(f\mapsto vf\circ\psi\) are bounded \(H^2\to A_\alpha^2\). Then \(T:H^2\to A_\alpha^2\) is compact if and only if \(P(z)\to0\) and \(Q(z)\to0\) as \(|z|\to1\).

These are precisely (5.12) and (5.13) in [1, v3]. The necessity and the sufficiency under the additional growth condition (5.1) are proved in [1, Thm. 5.2]. Our argument supplies sufficiency without (5.1). Standard results on *Bergman-domain* differences [2] or on *unweighted Hardy-to-Hardy* differences [3] are not assumed.

We use \(X\lesssim Y\) when \(X\le C Y\) with an absolute constant; dependence on a fixed parameter is indicated or specified locally. All boundary limits in (1) are unrestricted. An operator out of \(H^2\) is compact iff it takes every bounded weakly null sequence to a norm-null sequence: every bounded sequence in this separable Hilbert space has a weakly converging subsequence, as follows by diagonal extraction of its coefficients. Weak convergence to zero also implies local uniform convergence, including of derivatives, by Cauchy-Schwarz for the power series. Applying the two bounded operators to \(1\) yields \(\int(|u|^2+|v|^2)d\nu<\infty\).

### Necessity

For each \(z\) apply \(T\) to \(k(t)=b^{1/2}/(1-\bar z t)\) and \(\ell(t)=b^{3/2}t/(1-\bar z t)^2\). They converge weakly to zero: each fixed coefficient tends to zero, and their squared norms are \(1\) and \(1+|z|^2\), respectively, by the geometric series. Put \(X=Tk,\ Y=T\ell\). Direct subtraction gives
\[
 U=Y-(bq/B)X=\frac{b^{3/2}u(p-q)}{A^2B},\qquad
 V=Y-(bp/A)X=\frac{b^{3/2}v(p-q)}{AB^2}.
\]
Also \(b^{3/2}(u-v)/(AB)=(b/A)X-\bar z U\). Since \(|b/A|,|b/B|\le2\), the two \(L^2(\nu)\) norms of \(X,Y\) tending to zero force (1) to vanish. This includes arbitrary phases and coincident symbols.

## 2. Discretizing boundary values

Identify the circle with \(\mathbb R/\mathbb Z\); interval lengths are normalized. For any translated dyadic grid, include the whole circle as its root, and use half-open intervals. Write \(h=|I|,\ c_I\) for the angular midpoint as a unit vector, and
\[
 W_I=\{t:\arg(t)/(2\pi)\in I,\ h/2<1-|t|\le h\},\quad
 S_I=\bigcup_{L\subseteq I} W_L,\quad z_I=(1-h)c_I.
\]
Use a fixed angle at \(0\). Write \(I(t)\) for the unique interval with \(t\in W_{I(t)}\), and \(F_I=h^{-1}\int_I F\,dm\). For \(t\in S_I\),
\[
 |1-\overline{z_I}t|\le (2+\pi)h,\qquad h\le 1-|z_I|^2\le2h.       \tag{2}
\]
A finite positive measure on the disk is Hardy-Carleson when its mass in every Carleson square above an interval of length \(h\) is \(O(h)\); vanishing means the ratio tends uniformly to zero as \(h\downarrow0\). We use precise dyadic versions below, and do not replace full windows by single hyperbolic disks.

**Lemma 1 (Whitney comparison).** Uniformly in the translation,
\[
 \sum_I h\,\sup_{t\in W_I}|f(t)-F_I|^2\lesssim\|F\|_2^2.          \tag{3}
\]
Moreover, with \(U_I=\{x:|x-t|\le(1-|t|)/4\text{ for some }t\in W_I\}\),
\[
 \sum_I h^3\sup_{U_I}|f'|^2\lesssim\|F\|_2^2.                     \tag{4}
\]

*Proof.* For \(x\in U_I\), depth \(1-|x|\) lies in \([3h/8,5h/4]\). Average \(|f'|^2\) on the disk of radius \(h/16\) about \(x\). All these disks belong to an enlargement \(V_I\) at depths between \(5h/16\) and \(21h/16\), and within Euclidean distance \(2h\) of \(W_I\). Then \(h^3\sup_{U_I}|f'|^2\lesssim\int_{V_I}(1-|y|^2)|f'(y)|^2dA(y)\). The enlargements have bounded overlap: the depth restriction permits a bounded number of levels at any point; at each fine level the angular displacement from \(I\) is \(O(h)\) (all radii are at least \(1/2\)), and there are finitely many coarse intervals. Now
\(\int(1-|y|^2)|f'|^2dA=\sum_{n\ge1}\frac{n}{n+1}|a_n|^2\).
This proves (4). Join \(t\in W_I\) to \(s_I=(1-h/2)c_I\) by a radial segment and a circular arc of total length at most \((1+\pi)h\), staying in the closure of \(W_I\) (with the harmless limiting interpretation at \(0\)). Consequently the error in replacing \(f(t)\) by \(f(s_I)\) satisfies (3).

For the remaining error, decompose the positive Fourier frequencies into bands \(N\le n<2N,\ N=2^j\), writing \(g\) for one band; the constant contributes zero. At the grid of \(M=1/h\) midpoints the error \(g(s_I)-G_I\) is obtained by multiplying its coefficients by
\[
 b_n=(1-h/2)^n-\frac{\sin(\pi n h)}{\pi n h}
\]
and sampling at the midpoints. Parseval for the finite Fourier transform and Cauchy-Schwarz within each residue class modulo \(M\) bound its squared discrete \(L^2\) norm by \((1+Nh)\max|b_n|^2\|g\|_2^2\); translation produces only unit phases. For \(x=Nh\le1\), \(|b_n|\lesssim x\) by \(1-(1-h/2)^n\le nh/2\) and averaging \(|e^{iy}-1|\le |y|\). For \(x\ge1\), \(|b_n|\le e^{-x/2}+1/(\pi x)\lesssim x^{-1}\). The level norm is therefore at most \(C\min(x,x^{-1/2})\|g\|_2\). The sequence \(\min(2^j,2^{-j/2})\), \(j\in\mathbb Z\), is summable. Triangle inequality at each level followed by the \(\ell^1*\ell^2\to\ell^2\) inequality (itself the triangle inequality for translated sequences) proves (3) for polynomials. Approximation by Taylor truncations and Fatou prove it for \(H^2\). \(\square\)

**Lemma 2 (dyadic embedding).** For nonnegative masses \(m_I\) with \(\sum_{I\subseteq K}m_I\le C_0 |K|\), one has \(\sum_I m_I |F_I|^2\le4 C_0\|F\|_2^2\). If the ratios tend uniformly to zero at fine levels, this quadratic form tends to zero along bounded weakly null sequences of boundary values.

*Proof.* At threshold \(\lambda\), take the maximal intervals with \(|F_I|>\lambda\). The sum of masses over qualifying intervals is at most \(C_0\,m\{M_{\rm dyad}|F|>\lambda\}\). The dyadic maximal function has \(L^2\) norm at most \(2\|F\|_2\): maximal intervals for averages of \(|F|\) give \(\lambda m\{M>\lambda\}\le\int_{\{M>\lambda\}}|F|\); integrating \(2\,d\lambda\) and using Cauchy-Schwarz yields the claim (first truncate the levels). Integration gives the embedding. For compactness restrict to \(|I|\le h_0\); the Carleson bound of this restriction tends to zero, since coarse \(K\) can be partitioned into intervals of length \(h_0\). The omitted finitely many averages tend to zero. \(\square\)

In particular a finite measure with vanishing dyadic square ratios integrates \(|f|^2\) compactly: use Lemma 2 for the averages with \(m_I=\mu(W_I)\), and (3) for the Whitney errors. In the latter sum the fine-level coefficient \(\mu(W_I)/h\) is small, while on the finitely many coarse boxes \(f\) tends uniformly to zero and the averages tend to zero.

## 3. A truncated tree embedding

Here and below, writing \(\epsilon_K\to0\) means uniformly as \(|K|\downarrow0\). The following lemma handles sums across arbitrarily many radial scales.

**Lemma 3.** Let \(\lambda\) be a finite positive measure on a space carrying a measurable assignment of dyadic intervals \(I\subseteq J\) in one grid. Suppose
\[
 \lambda\{I\subseteq K\}\le M|K|,\qquad
 \lambda\{I\subseteq K\subseteq J\}\le \epsilon_K|K|,\quad
 \sup_K\epsilon_K<\infty,\qquad\epsilon_K\to0.                    \tag{5}
\]
For bounded \(F_n\rightharpoonup0\) in \(L^2(m)\),
\[
 \int |(F_n)_I-(F_n)_J|^2d\lambda\longrightarrow0.                 \tag{6}
\]

*Proof.* Suppress \(n\), and fix \(0<\eta<1/2\). Start with the root as a stop. Below each stop \(S\), take the first descendants \(L\) where \(|F_L-F_S|>\eta |F_S|\), i.e. the maximal strict subintervals with this property. Write \(\Delta_L=F_L-F_S\) for the resulting jump. Then
\[
 \sum_{L\ {\rm nonroot\ stop}} |L|\,|\Delta_L|^2\le\|F\|_2^2.       \tag{7}
\]
Indeed truncate the tree at level \(k\); complete each stopping generation to a partition by keeping terminal leaves and filling unstopped branches with level-\(k\) leaves. Conditional averages on these nested partitions are orthogonal projections, so the sum of squared \(L^2\) increments telescopes to at most \(\|F\|_2^2\). Discard the extra terminal increments and let \(k\) increase. This also covers \(F_S=0\).

Let \(S(H)\) be the deepest stop containing \(H\), allowing equality. Always \(|F_H-F_{S(H)}|\le\eta|F_{S(H)}|\). If \(S(I)=S(J)\), then \(|F_I-F_J|\le2\eta |F_I|/(1-\eta)\). The first condition in (5) and Lemma 2 bound the integral on these pairs by \(C M\eta^2\|F\|_2^2\). Otherwise let \(L\) be the first stop **strictly below \(J\)** and above or equal to \(I\) on their common chain, and \(T=S(I)\) the last such stop. The parent stop of \(L\) is \(S(J)\), so
\[
 |F_J|\le(1+\eta)|\Delta_L|/\eta,\qquad
 |F_I|\le(1+\eta)(1+\eta^{-1})|\Delta_T|.
\]
The latter uses \(|F_T|\le|\Delta_T|+|F_{\operatorname{parent\,stop}(T)}|\). Thus each endpoint is charged to a jump **between** \(I\) and \(J\), without summing a long chain of increments. Integrating (5) for each possible charged stop bounds the integral over these pairs by
\(C_\eta\sum_L\epsilon_L |L|\,|\Delta_L|^2\).
Split at a fixed level. The fine part is small uniformly by (7). In the coarse part there are finitely many possible intervals and their ancestors, so every possible jump tends to zero with \(n\), even though the stops depend on \(n\). First let \(n\) tend to infinity, then take the fine cutoff arbitrarily deep, then let \(\eta\downarrow0\). This gives (6). \(\square\)

## 4. Window estimates furnished by the tests

Hereafter assume (1) vanishes. In a fixed grid the finite measures \(|u|^2d\nu, |v|^2d\nu\), assigned endpoints \(p,q\), respectively, satisfy the first bound in (5). In fact testing each bounded operator on \(k_{z_K}\) and using (2) gives a bound \(M\) for its endpoint mass in \(S_K\), divided by \(|K|\).

Fix \(\gamma>0\). With \(h=|K|\), (2) gives, when \(p\in S_K\),
\[
 |A|\le(2+\pi)h,\qquad |B|\le (2+\pi)h+d,\qquad z=z_K.
\]
Consequently
\[
 \int_{\{p\in S_K,\ d\ge\gamma h\}} |u|^2d\nu
 \ \lesssim_\gamma\ h P(z_K).                                      \tag{8}
\]
Indeed the \(u\)-integrand in \(P\) is at least a constant times \(h^{-1}|u|^2[d/((2+\pi)h+d)]^2\). The exchanged estimate holds at \(q\) with weight \(v\). Furthermore, when both endpoints are in \(S_K\), (2) for both denominators yields
\[
 \int_{\{p,q\in S_K\}}|u-v|^2d\nu\lesssim h Q(z_K).                \tag{9}
\]
Across finitely many grids these ratios tend uniformly to zero with \(h\). They are bounded at coarse levels since there are only finitely many corresponding \(z_K\) in a fixed compact subdisk and the weights are square integrable. In particular (8) does **not** assert that the restricted marginal for all separated pairs is a vanishing Hardy-Carleson measure.

## 5. Sufficiency

Let \(f_n\) be any bounded weakly null sequence in \(H^2\), with boundary functions \(F_n\). These are weakly null in \(L^2(m)\), as the boundary Hardy space is a closed subspace. Partition the parameter disk into \(E=\{\rho<1/16\}\) and its complement.

**Nearby pairs.** On \(E\), writing \(t_q=1-|q|\), one has
\[
 d\le(2t_q+d)/16,\qquad d\le 2t_q/15<t_q/4;                       \tag{10}
\]
likewise \(d< (1-|p|)/4\). Use \(Tf=(u-v)f(p)+v(f(p)-f(q))\). If \(p\in S_K\), (10) implies \(|B|\le(2+\pi+1/4)h\) at \(z_K\). Thus the \(p\)-pushforward of \(\mathbf1_E |u-v|^2d\nu\) has vanishing square ratios by \(Q\), so the first term tends to zero by Lemmas 1 and 2. For \(q\in W_I\) the whole straight segment from \(p\) to \(q\) lies in \(U_I\). By (2) and (10) both denominators are \(O(h)\) at \(z_I\); the \(v\)-integrand of \(P\) bounds a positive constant times \(|v|^2 d^2/h^3\). Therefore
\[
 \int_E |v|^2|f(p)-f(q)|^2 d\nu
 \ \lesssim \sum_I P(z_I) h^3\sup_{U_I}|f'|^2.                     \tag{11}
\]
The fine tail tends uniformly to zero with its cutoff by (4) and \(P\to0\); the finitely many coarse terms tend to zero with \(n\) by local uniform convergence of \(f_n'\). No division by \(\rho\) occurs.

**Separated pairs.** Let \(\rho\ge1/16\). Both depths \(1-|p|,1-|q|\) are at most \(16d\), since \(|1-\bar p q|\ge 1-|p|,1-|q|\). We explain the choice of grid and common interval in detail. Use the three dyadic grids translated by \(0,1/3,2/3\) around the circle. The shortest normalized circular angular distance \(a\) between the endpoint directions satisfies \(4a\le|\widehat p-\widehat q|\le(1-|p|)+d+(1-|q|)\le33d\), using \(2\sin(\pi a)\ge4a\) for \(0\le a\le1/2\); \(\widehat p\) denotes the chosen unit direction. Put \(B_0=\max(4a,\,2(1-|p|),\,2(1-|q|))\). If \(B_0<1\), take the smallest dyadic length \(h\ge B_0\); otherwise take \(h=1\). If \(h<1\), the union of the three sets of partition boundaries at that level is \(h/3\)-separated. The shorter arc of length \(a\le h/4\) intersects at most one boundary from that union, so a cell \(J\) of at least one grid contains both endpoint directions. If \(h=1\) use the root. Breaking all ties by fixed ordering makes the assignment measurable. We have
\[
 I(p),I(q)\subseteq J,\quad p,q\in S_J,\quad |J|\le 66d.           \tag{12}
\]
Indeed \(B_0\le33d\), \(h\le2B_0\), and both depths are at most \(h\) (also when \(h=1\)). Split the separated set into at most three sets according to the chosen grid and work on each separately. Define \(I=I(p), I'=I(q)\).

First replacing \(f(p),f(q)\) by \(F_I,F_{I'}\) costs a quantity tending to zero in the respective weighted \(L^2\) norms. For instance, all pairs in the box \(W_K\) for \(p\) have \(d\ge |K|/66\) by (12). By (8) their \(|u|^2\)-mass is at most \(C|K|P(z_K)\). Multiply by \(\sup_{W_K}|f-F_K|^2\) and sum, using (3) and the fine/coarse split as above. The \(v,q\) error is identical with names exchanged.

Now decompose exactly
\[
 uF_I-vF_{I'}=u(F_I-F_J)-v(F_{I'}-F_J)+(u-v)F_J.                 \tag{13}
\]
Apply Lemma 3 to the first term with measure \(|u|^2d\nu\) on this grid's separated set. Its marginal bound was proved at the start of Section 4. Whenever \(I\subseteq K\subseteq J\), we have \(p\in S_K\) and \(d\ge |J|/66\ge |K|/66\). Thus (8) supplies exactly the second bound in (5). This proves the first term tends to zero. Use \(|v|^2d\nu\) and \(I'\) for the second term. For the last term, assign the mass \(|u-v|^2d\nu\) to \(J\); its mass on \(J\subseteq K\) is at most \(C|K|Q(z_K)\), since \(p,q\in S_J\subseteq S_K\). Lemma 2 gives compactness of this last contribution. Summing over grids and adding (11) proves \(\|Tf_n\|_{A_\alpha^2}\to0\). This proves the theorem. \(\square\)

The truncated estimate is essential to the argument. A Whitney-box mass estimate alone cannot be substituted for the second inequality in (5), since a complete window has arbitrarily many generations. Conversely, simply discarding one term of the operator before the pair is localized would destroy the cancellation present when the endpoints or the weights nearly agree.

## References

1. J. Du, C. Tong and Z. Yang, *Difference of weighted composition operators between Hardy and weighted Bergman spaces*, [arXiv:2507.19735v3](https://arxiv.org/abs/2507.19735v3), sections 2 and 5.
2. B. R. Choe, K. Choi, H. Koo and J. Yang, *Difference of weighted composition operators*, J. Funct. Anal. 278 (2020), 108401, [doi:10.1016/j.jfa.2019.108401](https://doi.org/10.1016/j.jfa.2019.108401).
3. B. R. Choe, K. Choi, H. Koo and I. Park, *Compact difference of composition operators on the Hardy spaces*, Trans. Amer. Math. Soc. Ser. B, [doi:10.1090/btran/126](https://doi.org/10.1090/btran/126).

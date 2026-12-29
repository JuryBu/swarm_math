# Compact Cantor graphs with direction-dependent projected Assouad spectra

## Abstract

There is a compact planar Lipschitz graph over a Cantor set whose projected Assouad spectrum is not almost surely constant at any parameter in \((0,1)\). Two fixed open arcs of lines suffice for all parameters simultaneously. At any one prescribed parameter the example can be chosen to have two exact sector values, one strictly below one and the other one. The construction extends to every Grassmannian of proper, positive-dimensional subspaces and also separates the regularised spectra and quasi-Assouad dimensions. These examples answer the compact-set projection question posed by Fraser. The distinction from existing counterexamples for unbounded uniformly discrete sets is essential.

## 1. Statement

Write \(N_\rho(E)\) for the least number of sets of diameter at most \(\rho\) covering \(E\). For \(0<\theta<1\), the fixed-ratio Assouad spectrum \(D_\theta E\) is the infimum of the exponents \(\alpha\) such that, uniformly over \(0<R<1\) and \(x\in E\),
\[
 N_{R^{1/\theta}}(E\cap B(x,R))\le C(R/R^{1/\theta})^\alpha.
\]
The upper spectrum allows every \(0<r\le R^{1/\theta}\), replacing the fine scale throughout by \(r\). We use Euclidean metrics and invariant probability measure on Grassmannians. Multiplying either scale in a covering estimate by a fixed positive constant does not change the limiting exponent: a Euclidean ball splits into a bounded number of balls at any fixed fraction of its radius. Alternatively one can keep the outer radius exact and count separated points at the new inner radius, as below.

**Theorem.** Let \(h\ge2\) be an integer, \(s=1-1/h\), and \(p=1+s/2\). There exist a compact \(X\subset\mathbb R^2\) and disjoint nonempty open arcs \(U,W\subset G(2,1)\) such that for every \(0<\theta<1\),
\[
 D_\theta(P_VX)=s \quad(V\in U),\qquad
 D_\theta(P_VX)\ge g_s(\theta):=
 \min\{1,s(1-\theta/p)/(1-\theta)\}>s \quad(V\in W).
\]
The same equalities and lower bounds hold for the upper spectrum. The quasi-Assouad dimensions on the arcs are respectively \(s\) and \(1\).
For each \(1\le k<d\) there are a compact set and two nonempty open subsets of \(G(d,k)\) with all these bounds increased by \(k-1\).

In particular, \(h=2\) gives one example for every parameter simultaneously. If one fixes a parameter in advance, then as \(h\to\infty\), \(s(1-\theta/p)/(1-\theta)\to(1-2\theta/3)/(1-\theta)>1\). Taking \(h\) sufficiently large therefore gives exact values \(s\) and \(1\) on the two arcs. We do not prescribe arbitrary profiles.

Fraser [1, Question 3.2] asks for almost sure constancy for compact sets at a fixed parameter. The directional constructions of Falconer, Fraser and Käenmäki [2, Theorems 2.7–2.9] are unbounded. Their planar upper bound [2, Theorem 2.4] does concern bounded sets, but is not a constancy theorem. In fact [2, Question 2.12, p. 10] explicitly asks the bounded planar question; the compact planar example here also answers it.

## 2. A graph on a separated Cantor set

Put \(b=2^h\), \(m=b/2\). Let \(C\subset[0,1]\) consist of the numbers with an expansion in base \(b\) using only the digits \(0,2,\ldots,2m-2\). Use the ambient closed interval of length \(b^{-l}\) as the cylinder of a word of length \(l\). Children have gaps at least one child length. If two words are incomparable, their cylinders have distance at least the larger cylinder length: apply the child gap at their first different digit.

The uniform measure assigning mass \(m^{-l}\) to each level \(l\) cylinder is \(s\)-regular on \(C\), where \(m=b^s\). Indeed, if \(b^{-l}\le u<b^{-l+1}\), a ball of radius \(u\) centred on \(C\) contains a level \(l\) descendant through its centre and meets at most \(2b+2\) level \(l\) cylinders. Hence its mass is comparable to \(u^s\). This implies local covering numbers comparable to \((R/r)^s\) for \(0<r<R<1\) (cover from below by mass, and from above using a maximal separated family and disjoint smaller balls). The fixed and upper spectra, and full Assouad dimension, are therefore \(s\); the same holds for any bi-Lipschitz copy, by pushing forward the measure.

Choose a sequence \(q_j\in(0,1)\) having every parameter in \((0,1)\) as a subsequential limit; for instance concatenate the interior dyadic grids of increasing depth. At stage \(j\) work inside the cylinder with word \(0^{j-1}2\). These parent words are pairwise incomparable. Use the lengths
\[
 L=b^{-4j},\qquad R=L^p,\qquad r=R^{1/q_j},\qquad J=\lceil L/R\rceil.
\]
There are \(m^{3j}\) length-\(L\) subcylinders of the parent. Since \(L/R=b^{2js}=m^{2j}\), there is room for \(J=m^{2j}\) distinct such cylinders. Index them by \(a=1,\ldots,J\), assigning slope \(\sigma_a=1+a/J\). Every \(t\in[1,2]\) admits a choice with \(0\le\sigma_a-t\le 1/J\), by rounding upwards and replacing zero by one.

In a cylinder with left endpoint \(v\), take
\[
 l=\lfloor\log_b(L/r)\rfloor,\qquad M=\min\{m^l,\lfloor R/r\rfloor\}.
\]
Use the first \(M\) left endpoints \(x_0<\cdots<x_{M-1}\) of its level \(l\) descendants (relative to the cylinder). All are in \(C\); consecutive endpoints are separated by at least \(Lb^{-l}\ge r\). Prescribe
\[
 f(x_i)=\sigma_a(x_i-v)+i r.
\]
Within a cylinder the prescription has Lipschitz constant at most three. Its values are in \([0,2L+R]\subset[0,3L]\). Points in distinct used cylinders, even at different stages, are at distance at least the larger length, so their prescribed values also differ by at most three times the horizontal distance. Let \(D\) be the set of all prescribed abscissae. Extend the prescription to all of \(C\) by
\[
 f(x)=\inf_{z\in D}\{f(z)+3|x-z|\}.
\]
The triangle inequality gives the same Lipschitz constant; the bound on \(D\) ensures agreement there. Its graph \(X\) over \(C\) is compact.

## 3. Projection estimates

In the directions represented by \(x+u y\) with \(|u|<1/6\), differences on \(X\) have size between \((1-3|u|)|x-x'|\) and \((1+3|u|)|x-x'|\). Orthogonal projection differs only by a fixed scale and isometry of the target. This gives the first assertion, including the upper spectrum and the full Assouad dimension.

For \(1<t<2\), project instead by \(y-tx\). At each stage choose the cylinder assigned to \(t\) from above. Up to translation the images are
\[
 (\sigma_a-t)(x_i-v)+i r,\qquad 0\le i<M.
\]
They increase in steps at least \(r\), and all lie in an interval of length at most \(L/J+Mr\le2R\). In particular, approximation of the slope is needed only at mesh \(R/L\), not \(r/L\). This one-sided spacing is what makes a compact construction possible.

Fix a parameter \(\theta\) and pass to a subsequence with \(q_j\to\theta\). For the orthogonal projection the normalization is \(c_t=(1+t^2)^{-1/2}\). All chosen points lie in the ball of radius \(S=2R\) about the first image, and are at least \(c_t r\) apart. Each covering set of diameter \(\delta=S^{1/\theta}\) captures at most \(1+\delta/(c_t r)\) such points. Writing \(T=-\log L\), one has the exact identity
\[
 \log\!\left(\frac{\delta}{c_t r}\right)=\frac{\log 2}{\theta}-\log c_t+pT\!\left(\frac{1}{q_j}-\frac{1}{\theta}\right).
\]
Since \(0\le\log(1+\exp z)\le\log 2+\max(0,z)\) for every real \(z\), the logarithm of \(1+\delta/(c_t r)\) is \(o(T)\) regardless of the side from which \(q_j\to\theta\). On this subsequence both entries defining \(M\) grow exponentially in \(T\), and rounding costs only \(O(1)\) in their logarithms. Consequently
\[
 \frac{\log M}{T}\ \longrightarrow\
 \min\{s(p/\theta-1),p(1/\theta-1)\},
 \qquad
 \frac{\log(S/S^{1/\theta})}{T}\ \longrightarrow\ p(1/\theta-1).
\]
Division yields the asserted lower bound. Since \(p>1\) and \(s<1\), it strictly exceeds \(s\) at every positive parameter. The upper spectrum dominates the fixed spectrum. Near \(\theta=1\) the lower bound is one, so on this arc both spectra equal one and their quasi-Assouad limit is one. The arcs are disjoint and both have positive angular measure.

## 4. Projections to higher-dimensional subspaces

Write the ambient space as the orthogonal sum of the initial plane \(E\), a space \(F\) of dimension \(k-1\), and an unused complement. For \(k=1\) interpret the zero-dimensional factor as a point. Form the compact set
\[
 Y=\eta X+[-1,1]^{k-1}\subset E\oplus F
\]
with a small fixed \(\eta>0\), the cube taken in \(F\).

Near each plane \(V_0=F\oplus\ell\) with \(\ell\) in one of the two planar arcs, \(P_V|_F\) has least singular value greater than \(1/2\) (vacuous for \(k=1\)). Let \(H=P_V F\) and let \(n\) be a unit vector in \(V\) perpendicular to \(H\), chosen with locally continuous sign. Then \(e=P_E n\ne0\); the scalar projection \(x\mapsto n\cdot x=e\cdot x\) on \(E\) has direction in the same arc as \(\ell\) after shrinking the neighborhood. These are open neighborhoods in the full Grassmannian, not just in a smaller embedded Grassmannian.

Use coordinates \(H\oplus\mathbb Rn\) on \(V\) and put \(A=\{\eta\,e\cdot x:x\in X\}\). At each height in \(A\) the section of \(P_VY\) contains a translate of \(P_V([-1,1]^{k-1})\), which contains the radius \(1/2\) ball in \(H\) before translation. The translating vector has norm at most \(\eta\sup_{x\in X}|x|\), which we choose below \(1/4\). Thus
\[
 B_H(0,1/4)\times A\ \subseteq\ P_VY\ \subseteq\ B_H(0,\sqrt{k}+1)\times A .
\]
For a bounded nonempty \(A\subset\mathbb R\), taking the product with a fixed positive-radius ball in \(\mathbb R^{k-1}\) adds exactly \(k-1\) to the fixed spectrum. For the upper bound cover the horizontal part of a radius-\(R\) ball by \(O((R/r)^{k-1})\) boxes and the vertical part by a local \(r\)-cover of \(A\), adjusting each diameter by a fixed factor. For the reverse bound take \(R\) smaller than the horizontal ball radius, choose the horizontal centre at zero, take a grid in a horizontal radius-\(R\) ball with spacing \(2\rho\), where \(\rho=(2R)^{1/\theta}\) (containing at least \(c(R/\rho)^{k-1}\) points for small \(R\)), and use a vertical witness in an \(R\)-ball. Their product lies in a radius-\(2R\) ball. Each diameter-\(\rho\) cover element meets at most one horizontal grid point; on each vertical slice \(N_\rho\ge N_r/\lceil 2^{1/\theta}\rceil\) because an interval of length \(\rho\) splits into at most \(\lceil 2^{1/\theta}\rceil\) intervals of length \(r=R^{1/\theta}\). This proves the identity. For inclusions, when centres lie in the subset the same centre already belongs to the superset; if using arbitrary intersecting ball centres, doubling the radius and bounded Euclidean refinement give the same exponent. The inclusions therefore give precisely the required fixed-spectrum estimates. On the low arc \(A\) is \(s\)-regular, whence the containing product has full Assouad dimension \(k-1+s\); on the high arc the upper spectrum is at least the fixed one. This also gives all upper-spectrum and limiting claims. Every nonempty open subset of the Grassmannian has positive invariant probability by transitivity and compactness.

## References

1. J. M. Fraser, Applications of dimension interpolation to orthogonal projections, *Research in the Mathematical Sciences* **12** (2025), doi:10.1007/s40687-025-00496-9. [Preprint](https://arxiv.org/abs/2502.03926).
2. K. J. Falconer, J. M. Fraser and A. Käenmäki, On the Marstrand projection theorem for the Assouad spectrum, 2026. [Preprint](https://arxiv.org/abs/2606.28830).

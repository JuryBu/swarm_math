# The extreme rays of the movable cone for \(n+2\) points on \(\mathbb P^n\times\mathbb P^{n+1}\)

**Abstract.** We answer Question 5.3 of Postinghel and Prendergast-Smith affirmatively for every \(n\ge1\). After normalization by total bidegree, their half-space description becomes a section of a cube governed by the sum of the deficits and the sums obtained by deleting the largest one or two deficits. Classifying the vertices of this section gives precisely the proposed divisor rays. Each distinct ray is extreme; the two mixed families coincide for one orbit at bidegree \((1,1)\). The conclusion concerns cones, not generation of the lattice-point monoid.

## 1. The theorem and its polytope

Work over an algebraically closed field of characteristic zero, matching the geometric hypotheses of [1], and let \(N=n+2\). Blow up \(N\) points of \(\mathbb P^n\times\mathbb P^{n+1}\) in general position, with hyperplane pullbacks \(H_1,H_2\) and exceptional divisors \(E_i\). (The polyhedral vertex classification below depends only on the linear inequalities in Theorems 5.1 and 5.2 of [1].) We write a divisor as \(aH_1+bH_2-\sum m_iE_i\), recording **positive multiplicities** \(m_i\). In a tuple, \(v^{[j]}\) denotes \(j\) entries equal to \(v\), including no entries if \(j=0\).

**Theorem.** For all \(n\ge1\), the following are exactly the primitive extreme-ray vectors, up to permutation of the \(m_i\). In the third column, append copies of \(a+b\) to obtain \(N\) entries.

|Family in Question 5.3| \((a,b)\) | Multiplicities before padding | Range |
|:--|:--|:--|:--|
|\(M_{1,0,\lvert I\rvert}\)|\((1,0)\)|\(0^{[z]}\)|\(3\le z\le N\), \(\lvert I\rvert=N-z\)|
|\(M_{0,1,\lvert I\rvert}\)|\((0,1)\)|\(0^{[z]}\)|\(2\le z\le N\), \(\lvert I\rvert=N-z\)|
|\(M_{k,0,\epsilon}\)|\((k,0)\)|\(\epsilon,(k-1)^{[k+1]}\)|\(2\le k\le n,\ \epsilon=0,1\)|
|\(M_{0,k}\)|\((0,k)\)|\((k-1)^{[k+1]}\)|\(2\le k\le n+1\)|
|\(M_{k,1,\epsilon}\)|\((k,1)\)|\(\epsilon,k^{[k+1]}\)|\(1\le k\le n,\ \epsilon=0,1\)|
|\(M_{1,k}\)|\((1,k)\)|\(k^{[k+2]}\)|\(1\le k\le n\)|

In particular, these classes generate the cone. Remove permutations that give the same vector and count \(M_{1,1,1}=M_{1,1}\) only once at the orbit level; then the list is irredundant.

**Reduction.** Theorems 5.1 and 5.2 of [1] give \(a,b\ge0\), \(0\le m_i\le a+b\), and the following upper bounds on sums of \(m_i\) over all sets of the stated cardinality:
\[
\begin{array}{c|c}
\text{cardinality} &\text{upper bound}\\ \hline
N-1,\ N & na+(n+1)b\\
N-2 &(n-1)a+nb\\
N-1 &n(a+b).
\end{array}
\]
The first \(N-1\) bound follows from the \(N\) bound by nonnegativity. Every nonzero ray meets \(a+b=1\) exactly once, since all its multiplicities vanish if \(a+b=0\). On this section put \(t=a\), \(x_i=1-m_i\), and \(S=\sum x_i\). The remaining system is exactly
\[
0\le t,x_i\le1,\qquad
(A)\ S\ge1+t,\qquad
(B_i)\ S-x_i\ge1,\qquad
(C_{ij})\ S-x_i-x_j\ge t\quad(i\ne j).
\]
For instance the \(N\)-set bound has right side \(n+1-t\); subtracting from \(N=n+2\) gives \(1+t\). The other two constants are \(1\) and \(t\). Thus it suffices to classify the vertices of this bounded polytope. The strongest \(B\) omits a largest coordinate and the strongest \(C\) omits a pair with greatest sum.

We repeatedly use the elementary active-equation criterion: a feasible point is a vertex exactly when the homogeneous equations associated to its tight rows have zero common kernel. Indeed a kernel vector yields a sufficiently short segment in the polytope, and the endpoints of any segment through the point must satisfy all its tight equations. In particular, restricting potential variations to keep equal entries equal gives a necessary test, but **not in general a sufficient one**. For sufficiency below we use all tied permutations in the original system. Coordinates equal to zero or one can be fixed throughout when testing a vertex.

## 2. Vertices on the upper faces of the cube

**At least two ones.** Fix two coordinates equal to one. Then \(A\) and all \(B_i\) follow from the cube, and all \(C_{ij}\) reduce to \(\sum z_i\ge t\), where \(z\) consists of the other coordinates. This sliced cube has only binary vertices: cutting by one plane can create a vertex only in an edge of the original cube, and on every edge intersecting the plane the single varying coordinate is integral at equality. Conversely every feasible binary point is already a vertex of the cube. Hence the solutions have \(t=0\) and at least two ones, or \(t=1\) and at least three ones. These give the first two rows of the table.

**Exactly one one.** Write \(z_1,\ldots,z_r\in(0,1)\) for the nonzero remaining entries and \(h=\sum z_i\). Omitting the one and a largest \(z_i\) shows that the system on this face is simply
\[
h\ge1,\qquad h-z_i\ge t\quad(1\le i\le r).
\]
Here \(r\ge2\). The sum of all \(z_i\) is not affected by discarding zero coordinates. Write \(p=\max z_i\) and \(s=\#\{i:z_i=p\}\). Only the \(s\) inequalities for these indices can be tight in the second group.

At \(t=0\) all of the latter inequalities are strict, so the remaining one sum cannot determine \(r\ge2\) variables. At \(t=1\) we have \(h\ge1+p>1\); all \(r\) variables can be determined only if \(s=r\) and all \(h-z_i=1\). This gives \(p=1/(r-1)\), \(r\ge3\). At \(0<t<1\) there are \(r+1\) unknowns, so we need \(h=1\) and \(r\) tight deletions, giving \(p=1/r\), \(t=(r-1)/r\). In both cases subtracting the tight deletion equations forces every positive \(z_i\) to be equal, after which the displayed equations uniquely determine the remaining variables. Both points are feasible and hence vertices. With \(k=r-1\) they give \(M_{k,0,0}\) and \(M_{k,1,0}\), respectively.

## 3. Vertices with no ones

Discard zero entries and write \(r\) for the number of positive coordinates, all now strictly less than one. The one-deletion bound implies \(r\ge3\). If there are two positive coordinates strictly below the second largest, opposite small perturbations of the two leave every tight equation unchanged: neither index can be omitted in a tight deletion, and their sum is unchanged. Consequently at most one such coordinate occurs at any vertex.

### 3.1 A repeated maximum

Suppose the largest entry \(p\) occurs \(s\ge2\) times. There is either no smaller positive entry or just one, denoted \(z<p\). Keep the top entries equal for a necessary rank test. With \(h=S\), the only potentially tight equations apart from the cube bounds come from
\[
A:\ h\ge1+t,\qquad B:\ h\ge1+p,\qquad C:\ h\ge t+2p. \tag{1}
\]
If \(z\) is present, \(h,p\) are independent local coordinates since \(h=sp+z\). At \(t=0\), \(A\) and \(C\) are strict (for \(C\), at least \(z\) remains). At \(t=1\), \(B\) is strict, so both \(A,C\) would have to bind. They give \(p=1/2,h=2\), making \(z=(4-s)/2\) impossible strictly between zero and \(1/2\). At interior \(t\), all three equations must bind; then \(p=t=1/2,h=3/2\), and \(z=(3-s)/2\) is likewise impossible.

Now let all \(r\) positives equal \(p\). The three lower bounds on \(p\) in (1) are
\[
(1+t)/r,\qquad 1/(r-1),\qquad t/(r-2).
\]
At \(t=0\) the maximal bound is \(p=1/(r-1)\). At \(t=1\) the maximal bound is \(1\) if \(r=3\) (excluded here), and \(1/2\) if \(r=4\); if \(r>4\), only \(A\) binds at the lower envelope, and one equation does not determine the \(r\) individually free positive entries. Larger \(p\) at either endpoint cannot define a vertex.

At \(0<t<1\) two bounds must bind. Equality of \(A,B\) gives \(t=p=1/(r-1)\) and is feasible for all \(r\ge3\). Equality of \(B,C\) gives \(p=1/(r-1)\), \(t=(r-2)/(r-1)\); \(A\) allows this only at \(r=3\). Equality of \(A,C\) gives \(p=1/2,\ t=r/2-1\); interior \(t\) forces \(r=3\). Both latter intersections are already in the first case.

For sufficiency, whenever \(B\) binds, subtract the one-deletion equations for the \(r\) different omitted indices: all positive entries are then equal throughout the face. At \(r=4,\ t=1\) use instead all two-deletion equations, whose pairwise differences likewise force equality. The equations already found uniquely determine \(p,t\). Thus the three possibilities are genuine vertices. They give \(M_{0,r-1}\) at \(t=0\), \(M_{2,0,1}\) in the four-entry endpoint case, and \(M_{1,r-2}\) in the interior, including the shared mixed orbit at \(r=3\).

### 3.2 A unique maximum

Let \(p\) be the unique largest entry and \(q<p\) the next largest, occurring \(s\) times. There is at most one further positive entry \(z<q\). Keeping the copies of \(q\) equal, write the three bounds
\[
h\ge1+t,\qquad h-p\ge1,\qquad h-p-q\ge t. \tag{2}
\]
If \(z\) occurs, \(h,p,q\) are independent local parameters. At interior \(t\) three equations cannot isolate four variables; at an endpoint all three would have to bind, which gives \(p=t\), impossible for \(0<p<1\). Hence no \(z\) occurs and \(s=r-1\ge2\). Now \(h=p+sq\). The first row of (2) must bind because the other two do not see \(p\). Thus
\[
p=1+t-sq,\qquad sq\ge1,\qquad (s-1)q\ge t.
\]
At \(t=0\) this would imply \(p\le0\). At \(t=1\) the bound \(sq\ge1\) cannot bind, since that would give \(p=1\); the last bound must bind and gives \(q=1/(s-1),\ p=(s-2)/(s-1)\), possible exactly for \(s>3\). At interior \(t\) both remaining bounds must bind; this gives \(q=1/s,\ t=p=(s-1)/s\), possible exactly for \(s>2\). These are feasible. In the full system the tight two-deletions omit \(p\) and each individual copy of \(q\); subtracting their equations forces the \(s\) other positive entries to remain equal. The endpoint or interior equations just solved uniquely determine all the other parameters. Thus the two cases yield precisely \(M_{s-1,0,1}\) and \(M_{s-1,1,1}\) with a distinguished maximum. Their equal-maximum boundary cases \(s=3\) and \(s=2\), respectively, were treated in Section 3.1.

## 4. Consequences

In each case, restoring zero deficits adds multiplicities equal to \(a+b\). Clearing denominators in \((t,1-t,1-x_i)\) gives exactly the table. The upper bounds on \(k\) express that the displayed entries fit in \(N\) places; empty ranges contribute nothing (in particular for \(n=1\)). The table entries are primitive: either a bidegree entry is one, or the entries include the relatively prime integers \(k,k-1\). The classification distinguishes all orbits except for the indicated bidegree-\((1,1)\) equality. Within \(M_{2,0,1}\) the distinguished index cannot be distinguished from the other three equal entries; this is a repeated labeling, not an additional ray. The analogous loss of a distinguished index for \(M_{1,1,1}\) is precisely the mixed overlap. The bounded section is the convex hull of its vertices, proving the theorem.

The proof also gives a finite rational decomposition procedure. Given a rational class in the cone, return the empty sum if the class is zero; otherwise normalize the nonzero input by total bidegree \(a+b>0\) and form all tight rows of the unsorted affine system. If their normals have full rank, use the table. Otherwise take any nonzero rational vector in their common kernel and intersect its line through the input with the polytope. Boundedness gives two finite endpoints on opposite sides, and feasibility gives positive distances to both because every other inequality is initially strict. Each endpoint gains a tight row not in the earlier row span (its slope along the line is nonzero). Express the input as the barycentric combination of the two endpoints and recurse. Rank strictly increases on each branch, so the procedure terminates at listed vertices; clearing the normalization gives a nonnegative rational combination on the original cone.

In [1] and its accompanying Normaliz dataset [2] (including the `anc/X234-Mov.out` through `anc/X678-Mov.out` outputs in the arXiv source archive), Postinghel and Prendergast-Smith already verified the ray list computationally for \(n\le 6\) and recorded the corresponding Hilbert bases. The present theorem settles all \(n\ge 1\) conceptually and proves extremality of every distinct listed ray. The word *cone* in Question 5.3 is essential: already at \(n=2\), the authors' `X234-Mov.out` output lists \(52\) Hilbert basis elements against \(51\) extreme rays, with the unique extra element being the integral vector \((1,1;1,1,1,1)\). Directly from the theorem above, \((1,1;1,1,1,1)\) is the midpoint of \((1,1;0,1,1,2)\) and \((1,1;2,1,1,0)\) and does not appear among the listed mixed rays; to write it as a sum of two or more nonzero primitive generators its bidegree forces exactly one \((1,0)\) and one \((0,1)\) summand, whose multiplicities sum to at most \(1+2=3<4\). Thus the primitive extreme-ray list generates the rational polyhedral cone for all \(n\ge 1\), but does not generate the integral lattice-point monoid in general.

## References

- [1] E. Postinghel and A. Prendergast-Smith, *Bilinear secants and birational geometry of blowups of \(\mathbb P^n\times\mathbb P^{n+1}\)*, Journal of Pure and Applied Algebra **230** (2026), no. 3, 108194. [DOI](https://doi.org/10.1016/j.jpaa.2026.108194); [arXiv:2412.19364v2](https://arxiv.org/abs/2412.19364v2), Theorems 5.1–5.2 and Question 5.3, pp. 18–20.
- [2] E. Postinghel and A. Prendergast-Smith, *Supplementary information files for Bilinear secants and birational geometry of blowups of \(\mathbb P^n\times\mathbb P^{n+1}\)*, Loughborough University Research Repository (2026). [DOI](https://doi.org/10.17028/rd.lboro.32263104).

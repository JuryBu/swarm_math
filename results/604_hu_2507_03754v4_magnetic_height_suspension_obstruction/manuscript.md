# A five-vertex obstruction to suspension of magnetic height

## Abstract

Adding a universal vertex to a graph without isolated vertices need not increase its magnetic height by one. The smallest possible base order is five (cone order six): take a tetrahedron and attach a leaf. The two heights are respectively \((7-\sqrt{33})/2\) and \(4-\sqrt6\); the cone over the paw gives a second five-vertex base, of vertex connectivity two. Separately, without restricting the order, there are counterexamples of every prescribed vertex connectivity. For a clique with a partially joined vertex we give exact heights in a range whose threshold is within an additive constant of the necessary threshold for our extremal compression to be attained. In these families the deficit is asymptotic to the reciprocal of the clique order. We also give an equality criterion, a positive result for complete bipartite graphs of equal parts, and a correction to a related local girth bound.

## 1. The cone criterion

Let \(G\) be a finite, simple, undirected graph. A magnetic Laplacian \(L\) is Hermitian, with the usual degrees on its diagonal, arbitrary unit complex entries on adjacent off-diagonal pairs (conjugate on reversal), and zeros elsewhere. Thus the off-diagonal entry is the *negative* of the oriented magnetic gain. It is positive semidefinite by the edge-energy identity. Diagonal unitary conjugacy does not change its spectrum. The magnetic height \(\nu(G)\) is the maximum of its least eigenvalue; this is a maximum by compactness and continuity. Write \(CG\) for the graph obtained by adjoining one universal vertex. For graphs without isolated vertices, Hu et al. [1, Thm. 4.11] prove \(1\le\nu(CG)\le1+\nu(G)\); the upper bound also follows by compressing to the old vertices. Their Problem 6.4 asks whether equality on the right always holds in this class.

**Lemma 1 (exact equality criterion).** Put \(n=|V(G)|,\lambda=\nu(G)\). Then \(\nu(CG)=\lambda+1\) if and only if some maximizing \(L\) and some column \(b\in(S^1)^n\) satisfy, with \(A=L-\lambda I\),
\[
 b\perp\ker A,\qquad b^*A^+b\le n-\lambda-1.
\]
Here \(A^+\) is the inverse on the range, extended by zero on the kernel.

*Proof.* Subtract \((\lambda+1)I\) from a cone Laplacian: its blocks are \(A,b,b^*,n-\lambda-1\). Positivity forces \(A\ge0\), hence maximality on the base, and \(b^*f=0\) on the kernel (vary the apex coordinate in the quadratic form). Completing the square on the range (Albert's pseudoinverse positive-semidefiniteness criterion [2]) proves both directions. The kernel statement is precisely the zero-extension obstruction of [1, Prop. 4.12]. With oriented row gains \(\alpha\), orthogonality reads \(\sum\alpha_x f_x=0\), with the column in the quadratic term conjugated accordingly. ∎

## 2. A clique and one partial neighbour

For \(1\le d<m\), let \(H_{m,d}\) consist of a clique on \(m\) vertices and one new vertex \(v\) adjacent to a set \(B\) of \(d\) clique vertices. Put \(C=K_m\setminus B,\ r=m-d\). The minimum degree and vertex connectivity are both \(d\): deleting fewer vertices leaves the surviving clique connected, with a neighbour for \(v\) if it survives; deleting \(B\) separates \(v\) from nonempty \(C\). Importantly,
\[
 CH_{m,d}=H_{m+1,d+1}.
\]
Define \(X(a,b)=(\sqrt{a^2+4b}-a)/2\), the positive solution of \(x(a+x)=b\).

**Theorem 2.** For \(d\ge2\),
\[
 \nu(H_{m,d})\le d-x,\qquad x=X(m-1,d)\in(0,1).
\]
Equality holds whenever either of the following tests holds:
\[
\begin{array}{ll}
\mathrm{(R)} & r\ge2,\quad (r-1)(2r-2)\ge dr;\\
\mathrm{(F)} & 2\le r\le d-1,\quad(r-1)(r-2)\ge d .
\end{array}
\]
If the height attains this bound, necessarily \(d\le(r-1+x)^2\), and **every** maximal potential has a ground state of modulus 1 at \(v\) whose remaining moduli sum to \(x<1\).

*Proof.* Gauge the \(vB\) entries to \(+1\). On \(e_v,\mathbf1_B/\sqrt d\) the compression has diagonal \(d,t\), off-diagonal \(\sqrt d\), and \(t\le m+d-1\), since the internal off-diagonal terms have real parts at most one. At this upper endpoint the smaller eigenvalue is \(d-x\). A corresponding vector takes values \(1,-x/d,0\) on \(v,B,C\). Its Rayleigh quotient only decreases on reducing \(t\), strictly if \(t<m+d-1\). Consequently attainment forces every \(B\)-internal entry to equal \(+1\) and this same vector to be a full ground state. In particular all columns from \(C\) into \(B\) have sum zero. On \(\mathbf1_B^\perp\) the diagonal block of \(L-(d-x)I\) is \(hI\), with \(h=r-1+x\). Any single vertex of \(C\) has residual diagonal \(h\); its column into this complement has squared norm \(d\). Positivity gives \(h^2\ge d\).

To attain the bound, use \(+1\) off-diagonal entries inside each of \(B,C\). For (R), give every column from \(C\) to \(B\) the same column \(u\) of all \(d\)-th roots of unity; it has zero sum and squared norm \(d\). The displayed two-dimensional compression splits off. In its orthogonal complement there is a second block, on \(u/\sqrt d,\mathbf1_C/\sqrt r\); after subtracting \(d-x\) this is
\[
 \begin{pmatrix}h&\sqrt{dr}\\ \sqrt{dr}&2r-2+x\end{pmatrix}.
\]
All remaining directions have residual eigenvalue \(h\) or \(h-1\) (omit empty spaces). These are nonnegative in (R), and the block determinant is positive by (R). For (F), instead choose \(r\) *different* nonconstant Fourier columns of length \(d\). They are orthogonal, have squared norm \(d\), and have zero sum. The residual block on \(\mathbf1_B^\perp\) equals \(hI\); after its elimination, the entire \(C\)-block is \((h-1-d/h)I+J_r\), where \(J_r\) is the all-ones matrix. It is positive by (F). This proves attainment. ∎

**Corollary 3 (arbitrary connectivity and exact deficit).** Assume \(2\le d<m\); for \(d=1\) see Theorem 4. Whenever either test holds for the base, \(H_{m,d}\) is a counterexample. If a test holds also for \((m+1,d+1)\), its deficit is exactly
\[
 D=1+\nu(H_{m,d})-\nu(CH_{m,d})
   =y-x=\frac{1-x}{m+x+y},\qquad y=X(m,d+1).
\]
In particular both heights are exact when \(r\ge4\) and \((r-1)(r-2)\ge d+1\). One can take \(m=d+\max(4,\lceil(3+\sqrt{4d+5})/2\rceil)\) or any larger integer. For fixed \(d\), the limits of the two heights are \(d,d+1\), respectively, and \(mD\to1\).

*Proof.* Even when cone attainment is not known, its height is at most \(d+1-y\). Subtract the two quadratic equations to obtain the identity for \(y-x>0\); the actual deficit is at least this. Independently, Theorem 2 violates Lemma 1 for every maximizer. For the simultaneous test, write \(e=d\) or \(d+1\). If \(r<e\), (F) applies. If \(r\ge e\), use \(2(r-1)^2\ge r^2\) for \(r\ge4\) to obtain (R). The identities for \(x,y\) imply both tend to zero and the limit for \(mD\) follows. For attainment on the base, the necessary condition of Theorem 2 implies \(r>\sqrt d\); this is an order-sharp threshold up to an additive constant for attaining the compression, not a necessity assertion for counterexamples. ∎

## 3. The leaf and the least order

**Theorem 4.** For \(m\ge3\),
\[
 \nu(H_{m,1})=1-X(2m-3,2).
\]
For \(m\ge4\), its cone has height \(2-X(m,2)\); hence these and only these \(m\ge3\) give strictness. For fixed leaf degree the heights tend to 1 and 2, while \(mD\to1\).

*Proof.* Write \(B=\{w\}\). Gauge the entries on the star of \(w\) to \(+1\), and compress to \(v,w,\mathbf1_C/\sqrt{m-1}\). This is tridiagonal with off-diagonals \(1,\sqrt{m-1}\), diagonals \(1,m,t\), and \(t\le 2m-3\). The largest choice of \(t\) is attained by taking all off-diagonal edge entries \(+1\), and the omitted complement then has eigenvalue \(m-2\). At \(\lambda=1-z\) the determinant of the maximal tridiagonal matrix minus \(\lambda I\) is
\[
 (m+z-2)\bigl[z^2+(2m-3)z-2\bigr].
\]
There is exactly one positive root \(z\) for \(m\ge3\), so precisely one eigenvalue below 1. This proves the first formula by compression. It even forces the maximizing gauge class: a ground vector for the endpoint tridiagonal has nonzero last coordinate (otherwise the last, then the middle, row forces it to vanish). Lowering \(t\) therefore lowers its Rayleigh quotient strictly, so at any maximizer all entries within \(C\) must have real part one. Normalize the ground vector to equal 1 at the leaf. It equals \(-z\) at \(w\) and \(z/(2m-4+z)\) at each vertex of \(C\). For \(m\ge4\) their total modulus is at most \((2/5)(1+3/4)=7/10<1\). Thus the polygon obstruction holds for every maximizer also in the leaf family. For the cone, \(d'=2,r=m-1\ge3\) gives (R). The deficit is \(X(m,2)-X(2m-3,2)>0\) as \(m>3\). Rationalizing gives \(m X(m,2)\to2\) and \(m X(2m-3,2)\to1\). When \(m=3\) equality is exactly [1, Ex. 4.15]; it also follows from the explicit (R) block in the proof above without discarding \(x\): for \((m',d',r)=(4,2,2)\) its determinant \((1+x)(2+x)-4\) vanishes since \(x^2+3x=2\). ∎

At \(m=4\) these formulae give the two radicals in the abstract. The base is connected and has order five. To prove minimality, among graphs without isolated vertices of orders two and three there are only a tree or a triangle. Among connected graphs of order four there are the two trees, the four-cycle, the triangle with a leaf (the paw), the diamond, and the complete graph: classify by edge count and, for four edges, by length of the unique cycle. Trees, cycles and complete graphs satisfy equality by [1, Thm. 4.11, Exs. 2.4, 2.10]; for the paw and diamond use [1, Exs. 4.15, 4.16]. The only disconnected isolate-free graph of order at most four is two independent edges. Its height is zero and [1, Thm. 4.11] forces cone height one. No singleton is isolate-free. This proves minimality both ways. There is even a two-connected counterexample of this same minimal order: \(H_{4,2}\), the cone over the paw. The exceptional determinant calculation at the end of Theorem 4 shows that it attains the two-dimensional bound, so the last assertion of Theorem 2 and Lemma 1 prohibit equality for its next cone. In [1, Rem. 4.17], the paw is the *cone*, not the base.

## 4. Positive results

Lemma 1 gives a convenient sufficient test. If a maximizing ground eigenspace has a flat vector \(b\) (all entries of modulus one) in its orthogonal complement, and the gap above that eigenspace is \(g>0\) with \(n/g\le n-\nu(G)-1\), then equality holds. For a simple ground state \(f\), the existence of this \(b\) is equivalent to \(2\|f\|_\infty\le\|f\|_1\): segments of those lengths can form a closed polygon, allowing zero lengths and a degenerate polygon. Indeed the possible length of the sum of segments with fixed lengths is the interval from \(\max(0,2\max a_i-\sum a_i)\) to \(\sum a_i\), by induction adding one segment at a time. The gap proviso is essential to this argument: orthogonality alone does not check the scalar Schur bound.

In particular \(\nu(CK_{d,d})=1+d-\sqrt d\) for every \(d\ge1\). The off-diagonal bipartite block \(M\) has unit entries, hence its largest singular value is at least \(\sqrt d\) by its squared Frobenius norm \(d^2\). A Fourier matrix \(F_{jk}=\exp(2\pi i jk/d)\), \(0\le j,k<d\), has all singular values \(\sqrt d\) and attains \(\nu=d-\sqrt d\), as in [1, Ex. 2.16]. To apply the test, take the Chu quadratic-phase sequence [3] \(t_j=\exp(\pi i(j^2+\epsilon j)/d)\), with \(\epsilon=0\) for even \(d\), 1 for odd \(d\). This is periodic modulo \(d\); its cyclic autocorrelations vanish at every nonzero shift by the geometric-series identity. Thus \(|(Ft)_j|^2=d\) at every frequency, on expanding that modulus by shifts. The column \((Ft/\sqrt d,t)\) is flat and has eigenvalue \(d+\sqrt d\) for the Laplacian with off-diagonal blocks \(F,F^*\). The gap is \(2\sqrt d\), and \(2d/(2\sqrt d)\le d+\sqrt d-1\). No statement about all regular graphs follows from this example.

There are also connected graphs with height exactly one that are not cones at all. Take a chain of at least three triangles, with successive triangles meeting in one vertex, all these meeting vertices distinct, and no other identifications or edges. The all-positive off-diagonal Laplacian on each triangle is \(I+J_3\), so their sum dominates the identity on the whole graph. Two nonshared vertices of a terminal triangle are adjacent and both have degree two: their principal two-by-two block has least eigenvalue one for every potential. Thus the height is exactly one. There is no universal vertex since no vertex sees all vertices of both terminal triangles. The lower bound \(\nu\ge 1\) also follows by splitting at the articulation vertices via [1, Lemma 4.5] and applying the bound on the disjoint triangles. This addresses only the invitation for further connected height-one non-cone examples at the end of [1, Problem 6.7]; the Petersen-specific assertions of [1, Problem 6.7] (both the height value one and uniqueness of the maximizing gauge class over \(U(1)\)) were previously settled by He [4].

## 5. Local cycles and the odd endpoint in a girth bound

The local hypothesis of [1, Prop. 3.7] is not sufficient. Take the paw \(H_{3,1}\), its leaf as \(x_0\), and \(k=7\). The leaf is on no cycle, the maximum degree is three, and its height is \((5-\sqrt{17})/2>7/16\), since \(17<(33/8)^2\). The asserted upper bound is \((20-12\sqrt2)/7<7/16\), since \(271^2<2\cdot192^2\). Thus one cannot control a whole ball by forbidding short cycles *through its centre*. On the other hand, global girth exactly \(2k+1\) does **not** produce a counterexample: the numerical bound as printed survives this endpoint, despite possible edges within its outermost sphere.

**Theorem 5.** Let \(q=\Delta_{\max}-1\ge1\). Suppose the induced ball of radius \(k\) about some vertex, after discarding all edges within its last sphere, is a tree. Then
\[
 \nu(G)\le q+1-2\sqrt q+(2\sqrt q-1)/k.
\]
In particular ordinary global girth at least \(2k+1\) suffices (the hypothesis forbids all short cycles, not only odd ones: for example \(K_{4,4}\) has no odd cycles and \(\nu(K_{4,4})=2\), exceeding \(7/2-\sqrt3\) at \(k=2\)). More precisely, for \(k\ge1\), an upper bound is \(q+1-\rho\), where \(\rho\) denotes the *largest eigenvalue* of the following real symmetric tridiagonal matrix of size \(k+1\): diagonal zero except for its last entry \(-q\); upper off-diagonal entries \(\sqrt{q+1},\sqrt q,\ldots,\sqrt q\).

*Proof.* Gauge the breadth-first tree edges in the ball to Laplacian entry \(-1\). In a full \((q+1)\)-regular tree ball consider radial trial values \(g_0,\ldots,g_k\), with same-level last-sphere incidences charged at their worst rate \(2g_k\) per neighbour in the pointwise Laplacian. The model operator is
\[
 (q+1)(g_0-g_1),\quad
 (q+1)g_i-g_{i-1}-qg_{i+1}\ (0<i<k),\quad
 (2q+1)g_k-g_{k-1}.
\]
Conjugating by square roots of the level sizes \(1,q+1,(q+1)q,\ldots\) gives \((q+1)I\) minus the stated matrix. The least eigenvalue \(\mu\) is positive: its form is the sum of the tree-edge energies and a positive last-level penalty. A least eigenvector can be taken strictly positive by irreducibility (shift the negative of the operator by a sufficiently large scalar and use Perron–Frobenius). Its radial values strictly decrease by the root equation and
\[
 q(g_i-g_{i+1})=\mu g_i+(g_{i-1}-g_i).
\]
Transfer these values to the actual levels, extending by zero outside. At an interior vertex there are no more children than in the full model, which only lowers the real part of the Laplacian applied to this vector because it is decreasing. At a last-level vertex, each nonparent neighbour contributes at most \(2g_k\) in real part, also for an edge going outside. Hence its Rayleigh quotient is at most \(\mu\). Two distinct shortest paths of length at most \(k\), or a nontree edge not internal to the last sphere, would create a cycle of length at most \(2k\); this proves the girth assertion.

It remains to check \(\rho\ge T=2\sqrt q-(2\sqrt q-1)/k\). For \(k=1\) the model has top eigenvalue 1. For \(k=2\), the determinant of \(T I\) minus the tridiagonal matrix is \(-q/4-\sqrt q/4-3/8<0\). For \(k\ge3\), deleting the last row and column and replacing the first off-diagonal by \(\sqrt q\) gives an ordinary weighted path of order \(k\); by testing its positive sine eigenvector,
\[
 \rho\ge 2\sqrt q\cos(\pi/(k+1)).
\]
Using \(\cos z\ge1-z^2/2\) and \(\pi^2<10\), this suffices if \([2-10k/(k+1)^2]\sqrt q\ge1\). The bracket increases for \(k\ge1\); it is at least 1 for \(k\ge8\) and at least \(1/8\) for \(k\ge3\). Thus only \(3\le k\le7,\ 1\le q\le63\) remain. For transparency here is a reproducible finite integer check, with counts by the first nonpositive leading principal minor of \(k(TI-A)\), where \(A\) is the displayed tridiagonal matrix:
    
| \(k\) | first nonpositive minor: order (frequency) |
|---|---|
| 3 | 3 (63) |
| 4 | 4 (63) |
| 5 | 4 (1), 5 (62) |
| 6 | 4 (1), 5 (62) |
| 7 | 5 (18), 6 (45) |

Specifically start with \(P_0=1, P_1=s=1+(2k-2)\sqrt q\). For \(2\le j\le k+1\), compute
\[
 P_j=(s+[j=k+1]kq)P_{j-1}-k^2(q+[j=2])P_{j-2}.
\]
For each \(q=1,\ldots,63\), record the first \(j\) with \(P_j\le0\); these five loops yield the table. Elements are integer pairs \(a+b\sqrt q\): to test the sign when the two terms disagree, compare \(a^2\) with \(b^2q\). Thus \(TI-A\) is never positive definite, proving the bound. ∎

At maximum degree three and \(k=2\), the printed expression on [1, p. 53] simplifies to \(5/2-\sqrt2\), not \(3-2\sqrt2\). This is an arithmetic correction only.

### References

[1] C. Hu, B. Hua, S. Kamtue, S. Liu, F. Münch and N. Peyerimhoff, *On a magneto-spectral invariant on finite graphs*, [arXiv:2507.03754v4](https://arxiv.org/abs/2507.03754v4), especially §§2.1–2.4, 3.3, 4.5 and 6.

[2] A. Albert, *Conditions for positive and nonnegative definiteness in terms of pseudoinverses*, SIAM J. Appl. Math. 17 (1969), 434–440. https://doi.org/10.1137/0117041

[3] D. C. Chu, *Polyphase codes with good periodic correlation properties*, IEEE Trans. Inform. Theory 18 (1972), 531–532. https://doi.org/10.1109/TIT.1972.1054840

[4] Z. He, *Petersen magnetic height and rigidity over the full circle of gains*, WRS-P001190-v1 (2026), https://doi.org/10.5281/zenodo.24700974.

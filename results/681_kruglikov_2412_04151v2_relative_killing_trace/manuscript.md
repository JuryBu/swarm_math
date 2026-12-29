# The determinant connection of the relative Killing equation

## Abstract

On a pseudo-Riemannian manifold, the canonical finite prolongation of the relative Killing equation with cofactor $L$ has curvature of trace $-N\,dL$, where $N$ is its rank. In covariant jets formed using the line connection $d-L$, commuting two derivatives lowers the order of the remaining jet by two. A second calculation, in ordinary jets, identifies the coefficient of $L$ by gauge covariance. In particular, flatness implies closedness of the cofactor in every tensor degree, settling the previously open general-degree conjecture of Kruglikov (beyond the low-degree cases $d=1$ and $d=2$).

## 1. The equation and its determinant

Let $M$ be a smooth real manifold of dimension $m\ge2$ with a nondegenerate metric $g$ of any signature, and let $d\ge1$. Lower indices by $g$, so a degree-$d$ polynomial on a cotangent fiber becomes a symmetric covariant tensor evaluated on a tangent vector. Parentheses mean normalized symmetrization. Let $H=M\times\mathbb R$ carry the connection $d-L$, and write $\mathbb D$ for its tensor product with the Levi-Civita connection. Each tensor jet carries **one** copy of $H$. A relative Killing tensor is a section of $S^dT^*M\otimes H$ satisfying
$$
             (\mathbb D K)_{\rm sym}=0,\qquad
 \nabla_{(i}K_{j_1\ldots j_d)}=L_{(i}K_{j_1\ldots j_d)}.             \tag{1}
$$
We use the curvature convention $F_{ab}=[D_a,D_b]$ in coordinate frames.

**Theorem.** Let $D^L$ be the holonomic prolongation of (1), closed at order $d+1$, and put
$$
 N=\frac{(m+d-1)!(m+d)!}{(m-1)!\,m!\,d!\,(d+1)!}.
$$
Its determinant line identifies canonically with the determinant of the ordinary Killing symbol bundle tensored with $H^{\otimes N}$. Under this identification its determinant connection is induced by Levi-Civita on the symbol and by $d-L$ on each line factor. In particular,
$$
                     \operatorname{tr}F(D^L)=-N\,dL.                 \tag{2}
$$

Gauge covariance on the *solution space* alone does not prove the theorem: for general coefficients there need be no parallel frame. We calculate on all formal equation jets, whether or not they extend to solutions.

## 2. The symbol and the full coordinate connection

Denote by $P_{k,d}$ the polynomials in two tangent-vector variables $z,v$, homogeneous of degrees $k,d$, respectively. Let
$$
 T=v^i\partial_{z^i},\qquad S=z^i\partial_{v^i},\qquad
 G_k=\ker(T:P_{k,d}\longrightarrow P_{k-1,d+1}),
$$
with $T=0$ at $k=0$. The formulas are invariant under simultaneous linear changes of coordinates. The $G_k$ are the two-row Killing symbols of shape $(d,k)$ for $0\le k\le d$; their kernel description suffices here.

For $1\le k\le d+1$, $T$ is onto. To see this, use the auxiliary positive inner product for which distinct monomials are orthogonal and $\|z^\beta v^\alpha\|^2=\beta!\alpha!$. Then $T^*=S$, and $[T,S]=E_v-E_z$ in terms of the Euler operators. On the target the commutator is $d+2-k>0$. If $Sq=0$, pairing with $q$ would give $(d+2-k)\|q\|^2=-\|Tq\|^2$, so $q=0$. This auxiliary inner product imposes no restriction on $g$. In particular $TS$ on the target is invertible; set
$$
       R_k=S(TS)^{-1},\qquad \Pi_k=1-R_kT,\qquad \Pi_0=1.           \tag{3}
$$
These are a natural right inverse of $T$ and projection onto $G_k$. At $k=d+1$ the two spaces have equal dimension, so $G_{d+1}=0$. With $h_j=\binom{m+j-1}{j}$ and $h_{-1}=0$, we obtain $n_k:=\dim G_k=h_kh_d-h_{k-1}h_{d+1}$. Summing to $d$ and using $\sum_{k=0}^d h_k=\binom{m+d}{d}$ gives $\sum n_k=N$.

Here is an exact local formula for every row of the connection. Write $p(x,v)=K_{i_1\ldots i_d}(x)v^{i_1}\cdots v^{i_d}$. In the fixed line trivialization (1) is $v^i\partial_i p=B(x)p$, where
$$
          B(x)=\Gamma^\ell_{ij}(x)v^iv^j\partial_{v^\ell}+L_i(x)v^i .
$$
Let $B_r=(z\cdot\partial_x)^rB(x)/r!$, and let $p_k$ denote the term of degree $k$ in the Taylor expansion of $p(x+z,v)$. Given arbitrary $u_k\in G_k$ for $0\le k\le d$, put $u_{d+1}=0$. The equation jets are reconstructed successively by
$$
 p_0=u_0,\qquad
 p_k=u_k+R_k\sum_{r=0}^{k-1} B_r p_{k-1-r},\qquad 1\le k\le d+1.   \tag{4}
$$
Indeed, applying $T$ gives exactly the differentiated equation in Taylor coefficients. The factorials give the multi-index binomial coefficients when expressed in ordinary derivatives. Formula (4) is the full coordinate version of equation (5) of [1], with the Christoffel contributions included. Conversely $u_k=\Pi_kp_k$. This identifies the rank-$N$ bundle $E_L$ of formal equation jets through order $d+1$ with their order-$d$ projections, since the last equation determines $p_{d+1}$ uniquely.

In these coordinates the connection is
$$
       (D_a^L u)_k=\partial_a u_k-\Pi_k\partial_{z^a}p_{k+1}(u),
                         \qquad 0\le k\le d.                          \tag{5}
$$
Intrinsically an order-$(d+1)$ holonomic jet specifies a first jet of the order-$d$ data. This first jet respects the equation constraints through order $d$, since their first total derivatives occur through order $d+1$. It therefore specifies a splitting into $J^1E_L$, hence a connection. Formula (5) is that splitting in free coordinates. To check the solution correspondence directly, suppose (5) vanishes. Inductively $\partial_a p_j=\partial_{z^a}p_{j+1}$ for $j\le d$: the free projections agree by (5); applying $T$ to the difference gives zero by (4), the product rule, $\partial_a B_r=\partial_{z^a} B_{r+1}$, and the induction hypothesis. The projection and $T$ determine each polynomial. At $j=0$ the identity and (4) recover (1). Conversely jets of solutions plainly satisfy (5).

## 3. Covariant jets and the trace

Use the covariant Taylor coefficients $q_k=(\mathbb D^k K)(z,\ldots,z;v,\ldots,v)/k!$, with symmetric derivative slots, and take $w_k=\Pi_k q_k$. The leading term of $q_k$ is $p_k$. This is a second splitting, related to (4) by a triangular transformation with identity diagonal in the same coordinate frames. The graded spaces are $G_k\otimes H$. The determinant-line identification is thus independent of lower-order choices.

We track carefully the derivative order in the commutators. On a tensor bundle tensored with $H$, exchanging two covariant derivatives acts by curvature on each tensor index and by $-dL$ on the line. This follows from the tensor product rule and $[\partial_a-L_a,\partial_b-L_b]=-(dL)_{ab}$. In $\mathbb D^{k+1}K$, interchanging adjacent derivative slots produces only terms involving at most $k-1$ derivatives of $K$. For an exchange in inner slots, the remaining outer derivatives act by the product rule: if $j$ hit curvature, at most $k-1-j$ hit $K$. Torsion-freeness excludes a first-order commutator term. This reasoning also applies to the covariant indices of already differentiated tensors.

Now $Tq_{k+1}$ inserts one $v$ into a derivative slot. Move that derivative to the innermost position. Contracted with the other $v$'s, it gives the covariant derivatives of (1), which vanish on our equation jets. All commutation errors have order at most $k-1$ in $K$. There are no errors for $k=0$. Therefore
$$
  q_{k+1}=w_{k+1}+R_{k+1}Tq_{k+1}
         =w_{k+1}+\text{terms of order at most }k-1.                  \tag{6}
$$
At $k=d$ the first term is zero, not an extra free jet. Likewise $\mathbb D_a q_k-\partial_{z^a}q_{k+1}$ involves at most $k-1$ derivatives of $K$: compare the outermost derivative with its average over all slots. The factorials give coefficient one in this comparison. The projections (3) are parallel for the induced connection, being natural under linear changes of frames. Using (6) and the triangular reconstruction of lower jets, we obtain in the $w$-splitting
$$
 (D_a^Lw)_k=(\nabla_a^{G_k}-L_a)w_k
         -\Pi_k\partial_{z^a}w_{k+1}+\sum_{j<k} C_{akj}w_j.          \tag{7}
$$
The last sum specifies the positions of the corrections: the full operator in equivalent coordinates is already given by (3)–(5). In particular none of these corrections, even those involving derivatives of the line curvature, can multiply $w_k$. The entire connection does **not** generally preserve the descending filtration: the $w_{k+1}$ term matters. We have calculated diagonal blocks in a splitting, not an induced connection on a purported parallel filtration.

Relative to the direct sum of Levi-Civita connections on the $G_k$, the contribution of row $k$ to the diagonal trace is exactly $-n_k L$. The determinant of the direct sum has flat metric connection. Indeed, work in a local pseudo-orthonormal frame; each elementary Lie algebra generator for a pair of coordinate indices is conjugate to its negative by the reflection reversing one of those coordinates. The same holds in every natural $G_k$-representation, so each generator has trace zero there. These generators span $\mathfrak{so}(g)$, including in dimension two. This proves the determinant-connection assertion without a positivity or orientation assumption on $g$. Finally the wedge-square of a connection matrix is a commutator in each pair of directions, hence has zero trace. Taking exterior derivatives gives (2).

## 4. A check by gauge covariance

Formula (4) also gives a direct test in raw free coordinates: $p_j$ has no free terms above level $j$, and its level-$j$ part is just the inclusion of $u_j$. Thus, in the reconstruction of $p_{k+1}$ in row $k$, **only** $B_0p_k$ can supply a diagonal term. This remains true at closure. The diagonal difference between the $L$ and zero matrices depends at each point on $L(x)$ alone.

For $L=df$, multiplication by $e^f$ carries (1) at zero to (1) at $df$. By the product rule its jet map carries each prolonged equation to the corresponding one. The holonomic first-jet inclusion commutes with that map, so the connections themselves intertwine. On the raw free data the gauge matrix $G$ is triangular and every diagonal block is $e^f$ times the identity. Consequently $\det G=e^{Nf}$. For $D=\partial+A$ the formula is $A'=GAG^{-1}-(\partial G)G^{-1}$; its trace difference is $-Ndf$. For arbitrary $L$ choose $df(x)=L(x)$ at the point of interest. By the diagonal calculation this proves the same trace difference there without assuming closedness. Without the diagonal calculation, comparing exact cofactors would not rule out terms such as $\delta dL$; similarly, [3, §2.1, Proposition 2.3] characterizes local rescalability of a single given relative Killing tensor rather than the determinant curvature of the full prolongation for an arbitrary cofactor.

**Corollary.** The relative prolongation is flat locally if and only if $dL=0$ and $g$ has constant sectional curvature locally.

Flatness implies $dL=0$ by (2); note that the case $d=2$ was already reported in [1, Remark 4], and the case $d=1$ also follows from affine first-order prolongation formulas, whereas (2) establishes the uniform determinant identity across all $m\ge 2$ and $d\ge 1$. On a contractible neighborhood $L=df$, hence the ordinary and relative connections are conjugate. Flatness is equivalent to a full local parallel frame, i.e. to $N$ independent local ordinary Killing tensors. Now apply the classical maximal-dimension characterization for ordinary Killing tensors ([1, introduction]; [2, equation (5) and the sentence following it]). This classical result is needed only for the corollary. There is no assertion of global exactness or of a global parallel frame on a non-simply-connected manifold.

## References

1. B. Kruglikov, *Rational first integrals and relative Killing tensors*, Journal of Geometry and Physics **225** (2026), 105819, [doi:10.1016/j.geomphys.2026.105819](https://doi.org/10.1016/j.geomphys.2026.105819). See §1.1, equations (4)–(5) and Remark 4; [arXiv:2412.04151v2](https://arxiv.org/abs/2412.04151v2).
2. T. Houri, K. Tomoda and Y. Yasui, *On integrability of the Killing equation*, Classical and Quantum Gravity **35** (2018), 075014, [doi:10.1088/1361-6382/aaa4e7](https://doi.org/10.1088/1361-6382/aaa4e7); [arXiv:1704.02074](https://arxiv.org/abs/1704.02074).
3. A. Aoki, T. Houri and K. Tomoda, *Rational first integrals of geodesic equations and generalised hidden symmetries*, Classical and Quantum Gravity **33** (2016), 195003, [doi:10.1088/0264-9381/33/19/195003](https://doi.org/10.1088/0264-9381/33/19/195003). Section 2.1, Proposition 2.3 (also cited as II.3) treats local rescalability of a given tensor.

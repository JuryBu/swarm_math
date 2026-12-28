# A minimal Frobenius parabolic complementary to a nilpotent centralizer in type A

**Abstract.** For each $n\geq 3$ we exhibit an explicit integral nilpotent matrix $e_{\mathbb Z}\in\mathfrak{sl}_n(\mathbb Z)$ with one Jordan block of length three for which the standard parabolic subalgebra specified in Panyushev's Conjecture 7.5 is a vector-space complement to its centralizer in $\mathfrak{sl}_n$. Reversing one of two coordinate flags reduces the common stabilizer to matrices whose permitted entries form a bipartite tree, and a vector and a covector eliminate every entry except a common scalar. In odd dimension an invariant intermediate line in a quotient introduces one additional coefficient, which a nonzero pairing eliminates. We also distinguish two statements concerning Frobenius subalgebras in Conjecture 7.1(i): an explicit six-dimensional non-solvable embedding into $\mathfrak{sp}_6$ disproves its universal containment assertion without contradicting its extremal-dimension assertion (noting that a different, ten-dimensional non-solvable Frobenius seaweed in $\mathfrak{sp}_6$ already follows from earlier type-C seaweed results of Panyushev--Yakimova and Coll--Hyatt--Magnant).

## 1. The statement and the parabolic

Let $K$ be an algebraically closed field of characteristic zero, $V=K^n$, $G=\mathrm{SL}(V)$, and $\mathfrak g=\mathfrak{sl}(V)$. We write $E_{ij}$ for matrix units and take the upper triangular Borel $\mathfrak b$. The index of a Lie algebra is the minimum, over its linear functionals $f$, of the nullity of $f([x,y])$; an algebra of index zero is *Frobenius*. A coadjoint orbit is *strange* if a stabilizer of a point in it admits a Lie subalgebra as a vector-space complement. We identify $\mathfrak g$ and its dual by trace.

Put $k=\lfloor n/2\rfloor$. If $n$ is odd, let $A$ consist of all even indices in $[1,n-1]$. If $n=2k$, let $A$ consist of the even indices strictly less than $k$ and the odd indices strictly greater than $k$, again in $[1,n-1]$. These are precisely the three cases of [P, §7.1, following Conjecture 7.5]. In particular $A=\{2\}$ at $n=3$, and $A=\{3\}$ at $n=4$. Since no two chosen indices are consecutive, the corresponding standard parabolic is
$$
 \mathfrak p_A=\mathfrak b\oplus\bigoplus_{i\in A}K E_{i+1,i}.
$$
Indeed its diagonal blocks are singletons and the pairs $(i,i+1)$ for $i\in A$. Its derived Levi factor is $\mathfrak{sl}_2^{\oplus |A|}$.

**Theorem 1.** For each $n\geq3$ there is an explicitly specified integral nilpotent matrix $e_{\mathbb Z}\in\mathfrak{sl}_n(\mathbb Z)$ whose image $e\in\mathfrak{sl}_n(K)$ lies in the nilpotent orbit with Jordan partition
$$
 \lambda=\begin{cases}(3,2^{k-2},1),& n=2k,\\
                       (3,2^{k-1}),& n=2k+1 .
         \end{cases}
$$
For this $e$,
$$
       \mathfrak{sl}_n=\mathfrak{sl}_n^e\oplus\mathfrak p_A,
       \qquad f(X)=\operatorname{tr}(eX)\quad(X\in\mathfrak p_A)
$$
gives a vector-space splitting into Lie subalgebras (already defined over $\mathbb Q$) and a Frobenius functional on the second summand. The latter has the smallest dimension among Frobenius parabolic subalgebras of $\mathfrak{sl}_n$.

This proves [P, Conjecture 7.5] for all $n\geq 3$. In [P, §7.1], Panyushev establishes the orbit dimensions, the uniqueness of $\mathcal O(\lambda)$ under $\lambda_1=3$ and $\lambda_2<3$, and the minimal-dimension bound for Frobenius parabolics; in [P, Theorem 5.2 and Remark 7.6] he proves odd-dimensional strangeness via a non-parabolic complement; and immediately after Conjecture 7.5 he reports verification of the conjecture for $3\le n\le 7$. The contribution here is the uniform all-$n$ integral construction and proof for his explicit choice of $A$. These orbits are nonspherical by the height criterion in type A [P, §5, Remark 5.5]: the largest Jordan block has length three.

Index criteria recognize Frobenius parabolics without imposing a Jordan type on a representative of a functional. For instance, the compositions giving Frobenius parabolics are described by Duflo and Yu [DY], and graph constructions furnish Frobenius functionals [GG]. The extra condition here is a transverse centralizer in the prescribed adjoint orbit, not just index zero.

## 2. Two elementary observations

Write $R=R_k$ for the reversal permutation matrix and $u=(1,\ldots,1)^t\in K^k$. Consider matrices $F$ which belong both to the parabolic pattern induced on the last $k$ coordinates and to the reversal of the pattern induced on the first $k$ coordinates. The former pattern is upper triangular with selected subdiagonal entries; the latter is lower triangular with selected superdiagonal entries. Within the first block an internal edge $i$ is selected exactly when $i$ is even; reversal carries it to $j=k-i$. Thus the common pattern contains the superdiagonal entry $(j,j+1)$ precisely for $j\equiv k\pmod 2$. In the last block the global index for edge $j$ is $k+j$ if $n=2k$, and $k+1+j$ if $n=2k+1$. The former must be odd, the latter even. Both give $j\not\equiv k\pmod 2$ for the subdiagonal entry $(j+1,j)$. Hence there are exactly the $k$ diagonal entries and one directed edge between each pair of consecutive indices. Denote the resulting matrix space by $T_k$. The description also holds for $k=1$.

**Lemma 2 (weighted row and column equations).** Let $u_0$ be a column and $v_0$ a row of length $k$, all of whose entries are nonzero. If $Y\in T_k$, $Yu_0=0$ and $v_0Y=0$, then $Y=0$.

*Proof.* Introduce a row vertex and a column vertex for each index and join them for each permitted entry. Contracting the $k$ disjoint diagonal edges gives a path on $k$ vertices. Thus before contraction the graph is connected with $2k$ vertices and $2k-1$ edges, hence a tree. Give edge $(i,j)$ weight $(v_0)_iY_{ij}(u_0)_j$. The two matrix equations say that every vertex has incident sum zero. A leaf forces the weight on its sole edge to vanish; delete this edge and leaf and continue. Every weight vanishes. The multipliers are nonzero. ∎

**Lemma 3 (dimensions, cf. [P, §7.1]).** The orbit of type $\lambda$ in Theorem 1 and $\mathfrak p_A$ have the same dimension, namely $\dim\mathfrak b+\lfloor(n-1)/2\rfloor$.

*Proof.* The $\mathfrak{gl}_n$-centralizer dimension of a nilpotent of partition $\lambda$ is $\sum_j(\lambda'_j)^2$: a homomorphism between two cyclic nilpotent blocks has dimension the smaller of their lengths; summing the indicator that both blocks have length at least $j$ gives the displayed sum. Thus orbit dimension is $n^2-\sum_j(\lambda'_j)^2$, also for $\mathrm{SL}_n$. The columns are $(k,k-1,1)$ or $(k,k,1)$, respectively. The dimensions are $2k^2+2k-2$ and $2k^2+4k$. On the other hand $\dim\mathfrak p_A=n(n+1)/2-1+|A|$, with $|A|=k-1$ in even and $k$ in odd dimension. ∎

Among orbits with exactly one block of size three and none larger these dimensions characterize the indicated orbit: the other two column lengths are ordered, sum to $n-1$, and have uniquely minimal sum of squares when they differ by at most one. There is no assertion of uniqueness among partitions with unrestricted largest block.

## 3. The matrix and its stabilizer

For every $k\geq2$, define a row $v$ of length $k$ as follows. For even $k$, repeat the pair $(1,-1)$; for odd $k$, repeat this pair $(k-3)/2$ times and append $(1,1,-2)$. All entries are nonzero and $vu=0$. For $k\geq1$, let $a$ be the alternating row starting with $1$, with its last entry replaced by $1$. Then $au=1$ for odd $k$, and $au=2$ for even $k$.

**Even dimension.** Use $V=U\oplus W$ in coordinate order with both spaces of dimension $k$, identify $U$ with $W$ by $R$, and take
$$
             e=\begin{pmatrix}0&0\\R&uv\end{pmatrix}.
$$
Its image is $W$; its square has only the block $uvR:U\to W$, of rank one, and its cube vanishes because $vu=0$. In particular its trace vanishes. Its rank is $k$.

For the centralizer calculation initially allow arbitrary trace, writing $\widetilde{\mathfrak p}_A$ for the same pattern in $\mathfrak{gl}_n$. Commutation forces $X$ to preserve $W=\operatorname{im}e$; membership in $\widetilde{\mathfrak p}_A$ forces it to preserve $U$ because $k\notin A$. Thus $X=\mathrm{diag}(D,F)$. The equations are $FR=RD$ and $Fuv=uvF$. The first places $F=RDR$ in $T_k$. The second forces $Fu=cu$ by invariance of the image line, and hence $vF=cv$. Apply Lemma 2 to $Y=F-cI$: $F=cI$, and so $D=cI$.

**Odd dimension.** In coordinate order use $V=U\oplus Kz\oplus W$ with end blocks of dimension $k$, and take
$$
          e=\begin{pmatrix}0&0&0\\aR&0&0\\R&u&0\end{pmatrix}.
$$
Its square has only the block $uaR:U\to W$, of rank one, and its cube is zero. The map $U\oplus Kz\to Kz\oplus W$ induced by $e$ is an isomorphism: if $Rx+ut=0$ and $aRx=0$, then $(au)t=0$, so $t=x=0$. Hence $\ker e=W$, $\operatorname{im}e=Kz\oplus W$, and its rank is $k+1$.

Preservation of this kernel and image makes a commuting $X$ lower block triangular. In $\widetilde{\mathfrak p}_A$ it must be
$$
           X=\begin{pmatrix}D&0&0\\b&c&0\\0&h&F\end{pmatrix}.
$$
Indeed an entry from $U$ to $W$ lies at least two places below the diagonal. Only one of $b,h$ can be present: when $k$ is even, $b$ is supported on the last coordinate and $h=0$; when $k$ is odd, $b=0$ and $h$ is supported on the first coordinate. This uses the two global edge indices $k,k+1$, exactly one of which is even. Put $D'=RDR$ and $b'=bR$. Block multiplication of $Xe=eX$ gives
$$
     aD'=ca,\qquad Fu=cu,\qquad F+ha=D'+ub'.
$$
Sandwich the last equation between $a$ and $u$. The first two equations cancel its square-block terms, leaving $(ah)(au)=(au)(b'u)$. Since $au\ne0$, $ah=b'u$. For even $k$, $b'$ is supported in coordinate one and $u_1=1$, so $b'=0$. For odd $k$, $h$ is supported in coordinate one and $a_1=1$, so $h=0$. Thus $F=D'\in T_k$. Lemma 2 with $v_0=a$ gives $F=D'=cI$. Again $X=cI$.

In both cases we have proved that the common centralizer in the full parabolic consists exactly of scalars. In trace zero, $nc=0$ forces $c=0$. The ranks of $e,e^2$ and $e^3=0$ show that there is one length-three block, with the remaining lengths as in Theorem 1: the number of length-two blocks is $\operatorname{rank}e-2$. Lemma 3 now gives the required vector-space direct sum of subalgebras.

**A functional and minimality.** On $\mathfrak g$ the radical of $B_e(X,Y)=\operatorname{tr}(e[X,Y])$ is $\mathfrak g^e$ by nondegeneracy of trace. Restricting to a vector-space complement of the radical preserves nondegeneracy. Hence the functional displayed in Theorem 1 is Frobenius. Given any Frobenius parabolic $\mathfrak q$, take a Borel $\mathfrak b'\subseteq\mathfrak q$ and choose a nondegenerate Kirillov form on $\mathfrak q$. Its restriction to $\mathfrak b'$ has nullity at most $\dim\mathfrak q-\dim\mathfrak b'$, since the radical is contained in the orthogonal complement. Thus $\dim\mathfrak q\geq\dim\mathfrak b+\operatorname{ind}\mathfrak b$ (cf. [P, §7.1]). The Borel index is $\lfloor(n-1)/2\rfloor$, as seen from the meander below. Equality follows from Lemma 3. This finishes the proof of Theorem 1.

For an independent verification of the index, the Dergachev--Kirillov formula [DK] in trace zero is $2C+P-1$, where $C,P$ count cycles and paths (including isolated vertices). Draw the bottom arcs joining $i$ to $n+1-i$ for $i\leq k$, and use the adjacent pairs indexed by $A$ for top arcs. For the Borel there are no top arcs, hence $\lceil n/2\rceil$ paths. For the parabolic contract the bottom arcs and label the resulting vertices by $j=\min(i,n+1-i)$. An edge between consecutive new labels $j,j+1$, $1\le j<\lceil n/2\rceil$, has two candidate top indices $j,n-j$. Exactly one is in $A$: in odd dimension the two have opposite parity; in even dimension they have the same parity but lie on opposite sides of $k$, where opposite parities are selected. The only possible edge within a contracted pair is the middle edge in even dimension, and $k\notin A$. The contracted graph is therefore a path, hence the original graph is connected. It has $k+|A|=n-1$ edges and maximum degree two, so it too is a path.

**Fields of definition.** The matrix $e_{\mathbb Z}$ and elimination are over $\mathbb Z$, so the displayed vector-space splitting into Lie subalgebras is already defined over $\mathbb Q$ without passage to an algebraic closure (no classification of rational $\mathrm{SL}_n(\mathbb Q)$-conjugacy classes by partitions is claimed or needed, and the direct sum is a vector-space splitting by subalgebras, not a direct product of Lie algebras). Over a field of characteristic different from two the same calculation gives the ranks and scalar common centralizer in the full matrix pattern. Its intersection with $\mathfrak{sl}_n$ is zero exactly when the characteristic does not divide $n$; if it divides $n$, the identity itself obstructs every such zero-intersection assertion. When $n$ is invertible the dimension and trace-form arguments likewise give the splitting and nondegenerate functional. We use the characteristic-zero index literature only in its stated setting.

## 4. Consequences and a separate containment question

By [P, Theorem 4.1] every orbit in the sheet of this nilpotent orbit forms a strange pair with the same $\mathfrak p_A$: for each orbit there is a suitable representative. This is an application of the sheet theorem, not a statement about every representative in fixed coordinates.

For completeness, set $\mathfrak c=\mathfrak g^e$, $\mathfrak p=\mathfrak p_A$, and let $\pi_c,\pi_p$ be the projections of the splitting. For $x,y\in\mathfrak c$, $s,t\in\mathfrak p$, put $m=[x,t]+[s,y]$. The two brackets on $x+s,y+t$ are
$$
    B_0=[x,y]+\pi_p m,\qquad B_\infty=[s,t]+\pi_c m .
$$
Their sum is the original bracket. For $z\ne0$, $B_0+zB_\infty$ is its pullback under $x+s\mapsto x+zs$. Writing the rescaled pencil $wB_0+B_\infty$ with $w=1/z$ (equivalently reading the $z^2$-coefficient of the polynomial Jacobi identity for $B_0+zB_\infty$), both projective endpoints satisfy the Jacobi identity; the two contractions are $\mathfrak c\ltimes\mathfrak p^{\rm ab}$ and $\mathfrak p\ltimes\mathfrak c^{\rm ab}$. Their linear Lie--Poisson brackets give the compatible pencil of [P, §7.2; PY21, §3]. This alone does not establish maximal transcendence degree or polynomiality of the associated Poisson-commutative algebra.

In this family the central-polynomial question [P, Conjectures 7.3--7.4] also has an elementary answer. The center of the nilpotent centralizer in $\mathfrak{sl}_n$ is spanned by $e,e^2$ [P, §7.1]. If $d\ne0$, the nilpotent $de+te^2$ has the same ranks of all powers as $e$, because $dI+te$ is invertible and commutes with $e$. If $d=0$, the result is zero or square-zero and spherical, hence strange [P, Theorem 4.4]. This argument applies to the stated family, not all strange nilpotent orbits.

**Proposition 4.** In characteristic zero the universal containment assertion in [P, Conjecture 7.1(i)] is false.

*Proof.* Let $\mathfrak h$ be the standard parabolic of block sizes $(1,2)$ in $\mathfrak{sl}_3$. It is Frobenius by the path computation above for $n=3$; it contains the lower-right $\mathfrak{sl}_2$, so it is not solvable. Put the alternating form $\langle(x,\xi),(y,\eta)\rangle=\eta(x)-\xi(y)$ on $K^3\oplus(K^3)^*$. The faithful embedding $D\mapsto\mathrm{diag}(D,-D^t)$ places $\mathfrak h$ in the simple Lie algebra $\mathfrak{sp}_6$. In type $C_3$ the Borel index is zero: its Kostant cascade has the three independent roots $2\epsilon_1,2\epsilon_2,2\epsilon_3$. The Tauvel--Yu--Joseph index formula [TY, §4.7; J, §8] (cf. [PY16, Theorem 5.1; P, §7.1]) then gives for each parabolic the cardinality of the cascade of the semisimple part of its Levi factor. This is positive for every parabolic other than a Borel. Thus only Borels could be Frobenius parabolics containing $\mathfrak h$. They are solvable and cannot contain it. ∎

**Type-C precedents.** The existence of a non-solvable Frobenius subalgebra of $\mathfrak{sp}_6$ not contained in any Frobenius parabolic already follows from earlier type-C seaweed literature: Panyushev and Yakimova [PY16, §4(ii) and Theorem 5.1] (and independently Coll, Hyatt, and Magnant [CHM, Corollary 5.1]) yield the ten-dimensional non-solvable Frobenius symplectic seaweed $\mathfrak q_3^C((1)\mid(3))\subset\mathfrak{sp}_6$ (whose Levi types $C_2$ and $A_2$ share the $\pm\alpha_2$ root spaces), while Theorem 5.1 of [PY16] identifies Borels as the unique Frobenius parabolics in type $C_3$. (Likewise, in [P, Example 7.2(b)], the listed $A_2\subset G_2$ contains the same six-dimensional non-solvable $A_2$-parabolic, whereas $G_2$ also has only Borels as Frobenius parabolics.) Proposition 4 gives a distinct, six-dimensional explicit witness refuting the universal containment clause of Conjecture 7.1(i) directly.

The assertion that the maximum dimension of a Frobenius subalgebra is achieved by some parabolic is weaker than universal containment. Proposition 4 does not refute that assertion, the dimension bound or the sphericity assertion in Conjecture 7.1(ii), or any general assertion about centers of strange stabilizers.

## References

- [CHM] V. Coll, M. Hyatt, and C. Magnant, *Symplectic meanders*, Commun. Algebra **45** (2017), 4717--4729, [arXiv:1602.01146](https://arxiv.org/abs/1602.01146), Corollary 5.1.
- [DK] V. Dergachev and A. Kirillov, *Index of Lie algebras of seaweed type*, Journal of Lie Theory **10** (2000), 331--343. [Journal text](https://jolt.centre-mersenne.org/item/10.5802/jolt.207/).
- [DY] M. Duflo and R. W. T. Yu, *On compositions associated to Frobenius parabolic and seaweed subalgebras of* $\mathfrak{sl}_n(\Bbbk)$, [arXiv:1409.7554](https://arxiv.org/abs/1409.7554).
- [GG] M. Gerstenhaber and A. Giaquinto, *Graphs, Frobenius functionals, and the classical Yang--Baxter equation*, [arXiv:0808.2423](https://arxiv.org/abs/0808.2423).
- [J] A. Joseph, *On semi-invariants and index for biparabolic (seaweed) algebras, I*, Journal of Algebra **305** (2006), 487--515. [DOI](https://doi.org/10.1016/j.jalgebra.2005.12.029).
- [P] D. I. Panyushev, *The index of subalgebras and strange coadjoint orbits*, [arXiv:2605.28796v1](https://arxiv.org/abs/2605.28796v1).
- [PY16] D. I. Panyushev and O. S. Yakimova, *On seaweed subalgebras and meander graphs in type C*, Pacific J. Math. **285** (2016), 485--499, [arXiv:1601.00305](https://arxiv.org/abs/1601.00305), §§4--5.
- [PY21] D. I. Panyushev and O. S. Yakimova, *Compatible Poisson brackets associated with 2-splittings and Poisson commutative subalgebras of* $\mathcal S(\mathfrak g)$, Journal of the London Mathematical Society **103** (2021), 1577--1595. [Preprint](https://arxiv.org/abs/2009.05271).
- [TY] P. Tauvel and R. W. T. Yu, *Sur l'indice de certaines algebres de Lie*, Annales de l'Institut Fourier **54** (2004), 1793--1810. [Journal text](https://www.numdam.org/item/AIF_2004__54_6_1793_0/).

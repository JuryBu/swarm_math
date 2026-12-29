# Two kernels and the Hausdorff question for quantized pure states

**Abstract.** The pure states of the bounded operators on a complex Hilbert space, with the involutive quantized topology of Gutiérrez García and Höhle, are Hausdorff separated exactly in dimensions zero and one. Three distinct vector states on a projective line already obstruct separation. For arbitrary subspaces, including those containing singular states, we give equivalent two-operator and bipartition tests, an exact inclusion-maximality criterion, and a sharp finite-dimensional size bound. The topology here is not the weak-star or norm topology.

## 1. The criterion

Let $A=B(H)$ and $Y=\sigma(\mathbb L(A))$. Identify the pure states $P$ with the maximal closed left ideals by $p_\rho=\{a:\rho(a^*a)=0\}$ (R. V. Kadison, *Irreducible operator algebras*, Proc. Natl. Acad. Sci. U.S.A. **43** (1957), 273–276, Theorem 2; see also R. V. Kadison and J. R. Ringrose, *Fundamentals of the Theory of Operator Algebras, Vol. II*, Theorem 10.2.10(i)–(iii)). For a unit vector $x$ in the defining representation this gives $p_x=\{a:ax=0\}$. We do not assume that all pure states arise in this representation. All subspaces carry restrictions of the opens on $Y$.

**Theorem.** $P$ is Hausdorff separated if and only if $\dim H\le1$. The same holds for the full vector-state subspace. For any $S\subseteq P$, ordinary and strong enriched Hausdorff separation are equivalent. Their common criterion is that for every $p\ne q$ in $S$ there exist $a,b\in A$ such that
$$
 a\notin p,\qquad b\notin q,\qquad S\subseteq Z_a\cup Z_b,
 \qquad Z_a=\{s\in P:a\in s\}. \tag{1}
$$

The reference is J. Gutiérrez García and U. Höhle, *Involutive quantales and quantale-enriched involutive topological spaces*, *Applied Categorical Structures* **34**(1), article **4** (2026), `doi:10.1007/s10485-025-09831-1` (preprint [arXiv:2503.03498v2](https://arxiv.org/pdf/2503.03498v2)). In arXiv v2 numbering we refer to (5.1)–(5.3), Propositions 5.2 and 5.3, and Example 5.5, which correspond in the published journal version to Propositions 20 and 21 and Example 4, respectively. In their construction $\mathbb L(A)$ is ordered by inclusion, with intersection as meet, closed linear sum as join, and the closed span of products as multiplication. Proper $p$ is prime when $IJ\subseteq p$ implies $IA\subseteq p$ or $AJ\subseteq p$. The adjoint exchanges **left and right** ideals; it is not an involution internal to the left ideal lattice. Instead, the tensor of the left and right ideal quantales is quotiented by identifying the two embeddings of each two-sided ideal, giving the quantic frame $\Omega_q(A)$ with the adjoint swap as involution. $Y$ identifies with the Hermitian strong spectrum of this frame. Neither is the quantale of truth values.

## 2. Proof of the criterion

Represent the six values of the authors’ $Q_2$ by bit masks $0,b,l,r,c,t=0,1,3,5,7,15$, respectively. Order means inclusion of bits and join is bitwise union. Dagger exchanges $l,r$ and fixes the other values. Set
$$
 D(0,0)=b,\quad D(1,0)=l,\quad D(0,1)=r,\quad D(1,1)=t.
$$
Zero is absorbing. For nonzero $u,v$, the printed product table reads
$$
 u\star v=D(\mathbf1_{l\le u},\mathbf1_{r\le v}).
$$
In particular $u\star v=(u\star t)\star(t\star v)$, **not** because $t$ is a unit. The topology is a right submodule for the strictly quantized unital extension, with values in $Q_2$; it contains constant top, is closed under joins, pointwise product and dagger, hence also under the left action. The quasi-magma of the Hausdorff test is $\star$.

For $p\ne q$ that test asks for opens $f,g$ such that
$$
 f(p)\star g(q)\not\le\bigvee_{s\in S} f(s)\star g(s)
$$
or the analogous inequality with both products reversed. Involution turns the reversed alternative into the displayed one with $f',g'$. By the product identity the inequality is unchanged when $f$ is replaced by the right-sided $f\star t$ and $g$ by the left-sided $t\star g$. One can normalize their representatives on all of $Y$ before restricting. These are exactly the ordered witnesses for *strong* separation; the converse is immediate.

For a closed left ideal $I$ write $U_I=\{p:I\not\subseteq p\}$. Put $h_I=\mathbb B_{I\otimes t}$. It equals $t$ on $U_I$, $l$ where $I\subseteq p$ but $IA\not\subseteq p$, and zero elsewhere. By Proposition 5.2(b) (published Proposition 20(b)), every left-sided open on $Y$ is
$$
 h_I\vee(h_J\star l),\qquad I\subseteq J,\quad J\text{ closed and two-sided}. \tag{2}
$$
The proposition applies since each closed left ideal is an intersection of maximal ones (Kadison 1957, Theorem 2; Kadison–Ringrose II, 10.2.10(iii)). As $JA=J$ and $IA\subseteq J$, (2) equals $t$ on $U_I$, $l$ on $U_J\setminus U_I$ and zero elsewhere. Right-sided opens have the dagger profiles. Thus both nonzero and top loci of a sided open are hit sets $U_K$. This argument also applies to singular points: it does not replace an arbitrary closed ideal by a kernel in $H$.

For right-sided $R$ and left-sided $L$, the four bits $1,2,4,8$ of $R(p)\star L(q)$ are present exactly under the following respective tests on its two factors:
$$
 (\ne0,\ne0),\quad (=t,\ne0),\quad(\ne0,=t),\quad(=t,=t).
$$
A bit absent from the join of diagonal products is absent from every diagonal product. Thus a violation yields two hit sets $U_I,U_J$ containing $p,q$ respectively with disjoint traces on $S$. Pick $a\in I\setminus p$ and $b\in J\setminus q$ to get (1). Conversely, from (1) take $I=\overline{Aa},J=\overline{Ab}$. Unitality and closedness give $U_I=P\setminus Z_a,\ U_J=P\setminus Z_b$ on $P$. For $h_I'$ at $p$ and $h_J$ at $q$ the cross product is $t$, whereas the diagonal join is at most $c<t$. This proves the criterion. Distinct maximal left ideals are incomparable: $a\in q\setminus p$ gives $h_{\overline{Aa}}(p)=t>h_{\overline{Aa}}(q)$, and interchanging the ideals supplies the other Fréchet witness.

## 3. Complete algebra and topology in dimension two

For $A=M_d(\mathbb C)$ write $J_W$ for the matrices whose rows lie in a given covector subspace $W$. Left multiplication by matrix units extracts any row and places it at any position, proving that every left ideal is uniquely $J_W$. Order, join and meet correspond to inclusion, span of the union and intersection. If $u\in W$ has $u_k\ne0$, multiply the matrix with sole row $u$ at position $i$ by the matrix with sole row $v\in V$ at position $k$: the resulting sole row at $i$ is $u_kv$. Hence $J_WJ_V=J_V$ for $W\ne0$ and zero otherwise. Adjoint gives the right ideal of matrices with columns in $W^*$, the conjugate transposes of the covectors. Every proper ideal is prime by this product rule; the maximal ones are precisely the covector hyperplanes.

For $d=2$ the lattice consists of bottom, one atom for each complex covector line, and top. Distinct atoms have join top and meet zero. The spectrum consists of bottom and the atoms, and the pure-state subspace consists exactly of the atoms, labeled by the annihilator rays in $\mathbb {CP}^1$. Here is a parameterization of **every** open on that line. Set
$$
 \mathscr H=\{0,1\}\cup\{\mathbf1_{\{p\ne s\}}:s\in\mathbb {CP}^1\}.
$$
Take all maps $p\mapsto D(u(p),v(p))$, where $u,v\in\mathscr H$, and form arbitrary pointwise bitwise unions, including the empty one. This describes exactly the opens, not just a necessary condition. Indeed a nonzero $h_I$ equals $t$ except possibly at the single atom $I$, where it is $l$. Its dagger has right-sided values. Each elementary tensor is the right profile times the left by (5.1). The decorations in (5.2), namely multiplication on the left by $r$, on the right by $l$, or both, independently set the corresponding high coordinate to zero, without annihilating the product. Zero factors give the zero function. Conversely the whole ideal gives a constant high coordinate, an atom gives a co-singleton, and a decoration gives a constant low coordinate. The join-base (5.2) proves the assertion. Value $c$ can occur as a join even though it is not a single product.

Take any distinct rays $x,y$. A potential cover (1) requires $ax\ne0$ and $by\ne0$. Each kernel is proper and contains at most one projective point. Two cannot cover the line, or indeed any triple of distinct rays in it. By §2 this evaluates both orders of the exact separation axiom: neither order witnesses separation, whether $x,y$ are orthogonal (e.g. $[1:0],[0:1]$) or nonorthogonal (e.g. $[1:0],[1:1]$). On the two-point restriction the conclusion reverses: choose $a$ killing $y$ but not $x$, and $b$ killing $x$ but not $y$. The cross value is $t$ and the diagonal join is $l\vee r=c$. The inclusion-maximal Hausdorff subsets of $\mathbb {CP}^1$ are exactly the pairs.

## 4. All dimensions and the reduced condition

If $\dim H\ge2$, any two distinct vector rays span a two-dimensional space $V$. For $a,b$ as in (1) the kernels of $a|_V,b|_V$ are proper subspaces of $V$. A third distinct ray on the same projective line therefore precludes (1) on the triple. This proves failure on the full vector-state space and on the full pure-state space, for every such pair. Enlarging the triple by singular states, including any that cannot be realized in the defining representation, cannot remove the obstruction. In dimension one a singleton is vacuously strongly Hausdorff. In dimension zero there are no normalized states, and pairwise separation is vacuous without needing a nonzero-unital-algebra convention. Example 5.5 (published Example 4) poses the question specifically for infinite dimension.

For vector rays $D$, put $V_D=\overline{\operatorname{span}}\{x:[x]\in D\}$. For a nonempty family $S$ of vector rays, reducedness (which carries a nonemptiness hypothesis in the source; the empty set is vacuously strongly Hausdorff) means precisely $x\notin V_{S\setminus\{[x]\}}$ for each member: all bounded operators killing $D$ kill its closed span, and the orthogonal projection onto $V_D^\perp$ witnesses every nonmembership. Reduced subsets satisfy (1), recovering Proposition 5.3 (published Proposition 21). In infinite dimension algebraic independence alone, as invoked in Example 5.5 (published Example 4), does *not* imply the required nonzero perpendicular vector exists. Adjoin to the orthonormal basis of $\ell^2$ the unit vector proportional to $\sum_{n\ge1}2^{-n}e_n$. Every finite subfamily is independent, yet deleting the new vector leaves a dense span. This corrects the reducedness assertion in the example, not the proposition. Reducedness is not necessary: the four rays $[(1,i,j)]$ for $i,j\in\{0,1\}$ in $\mathbb {CP}^2$ fail it (every three span), but the two level hyperplanes of a differing coordinate separate any chosen pair by (1).

## 5. Which subsets are inclusion-maximal?

Here is an incidence description of **all** the maximal subsets. In arbitrary dimension it uses only intersections and membership of ideals. In finite dimension it becomes a finite construction with projective flats. In particular it need not guess any enriched opens or test all putative supersets for Hausdorffness.

For $D\subseteq S$ put $K_D=\bigcap_{p\in D}p$ (empty intersection $A$) and define subsets of the whole parameter space $P$ by
$$
 H_D=\{s:K_D\subseteq s\},\qquad
 E_D(v)=\bigcup_{a\in K_D\setminus v}Z_a
       =\{s:K_D\cap s\not\subseteq v\}.
$$
For $u\ne v$ in $S$ take all cuts $A_0\sqcup B_0=S$ with
$$
 u\in A_0,\quad v\in B_0,\quad v\notin H_{A_0},\quad u\notin H_{B_0}. \tag{3}
$$
Each pair must have at least one such cut. This is equivalent to (1): given a cover, assign each point to a zero set that contains it (the two endpoints are forced onto opposite sides); conversely choose a member of $K_{A_0}\setminus v$ and a member of $K_{B_0}\setminus u$.

For sets that pass (3), construct the following single subset of $P$:
$$
 \begin{split}
 X_{\rm old}
 &=\bigcap_{u\ne v\in S}
   \ \bigcup_{\text{cuts (3) for }u,v}
   \big(E_{A_0}(v)\cup E_{B_0}(u)\big),\\
 X_{\rm new}
 &=\bigcap_{u\in S}\ \bigcup_{u\in A_0\subseteq S}
   \big((P\setminus H_{A_0})\cap E_{S\setminus A_0}(u)\big).
 \end{split}
$$
**Exact classification:** the inclusion-maximal subsets are precisely the sets passing (3) for which $X_{\rm old}\cap X_{\rm new}=\varnothing$. To prove it, take a point $s$ outside $S$. For an old pair its old cut remains valid with $s$ on side $A_0$ exactly when $K_{A_0}\cap s\not\subseteq v$, and similarly for the other side. Any new valid cut restricts to an old one. These are exactly the tests defining $X_{\rm old}$. For the new pair $u,s$ put $u$ on side $A_0$, so $s$ must be outside $H_{A_0}$ and its addition to the complementary side must still exclude $u$ from that side’s hull. This gives precisely $X_{\rm new}$. It already excludes every member $u$ of $S$ since $u\in H_{A_0}$ whenever $u\in A_0$. Finally (1) is hereditary, so every proper Hausdorff extension supplies a one-point extension. This proves the formula, including for mixed singular/vector subsets. For $P=\varnothing$ the empty subset is maximal.

For vector points alone, or all points in finite dimension, these formulas involve actual projective flats: $H_D=\mathbb P(V_D)$ when restricted to vector rays, with $\mathbb P(0)=\varnothing$. If $v\in H_D$ then $E_D(v)$ is empty; otherwise its restriction to vector rays is
$$
 \mathbb P(H)\ \setminus\
 \big(\mathbb P(V_D+\mathbb Cv)\setminus\mathbb P(V_D)\big).
$$
Indeed the exceptional new rays are exactly those for which the closed span of $D$ together with one new ray contains $v$. The sum of a closed space and a finite-dimensional space is closed. This gives a membership and maximality test by spans, unions, differences and intersections, not an identification with maximal linearly independent sets.

For completeness, it is a *finite* characterization in every positive finite dimension $d\ge 1$ (for $d=0$ the sole subset is the empty set, of cardinality $0$): by (1) a separated set with at least two points is contained in the union of two proper projective subspaces. Each trace on either subspace again satisfies the two-kernel test within it (restrict the separating operators; their kernels are subspaces, and projections realize them). Starting with one point in dimension $d=1$, induction gives $|S|\le 2^{d-1}$ for all integers $d\ge 1$; empty sets contribute nothing. For every integer $d\ge 1$, the $2^{d-1}$ points $[(1,\epsilon_1,\ldots,\epsilon_{d-1})]$, $\epsilon_i\in\{0,1\}$, attain this bound: use the two level hyperplanes of any differing coordinate, choosing the order to suit the pair. In particular they are maximal, though inclusion-maximal configurations of strictly smaller cardinality also exist (for example, in $\mathbb{CP}^3$ the seven rays $[(0,0,0,1)], [(0,0,1,0)], [(0,1,0,1)], [(0,1,1,0)], [(1,0,0,1)], [(1,0,1,0)], [(1,1,0,0)]$ are Hausdorff separated yet admit no extension by any complex ray in $\mathbb{CP}^3$, strictly below the maximum $2^{4-1}=8$). For *all* maximal sets, including any with smaller cardinality, apply (3) and the empty-locus test to configurations of at most this size. All cuts then form finite lists. Emptiness of any Boolean combination of the resulting projective flats is decidable by exact linear algebra over any field with effective arithmetic and zero-testing (for instance, coordinates in an algebraic number field, or in the exact complex arithmetic model with equality testing): in disjunctive form, an intersection flat minus finitely many flats is nonempty exactly when the intersection is nonzero and is contained in none of the excluded flats. This uses that a finite union of proper linear subspaces cannot cover a vector space over $\mathbb C$. The full criterion, not just the extremal cardinality, is therefore explicit in each dimension.

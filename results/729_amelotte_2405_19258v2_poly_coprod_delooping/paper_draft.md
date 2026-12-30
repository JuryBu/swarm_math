# Delooping polyhedral coproducts by separating supports

## Abstract

For pointed maps from contractible spaces to simply connected pointed CW-complexes, we prove Conjecture 4.8 of Amelotte, Hornslien, and Stanton [1, p. 1797]: when the indexing simplicial complex $K$ is shifted, or is the clique complex of a chordal graph, the loop-space product decomposition of [1, Theorem 4.5, p. 1796] deloops in the pointed derived homotopy category. We construct a map **into** the polyhedral coproduct from the finite-support weak product of the predicted mapping-space factors. In the shifted case the parameter space is a cubical cone: two critical cubes with disjoint vertex sets cannot meet inside a face of $K$, and critical cubes sharing a vertex can be separated by disjoint open intervals in that coordinate. For a chordal graph the homotopy limit reduces to a clique tree, where disjoint open intervals on non-tree edges suffice. These geometric separations assemble the unlooped factors without imposing a multiplication on a wedge, and recover the Porter–Hilton–Milnor splitting after looping.

## 1. Statement, conventions, and supported maps

We work in the pointed derived homotopy category of spaces (equivalently, Kan complexes or CW approximations of pointed spaces). Let $K$ be a finite simplicial complex on vertex set $[m]=\{1,\ldots,m\}$ (containing the empty face $\varnothing$; when $m=0$, $K=\{\varnothing\}$, the sole wedge is a point, the Hall word index set below is empty, and the empty product is a point). Consider the polyhedral coproduct $P_K$ of pointed maps $X_i\to A_i$, where each $X_i$ is contractible and each $A_i$ is a simply connected pointed CW-complex [1, Definition 1.1, p. 1782]. Replacing each contractible domain $X_i$ by a basepoint gives an objectwise weak equivalence to the diagram on $\operatorname{cat}(K)^{\mathrm{op}}$ given by
$$
D(\tau)=W_{[m]\setminus\tau},\qquad W_J=\bigvee_{i\in J} A_i,
$$
where morphisms for shrinking faces are literal wedge inclusions. (This is dual to the polyhedral product setting, where Grbić–Theriault [6], Iriye–Kishimoto [7], and Panov–Theriault [8] obtained desuspended wedge/co-H decompositions of $(\underline{CX},\underline{X})^K$ for shifted and chordal flag complexes; those results live on the homotopy-colimit / product side and do not yield an unlooped map into the opposite-face homotopy limit $P_K$.)

For each subset $J\subseteq[m]$ of size $|J|\ge 2$, introduce $|J|-1$ letters carrying label $J$. In a Hall word $b$ on this alphabet, let $l_i(b)$ count occurrences of letters whose label contains $i$, let $I_b=\{i\in[m]:l_i(b)>0\}$ be its support, and let $w_b=\sum_{i\in I_b} l_i(b)$ be its weight. Put
$$
Z_b=\Sigma\bigwedge_{i\in I_b}(\Omega A_i)^{\wedge l_i(b)},
$$
and write $K_I$ for the full subcomplex of $K$ on $I$.

**Theorem 1.** *If $K$ is shifted, or is a flag complex with chordal $1$-skeleton, then in the pointed derived homotopy category there is a weak homotopy equivalence (hence a homotopy equivalence between CW approximations)*
$$
P_K\;\simeq\;\prod_{b:\ I_b\notin K} \operatorname{Map}_*(\Sigma|K_{I_b}|,Z_b)\;\simeq\;\prod_{b:\ I_b\notin K}^{\prime} \operatorname{Map}_*(\Sigma|K_{I_b}|,Z_b).
$$
*Here $\Sigma|K_I|$ denotes the unreduced suspension of the nonempty unbased space $|K_I|$ with one cone tip as basepoint (equivalently, collapsing a meridian over a chosen vertex gives the based reduced model), and $\prod'$ denotes the finite-support weak product modelled as the filtered homotopy colimit of finite subproducts.*

**Remark on weak vs. Cartesian products.** Both $\prod'$ and the naive Cartesian product $\prod$ have the same homotopy groups in every degree: since each $\Omega A_i$ is connected, $Z_b$ is at least $w_b$-connected; in the constructions below every sphere dimension satisfies $d_{ba}<|I_b|\le m$, so $\operatorname{Map}_*(S^{d_{ba}},Z_b)\simeq \Omega^{d_{ba}} Z_b$ is at least $(w_b-d_{ba})$-connected (in particular simply connected), and only finitely many Hall words have bounded weight. Hence for each $n\ge 0$, $\pi_n(\prod')=\operatorname{colim}_F \pi_n(\prod_F)=\prod \pi_n$ agrees with $\pi_n(\prod)$, making $\prod'\hookrightarrow \prod$ a weak homotopy equivalence. Note, however, that this weak equivalence cannot in general be strengthened to a point-set homotopy equivalence with the naive Cartesian product: for three isolated vertices with $A_i=\mathbb{C}P^\infty$, basic words on the two letters labelled $\{1,2\}$ and $\{1,3\}$ yield infinitely many non-contractible factors $\Omega S^{w_b+1}\times\Omega S^{w_b+1}$ with support $I_b=\{1,2,3\}$; every basepoint neighborhood in the naive product contains a full tail coordinate and hence cannot be nullhomotopic in the product, obstructing CW homotopy domination. Accordingly, Whitehead's theorem is applied to CW approximations of the weak product and $P_K$.

We record the wedge splitting needed on loops. There exist maps $h_b:Z_b\to W_{I_b}$ such that the singleton inclusions and the maps $\Omega h_b$, followed by inclusion into $\Omega W_J$ and ordered loop multiplication, yield a weak equivalence
$$
\prod_{i\in J}\Omega A_i\;\times\;\prod_{I_b\subseteq J}^{\prime}\Omega Z_b\;\longrightarrow\;\Omega W_J. \tag{1}
$$
Explicitly, in Porter's natural description [2, Theorem 1; 1, Theorem 3.1] of $\operatorname{hofib}(W_J\to\prod_{i\in J} A_i)$, pick the suspension summand maps labelled by $(H,j)$ once at $J=H$, compose with the fibre inclusion into $W_H$, and form the iterated generalized Whitehead product (adjoint to the Samelson product) prescribed by the Hall bracket $b$ at $J=I_b$, fixing one Hall order on all letters and restricting it to subalphabets. Including $h_b$ into $W_J$ for $J\supseteq I_b$ represents the corresponding summand by naturality of Porter's splitting, and Milnor's theorem [3, Theorem 4] together with the loop-space section of $W_J\to\prod_{i\in J} A_i$ yields (1) [1, Theorems 3.1, 3.3, 3.5]. Because each $h_b$ is chosen once on its minimal support $I_b$ and inactive coordinates map to the unit (working in a functorial strict-unit loop-group model, or Moore loops with the zero-length loop as unit), the maps (1) commute strictly with all face inclusions $W_{J_1}\hookrightarrow W_{J_2}$.

## 2. Parameter space, finite-support assembly, and loop comparison

Define the finite cubical cone
$$
T=C(K)=\{x\in[0,1]^m:\operatorname{supp}(x)\in K\},\qquad T_i=\{x\in T:x_i=1\},\qquad U_I=\bigcup_{i\in I}T_i.
$$
By the Bousfield–Kan end model [5], $P_K$ is modelled by maps $g:T\to W_{[m]}$ satisfying
$$
g(x)\in W_{[m]\setminus\{i:x_i=1\}}, \tag{2}
$$
with basepoint the constant map. Indeed, triangulating each cube by coordinate order identifies $T_\tau=\bigcap_{i\in\tau}T_i$ with the nerve of the overcategory $(\operatorname{cat}(K)^{\mathrm{op}}\downarrow\tau)$ (with $T_\varnothing=T$), and since all transition maps in $D$ are wedge inclusions, a natural transformation from these nerves to $D$ is uniquely specified by its empty-face component $g:T\to W_{[m]}$ subject to (2).

Put $Q_I=T/U_I$. Linearly scaling all coordinates outside $I$ to zero deformation retracts $(T,U_I)$ onto $(C(K_I),\{\max_{i\in I}x_i=1\})$, which is the cone on $|K_I|$ modulo its base, giving $Q_I\simeq\Sigma|K_I|$ (and $Q_{\{i\}}\simeq *$). Mapping the diagram with value $Z_b$ on faces disjoint from $I_b$ and $*$ otherwise into $D$ via $h_b$ induces on homotopy limits an individual map $j_b:\operatorname{Map}_*(Q_{I_b},Z_b)\to P_K$.

Applying (1) objectwise to $D$ and passing to homotopy limits gives the loop-space comparison zigzag (which matches [1, Theorem 4.5, p. 1796] for the same compatible Porter–Hall choices):
$$
E:\;\prod_{I_b\notin K}^{\prime}\Omega\operatorname{Map}_*(Q_{I_b},Z_b)\;\xrightarrow{\ \sim\ }\;\prod_{I_b\notin K}\Omega\operatorname{Map}_*(Q_{I_b},Z_b)\;\xleftarrow{\ \sim\ }\;\operatorname{holim}_{\tau}\Big(\prod_{i\notin\tau}\Omega A_i\times\prod_{I_b\cap\tau=\varnothing}^{\prime}\Omega Z_b\Big)\;\xrightarrow{\ \sim\ }\;\Omega P_K.
$$
On each single $b$-axis, $E$ is $\Omega j_b$, while singleton factors are contractible because $Q_{\{i\}}\simeq *$. (No claim is made of strict naturality across unrelated Hall orderings, arbitrary simplicial maps, or independent geometric pinch choices.)

Now suppose that for every $b$ with $I_b\notin K$ we have a based pinch equivalence
$$
q_b:\;Q_{I_b}\;\longrightarrow\;\bigvee_{a} S^{d_{ba}},\qquad 1\le d_{ba}<|I_b|, \tag{3}
$$
and write $r_{ba}:T\to Q_{I_b}\xrightarrow{q_b}\bigvee_a S^{d_{ba}}\to S^{d_{ba}}$ for the composite projection onto the $a$-th sphere. Assume that the open active regions $r_{ba}^{-1}(S^{d_{ba}}\setminus\{*\})\subseteq T$ are pairwise disjoint across all distinct pairs $(b,a)$. For any finite index subset $F$ of pairs $(b,a)$, the joint map $r_F:T\to\prod_{(b,a)\in F} S^{d_{ba}}$ lands inside the finite wedge $\bigvee_{(b,a)\in F} S^{d_{ba}}$, so evaluating a tuple $(\alpha_{ba})_{(b,a)\in F}\in \prod_{(b,a)\in F}\Omega^{d_{ba}} Z_b$ on the unique active sphere (if any) and applying $h_b$ defines a continuous map $\Phi_F:\prod_{(b,a)\in F}\Omega^{d_{ba}} Z_b\to P_K$ obeying (2) (since $r_{ba}(U_{I_b})=\{*\}$). Adding a constant coordinate leaves $\Phi_F$ unchanged, so passing to the filtered homotopy colimit over finite $F$ yields
$$
\Phi:\;\prod_{b,a}^{\prime}\Omega^{d_{ba}} Z_b\;\longrightarrow\;P_K. \tag{4}
$$

**Pointwise loop comparison.** Write $M_{ba}=\operatorname{Map}_*(S^{d_{ba}},Z_b)\simeq \Omega^{d_{ba}} Z_b$. On each finite subproduct $F$, consider the diagram comparing $\Omega\Phi_F$ with $E\circ\prod_{(b,a)\in F}\Omega q_b^*$ from $\prod_{(b,a)\in F}\Omega M_{ba}$ to $\Omega P_K$. Identifying $\eta_{ba}\in\Omega M_{ba}$ with its adjoint $S^{d_{ba}}\to\Omega Z_b$, the composite $E\circ\prod_F\Omega q_b^*$ evaluated at $x\in T$ takes the ordered loop product (in the order of (1)) of the factors $(\Omega h_b)(\eta_{ba}(r_{ba}(x)))$, with singleton factors at the unit. Because **at most one** $(b,a)\in F$ satisfies $r_{ba}(x)\ne *$, every other factor in that ordered loop product is the constant basepoint loop, so the pointwise value at $x$ equals $(\Omega\Phi_F)((\eta_{ba}))(x)$ identically in a functorial strict-unit loop-group model (and up to canonical unit reparametrization in ordinary loop concatenation). Passing to the filtered homotopy colimit over finite $F$, and using the weak-to-full product equivalence on $\pi_n$ ($n\ge 0$) explained in Section 1, we conclude that $\Omega\Phi$ is a weak equivalence realizing the splitting of [1, Theorem 4.5]. In particular $\Phi$ induces an isomorphism on $\pi_n$ for all $n\ge 1$ (including $\pi_1 P_K=\pi_0\Omega P_K=0$, since $d_{ba}<|I_b|\le w_b$ makes each $\Omega^{d_{ba}} Z_b$ simply connected). Path-connectivity $\pi_0 P_K=*$ is proved independently in Section 5.

## 3. Shifted complexes

Order $[m]$ so that replacing a vertex of any face by a smaller absent vertex preserves faces. Fix a nonempty support $I\subseteq[m]$ and let $p=\min I$. The faces of $K_I$ outside the closed star $\operatorname{st}_{K_I}(p)$ are precisely the *critical faces*
$$
\sigma\subseteq I,\qquad \sigma\in K,\qquad p\notin\sigma,\qquad \sigma\cup\{p\}\notin K. \tag{5}
$$
Every such $\sigma$ is nonempty and maximal in $K_I$ (adding any $t\in I\setminus\sigma$ would force $t>p$, so replacing $t$ by $p$ would contradict $\sigma\cup\{p\}\notin K$), and every proper face of $\sigma$ lies in $\operatorname{st}_{K_I}(p)$ (replacing any vertex of $\sigma$ by $p$ yields a face).

In $C(K_I)$ modulo its outer boundary $\{\max_{i\in I}x_i=1\}$, the cubical cone on $\operatorname{st}_{K_I}(p)$ modulo its own outer boundary is a contractible subcomplex (the suspension of the cone on $p$). Since this inclusion is a cofibration, collapsing it is a homotopy equivalence. Each remaining critical face $\sigma$ contributes a single sphere $[0,1]^\sigma/\partial[0,1]^\sigma\cong S^{|\sigma|}$ of dimension $d_{b\sigma}=|\sigma|<|I|$ (lower faces lie in the collapsed star; upper faces lie in the outer boundary), and distinct critical cubes meet only on their boundaries. Pulling back along coordinate projection $T\to C(K_I)$, we may pinch each critical sphere to any open rectangular box $L_{b\sigma}^\sigma\subset(0,1)^\sigma$ with orientation-preserving degree $+1$: whenever all coordinates in $\sigma$ are positive, maximality of $\sigma$ in $K_I$ forces all coordinates in $I\setminus\sigma$ to vanish, so membership in the active box depends solely on coordinates in $\sigma$.

Choose pairwise disjoint open intervals $L_{b\sigma}\subset(0,1)$ (for instance, $L_j=(2^{-2j},2^{-2j+1})$ indexed over the countable set of pairs $(b,\sigma)$ satisfying (5) with $I=I_b$). Two boxes $L_{b\sigma}^\sigma$ and $L_{c\tau}^\tau$ pulled back to $T$ are disjoint: if $\sigma\cap\tau\ne\varnothing$, their intervals in any shared coordinate are disjoint; if $\sigma\cap\tau=\varnothing$, then $\sigma\cup\tau\notin K$, for otherwise letting $p=\min I_b$ and $q=\min I_c$, no $t\in\tau$ can satisfy $t=p$ or $t>p$ (by (5) and shiftedness), yielding $\max\tau<p<\min\sigma$, while symmetry gives $\max\sigma<q<\min\tau$, a contradiction. Thus no point of $T=C(K)$ can have all coordinates in $\sigma\cup\tau$ simultaneously positive. This verifies (3) and the disjointness hypothesis of (4) in the shifted case.

## 4. Clique complexes of chordal graphs

Let $K$ be the clique complex of a chordal graph on $[m]$. Choose a clique tree $\mathcal{T}$ whose vertices are the maximal cliques of $K$, with each tree edge labelled by the intersection of its endpoint cliques, so that for every vertex $i\in[m]$ the cliques containing $i$ form a nonempty closed subtree $\mathcal{T}_i$ [4] (for disconnected graphs, join component clique trees by edges with empty label).

The incidence poset of $\mathcal{T}$ (arrows from clique nodes to adjacent edges) maps to $\operatorname{cat}(K)^{\mathrm{op}}$ by taking labels. For every face $\tau\in K$ (including $\tau=\varnothing$), the undercategory of objects whose label contains $\tau$ has nerve the barycentric subdivision of the nonempty subtree of cliques containing $\tau$ (using the flag property and running-intersection property). Hence this functor is homotopy initial for homotopy limits, and $P_K$ is modelled by maps $g:\mathcal{T}\to W_{[m]}$ satisfying $g(x)\in W_{[m]\setminus\{i:x\in\mathcal{T}_i\}}$ (each node maps into its complementary wedge and each edge gives a path in its complementary separator wedge).

For any nonempty $I\subseteq[m]$, the union $U_I=\bigcup_{i\in I}\mathcal{T}_i$ is a nonempty subforest whose pairwise intersections are subtrees with nerve $K_I$, so $U_I\simeq|K_I|$. Collapsing all components of $U_I$ to a single basepoint gives a connected graph $Q_I=\mathcal{T}/U_I\simeq\Sigma|K_I|$ with first Betti number $c_I-1$, where $c_I=|\pi_0(U_I)|$. Collapsing a spanning tree of $Q_I$ (containing the basepoint) yields a pinch equivalence $q_b:Q_{I_b}\to\bigvee^{c_{I_b}-1} S^1$ supported on the interiors of the $c_{I_b}-1$ remaining non-tree edges of $\mathcal{T}$, none of which lie in $U_{I_b}$. Assigning pairwise disjoint open subintervals inside each geometric edge of $\mathcal{T}$ to the countably many Hall factors $(b,a)$ that use that edge realizes (3) with $d_{ba}=1<|I_b|$ and pairwise disjoint active regions on $\mathcal{T}$, proving (4) in the chordal flag case.

## 5. Path-connectivity via cellular obstructions and conclusion

Because the loop comparison of Section 2 only controls the basepoint component (giving $\pi_1 P_K=0$ and $\pi_n(\Phi)$ bijective for $n\ge 1$), we prove $\pi_0 P_K=*$ directly using the finite cubical parameter complex $T=C(K)$ of Section 2 in both cases. Given any section $g:T\to W_{[m]}$ satisfying (2), we construct a homotopy relative to (2) from $g$ to the constant map by induction over the skeleta of $T$. On each open cell $e$ of $T$, let $\tau(e)=\{i:x_i=1\text{ on }e\}$, so the permitted target is $W_e=W_{[m]\setminus\tau(e)}$; every face $e'\subseteq\partial e$ satisfies $W_{e'}\hookrightarrow W_e$, and every $W_e$ is simply connected. Thus extensions exist on the $0$-skeleton (choosing paths) and $1$-skeleton (filling loops).

Assume the homotopy has been defined on the $(s-1)$-skeleton ($s\ge 2$). For each oriented $s$-cell $e$, the already-defined boundary of the prism $e\times[0,1]$ defines a cellular obstruction element $o(e)\in\pi_s(W_e)$ (independent of basepaths by simple connectivity). For every $(s+1)$-cell $E$, excavating the interiors of the boundary prisms of its $s$-faces inside $\partial(E\times[0,1])$ (while the two end disks $E\times\{0,1\}$ are already mapped by $g$ and $*$) shows that the signed sum of the images of $o(e)$ under $\pi_s(W_e)\to\pi_s(W_E)$ vanishes in the abelian group $\pi_s(W_E)$; hence $o$ is a cocycle in the cellular cochain complex $C^*(T;\pi_s(W_\bullet))$. Modifying the homotopy on an $(s-1)$-cell $f$ by inserting a sphere $\alpha\in\pi_s(W_f)$ in the interior of $f\times[0,1]$ alters $o$ precisely by the cellular coboundary $\delta(\alpha)$. Therefore it suffices that $H^s(T;\pi_s(W_\bullet))=0$ for all $s\ge 2$.

By the natural splitting (1) on $\pi_{s-1}\Omega W_e\cong\pi_s W_e$, the cellular coefficient system $\pi_s(W_\bullet)$ decomposes as a finite direct sum (at each fixed $s$, by connectivity) of singleton summands supported off $T_i$ with coefficients $\pi_s(A_i)$ and Hall summands supported off $U_{I_b}$ with coefficients $\pi_s(Z_b)$, whose restriction maps between active cells are identities and vanish into inactive cells. Hence
$$
H^s(T;\pi_s(W_\bullet))\;\cong\;\bigoplus_{i=1}^m \widetilde{H}^s(Q_{\{i\}};\pi_s(A_i))\;\oplus\;\bigoplus_{I_b\notin K} \widetilde{H}^s(Q_{I_b};\pi_s(Z_b)).
$$
Each singleton quotient $Q_{\{i\}}$ is contractible. For every Hall word $b$, we have $w_b\ge |I_b|$ and $Z_b$ is at least $w_b$-connected: if $s\le |I_b|$, then $\pi_s(Z_b)=0$; if $s>|I_b|$, then even though the unreduced cubical quotient $Q_{I_b}=T/U_{I_b}$ can have higher-dimensional cells, its homotopy equivalence $Q_{I_b}\simeq\Sigma|K_{I_b}|$ to a CW-complex of dimension at most $|I_b|$ forces $\widetilde{H}^s(Q_{I_b};\pi_s(Z_b))=0$. Every obstruction class therefore vanishes, and because $T$ is finite-dimensional, the induction terminates, proving $\pi_0 P_K=*$.

Combining path-connectivity of both sides with the weak equivalence on $\Omega\Phi$ from Section 2 shows that $\Phi$ is a weak homotopy equivalence (hence a homotopy equivalence on CW approximations by Whitehead's theorem), and composing with the weak equivalence $\prod'\xrightarrow{\sim}\prod$ established in Section 1 completes the proof of Theorem 1. $\square$

## References

1. S. Amelotte, W. Hornslien, and L. Stanton, *Polyhedral coproducts*, Algebraic & Geometric Topology **26**(5) (2026), 1781–1800, DOI: `10.2140/agt.2026.26.1781` (Theorem 4.5, p. 1796; Conjecture 4.8, p. 1797).
2. G. J. Porter, *The homotopy groups of wedges of suspensions*, American Journal of Mathematics **88** (1966), 655–663.
3. J. Milnor, *On the construction $F[K]$*, in J. F. Adams, *Algebraic Topology: A Student's Guide*, London Mathematical Society Lecture Note Series **4**, Cambridge University Press (1972), 118–136.
4. F. Gavril, *The intersection graphs of subtrees in trees are exactly the chordal graphs*, Journal of Combinatorial Theory, Series B **16** (1974), 47–56.
5. A. K. Bousfield and D. M. Kan, *Homotopy Limits, Completions and Localizations*, Lecture Notes in Mathematics **304**, Springer (1972).
6. J. Grbić and S. Theriault, *The homotopy type of the polyhedral product for shifted complexes*, Advances in Mathematics **245** (2013), 690–715.
7. K. Iriye and D. Kishimoto, *Decompositions of polyhedral products for shifted complexes*, Advances in Mathematics **245** (2013), 716–736.
8. T. Panov and S. Theriault, *The homotopy theory of polyhedral products associated with flag complexes*, Compositio Mathematica **155**(1) (2019), 206–228.

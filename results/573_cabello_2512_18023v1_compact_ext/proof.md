# What adjunction forgets about compact extensions of Banach spaces

## Abstract

For the first derived functor of the compact-operator ideal, the adjoint transformation from $E(X,Y)$ to $E(Y^*,X^*)$ need be neither one-to-one nor onto. Under a natural transposition isomorphism it is simply change of coefficients along $Y \hookrightarrow Y^{**}$. Its kernel is a compact lifting obstruction, and its image has a compact extension criterion. For a separable space $W$ and a suitable $c_0$-sum $Y$ of finite-dimensional spaces, every failure to approximate a compact map into $W$ by finite-rank maps gives a kernel element, with exact compact lifting distance equal to the distance to $\mathcal{A}(B,W)$. On the other hand, surjectivity already fails for $X = \ell_2, Y = \ell_1$ (where the map is injective). The two failures can coexist for the same separable pair. All quotients of operator spaces used to define derived functors are algebraic, not Hausdorffized.

## The coefficient test

Write $\mathcal{K}(A,B)$ for compact linear operators and $\mathcal{A}(A,B)$ for the norm closure of the finite-rank operators. Scalars may be real or complex; duals consist of linear functionals. Let $J : Y \to Y^{**}$ denote canonical evaluation and $q : Y^{**} \to Q = Y^{**}/JY$ the norm quotient. Choose a quotient $p : P = \ell_1(\Gamma) \to X$, write $i : H \hookrightarrow P$ for its kernel, and use the presentation
$$
E(X,Y) = \mathcal{K}(H,Y) / \{U i : U \in \mathcal{K}(P,Y)\}.
$$
Such a quotient always exists, for instance using the unit sphere as generators. By the projective and injective presentations of the derived functor [1, Sections 3.1–3.3, Proposition 3.1], this is the first compact $\operatorname{Ext}$, and $E(Y^*, X^*)$ is computed by $\mathcal{K}(Y^*, H^*) / i^* \mathcal{K}(Y^*, P^*)$, since $P^* = \ell_\infty(\Gamma)$ is injective. In these coordinates the map in Problem 4 of [1, Section 5.2] is $D : [t] \mapsto [t^*]$.

**Theorem.** There is a natural identification $E(Y^*, X^*) \cong E(X, Y^{**})$ taking $D$ to $J_*$. In particular:
$$
\ker D \cong \mathcal{K}(X, Q) / q\,\mathcal{K}(X, Y^{**}), \qquad \operatorname{im} D = \ker\{q_* : E(X, Y^{**}) \to E(X, Q)\}.
$$
Thus a target class represented after transposition by $v : H \to Y^{**}$ is attained precisely when $q v$ extends compactly over $P$. The cokernel identifies with $\operatorname{im} q_*$, not necessarily all of $E(X, Q)$.

Once $D$ is identified with $J_*$, the displayed kernel and image descriptions are direct specializations of the covariant long exact sequence of [1, Section 3.5, Proposition 3.2] applied to $0 \to Y \xrightarrow{J} Y^{**} \xrightarrow{q} Q \to 0$ (and the $\ell_1(\Gamma)$ compact-lifting fact below is contained in [1, Proposition 2.1]). For completeness we include the short direct proof below.

**Proof.** Transpose $a : B \to Y^{**}$ to the operator $\mathsf{T} a : Y^* \to B^*$ determined by $(\mathsf{T} a)(y^*)(b) = a(b)(y^*)$. Its inverse transposes the same bilinear pairing back. Both maps are isometric: transposition is the adjoint restricted to the appropriate canonical predual embedding. Each direction preserves compactness by Schauder's theorem. Transposition carries restriction along $i$ to composition with $i^*$, so it induces the claimed isomorphism of algebraic quotients. For $a = J t$ the transpose is exactly $t^*$. Naturality follows by composing the pairings with the two maps in the variables, or by using a bounded lift of the source map between presentations. There is no claim here that every compact $Y^* \to H^*$ is itself preadjointable for the originally specified preduals.

We record the elementary lifting fact used below (cf. [1, Proposition 2.1]). A compact map $V : \ell_1(\Gamma) \to B$ has a compact lift through every quotient $A \to B$. Indeed the columns $V e_\gamma$ lie in a compact set $C$. Choose finite $2^{-k}$-nets in $C$, and for each column choose at every level a nearest net point. Lift each possible first net point and each successive difference through the quotient with norm at most a fixed constant $M$ times its norm (by the open mapping theorem). The successive differences have norm at most $3 \cdot 2^{-k}$ from level $k-1$ to level $k$. For each column its lifted series converges, and the set of all sums is totally bounded by finite truncation and the uniform tail estimate. The lifted columns define a bounded map on $\ell_1(\Gamma)$; its unit-ball image lies in the closed absolutely convex hull of a compact set, which is compact (approximate by the hull of a finite net). This proves the fact.

Given $b \in \mathcal{K}(X, Q)$, lift $b p$ compactly to $U : P \to Y^{**}$. Then $U i$ takes values in $J Y$, so $t = J^{-1} U i$ is compact. Its class is independent of the compact lift, since the difference of two lifts factors through $J Y$ on all of $P$; hence the assignment is linear. It vanishes exactly when $b$ has a compact lift on $X$: if $t = V i$ for compact $V : P \to Y$, then $U - J V$ descends to the required compact operator on $X$; conversely compose a compact lift with $p$. Descent preserves compactness because a quotient maps a bounded ball onto a neighborhood of zero. Every member of $\ker J_*$ is obtained this way, by choosing a compact extension $U$ of $J t$ and descending $q U$. Finally $q_* J_* = 0$; if $q v$ extends compactly to $P$, lift that extension compactly to $P \to Y^{**}$ and subtract its restriction from $v$, leaving a map into $J Y$. This proves the theorem. $\square$

For reflexive $Y$, $D$ is an isomorphism for **every** $X$. The same holds when $Y$ is quasi-reflexive: the finite-dimensional quotient splits off and its compact $\operatorname{Ext}$ vanishes by finite-dimensional Hahn–Banach extension. For ordinary twisted sums, the corresponding predual phenomenon is already in [5, Theorem 4 and Proposition 3]. For $Y$ complemented in its bidual the map is split injective and its cokernel is isomorphic to $E(X, Q)$, by the finite direct-sum decomposition. Complementation alone does not imply surjectivity.

## A kernel containing the obstruction to finite-rank approximation

Let $W$ be any separable Banach space and choose increasing finite-dimensional subspaces $F_n \subset W$ with dense union. Set
$$
Y = \Bigl(\bigoplus_n F_n\Bigr)_{c_0}, \qquad Y^{**} = \Bigl(\bigoplus_n F_n\Bigr)_{\ell_\infty}.
$$
These identifications, with $J$ the ordinary inclusion, follow by taking the $\ell_1$-sum of $F_n^*$ in the first dual and using finite-dimensional reflexivity in the second. In particular $Y$ has the metric approximation property, by contractive initial-coordinate truncations.

The convergent-coordinate quotient used below goes back to Lusky [6, Section 3] (see also Chávez-Domínguez [7, Equation (1.1) and Theorem 5.7] for bounded/BAP lifting perspectives); here it sits inside the bidual quotient $Q = Y^{**}/JY$ and is tested quantitatively against individual compact operators. There is a linear isometry $h : W \to Q$: take any sequence $w_n \in F_n$ converging in norm to $w$ and assign the class of $(w_n)$. Different choices differ by a null sequence, and the quotient norm of a bounded sequence modulo $c_0$ is the limsup of its coordinate norms. Let $B$ be any Banach space. Then for every $T \in \mathcal{K}(B, W)$,
$$
h T \text{ has a compact lift to } Y^{**} \quad \Longleftrightarrow \quad T \in \mathcal{A}(B, W).
$$
More precisely,
$$
\inf_{S \in \mathcal{K}(B, Y^{**})} \|h T - q S\| = \operatorname{dist}\bigl(T, \mathcal{A}(B, W)\bigr).
$$

To see the forward implication and the lower distance bound, put $S_n = \pi_n S$, regarded as taking values in $W$ (each $S_n$ has finite rank). The set of pairs $(T x, S x)$, for $\|x\| \le 1$, has compact closure $C$ in $W \times Y^{**}$. On $C$ the functions $f_n(w, z) = \|w - z_n\|$ are uniformly $1$-Lipschitz. For such a family on a compact metric space, $\sup_C \limsup_n f_n = \limsup_n \sup_C f_n$: select near-maximizing points along a subsequence attaining the right-hand limsup and extract a convergent subsequence. The limsup function is itself Lipschitz, so the supremum over the dense set of pairs is the same. Using the quotient norm and any convergent representative of $h T x$ gives
$$
\|h T - q S\| = \limsup_n \|T - S_n\| \ge \operatorname{dist}\bigl(T, \mathcal{A}(B, W)\bigr).
$$
This argument uses **compactness of the lift**, not just boundedness (for $B = c_0, W = F_n = \mathbb{K}, T = 0$, the bounded inclusion $S : c_0 \hookrightarrow \ell_\infty$ satisfies $q S = 0$ while $\|\pi_n S\| = 1$ for all $n$).

Conversely, for $T \in \mathcal{A}(B, W)$ choose finite-rank approximations and perturb their finitely many range vectors into $\bigcup_n F_n$. By increasing the indices at which each new approximation enters, this yields $T_n : B \to F_n$ with $\|T_n - T\| \to 0$ (the first finitely many coordinates may be zero). The map $S x = (T_n x)$ is compact: in $\ell_\infty(W)$ it is the sum of the constant-sequence map induced by the compact $T$ and a norm limit of finite-coordinate compact maps, and its actual range lies in the closed subspace $Y^{**} \subset \ell_\infty(W)$. This proves the converse. Applying the same argument to approximants of an arbitrary $T \in \mathcal{K}(B, W)$, and using that $h$ is isometric, proves the upper distance bound. In conjunction with the theorem this embeds the entire algebraic quotient $\mathcal{K}(B, W)/\mathcal{A}(B, W)$ into $\ker D_{B, Y}$. The distance statement refers to the lifting quotient seminorm, not to the possibly different quotient seminorm on derived $\operatorname{Ext}$.

For concreteness we record the passage from a space without the approximation property to a non-approximable compact operator. The only deep existence input is the classical separable counterexample to the approximation property [2, 3]. One can use either scalar field: from a real example pass to its complexification if needed, since complex finite-rank approximation there would restrict and project by real part to real finite-rank approximation on the original space. Fix such a $W$, a compact $L \subset W$, and $\eta > 0$ with $\sup_{w \in L} \|R w - w\| \ge \eta$ for every finite-rank $R : W \to W$. Choose finite $2^{-3m}$-nets $N_m \subset L$ for $m \ge 1$, and choices $a_m(w) \in N_m$ approximating $w$. List the vectors of $N_1$, followed in successive finite blocks by all $2^m(a_m(w) - a_{m-1}(w))$, $w \in L, m \ge 2$. Their norms tend to zero (bounded by $9 \cdot 2^{-2m}$ after the first block). Write $A : \ell_1 \to W$ for the map with these columns, padding with zeros if needed; it is compact by norm approximation by finite column truncations. On $B = \ell_1 / \ker A$ it induces a compact injection $T : B \to W$.

Each $w \in L$ has a preimage $b(w)$ given by the telescoping series with leading coefficient $1$ and successive coefficients $2^{-m}$. These preimages form a relatively compact set in $B$: their finite partial sums range over finite sets, and the tails are uniformly small in quotient norm. Its closure $L'$ is compact and maps onto $L$. The restrictions of $T^* W^*$ approximate every $B^*$-functional uniformly on $L'$: otherwise separating them in $C(L')$ and representing the separating functional by a finite scalar measure $\mu$ gives a Bochner integral $b = \int_{L'} z \, d\mu(z) \in B$ with $T b = 0$ but some $b^*(b) \neq 0$, contrary to injectivity of $T$. Approximating the coefficient functionals of a finite-rank $V : B \to W$ in this way shows that $V|_{L'}$ can be uniformly approximated by $R T|_{L'}$ with $R : W \to W$ finite rank. If $T$ were approximable, approximating $T|_{L'}$ first by $V|_{L'}$ and then by $R T|_{L'}$ with total error less than $\eta$ contradicts the choice of $L$. Thus we obtain a nonzero element of $\ker D_{B, Y}$ for separable $B, Y$ even though $Y$ has the metric approximation property (and without requiring any implication from failure of bounded approximation to non-approximable self-maps).

We note the precise historical lineage: the proof of [4, Proposition 1] already constructs a non-compactly-liftable compact operator into a canonical bidual quotient $0 \to V \to V^{**} \to Z \to 0$ (of James–Lindenstrauss type, with $V^{**}$ having a basis), so once $D$ is identified with $J_*$ and combined with [1, Proposition 3.2], qualitative failure of injectivity follows quickly from that earlier construction. The Lusky $c_0$-sum construction here strengthens this qualitative obstruction into the exact quantitative distance equality $\inf_{S \in \mathcal{K}(B, Y^{**})} \|h T - q S\| = \operatorname{dist}(T, \mathcal{A}(B, W))$ and embeds all of $\mathcal{K}(B, W)/\mathcal{A}(B, W)$ into $\ker D_{B, Y}$ with $Y$ having MAP.

## A missing target class on classical spaces

Put $Y = \ell_1$. We construct bounded maps $s : \ell_1 \to Y^{**} = (\ell_\infty)^*$ and $r : Y^{**} \to \ell_1$ such that $r s = 1$ and $r J = 0$. Partition $\mathbb{N}$ into disjoint infinite subsets $A_n$. On each $\ell_\infty(A_n)$ choose a norm-one Hahn–Banach extension $\lambda_n$ of the limit functional on convergent sequences; it vanishes on $c_0(A_n)$. Define
$$
s(a)(x) = \sum_n a_n \lambda_n(x|_{A_n}), \qquad (r \mu)_n = \mu(1_{A_n}) - \sum_{k \in A_n} \mu(e_k).
$$
Each of the two sequences being subtracted has $\ell_1$-norm at most $\|\mu\|$: for finite disjoint unions of indicator functions attach signs or unimodular complex phases, and repeat for singletons. The inner series therefore converge absolutely. Direct evaluation gives $r s = 1$, while absolute summability of a genuine $\ell_1$ element gives $r J = 0$.

For any $X$ and $0 \neq e \in E(X, \ell_1)$, the class $s_* e \in E(X, Y^{**})$ lies outside $J_* E(X, Y)$, since $r_* s_* e = e$ whereas $r_* J_* = 0$. In fact $E(X, \ell_1)$ is a direct summand of $\operatorname{coker} D_{X, \ell_1}$. Taking $X = \ell_2$ is valid by [1, Corollary 4.8], which shows $E(\ell_2, \ell_1) \neq 0$. Note that since $\ell_1$ is complemented in its bidual, $D_{\ell_2, \ell_1}$ is injective yet fails to be surjective.

There is also an independent explicit presentation that does not rely on [1, Corollary 4.8]. For $m \ge 1$ put $d = m^4$, let $P_m = L_1(\{-1, 1\}^d)$ with uniform probability measure, and let $H_m$ be the span of the $d$ coordinate Rademacher signs $\epsilon_i$. Set $P = (\bigoplus P_m)_1$, $H = (\bigoplus H_m)_1$, and $X = P/H$; then $P$ is isometric to $\ell_1$. Define $u : H \to \ell_1$ blockwise on disjoint output blocks by $u_m(\sum_i a_i \epsilon_i) = m^{-3}(a_i)_{i=1}^d$. For $f = \sum_{i=1}^d a_i \epsilon_i$ with real or complex scalars $a_i$, writing $S = \sum_i |a_i|^2$, $U = \sum_i a_i^2$, and $H_4 = \sum_i |a_i|^4$, direct expansion gives the exact moment identities
$$
\mathbb{E}|f|^2 = S, \qquad \mathbb{E}|f|^4 = 2 S^2 + |U|^2 - 2 H_4 \le 3 S^2
$$
over either field (with $2 S^2 + |U|^2 - 2 H_4 = 3 S^2 - 2 H_4$ for real coefficients, and the constant $3$ sharp as $d \to \infty$). Hölder interpolation $\|f\|_2 \le \|f\|_1^{1/3} \|f\|_4^{2/3}$ yields $\|a\|_2 \le \sqrt{3}\,\mathbb{E}|f|$, so $\|u_m\| \le \sqrt{3} / m$. Thus $u$ is compact by finite-block truncation.

Any linear extension $V : P_m \to \ell_1^d$ of $u_m$ must have norm at least $d m^{-3} = m$. Write $b_\omega = V(2^d 1_{\{\omega\}})$ for $\omega \in \{-1, 1\}^d$, so $\|b_\omega\|_1 \le \|V\|$. Summing the diagonal coordinate equations $\mathbb{E}_\omega \omega_i (b_\omega)_i = m^{-3}$ and taking absolute values yields
$$
d m^{-3} = \Bigl|\mathbb{E}_\omega \sum_{i=1}^d \omega_i (b_\omega)_i\Bigr| \le \mathbb{E}_\omega \|b_\omega\|_1 \le \|V\|
$$
over both $\mathbb{R}$ and $\mathbb{C}$ (and this lower bound is sharp, attained by the explicit extension $b_\omega = m^{-3} \omega$). A bounded extension of $u$ on all of $P$, restricted and projected onto each block, would violate these lower bounds as $m \to \infty$. Thus $[u] \neq 0$ in $E(X, \ell_1)$, producing a second self-contained failure of surjectivity.

Finally, the presentations are additive for finite direct sums in either variable. Taking the direct sums of the source spaces ($B \oplus \ell_2$) and coefficient spaces ($Y_{\mathrm{Lusky}} \oplus \ell_1$) from the two failures decomposes $D$ into its four coordinate-pair transformations without mixing blocks. Hence a single separable pair $(X, Y)$ can fail both injectivity and surjectivity simultaneously. None of these statements confuses the adjoint transformation $D$ with the comparison map $\eta : \operatorname{Ext}^1_{\mathfrak{K}}(X, Y) \to \operatorname{Ext}(X, Y)$.

## References

1. F. Cabello Sánchez, J. M. F. Castillo, A. Salguero-Alarcón, and N. Trejo-Arroyo, *Derived functors associated to the ideal of compact operators in Banach spaces*, Journal of Pure and Applied Algebra **230** (2026), 108342, doi:10.1016/j.jpaa.2026.108342; `arXiv:2512.18023v1` (Sections 2.1, 3.1–3.5, Corollary 4.8, and Section 5.2 Problem 4).
2. P. Enflo, *A counterexample to the approximation problem in Banach spaces*, Acta Mathematica **130** (1973), 309–317.
3. A. M. Davie, *The approximation problem for Banach spaces*, Bulletin of the London Mathematical Society **5** (1973), 261–266.
4. J. M. F. Castillo, R. García, and J. Suárez, *Extension and lifting of operators and polynomials*, Mediterranean Journal of Mathematics **9** (2012), 767–788; `arXiv:1106.5088` (Proposition 1 and Theorem 3).
5. F. Cabello Sánchez and J. M. F. Castillo, *Duality and twisted sums of Banach spaces*, Journal of Functional Analysis **175** (2000), 1–16, doi:10.1006/jfan.2000.3598 (Proposition 3 and Theorem 4).
6. W. Lusky, *A note on Banach spaces containing $c_0$ or $C_\infty$*, Journal of Functional Analysis **62** (1985), 1–7, doi:10.1016/0022-1236(85)90016-3 (Section 3).
7. J. A. Chávez-Domínguez, *An Ando–Choi–Effros lifting theorem respecting subspaces*, Journal of the London Mathematical Society **100** (2019), 914–936, doi:10.1112/jlms.12248 (Equation (1.1) and Theorem 5.7).

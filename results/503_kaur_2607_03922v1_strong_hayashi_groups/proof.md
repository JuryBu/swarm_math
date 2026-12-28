# A Centralizer-Chain and Mark Characterization of Finite Groups with the Hayashi Property on Every Normal Subset

## Abstract

We characterize finite groups in which every nonempty conjugation-closed (normal) subset satisfies the Hayashi property—solving Problem 4.3 of Kaur, Sharma, and Singh (`arXiv:2607.03922v1`) in the structural-recognition sense—by the relative position of the centralizers of the normal closures of cyclic subgroups and the Möbius fixed-point marks on element centralizers. The criterion involves no quantification over subsets, no quandle operations, and no cycle lengths. As consequences, at most three conjugacy classes suffice to witness any failure (and three are sharp in general), a finite nilpotent group has the property if and only if at most one of its Sylow subgroups is nonabelian, a direct product of two nonabelian groups of coprime orders has the property if and only if both factors are anchor-full, and every finite Frobenius group whose kernel has at most one nonabelian Sylow subgroup has the property.

## 1. The Invariant and Structural Characterization

A *normal subset* of a finite group $G$ is a union of conjugacy classes of $G$; no inverse-closure condition is imposed. Call $G$ *strong* if on every nonempty normal subset $C \subseteq G$, every element $x \in C$ acts by conjugation with an orbit of length equal to the order of its induced permutation on $C$. This is Problem 4.3 in [1] (see Definitions 2.4–2.5, Lemma 2.7, Example 2.8, and Problem 4.3 of [1]). Call $G$ *good* if the same condition holds on each individual conjugacy class ([2, Def. 1.1, Cor. 4.4]). Notice that [1] places the actor in the second argument of the conjugation quandle whereas [2] places it in the first; both yield the same conjugation map with opposite argument conventions (and replacing conjugation by its inverse preserves all orbits), so the question is convention-independent.

### Relation to Prior Criteria

For any *fixed* finite conjugation quandle $X$ and fixed actor $x \in X$, Filipi ([2, Prop. 4.3]) established an exact centralizer criterion for the Hayashi property of $R_x$ on $X$ (and treated individual classes in Cor. 4.4, direct-product witnesses in Prop. 5.2, and goodness of finite nilpotent groups in Cor. 5.4). Likewise, Kaur–Sharma–Singh ([1, Lemmas 2.7, 2.9, 3.12, 3.14 and Thm. 3.15]) used anchor-class witnesses under center-containment hypotheses, equality of centralizer cores on $z$-conjugate classes, and Cartesian-product witnesses. However, none of these prior criteria eliminates the universal quantification over all $2^{k(G)} - 1$ nonempty normal subsets of $G$ or characterizes arbitrary unions in products and nilpotent groups. The new contribution here is: (i) the universal two-level kernel-chain and selective Möbius mark equivalence (Theorem 1), (ii) the sharp three-class witness bound (Corollary 2 and the order-$216$ example), (iii) the complete nilpotent classification including the negative direction (Theorem 4), (iv) the necessity direction for coprime nonabelian direct products (Theorem 5), and (v) the Frobenius sufficiency criterion (Proposition 6).

### Setup and Main Theorem

Take a set of representatives of the conjugacy classes of **cyclic subgroups** of $G$, including the trivial subgroup. For each such subgroup $B$, set
$$H_B = C_G(B), \qquad N_B = C_G(\langle B^G \rangle) = \bigcap_{g \in G} g H_B g^{-1},$$
where $\langle B^G \rangle$ denotes the normal closure of $B$ in $G$. For any subgroup $T \le G$ and any $H \le G$, define the ordinary fixed-point mark
$$M(T, H) = \frac{|\{ g \in G : g^{-1} T g \le H \}|}{|H|}.$$
Fix a cyclic representative $A$ and set
$$F = A \cap N_A, \qquad K_B = A \cap N_B.$$
For each cyclic representative $B$, define the integer
$$J_A(B) = \sum_{K_B \le T \le A} \mu(|T : K_B|)\, M(T, H_B),$$
where the subgroups $T$ of the cyclic group $A$ are indexed by divisors of $|A|$ and $\mu$ is the arithmetic Möbius function.

**Theorem 1 (Structural Characterization).** *A finite group $G$ is strong if and only if, for every cyclic representative $A$, the following two conditions hold:*
1. *Every $K_B$ is comparable with $F$ by inclusion, and those $K_B$ properly contained in $F$ form a chain.*
2. *$J_A(A) > 0$, and $J_A(B) > 0$ for every $B$ such that $K_B < F$.*

This provides a finite arithmetic recognition criterion using only subgroup centralizer cores and fixed-point marks: for each $A$, inclusion among subgroups of the cyclic group $A$ is simply divisibility of orders, and no mark test for $B$ with $F \le K_B$ (other than the anchor $B = A$) is required. We do not assert that an ordinary character table alone suffices, nor is this a parametric list of isomorphism types by presentations.

#### Proof

Let $x$ generate $A$. Conjugation on the conjugacy class of a generator $b$ of $B$ is isomorphic as a $G$-set to left multiplication on $G / H_B$. Its kernel restricted to $A$ is $K_B = A \cap \bigcap_{g \in G} g H_B g^{-1}$, and each point stabilizer is $A \cap g H_B g^{-1}$, which always contains $K_B$. The number of points in $G / H_B$ whose stabilizer equals $K_B$ is precisely $J_A(B)$: swapping the finite sums over $T$ and cosets, a point with stabilizer $S$ ($K_B \le S \le A$) contributes
$$\sum_{K_B \le T \le S} \mu(|T : K_B|) = [S = K_B].$$
In particular, $J_A(B)$ is a nonnegative integer, and $J_A(B) > 0$ if and only if the kernel $K_B$—the lower bound for point stabilizers on $G / H_B$—is attained by at least one point. On the anchor class (the class of $x$), the action kernel is $F$.

For a disjoint union of conjugacy classes, the action kernel of $A$ is the intersection of the class kernels. Since $A = \langle x \rangle$ is cyclic, the action of $x$ on the union has a cycle of length equal to its induced permutation order if and only if some point of the union has stabilizer equal to that intersection. Moreover, the class of $x$ (the *anchor*) must lie in the union.

*Necessity.* Assume $G$ is strong. Testing the single anchor class gives $J_A(A) > 0$. If some $K_B$ is incomparable with $F$, the two-class union of the anchor and the $B$-class has action kernel $F \cap K_B$ strictly smaller than both $F$ and $K_B$, so no point on either class can attain stabilizer $F \cap K_B$, contradiction. If $K_B, K_D < F$ are incomparable, adjoining the $B$- and $D$-classes to the anchor gives a three-class union with kernel $K_B \cap K_D$ strictly smaller than all three class kernels, again impossible. Finally, if $K_B < F$, the two-class union of the anchor and the $B$-class has kernel $K_B < F$; no anchor point can have stabilizer $K_B$, so a full-order point must lie on $G / H_B$, giving $J_A(B) > 0$.

*Sufficiency.* Conversely, assume conditions 1 and 2 hold for all cyclic representatives $A$, and consider any normal subset containing the anchor of $x$ (where $\langle x \rangle$ is conjugate to $A$). If no selected class has kernel strictly contained in $F$, then by comparability all selected kernels contain $F$, so the union kernel is $F$ and $J_A(A) > 0$ supplies a full-order point on the anchor. Otherwise, the strictly smaller selected kernels form a nonempty finite chain with a least element $K_B < F$; by comparability, $K_B$ is contained in every selected kernel, so $K_B$ is the union kernel, and $J_A(B) > 0$ supplies a full-order point on the $B$-class. Replacing a generator of $B$ leaves $H_B$ and $G / H_B$ unchanged; conjugating $B$ preserves the $G$-set isomorphism type and fixes $N_B$; conjugating $A$ transports the calculation identically; and every generator of $A$ induces the same cyclic-subgroup action (while nongenerators of $A$ appear as generators of their own cyclic subgroups, including $A = 1$). This completes the proof. $\square$

**Corollary 2 (Sharp Three-Class Witness Bound).** *A finite group is strong if and only if every union of at most three conjugacy classes has the Hayashi property.*

*Proof.* Every failure of conditions 1 or 2 in Theorem 1 produced a one-, two-, or three-class failing normal subset. Sharpness (two classes do not suffice in general) is proved in Section 3 via $D_8 \times \mathrm{UT}_3(\mathbb{F}_3)$ of order $216$. $\square$

**Corollary 3 (Arithmetic Recognition from Orbit Data).** *Fix $x \in G$ and index the conjugacy classes of $G$ by $j$, with $0$ the class of $x$. Let $e_j$ be the order of the permutation induced by $x$ on class $j$, and put $a = e_0$. Then every normal subset containing class $0$ satisfies the Hayashi condition for the actor $x$ if and only if the anchored pair orders $d_j = \mathrm{lcm}(a, e_j)$ form a divisibility chain and each $d_j$ occurs as an actual orbit length of $x$ on class $0$ or class $j$.*

*Proof.* Indeed $d_j$ is the exact order of $x$ on the union of classes $0$ and $j$ (with $j = 0$ testing the anchor alone). Incomparable $d_i, d_j$ produce a three-class union whose order $\mathrm{lcm}(d_i, d_j)$ exceeds both and cannot occur on any of the three constituent classes. Conversely, on a chain, the order on any union is the largest selected $d_j$, which already occurs on class $0$ or class $j$. Note that replacing $e_j$ by the numerical maximum cycle length on class $j$ is invalid without verifying attainment of $e_j$ (as shown by $(D_{24} \times D_{24}) \rtimes C_2$ of order $1152$, where all $54$ actor classes pass the maxima-only proxy while only $51$ pass the genuine Hayashi test). $\square$

## 2. Anchor-Fullness, Quasisimple Groups, and Intermediate LCMs

Write $o_G(x) = |\langle x \rangle : \langle x \rangle \cap Z(G)|$ for the global inner automorphism order of $x$ on $G$. Call $G$ *anchor-full* if every $x \in G$ has an orbit of length $o_G(x)$ on its own conjugacy class. Anchor-fullness clearly implies strongness (every orbit length divides $o_G(x)$). Conversely, if $\langle x \rangle \cap C_G(\langle x^G \rangle) = \langle x \rangle \cap Z(G)$ for every $x \in G$, then strongness, goodness, and anchor-fullness coincide. For any finite quasisimple group $G$, if $x \notin Z(G)$ then the normal closure $N = \langle x^G \rangle$ has nontrivial normal image in the nonabelian simple quotient $G / Z(G)$, so $G = N Z(G)$; hence $G = [G, G] = [N, N] \le N$, giving $N = G$ and $C_G(N) = Z(G)$. In particular, goodness implies strongness for every finite quasisimple (and every finite nonabelian simple) group; we do not assert that every finite simple group is good (compare [4] for single-class counterexamples).

The simultaneous occurrence of cycle lengths $u, v$ on a normal subset does *not* require $\mathrm{lcm}(u, v)$ itself to occur, provided a larger common multiple occurs as the full order. For instance, in $S_7$ take $x = (123)(4567)$ and the union of its own class with the transposition class. On transpositions, $x$ has cycles of lengths $2, 3, 4, 12$ (one of each, no length $6$). On its own class, any conjugate commuting with $x^6 = (46)(57)$ preserves the $3$-block $\{1,2,3\}$ and the $4$-block $\{4,5,6,7\}$; its $4$-cycle lies in the order-$8$ dihedral centralizer of $(46)(57)$ in $S_4$, whose only $4$-cycles are $(4567)$ and $(4765)$, so it commutes with $x$. Thus no $6$-cycle appears anywhere in the union, yet $12$-cycles occur and $x$ passes (while every transposition has order $2$ and passes trivially).

## 3. Structural Families: Nilpotent, Coprime Products, and Frobenius Groups

Any finite group whose elements all have prime-power (or trivial) order modulo $Z(G)$ is strong, since for a fixed actor all orbit sizes are powers of a single prime, so the maximum is the least common multiple. This covers all finite $p$-groups. Moreover, $G \times D$ with $D$ abelian is strong if and only if $G$ is strong: projecting any normal subset of $G \times D$ onto $G$ yields a normal subset containing the projected actor and preserving all orbit lengths, while $G \times \{1\}$ lifts any failing witness in $G$.

**Theorem 4 (Nilpotent Classification).** *A finite nilpotent group $G$ is strong if and only if at most one of its Sylow subgroups is nonabelian, equivalently if and only if $G / Z(G)$ is trivial or a $p$-group.*

*Proof.* Sufficiency follows immediately from the preceding remarks and the Sylow direct-product decomposition. Conversely, suppose $G$ has two nonabelian Sylow subgroups $P, Q$ for distinct primes $p, q$. Since $P / Z(P)$ is a nontrivial $p$-group, its center contains an element $u Z(P)$ of order $p$; choose $v \in Q$ analogously of order $q$ modulo $Z(Q)$. Take $x = (u, v)$ (identity in all other Sylow factors). Every conjugate of $x$ differs from $x$ by a central element, so $x$ fixes its entire anchor class. Choose $s \in P$ not commuting with $u$ and $t \in Q$ not commuting with $v$, and adjoin the classes of $(s, 1)$ and $(1, t)$ to the anchor. On these two classes the orbit lengths of $x$ divide $p$ and $q$ respectively and attain $p$ and $q$ at $(s, 1)$ and $(1, t)$. Hence the three-class union has induced order $pq$, which occurs on none of the three classes. $\square$

*Sharpness of Corollary 2.* If $G$ has nilpotency class at most $2$, every actor fixes its entire anchor class and acts with constant orbit length on each other individual conjugacy class (as conjugates differ by central factors), so every union of at most two classes passes for every actor. Taking $G = D_8 \times \mathrm{UT}_3(\mathbb{F}_3)$ of order $216$ gives nilpotency class $2$ with two nonabelian Sylow subgroups ($p = 2, q = 3$), so every $2$-class union passes while a $3$-class union fails.

**Theorem 5 (Coprime Direct Products).** *Let $G$ and $H$ be finite nonabelian groups of relatively prime orders. Then $G \times H$ is strong if and only if both $G$ and $H$ are anchor-full.*

*Proof.* If both $G$ and $H$ are anchor-full, pairing full-order anchor witnesses for $x \in G$ and $y \in H$ gives an anchor witness in $G \times H$ of length $\mathrm{lcm}(o_G(x), o_H(y)) = o_{G \times H}(x, y)$ (this direction does not require coprimality). Conversely, assume $G \times H$ is strong. Restricting to $G \times \{1\}$ and $\{1\} \times H$ shows $G$ and $H$ are strong. Suppose for contradiction that some $x \in G$ is not anchor-full: its anchor has an attained regular orbit length $a < o_G(x)$. Since the lcm of all class action orders of $x$ is $o_G(x)$, there exists a $G$-class $K$ with action order $k \nmid a$. Strongness of $G$ on the union of the anchor of $x$ and $K$ forces $\mathrm{lcm}(a, k)$ to occur on one of the two classes, so $a \mid k$ properly and $k > a$. Choose a noncentral $y \in H$, with anchor action order $b$.
- If $b > 1$, coprimality gives $\gcd(b, k) = 1$, so the anchor of $(x, y)$ has order $ab$ and $K \times \{1\}$ has order $k$; their union has order $kb > \max(ab, k)$, contradiction.
- If $b = 1$, choose an $H$-class $L$ on which $y$ has action order $l > 1$; coprimality gives $\gcd(k, l) = 1$, and the three-class union of the anchor of $(x, y)$, $K \times \{1\}$, and $\{1\} \times L$ has class orders $a, k, l$ and union order $kl > \max(k, l) \ge a$, contradiction.
By symmetry, $H$ is also anchor-full. $\square$

**Proposition 6 (Frobenius Groups).** *Every finite Frobenius group $G = K \rtimes H$ whose Frobenius kernel $K$ has at most one nonabelian Sylow subgroup is strong (in particular, every finite Frobenius group with abelian kernel is strong).*

*Proof.* By Thompson's theorem [5] (since any prime-order element of the complement $H$ acts by conjugation on $K$ as a fixed-point-free automorphism of prime order), the Frobenius kernel $K$ is nilpotent. Distinct conjugates of $H$ meet trivially, $H$ is self-normalizing, and every element of $G \setminus K$ lies in a unique conjugate of $H$. Hence for any $1 \neq h \in H$ and any nontrivial power $h^m \neq 1$, we have $C_G(h^m) \le H$; choosing a conjugate $h'$ of $h$ in a distinct complement conjugate yields an anchor orbit of full length $|h|$. For any $x \in K$, any normal subset meeting $G \setminus K$ contains an element $z$ in some complement conjugate, whose centralizer meets $K$ trivially, giving a full-order orbit of length $|x|$. On any normal subset contained in $K$, Theorem 4 and the nilpotence of $K$ imply that the inner action of $x$ on $K$ has prime-power (or trivial) order, so the largest orbit length divides all others. Thus $G$ is strong. $\square$

## References

[1] D. Kaur, U. B. Sharma, and P. Singh, *Hayashi property for conjugation quandles over finite Coxeter groups*, [arXiv:2607.03922v1](https://arxiv.org/abs/2607.03922v1), Definitions 2.4–2.5, Lemmas 2.7, 2.9, 3.12, 3.14, Example 2.8, Theorem 3.15, and Problem 4.3.

[2] F. Filipi, *Hayashi property for conjugation quandles*, [arXiv:2503.22377v2](https://arxiv.org/abs/2503.22377v2); *J. Algebra Appl.*, [DOI:10.1142/S0219498828501253](https://doi.org/10.1142/S0219498828501253), Definitions 1.1 & 3.1, Proposition 4.3, Corollary 4.4, Proposition 5.2, and Corollary 5.4.

[3] C. Hayashi, *Canonical forms for operation tables of finite connected quandles*, Comm. Algebra 41 (2013), 3340–3349, [DOI:10.1080/00927872.2012.685532](https://doi.org/10.1080/00927872.2012.685532), Conjecture 1.1.

[4] P. Graham, *Connected quandles that refute Hayashi's conjecture*, Zenodo v2 [DOI:10.5281/zenodo.24027691](https://doi.org/10.5281/zenodo.24027691) (concept [DOI:10.5281/zenodo.23990072](https://doi.org/10.5281/zenodo.23990072)), Theorem 1.1 and Corollary 1.2.

[5] J. G. Thompson, *Finite groups with fixed-point-free automorphisms of prime order*, Proc. Nat. Acad. Sci. USA 45 (1959), 578–581, [DOI:10.1073/pnas.45.4.578](https://doi.org/10.1073/pnas.45.4.578).

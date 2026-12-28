# Three Prime Conjugacy Class Sizes Exclude Exactly Three Composite Sizes

## Abstract

We answer Question 3.7 of Bagnara and Sotomayor (`arXiv:2606.27977v2`) negatively: no finite group (solvable or non-solvable) has precisely three prime conjugacy class sizes and precisely three composite conjugacy class sizes. A missing pair product of distinct prime class sizes yields a nonabelian affine action on a coset of a cyclic normal subgroup. Under the three-prime, three-composite hypothesis, either the class-size set splits multiplicatively as a central-product spectrum, or all elements outside the kernel of the affine quotient share a single composite class size. A Sylow normalizer acting on a conjugacy class of the third prime size rules out the uniform-exterior case.

## 1. Setup, Cited Input, and Two Lemmas

All groups considered are finite. For $x \in G$, write $c(x) = [G : C_G(x)]$, and let $cs(G) = \{ c(x) : x \in G \}$ denote the set of distinct conjugacy class sizes of $G$, partitioned into $\{1\}$, the prime class sizes $cs_p(G)$, and the composite class sizes $cs_c(G)$. Bagnara and Sotomayor ([1, Question 3.7]) asked whether $|cs_p(G)| = 3 = |cs_c(G)|$ is possible; the neighboring case of exactly two composite sizes was classified in [3].

We import one published result: for distinct primes $p, q, r$, the squarefree seven-size configuration
$$cs(G) = \{1, p, q, r, pq, pr, qr\}$$
cannot occur for any finite group $G$ ([1, Proposition 3.8], deduced from Casolo–Tombari [2, Theorem 1.2]). No solubility hypothesis is assumed on $G$; we note transparently that the published route through [2, Theorem 3.4 and Lemma 2.5(i)] relies indirectly on the classification of finite simple groups (via Dolfi–Lucido), whereas all subsequent arguments in Lemmas 1–2 and Section 2 use only elementary finite group theory.

The coprime-class product observation and the left-translation stabilizer of a class in Lemma 1 below follow Camina–Camina ([4, §2]); their Lemma 1 already rules out two missing pair products sharing the *smaller* prime endpoint. What is added here is the full affine-line quotient structure in Lemma 1, the handling of mixed and shared-larger endpoints, the central-product versus uniform-exterior dichotomy, and Lemma 2. For comparison, Isaacs [5] restricts $G/K$ when all classes outside $K \lhd G$ have equal size (forcing $G/K$ cyclic or of prime exponent on nonidentity elements, which $C_q \rtimes C_p$ already satisfies); Lemma 2 instead uses an ambient prime class size of $G$ to force a contradiction.

**Lemma 1 (Absorption and Affine Quotient).** *Let $A, B$ be conjugacy classes of $G$ of distinct prime cardinalities $p < q$. Then $AB$ is a single conjugacy class of size $pq$ or $q$. In the second case there exists a normal subgroup $N \lhd G$ of order $q$ such that*
$$N = \langle A^{-1} A \rangle = \langle B^{-1} B \rangle, \qquad B = bN \quad (b \in B), \qquad [G : C_G(N)] = p.$$
*Moreover, the conjugation action of $G$ on $B$ has image isomorphic to the nonabelian affine group $C_q \rtimes C_p$ of order $pq$ on the affine line of order $q$, with full translation subgroup of order $q$ and faithful multiplier subgroup of order $p$.*

*Proof.* Under the diagonal conjugation action of $G$ on $A \times B$, the stabilizer of $(a, b)$ is $C_G(a) \cap C_G(b)$, whose index is divisible by both coprime primes $p$ and $q$ and at most $|A \times B| = pq$; hence the diagonal action is transitive. Multiplication $A \times B \to AB$ is an equivariant surjection onto a single conjugacy class with fibers of equal size, and its image contains the $q$-element set $aB$, so $|AB| \in \{q, pq\}$.

Suppose $|AB| = q$. Then all cosets $aB$ ($a \in A$) coincide, so left multiplication by $N = \langle A^{-1} A \rangle$ stabilizes $B$ (cf. [4, §2]). Since $A$ is conjugation-invariant, $N \lhd G$. Left multiplication on $B \subseteq G$ is free, so $|N|$ divides $|B| = q$; as $|A| = p > 1$, we obtain $|N| = q$, $B = Nb = bN$, and $B^{-1} B = N$.

Fix $a \in A$. Because $A \subseteq aN$ and $N \lhd G$, conjugation preserves $aN$ and acts in the $N$-coordinate $an \mapsto a\bigl((a^{-1} a^g) n^g\bigr)$ by affine maps whose linear part is the conjugation action on $N$. Thus $H = C_G(N) \lhd G$ acts on $aN$ by translations. Since $N$ has prime order $q$, any nontrivial translation subgroup acts transitively on $aN$, contradicting the $H$-invariance of $A \subsetneq aN$ ($|A| = p < q$). Hence $H$ fixes $A$ pointwise; conversely, the kernel of $G$ on $A$ centralizes $\langle A^{-1} A \rangle = N$. Therefore $G/H$ embeds into the cyclic group $\mathrm{Aut}(N)$ and acts faithfully and transitively on $A$, forcing $[G : H] = |A| = p$.

On $B = bN$, the same affine coordinate formula has the same linear-part image of order $p$. Because $G$ acts transitively on the $q$ points of $B$, $q$ divides the order of the permutation image $D$; as $q \nmid p$, the translation kernel in $D$ is nontrivial and therefore has full order $q$. Hence $D \cong C_q \rtimes C_p$ has order $pq$ with faithful multiplier action. $\square$

**Lemma 2 (Prime Orbit vs. Uniform Exterior).** *Let $K \lhd G$ with $D = G/K$ nonabelian. Suppose that every element of $G \setminus K$ has the same conjugacy class size in $G$. Then every prime $r \in cs(G)$ divides $|D|$.*

*Proof.* Suppose for contradiction that $X = z^G$ has prime size $r \nmid |D|$, and let $\rho : G \to \mathrm{Sym}(X)$ be the conjugation action. Choose $R \in \mathrm{Syl}_r(G)$. Since $r \nmid |D|$, we have $R \le K$, so $R \in \mathrm{Syl}_r(K)$. Its image $\rho(R)$ is a Sylow $r$-subgroup of the transitive group $\rho(G) \le \mathrm{Sym}(X)$; because $r \mid |\rho(G)|$ while $r^2 \nmid r!$, we have $|\rho(R)| = r$, generated by an $r$-cycle $t \in \mathrm{Sym}(X)$.

By the Frattini argument, $T = N_G(R)$ maps onto $D$. Let $U = \ker(T \to \mathrm{Aut}(\rho(R)))$. Since $\mathrm{Aut}(C_r)$ is abelian, $T' \le U$, so the image of $U$ in $D$ contains $D' \neq 1$. Choose a prime $s \mid |D'|$; then $s \neq r$. Because a Sylow $s$-subgroup of $U$ maps onto a Sylow $s$-subgroup of its image in $D$, there exists an $s$-element $h \in U \setminus K$.

The permutation $\rho(h)$ centralizes the $r$-cycle $t$ in $\mathrm{Sym}(X)$. The centralizer of an $r$-cycle in $\mathrm{Sym}(r)$ is $\langle t \rangle$ of order $r$; since $h$ is an $s$-element with $s \neq r$, we obtain $\rho(h) = 1$. Inside $R$, the fiber $\rho|_R^{-1}(t)$ is a coset of $R \cap \ker(\rho)$ of $r$-power cardinality, and it is stabilized by conjugation by $h$ because $h \in U$ normalizes $R$ and acts trivially on $\rho(R)$. Since the $s$-group $\langle h \rangle$ acts on a set of $r$-power size with $s \neq r$, it fixes some element $u \in \rho|_R^{-1}(t)$.

Now $h$ and $u$ commute and have coprime orders, so each is a power of $hu$, whence
$$C_G(hu) = C_G(h) \cap C_G(u).$$
Since $u \in R \le K$ and $h \notin K$, both $h$ and $hu$ lie in $G \setminus K$, so by the uniform-exterior hypothesis $[G : C_G(h)] = [G : C_G(hu)]$ and hence $C_G(h) \le C_G(u)$. Because $\rho(h) = 1$, we have $X \subseteq C_G(h) \le C_G(u)$, forcing $\rho(u) = 1$, contradicting $\rho(u) = t$. $\square$

## 2. Proof of the Main Theorem

**Theorem.** *There is no finite group $G$ with $|cs_p(G)| = 3 = |cs_c(G)|$.*

*Proof.* Assume for contradiction that such a finite group $G$ exists. Fix one conjugacy class for each of the three distinct primes in $cs_p(G)$. By the squarefree exclusion [1, Proposition 3.8] (via [2, Theorem 1.2]), at least one of the three pairwise products of the primes in $cs_p(G)$ is absent from $cs(G)$.

We claim that *at most one* pair product is absent. Indeed, every absent pair product yields an absorption as in Lemma 1, and any two distinct absent pairs among three primes share an endpoint class $C$:
- If $C$ is the smaller class in both pairs, its difference subgroup $\langle C^{-1} C \rangle$ would have two distinct prime orders (also excluded directly by [4, Lemma 1]).
- If $C$ is larger in one pair and smaller in the other, $\langle C^{-1} C \rangle$ would again have two distinct prime orders.
- If $C$ is the larger class in both pairs, then $N = \langle C^{-1} C \rangle$ would satisfy that $[G : C_G(N)]$ equals both distinct smaller primes.

Each case is impossible, so exactly one pair product is absent. Denote the missing product by $pq$ with $p < q$, and let $r$ be the third prime in $cs_p(G)$. Then
$$cs(G) = \{1, p, q, r, pr, qr, m\},$$
where $m$ is a composite integer distinct from $pq, pr, qr$. Apply Lemma 1 to classes $A, B$ of sizes $p, q$, retaining $N, H = C_G(N), B = bN$, and let $K = C_G(B) \lhd G$ be the kernel of conjugation on $B$. Then $D = G/K \cong C_q \rtimes C_p$ is nonabelian of order $pq$, $H/K$ is its translation subgroup of order $q$, and $K$ centralizes both $b$ and $N = B^{-1} B$.

**Case 1: $b \notin H$.** Set $L = \langle b, N \rangle$. Because $b \notin H = C_G(N)$, conjugation by $b$ acts nontrivially on the prime-order group $N$, so $[N, b] = N$ and conjugation by $N$ acts transitively on $bN = B$, whence $N \cap K = 1$. In the quotient $D = G/K$, the image $NK/K$ is the full translation subgroup of order $q$, while the image of $b$ has nontrivial multiplier and generates the multiplier quotient $D / (H/K)$ of prime order $p$; hence $G = KL$, with $[K, L] = 1$ and $L' = N$.

Because $N \cap K = 1$ and $L' = N$, commutator cancellation cannot occur either before or after quotienting: for any $k, k' \in K$ and $l, l' \in L$, the relation $[kl, k'l'] = [k, k'][l, l'] = 1$ puts $[k, k'] \in K$ and $[l, l'] \in N$, forcing $[k, k'] = [l, l'] = 1$. Hence the surjection $K \times L \to G$ pulls $C_G(kl)$ back to $C_K(k) \times C_L(l)$, and likewise the surjection $L \to D$ preserves every class size (since its kernel $L \cap K$ intersects $L' = N$ trivially, so $[l, x] \in L' \cap K = 1$). In $D \cong C_q \rtimes C_p$, every nonidentity translation has class size $p$ and every nontranslation has class size $q$, giving $cs(L) = \{1, p, q\}$ and
$$cs(G) = T \cdot \{1, p, q\}, \qquad T = cs(K).$$
Since $r \notin \{p, q\}$ is prime, $r \in T$. If $T = \{1, r\}$, then $cs_c(G) = \{pr, qr\}$ has only two composite sizes. Otherwise pick $t \in T \setminus \{1, r\}$; then $pt$ and $qt$ are two distinct composite sizes outside $\{pr, qr\}$ (since $pt = pr$ or $qt = qr$ forces $t = r$, while $pt = qr$ or $qt = pr$ contradicts unique factorization). Thus $|cs_c(G)| \ge 4$, contradiction.

**Case 2: $b \in H$.** Now $b$ centralizes $N$, so $V = \langle b, N \rangle = \langle B \rangle$ is abelian and normal in $G$. Since $V$ centralizes $B$, we have $N \le V \le K$, with both $N$ and $V$ normal in $K$. For any $g \in G$, factoring the index $[G : C_G(g)]$ through $K C_G(g)$ gives
$$c(g) = [G : K C_G(g)]\,[K : C_K(g)],$$
where the first factor is divisible by the class size of $gK$ in $D = G/K$ (since $K C_G(g)/K \le C_D(gK)$). Moreover, for any $g$-invariant normal subgroup $J \lhd K$, factoring $[K : C_K(g)]$ through $J C_K(g)$ shows that $[J : C_J(g)]$ divides $[K : C_K(g)]$.

- If $g \notin H$, then $gK$ is a nontranslation in $D$ of class size $q$, while $g$ acts nontrivially on $N$, so $[N : C_N(g)] = q$ divides $[K : C_K(g)]$; hence $q^2 \mid c(g)$.
- If $g \in H \setminus K$, then $gK$ is a nonidentity translation in $D$ of class size $p$. Its action on $B = bN$ is a nonzero translation, so $b^g = bn$ for some $1 \neq n \in N$ while $g$ fixes $N$ pointwise. Since $V$ is abelian and $g$-invariant, the commutator map $v \mapsto v^{-1} v^g$ is a group homomorphism from $V$ onto $N$ with kernel $C_V(g)$, so $q = [V : C_V(g)]$ divides $[K : C_K(g)]$; hence $pq \mid c(g)$.

Among the seven elements of $cs(G) = \{1, p, q, r, pr, qr, m\}$, none of $1, p, q, r, pr, qr$ is divisible by $q^2$ or by $pq$. Consequently every element $g \in G \setminus K$ has the same class size $c(g) = m$. Since $D = G/K$ is nonabelian of order $pq$ and $r \in cs(G)$ satisfies $r \nmid pq$, this contradicts Lemma 2 and completes the proof. $\square$

## References

[1] V. Bagnara and V. Sotomayor, *The number of composite class sizes in finite groups*, [arXiv:2606.27977v2](https://arxiv.org/abs/2606.27977v2), Question 3.7 and Proposition 3.8; published online in *Mathematische Nachrichten* (2026), [DOI:10.1002/mana.70317](https://doi.org/10.1002/mana.70317) (numbering cited from `arXiv:2606.27977v2`).

[2] C. Casolo and E. M. Tombari, *Conjugacy class sizes of certain direct products*, Bull. Aust. Math. Soc. **85** (2012), 217–231, Theorem 1.2, [DOI:10.1017/S0004972711002735](https://doi.org/10.1017/S0004972711002735).

[3] C. Monetta and V. Sotomayor, *Finite groups in which almost all class sizes are prime numbers*, Monatsh. Math. **210** (2026), 213–222, [DOI:10.1007/s00605-026-02175-5](https://doi.org/10.1007/s00605-026-02175-5).

[4] A. R. Camina and R. D. Camina, *Coprime conjugacy class sizes*, Asian-Eur. J. Math. **2** (2009), 183–190, §2 and Lemma 1, [DOI:10.1142/S1793557109000157](https://doi.org/10.1142/S1793557109000157).

[5] I. M. Isaacs, *Groups with many equal classes*, Duke Math. J. **37** (1970), 501–506, [DOI:10.1215/S0012-7094-70-03763-4](https://doi.org/10.1215/S0012-7094-70-03763-4).

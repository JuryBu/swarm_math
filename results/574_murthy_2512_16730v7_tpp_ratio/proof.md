# The sharp triple product ratio for groups with a cyclic normal subgroup of prescribed index

## Abstract

For every integer $q \ge 2$, the supremum of the triple product ratio among finite groups with a cyclic normal subgroup of index $q$ is $q^2$. No finite group in the class attains this supremum. Split metacyclic groups already approach it. In particular, a group of order $2590$ realizes a triple of type $(40, 10, 10)$, disproving the proposed index-two bound $4/3$. The construction represents a permutation of digit positions by an automorphism of a *single cyclic group*. A bounded cyclic carry cannot cancel an isolated nonzero digit.

## 1. Statement and upper bound

Three nonempty subsets $S, T, U$ of a finite group $G$ have the triple product property (TPP) if
$$
s' s^{-1} t' t^{-1} u' u^{-1} = 1 \quad \Longrightarrow \quad s' = s,\; t' = t,\; u' = u
$$
for all $s, s' \in S$, $t, t' \in T$, $u, u' \in U$. Write $\rho(G)$ for the maximum of $|S||T||U|/|G|$ over all TPP triples $(S, T, U)$ of $G$. The subsets need not be subgroups.

**Theorem.** For every integer $q \ge 2$,
$$
\sup\{\rho(G) : G \text{ finite},\; H \triangleleft G,\; H \text{ cyclic},\; [G : H] = q\} = q^2.
$$
The supremum is not a maximum. The same supremum results if one restricts to split metacyclic groups $G = C_n \rtimes C_q$.

This answers negatively the index-two subset conjecture of Hedtke and Murthy [3, Conjecture 7.6] (distinct from their dihedral Conjecture 7.5) and its prime-index extension by Murthy [5, Conjectures 1.3 and 5.1]. It does not contradict the subgroup bound $\rho_0(G) \le p^2/(2p - 1)$ in [5, Theorem 4.1]. The nonstrict upper bound $\rho(G) \le q^2$ (valid more generally for every abelian subgroup $H \le G$ of index $q$, even without normality) is due to Neumann [4, Corollary 4.2], who also noted ([4, p. 237]) that the noncyclic wreath-product family of [2] approaches $4$ at index two and discussed direct products. Our contribution establishes strictness $\rho(G) < q^2$ for every abelian normal subgroup of index $q$ (with arbitrary quotient $G/H$ and possibly nonsplit extension) and shows that the supremum $q^2$ is already approached by split groups with a **cyclic** normal subgroup at **every** fixed integer index $q \ge 2$.

Let $H \triangleleft G$ be abelian of order $n$ and index $q$, so $|G| = q n$. Choose right coset representatives $g_0, \ldots, g_{q-1}$ with $g_0 = 1$, and partition each subset into its $q$ right-translated $H$-fibers: write $S \cap H g_i = A_i g_i$, $T \cap H g_j = B_j g_j$, and $U \cap H g_k = C_k g_k$ with $A_i, B_j, C_k \subseteq H$. For any fixed $(i, j, k)$, each signed sum map on $A_i \times B_j \times C_k$ is injective into the additive group $H$. Indeed, a collision yields a zero sum of three within-fiber differences, each realizable (after swapping primed and unprimed terms if needed) as a right quotient in its own subset since $(a' g_i)(a g_i)^{-1} = a' a^{-1} \in H$. Commutativity in $H$ and the TPP force all three differences to vanish. Thus $|A_i||B_j||C_k| \le n$ for every $(i, j, k)$, and summing over all $q^3$ triples gives $|S||T||U| \le q^3 n = q^2 |G|$.

If equality $|S||T||U| = q^3 |H| = q^2 |G|$ held, every one of the $q^3$ fiber products would equal $n$, so all fibers would be nonempty and every signed sum map $A_i \times B_j \times C_k \to H$ would be surjective. Choose a representative $g = g_1 \notin H$, and let subscripts $0, 1$ correspond to $H = H g_0$ and $H g = H g_1$. Write $R(h) = g h g^{-1}$ for conjugation by $g$ on $H$. Fix $x \in A_0$, $y' \in B_0$, and $z \in C_0$. By surjectivity on $A_1 \times B_1 \times C_0$, choose $x' \in A_1$, $y \in B_1$, and $z' \in C_0$ satisfying (in additive notation on $H$)
$$
x' - y + z' = R(x - y') + z.
$$
Rewriting in multiplicative group coordinates (using commutativity of $H$, with $R(h) = g h g^{-1}$) gives
$$
x' g (x^{-1} y') g^{-1} y^{-1} z' z^{-1} = (x' g) x^{-1} \cdot y' (y g)^{-1} \cdot z' z^{-1} = 1.
$$
The first two right quotients lie outside $H$ (since $x' g \in S \cap H g$, $x \in S \cap H$, $y' \in T \cap H$, $y g \in T \cap H g$), contradicting the TPP. Notice that this argument uses neither splitting nor cyclicity of $G/H$. Hence $\rho(G) < q^2$.

## 2. A cyclic radix construction

Fix an integer $q \ge 2$, an integer $M \ge 8$, $L = 2q$, and $N = M^L - 1$. Multiplication by $r = M^2$ modulo $N$ has exact order $q$: $r^q \equiv 1 \pmod N$, and $0 < r^k - 1 < N$ for $0 < k < q$. In the split metacyclic group
$$
G = (\mathbb{Z}/N) \rtimes (\mathbb{Z}/q), \qquad (x, i)(y, j) = (x + r^i y,\; i + j),
$$
multiplication of a base-$M$ word by $r$ rotates its digit positions by two modulo $L$. Index the $L = 2q$ positions $2t + h$ by $t \in \mathbb{Z}/q$ and $h \in \{0, 1\}$. Color all positions $A$ except position $0$ of color $B$ and position $1$ of color $C$.

For each color $D \in \{A, B, C\}$, let $V_D \subseteq \mathbb{Z}/N$ consist of the residues whose base-$M$ digits lie in $I = \{4, \ldots, M - 4\}$ at *every* position of color $D$ and equal $0$ elsewhere. These words represent distinct residues modulo $N$: none is the exceptional all-$(M - 1)$ word, and their ordinary integer representatives lie in $[0, N - 1]$. Put
$$
S = V_A \times \mathbb{Z}/q, \qquad T = V_B \times \mathbb{Z}/q, \qquad U = V_C \times \mathbb{Z}/q.
$$

Consider a product of three right quotients $s' s^{-1} t' t^{-1} u' u^{-1} = 1$, with primed coordinates $(x', i'), (y', j'), (z', k')$ and unprimed coordinates $(x, i), (y, j), (z, k)$. Write $d = i' - i$, $e = j' - j$, $f = k' - k$ in $\mathbb{Z}/q$, and set $l = d + e$. Equality to the identity requires $d + e + f = 0$ in $\mathbb{Z}/q$ and
$$
x' - z + r^d (y' - x) + r^l (z' - y) \equiv 0 \pmod N. \tag{1}
$$
If $d = l = 0$, then $x' + y' + z' \equiv x + y + z \pmod N$. Since $V_A, V_B, V_C$ have pairwise disjoint digit supports, both $x' + y' + z'$ and $x + y + z$ are ordinary base-$M$ words in $[0, N - 1]$; congruence modulo $N = M^L - 1$ forces digit-by-digit equality, so $x' = x, y' = y, z' = z$ and $d = e = f = 0$. It remains to exclude $(d, l) \neq (0, 0)$.

After rotating each summand of (1), let $v_j$ be the signed digit coefficient at position $j \in \mathbb{Z}/L$ before propagating any carries. At most three nonzero terms contribute at position $j$: each of the pairs $(x', -z)$, $(y', -x)$, $(z', -y)$ uses disjoint colors before its common rotation. In particular $|v_j| \le 3(M - 1)$. The number of contributing terms at position $j$ is
$$
[D(j) \neq B] + [D(j - 2d) \neq C] + [D(j - 2l) \neq A], \tag{2}
$$
where $D(j)$ is the color at position $j$ and brackets denote $\{0, 1\}$-indicators.

- If $l \neq 0$, choose $j = 0$ in the even row. The three indicators are $0, 1, 0$: position $0$ has color $B$, the even row contains no color $C$, and $-2l \not\equiv 0 \pmod L$ is an even position of color $A$.
- If $l = 0$ and $d \neq 0$, choose $j = 2d + 1$ in the odd row. The three indicators are $1, 0, 0$: position $2d + 1 \not\equiv 1 \pmod L$ has color $A$, while $j - 2d = 1$ has color $C$.

Hence in every case $(d, l) \neq (0, 0)$, some position $j$ has $v_j$ equal to a single signed digit with $4 \le |v_j| \le M - 4$.

**Cyclic carry lemma.** If integers $v_0, \ldots, v_{L-1}$ satisfy $|v_j| \le K(M - 1)$ and $\sum_{j=0}^{L-1} v_j M^j \equiv 0 \pmod{M^L - 1}$, then every $v_j$ has distance at most $K$ from a multiple of $M$.

*Proof.* Define
$$
c_j = \frac{\sum_{k=0}^{L-1} v_{j+1+k} M^k}{M^L - 1}
$$
with indices taken modulo $L$. Each $c_j$ is an integer because cyclically rotating weights multiplies the congruence by a power of $M$, which is a unit modulo $M^L - 1$. By the geometric sum, $|c_j| \le K(M - 1) \cdot \frac{M^L - 1}{M - 1} / (M^L - 1) = K$, and direct expansion gives $M c_j - c_{j-1} = v_j$. Thus $|v_j - M c_j| = |c_{j-1}| \le K$. $\square$

Applying the cyclic carry lemma with $K = 3$ contradicts $4 \le |v_j| \le M - 4$, excluding every $(d, l) \neq (0, 0)$. Hence $(S, T, U)$ satisfies the TPP. With $b = |I| = M - 7$, the sizes are $|S| = q b^{2q-2}$, $|T| = q b$, $|U| = q b$, giving
$$
\rho(G) \ge \frac{|S||T||U|}{|G|} = q^2 \frac{(M - 7)^{2q}}{M^{2q} - 1} \longrightarrow q^2 \qquad (M \to \infty).
$$
Together with Section 1 this proves the theorem. Explicitly, taking $M = 100q$, Bernoulli's inequality yields $(1 - 7/M)^{2q} \ge 1 - 14q/M = 43/50 > 1/(2q - 1)$ for every $q \ge 2$, giving explicit counterexamples to Conjecture 5.1 at *every* prime index $q = p$.

## 3. A concrete index-two witness

A smaller explicit witness uses digit-specific alphabets. Take $N = 1295 = 6^4 - 1$, $q = 2$, $r = 36$, so $|G| = 2590$. For each $i \in \{0, 1\}$, set
$$
S = \{(a + 6b, i) : 2 \le a \le 5,\; 0 \le b \le 4\}, \quad
T = \{(36c, i) : 0 \le c \le 4\}, \quad
U = \{(216h, i) : 1 \le h \le 5\},
$$
so $|S| = 40$, $|T| = 10$, and $|U| = 10$. Here $36^2 = 1296 \equiv 1 \pmod{1295}$ while $36 \not\equiv \pm 1 \pmod{1295}$. For each coordinate set $D$ and layer $i \in \{0, 1\}$, form the right-quotient coordinate set
$$
Q_i(D) = \{(a - r^i b) \bmod N : a, b \in D\}.
$$
With coordinate sets $D, E, F$ for $S, T, U$, the distinct right-quotient cardinalities are $|Q_0(D)| = 55$, $|Q_1(D)| = 400$ (total $|Q(S)| = 455$), $|Q(T)| = 34$, and $|Q(U)| = 34$. The following table counts **distinct right-quotient pairs** $(y, z) \in Q_i(E) \times Q_j(F)$ whose product inverse lies in $Q_{(i+j)\bmod 2}(D)$ (rather than raw ordered sextuples):
$$
\begin{array}{c|rr}
 & j = 0 & j = 1 \\ \hline
i = 0 & 1 & 0 \\
i = 1 & 0 & 0
\end{array}
$$
Each entry equals the bounded sum
$$
\sum_{y \in Q_i(E)} \sum_{z \in Q_j(F)} \bigl[\,-r^{(i+j)\bmod 2}(y + r^i z) \bmod N \in Q_{(i+j)\bmod 2}(D)\,\bigr].
$$
The unique hitting pair in the $(0, 0)$ entry is $(y, z) = (0, 0)$. In terms of raw ordered sextuples $(s, s', t, t', u, u') \in S^2 \times T^2 \times U^2$, out of all $40^2 \cdot 10^2 \cdot 10^2 = 16\,000\,000$ ordered sextuples, exactly $40 \cdot 10 \cdot 10 = 4\,000$ satisfy $s' s^{-1} t' t^{-1} u' u^{-1} = 1$, namely precisely the diagonal sextuples $s' = s, t' = t, u' = u$. For clarity, pseudocode sufficient to check the distinct-quotient table is:

    Q(D,i) := set of (a - 36^i*b) mod 1295, for a,b in D
    for i,j in {0,1} x {0,1}:
        k := (i+j) mod 2
        entry := 0
        for y in Q(E,i), z in Q(F,j):
            if (-36^k*(y+36^i*z)) mod 1295 belongs to Q(D,k):
                entry := entry+1

Thus $(S, T, U)$ satisfies the TPP; $|S||T||U| = 4000$ and $|G| = 2590$, so $\rho(G) \ge 400/259 > 4/3$. This is a proved lower bound for $\rho(G)$, not a claim of exact capacity or minimal counterexample order.

## 4. Relation to preceding constructions

Cohn and Umans [1, Proposition 7.6] give a dihedral construction; it is not contradicted here because the involution $r = 36$ of $C_{1295} \rtimes C_2$ is not inversion. Cohn, Kleinberg, Szegedy, and Umans [2, Section 2, Lemma 2.1] use a coordinate swap and an isolated nonzero coordinate inside a wreath product with a noncyclic abelian kernel; as noted in Section 1, Neumann [4, p. 237] observed that their ratio approaches $4$ at index two and discussed direct products. Those constructions do not produce a cyclic normal subgroup at index two or arbitrary fixed index $q$. Realizing the two-row digit shift inside a single cyclic residue group $\mathbb{Z}/(M^{2q}-1)$ via multiplication by $M^2$ makes the cyclic carry lemma essential, because congruence to zero modulo $M^{2q}-1$ does not automatically imply digitwise vanishing.

## References

1. H. Cohn and C. Umans, *A group-theoretic approach to fast matrix multiplication*, FOCS 2003, 438–449. `arXiv:math/0307321`.
2. H. Cohn, R. Kleinberg, B. Szegedy, and C. Umans, *Group-theoretic algorithms for matrix multiplication*, FOCS 2005, 379–388. `arXiv:math/0511460`.
3. I. Hedtke and S. Murthy, *Search and test algorithms for triple product property triples*, Groups Complexity Cryptology **4** (2012), 111–133, doi:10.1515/gcc-2012-0006 (Conjectures 7.5 and 7.6).
4. P. M. Neumann, *A note on the triple product property for subsets of finite groups*, LMS Journal of Computation and Mathematics **14** (2011), 232–237, doi:10.1112/S1461157010000288 (Corollary 4.2 and p. 237).
5. S. R. Murthy, *A note on the triple product property for finite groups with abelian normal subgroups of prime index*, `arXiv:2512.16730v7` (2026) (Definition 1.1, Conjecture 1.3, Theorem 4.1, and Conjecture 5.1).

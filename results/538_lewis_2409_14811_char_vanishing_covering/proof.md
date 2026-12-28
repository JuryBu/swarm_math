# How Many Columns Are Needed to Hit the Nonlinear Rows of a Character Table?

## Abstract

For a finite group $G$, let $h(G)$ be the minimum number of conjugacy classes on which, taken together, every nonlinear irreducible complex character vanishes. Using the classical class-two exterior-square $p$-groups $P_{p,d}$ of order $p^{d(d+1)/2}$ (whose odd-prime members appear as the relatively free groups $F/\gamma_3(F)F^p$ of Gavioli, Mann, and Monti), we determine the exact hitting number $h(P_{p,d}) = d - 1$ for every prime $p$ and every $d \ge 2$. As an explicit application, this disproves both parts of Conjecture 1 of Lewis, Morotti, Pacifici, Sanus, and Tong-Viet, and shows that no uniform bound holds even for a fixed prime. Combining this construction with the classical class-two breadth bound of Bride (and Vaughan-Lee for general $p$-groups), we determine the exact minimum order $p^{T_{t+1}}$ ($T_j = j(j+1)/2$) among all finite nilpotency-class-two $p$-groups with $h(P) \ge t$, and characterize the equality cases by their commutator isomorphism $\Lambda^2(P/Z(P)) \cong P'$. Independently, a complete small-group census across all $92{,}804$ groups of order $1 \le n \le 511$ establishes that the unrestricted smallest order of a solvable group failing the two-column bound is $384$, attained by precisely four isomorphism types, $\mathrm{SmallGroup}(384, i)$ for $18124 \le i \le 18127$. We print explicit permutation generators for all four groups and certify their complete $21 \times 21$ cyclotomic character tables directly from permutation multiplication without invoking any group database. For the unrestricted three-column bound, the census together with the binary rank-five example narrows the first counterexample order to the interval $[512, 32768]$.

## 1. The Support Criterion in Nilpotency Class Two

We adopt the convention $h(G) = 0$ for abelian groups; for nonabelian $G$, $h(G) \ge 1$ (finite by Burnside's vanishing theorem). Since character values depend only on conjugacy classes, a class and any representative element give the same vanishing test. In [1, Conjecture 1], Lewis, Morotti, Pacifici, Sanus, and Tong-Viet proposed the bounds $h(G) \le 3$ for every finite group $G$ (property $\mathcal{H}_3$) and $h(G) \le 2$ for every finite solvable group $G$ (property $\mathcal{H}_2$). Neither part restricts the testing classes to special orders or non-nilpotent groups.

**Lemma.** Let $P$ be a finite group of nilpotency class at most two, put $D = P'$, and write $[x, y] = x^{-1} y^{-1} x y$. For any irreducible complex representation $\rho$ of $P$ with character $\chi$, write $\rho(z) = \lambda(z) I$ for $z \in D$. Then
\[
\{x \in P : \chi(x) \ne 0\} = \{x \in P : \lambda([x, P]) = 1\} = Z(\chi),
\]
and $|\chi(x)| = \chi(1)$ on this set. Every linear character $\lambda \in \mathrm{Irr}(D)$ occurs as the central restriction of some $\chi \in \mathrm{Irr}(P)$, and every irreducible character lying over a nontrivial $\lambda \in \mathrm{Irr}(D)$ is nonlinear.

*Proof.* Since $D \le Z(P)$, Schur's lemma gives $\rho(z) = \lambda(z) I$ for a linear character $\lambda \in \mathrm{Irr}(D)$. For every $x, y \in P$, $\rho(y)^{-1} \rho(x) \rho(y) = \lambda([x, y]) \rho(x)$. If $\lambda([x, y]) \ne 1$ for some $y$, taking traces forces $\chi(x) = 0$. Otherwise $\rho(x)$ commutes with $\rho(P)$, so $\rho(x)$ is a scalar of finite order, $x \in Z(\chi)$, and $|\chi(x)| = \chi(1)$. Inducing any $\lambda \in \mathrm{Irr}(D)$ to $P$ and taking an irreducible constituent yields occurrence by Frobenius reciprocity. An irreducible character is linear if and only if $D \le \ker\chi$, i.e. $\lambda = 1_D$. The scalar-locus support equality for class-two $p$-groups is classical; see Wilde [2, p. 2, immediately after Theorem B]. $\square$

For each $x \in P$, the map $y \mapsto [x, y]$ is a homomorphism $P \to D$, so its image $[x, P]$ is a subgroup of $D$. Because a proper subgroup of the finite abelian group $D$ admits a nontrivial linear character $\lambda \in \mathrm{Irr}(D)$ trivial on it, the Lemma yields immediately: a tuple $(x_1, \dots, x_s)$ hits all nonlinear irreducible characters of $P$ if and only if
\[
D = [x_1, P] \cdots [x_s, P]. \tag{1}
\]
No assumption that $P/Z(P)$ or $D$ is elementary abelian is required for (1).

## 2. Exact Hitting Numbers for Exterior-Square Class-Two $p$-Groups

Fix a prime $p$ and an integer $d \ge 2$. Let $V = \mathbb{F}_p^d$, $E = \Lambda^2 V$, fix an ordered basis $e_1, \dots, e_d$ of $V$, and define on $P_{p,d} = V \times E$ the bilinear $2$-cocycle and multiplication
\[
c(v, w) = \sum_{1 \le i < j \le d} v_i w_j\, e_i \wedge e_j, \qquad (v, z)(w, s) = (v + w,\, z + s + c(v, w)).
\]
Bilinearity of $c$ gives associativity, $(0, 0)$ is the identity, $(v, z)^{-1} = (-v, -z + c(v, v))$, and the commutator is
\[
[(v, z), (w, s)] = (0,\, c(v, w) - c(w, v)) = (0,\, v \wedge w).
\]
Since $d \ge 2$, every nonzero $v \in V$ has some $w \in V$ linearly independent from it, so $Z(P_{p,d}) = P_{p,d}' = 0 \times E$ and $|P_{p,d}| = p^{d + \binom{d}{2}} = p^{d(d+1)/2}$. By induction, $(v, z)^n = (nv,\, nz + \binom{n}{2} c(v, v))$; thus $P_{p,d}$ has exponent $p$ when $p$ is odd and exponent $4$ when $p = 2$ (for $p = 2$, $(e_1 + e_2, 0)^2 = (0, e_1 \wedge e_2) \ne (0, 0)$). For odd $p$, collecting words in $d$ generators yields at most $p^{d+\binom{d}{2}}$ normal forms, so $P_{p,d}$ is isomorphic to the relatively free group $F/\gamma_3(F)F^p$ of rank $d$, class two, and exponent $p$.

*Prior attribution and scope of novelty.* For odd primes $p$, this exact group family $F/\gamma_3(F)F^p$ (denoted $F_{b+1}$ with $b = d - 1$) together with its center, derived subgroup order $p^{\binom{d}{2}}$, and breadth $d - 1$ already appears in Gavioli, Mann, and Monti [3, Section 4, p. 9] (where breadth-degree types are studied, not character-vanishing transversals). Combining their parameters $|P'| = p^{b(b+1)/2}$ and maximal conjugacy class size $p^b$ with the classical support criterion (1) already implies that $k$ classes can cover at most $p^{kb}$ of $P'$, forcing $h(P_{p,d}) \ge \lceil d/2 \rceil \to \infty$ as $d \to \infty$ (and hence unboundedness). Neither the odd-prime group family nor qualitative unboundedness is claimed as new; our contribution in Sections 2–4 is (i) the exact hitting number $h(P_{p,d}) = d - 1$ across all primes including $p = 2$, (ii) the sharp minimal-order and commutator-structure characterization within class-two $p$-groups (Theorem 2), (iii) the complete census of orders $\le 511$ and library-free certification of the four minimal solvable counterexamples of order $384$, and (iv) the resulting explicit disproof of both parts of [1, Conjecture 1].

**Theorem 1.** For every prime $p$ and every $d \ge 2$, a tuple $((v_1, z_1), \dots, (v_s, z_s))$ in $P_{p,d}$ hits all nonlinear irreducible characters if and only if $\operatorname{span}_{\mathbb{F}_p}(v_1, \dots, v_s)$ has codimension at most $1$ in $V$. In particular,
\[
h(P_{p,d}) = d - 1.
\]

*Proof.* Let $U = \operatorname{span}_{\mathbb{F}_p}(v_1, \dots, v_s) \subseteq V$. The right-hand side of (1) is $0 \times (U \wedge V)$. Extending a basis of $U$ to a basis of $V$ shows that $E / (U \wedge V) \cong \Lambda^2(V/U)$ has dimension $\binom{\operatorname{codim} U}{2}$ over $\mathbb{F}_p$. Hence there are exactly $p^{\binom{\operatorname{codim} U}{2}} - 1$ nontrivial linear characters $\lambda \in \mathrm{Irr}(E)$ trivial on $U \wedge V$, each supporting nonlinear irreducible characters of $P_{p,d}$ that vanish nowhere on the tuple. This count is positive if and only if $\operatorname{codim} U \ge 2$ (equivalently, fixing a nontrivial additive character of $\mathbb{F}_p$, any two linearly independent covectors $f, g \in U^0$ yield a nonzero alternating rank-$2$ form $B = f \wedge g$ with $U \subseteq \operatorname{rad}(B)$, valid in characteristic $2$ as well). Conversely, the first $d - 1$ basis lifts $(e_1, 0), \dots, (e_{d-1}, 0)$ span a hyperplane and therefore hit all nonlinear characters. $\square$

For direct products of arbitrary finite groups,
\[
h(G \times H) = \max\bigl(h(G),\, h(H)\bigr),
\]
which is the quantitative restatement of [1, Remark 4.1]: inflation from each factor gives $h(G \times H) \ge \max(h(G), h(H))$, while padding shorter hitting tuples with the identity element and pairing them coordinatewise hits every tensor-product character $\chi \otimes \psi$ with $\chi(1)\psi(1) > 1$.

Taking $(p, d) = (2, 4)$ and $(2, 5)$ gives finite nilpotent (hence solvable) $2$-groups $P_{2,4}$ of order $1024$ with $h(P_{2,4}) = 3$ (disproving [1, Conjecture 1(b)]) and $P_{2,5}$ of order $32768$ with $h(P_{2,5}) = 4$ (disproving [1, Conjecture 1(a)]). Setting $d = k + 2$ shows $h$ is unbounded for every fixed prime $p$. Neither the nonabelian simple-group result [1, Theorem 2] nor pairwise common-zero assertions such as [1, Conjecture 5] are contradicted: in $P_{p,d}$, the union of two proper radical subspaces cannot cover $V$, so any two nonlinear characters still share a common zero.

## 3. Sharp Minimal Orders Within Nilpotency Class Two

Write $T_j = j(j+1)/2$. Recall the classical breadth bound for finite class-two $p$-groups established by Bride [4, Theorem A(1)–(2)] (with earlier extremal examples due to Wiegold [5] and the distinction between Bride's class-two theorem and the general conjecture noted in Wiegold [6, pp. 480–481]; later extended to all finite $p$-groups by Vaughan-Lee [7] and strengthened to generation in Skutin [8, Theorem 1.1]): if a finite $p$-group $P$ has maximal conjugacy class size $p^b$, then $|P'| \le p^{T_b}$. This cited input is used solely for the lower bound below; Theorem 1 is independent of it.

**Theorem 2.** Fix a prime $p$ and an integer $t \ge 1$. Among all finite class-two $p$-groups $P$ with $h(P) \ge t$, the minimum order is
\[
|P| = p^{T_{t+1}}.
\]
A class-two $p$-group $P$ with $h(P) \ge t$ attains this order if and only if $P/Z(P)$ is elementary abelian of rank $t + 1$, $Z(P) = P'$, and the commutator induces an isomorphism $\Lambda^2(P/Z(P)) \xrightarrow{\sim} P'$ over $\mathbb{F}_p$ (equivalently, $P$ is a stem group in the isoclinism class of $P_{p,t+1}$).

*Proof.* We first prove by induction on $t \ge 1$ that $h(P) \ge t$ implies $m := \log_p |P'| \ge T_t$. For $t = 1$, $P$ is nonabelian so $m \ge 1 = T_1$. For $t \ge 2$, choose $x \in P$ attaining the maximum breadth $b \ge 1$ (so $|[x, P]| = p^b$) and form the central quotient $Q = P/[x, P]$. If $y_1, \dots, y_s \in P$ hit all nonlinear characters of $Q$, then $[y_1, P] \cdots [y_s, P]$ covers $P'/[x, P]$, so $(x, y_1, \dots, y_s)$ satisfies (1) in $P$. Hence $h(Q) \ge h(P) - 1 \ge t - 1 > 0$, and induction gives $m - b = \log_p |Q'| \ge T_{t-1}$. If $b \le t - 1$, Bride's breadth bound [4, Theorem A(1)] would give $m \le T_b \le T_{t-1} < T_{t-1} + b \le m$, a contradiction. Therefore $b \ge t$, and $m \ge T_{t-1} + t = T_t$.

Next, let $a = d(P/Z(P))$ be the minimum number of generators of the finite abelian $p$-group $P/Z(P)$, and choose lifts $g_1, \dots, g_a \in P$. Since $P$ has class two, the commutators $[g_i, g_j]$ ($1 \le i < j \le a$) generate $P'$, and every such pair has $i \le a - 1$; hence $(g_1, \dots, g_{a-1})$ satisfies (1), forcing $a - 1 \ge h(P) \ge t$, i.e. $a \ge t + 1$. Consequently
\[
|P| = |P/Z(P)|\, |Z(P)| \ge p^a |P'| \ge p^{t+1 + T_t} = p^{T_{t+1}}.
\]
Equality forces $a = t + 1$, $|P/Z(P)| = p^{t+1}$ (hence $P/Z(P)$ is elementary abelian of rank $t + 1$), $Z(P) = P'$, and $|P'| = p^{T_t}$. Because $u^p \in Z(P)$ for all $u \in P$, bilinearity gives $[u, v]^p = [u^p, v] = 1$, so $P'$ is elementary abelian and the commutator induces a surjection $\Lambda^2(P/Z(P)) \twoheadrightarrow P'$ between $\mathbb{F}_p$-spaces of equal dimension $T_t$, hence an isomorphism. Conversely, any group with these commutator invariants has order $p^{T_{t+1}}$ and satisfies $h(P) = t$ by the proof of Theorem 1 (regardless of the power map on lifts; e.g. $t = 1, p = 2$ includes both $D_8$ and $Q_8$). The groups $P_{p,t+1}$ realize equality. $\square$

By the direct-product formula and Sylow decomposition of finite nilpotent groups, among all finite groups of nilpotency class at most two, the exact minimum orders failing $\mathcal{H}_2$ and $\mathcal{H}_3$ are $1024$ and $32768$, respectively. In particular, no proper quotient of $P_{2,4}$ or $P_{2,5}$ fails the corresponding bound. Groups of higher nilpotency class (such as $\mathrm{UT}_4(\mathbb{F}_2)$ of class $3$, order $64$, and $h = 1$) and non-nilpotent solvable groups lie outside Theorem 2.

## 4. The Smallest Solvable Counterexamples (Order 384)

The class-two minimum $1024$ is not the unrestricted solvable minimum. A complete classification search across all finite groups of order $1 \le n \le 511$ shows that the smallest order of a finite solvable group with $h(G) > 2$ is **$384$**, attained by precisely four isomorphism types: $\mathrm{SmallGroup}(384, i)$ for $i \in \{18124, 18125, 18126, 18127\}$. The lower-order exclusion rests on the completeness of the Small Groups Library [9], whereas the verification that each of the four groups of order $384$ is a solvable counterexample with $h(G) = 3$ is certified below directly from explicit permutation generators without calling any group database.

### 4.1 Explicit Permutation Generators for All Four Order-384 Witnesses

The following faithful permutation generator pairs $(g_1, g_2)$ were extracted from $\mathrm{SmallGroup}(384, i)$ ($18124 \le i \le 18127$) in GAP 4.14.0 / SmallGrp 1.4.1 and are certified offline solely by direct permutation multiplication:

- **$\mathrm{SmallGroup}(384, 18124)$** (degree $24$):
  - $g_1 = (2\; 3\; 4)(5\; 6\; 8)(10\; 12\; 16)(11\; 14\; 18)(15\; 20\; 22)(19\; 21\; 24)$,
  - $g_2 = (1\; 2\; 4\; 5\; 7\; 8\; 6\; 3)(9\; 10\; 11\; 13\; 17\; 21\; 20\; 23)(12\; 15\; 19\; 22\; 24\; 18\; 16\; 14)$.
- **$\mathrm{SmallGroup}(384, 18125)$** (degree $32$):
  - $g_1 = (2\; 3\; 5)(4\; 7\; 10)(8\; 12\; 16)(9\; 14\; 11)(18\; 20\; 24)(19\; 22\; 26)(23\; 28\; 30)(27\; 29\; 32)$,
  - $g_2 = (1\; 2\; 4\; 3\; 6\; 9\; 12\; 14)(5\; 8\; 13\; 7\; 11\; 10\; 15\; 16)(17\; 18\; 19\; 21\; 25\; 29\; 28\; 31)(20\; 23\; 27\; 30\; 32\; 26\; 24\; 22)$.
- **$\mathrm{SmallGroup}(384, 18126)$** (degree $24$):
  - $g_1 = (2\; 3\; 5)(4\; 7\; 10)(8\; 12\; 16)(9\; 14\; 11)(18\; 19\; 20)(22\; 23\; 24)$,
  - $g_2 = (1\; 2\; 4\; 3\; 6\; 9\; 12\; 14)(5\; 8\; 13\; 7\; 11\; 10\; 15\; 16)(17\; 18\; 20\; 19\; 21\; 22\; 24\; 23)$.
- **$\mathrm{SmallGroup}(384, 18127)$** (degree $16$):
  - $g_1 = (2\; 3\; 4)(5\; 6\; 8)(10\; 11\; 13)(12\; 14\; 16)$,
  - $g_2 = (1\; 2\; 3\; 5\; 7\; 6\; 8\; 4)(9\; 10\; 12\; 13\; 15\; 16\; 11\; 14)$.

### 4.2 Library-Free Character-Table Certification and Minimal Five-Row Obstruction

From each generator pair above, breadth-first enumeration starting at the identity and multiplying on the right by $g_2$, then $g_1$ (with permutations composed right-to-left) produces a group of order $384$ with derived series orders $384 \to 192 \to 64 \to 4 \to 1$ (certifying solvability) and $21$ conjugacy classes $C_0, \dots, C_{20}$ ordered by first BFS discovery ($C_0 = \{1\}$). Every character value lies in $\mathbb{Z}[\zeta_8] \subset \mathbb{Z}[\zeta_{24}]$; embedding $(a, b, c, d)$ in the power basis $(1, \zeta_8, \zeta_8^2, \zeta_8^3)$ into $(1, \zeta_{24}, \dots, \zeta_{24}^7)$ via $\zeta_8 = \zeta_{24}^3$ and $\Phi_{24}(X) = X^8 - X^4 + 1$ yields $(a, -d, 0, b, 0, d, c, 0)$, and we sort the $21$ rows lexicographically by this $21 \times 8$ integer representation.

Let $N_{ij,k} = |\{(x, y) \in C_i \times C_j : xy = z_k\}|$ (for any fixed $z_k \in C_k$) be the per-element class-algebra structure constant, so that the class sums $K_i = \sum_{x \in C_i} x$ satisfy $K_i K_j = \sum_{k=0}^{20} N_{ij,k} K_k$. Since $K_i$ acts on an irreducible representation of degree $r_0$ and character row $r$ by the scalar $|C_i| r_i / r_0$, a proposed row $r$ satisfies the exact central-character homomorphism identities
\[
|C_i|\,|C_j|\, r_i r_j = r_0 \sum_{k=0}^{20} N_{ij,k}\, |C_k|\, r_k \qquad (0 \le i, j \le 20)
\]
together with $r_0 \in \mathbb{Z}_{>0}$ and exact weighted norm $\sum_{j=0}^{20} |C_j| |r_j|^2 = 384$. (Equivalently, with the total-class count $M_{ij,k} = |\{(x, y) \in C_i \times C_j : xy \in C_k\}| = |C_k| N_{ij,k}$, the right-hand side is $r_0 \sum_k M_{ij,k} r_k$.) Verifying distinctness, all $21^3 = 9{,}261$ identities in $\mathbb{Z}[X]/(X^4+1)$, and all $441$ weighted row and $441$ column orthogonality relations certifies the entire $21 \times 21$ character table (degree multiset $1^2, 2^3, 3^6, 4^5, 6^3, 8^2$ in all four cases).

Each of the four groups admits a minimal five-row obstruction $(A, B, C, D, E)$ of degrees $(4, 4, 3, 2, 2)$ whose distinct vanishing subsets across all $21$ columns are
\[
\varnothing, \quad AB, \quad ABD, \quad ABE, \quad ADE, \quad BDE, \quad C.
\]
Any column hitting $C$ misses $\{A, B, D, E\}$, while no single column hits all four of $A, B, D, E$; hence $h(G) \ge 3$ (exhaustive subset checking confirms $0$ obstructions of size $\le 4$ and exactly $48$ inclusion-minimal $5$-row obstructions per group). Each group also admits $208$ distinct $3$-column covers of all $19$ nonlinear rows, so $h(G) = 3$. Independently of character tables, a product of uniform class measures $\mu_{C_i} * \mu_{C_j}$ is uniform on a single coset of $G'$ if and only if every nonlinear irreducible character vanishes on $C_i$ or $C_j$ (for this classical class-product characterization see Navarro [10, Corollary 4.14] and its recent use in Velmurugan [11, Lemma 2.2 and Eq. (2.2)]); direct elementwise counting of all $231$ unordered class pairs (with repetition) rejects every pair in all four witnesses.

Defining the table digest as the SHA-256 of the compact ASCII JSON encoding (no spaces, no trailing newline) of the canonically ordered $21 \times 21 \times 8$ integer array (emitted one group per line by the companion verifier `--tables`), the four groups have exact certificate parameters:

| SmallGrp ID | Degree | Verified $3$-Column Cover ($0$-indexed) | Five-Row Obstruction $(A,B,C,D,E)$ | Compact JSON $21\times 21\times 8$ SHA-256 |
|---|---:|---|---|---|
| `(384, 18124)` | 24 | `(1, 2, 3)` | `(11, 13, 5, 2, 3)` | `0b17b1bb0df960244f6d504b0977e323099efcfc1f23ed6b8f8d65e3d25aa84b` |
| `(384, 18125)` | 32 | `(1, 2, 3)` | `(11, 13, 5, 2, 3)` | `080e476c7b00bcaf9a5215ce589e5710495b8cb66491adbccd686913489d5258` |
| `(384, 18126)` | 24 | `(1, 2, 3)` | `(11, 13, 5, 2, 3)` | `1ae297519926652893e2dc75affee5593a2884aaa179245524ba23efd79826b4` |
| `(384, 18127)` | 16 | `(1, 2, 3)` | `(12, 14, 5, 2, 3)` | `405eb0d67756c5090417ba925ef11b1cef51f0101bd663f42688bd8168f239d3` |

### 4.3 Full Census Across Orders $1 \le n \le 511$

Every group of order $1 \le n \le 511$ in GAP 4.14.0 / SmallGrp 1.4.1 (`92,804` groups total) was classified without pruning: abelian groups have $h = 0$; by column orthogonality $\sum_{\chi(1)>1} |\chi(x)|^2 = |C_G(x)| - |G/G'|$, nonabelian groups have $h = 1$ if and only if some conjugacy class has size $|G'|$; remaining groups are tested over all class pairs and triples via exact character tables. No group of order $\le 511$ has $h \ge 4$:

| Orders | Total Groups | $h = 0$ | $h = 1$ | $h = 2$ | $h = 3$ | $h \ge 4$ |
|---|---:|---:|---:|---:|---:|---:|
| $1 \le n \le 383$ | 67,424 | 760 | 59,884 | 6,761 | 19 | 0 |
| $n = 384$ | 20,169 | 15 | 17,790 | 2,360 | 4 | 0 |
| $385 \le n \le 511$ | 5,211 | 255 | 4,390 | 547 | 19 | 0 |

All $19 + 19 = 38$ groups with $h = 3$ outside order $384$ are nonsolvable (with SmallGrp IDs at orders 60: 5; 120: 5, 35; 168: 42; 180: 19; 240: 89, 90, 92, 93, 94, 190; 300: 22; 336: 114, 208, 209; 360: 51, 118, 121, 122; 420: 13; 480: 218–222, 946, 949, 950, 954–960, 1187; 504: 156, 157), while all $4$ at order $384$ are solvable. Combining this census with $P_{2,5}$ of order $32768$ places the unrestricted smallest order of a finite group failing $\mathcal{H}_3$ in $[512, 32768]$.

The census is directly reproducible in GAP 4.14.0 with SmallGrp 1.4.1 via the following loop:

```gap
LoadPackage("smallgrp");;
Hit := function(g)
  local c,z,r,p,q,t,full;
  if IsAbelian(g) then return 0; fi;
  c := ConjugacyClasses(g);
  if Size(DerivedSubgroup(g)) in List(c, Size) then return 1; fi;
  r := Filtered(Irr(g), x -> x[1] > 1);
  full := [1..Length(r)];
  z := Set(List([1..Length(c)], j -> Filtered(full, i -> r[i][j] = 0)));
  for p in z do for q in z do
    if Union(p, q) = full then return 2; fi;
  od; od;
  for p in z do for q in z do for t in z do
    if Union(p, q, t) = full then return 3; fi;
  od; od; od;
  return 4;
end;;
for n in [1..511] do for j in [1..NumberSmallGroups(n)] do
  g := SmallGroup(n, j); h := Hit(g); sol := 0;
  if IsSolvableGroup(g) then sol := 1; fi;
  Print(n, ".", j, " ", h, " ", sol, "\n");
od; od;
```

## References

1. M. L. Lewis, L. Morotti, E. Pacifici, L. Sanus, and H. P. Tong-Viet, *On common zeros of characters of finite groups*, Algebras and Representation Theory **28** (2025), 395–406 (DOI: 10.1007/s10468-025-10320-1; arXiv:2409.14811), Conjecture 1 and Remark 4.1. (The later paper arXiv:2603.25407v1 is not the published source of this conjecture; the conjecture appears there only in uncompiled text after `\end{document}`.)
2. T. Wilde, *Supports of irreducible characters of $p$-groups*, arXiv:1307.5780, introduction, p. 2 (after Theorem B).
3. N. Gavioli, A. Mann, and V. Monti, *The breadth-degree type of a finite $p$-group*, J. Algebra **593** (2022), 184–206 (DOI: 10.1016/j.jalgebra.2021.11.009; arXiv:1809.04308, Section 4, p. 9, group $F_{b+1}$).
4. I. M. Bride, *Second nilpotent BFC groups*, J. Austral. Math. Soc. **11** (1970), 9–18 (DOI: 10.1017/S1446788700005905), Theorem A(1)–(2).
5. J. Wiegold, *Groups with boundedly finite classes of conjugate elements*, Proc. Roy. Soc. London Ser. A **238** (1957), 389–401 (DOI: 10.1098/rspa.1957.0007).
6. J. Wiegold, *Commutator subgroups of finite $p$-groups*, J. Austral. Math. Soc. **10** (1969), 480–484 (DOI: 10.1017/S1446788700007758).
7. M. R. Vaughan-Lee, *Breadth and commutator subgroups of $p$-groups*, J. Algebra **32** (1974), 278–285 (DOI: 10.1016/0021-8693(74)90138-0).
8. A. Skutin, *Proof of a conjecture of Wiegold*, arXiv:1804.01745, Theorem 1.1.
9. H. U. Besche, B. Eick, and E. A. O'Brien, *The Small Groups Library* (GAP 4.14.0, SmallGrp 1.4.1), https://www.gap-system.org/Packages/smallgrp.html.
10. G. Navarro, *Character Theory and the McKay Conjecture*, Cambridge Studies in Advanced Mathematics **175**, Cambridge University Press, 2018, Corollary 4.14.
11. S. Velmurugan, *On the vanishing of characters of symmetric groups*, arXiv:2505.10509, Lemma 2.2 and Eq. (2.2).

# Orbit Strata of a Projected Nilpotent Plane

## Abstract

Let $G$ be a simple algebraic group over $\mathbb{C}$ with Lie algebra $\mathfrak{g}$, let $H \subsetneq G$ be a connected proper reductive subgroup with Lie algebra $\mathfrak{h}$, and write $\mathfrak{g} = \mathfrak{h} \oplus \mathfrak{h}^\perp$ for the Killing-orthogonal decomposition. A pair $(H, \mathcal{O})$ with $\mathcal{O} \subset \mathfrak{g}$ a nonzero nilpotent orbit is *good* if $\overline{\mathcal{O}} \cap \mathfrak{h}^\perp = \{0\}$ (property $(P_1)$ of Panyushev [1]). For any element $e = a + b$ ($a \in \mathfrak{h}$, $b \in \mathfrak{h}^\perp$) in the unique dense $H$-orbit $\Omega \subset \mathcal{O}$, the components $a$ and $b$ commute and span a commutative nilpotent plane $\mathcal{P} = \langle a, b \rangle \subset \mathfrak{g}$. Addressing the open problem posed in [1, §6.3], we determine the exact ambient $G$-orbit of **every** nonzero direction in $\mathcal{P}$ across the entire classification of good pairs ([1, Tables 1 and 2]), including all minimal and nonminimal cases, the exact locations of all exceptional directions, the complete $k \ge 4$ symplectic exclusion, a fixed-coordinate triality dictionary for $\mathrm{Spin}(7) \subset \mathrm{SO}(8)$, and exact polynomial minor certificates in a unified folded $D_4$ matrix model that require no parameter sampling.

---

## 1. Scope, Admissible Ranges, and Attribution of Prior Inputs

Throughout, the ground field is $\mathbb{C}$. Embeddings $H \subset G$ are understood up to conjugacy or diagram automorphism as specified in [1, Tables 1 and 2]. For a simple ambient classical group in the classification tables, the admissible ranges are $N \ge 5$ for $\mathrm{SO}(N)/\mathrm{SO}(N-1)$ (since $\mathrm{SO}(2) \subset \mathrm{SO}(3)$ is not good and $\mathrm{SO}(4)$ is not simple) and $n \ge 2$ for $\mathrm{SL}(2n)/\mathrm{Sp}(2n)$ (since $\mathrm{SL}(2)/\mathrm{Sp}(2)$ is not proper); note the low-rank isomorphism $\mathrm{SO}(6)/\mathrm{SO}(5) \cong \mathrm{SL}(4)/\mathrm{Sp}(4)$ and that $k=1$ in the orthogonal square-zero family is minimal and belongs to Table 1 rather than Table 2.

We rely on the classification of good pairs, the dense-orbit and finite-projection theorems, and the partial orbit-set results established in Panyushev [1]:
- **Classification and general properties** ([1, Theorems 3.9, 3.11, 3.13, 4.6; Propositions 3.15(i), 4.7; Tables 1 and 2]): for every good pair $(H, \mathcal{O})$, there is a **unique** open dense $H$-orbit $\Omega \subset \mathcal{O}$; for $e = a + b \in \Omega$, we have $[a, b] = 0$, the intersection $(G \cdot a) \cap \mathcal{P}$ is dense in the plane $\mathcal{P} = \langle a, b \rangle$, and the projected open $H$-orbit $\mathcal{O}' = H \cdot a$ satisfies $\dim \mathcal{O}' = \dim \mathcal{O}$.
- **Previously established plane/orbit facts** (explicitly attributed to prior work, not claimed as new):
  1. In the five symmetric minimal pairs (Rows 1--5 of Table 1, as well as the $k=2$ case of Row 11), Panyushev [1, Remark 3.16 and Lemma 6.3] already identifies the two minimal lines $e$ and $\sigma(e) = a - b$ and proves that $\mathcal{P} \setminus \{0\}$ meets exactly two $G$-orbits; Remark 3.16 likewise notes uniqueness of the minimal line in the non-symmetric minimal Rows 6--10.
  2. For nonminimal inputs, [1, Proposition 6.2] already identifies the orbit of the pure $b$-direction ($\lambda = 0$), and the discussion after [1, Example 4.9] already notes that the defining reflection $\sigma$ exchanges the two very-even $\mathrm{SO}(4k)$-labels when $m = 0$.
  3. In Row 11 ($\mathrm{Sp}(2n) / \prod_{i=1}^k \mathrm{Sp}(2n_i)$), [1, §6.3] already detects the rank-$(k-1)$ orbit $Q(k-1)$ (which determines the full orbit *set* for $k=3$); in Row 9 ($G_2 / A_2$), [1, §6.3] already detects the eight-dimensional short-root intermediate orbit $\tilde A_1$, determining the full orbit set.
  4. For the closed regular subgroup $A_1 C_3 \subset F_4$, the orbit fusion identifying the $C_3$ natural-module partitions $[2, 1^4]$, $[2^2, 1^2]$, $[2^3]$ (with trivial $A_1$-component) with the $F_4$ nilpotent orbits $A_1$, $\tilde A_1$, and $A_1 + \tilde A_1$ is already tabulated in Thomas [2, Theorem 1 and Table 5.4] (however, [2] does not construct the long-root $D_4$ Killing-projection pencil or locate its exceptional parameter).
  5. Classical shared-orbit origins appear in Levasseur--Smith [3] (with its corrigendum on dimension arguments) and Brylinski--Kostant [4], while symmetric minimal projections were studied earlier by Panyushev [5].
- **New contributions of the present paper**: locating the exact exceptional parameters $t \in \mathbb{P}^1(\mathbb{C})$ across all rows; excluding all remaining intermediate ranks $2, \dots, k-2$ for general $k \ge 4$ in $\mathrm{Sp}(2n)$; proving uniform rank-constancy along $\lambda \ne 0$ in the nonminimal orthogonal series; proving the $F_4/D_4$ Killing-projection pencil stratification via the $I + tJ$ shear slice; supplying a fixed-coordinate $\mathrm{SO}(8)$ triality dictionary following [1, Lemma 4.4(ii)]; and certifying the entire complex pencil of all five non-symmetric folded rows via exact polynomial minor pairs and square-block determinants without parameter sampling.

### Open-Orbit Dimension Certification

To reduce an entire row to a single explicit representative $e = a + b$, suppose we exhibit $e \in \mathcal{O}$ whose Killing-orthogonal projection $a = \operatorname{pr}_{\mathfrak{h}}(e)$ lies in the tabulated open projected $H$-orbit $\mathcal{O}'$ (with $\dim \mathcal{O}' = \dim \mathcal{O}$). Since the projection is $H$-equivariant, $H_e \subseteq H_a$, yielding an $H$-equivariant surjection $H \cdot e \twoheadrightarrow H \cdot a = \mathcal{O}'$. Therefore
$$
\dim \mathcal{O} \;\ge\; \dim(H \cdot e) \;\ge\; \dim(H \cdot a) \;=\; \dim \mathcal{O},
$$
forcing $\dim(H \cdot e) = \dim \mathcal{O}$ with zero-dimensional (finite) fibers. Because $\mathcal{O}$ is irreducible (a homogeneous image of the connected group $G$) and every algebraic group orbit $H \cdot e$ is locally closed, $H \cdot e$ is open and dense in $\mathcal{O}$; since two disjoint nonempty open subsets of an irreducible variety cannot exist, $H \cdot e = \Omega$. Note that one must verify **both** $e \in \mathcal{O}$ and $a \in \mathcal{O}'$ (avoiding the general-cone projection pitfall noted in the corrigendum to [3]). Equivariance then transports the entire **parameterized** pencil—including the exact locations of all exceptional directions—uniformly across all of $\Omega$.

For nonzero points of $\mathcal{P} = \langle a, b \rangle$, write $X = \lambda a + \mu b$. Since nonzero scalar multiplication preserves every complex nilpotent orbit (via $\mathfrak{sl}_2$-triples), when $\lambda \ne \mu$ we normalize to $a + t e$ with
$$
t \;=\; \frac{\mu}{\lambda - \mu} \in \mathbb{C},
$$
while $t = \infty$ corresponds to $\lambda = \mu$ (the line $\mathbb{C} e$) and $t = -1$ corresponds to $\lambda = 0$ (the line $\mathbb{C} b$). Classical orbits are labeled by Jordan partitions on the ambient natural module (with exponents denoting multiplicities), and exceptional orbits by standard Bala--Carter labels.

---

## 2. Complete Direction-by-Direction Classification

### Theorem 1 (Minimal Symmetric Pairs: [1, Table 1, Rows 1--5])
For each symmetric minimal good pair below (with admissible ranges $N \ge 5$ and $n \ge 2$), the two lines $\lambda = \pm \mu$ ($t = \infty$ and $t = -1/2$) lie in the minimal orbit $\mathcal{O}$; every other nonzero direction in $\mathcal{P}$ lies in the indicated generic orbit.

| Table 1 Row | Ambient $G$ | Subgroup $H$ | Generic Orbit ($\lambda \ne \pm \mu$) |
|---|---|---|---|
| 1.1 | $F_4$ | $B_4$ | short-root orbit $\tilde A_1$ ($\dim 22$) |
| 1.2 | $E_6$ | $F_4$ | $2A_1$ ($\dim 32$) |
| 1.3 | $\mathrm{SO}(N)$ ($N \ge 5$ odd) | $\mathrm{SO}(N-1)$ | $(3, 1^{N-3})$ |
| 1.4 | $\mathrm{SO}(N)$ ($N \ge 6$ even) | $\mathrm{SO}(N-1)$ | $(3, 1^{N-3})$ |
| 1.5 | $\mathrm{SL}(2n)$ ($n \ge 2$) | $\mathrm{Sp}(2n)$ | $(2^2, 1^{2n-4})$ |

### Theorem 2 (Non-Symmetric Finite Rows: [1, Table 1, Rows 6--10 & Table 2(ii)])
In each row below, every nonzero direction $t \in \mathbb{P}^1(\mathbb{C})$ lies in the generic orbit except at $t = \infty$ (the input orbit) and the explicitly listed finite exceptional parameters $t$.

| Row | Ambient / Subgroup | Input at $t = \infty$ | Generic Class | Finite Exceptional $t : \text{Class}$ |
|---|---|---|---|---|
| 1.6 | $\mathrm{SO}(7) / G_2$ | $(2^2, 1^3)$ | $(3, 2^2)$ | $-1/3 : (3, 1^4)$ |
| 1.7 | $\mathrm{SO}(9) / \mathrm{Spin}(7)$ ($8_{\mathrm{spin}} \oplus 1$) | $(2^2, 1^5)$ | $(3, 2^2, 1^2)$ | $-1/3 : (2^4, 1)$ |
| 1.8 | $F_4 / D_4$ (long roots) | long-root $A_1$ ($\dim 16$) | $A_1 + \tilde A_1$ ($\dim 28$) | $-1/3 : \tilde A_1$ ($\dim 22$) |
| 1.9 | $G_2 / \mathrm{SL}(3)$ (long roots) | long-root $A_1$ ($\dim 6$) | $G_2(a_1)$ ($\dim 10$) | $-1/4 : \tilde A_1$ ($\dim 8$) |
| 1.10 | $\mathrm{SO}(8) / G_2$ ($7 \oplus 1$) | $(2^2, 1^4)$ | $(3^2, 1^2)$ | $-1/4 : (3, 2^2, 1)$ |
| 2.ii | $\mathrm{SO}(7) / G_2$ (nonminimal) | $(3, 1^4)$ | $(3^2, 1)$ | $-1 \text{ and } -1/3 : (3, 2^2)$ |

### Theorem 3 (Symplectic Product Series: [1, Table 1, Row 11])
Let $G = \mathrm{Sp}(2n)$ and $H = \prod_{i=1}^k \mathrm{Sp}(2n_i)$ ($k \ge 2$, $n_i \ge 1$, $\sum n_i = n$) acting on mutually orthogonal symplectic summands, with minimal input $\mathcal{O} = Q(1)$, where $Q(r) = (2^r, 1^{2n-2r})$. Then the nonzero strata of $\mathcal{P}$ are **precisely**:
- $t = \infty$ ($\lambda = \mu$): $Q(1)$;
- $t = -1/k$ ($\lambda + (k-1)\mu = 0$): $Q(k-1)$;
- all other $t \in \mathbb{C} \setminus \{-1/k\}$: $Q(k)$.

In particular, for $k = 2$ (symmetric) the plane meets exactly two nonzero orbits ($Q(1)$ at $t = \infty, -1/2$ and $Q(2)$ elsewhere), whereas for every $k \ge 3$ it meets **exactly three** nonzero orbits, and no intermediate rank $2 \le r \le k-2$ ever occurs.

### Theorem 4 (Nonminimal Orthogonal Series: [1, Table 2(i)])
Let $G = \mathrm{SO}(N)$ with $N = 4k + m$ ($k \ge 2$, $m \ge 0$), standard $H = \mathrm{SO}(N-1)$, and nonminimal input $\mathcal{O}$ of partition $(2^{2k}, 1^m)$ (fixing one of the two very-even $\mathrm{SO}(4k)$-orbits when $m = 0$). Then the nonzero strata of $\mathcal{P}$ are **precisely**:
- $\lambda = 0$ ($t = -1$): $(3, 1^{N-3})$;
- $\lambda = \mu$ ($t = \infty$): the chosen input orbit $(2^{2k}, 1^m)$;
- $\lambda = -\mu$ ($t = -1/2$): $(2^{2k}, 1^m)$, carrying the **opposite** very-even $\mathrm{SO}(4k)$-label when $m = 0$;
- all other directions ($\lambda \ne 0, \pm \mu$): $(3, 2^{2k-2}, 1^{m+1})$.

Thus the plane meets exactly three nonzero $G$-orbits when $m > 0$ and exactly four when $m = 0$.

### Fixed-Coordinate $\mathrm{SO}(8)$ Triality Dictionary ([1, Lemma 4.4(ii)])
In $G = \mathrm{SO}(8)$ with a **fixed** $8$-dimensional vector module $V$, denote by $E_V, E_+, E_-$ the three minimal-cover orbits having partition $(3, 1^5)$ on $V$, $S_+$, and $S_-$ respectively, and $(2^4)$ on the other two $8$-dimensional modules. Let $\mathrm{B}_3^{(j)} \subset \mathrm{SO}(8)$ ($j \in \{V, +, -\}$) be the fixed subalgebra of the $D_4$ diagram involution fixing node $j$ and swapping $\{i, l\}$. Then triality transports Theorem 1 (Row 1.4) and Theorem 4 ($k=2, m=0$) as follows (noting that triality does **not** preserve the square-zero property on the fixed vector module $V$):
- **Minimal input** $(2^2, 1^4)$ in $\mathrm{B}_3^{(j)}$: minimal at $\lambda = \pm \mu$, and $E_j$ at all other nonzero directions.
- **Nonminimal input** ($E_i$ or $E_l$, the two good nonminimal inputs for $\mathrm{B}_3^{(j)}$): the chosen input at $\lambda = \mu$, the swapped class ($E_l$ or $E_i$) at $\lambda = -\mu$, $E_j$ at $\lambda = 0$, and the triality-invariant orbit $(3, 2^2, 1)$ at all other directions. In particular, for either spin embedding $\mathrm{Spin}(7) \subset \mathrm{SO}(8)$ ($j \in \{+, -\}$) viewed on the fixed vector module $V$, the good nonminimal inputs are $(3, 1^5)$ and one very-even orbit (not both very-even orbits).

---

## 3. Proofs for Symmetric Minimal Pairs, Symplectic Products, and $F_4/D_4$

### Proof of Theorem 1
For any symmetric pair with defining involution $\sigma$, $\sigma(e) = a - b \in \mathcal{O}$ yields a second minimal line $\lambda = -\mu$ alongside $\lambda = \mu$. By [1, Remark 3.16 and Lemma 6.3], $\mathcal{P} \setminus \{0\}$ meets only the minimal orbit and the generic saturation orbit of $a$. By [1, Proposition 3.15(i)] (the minimal orbit closure is cut out by quadrics), three distinct minimal lines in $\mathcal{P}$ would force $\mathcal{P} \subseteq \overline{\mathcal{O}}$, contradicting that the generic orbit $G \cdot a$ is strictly larger. Hence $\lambda = \pm \mu$ is the complete exceptional locus. $\square$

### Proof of Theorem 3
Let $\omega$ be the alternating form on $V = \bigoplus_{i=1}^k V_i$. A minimal nilpotent element in $\mathfrak{sp}(V)$ has the form $e = v \, \omega(v, -)$ for a nonzero vector $v = \sum_{i=1}^k v_i$. Its Killing-orthogonal projection to $\mathfrak{h} = \bigoplus_i \mathfrak{sp}(V_i)$ is $a = \sum_{i=1}^k v_i \, \omega(v_i, -)$. Since each factor $\mathrm{Sp}(V_i)$ acts transitively on $V_i \setminus \{0\}$, the condition $v_i \ne 0$ for all $i$ cuts out the single dense orbit $\Omega$. Since $\omega(v_i, v_j) = 0$ for all $i, j$ (orthogonal summands and alternating $\omega$), all pairwise products of the rank-one operators $v_i \omega(v_j, -)$ vanish; hence $X^2 = 0$ identically on $\mathcal{P}$. Moreover, the $k$ vectors $v_1, \dots, v_k$ are linearly independent and the $k$ covectors $\omega(v_1, -), \dots, \omega(v_k, -)$ are linearly independent. Writing $X = \lambda a + \mu b = (\lambda - \mu) a + \mu e$, its action in this basis is represented by the $k \times k$ symmetric matrix
$$
M(\lambda, \mu) \;=\; (\lambda - \mu) I_k + \mu \mathbf{1}\mathbf{1}^t,
$$
whose eigenvalues are $\lambda - \mu$ (multiplicity $k - 1$) and $\lambda + (k - 1)\mu$ (multiplicity $1$). Hence $\operatorname{rank} X = 1$ precisely when $\lambda = \mu$ ($t = \infty$), $\operatorname{rank} X = k - 1$ precisely when $\lambda + (k - 1)\mu = 0$ ($t = -1/k$, distinct from $t = \infty$ since $k \ge 2$), and $\operatorname{rank} X = k$ otherwise. Because $X^2 = 0$ and square-zero nilpotent orbits in $\mathfrak{sp}(2n)$ are uniquely determined by their rank, this gives the full stratification. $\square$

### Proof of Row 1.8 ($F_4 / D_4$)
In standard orthonormal coordinates on $\mathbb{R}^4$, the roots of $F_4$ are the 24 long roots $\pm \varepsilon_i \pm \varepsilon_j$ ($i < j$) and the 24 short roots $\pm \varepsilon_i$, $\frac{1}{2}(\pm \varepsilon_1 \pm \varepsilon_2 \pm \varepsilon_3 \pm \varepsilon_4)$. Set
$$
L_1 = \varepsilon_1 + \varepsilon_2, \qquad L_2 = \varepsilon_1 - \varepsilon_2, \qquad L_3 = \varepsilon_3 + \varepsilon_4.
$$
Their real span is the hyperplane $x_3 = x_4$. The intersection of the $F_4$ root system with $\operatorname{span}_{\mathbb{R}}(L_1, L_2, L_3)$ consists of the 6 long roots $\pm L_i$ and the 12 short roots $\frac{1}{2}(\pm L_i \pm L_j)$ ($i < j$), forming a **closed regular subsystem of type $C_3$** (note that the three mutually orthogonal long root spaces alone generate only $A_1^3$; the $C_3$ subsystem arises by intersecting the full $F_4$ root system with their real span). Identify this $C_3$ with $\mathfrak{sp}(6)$ so that $L_1, L_2, L_3$ are the positive long diagonal roots of the upper-right $3 \times 3$ symmetric shear block $N(B) = \left(\begin{smallmatrix}0 & B \\ 0 & 0\end{smallmatrix}\right)$ ($B = B^t$).

Take $e = N(J)$ where $J = \mathbf{1}\mathbf{1}^t$; since $\operatorname{rank} J = 1$, $e$ is conjugate inside $\mathrm{Sp}(6)$ to a long-root vector of $C_3$, hence lies in the long-root minimal orbit $A_1$ of $F_4$. Different root spaces pair trivially under the Killing form unless their roots are negatives, so Killing-orthogonal projection onto the long-root subalgebra $\mathfrak{d}_4$ deletes the off-diagonal short-root entries of $B$ and yields $a = N(I_3)$, the sum of root vectors for $L_1, L_2, L_3$. On the $8$-dimensional vector module of $D_4$, $\varepsilon_1 \pm \varepsilon_2$ act on a $4$-space with partition $(3, 1)$ while $\varepsilon_3 + \varepsilon_4$ acts on the complementary $4$-space with partition $(2, 2)$, giving the non-very-even partition $(3, 2^2, 1)$—precisely the tabulated open projected $D_4$-orbit in [1, Table 1, Row 8]. By the open-orbit dimension criterion, $e \in \Omega$.

On the pencil, $a + t e = N(I_3 + t J)$. The $3 \times 3$ symmetric matrix $I_3 + t J$ has eigenvalues $1, 1, 1 + 3t$, hence rank $3$ for $t \notin \{-1/3, \infty\}$, rank $2$ at $t = -1/3$, and rank $1$ at $t = \infty$. Over $\mathbb{C}$, the Levi action $B \mapsto P B P^t$ ($P \in \mathrm{GL}_3(\mathbb{C})$) classifies symmetric shear blocks solely by rank:
- Rank $1$: long-root orbit $A_1$ ($\dim 16$);
- Rank $2$: congruent to the $2 \times 2$ off-diagonal unit symmetric block (zero diagonal), which is a single **short-root** vector $\frac{1}{2}(L_1 + L_2) = \varepsilon_1$, hence $\tilde A_1$ ($\dim 22$);
- Rank $3$: congruent to $I_3$, giving the generic saturation orbit $A_1 + \tilde A_1$ ($\dim 28$).

(This orbit identification agrees with the $A_1 C_3 \subset F_4$ fusion table in Thomas [2, Theorem 1 and Table 5.4], where $[2, 1^4], [2^2, 1^2], [2^3]$ fuse to $A_1, \tilde A_1, A_1 + \tilde A_1$, respectively.) Restricting the same construction to the two coordinates $L_1, L_3$ likewise gives a direct rank-$2$ model for Row 1.1 ($F_4 / B_4$), whose off-diagonal half-sum root lies outside $B_4$. $\square$

---

## 4. Proof of Theorem 4 (Nonminimal Orthogonal Series)

Let $V = W \oplus \mathbb{C} z$ be an orthogonal decomposition with $(z, z) = 1$, so $\mathfrak{h} = \mathfrak{so}(W) \cong \mathfrak{so}(N-1)$. Write
$$
a = \begin{pmatrix} A & 0 \\ 0 & 0 \end{pmatrix}, \qquad
b = \begin{pmatrix} 0 & u \\ -u^\flat & 0 \end{pmatrix}, \qquad
X = \lambda a + \mu b = \begin{pmatrix} \lambda A & \mu u \\ -\mu u^\flat & 0 \end{pmatrix},
$$
where $A \in \mathfrak{so}(W)$ and $u^\flat = (u, -)$. Because the input $e = a + b$ satisfies $e^2 = 0$, the block equations give $A u = 0$, $u^\flat A = 0$, $(u, u) = 0$, and $A^2 = u u^\flat$. By [1, Table 2(i)], the projected orbit of $A$ on $W$ has partition $(3, 2^{2k-2}, 1^m)$, so $\operatorname{rank} A = 2k$, $\operatorname{rank} A^2 = 1$, $u \ne 0$, and $\operatorname{im} A^2 = \mathbb{C} u \subset \operatorname{im} A$.

- If $\lambda \ne 0$, choose $v \in W$ with $A v = u$. Skew-symmetry of $A$ gives $(u, v) = (Av, v) = 0$ and $u^\flat = -v^\flat A$. Subtracting $(\mu / \lambda)$ times the column combination $v$ in the $W$-columns from the last column clears the last column, while the last row equals $(\mu / \lambda) v^\flat$ times the $W$-rows (with zero scalar entry in the bottom-right corner since $(Av, v) = 0$). Consequently $\operatorname{rank} X = \operatorname{rank} A = 2k$ for **every** $\lambda \ne 0$, independent of $\mu$. Direct multiplication yields
  $$
  X^2 = \begin{pmatrix} (\lambda^2 - \mu^2) u u^\flat & 0 \\ 0 & 0 \end{pmatrix}, \qquad X^3 = 0.
  $$
  Hence for $\lambda = \pm \mu$ ($\lambda \ne 0$) we get $X^2 = 0$ and $\operatorname{rank} X = 2k$, giving partition $(2^{2k}, 1^m)$; for $\lambda \ne 0, \pm \mu$ we get $\operatorname{rank} X = 2k$, $\operatorname{rank} X^2 = 1$, $X^3 = 0$, giving partition $(3, 2^{2k-2}, 1^{m+1})$.
- If $\lambda = 0$ and $\mu \ne 0$, then $X = \mu b$ has $\operatorname{rank} X = 2$, $\operatorname{rank} X^2 = 1$ (since $b^2 = \operatorname{diag}(-u u^\flat, 0)$), and $X^3 = 0$, giving partition $(3, 1^{N-3})$ (matching [1, Proposition 6.2]).
- For the very-even labels when $m = 0$ ($N = 4k$), the reflection $\sigma \in \mathrm{O}(V)$ fixing $W$ and sending $z \mapsto -z$ has determinant $-1$ and conjugates $e = a + b$ to $a - b$. Thus $\lambda = \mu$ and $\lambda = -\mu$ lie in **opposite** $\mathrm{SO}(4k)$-orbits of partition $(2^{2k})$, as already noted after [1, Example 4.9], whereas all other partitions in the pencil are unsplit. $\square$

---

## 5. Unified Folded $D_4$ Model and Exact Minor Certificates for Theorem 2

Work inside the $9$-dimensional quadratic space $V_9$ with ordered basis
$$
p_1, p_2, p_3, p_4, q_1, q_2, q_3, q_4, z \qquad (\text{indices } 0, 1, \dots, 8),
$$
with nonzero pairings $(p_i, q_i) = (q_i, p_i) = 1$ and $(z, z) = 1$. Write $U(u, v) = u v^\flat - v u^\flat \in \mathfrak{so}(V_9)$, and set
$$
d_1 = U(p_1, q_2), \quad d_2 = U(p_2, q_3), \quad d_3 = U(p_3, q_4), \quad d_4 = U(p_3, p_4),
$$
$$
R = U(p_1, q_3), \qquad Z = U(p_4, z), \qquad S = d_1 + d_3 + d_4,
$$
$$
T = d_1 + d_3 + d_4 + U(p_1, p_4) + U(p_1, q_4) + U(p_2, p_3).
$$
The matrices $d_1, d_2, d_3, d_4$ are positive simple root vectors of $\mathfrak{so}(z^\perp) \cong D_4$. The pinned diagram automorphisms fix $d_2$ and permute $\{d_1, d_3, d_4\}$: swapping $d_3 \leftrightarrow d_4$ (induced by $p_4 \leftrightarrow q_4$) fixes standard $B_3 = \mathfrak{so}(7)$ acting on $(p_4 - q_4)^\perp \cap z^\perp$; the conjugate swap $d_1 \leftrightarrow d_3$ fixes the spin $\mathrm{Spin}(7) \subset \mathrm{SO}(8)$ acting by $8_{\mathrm{spin}}$ on $z^\perp$; the full $S_3$-fixed subalgebra is folded $G_2$; and the long-root $A_2 \subset G_2$ consists of the $G_2$ Cartan together with the six $S_3$-fixed $D_4$ root spaces. Because pinned diagram automorphisms are Killing isometries, Killing-orthogonal projection onto a fixed subalgebra is the group average (after first discarding the $z$-row and column when projecting from $\mathfrak{so}(9)$ to $\mathfrak{so}(8)$).

Write $C_W(v) = \exp(W) v \exp(-W)$; every exponential below truncates at second order. Put $A = D a$ (scaled Killing projection):

| Row | Case | Input $e$ | $D$ | Scaled Projection $A = D a$ |
|---|---|---|---:|---|
| 1 | $\mathrm{SO}(7) / G_2$, minimal | $d_1$ | $3$ | $S = d_1 + d_3 + d_4$ |
| 2 | $\mathrm{SO}(9) / \mathrm{Spin}(7)$, minimal | $C_Z(d_3) = U(p_3, q_4 - z - p_4/2)$ | $2$ | $d_1 + d_3 - d_4$ |
| 3 | $G_2 / \mathrm{SL}(3)$, minimal | $C_S(d_2)$ | $1$ | $d_2 - U(p_1, p_3)$ |
| 4 | $\mathrm{SO}(8) / G_2$, minimal | $C_R(d_3)$ | $3$ | $T$ |
| 5 | $\mathrm{SO}(7) / G_2$, nonminimal | $C_R(d_3 + d_4)$ | $3$ | $2T$ |

### Verification of $e \in \Omega$
In Row 2, removing the $z$-row and column from $C_Z(d_3)$ gives the truncated projection $d_3 - \frac{1}{2} d_4$, whose average under the $(1, 3)$ diagram swap is $\frac{1}{2}(d_1 + d_3 - d_4)$, hence $A = d_1 + d_3 - d_4$ with $D = 2$. In Rows 4 and 5, $[R, d_3] = U(p_1, q_4) = [[d_1, d_2], d_3]$, whose $S_3$-orbit sums to $U(p_1, p_4) + U(p_1, q_4) + U(p_2, p_3)$, giving $T$ and $2T$; moreover $R$ fixes $p_4 - q_4$ and $z$, so $C_R$ conjugates inside the standard $\mathrm{SO}(7)$. In Row 3, retaining the $S_3$-fixed $D_4$ root spaces in $C_S(d_2)$ yields $d_2 - U(p_1, p_3)$. Direct multiplication checks $[A, e] = 0$ in all five rows.

The inputs in Rows 1--4 are conjugates of single long-root vectors (hence minimal), while $d_3 + d_4$ in Row 5 is a short-root vector of $\mathfrak{so}(7)$ with $7$-module partition $(3, 1^4)$. For the projected classes:
- The five nilpotent classes of $G_2$ have distinct $7$-module partitions $(1^7), (2^2, 1^3), (3, 2^2), (3^2, 1), (7)$ (zero, long, short, subregular, regular); hence $A$ lies in the short-root class in Row 1 and in the subregular class in Rows 4 and 5.
- In Row 3, $A$ acts on the $7$-module $3 \oplus 3^* \oplus 1$ of $A_2$ with two Jordan blocks of size $3$, so $A$ is regular nilpotent in $A_2$.
- In Row 2, relabeling the fixed outer node $4$ to the vector node transforms $A$ to $d_3 + d_4 - d_1$, whose $7$-module vector partition is $(3, 2^2)$ (orbit dimension $12 = \dim \mathcal{O}_{\min}(\mathfrak{so}_9)$).

By the open-orbit dimension criterion of §1, $e \in \Omega$ in every row.

### Exact Polynomial Minor and Square-Block Certificates (All $t \in \mathbb{C}$)
Set $Y(t) = A + t D e$. Since $(G \cdot A) \cap \mathcal{P}$ is dense in $\mathcal{P}$ and $\operatorname{rank} A = 4$, $A^3 = 0$, we have $\operatorname{rank} Y(t) \le 4$ and $Y(t)^3 \equiv 0$ identically on $\mathbb{C}$ (independently certified by all $5 \times 5$ minors vanishing identically in $\mathbb{Q}[t]$). In the table below, digit strings denote $0$-indexed row:column subsets, and $(d, o)$ denotes a $2 \times 2$ block with both diagonal entries equal to $d$ and both off-diagonal entries equal to $o$. All signs and constants are **exact** in $\mathbb{Q}[t]$:

| Row | Exact $4 \times 4$ Minors of $Y(t)$ | Exact Nonzero Support of $Y(t)^2$ and Determinant |
|---|---|---|
| 1 ($\mathrm{SO}_7/G_2$, min) | `0235:1346` $= -(1 + 3t)^2$ | `2:6`, scalar $-2$ |
| 2 ($\mathrm{SO}_9/\mathrm{Spin}_7$) | `0235:1467` $= -(1 + t)^2$; `0258:1468` $= 4t^2$ | `2:6`, scalar $2(1 + 3t)$ |
| 3 ($G_2/\mathrm{SL}_3$) | `0123:2345` $= t^2$; `0126:2456` $= -(1 + 2t)^2$ | `01:45`, $(d, o) = (2t, 1 + 2t)$, $\det = -(1 + 4t)$ |
| 4 ($\mathrm{SO}_8/G_2$) | `0123:1456` $= -1$ | `02:46`, $(d, o) = (-2 - 6t, -1 - 6t)$, $\det = 3(1 + 4t)$ |
| 5 ($\mathrm{SO}_7/G_2$, nonmin) | `0125:1456` $= -16$ | `02:46`, $(d, o) = (-2(2 + 3t)^2, -2(9t^2 + 12t + 2))$, $\det = 48(1 + t)(1 + 3t)$ |

- **Row 1**: The minor vanishes only at $t = -1/3$, where $Y(-1/3) = d_3 + d_4$ has $\operatorname{rank} Y = 2$ and $\operatorname{rank} Y^2 = 1$, giving $(3, 1^4)$; for all $t \in \mathbb{C} \setminus \{-1/3\}$, $(\operatorname{rank} Y, \operatorname{rank} Y^2) = (4, 1)$, giving $(3, 2^2)$.
- **Rows 2--5**: The listed $4 \times 4$ minors have **no common root** in $\mathbb{C}$ (in Rows 4 and 5 a single minor is a nonzero constant), so $\operatorname{rank} Y(t) = 4$ for **every** $t \in \mathbb{C}$.
  - In Row 2, $Y(t)^2$ vanishes precisely at $t = -1/3$, giving square-zero rank-$4$ partition $(2^4, 1)$, and has rank $1$ elsewhere, giving $(3, 2^2, 1^2)$.
  - In Rows 3--5, at every root of the $2 \times 2$ determinant, the entries $(d, o)$ are never simultaneously zero, so $\operatorname{rank} Y(t)^2$ drops from $2$ to $1$ precisely at the listed determinant roots ($t = -1/4$ in Rows 3 and 4; $t = -1, -1/3$ in Row 5) and remains $2$ everywhere else.

Removing trivial ambient directions from $V_9$ preserves all ranks of powers. Because none of the partitions in Rows 1--5 is very-even (and in $G_2$ the $7$-module partition distinguishes all five classes), the Jordan partitions determine the exact $G$-orbits for all $t \in \mathbb{C}$, with $t = \infty$ given by $e$. This completes the proof of Theorem 2. $\square$

---

## 6. Domain Boundary Outside the Open Orbit

The classification depends strictly on taking $e \in \Omega$. Outside the dense $H$-orbit, the orbit strata of $\langle a, b \rangle$ change: for instance, in Theorem 3 ($\mathrm{Sp}(2n)$), if only $1 \le s < k$ block components $v_i$ are nonzero, the effective matrix has size $s$ and the strata become $Q(1), Q(s-1), Q(s)$; when $s = 1$, $b = 0$ and $\langle a, b \rangle$ collapses to a line.

---

## References

1. D. I. Panyushev, *Projections of nilpotent orbits in a simple Lie algebra and shared orbits*, Algebras and Representation Theory **28** (2025), no. 2, 423--444. DOI: [10.1007/s10468-025-10322-z](https://doi.org/10.1007/s10468-025-10322-z). (`arXiv:2410.09876v1`)
2. A. R. Thomas, *Nilpotent orbits in the Lie algebras of maximal subgroups of exceptional algebraic groups*, preprint (December 2026), `arXiv:2612.02156`.
3. T. Levasseur and S. P. Smith, *Primitive ideals and nilpotent orbits in type $G_2$*, Journal of Algebra **114** (1988), no. 1, 81--105; *Corrigendum*, Journal of Algebra **118** (1988), 261.
4. R. K. Brylinski and B. Kostant, *Nilpotent orbits, normality, and Hamiltonian group actions*, Journal of the American Mathematical Society **7** (1994), no. 2, 269--298.
5. D. I. Panyushev, *Projections of minimal nilpotent orbits and secant varieties*, preprint (2021), `arXiv:2105.02709`.

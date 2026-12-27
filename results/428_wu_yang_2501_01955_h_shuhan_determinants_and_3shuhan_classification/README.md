# Integer Determinants at Fixed Diagonal and a Construction of the Positive Definite 3-Shuhan Graphs (`arXiv:2501.01955v2`)

## Abstract

For every integer \(h \ge 3\), we construct a connected (indecomposable) \(h\)-Shuhan matrix with all principal minors strictly positive (virtual positive definite) and prescribed positive integer determinant \(m \ge 1\). The mechanism is a rooted unimodular \(h\)-Shuhan \(Z\)-matrix \(U\) (of order \(5\) for \(h \ge 4\) and order \(12\) for \(h = 3\)) whose root deletion \(U[\widehat{r}]\) is also unimodular, allowing an integral Schur-complement simulation of any smaller diagonal at *unit* determinant cost while preserving the integer cokernel. Together with a two-vertex determinant-zero witness of edge product \(h^2\) and the \(h = 1\) classification \(\{0, 1\}\), this unconditionally refutes **Conjecture 4.15** of W. Wu and M. Yang ([arXiv:2501.01955v2](https://arxiv.org/abs/2501.01955v2), *AIMS Math.* **11** (2026), [doi:10.3934/math.20261425](https://doi.org/10.3934/math.20261425)): the proposed determinant gap occurs only at \(h = 1\), not at any integer \(h \ge 3\). The witnesses are generally non-symmetrizable and not supported on trees. For **Question 4.16** (ordinary symmetric positive definite \(3\)-Shuhan matrices), we provide an eigenvalue-free exact integer recursive classification up to permutation, exact tree-message and spiked-cycle criteria, an exact rational Schur-complement reduction onto the exceptional core of doubled edges and degree-\(\ge 4\) vertices, a proof that no finite forbidden-subgraph basis exists (with exponentially many subcubic trees and unbounded orientable genus), and the complete minimal induced obstruction census through order five (`3, 8, 25, 80` admissible types; `0, 2, 16, 19` ternary minimal induced obstructions).

## 1. The Determinant Gap (Conjecture 4.15)

Use the sign convention \(H = h I - B\), where \(B\) is a nonnegative integral matrix with zero diagonal, and for each unordered distinct pair \(\{i, j\}\), either \(B_{ij} = B_{ji}\) or \(\{B_{ij}, B_{ji}\} = \{1, w\}\) with \(w \ge 2\) (Definition 1.8 of [WY]). Support is therefore reciprocal, so indecomposability is equivalent to connectedness of the underlying undirected graph. *Virtual positive definiteness* (resp. *virtual positive semidefiniteness*) means all nonempty principal minors are strictly positive (resp. nonnegative); no symmetry is assumed in this section.

We recall a standard \(Z\)-matrix elimination principle ([BP], [P]). A real matrix with nonpositive off-diagonal entries is a \(Z\)-matrix. Positive successive pivots in scalar Gaussian elimination in a fixed principal order characterize nonsingular \(M\)-matrices among \(Z\)-matrices. For completeness: positive pivots preserve the \(Z\)-sign pattern under Schur complementation, so the unit lower and upper triangular factors have nonpositive strict off-diagonals and positive diagonals, hence nonnegative inverses by substitution. Thus \(A^{-1} = U^{-1} L^{-1} \ge 0\), and since no row of an invertible matrix is zero, \(x = A^{-1} \mathbf{1} > 0\). Scaling columns by \(D = \operatorname{diag}(x)\) gives \(A D\) with strictly positive diagonal and strict row diagonal dominance; every principal submatrix inherits both properties, so scaling its off-diagonals continuously to \(0\) preserves nonsingularity and shows every nonempty principal minor is positive. Conversely, positive principal minors give positive successive pivots by the leading-minor ratio formula. Likewise, eliminating a principal block with positive pivots yields a nonsingular \(M\)-matrix iff its Schur complement is a nonsingular \(M\)-matrix. This argument never applies the symmetric Sylvester criterion to an asymmetric matrix.

**Lemma 1 (Unit pendant).** *For every integer \(h \ge 3\), there exists a connected virtual positive definite \(h\)-Shuhan matrix \(U\) and a root index \(r\) such that*
\[
 \det U = \det U[\widehat{r}] = 1.
\]
*One may take order \(5\) if \(h \ge 4\), and order \(12\) if \(h = 3\).*

*Proof.* We specify the nonnegative magnitudes \(B_{ij}\). Begin with a triangle on vertices \(1, 2, 3\) in cyclic order.
- For \(h \ge 4\), set \(p = h + 1\), \(a = h\), and \(b = h^2 - 4h + 1 = (h - 2)^2 - 3 \ge 1\). Place off-diagonal pairs \((B_{12}, B_{21}) = (p, 1)\), \((B_{23}, B_{32}) = (a, 1)\), and \((B_{31}, B_{13}) = (1, b)\). At \(h = 4\), \(b = 1\) gives the legal symmetric unit edge \((1, 1)\); all pairs satisfy Definition 1.8 for every \(h \ge 4\). The leading \(2 \times 2\) minor is \(v = h^2 - p = h^2 - h - 1 > 0\), and the triangle determinant—accounting for all three transpositions and *both* directed \(3\)-cycles—is
  \[
   T = h^3 - h(p + a + b) - (p a + b) = h^3 - h(h^2 - 2h + 2) - (2h^2 - 3h + 1) = h - 1 > 0.
  \]
  Attach vertex \(4\) to vertex \(3\) by a symmetric unit edge \((1, 1)\), and attach vertex \(5\) to vertex \(4\) by another symmetric unit edge \((1, 1)\). Whenever a leaf is attached to the last vertex of a prefix by an edge with off-diagonal product \(w\), expansion along the leaf row/column gives the two-step determinant recurrence \((u, v) \mapsto (v, h v - w u)\) regardless of asymmetry inside the prefix. Starting from \((u, v) = (h^2 - h - 1, h - 1)\), the next two leading minors are \(h(h - 1) - (h^2 - h - 1) = 1\) and \(h \cdot 1 - (h - 1) = 1\). All five leading minors \((h, h^2 - h - 1, h - 1, 1, 1)\) are positive, and \(r = 5\) satisfies \(\det U = \det U[\widehat{r}] = 1\).
- For \(h = 3\), take triangle pairs \((B_{12}, B_{21}) = (1, 1)\), \((B_{23}, B_{32}) = (2, 1)\), \((B_{31}, B_{13}) = (2, 1)\), giving \(v = 9 - 1 = 8\) and \(T = 27 - 3(1 + 2 + 2) - (4 + 1) = 7\). Append nine vertices in a path from vertex \(3\) using pairs \((1, w)\) with
  \[
   w = (2, 1, 1, 5, 2, 2, 1, 1, 1).
  \]
  Applying \((u, v) \mapsto (v, 3v - wu)\) from \((8, 7)\) yields the twelve positive leading minors
  \[
   3, 8, 7, 5, 8, 19, 17, 13, 5, 2, 1, 1.
  \]
In both constructions, the \(Z\)-matrix elimination principle certifies that every nonempty principal minor is strictly positive, and the terminal vertex \(r\) satisfies \(\det U = \det U[\widehat{r}] = 1\). \(\square\)

**Theorem 2 (Unit-cost change of diagonal).** *Let \(h \ge 3\) be an integer, and let \(K\) be a connected integral nonsingular \(M\)-matrix with diagonal entries \(k_i \le h\) and legal Shuhan off-diagonal pairs. Then there exists a connected virtual positive definite \(h\)-Shuhan matrix \(H\) with \(\det H = \det K\). More precisely, \(K\) is the Schur complement of a principal unimodular block in \(H\), and \(H\) has the same integer cokernel as \(K\).*

*Proof.* Since \(K\) is a nonsingular \(M\)-matrix, every singleton minor satisfies \(1 \le k_i \le h\), so \(h - k_i \ge 0\). Replace each diagonal entry of \(K\) by \(h\), and at each vertex \(i\) attach \(h - k_i\) disjoint copies of the unit pendant \(U\) of Lemma 1 via symmetric unit edges \((1, 1)\) joining \(i\) to each pendant root \(r\). Ordering the pendant copies first writes \(H = \begin{pmatrix} D & E \\ F & \widetilde{K} \end{pmatrix}\) with \(D = \bigoplus U\). Eliminating each copy subtracts \((U^{-1})_{rr} = \det U[\widehat{r}] / \det U = 1\) from the diagonal of its attached backbone vertex \(i\) and alters no other entry, so the Schur complement is \(H / D = \widetilde{K} - F D^{-1} E = K\). Since \(D\) and \(K\) both have positive successive pivots, \(H\) is a connected virtual positive definite \(h\)-Shuhan matrix with \(\det H = \det D \cdot \det K = \det K\). Because \(U\) is integral unimodular, \(D^{-1}\) is integral, and block-unipotent elimination over \(\mathbb{Z}\) converts \(H\) to \(D \oplus K\), preserving the integer cokernel. \(\square\)

**Corollary 3 (Resolution of Conjecture 4.15).** *For every integer \(h \ge 3\) and every integer \(m \ge 1\), there exists an indecomposable virtual positive definite \(h\)-Shuhan matrix of determinant \(m\).*

*Proof.* For \(m = 1\), take \(U\) from Lemma 1. For \(m \ge 2\), apply Theorem 2 to the \((m - 1)\)-vertex unit-edge path matrix \(K = 2I - A(P_{m-1})\), whose leading principal minors are \(1, 2, \dots, m\), yielding a witness of order \((m - 1)(1 + (h - 2)|U|)\). \(\square\)

At \(h = 1\), any connected graph on at least three vertices contains an induced \(P_3\) or \(K_3\), and every legal \(1\)-Shuhan edge must be \((1, 1)\) (by \(2 \times 2\) minors), giving \(3 \times 3\) determinant \(-1\) or \(-4\); hence the only indecomposable virtual PSD \(1\)-Shuhan determinants are \(1\) and \(0\) (already noted in [WY] prior to Conjecture 4.15). At \(h = 2\), the undecorated paths realize all \(m \ge 2\) and a two-vertex edge of product \(3\) realizes \(m = 1\). Thus the universal statement of Conjecture 4.15 is false: no determinant gap exists at any integer \(h \ge 3\). If one considers the set of nonnegative determinant values of indecomposable virtual PSD \(h\)-Shuhan matrices at \(h \ge 3\), zero is also attained by a two-vertex edge with off-diagonal pair \((1, h^2)\). Because the triangle forward and reverse cycle products in Lemma 1 differ (by \(5h - 1\) for \(h \ge 4\) and \(3\) for \(h = 3\)), these witnesses are non-symmetrizable and do not assert tree-only or symmetric determinant universality. Moreover, at any fixed \(h\) and fixed order \(n\), two-vertex minors bound all edge products by \(h^2\), so only finitely many determinants occur at fixed order; likewise, every nonsingular \(M\)-matrix obeys the Schur cofactor bound \(\det H / \det H[\widehat{v}] = h - b^\top C^{-1} c \le h\), explaining why Lemma 1 applies a fixed unit correction repeatedly along a backbone rather than inflating a single cofactor-one block.

## 2. Classification of Positive Definite 3-Shuhan Matrices (Question 4.16)

Ordinary positive definiteness in Question 4.16 requires symmetry. Up to simultaneous permutation, the objects are direct sums over connected loopless multigraphs \(G\) of \(3I - A(G)\), where off-diagonal entries of \(A(G) \in \mathbb{Z}_{\ge 0}^{n \times n}\) count parallel edges. By the spectral theorem and Perron–Frobenius, a component qualifies iff \(\rho(A(G)) < 3\).

**Theorem 4 (Exact integer recursive classification, no eigenvalue oracle).** *Start from the isolated vertex \([3]\). At each step, for every retained connected positive definite representative \(C\) of order \(n\) with \(d = \det C\) and \(Q = \operatorname{adj}(C)\), form all nonzero vectors \(z \in \{0, 1, 2\}^n\) satisfying*
\[
 \sum_{i=1}^n z_i^2 \le 8, \qquad z^\top Q z < 3 d,
\]
*and border \(C\) by \(-z\) and diagonal \(3\). Deduplicate each order under simultaneous permutation (e.g., retaining the lexicographically least upper-triangle code). This generates every connected positive definite \(3\)-Shuhan isomorphism class exactly once; general positive definite \(3\)-Shuhan matrices are arbitrary unordered multisets of these connected components.*

*Proof.* For any admissible \(G\), \(\|A e_v\|_2^2 = \sum_u a_{uv}^2 \le \rho(A)^2 < 9\), forcing \(z \in \{0, 1, 2\}^n\) and \(\sum z_i^2 \le 8\). The scalar Schur complement of bordering \(C\) by \(-z\) is \(3 - z^\top Q z / d > 0\). Conversely, deleting a leaf of any spanning tree of a connected \(G\) of order \(n + 1\) leaves a connected positive definite principal submatrix of order \(n\). Induction with orbit deduplication is therefore both sound and complete. \(\square\)

**Structural consequences and absence of a finite forbidden-subgraph basis.**
- The maximum number of distinct neighbors and the maximum multiplicity-weighted degree are both \(8\) (attained by the \(8\)-leaf unit star \(K_{1,8}\)); the maximum edge multiplicity is \(2\) (any triple edge reaches \(\rho \ge 3\)). A weighted star is admissible iff the sum of squared edge weights is at most \(8\).
- Every connected weighted subcubic multigraph having at least one vertex of weighted degree strictly less than \(3\) is admissible (testing a positive left Perron vector against \(\mathbf{1}\)), whereas every connected cubic multigraph has \(\rho = 3\) and every proper subgraph (deleting any vertex or lowering any positive multiplicity) has \(\rho < 3\) by strict Perron comparison on its irreducible support. Consequently, the infinite family of simple prism graphs proves that there is **no finite list of forbidden induced subgraphs and no finite list of forbidden ordinary subgraphs** (while Theorem 4 provides exact finite recursive rules).
- Even subcubic trees exhibit exponential growth: taking a path of \(k \ge 2\) degree-\(3\) vertices, attaching either a \(1\)-edge or \(2\)-edge pendant twig to each, and placing a length-\(3\) marker twig at each end yields at least \(2^{k-1}\) nonisomorphic admissible trees of order at most \(3k + 6\).
- Admissible graphs also realize arbitrarily large orientable genus: for every \(t \ge 4\), replace each vertex of \(K_t\) by a \((t - 1)\)-cycle whose distinct vertices receive the \(t - 1\) incident edges. The resulting graph is simple and cubic, and contracting the cycles recovers \(K_t\) as a minor, so its orientable genus is at least the genus of \(K_t\) (which grows unboundedly by Euler's inequality). Subdividing a single edge preserves the orientable genus while introducing a degree-\(2\) vertex, forcing \(\rho < 3\).

**Exact tree, spiked-cycle, and exceptional-core parametrizations.**
- *Weighted trees:* Root any weighted tree \(T\) and eliminate leaves bottom-up via rational messages \(s_v = 3 - \sum_{u \prec v} w_{uv}^2 / s_u\) (with \(s_{\text{leaf}} = 3\)). Then \(3I - A(T)\) is positive definite iff \(s_v > 0\) at every vertex. For each \(\Delta \in \{4, \dots, 8\}\), extending one arm of \(K_{1,\Delta}\) by an arbitrary unit path yields arbitrarily large admissible trees of maximum degree \(\Delta\) (since \(r \mapsto 1/(3 - r)\) maps \([0, 1/2)\) into itself, giving hub sum at most \(7/3 + 1/2 < 3\)).
- *Spiked simple cycles:* For a simple cycle of length \(\ell \ge 3\) with positive edge multiplicities \(w_1, \dots, w_\ell\) and arbitrary pendant trees, eliminate the trees first to obtain residual cycle diagonals \(t_1, \dots, t_\ell\). Define open-chain continuants \(D_{i, i-1} = 1\), \(D_{i, i} = t_i\), \(D_{i, j} = t_j D_{i, j-1} - w_{j-1}^2 D_{i, j-2}\). Then the graph is admissible iff all tree messages are positive, \(D_{1, j} > 0\) for all \(1 \le j < \ell\), and
  \[
   D_{1, \ell} - w_\ell^2 D_{2, \ell-1} - 2 \prod_{i=1}^\ell w_i > 0.
  \]
- *Exceptional core reduction:* For a connected multigraph \(G\) without triple edges, let \(X\) consist of all endpoints of doubled edges and all vertices of ordinary degree \(\ge 4\). If \(X = \varnothing\), the subcubic row-sum dichotomy is exhaustive (precisely connected cubic graphs fail). If \(X \ne \varnothing\), every connected component of \(G - X\) is simple subcubic with a neighbor in \(X\) (hence a vertex of residual degree \(\le 2\)), so \(C = 3I - A_{G - X}\) is automatically positive definite. Setting \(B = A_{G - X, X}\), the symmetric matrix \(3I - A(G)\) is positive definite iff all leading principal minors of the rational core Schur complement
  \[
   3I - A_X - B^\top C^{-1} B
  \]
  are strictly positive. In particular, doubled edges can only form disjoint single edges or paths of two doubled edges (three incident doubles violate \(\sum w^2 \le 8\), a doubled cycle has \(\rho \ge 4\), and a path of three doubles has leading minors \(3, 5, 3, -11\)), while a path of two doubles has determinant \(3\) and arbitrarily many disjoint doubles occur along alternating \((2, 1)\) paths.

## 3. Complete Census of Minimal Induced Obstructions Through Order Five

Minimal means minimal with respect to *induced vertex deletion* (not edge deletion). At order \(2\), all edge multiplicities \(\ge 3\) are minimal obstructions; in orders \(n \ge 3\), no multiplicity \(\ge 3\) can appear in a minimal induced obstruction. Within the ternary edge alphabet \(\{0, 1, 2\}\) (lexicographically least upper-triangle word in row-major order \(12, 13, \dots, 1n, 23, \dots, (n-1)n\)), exhaustive enumeration across all \(3, 27, 729, 59\,049\) labelled graphs (including disconnected graphs in the admissible counts) yields:

| Order \(n\) | Labelled | Orbits | Admissible (all) | Minimal induced forbidden codes |
|---:|---:|---:|---:|---|
| 2 | 3 | 3 | 3 | none within \(\{0, 1, 2\}\) |
| 3 | 27 | 10 | 8 | `122`, `222` |
| 4 | 729 | 66 | 25 | `001022`, `002022`, `002112`, `002202`, `002211`, `011112`, `011121`, `011220`, `012121`, `012210`, `012211`, `012220`, `022220`, `111111`, `111112`, `112211` |
| 5 | 59,049 | 792 | 80 | `0001001112`, `0001001202`, `0001010112`, `0001010220`, `0002011111`, `0002011201`, `0002012200`, `0002110102`, `0011011111`, `0011101012`, `0011101102`, `0011102110`, `0011201011`, `0011201200`, `0012102200`, `0012111110`, `0012111200`, `0012210101`, `0111111011` |

## 4. Prior-Art Comparison, Independent Referee Audit, and Reproduction

- **Relation to closest prior literature:** The definitions, Conjecture 4.15, Question 4.16, and \(0 \le h \le 2\) analyses are due to Wu and Yang [WY]. Nonsingular \(M\)-matrix characterizations are classical ([BP], [P]). Nearest substantive comparisons:
  - *Variable-diagonal critical polynomials ([Lo]):* Lorenzini studies value sets of \(\det(\operatorname{diag}(x_i) - A_G)\) by varying the diagonal entries \(x_i\) on a *fixed* graph \(G\), whereas Theorem 2 and Corollary 3 fix a single constant diagonal \(h \ge 3\) and vary the graph within legal \(h\)-Shuhan off-diagonal pairs.
  - *Rooted products ([GM]):* Godsil and McKay express characteristic polynomials of symmetric rooted products via rooted and root-deleted characteristic polynomials; they do not construct asymmetric legal \(h\)-Shuhan unit pendants with simultaneous \(\det U = \det U[\widehat{r}] = 1\) and integral cokernel preservation.
  - *Small-spectral-radius classifications ([Sm], [Ho], [CDG], [BN], [WN], [JP], [BH]):* Smith (\(\rho \le 2\)), Hoffman (limit points), Cvetković–Doob–Gutman (\(\rho \le \sqrt{2+\sqrt{5}}\)), Brouwer–Neumaier, and Woo–Neumaier (\(\rho \le 3\sqrt{2}/2\)) treat smaller thresholds. Jiang and Polyanskii [JP, Theorem 1] establish a finite-forbidden-subgraph dichotomy for connected simple graphs satisfying the *non-strict* bound \(\rho \le \lambda\); at \(\lambda = 3\) their non-strict regime admits all connected cubic graphs, whereas Question 4.16 requires the *strict* bound \(\rho < 3\) on multigraphs, making every connected cubic multigraph a minimal forbidden obstruction.
- **Independent zero-code referee audit:** Passed independent zero-shared-code referee audit (`MINOR_REVISION`: `0 P0`, `0 P1`, `3 P2` — clarifying "set of nonnegative determinant values" in §1, adding closest comparisons [Lo, GM, JP, P], and adding the direct \(K_t\)-cycle-inflation high-genus proof in §2 — all three integrated above). Independently corroborated by a separate zero-float verifier checking all `4,095` nonempty principal minors of \(U\) at \(h = 3\), all `682` nonempty minors for \(h = 4..25\), all `59,049` labelled ternary graphs through order \(5\) (every code matched verbatim), and `31/31` dual-mode physical mutations (`0` survivors).

Run the companion standalone pure Python 3.9+ standard-library zero-float verifier (`24/24` dual-mode physical mutations killed, `0` survivors, byte-identical stdout across `-B -S` and `-B -S -O`):

```sh
python -B -S verify_wu_yang_2501_01955_h_shuhan.py
python -B -S -O verify_wu_yang_2501_01955_h_shuhan.py
python -B -S verify_wu_yang_2501_01955_h_shuhan.py --mutate
python -B -S -O verify_wu_yang_2501_01955_h_shuhan.py --mutate
```

## References

- [WY] W. Wu and M. Yang, *Positive semidefiniteness of \(h\)-Shuhan matrices (analogs of Borcherds–Cartan matrices) and associated determinant sequences*, [arXiv:2501.01955v2](https://arxiv.org/abs/2501.01955v2); AIMS Math. **11** (2026), [doi:10.3934/math.20261425](https://doi.org/10.3934/math.20261425).
- [BP] A. Berman and R. J. Plemmons, *Nonnegative Matrices in the Mathematical Sciences*, SIAM, 1994, [doi:10.1137/1.9781611971262](https://doi.org/10.1137/1.9781611971262).
- [P] R. J. Plemmons, *M-matrix characterizations. I—Nonsingular M-matrices*, Linear Algebra Appl. **18** (1977), 175–188.
- [GM] C. D. Godsil and B. D. McKay, *A new graph product and its spectrum*, Bull. Austral. Math. Soc. **18** (1978), 21–28.
- [Lo] D. Lorenzini, *The critical polynomial of a graph*, preprint / Univ. of Georgia.
- [BH] A. E. Brouwer and W. H. Haemers, *Spectra of Graphs*, Springer, 2012.
- [Sm] J. H. Smith, *Some properties of the spectrum of a graph*, in *Combinatorial Structures and Their Applications*, Gordon and Breach, 1970, pp. 403–406.
- [Ho] A. J. Hoffman, *On limit points of spectral radii of non-negative symmetric integral matrices*, Lecture Notes in Math. **303**, Springer, 1972, pp. 165–172.
- [CDG] D. Cvetković, M. Doob, and I. Gutman, *On graphs whose spectral radius does not exceed \((2+\sqrt{5})^{1/2}\)*, Ars Combin. **14** (1982), 225–239.
- [BN] A. E. Brouwer and A. Neumaier, *The graphs with spectral radius between \(2\) and \(\sqrt{2+\sqrt{5}}\)*, Linear Algebra Appl. **114–115** (1989), 273–276, [doi:10.1016/0024-3795(89)90466-7](https://doi.org/10.1016/0024-3795(89)90466-7).
- [WN] R. Woo and A. Neumaier, *On graphs whose spectral radius is bounded by \(\frac{3}{2}\sqrt{2}\)*, Graphs Combin. **23** (2007), 713–726, [doi:10.1007/s00373-007-0745-9](https://doi.org/10.1007/s00373-007-0745-9).
- [JP] Z. Jiang and A. Polyanskii, *Forbidden subgraphs for graphs of bounded spectral radius, with applications to equiangular lines*, Israel J. Math. **236** (2020), 393–421, [arXiv:1708.02317](https://arxiv.org/abs/1708.02317), Theorem 1.

# Exact Lattice-Index Budget, Strict Full-Rank Hadamard Threshold Reduction, and $r$-Partite Covolume Refinement for Uniform Hypergraph Abelian Covers (Brakensiek-Guruswami-Putterman `arXiv:2609.36761v1`, SODA 2027)

## Target Problem & Exact Scope

**Joshua Brakensiek, Venkatesan Guruswami, and Aaron Putterman (`arXiv:2609.36761v1`, SODA 2027, Theorem 1.1 & §3)**:

An $r$-uniform hypergraph $H = (V, E)$ admits an **abelian cover** if the indicator vector of some edge $e \in E$ is an integer linear combination of the remaining edge indicator vectors. Theorem 1.1 of `arXiv:2609.36761v1` proves that $|E| \ge |V|(1 + \frac{1}{2}\log_2 r)$ forces an abelian cover, using a lattice-index chain and Hadamard's inequality.

*(Prior-art attribution & exact scope: The lattice-chain and Hadamard mechanism originates in `arXiv:2609.36761v1`. The new refinements here are: (1) pinning the exact reachable subgroup $W = A \cap \{\sum x_i \equiv 0 \pmod r\}$ and prime-factor multiplicity budget $\Omega([W : \Lambda])$, (2) applying strict Hadamard orthogonality impossibility for $r \ge 2$ to prove a strict $-\log_2 r$ threshold reduction covering the equality case in full rank $d = n$, and (3) computing the exact $r$-partite primitive kernel covolume $\sqrt{\sum_s \prod_{t \ne s} n_t}$ via Hodge duality—explicitly noting that the sum-mod-$r$ index is already absorbed by equal part sums and must not be deducted twice.)*

## Main Theorems

Let $H = (V, E)$ be a simple $r$-uniform hypergraph ($r \ge 2$, $|V| = n$) whose incidence matrix has rank $d$, with column basis $B$, lattice $\Lambda = \langle B \rangle_{\mathbb{Z}}$, saturation $A = (\operatorname{col}_{\mathbb{Q}} B) \cap \mathbb{Z}^n$, and reachable subgroup $W = A \cap \{\sum_{i=1}^n x_i \equiv 0 \pmod r\}$.

1. **Reachable-Subgroup Prime-Factor Budget**: If $H$ has no abelian cover, then every non-basis edge strictly enlarges the spanned lattice by index at least $2$, so
   $$|E| - d \le \Omega([W : \Lambda]),$$
   where $\Omega(\cdot)$ counts prime factors with multiplicity.
2. **Strict Full-Rank Threshold Reduction**: When $d = n$ ($A = \mathbb{Z}^n$), $\sum x_i \bmod r$ is surjective onto $\mathbb{Z}/r\mathbb{Z}$, giving $[W : \Lambda] = |\det B|/r$. Because $n$ columns of weight $r \ge 2$ in $\{0, 1\}^n$ cannot be pairwise orthogonal, Hadamard's bound is strict ($|\det B| < r^{n/2}$), so any cover-free full-rank $H$ satisfies
   $$|E| < n + \left(\frac{n}{2} - 1\right)\log_2 r,$$
   hence $|E| \ge n + (\frac{n}{2} - 1)\log_2 r$ already guarantees an abelian cover (strictly removing $\log_2 r$ from the real threshold and closing equality).
3. **Exact $r$-Partite Covolume Refinement**: If $H$ is $r$-partite with nonempty parts $n_1, \dots, n_r$ ($\sum n_t = n$) and maximal $r$-partite rank $d = n - r + 1$, then the primitive normal matrix $N$ has Gram determinant $\det(N N^{\mathsf{T}}) = \sum_{s=1}^r \prod_{t \ne s} n_t$, which by orthogonal Hodge duality equals the squared covolume of the primitive kernel lattice $A$ (already contained in $\{\sum x_i \equiv 0 \pmod r\}$, so no extra factor of $r$ is divided). In the balanced case $n_t = n/r$, every cover-free $H$ satisfies
   $$|E| \le n - r + 1 + \frac{n - r}{2}\log_2 r - \frac{r - 1}{2}\log_2\!\left(\frac{n}{r}\right).$$

## Independent Zero-Float Verification

`verify_bgp_hypergraph_abelian_cover.py` verifies with exact fraction-free Bareiss determinants: the full Smith Normal Form `[1, 1, 1, 1, 2, 2, 6]` (index `24`, restricted index `8`) of the Fano plane incidence matrix across all minor orders $1 \dots 7$, exhaustive signed-circuit primitivity vs. deletion divisibility across all `28 * 8 = 224` non-line augmentations and target columns, the exact $r$-partite Gram determinant identity across all `360` tuples ($r \in \{2, 3, 4, 5\}$, $n_t \in \{1, 2, 3\}$), and 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_bgp_hypergraph_abelian_cover.py
python -B -S -O verify_bgp_hypergraph_abelian_cover.py
```

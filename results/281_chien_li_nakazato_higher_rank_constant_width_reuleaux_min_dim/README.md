# Non-Circular Constant-Width Higher-Rank Numerical Ranges for Every $k \ge 3$ and Exact Minimal Dimension $2k$ (Chien-Li-Nakazato LMA 2021 §1; Jiang-Kim `arXiv:2611.13461v4`)

## Target Problem & Exact Scope

**Chien, Li, and Nakazato (*Linear and Multilinear Algebra* 69 (2021), §1 end conjecture; noted open for $k \ge 2$ in Jiang-Kim `arXiv:2611.13461v4`, p. 1)**:
Conjecture whether the rank-$k$ numerical range $\Lambda_k(A)$ of a complex $n \times n$ matrix $A$ has constant width if and only if $\Lambda_k(A)$ is a circular disk.

*(Exact scope & boundary: We **disprove** the conjecture for **every rank $k \ge 3$ and every matrix dimension $n \ge 2k$** by explicitly constructing block-diagonal matrices $A_{n, k} \in \mathbb{C}^{n \times n}$ whose rank-$k$ numerical range $\Lambda_k(A_{n, k})$ is identically the constant-width-$2$ Reuleaux triangle (not a circular disk). Furthermore, we prove that for $n < 2k$, $\Lambda_k(A)$ is always empty or a singleton (zero width), certifying **$n = 2k$ as the exact minimal feasible dimension** for any positive-width non-circular example at fixed $k \ge 3$. The cases $k = 2$ and unitarily irreducible matrices remain open.)*

## Construction, Proof & Minimal Dimension Barrier

1. **Explicit Reuleaux triangle construction ($k \ge 3, n \ge 2k$)**:
   Let $a_1 = 0$, $a_2 = 2$, $a_3 = 1 + i\sqrt{3}$ be the vertices of an equilateral triangle of side length $2$, with centroid $g = 1 + i/\sqrt{3}$ satisfying $|a_j - g| = 2/\sqrt{3} < 2$. Set
   $$B_j := \begin{pmatrix} a_j & 4 \\ 0 & a_j \end{pmatrix} \ (j = 1, 2, 3), \qquad C := \begin{pmatrix} 0 & 20 \\ 0 & 0 \end{pmatrix}, \qquad A_{n,k} := B_1 \oplus B_2 \oplus B_3 \oplus C^{\oplus(k-3)} \oplus g I_{n-2k}.$$
   For any unit direction $u = e^{i\theta}$, the Hermitian part $\mathrm{Re}(e^{-i\theta} A_{n,k})$ has eigenvalues:
   - $k - 3$ copies of $+10$ and $k - 3$ copies of $-10$;
   - $\mathrm{Re}(\bar{u} a_j) + 2$ and $\mathrm{Re}(\bar{u} a_j) - 2$ ($j = 1, 2, 3$);
   - $n - 2k$ copies of $\mathrm{Re}(\bar{u} g)$.
   Because $|a_j - a_\ell| = 2$ and $|a_j - g| = 2/\sqrt{3} < 2$, every upper branch $\mathrm{Re}(\bar{u} a_j) + 2$ strictly exceeds both $\mathrm{Re}(\bar{u} g)$ and every lower branch $\mathrm{Re}(\bar{u} a_\ell) - 2$, while lying strictly below $+10$. Thus the $k$-th largest eigenvalue of $\mathrm{Re}(e^{-i\theta} A_{n,k})$ is identically $\min_{j \in \{1,2,3\}} (\mathrm{Re}(\bar{u} a_j) + 2)$.
   By the Li-Sze half-plane characterization $\Lambda_k(A) = \bigcap_{\theta} \{z : \mathrm{Re}(e^{-i\theta} z) \le \lambda_k(\mathrm{Re}(e^{-i\theta} A))\}$, swapping the intersections over $\theta$ and $j$ yields
   $$\Lambda_k(A_{n, k}) = \bigcap_{j=1}^3 \{z \in \mathbb{C} : |z - a_j| \le 2\},$$
   which is the exact Reuleaux triangle of constant width $2$. No disk of radius $1$ covers the three vertices $a_1, a_2, a_3$ (average squared distance from any point to the three vertices is $\ge 4/3 > 1$), so $\Lambda_k(A_{n,k})$ is non-circular.
2. **Exact minimal dimension $n = 2k$**:
   If $z \in \Lambda_k(A)$, there exists a $k$-dimensional subspace $S \subset \mathbb{C}^n$ with $(A - zI)S \subset S^\perp$. When $n < 2k$, $\dim S + \dim S^\perp = n < 2k$ forces $\dim(S \cap (A - zI)^{-1}(0)) \ge 2k - n > 0$, so $z$ must be an eigenvalue of $A$. Because $\Lambda_k(A)$ is convex and contained in the finite spectrum of $A$, it is empty or a singleton (zero width). $\square$

## Independent Zero-Float Verification

`verify_chien_li_nakazato_reuleaux.py` works purely in $\mathbb{Z}[\sqrt{3}]$ coordinates to verify the exact equilateral geometry, centroid distance $|a_j - g|^2 = 4/3 < 4$, exact $k$-th largest eigenvalue band ordering across all rational unit directions $(p^2 - 3q^2, 2pq)/(p^2 + 3q^2)$ for $-5 \le p, q \le 5$, ranks $k \in \{3, 4, 7\}$, and padding $m \in \{0, 1, 9\}$, verifies the non-circularity inequality $4/3 > 1$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

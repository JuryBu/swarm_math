# Non-Circular Constant-Width Higher-Rank Numerical Ranges for Every $k \ge 3$ and Exact Minimal Dimension $2k$ (Chien-Li-Nakazato LMA 2021 §1; Jiang-Kim `arXiv:2611.13461v4`)

> **External Priority Concession (`PREEMPTED`)**: Prior to this commit (`126cd3d6`, `2026-12-25T09:26:18Z`), the higher-rank constant-width conjecture of Chien, Li, and Nakazato [1] was already publicly disproved by **Yuao Zhang** (`10.5281/zenodo.24781420`, published **`2026-12-03T11:47:00Z`**, `-1,892,358 s` earlier, proving both $k \ge 3, n = 2k$ Reuleaux-triangle counterexamples **and** resolving $k = 2$ via a real nilpotent $6 \times 6$ matrix) and independently by **Zixuan He** (`10.5281/zenodo.25025380` / `WRS-P004547`, **`2026-12-10T00:34:08Z`**, `-1,327,930 s` earlier). Full priority belongs to Zhang [5]; see the Priority & Attribution Note below.

## Target Problem & Exact Scope

**Mao-Ting Chien, Chi-Kwong Li, and Hiroshi Nakazato (*Linear and Multilinear Algebra* 69 (2021), §1 end conjecture; recalled in Muyan Jiang and Minwu Kim, `arXiv:2611.13461v4`, p. 1)**:
Conjecture whether the rank-$k$ numerical range $\Lambda_k(A)$ of a complex $n \times n$ matrix $A$ has constant width if and only if $\Lambda_k(A)$ is a circular disk.

*(Exact scope & boundary: We **disprove** the conjecture for **every rank $k \ge 3$ and every matrix dimension $n \ge 2k$** by explicitly constructing block-diagonal matrices $A_{n, k} \in \mathbb{C}^{n \times n}$ whose rank-$k$ numerical range $\Lambda_k(A_{n, k})$ is identically the constant-width-$2$ Reuleaux triangle (not a circular disk). Furthermore, we prove that for $n < 2k$, $\Lambda_k(A)$ is always empty or a singleton (zero width), certifying **$n = 2k$ as the exact minimal feasible dimension** for any positive-width non-circular example at fixed $k \ge 3$. Note: prior to this commit, Yuao Zhang (Zenodo `10.5281/zenodo.24781420`, 2026-12-03) had already established both the $k \ge 3, n = 2k$ Reuleaux-triangle counterexamples and a real nilpotent $6 \times 6$ smooth constant-width non-disk counterexample resolving $k = 2$ (see Priority & Attribution Note below); unitarily irreducible matrices remain open.)*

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

## Priority & Attribution Note

This directory was committed on 2026-12-25T09:26:18Z (`126cd3d6`). External-priority audit established that the higher-rank constant-width conjecture of Chien, Li, and Nakazato [1, Section 1] was **already publicly disproved prior to this commit**:

1. **Yuao Zhang** (published **2026-12-03T11:47:00Z**, `-1,892,358 s` / `21d 21h 39m 18s` earlier), *Constant-width higher-rank numerical ranges need not be disks*, Zenodo `10.5281/zenodo.24781420` (concept DOI `10.5281/zenodo.24781419`) [5], proves via $2 \times 2$ block-diagonal disk intersections and the Li-Sze half-plane theorem [4, Theorem 2.2] that for every compression rank $k \ge 3$ a Reuleaux triangle arises as $\Lambda_k(A)$ at the minimal possible matrix order $n = 2k$ (Proposition 1 and Theorem 2), and **furthermore resolves $k = 2$** via an explicit real nilpotent $6 \times 6$ matrix whose $\Lambda_2(A)$ has constant positive width and a real-analytic boundary of positive curvature (extending to order $2k + 2$ for every $k \ge 2$).
2. **Zixuan He** (DataCite registered **2026-12-10T00:34:08Z**, `-1,327,930 s` / `15d 08h 52m 10s` earlier), *Constant-width nondisks as higher-rank scalar compression ranges*, DataCite `10.5281/zenodo.25025380` (version `10.5281/zenodo.25025381`; Zenodo record removed `HTTP 410` on 2026-12-18, archived on WorldResearchState as `WRS-P004547`), also independently constructed constant-width non-disk higher-rank numerical ranges.
3. An earlier open-problem preregistration (without proof) appeared in `the-omega-institute/trureturing#30562` (2026-11-14T21:34:50Z).

Accordingly, priority for disproving the Chien-Li-Nakazato higher-rank constant-width conjecture (for both $k \ge 3$ at minimal dimension $2k$ and $k = 2$ at dimension $6$) belongs to Zhang [5]. The present directory is retained solely as an independent exact $\mathbb{Z}[\sqrt{3}]$ verification of the $k \ge 3, n \ge 2k$ Reuleaux-triangle family.

## References

1. Mao-Ting Chien, Chi-Kwong Li, and Hiroshi Nakazato, *The diameter and width of higher rank numerical ranges*, Linear Multilinear Algebra **69** (2021), no. 5, 871-887, doi:10.1080/03081087.2019.1710105.
2. Mao-Ting Chien, Hiroshi Nakazato, and J. Meng, *The diameter and width of numerical ranges*, Linear Algebra Appl. **582** (2019), 76-98, doi:10.1016/j.laa.2019.07.036.
3. Muyan Jiang and Minwu Kim, *A proof of the constant-width numerical range conjecture*, arXiv:2611.13461v4 [math.FA], December 5, 2026 (v1: November 10, 2026), 2 pp., doi:10.48550/arXiv.2611.13461.
4. Chi-Kwong Li and Nung-Sing Sze, *Canonical forms, higher rank numerical ranges, totally isotropic subspaces, and matrix equations*, Proc. Amer. Math. Soc. **136** (2008), no. 9, 3013-3023, doi:10.1090/s0002-9939-08-09536-1.
5. Yuao Zhang, *Constant-width higher-rank numerical ranges need not be disks*, Zenodo preprint, December 3, 2026, 6 pp., doi:10.5281/zenodo.24781420 (concept doi:10.5281/zenodo.24781419).

# Metabelian Groups Isospectral to the Direct Cube of the First Janko Group

## Problem Source
- **Paper**: M. A. Grechkoseeva and A. V. Vasil'ev, *On finite groups isospectral to groups with abelian Sylow 2-subgroups*, *Siberian Electronic Mathematical Reports* **22** (2025), no. 1, 169--178, DOI: `10.33048/semi.2025.22.013`, `arXiv:2409.15873v2`.
- **Target**: **Problem 3** (printed p. 171), asking whether the direct cube $J_1 \times J_1 \times J_1$ of the first Janko sporadic simple group is recognizable by its spectrum (set of element orders $\omega(J_1^3)$). Together with the recognizability of $J_1^2$ ([3, Theorem 1.2]) and unrecognizability of $J_1^4$ ([1, Theorem 2]), $J_1^3$ was the sole remaining open direct power of $J_1$.

## Main Results
1. **Negative Resolution via Explicit Infinite Metabelian Family (Theorem)**:
   - We construct an explicit infinite family of pairwise nonisomorphic finite **metabelian** (hence solvable) groups $G_t = A^t \rtimes H$ of order $|G_t| = 900 \cdot (7 \cdot 11 \cdot 19)^{48t}$ ($t \ge 1$) with exact element-order spectrum $\omega(G_t) = \omega(J_1^3)$, disproving both recognizability and almost recognizability of $J_1^3$.
   - In particular, the largest recognizable direct power of $J_1$ is $k(J_1) = 2$.
2. **Simultaneous Fixed-Space Edge-Word Mechanism**:
   - Let $S = \{2, 3, 5\}$, $T = \{7, 11, 19\}$, and $H = \prod_{s \in S} \mathbb{F}_s^2$ ($|H| = 900$). Assign the three edges $E$ of the triangle on $T$ bijectively to three pairwise trivially intersecting lines in each $\mathbb{F}_s^2$ (e.g., $\ker x$, $\ker y$, $\ker(x-y)$).
   - For each $r \in T$, let $W_r$ be the $6$ **nonconstant** words $w: S \to E$ whose values are edges incident to $r$, and let $H$ act on $B_r = \mathbb{F}_r[X]/(\Phi_{30}(X))$ at coordinate $w$ by multiplication by $z_r^{k_w(h)}$, where $k_w(h) = \sum_{s \in S} (30/s) f_{s,w(s)}(h_s) \pmod{30}$.
   - Because $\gcd(r, 30) = 1$, $z_r^k - 1$ is a unit of $B_r$ for all $1 \le k \le 29$, so the norm sum $1 + h + \cdots + h^{m-1}$ is invertible ($m \bmod r$) on fixed summands and identically zero on nonfixed summands. Simultaneous fixed-space incidence over $h \in H$ with support $D \subseteq S$ allows: any $D$ for $|U| \le 1$; $|D| \le 2$ (forbidding $|D| = 3$ because constant words are excluded!) for $|U| = 2$; and $D = \varnothing$ for $|U| = 3$ — matching $|U| + \lceil |D|/2 \rceil \le 3$ across all $64$ $(U, D)$ cells ($54$ realized squarefree orders, $13 = 3 + 9 + 1$ maximal orders under divisibility).

## Contents & Independent Verification
- `manuscript.md`: Complete short paper incorporating all independent referee refinements (crediting Mazurov--Shi [2] for the classical solvable-radical unrecognizability / module-duplication criterion and Li--Moghaddamfar--Vasil'ev--Wang [3] for $J_1^2$ recognition and the $\mathrm{PSL}_2(q)^2$ Frobenius metabelian precedent, defining *almost recognizable*, listing the $3+9+1$ maximal facet classes of $\omega(J_1^3)$, and making $m k_w(h) = k_w(mh) = 0 \pmod{30}$ and $|g^m| = |g|/m$ explicit in §3).
- `verify_j1_cube_metabelian.py`: Primary offline pure Python 3.9+ standard-library verifier checking the exact spectrum of $J_1^3$, all $87$ cyclotomic ring units, full enumeration of $H$, simultaneous realization of all $54$ orders and exclusion of all $10$ forbidden products, and `32/32` physical single-line mathematical mutations (`--mutate`).
- `independent_verify_j1_cube_metabelian.py`: Zero-shared-code independent verifier written from scratch from `manuscript.md`, verifying the $J_1^3$ spectrum directly from $\mu(J_1) = \{6,7,10,11,15,19\}$, exact $\mathbb{Z}[X]$ cyclotomic factorization $X^{30}-1 = \prod_{d \mid 30}\Phi_d(X)$, explicit extended-Euclidean inverses for all $87$ units $z_r^k - 1 \in \mathbb{F}_r[X]/(\Phi_{30}(X))$, direct norm-sum evaluation across all $900 \times 18 = 16{,}200$ $(h, w)$ pairs, constant-word and $H_0 = D_6 \times D_{10}$ obstruction controls, and `22/22` independent physical single-line mathematical mutations (`--mutate`).

```bash
python -B -S verify_j1_cube_metabelian.py
python -B -S -O verify_j1_cube_metabelian.py
python -B -S verify_j1_cube_metabelian.py --mutate
python -B -S independent_verify_j1_cube_metabelian.py
python -B -S -O independent_verify_j1_cube_metabelian.py
python -B -S independent_verify_j1_cube_metabelian.py --mutate
```

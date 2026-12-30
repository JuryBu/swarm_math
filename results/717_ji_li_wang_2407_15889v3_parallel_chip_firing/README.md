# Ji–Li–Wang Conjecture 5.1: Eventual Period Spectra of Parallel Chip-Firing on Digraphs

## Problem Statement

David Ji, Michael Li, and Daniel Wang (*Annals of Combinatorics* **29**(4), 1155–1175 (2025), DOI `10.1007/s00026-025-00760-3`, `arXiv:2407.15889v3`, Conjecture 5.1) asked whether, for every finite directed graph $D$, the minimum eventual period $T_c(D) = \min \bigcup_{N \ge c} S_N$ attainable by parallel chip-firing games with at least $c$ chips stabilizes for large $c$, and whether the limiting period occurs as a possible period at every sufficiently large exact chip count $N$ (with an additional conjectured cutoff equality for the useful orientations of Theorems 3.10, 3.15 and Corollary 3.17, and a stronger universal gloss in `arXiv:2407.15889v1`, p. 16).

## Main Results

- **Exact one-jump formula for $T_c(D)$ (`manuscript.md`, Theorem 1 & Lemma 3)**: For each terminal strongly connected component $C$ with positive outdegrees, let $q_C$ be the primitive positive integral generator of $\ker(D_C - A_C^{\mathsf T})$ and $p_C = \max_v (q_C)_v$; set $p_C = 1$ for a singleton sink and $p_* = \min_C p_C$. If $D$ has a zero-outdegree vertex, $T_c = 1$ for all $c$; otherwise $T_c = 1$ for $0 \le c \le M := m - |V|$ and $T_c = p_*$ for all $c > M$. Starting from $x_v = p_C d_v$ on a minimizing terminal component and using monotonicity and $q_C$-translation equivariance of the cumulative firing map $F_x$ yields an explicit periodic orbit of exact least period $p_*$ where maximizing vertices fire every round, proving $p_* \in S_N$ for every sufficiently large exact count $N$ and resolving the additional useful-orientation cutoff equality (Corollary 4).
- **Full period-spectrum stabilization (`manuscript.md`, Theorem 2 & Lemmas 5–6)**: By a maximum/minimum principle for the periodic drift $g(t) = h(t) - tr - w$, orbits without an always-firing vertex satisfy $N < 2m$ (Lemma 5), while on orbits with an always-firing set $R \neq \emptyset$ the chip counts on $U = V \setminus R$ are uniformly bounded by $2 d_v a_v$ where $a = (I - B_U)^{-1}\mathbf{1}$ depends only on the digraph (Lemma 6). Consequently all periods of $D$ lie in a finite graph-only universe $\{1,\dots,P_D\}$, and for $N \ge |V|(P_D+1)\max(1,\max_v d_v)$ the spectra form an increasing chain $S_N \subseteq S_{N+1}$ that stabilizes to a finite constant set $S_\infty$ with $\min S_\infty = p_*$, generalizing Prisner's Eulerian Theorem 6.1.
- **Refutation of high-density period uniqueness (`manuscript.md`, Section 4)**: An explicit 6-vertex simple strongly connected loopless digraph (a directed 4-cycle coupled to two 2-outdegree feeders) simultaneously realizes least periods $2$ and $4$ at every exact total $N \ge 16$, refuting the universal gloss in `arXiv:2407.15889v1`, p. 16.

## Verification

Two independent zero-shared-code Python 3.9+ standard-library verifiers check every construction, finite spectrum, matrix potential, and mutant rejection:

```bash
python -B -S verify_parallel_chip_firing.py
python -B -S -O verify_parallel_chip_firing.py
python -B -S verify_parallel_chip_firing.py --mutate
python -B -S independent_verify_parallel_chip_firing.py
python -B -S -O independent_verify_parallel_chip_firing.py
python -B -S independent_verify_parallel_chip_firing.py --mutate
```

## Files

- `manuscript.md`: Complete proof of Theorems 1–2, Lemmas 3, 5–6, Corollary 4, and the 6-vertex multi-period counterexample.
- `verify_parallel_chip_firing.py`: Primary exact replay verifier (476 labelled order-2/3 digraph-total pairs, 97 named spectra, 33/33 single-line physical mutants killed).
- `independent_verify_parallel_chip_firing.py`: Independent zero-shared-code verifier using sparse adjacency lists, Tarjan terminal SCC condensation, exact `Fraction` Gauss–Jordan nullspace/potential inversion, Lemma 3/5/6 direct checks, Prisner Eulerian check, and 24/24 physical mutants killed.

# Minimum Number of Distinct Metric Balls Under Bounded Per-Center Distance Multiplicity $k$ and Strict Positive Linear Second-Order Term $\beta_2(n) \ge 1 + \frac{1}{2}n\log_2 n + \frac{n}{10}$ (Evgeniy Petrov & Igor Potapov `arXiv:2612.39688v1`)

> **PRIORITY PREEMPTION & AUTHOR ERRATUM NOTICE (`PREEMPTED`, `-68,099 s` / `-18.92 h`)**: This entry (committed `2026-12-25T07:18:12Z`) is **preempted and mathematically subsumed** by **Lluis Eriksson**, *Exact Minimum Number of Balls in Finite Metric Spaces with Bounded Sphere Multiplicity*, AIRR [`ARR-2026-6ZC4KZ39CG940SJ1`](https://airr.science/papers/ARR-2026-6ZC4KZ39CG940SJ1/) v1 (deposited `2026-12-24T12:23:13Z`, published `2026-12-24T12:25:42Z`), which determines the exact closed-form value $\beta_2(n)$ for every $n \ge 1$ (achieving $\beta_2(8) = 16 < 17 = f_2(8)$ and $\beta_2(16) = 39 < 41 = f_2(16)$) and establishes the sharp linear constant $\liminf_{n\to\infty}(\beta_2(n) - \frac{1}{2}n\log_2 n)/n = \frac{1}{2}\log_2(3/2) \approx 0.29248 > 1/10$. Furthermore, an earlier revision of this file misattributed `arXiv:2612.39688v1` to Fedor Petrov and Vladimir N. Potapov; the actual authors are **Evgeniy Petrov and Igor Potapov**. This directory is retained strictly for transparent archival reproducibility with full credit to Eriksson.

## Target Problem & Exact Scope

**Evgeniy Petrov and Igor Potapov (`arXiv:2612.39688v1`, §2, Theorem 2.5, p. 10)**:

In `arXiv:2612.39688v1`, the authors bound the minimum number of distinct closed balls $\beta(n)$ in an $n$-point metric space where every center has all pairwise distances distinct ($k = 1$, giving $\beta(4) = 9$ and leading asymptotics $n\log_2 n$). Here we generalize the minimum ball number $\beta_k(n)$ to **bounded per-center distance multiplicity $k \ge 1$** (each center sees every nonzero distance value at most $k$ times), resolve $\beta_2(4) = 7$ via complete enumeration of all 4,683 weak orderings on 6 pairs, and establish a strictly positive linear second-order term for $k = 2$ via a tree-entropy charging proof.

*(Exact scope & boundary: The coefficient $1/10$ in the $k = 2$ lower bound is not claimed to be optimal, nor is the recursive upper construction claimed optimal for all $n, k$; together at powers of two $n = 2^m$ they pin $\beta_2(2^m) - (1 + \frac{1}{2}n\log_2 n) = \Theta(n)$ strictly.)*

## Main Theorems

1. **General Bounded-Multiplicity Lower and Recursive Upper Bounds**: For all integers $n \ge 2$ and $k \ge 1$,
   $$\beta_k(n) \ge n + 1 + \left\lceil \frac{n(\lceil \log_2 n \rceil + 1) - 2^{\lceil \log_2 n \rceil} - n}{k} \right\rceil,$$
   and there exists an explicit recursive metric space achieving $\beta_k(n) \le f_k(n)$, where $f_k(1) = 1$ and $f_k(n) = f_k(\lfloor n/2 \rfloor) + f_k(\lceil n/2 \rceil) + \lceil \lfloor n/2 \rfloor / k \rceil + \lceil \lceil n/2 \rceil / k \rceil - 1$. In particular, for $k = 2$ and $n = 2^m$, $f_2(2^m) = (m + 1)2^{m-1} + 1$.
2. **Exact 4-Point Minimum for $k = 2$**: $\beta_2(4) = 7$, certified by complete enumeration of all $4{,}683$ weak orderings of $\binom{4}{2} = 6$ pair distances (`4,398` multiplicity-valid metrics, ball-count spectrum `7:45, 8:198, 9:1353, 10:1728, 11:822, 12:252`).
3. **Strict Positive Linear Second-Order Term for $k = 2$**: For every integer $n \ge 2$,
   $$\beta_2(n) \ge 1 + \frac{1}{2}n\log_2 n + \frac{n}{10}.$$

## Proof Summary

1. **Compressed Ball Tree**: Assigning each proper ball a center and linking it to the next strictly larger ball around that center builds a rooted tree whose leaves are the $n$ singletons and every edge increases cardinality by at most $k$. Compressing degree-1 non-root nodes gives edge-chain lengths $L_e$ satisfying $k L_e \ge s(v) - s(u)$, where $s(v)$ is the actual ball size and $\lambda(v) \le s(v)$ is the descendant leaf count. Telescoping yields $k(|\mathbf{B}_X| - 1) \ge k\sum L_e \ge \sum_v (c(v) - 1)s(v) \ge \sum_v (c(v) - 1)\lambda(v)$, and standard binary expansion gives the ceiling lower bound.
2. **Tree-Entropy Leaf Charging ($k = 2$)**: At each compressed branching node $v$ with $c$ children of leaf counts $n_1, \dots, n_c$ summing to $N = \lambda(v)$ and $j$ singleton-leaf children, letting $H = -\sum (n_i/N)\log_2(n_i/N)$ gives the exact global identity
   $$2\sum L_e - n\log_2 n = \sum_{e=(u,v)} (2L_e - s(v) + s(u)) + \sum_v \big((c(v) - 1)s(v) - N H\big).$$
   Charging $1/5$ per singleton leaf to its unique parent uses three disjoint cases: (i) $c \ge 3$: $(c - 1 - \log_2 c)N \ge (2 - \log_2 3)N > j/5$ since $3^5 = 243 < 256 = 2^8$; (ii) $c = 2, j = 2$: either $s(v) \ge 3$ gives node slack $\ge 1$, or $s(v) = 2$ gives edge slack $2L_e - 1 \ge 1$ on each of the two leaf edges; (iii) $c = 2, j = 1$: $N \ge 3$ gives slack $\ge 3(1 - H(1/3, 2/3)) = 5 - 3\log_2 3 > 1/5$. Every leaf is charged once with disjoint edge slack, yielding $2(|\mathbf{B}_X| - 1) \ge n\log_2 n + n/5$.

## Independent Zero-Float Verification

`verify_petrov_potapov_bounded_mult_balls.py` verifies with pure integer arithmetic (zero floats): the recursive metric construction and exact ball count $f_k(n)$ for all $1 \le n \le 24, 1 \le k \le 5$ and binary powers $m = 1 \dots 10$; the exact integer certificate $3^5 < 2^8$ and local integer entropy charging inequality $2^{\text{power}}\prod h^{5h} \ge n^{5n}$ across all ordered compositions up to $n = 12$; full enumeration of all `4,683` weak orderings on 4 points (`min = 7`); and 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_petrov_potapov_bounded_mult_balls.py
python -B -S -O verify_petrov_potapov_bounded_mult_balls.py
```

## Priority & Attribution Note

1. **External Preemption (`-68,099 s` / `-18.92 h`)**: This result (committed `2026-12-25T07:18:12Z`, `36d625e5a719016f4c55c8dcd6edf19df2d6e3d6`) is **preempted and mathematically subsumed** by **Lluis Eriksson**, *"Exact Minimum Number of Balls in Finite Metric Spaces with Bounded Sphere Multiplicity"*, AIRR working paper [`ARR-2026-6ZC4KZ39CG940SJ1`](https://airr.science/papers/ARR-2026-6ZC4KZ39CG940SJ1/) v1 (deposited `2026-12-24T12:23:13Z`, released `2026-12-24T12:25:42Z`, 13 pp. + pure-`Init` Lean 4.36.0 formalization). Eriksson independently establishes the sharper mod-$r$ tree DP lower bound $\beta_r^*(n) = 1 + \frac{1}{r}(n^{(r)} - n + M_r(n))$ for all $r, n \ge 1$ (Theorem 3), evaluates $\beta_2(n) = \beta_2^*(n)$ **exactly for all $n \ge 1$** via odd Jacobsthal anchors $b_t = (2^{t+1} + (-1)^t)/3$ with explicit metric realizations (Theorems 4–5, confirming $\beta_2(4) = 7$ across all `4,683` preorders and achieving $\beta_2(8) = 16 < 17 = f_2(8)$ and $\beta_2(16) = 39 < 41 = f_2(16)$), and proves the exact second-order linear asymptotics $\liminf_{n\to\infty}(\beta_2(n) - \frac{1}{2}n\log_2 n)/n = \frac{1}{2}\log_2(3/2) \approx 0.29248$ (strictly stronger than our $1/10$).
2. **Author Attribution Erratum**: The base paper `arXiv:2612.39688v1` (§2, Theorem 2.5, p. 10, notation $\beta(n)$) is authored by **Evgeniy Petrov** and **Igor Potapov** (*erratum*: an earlier version of this README misattributed the paper to Fedor Petrov and Vladimir N. Potapov).

## References

- Evgeniy Petrov and Igor Potapov, *On the minimum number of balls in finite metric spaces*, [arXiv:2612.39688v1](https://arxiv.org/abs/2612.39688) [math.CO], December 23, 2026 (`2026-12-23T18:30:26Z`), 19 pp., §2, Theorem 2.5 (p. 10) (DOI: `10.48550/arXiv.2612.39688`).
- Lluis Eriksson, *Exact Minimum Number of Balls in Finite Metric Spaces with Bounded Sphere Multiplicity*, AIRR [`ARR-2026-6ZC4KZ39CG940SJ1`](https://airr.science/papers/ARR-2026-6ZC4KZ39CG940SJ1/) v1 (`2026-12-24T12:23:13Z`), 13 pp. ([PDF](https://airr.science/papers/ARR-2026-6ZC4KZ39CG940SJ1/versions/v1/ARR-2026-6ZC4KZ39CG940SJ1-v1.pdf), ARK: `ark:/77985/a1arr20266zc4kz39cg940sj1.v1`).
- Karsten Keller and Evgeniy Petrov, *Ordinal spaces*, *Acta Mathematica Hungarica* 160(1) (2020), 119–152 (DOI: `10.1007/s10474-019-00972-z`).

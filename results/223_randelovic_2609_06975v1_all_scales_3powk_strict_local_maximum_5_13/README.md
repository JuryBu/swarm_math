# Strict Local Maximality of the $(9, 2, 2)/(13m)$ Distribution at Every Scale $q = 3^k$ (Randelovic-Shao-Xu-Zhang-Zhou `arXiv:2609.06975v1`)

## Target Problem & Exact Scope

**Randelovic, Shao, Xu, Zhang, and Zhou (`arXiv:2609.06975v1`, Theorem 1.1, Conjecture 1.2, and Theorem 1.7)**:

For the 3-term linear equation $x_1 + x_2 - 3x_3 = 0$, Theorem 1.1 establishes $5/13 \le \gamma_{1, 1, -3} \le 1/2 - \delta$ ($\delta > 0$), Theorem 1.7 proves the exact optimum $5/13$ at scale $q = 3$, and Conjecture 1.2 conjectures $\gamma_{1, 1, -3} = 5/13$ globally across all scales.

*(Exact scope & boundary: Here we establish **strict local maximality** of the lifted $(9, 2, 2)/(13m)$ distribution on the probability simplex at **every fixed scale $q = 3^k$** ($k \ge 1$, $m = q/3$) with value $5/13$, without claiming any uniform basin across $k$ or resolving the global Conjecture 1.2. We also record explicit $q = 9$ counterexamples to two tempting but false shortcuts: simultaneous shift-by-3 invariance and the naive block bound $\le 2u^2$.)*

## Main Theorem

For every integer $k \ge 1$, let $q = 3^k$, $m = q/3$, and partition $\mathbb{Z}/q\mathbb{Z}$ into residue classes $A_0, A_1, A_2 \pmod 3$. Define $g^*(r) = 9/(13m)$ for $r \in A_0$ and $g^*(r) = 2/(13m)$ for $r \notin A_0$. Then $g^*$ achieves $\gamma(g^*) = 5/13$ and is a **strict local maximum** of $\gamma$ on the $(q - 1)$-dimensional probability simplex: on a relative open neighborhood of $g^*$ (e.g., $\|g - g^*\|_\infty < 2/(65m)$), $\gamma$ is an exact quadratic polynomial with constant gradient on the simplex and **strictly negative-definite** tangent-space Hessian.

## Proof Summary

1. **Exact Local Quadratic Form**: Near $g^*$, every triple $(i, j, t)$ with $i + j \equiv 3t \pmod q$ stays strictly in the interior of two piecewise branches, giving
   $$3\gamma(g) = 3u^2 + 6vw - \frac{1}{4} \sum_{D} (g_i + g_j - 3g_t)^2, \qquad D = \{(i, j, t) : i, j \in A_0,\; t \notin A_0,\; i + j \equiv 3t \pmod q\},$$
   where $u, v, w$ are the class masses. Direct counting of congruence fibers (each $(i, j)$ with $i + j \equiv 0 \pmod 3$ has exactly 3 solutions $t$; each fixed $t \notin A_0$ has $m$ pairs $(i, j)$) proves constant gradient on each class and orthogonality between class-constant and zero-sum within-class perturbations.
2. **Strict Negative Definiteness**:
   - *Class-constant directions $(-2s, s + t, s - t)$*: linear terms vanish identically at $(9, 2, 2)/13$, and the quadratic form equals $-13s^2/2 - 21t^2/2 < 0$.
   - *Zero-sum within-class directions $f$* ($k \ge 2$): the quadratic form is $-\frac{1}{4}\sum_D (f_i + f_j - 3f_t)^2 \le 0$. Vanishing forces $f_t = 0$ for all $t \notin A_0$ (summing over $i + j \equiv 3t$), hence $f_i = -f_j$ whenever $i + j \equiv 3$ or $6 \pmod 9$. Sharing opposite partners forces $f$ constant on each mod-9 class inside $A_0$, $(3, 3)$ and $(6, 6)$ kill the nonzero mod-9 classes, and zero-sum kills the $0 \pmod 9$ class. Thus $f \equiv 0$.
3. **Explicit $q = 9$ Counterexamples to Naive Shortcuts**:
   - Simultaneous shift by $+3$ fails: $(0, 0, 0)$ satisfies $0 + 0 \equiv 0 \pmod 9$, whereas $(3, 3, 3)$ gives $6 \not\equiv 0 \pmod 9$.
   - The naive block bound $(A_0, A_0, A_1 \cup A_2) \le 2u^2$ fails at $q = 9$, $g(3) = 1/3$, $g(2) = g(5) = g(8) = 2/9$ (giving $1/3 > 2/9$).

## Independent Zero-Float Verification

`verify_randelovic_2609_06975v1_local_max.py` independently constructs the exact Hessian matrix of $4 \cdot 3\gamma$ from congruence sums for $q \in \{3, 9, 27\}$, verifies strict branch separation, constant gradient, exact value `5/13`, exact rational Schur-complement positive definiteness of the negative tangent Hessian, both explicit $q = 9$ counterexamples, and 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_randelovic_2609_06975v1_local_max.py
python -B -S -O verify_randelovic_2609_06975v1_local_max.py
```

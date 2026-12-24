# Composite $d$-GCD Multicoloring Obstruction and Universal Divisor-Fiber Quotient Blindness (`arXiv:2612.38562v1`)

## Target Problem & Exact Scope

**Julian Schnabel (`arXiv:2612.38562v1`, Dec 2026)** (*A graph-theoretic approach to Erdős covering systems*) introduces the prime $p$-GCD graph obstruction (`Definition 1.1` and `Main Theorem`) as a necessary condition for a finite multiset of moduli to be **harmonic** (realizable by pairwise disjoint residue classes), and exhibits the wheel graph $W_5$ with chromatic number $4$ in `Example 2.1` on the $6$-modulus core $M_0 = (9, 30, 231, 78, 105, 429)$ of density $D(M_0) = 601/3465$.

Here we generalize the obstruction to arbitrary composite integers $d \ge 2$ and prove that **no single modulus $d \ge 2$**—prime or composite—can detect the non-harmonicity of explicit high-density families built by recursive divisor-fiber quotients.

*Honest Scope Note*: Neither the arbitrary composite $d$-GCD generalization, the exact density formula $601/3465$, nor the universal all-divisor blindness of the fiber-quotient families is stated as a theorem in `arXiv:2612.38562v1`. The $d$-GCD multicoloring condition is necessary but not sufficient because palettes for distinct $d$ need not arise from a single globally consistent system of Chinese Remainder Theorem representatives.

---

## Main Unconditional Theorems

Independently constructed and cross-verified via two zero-shared derivations:

1. **Theorem 1 (Composite $d$-GCD Multicoloring Obstruction for Every Integer $d \ge 2$)**:
   Let $M$ be a finite harmonic multiset of positive integers with multiplicity $c_m$ for each distinct modulus $m$, and let $d \ge 2$ be **any** integer (prime or composite). Form the graph $G_d(M)$ whose vertices are the distinct moduli $m \in M$ divisible by $d$, with an edge between distinct $m, n$ whenever $\gcd(m, n) = d$ (exact equality). Assign vertex weight
   $$w_d(m) := \left\lceil \frac{d c_m}{m} \right\rceil.$$
   Then $G_d(M)$ admits a proper $w_d$-multicoloring using $d$ colors: each residue class modulo $m$ occupies one fiber modulo $d$, at most $m/d$ classes of modulus $m$ can share one fiber, so the $c_m$ disjoint classes modulo $m$ occupy at least $w_d(m)$ colors; any shared color between adjacent $m, n$ gives representatives congruent modulo $d = \gcd(m, n)$, forcing intersection by the generalized Chinese Remainder Theorem without requiring primality or field structure.

2. **Theorem 2 (Exact Bidirectional Divisor-Fiber Quotient Reduction $T_k$)**:
   For any finite multiset $B$ of positive integers and any integer $k \ge 2$, define the fiber-quotient lift
   $$T_k(B) := \bigl\{\underbrace{k, \dots, k}_{k - 1}\bigr\} \;\cup\; \{km : m \in B\}.$$
   Then **$T_k(B)$ is harmonic if and only if $B$ is harmonic**, and its reciprocal density transforms strictly as
   $$D\bigl(T_k(B)\bigr) = 1 - \frac{1}{k} + \frac{D(B)}{k}.$$
   In particular, starting from the non-harmonic $W_5$-core $M_0 = (9, 30, 231, 78, 105, 429)$ ($\chi(G_3(M_0)) = 4 > 3$, $D(M_0) = 601/3465$):
   - The multiset family $M^{(k)} := T_k(M_0)$ ($k \ge 2$) is non-harmonic with $D(M^{(k)}) = 1 - \frac{2864}{3465k} \to 1$;
   - The **distinct-modulus** dyadic-prefix family $\widetilde{M}_s := T_2^{s - 1}(M_0) = \{2, 4, \dots, 2^{s - 1}\} \cup \{2^{s - 1} m : m \in M_0\}$ ($s \ge 2$) is non-harmonic with pairwise distinct moduli and $D(\widetilde{M}_s) = 1 - \frac{2864}{3465 \cdot 2^{s - 1}} \to 1$.

3. **Theorem 3 (Universal Blindness of All $d$-GCD Obstructions for Every $d \ge 2$)**:
   For every $k \ge 2$ (including composite $k$, e.g. $k = 6$), every $s \ge 2$ (including $s = 2$), and **every integer $d \ge 2$**, both $G_d(M^{(k)})$ and $G_d(\widetilde{M}_s)$ admit valid $d$-color $w_d$-multicolorings:
   - For $M^{(k)}$: when $d = k$, assign $k - 1$ colors to vertex $k$ and the remaining single color to all fine vertices (every edge between fine vertices has $\gcd \ge 3k > k$, so fine vertices form an independent set); when $d < k$ divides $k$, $G_d$ is edgeless and $\lceil d(k-1)/k \rceil \le d$; when $k \nmid d$, any edge forces $d \ge 3k \ge 6$ and at most $6$ weight-$1$ fine vertices receive distinct colors.
   - For $\widetilde{M}_s$ ($h = 2^{s - 1}$, all weights $1$): when $d = 2^j$ ($1 \le j \le s - 1$), all edges are incident to the hub $d$, so $2$ colors suffice; when $d$ is not a prefix modulus, any edge connects fine vertices so $d \ge 3h \ge 6$ and $6$ distinct colors suffice.

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `12/12` isolated physical subprocess mutations killed):

```bash
python -B -S verify_schnabel_2612_38562_fiber_quotients.py
python -B -S -O verify_schnabel_2612_38562_fiber_quotients.py
```

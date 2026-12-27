# Composite $d$-GCD Multicoloring Obstruction and Universal Divisor-Fiber Quotient Blindness (`arXiv:2612.38562v1`)

## Target Problem & Exact Scope

**Ofir Schnabel (`arXiv:2612.38562v1`, 23 Dec 2026)** (*A Weighted GCD-Graph Obstruction to $\mathbb{Z}$-Harmonic Tuples*) introduces the prime $p$-GCD graph obstruction (`Definition 1.1` and `Main Theorem`) as a necessary condition for a finite multiset of moduli to be **$\mathbb{Z}$-harmonic** (realizable by pairwise disjoint residue classes), and exhibits the wheel graph $W_5$ with chromatic number $4$ in `Example 2.1` on the $6$-modulus core $M_0 = (9, 30, 231, 78, 105, 429)$ of density $D(M_0) = 601/3465$.

Here we generalize the obstruction to arbitrary composite integers $d \ge 2$ and prove that **no single modulus $d \ge 2$**--prime or composite--can detect the non-harmonicity of explicit high-density families built by recursive divisor-fiber quotients.

*Honest Scope Note*: Neither the arbitrary composite $d$-GCD generalization, the exact density formula $601/3465$, nor the universal all-divisor blindness of the fiber-quotient families is stated as a theorem in `arXiv:2612.38562v1`. The $d$-GCD multicoloring condition is necessary but not sufficient because palettes for distinct $d$ need not arise from a single globally consistent system of Chinese Remainder Theorem representatives.

> **Same-Repo Sibling Priority Note (`PARTIAL_OVERLAP` on Theorem 1)**: Within `JuryBu/swarm_math`, the composite-modulus $d$-GCD multicoloring generalization (**Theorem 1** below) and low-density examples of all-modulus non-sufficiency were established `7h 33m 53s` earlier (`-27,233 s`) in sibling directory `results/85_schnabel_2612_38562_gcd_graph_obstruction_hierarchy` (commit `c484bcc0f42f714917f54c0c83a69e78a823dfed`, `2026-12-24T15:08:15Z`). The distinct net-new contributions of the present directory are **Theorem 2** (the exact bidirectional divisor-fiber quotient lift $T_k(B)$ driving reciprocal density $D \to 1$, including the pairwise-distinct-modulus dyadic-prefix family $\widetilde{M}_s = T_2^{s-1}(M_0)$) and **Theorem 3** (universal all-divisor $d \ge 2$ blindness across these arbitrarily high-density $D \to 1$ families).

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
   - For $M^{(k)}$: when $d = k$, assign $k - 1$ colors to vertex $k$ and the remaining single color to all fine vertices (every pairwise $\gcd$ among fine vertices is $\ge 3k > k$, so fine vertices form an independent set); when $d < k$ divides $k$, $G_d$ is edgeless and $\lceil d(k-1)/k \rceil \le d$; when $k \nmid d$, $G_d$ is edgeless with all vertex weights $1 \le d$ (every vertex is divisible by $k$, so every pairwise $\gcd$ is a multiple of $k$); when $k \mid d$ and $d > k$, only fine vertices remain and any edge forces $d \ge 3k \ge 6$, so at most $6$ weight-$1$ vertices receive distinct colors.
   - For $\widetilde{M}_s$ ($h = 2^{s - 1}$, all weights $1$): when $d = 2^j$ ($1 \le j \le s - 1$), all edges are incident to the hub $d$, so $2$ colors suffice; when $d$ is not a prefix modulus and $h \nmid d$, $G_d$ is edgeless; when $h \mid d$ and $d > h$, any edge connects fine vertices so $d \ge 3h \ge 6$ and $6$ distinct colors suffice.

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `12/12` isolated physical subprocess mutations killed):

```bash
python -B -S verify_schnabel_2612_38562_fiber_quotients.py
python -B -S -O verify_schnabel_2612_38562_fiber_quotients.py
```

## References

1. Ofir Schnabel, *A Weighted GCD-Graph Obstruction to $\mathbb{Z}$-Harmonic Tuples*, `arXiv:2612.38562v1` [math.CO] (23 Dec 2026), Definition 1.1, Main Theorem, and Example 2.1.
2. Shai Kadosh and Ofir Schnabel, *Prime Factorization and the Structure of Exact Covering Systems*, `arXiv:2611.39050v1` [math.NT] (28 Nov 2026).
3. Leo Margolis and Ofir Schnabel, *The Herzog-Schonheim conjecture for small groups and harmonic subgroups*, Beitrage zur Algebra und Geometrie / Contributions to Algebra and Geometry **60** (2019), no. 3, 399-418, DOI: `10.1007/s13366-018-0419-1`.
4. Magnus M. Halldorsson and Guy Kortsarz, *Multicoloring: Problems and Techniques*, in Mathematical Foundations of Computer Science 2004 (MFCS 2004), Lecture Notes in Computer Science **3153**, Springer (2004), 25-41, DOI: `10.1007/978-3-540-28629-5_2`.
5. A. P. Huhn and L. Megyesi, *On disjoint residue classes* [indexed in Crossref as *On discount residue classes*], Discrete Mathematics **41** (1982), no. 3, 327-330, DOI: `10.1016/0012-365x(82)90030-9`.
6. Bob Hough, *Solution of the minimum modulus problem for covering systems*, Annals of Mathematics **181** (2015), no. 1, 361-382, DOI: `10.4007/annals.2015.181.1.6`.

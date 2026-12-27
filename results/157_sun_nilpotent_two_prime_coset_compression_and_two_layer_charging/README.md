# Index-Preserving Cyclic Compression and Two-Layer Integral Fiber Charging for Two-Prime Nilpotent Disjoint Cosets (`arXiv:0807.2207`)

## Target Problem & Exact Scope

Motivated by **Zhi-Wei Sun**'s disjoint coset index gcd conjecture (*Internat. J. Math.* **17** (2006), no. 9, Conjecture 1.2) and its two-prime nilpotent investigation by **Wan-Jie Zhu** (*On Sun's Conjecture concerning Disjoint Cosets*, `arXiv:0807.2207v1`, *Int. J. Mod. Math.* **3** (2008), no. 2, 197-206) -- asking whether $k \ge 2$ pairwise disjoint left cosets $a_1 G_1, \dots, a_k G_k$ in a finite group $G$ must satisfy $\max_{i < j} \gcd([G : G_i], [G : G_j]) \ge k$ -- we establish two unconditional structural theorems for two-prime finite nilpotent groups $G = P \times Q$ ($|P| = p^\alpha, |Q| = q^\beta$, $p \neq q$ distinct primes, neither Sylow subgroup assumed abelian or normal-coset).

*(Background and prior-art disclosure: (1) Prior to our commit, the unrestricted general-group version of Sun's conjecture was disproved by finite counterexamples -- e.g. Ke Xiang, `10.5281/zenodo.24818450`, 4 December 2026 -- and Zhi-Wei Sun subsequently revised the conjecture on 24 December 2026 in `hexagon:2612.07308v1` (Conjecture 3.1) to require subnormal subgroups $G_i$, which holds automatically for every subgroup of a finite nilpotent group. (2) Prior to our commit, **Cinna Davis** (`1337isnot1337/solved-conjectures`, `research/sun-disjoint-cosets/few-primes.md`, 21 November 2026, Section 4) independently established the same Sylow fiber-rounding inequality used as the charging engine in Theorem 2 below. Theorem 1 below -- index-preserving compression of arbitrary-exponent $P \times C_{q^b}$ onto $\mathbb{Z}/(p^E q^b)\mathbb{Z}$ -- and the two-$p$-layer pigeonhole synthesis remain net-new.)*

1. **Index-Preserving Reduction to Cyclic Groups When One Sylow Factor Is Cyclic ($Q = C_{q^b}$)**:
   - Every subgroup $H \le P \times Q$ splits as $H_P \times H_Q$, so each left coset is a Cartesian rectangle. Because $Q = C_{q^b}$ has a unique subgroup of each index $q^e$, the $Q$-sides form a laminar $q$-ary tree.
   - Along every root-to-leaf path in $Q$, the active $P$-sides are pairwise disjoint in $P$, so their normalized capacities $p^{-a_i}$ sum to at most $1$.
   - Maintaining free capacity in the cyclic $p$-ary tree $\mathbb{Z}/p^E\mathbb{Z}$ ($E = \max a_i$) via base-$p$ digit counts $(c_0, c_1, \dots, c_E)$ initialized at $c_0 = 1$ and splitting the deepest available free block $d \le a$ preserves the invariant $0 \le c_j \le p - 1$ for every $j \ge 1$ (since intermediate levels $d+1, \dots, a$ had count $0$ before splitting). Whenever remaining free mass is at least $p^{E-a}$, the tail mass below level $a$ satisfies $\sum_{j=a+1}^E c_j p^{E-j} \le \sum_{j=a+1}^E (p - 1) p^{E-j} = p^{E-a} - 1 < p^{E-a}$, guaranteeing at least one intact free block at depth $\le a$; sibling $Q$-branches are disjoint and independently clone their parent pool. By CRT this maps any disjoint left-coset family in $P \times C_{q^b}$ to a disjoint coset family in $\mathbb{Z}/(p^E q^b)\mathbb{Z}$ with **identical indices** (illustrated concretely with non-normal cosets in $D_8 \times C_9$).
2. **Unconditional Closure for Arbitrary Non-Abelian $P \times Q$ with At Most Two $p$-Index Layers (All $k \ge 2$)**:
   - Suppose $G = P \times Q$ is an arbitrary two-prime nilpotent group and the $p$-parts $p^{a_i}$ of the indices $n_i = p^{a_i} q^{b_i}$ take at most two distinct values across the $k \ge 2$ pairwise disjoint cosets. Then $\max_{i < j} \gcd(n_i, n_j) \ge k$ unconditionally.
   - Proof via **integral fiber charging** (building on the Sylow fiber-rounding principle of Davis [3]): Assuming all pairwise gcds are $< k$, at most one "large" term ($n_i \ge k$) can lie in each $p$-layer, while fewer than two large terms forces $\ge k - 1$ terms of mass $\ge 1/(k - 1)$ plus one positive term ($> 1$). Hence there are exactly two large terms, one per layer. For the lower-layer large term $i$ with $n_i = A C$, setting $Q_0 = \max_{j \neq i} q^{b_j}$ gives $Q_0 < C$ and $A Q_0 < k$. On each $x \in P$, the remaining active $Q$-cosets cover an integer multiple of $1/Q_0$; when $x$ lies in the $P$-projection of term $i$, positive mass $1/C$ is reserved, forcing that multiple to be at most $(Q_0 - 1)/Q_0$. Averaging uniformly over $x \in P$ charges term $i$ upward from $1/(AC)$ to $1/(A Q_0) \ge 1/(k - 1)$, yielding $\sum_{j \neq i} 1/n_j + 1/(A Q_0) \le 1$, contradicting the presence of $k - 1$ terms of size $\ge 1/(k - 1)$ plus the second large term.

## Independent Verification

Run in standard-library Python 3.9+ (dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 11/11 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_sun_nilpotent_two_layer.py
python -B -S -O verify_sun_nilpotent_two_layer.py
```

## References

1. Wan-Jie Zhu, *On Sun's Conjecture concerning Disjoint Cosets*, International Journal of Modern Mathematics **3** (2008), no. 2, 197-206; preprint arXiv:0807.2207v1 [math.GR], 14 July 2008. https://arxiv.org/abs/0807.2207v1
2. Zhi-Wei Sun, *Finite covers of groups by cosets or subgroups*, International Journal of Mathematics **17** (2006), no. 9, 1047-1064 (Conjecture 1.2). https://doi.org/10.1142/S0129167X06003795
3. Cinna Davis, *Sun's disjoint cosets conjecture: few-primes notes* (`research/sun-disjoint-cosets/few-primes.md`, Section 4: Rounding the available space in a fiber), GitHub repository `1337isnot1337/solved-conjectures`, commit `c086f8d5`, 21 November 2026. https://github.com/1337isnot1337/solved-conjectures/issues/231
4. Ke Xiang, *Disproof of Zhi-Wei Sun's disjoint coset conjecture for general finite groups*, Zenodo, 4 December 2026. https://doi.org/10.5281/zenodo.24818450
5. Zhi-Wei Sun, *New conjectures on disjoint cosets of subnormal subgroups*, HexagonMath `2612.07308v1`, 24 December 2026 (Conjecture 3.1). https://hexagonmath.org/abs/2612.07308v1

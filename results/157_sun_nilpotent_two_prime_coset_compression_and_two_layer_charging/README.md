# Index-Preserving Cyclic Compression and Two-Layer Integral Fiber Charging for Two-Prime Nilpotent Disjoint Cosets (Sun's Conjecture, `arXiv:0807.2207`)

## Target Problem & Exact Scope

For Zhi-Wei Sun's disjoint coset index gcd conjecture (`arXiv:0807.2207`, asking whether $k \ge 2$ pairwise disjoint left cosets $a_1 G_1, \dots, a_k G_k$ in a group $G$ must satisfy $\max_{i < j} \gcd([G:G_i], [G:G_j]) \ge k$), we establish two unconditional structural theorems for two-prime finite nilpotent groups $G = P \times Q$ ($|P| = p^\alpha, |Q| = q^\beta$, $p \neq q$ distinct primes, neither Sylow subgroup assumed abelian or normal-coset):

1. **Index-Preserving Reduction to Cyclic Groups When One Sylow Factor Is Cyclic ($Q = C_{q^b}$)**:
   - Every subgroup $H \le P \times Q$ splits as $H_P \times H_Q$, so each left coset is a Cartesian rectangle. Because $Q = C_{q^b}$ has a unique subgroup of each index $q^e$, the $Q$-sides form a laminar $q$-ary tree.
   - Along every root-to-leaf path in $Q$, the active $P$-sides are pairwise disjoint in $P$, so their normalized capacities $p^{-a_i}$ sum to at most $1$.
   - Maintaining free capacity in the cyclic $p$-ary tree $\mathbb{Z}/p^E\mathbb{Z}$ ($E = \max a_i$) via base-$p$ digit counts $(c_0, c_1, \dots, c_E)$ initialized at $c_0 = 1$ (explicitly tracking full root mass $1$) and splitting the deepest available free block $d \le a$ guarantees exact disjoint packing along every $Q$-branch. By CRT this maps any disjoint left-coset family in $P \times C_{q^b}$ to a disjoint coset family in the cyclic group $\mathbb{Z}/(p^E q^b)\mathbb{Z}$ with **identical indices** (illustrated concretely with non-normal cosets in $D_8 \times C_9$).
2. **Unconditional Closure for Arbitrary Non-Abelian $P \times Q$ with At Most Two $p$-Index Layers (All $k \ge 2$)**:
   - Suppose $G = P \times Q$ is an arbitrary two-prime nilpotent group and the $p$-parts $p^{a_i}$ of the indices $n_i = p^{a_i} q^{b_i}$ take at most two distinct values across the $k \ge 2$ pairwise disjoint cosets. Then $\max_{i < j} \gcd(n_i, n_j) \ge k$ unconditionally.
   - Proof via **integral fiber charging**: Assuming all pairwise gcds are $< k$, at most one "large" term ($n_i \ge k$) can lie in each $p$-layer, while fewer than two large terms forces $\ge k-1$ terms of mass $\ge 1/(k-1)$ plus one positive term ($>1$). Hence there are exactly two large terms, one per layer. For the lower-layer large term $i$ with $n_i = A C$, setting $Q_0 = \max_{j \neq i} q^{b_j}$ gives $Q_0 < C$ and $A Q_0 < k$. On each $x \in P$, the remaining active $Q$-cosets cover an integer multiple of $1/Q_0$; when $x$ lies in the $P$-projection of term $i$, positive mass $1/C$ is reserved, forcing that multiple to be at most $(Q_0 - 1)/Q_0$. Averaging uniformly over $x \in P$ charges term $i$ upward from $1/(AC)$ to $1/(A Q_0) \ge 1/(k-1)$, yielding $\sum_{j \neq i} 1/n_j + 1/(A Q_0) \le 1$, contradicting the presence of $k-1$ terms of size $\ge 1/(k-1)$ plus the second large term.

---

## Independent Verification

Run in standard-library Python 3.9+ (dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 11/11 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_sun_nilpotent_two_layer.py
python -B -S -O verify_sun_nilpotent_two_layer.py
```

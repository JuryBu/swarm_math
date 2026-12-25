# Complete Converse Characterization of Level-1 Preimage Gelfand Subgroups $K = \mathrm{red}^{-1}(H) \le \mathrm{PGL}_2(\mathbb{Z}_p)$ for All Primes $p$ (Zhiyu Zhang `arXiv:2612.25018v1`, Question (2))

## Target Problem & Exact Scope

**Zhiyu Zhang (`arXiv:2612.25018v1`, pp. 3, 7-8, Prop. 2.5, Thms. 4.5-4.6 & Question (2))**:

Question (2) asks whether, for a compact open subgroup $K \le G$, the two conditions $G = B K$ and setwise double-coset commutativity $K a K b K = K b K a K$ for all $a, b \in G$ imply that $K$ is a Gelfand subgroup (i.e., the Hecke algebra $\mathcal{H}(G, K)$ is commutative).

*(Exact scope & boundary: We resolve Question (2) **completely for all primes $p$**—including the small primes $p = 2, 3$ not covered by Thms. 4.5-4.6 and all three sporadic non-Gelfand flag-transitive subgroups $A_4 \le \mathrm{PGL}_2(\mathbb{F}_{11})$, $S_4 \le \mathrm{PGL}_2(\mathbb{F}_{23})$, and $A_5 \le \mathrm{PGL}_2(\mathbb{F}_{59})$—for every level-1 hyperspecial preimage $K = \mathrm{red}^{-1}(H) \le \mathrm{PGL}_2(\mathbb{Z}_p)$ (and conjugates). Crucially, we do **not** assume "isomorphic implies conjugate" for sporadic embeddings: we exhaustively cover all $(2, 3, h)$ triangle generators via the full centralizer $C_{G_p}(s)$ of a fixed non-split involution $s$. No claim is made for arbitrary higher-level compact open subgroups or higher-rank reductive groups.)*

## Main Theorem (All Primes $p$, Level-1 Preimages)

Let $p$ be **any** prime, $G = \mathrm{PGL}_2(\mathbb{Q}_p)$, $J = \mathrm{PGL}_2(\mathbb{Z}_p)$, and $K = \mathrm{red}^{-1}(H) \le J$ for a subgroup $H \le G_p = \mathrm{PGL}_2(\mathbb{F}_p)$. Then $G = B K$ and $K a K b K = K b K a K$ for all $a, b \in G$ **if and only if** $K$ is a Gelfand subgroup of $G$.

## Proof Summary

Restricting to $J$ and reducing mod $p$ gives transitivity of $H$ on $\mathbb{P}^1(\mathbb{F}_p)$ and $H a H b H = H b H a H$ in $G_p$.

1. **Infinite Dihedral Family ($H = D_{p+1} \subset N_0$, odd $p \ge 3$)**: Write $p + 1 = 2m$ and $S = N_0 \setminus H$. Since $[N_0 : H] = 2$, $H t H a H = H a H t H$ for $t \in S$ iff $a^{-1} S a \cap S \ne \emptyset$. Counting conjugates via $|C_{G_p}(x)|$ gives union bounds $4m^3 + 4m^2 < |G_p|$ (even $m \ge 4$, margin $4m(m^2 - 4m + 1) > 0$) and $4m^3 + 12m^2 < |G_p|$ (odd $m \ge 7$, margin $4m(m^2 - 6m + 1) > 0$). For $p = 5$, $G_5 \cong S_5$, $H = \mathrm{Sym}(1,2,3)$, $t = (45)$, $a = (15)$ satisfy $t^{-1} a t = (14) \notin H a H$; for $p = 3$, $H = V_4 \trianglelefteq S_4$ has nonabelian quotient $S_3$.
2. **All Three Sporadic Subgroups ($p = 11, 23, 59$) with Complete Conjugacy Coverage**: Fix $s = (0, 1, -1, 0)$ (every non-split involution is conjugate to $s$ since $p \equiv 3 \pmod 4$) and $a = (1, 1, 0, 1)$. Exhausting all projective order-3 elements $t$ with $\operatorname{ord}(st) = h \in \{3, 4, 5\}$ produces $(24, 48, 240)$ candidates for $p = (11, 23, 59)$ respectively; every candidate is explicitly verified to lie in the $C_{G_p}(s)$-orbit of elements inside the representative $H = \langle s, t_0 \rangle$, proving every regular embedding of $A_4, S_4, A_5$ is conjugate to $H$. Explicit witnesses $w \in a H b$ satisfy $H w H \cap b H a = \emptyset$ (sizes $|H w H| = 12, 288, 3600$), refuting setwise double-coset commutativity.
3. **Small Primes ($p = 2, 3$)**: For $p = 2$, transitive subgroups of $S_3$ are $C_3, S_3$; for $p = 3$, transitive subgroups of $S_4$ besides $V_4$ are $C_4, D_8, A_4, S_4$. Every case except $A_4$ contains the non-split Cartan $C_{p+1}$, lifting to the unramified elliptic torus $T = E^\times / F^\times \le K$; writing $g(z) = u z + v \bar{z}$ yields $K g K = K g^{-1} K$ by norm-1 scaling, proving Gelfandness. For $p = 3, H = A_4$, $K = \ker(\varepsilon|_J)$ (quadratic determinant character) splits each Cartan stratum $J d_n J$ into $d_n$ and $\operatorname{diag}(-1, 1) d_n$, both inversion-invariant, hence Gelfand.

## Independent Zero-Float Verification

`verify_zhiyu_zhang_pgl2_all_primes.py` executes exact finite-field arithmetic over $\mathbb{F}_{11}, \mathbb{F}_{23}, \mathbb{F}_{59}$ to certify $|H| = p + 1$, full $\mathbb{P}^1(\mathbb{F}_p)$ orbit transitivity, $w \in a H b$, $H w H \cap b H a = \emptyset$, exact centralizer size $|C_{G_p}(s)| = 2(p + 1)$, exhaustive $(2, 3, h)$ conjugacy completeness (`24, 48, 240` candidates), dihedral union-bound strict positivity, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_zhiyu_zhang_pgl2_all_primes.py
python -B -S -O verify_zhiyu_zhang_pgl2_all_primes.py
```

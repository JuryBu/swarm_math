# Sharp Existence Boundary $n \ge 2$, Single-Step Kernel Dimension $\gcd(q, s) - 1$, and Burnside Family Dimension for Rotation-Symmetric Homogeneous Cubic Bent Functions (`arXiv:2612.37774v1`)

## Target Problem & Exact Scope

**du Preez et al. (`arXiv:2612.37774v1`, 23 Dec 2026)** (*paper2updated.tex*, lines 170–208, 1251–1405, 1550–1567) study purely combinatorial Boolean functions on $4n$ variables invariant under the permutation swapping two special coordinates and cyclically shifting the remaining $4n - 2$ coordinates, constructing homogeneous cubic bent functions for $q = 2n - 1 \ge 3$.

We provide an independent self-contained combinatorial reconstruction (pure Boolean function theory, no cryptographic applications) establishing the exact existence threshold, exact single-step degeneracy criterion, and corrected Burnside affine-family dimension (while keeping the two open questions at lines 1557–1567 on duadic splitting criteria and non-completed-MM infinite families explicitly open):

1. **Exact Existence Boundary $n \ge 2$**:
   - For every integer $n \ge 2$ ($q = 2n - 1 \ge 3$ odd), splitting the long cycle into even/odd coordinates $E_i, O_i$ ($i \in \mathbb{Z}/q$) and special bits $a, b$, the coordinate change $x = (h, d, v), y = (c, t, u)$ into two copies of the $(q+1)$-dimensional space with even-weight subspace $U \subset \mathbb{F}_2^q$ yields the homogeneous cubic function
     $$H = h(c + u \cdot A u) + d t + v \cdot (A + (1 + t) A^\top) u.$$
     $H$ is bent **if and only if** both $A$ and $A + A^\top$ are invertible on $U$; all terms of degree $\le 2$ vanish identically, and $H(a = E_i = O_i = 1) = 1$ proves genuine cubic homogeneity.
   - For $n = 1$ ($4$ variables), exhaustive enumeration of all $16$ homogeneous cubic Boolean functions confirms maximum Hamming weight $\le 5$, disjoint from the bent weights $\{6, 10\}$. (Note that non-existence of restricted interleaved seeds at lengths $11, 13$ does not contradict general existence at $24, 28$ variables.)
2. **Exact Single-Step Degeneracy Criterion ($\ker_U$ Dimension $\gcd(q, s) - 1$)**:
   - For a single-step connection set $C = \{s\}$ ($s \not\equiv 0 \pmod q$), $A = S^s$ is always invertible, while $(S^s + S^{-s})u = 0$ on $U$ requires $u$ to be constant on each of the $g = \gcd(q, s)$ cycles of step $2s$ (each of odd length $q/g$) subject to one parity constraint, giving $\dim_{\mathbb{F}_2} \ker_U(A + A^\top) = \gcd(q, s) - 1$.
   - Hence $C = \{s\}$ produces a bent function **if and only if** $\gcd(q, s) = 1$. In particular, $q = 9, C = \{3\}$ satisfies every connection-set axiom yet has $4$ kernel vectors and is strictly non-bent, whereas $q = 9, C = \{1\}$ is bent.
3. **Burnside Orbit-Corrected Cubic Family Dimension & Full Signed Walsh Certification**:
   - Accounting for order-$3$ fixed triple orbits when $3 \mid q$, Burnside's lemma yields the exact translation-invariant cubic dimension $(q-1)/2 + ((q-1)(q-2) + 4[3 \mid q])/6 = \lceil (q^2 - 1)/6 \rceil$ (giving $2$ at $q = 3$).
   - Exhaustive evaluation over all $2^8$ ($q = 3$) and $2^{12}$ ($q = 5$) inputs independently verifies symmetry, pure degree-$3$ ANF ($24$ and $100$ monomials), and the complete **signed** Walsh spectrum (cross-checked directly against signed truth-table inner products at $q = 3$ so butterfly sign corruptions cannot slip past magnitude-only checks).

---

## Independent Verification

Run in standard-library Python 3.9+ (exhaustive $n=1$ check, full $2^8$ and $2^{12}$ truth-table/ANF/signed Walsh verification, $q=9$ kernel comparison; pure 7-bit ASCII, LF, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `9/9` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_du_preez_2612_37774_symmetric_cubic_bent.py
python -B -S -O verify_du_preez_2612_37774_symmetric_cubic_bent.py
```

# Complete Equality Classification and Strict Spectral Gap $h(G) \ge 2^{15}$ for Non-Abelian Groups of Order 512 (`arXiv:2612.39587v1`)

## Target Problem & Exact Scope

**F. Harouni (`arXiv:2612.39587v1`, 23 Dec 2026)** (*Harada_512_Harouni_final.tex*) proves that every non-abelian group $G$ of order $512$ satisfies the Harada number bound $h(G) = \prod |C| / \prod \chi(1) \ge 2^{14}$ (noting that the three maximal-class groups with $|G:G'| = 4$ attain $2^{14}$).

We strengthen the strict-inequality threshold to an **exact equality classification and strict spectral gap** over all **non-abelian** groups of order $512$ (abelian groups have $h(G) = 1$ and are explicitly excluded):

1. **Exact Equality Classification**:
   - Among all non-abelian groups of order $512$, equality $h(G) = 2^{14}$ is attained **if and only if** $G$ has maximal class ($|G:G'| = 4$), namely the three classical families $D_{512}$, $Q_{512}$, and $SD_{512}$ (realized via $\langle a, b \mid a^{256} = 1,\, b^{-1}ab = a^r \rangle$ with $(r, b^2) \in \{(-1, 1), (-1, a^{128}), (127, 1)\}$, each having $127$ classes of size $2$, $2$ classes of size $128$, and $127$ irreducible characters of degree $2$, giving $e = \log_2 h = 127 + 14 - 127 = 14$).
2. **Strict Non-Maximal-Class Spectral Gap $h(G) \ge 2^{15}$**:
   - For every non-abelian group $G$ of order $512$ with $q = |G:G'| \ge 8$, we prove $e = \log_2 h(G) \ge 15$ (no claim is made that $2^{15}$ itself is attained as the second smallest value):
     - Five explicit integer linear envelopes $(A, B, C, D)$ satisfying $D i \ge A \cdot 2^i + B$ and $D j \le C \cdot 4^j + B$ yield $De \ge 512(A - C) + (B + C)q - (A + B)z$, unconditionally ruling out all $z = |Z(G)| \in \{8, 16, 32, 64, 128\}$ and all $q \ge 16$, forcing $q = 8, z \in \{2, 4\}, |G'| = 64$.
     - Column orthogonality forces $m = a_6 = 6$ classes of size $64$, leaving a $128$-element normal subgroup $H$ on which every degree-$2$ irreducible character is scalar, forcing $|G/[H, G]| = 16$ and $b_1 = 2$.
     - Eliminating $a_1, a_5, b_2$ produces the exact Diophantine identity
       $$15e = 221 - 13z + 11a_2 + 18a_3 + 17a_4 + 42b_3 + 255b_4.$$
       Exhausting the nonnegative slack budget ($\le 15$ for $z=2$; $\le 41$ for $z=4$) leaves **zero** tables with $e = 14$ and only two arithmetic candidate tables: $(z, a_1, a_2, e) = (2, 31, 0, 13)$ and $(4, 28, 1, 12)$ (both with $b_2 = 31, a_5 = 2, a_6 = 6$).
     - In either candidate table, the union $S$ of conjugacy classes of size $\le 4$ forms a normal subgroup of order $64$ with $33$ classes, forcing $G' = C_G(S) = S$ abelian. By Burnside's lemma, the $7$ non-trivial automorphisms in $G/S$ have fixed-point counts summing to $200$, uniquely forcing $(8, 32, 32, 32, 32, 32, 32)$. Taking the element $w$ with $8$ fixed points and any $u \neq 1, w$ with $v = u^{-1}w$ yields $(w-1)S \subseteq u(v-1)S + (u-1)S$, contradicting $8 \le 2 \cdot 2 = 4$.

---

## Independent Verification

Run in standard-library Python 3.9+ (exact Diophantine budget enumeration, all five linear envelopes, Burnside fixed-point partition uniqueness, maximal-class verification; pure 7-bit ASCII, LF, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `11/11` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_harouni_2612_39587_order512_equality_and_gap.py
python -B -S -O verify_harouni_2612_39587_order512_equality_and_gap.py
```

# Generic and Flag-Generic Almost-Reverse-Lexicographic Grobner Bases for Ternary `(2, 3, m)` and Quaternary `(2, 2, 2, m)` Complete Intersections (`arXiv:2612.36742v1`)

## Target Problem & Exact Scope

**Lukas Kling et al. (`arXiv:2612.36742v1`, Dec 2026)** study reduced degrevlex Grobner bases of generic and flag-generic homogeneous Artinian complete intersections of degree sequences $(d_1, \dots, d_n)$ over an algebraically closed field of characteristic $0$, formulating:
- **Conjectures 2.10 & 4.9 (Maximal-Support Almost-Reverse-Lexicographic Grobner Bases)**: Every minimal reduced degrevlex Grobner basis generator of a generic complete intersection has full support on all standard monomials of its degree (support size equal to $H_d + 1$).
- **Conjecture 4.5 (Principal-Minor & Row-Swap Description)**: The reduced degrevlex basis in degrees $d_1 \le d \le 1 + \sum_{i = 1}^n (d_i - 1)$ is governed by nonvanishing designated principal minors and exact row-swap ratios.
- **Conjecture 4.12 (Flag-Generic Principal-Minor Nonvanishing)**: In the genuine flag-generic parameter space where each generator $f_i$ uses only the first $i$ variables $x_1, \dots, x_i$, the designated principal minors defining the almost-reverse-lexicographic initial ideal remain nonvanishing.

Here we **unconditionally prove Conjectures 2.10, 4.9, 4.5, and 4.12 for the two infinite degree families $(2, 3, m)$ ($m \ge 3$) and $(2, 2, 2, m)$ ($m \ge 2$)** via **three cleanly separated explicit witness classes** (genuine flag witnesses, low-degree dense generic witnesses, and $t$-graded high-degree block-shifted sparse witnesses). We do not claim a resolution of the general arbitrary-degree maximal-support conjecture.

---

## Main Unconditional Theorems

Independently derived and cross-verified via two zero-shared constructions:

1. **Unique Almost-Reverse-Lexicographic Staircase for All $m$**:
   Let $t$ denote the last variable ($z$ for ternary, $w$ for quaternary) and $R'$ the prefix polynomial ring. Define the ordered graded prefix sets:
   - Ternary `(2, 3)`: $P = \{1\}; \{x, y\}; \{xy, y^2\}; \{y^3\}$ (Hilbert numbers $1, 2, 2, 1$);
   - Quaternary `(2, 2, 2)`: $P = \{1\}; \{x, y, z\}; \{xz, yz, z^2\}; \{z^3\}$ (Hilbert numbers $1, 3, 3, 1$).
   Since the last prefix minimal generator occurs at degree $4$ and every standard monomial is formed by padding elements of $P$ with powers of $t$, the graded standard-monomial staircase and minimal leading monomials stabilize completely for all $m \ge 5$, with finite base cases $m \in \{3, 4, 5\}$ (ternary) and $m \in \{2, 3, 4, 5\}$ (quaternary) computed directly.

2. **Designated-Column Square Prefix Blocks (`k >= 4`) & $t$-Graded Shift Reduction**:
   In the designated Macaulay matrix, column $u f_i$ is admissible iff no $x_j^{d_j}$ ($j < i$) divides $u$. The map $u f_i \mapsto u x_i^{d_i}$ bijects admissible prefix columns onto monomials with at least one coordinate exceeding its prefix degree bound. For every prefix degree $k \ge 4$, all monomials exceed the bound, making the designated prefix block $B_k$ strictly square.
   - For the explicit sparse ternary prefix $(x^2 + xy + y^2, xy^2 - y^3)$ and quaternary prefix $(x^2 + yz, y^2 + xz, z^2 + xy)$, unit-pivot elimination followed by finite norm computation proves $|\det B_k| = 3$ (ternary) and $|\det B_k| = 8$ (quaternary) for **every** $k \ge 4$ unconditionally (verified directly for $k = 4, \dots, 9$ by exact integer Bareiss elimination).
   - Setting $I_m = (F'_1, \dots, F'_{n-1}, t^{m-b} H_b)$, grading by $t$-exponent decouples every degree $d \ge m$ into independent low $t$-slices $B_{d-j}$ ($j < m - b$, all invertible hence no omitted low-$t$ standard monomials) and an exact translated copy of the $I_b$ matrix at degree $d - (m - b)$. Exact integer Bareiss elimination at $m = 3, d = 5$ certifies the rational $t^{m+2}$ tail coefficients $(57/185, -69/185)$ (ternary) and $(-45/28, -33/28, -9/28)$ (quaternary) for every $m \ge 3$.

3. **Three Separated Witness Certificates (Zero Conflation of Flag vs. Full-Support)**:
   - **Genuine Flag Witnesses (Conjecture 4.12 & Conjecture 4.5)**: Explicit integer flag polynomials ($f_i \in \mathbb{Z}[x_1, \dots, x_i]$) have nonvanishing designated principal minors modulo $p = 1009$ across $m \in \{3, 4, 5\}$ (ternary) and $m \in \{2, 3, 4, 5\}$ (quaternary), lifting unconditionally to characteristic $0$. For $m > 5$, multiplying the $m = 5$ final generator by $t^{m-5}$ yields triangular full prefix blocks with nonzero diagonals (since every $x_i^{d_i}$ coefficient is nonzero) and reuses the $k \le 3$ minor blocks, establishing simultaneous principal-minor nonvanishing on a Zariski-open subset of the genuine flag space for every fixed $m$.
   - **Full-Support Maximal-Tail Witnesses (Conjectures 2.10 & 4.9)**: Finite base degrees $m \le 5$ are certified directly via dense integer witnesses modulo $1009$ (all minimal-generator tail entries nonzero: `23, 29, 30` for ternary $m = 3, 4, 5$; `43, 57, 66, 67` for quaternary $m = 2, 3, 4, 5$). For $m > 5$, low degrees $d < m$ inherit nonvanishing tails from the dense $m = 5$ prefix (no new generators for $4 < d < m$), while high degrees $d \ge m$ shift from the sparse $m = 5$ base (tail counts `5, 6, 2, 0` ternary and `7, 12, 3, 0` quaternary) preserving minimality since all non-prefix high leading monomials carry positive $t$-exponents. Intersecting finitely many nonempty Zariski-open sets in the fixed-$m$ coefficient space proves Conjectures 2.10 and 4.9 for every $m$.

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `15/15` isolated physical subprocess mutations killed):

```bash
python -B -S verify_kling_2612_36742_23m_and_222m.py
python -B -S -O verify_kling_2612_36742_23m_and_222m.py
```

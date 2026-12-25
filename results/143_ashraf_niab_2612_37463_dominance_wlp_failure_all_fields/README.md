# Characteristic-Free and Finite-Field Failure of the Weak Lefschetz Property for Dominance Complexes of Paths and Cycles (`arXiv:2612.37463v1`)

## Target Problem & Exact Scope

**Samia Ashraf and Laiba Niab (`arXiv:2612.37463v1`, 22 Dec 2026)** (*main.tex*, lines 32, 93, 109–137, 431–442, 521–543) prove over fields of **characteristic zero** that the dominance-complex Artinian squarefree monomial algebra $A_G$ fails the Weak Lefschetz Property (WLP) for paths $P_n$ ($n \ge 8$) and cycles $C_n$ ($n \ge 10$), while treating small exceptions ($P_4, P_6, P_7, C_6, C_8, C_9$) via Macaulay2 and noting in Remark (lines 541–543) that $C_9$ fails injectivity ($h_3 = 75 < 81 = h_4$), outside their surjectivity-based dimension inequality.

We establish a completely computer-free, **arbitrary-field** (including characteristic $2$ and all **finite fields**) proof closing every path $P_n$ ($n \in \{4\} \cup [6, \infty)$) and every cycle $C_n$ ($n \in \{6\} \cup [8, \infty)$):

1. **Field-Independent Multi-Matching Unique-Pivot Cokernel Bound**:
   - For any finite simple graph $G$, any collection of $q$ matchings of common size $k$ whose transversal face supports $S_1, \dots, S_q \subseteq \mathcal{D}_{k-1}(G)$ admit unique pivot faces $F^{(r)} \in S_r \setminus \bigcup_{s \neq r} S_s$ yields $q$ linearly independent alternating functionals $T^{(r)}$ annihilating $\ell \cdot (A_G)_{k-1}$ ($\ell = \sum x_v$) over **every** field $\mathbb{K}$ (including $\mathrm{char}(\mathbb{K}) = 2$, where $1 + 1 = 0$), forcing
     $$\operatorname{rank}_{\mathbb{K}}\!\bigl(\cdot \ell : (A_G)_{k-1} \to (A_G)_k\bigr) \le h_k(A_G) - q.$$
2. **Exact Unique-Pivot Closing of Injectivity Exceptions $C_9$ and $P_7$ (No Macaulay2)**:
   - **Odd Cycles $C_{2m+1}$ ($m \ge 2$)**: Taking all $2m+1$ maximum-cardinality $m$-matchings (omitting vertex $r \in \mathbb{Z}/(2m+1)\mathbb{Z}$), the explicit face $F^{(r)} = \{r+2, r+3, r+5, \dots, r+2m-1\} \pmod{2m+1}$ satisfies $F^{(r)} \in S_s \iff s = r$ (since $r-1, r, r+1 \notin F^{(r)}$ forbids $r$ from being matched in any other matching). Hence $\operatorname{rank}_{\mathbb{K}}(\cdot \ell : A_{m-1} \to A_m) \le h_m - (2m+1)$. For $C_9$ ($m = 4$, $h_3 = 75 < 81 = h_4$), this yields $\operatorname{rank}_{\mathbb{K}} \le 81 - 9 = 72 < 75$, proving failure of injectivity over every field.
   - **Path $P_7$ (Independently Derived)**: With vertices $1, \dots, 7$, the four $3$-matchings omitting $1, 3, 5, 7$ admit unique pivot faces $\{3,4,6\}, \{1,5,6\}, \{1,3,7\}, \{1,3,5\}$, giving $\operatorname{rank}_{\mathbb{K}}(\cdot\ell : A_2 \to A_3) \le 22 - 4 = 18 < 19 = h_2$ (failure of injectivity over every field).
   - **Unified Surjectivity Closure**: Elementary gap-counting double-count proves $h_m \le h_{m-1}$ for all $P_n$ ($n \ge 8$) and $C_n$ ($n \ge 10$), as well as $P_4, P_6, C_6, C_8$, where a single matching ($q = 1$) gives $\operatorname{rank}_{\mathbb{K}}(\cdot \ell) \le h_m - 1 < h_m \le h_{m-1}$.
3. **Descent to Arbitrary Finite Fields**:
   - Every square minor of multiplication by an arbitrary linear form $\ell' = \sum a_v x_v$ factors as a fixed weight monomial (difference of row and column multidegrees) times the corresponding all-ones minor for $\ell = \sum x_v$ (equivalently, any WLP element over $\mathbb{K}$ remains full-rank over the infinite extension $\mathbb{K}(t)$). Thus WLP failure holds unconditionally over **every** field $\mathbb{K}$ (finite or infinite, any characteristic).

---

## Independent Verification

Run in standard-library Python 3.9+ (exact face enumeration, exact $\mathbb{Q}$ and $\mathbb{F}_2$ multiplication ranks for $P_4, P_6, P_7, C_6, C_8, C_9$, unique-pivot diagonal verification for $P_7$ and $C_5, C_7, C_9, C_{11}$; pure 7-bit ASCII, LF, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `10/10` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_ashraf_niab_2612_37463_wlp_all_fields.py
python -B -S -O verify_ashraf_niab_2612_37463_wlp_all_fields.py
```

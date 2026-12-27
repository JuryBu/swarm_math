# Arbitrary-Run Translation-Elimination Formula, Complete Embedding Classification, and Exact Three- and Four-Run Formulas for Convex Path Extractions in ASM Join-Irreducible Posets (Kogiso `arXiv:2612.38378v1`)

## Target Problem & Exact Scope

**Takeyoshi Kogiso (*Convex extraction and boundary determinants of order-ideal polynomials, with applications to type A friezes and alternating sign matrices*, `arXiv:2612.38378v1`, pp. 10–11 Question 7.8 & p. 14 §9 Question (1))**:

Let $\Pi_n$ be the tetrahedral poset of join-irreducible elements of the alternating sign matrix lattice of order $n$, parametrized by nonnegative integer vectors $(a, d, b, c)$ with $a + d + b + c = n - 2$ (reordering Kogiso's eq. (8) coordinates $(a, b, c, d)$ to group the two source coordinates $\{a, d\}$ and two target coordinates $\{b, c\}$) where cover relations decrease one source coordinate $s \in \{a, d\}$ by $1$ and increase one target coordinate $t \in \{b, c\}$ by $1$. Given a signed path word $\sigma \in \{+, -\}^{N - 1}$ with $r$ maximal monotone runs, determine the minimal order $n_{\min}(\sigma)$ admitting an order-convex embedding of $\sigma$ into $\Pi_n$.

*(Exact scope & boundary: We eliminate the unbounded search over both ambient order $n$ and starting vertex by proving an **exact $4^r$-direction finite translation-elimination formula** valid for **every** finite word $\sigma$ of arbitrary run count $r$, together with a complete classification of all oriented rooted order-convex embeddings in $\Pi_n$. We also prove the exact closed formula for every 3-run word $+^A -^B +^C$ and the exact 4-run family $(k-1, k, k, k-1)$ achieving $m = k$ vs. the upper bound $2k + 2$. This is an exponential-in-$r$ exact formula rather than a polynomial-time closed form; prior small exhaustions for $N \le 7$ are not claimed as new.)*

## Main Theorem (Translation-Elimination & Classification)

Let $\sigma$ have $r$ monotone runs of lengths $(\ell_1, \dots, \ell_r)$ and alternating signs $d_j \in \{+1, -1\}$. For each run-direction assignment $\delta = ((s_1, t_1), \dots, (s_r, t_r)) \in (\{0,1\} \times \{2,3\})^r$, define the anchored walk $w_0 = 0, w_1, \dots, w_{N-1} \in \mathbb{Z}^4$ by adding $d_j (e_{t_j} - e_{s_j})$ along run $j$. Call $\delta$ **valid** if for every pair $0 \le i < j \le N - 1$ spanning both signs $+1$ and $-1$, the signed difference vector
$$\Delta(i, j) = \bigl(-(w_j[0] - w_i[0]),\; -(w_j[1] - w_i[1]),\; w_j[2] - w_i[2],\; w_j[3] - w_i[3]\bigr)$$
has both a strictly positive and a strictly negative coordinate. Then:

1. **Exact Minimal Order (Arbitrary $r$)**:
   $$n_{\min}(\sigma) = 2 + \min_{\delta \text{ valid}} \sum_{h=0}^{3} \bigl(-\min_{0 \le i < N} w_i[h]\bigr).$$
2. **Complete Embedding Classification**: In $\Pi_n$, the oriented rooted order-convex embeddings of $\sigma$ are precisely the shifted walks $w_i + t$ for valid $\delta$ and integer shifts $t \in \mathbb{Z}^4$ satisfying $t_h \ge -\min_i w_i[h]$ and $\sum_{h=0}^3 t_h = n - 2$.
3. **Exact 3-Run Closed Formula**: For $\sigma = +^A -^B +^C$ ($A, B, C \ge 1$), $m_{\min} = n_{\min} - 2$ equals $\max(A, B, C)$ if $B > \min(A, C)$ and $A + C$ if $B \le \min(A, C)$.
4. **Exact 4-Run Family**: For runs $(k-1, k, k, k-1)$ ($k \ge 2$), $m_{\min} = k$ (strictly half of the $2k + 2$ naive bound).

## Proof Sketch

Order-convexity forces adjacent path vertices to be covers. If two consecutive steps in the same monotone run used distinct cover directions, swapping them yields an intermediate vertex and a diamond interval not contained in the path; hence direction is constant on each run. Non-monotone pairs $(i, j)$ must be incomparable in $\Pi_n$, which is precisely the sign-change condition on $\Delta(i, j)$; conversely, within any monotone run two coordinates stay fixed and the other two have constant sum, forcing the ambient interval to be the walked integer chain. Since the partial order is translation-invariant, shifting each coordinate to minimum $0$ minimizes $\sum t_h = n - 2$ without extra constraints.

## Independent Zero-Float Verification

`verify_kogiso_asm_translation_elimination.py` exhaustively evaluates the $4^r$ translation-elimination formula across all 27 three-run words $(A, B, C) \in \{1, 2, 3\}^3$ against the piecewise closed form, verifies the four-run family $(k-1, k, k, k-1)$ achieving $m_{\min} = k$ for $k = 2, 3, 4, 5$ (including explicit four-direction witness verification), and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_kogiso_asm_translation_elimination.py
python -B -S -O verify_kogiso_asm_translation_elimination.py
```

## References

1. Takeyoshi Kogiso, *Convex extraction and boundary determinants of order-ideal polynomials, with applications to type A friezes and alternating sign matrices*, preprint (23 Dec 2026), `arXiv:2612.38378v1` [math.CO], DOI: `10.48550/arXiv.2612.38378` (Section 7.2 eq. (8), p. 10; Section 7.3 Question 7.8, p. 11; Section 9 Question (1), p. 14).
2. Internal companion predecessor `results/102_kogiso_2612_38378_asm_threshold_poset_convex_paths_and_boundary_det` (commit `4e631f51`, `2026-12-24T19:35:14Z`).
3. Post-commit independent overlap note: Zixuan He, *Minimum order and enumeration of convex paths in the ASM poset*, WorldResearchState `WRS-P012836-v1` (PDF compiled `2026-12-26T21:40:23Z`, published `2026-12-27`, +37.07 h after commit `bb75fca8`).

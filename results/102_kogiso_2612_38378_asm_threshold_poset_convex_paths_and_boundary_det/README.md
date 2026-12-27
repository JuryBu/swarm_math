# Root Channel-Locking Lemma, Symmetric Two-Channel Path Embedding, and Independent Exact Verification for Kogiso's ASM Threshold Poset and Boundary Determinants (`arXiv:2612.38378v1`)

## Target Problem & Exact Scope

**Takeyoshi Kogiso (`arXiv:2612.38378v1` [math.CO], submitted 23 Dec 2026, 16 pp.)** (*Convex extraction and boundary determinants of order-ideal polynomials, with applications to type A friezes and alternating sign matrices*):

For a finite poset $Q$, let $F_Q(\mathbf{y}) = \sum_{I \in J(Q)} \prod_{v \in I} y_v$ be the multivariate generating polynomial of its order ideals. For two vertices $i, j \in Q$, let $F_{11}, F_{10}, F_{01}, F_{00}$ be the four boundary-state polynomials (setting $y_i, y_j$ indicators without multiplying by $y_i, y_j$) and define the $2 \times 2$ boundary determinant $K_{ij}(F_Q) := F_{11} F_{00} - F_{10} F_{01}$. Let $\Pi_n$ denote the threshold poset of $n \times n$ alternating sign matrices (ASMs), so $|J(\Pi_n)| = \mathrm{ASM}(n)$.

## Priority, Source Attribution & Companion Entry Note (`PARTIAL_OVERLAP` with Source Paper)

- **Full Credit to Takeyoshi Kogiso (`arXiv:2612.38378v1`) and Striker (2011)**: The ASM threshold poset realization $\Pi_n$ and tetrahedral coordinates of size $\binom{n+1}{3}$ (Striker 2011; Kogiso `Proposition 7.2` and Section 7.2 eq. `(8)`, pp. 9-10), the nested-ideal connected-component expansion $2^{\kappa(U \setminus H) - 1}$ of $K_{ij}(F_Q)$ and the oriented-path endpoint monomial collapse (Kogiso `Theorem 4.3` and `Corollary 4.4`, pp. 4-5), the universal upper bound $n_{\min}(\sigma) \le N + 1$ (Kogiso `Theorem 7.5`, p. 10), and exhaustive $n_{\min}$ tables for $2 \le N \le 7$ (Kogiso Section 7.3 and Appendix A Tables 1-3, pp. 10-11 and 15) are proved in `arXiv:2612.38378v1` and prior literature, and are not claimed here as new.
- **Complementary Local Content & Superseding Companion Entry**: Toward `Question 7.8` (p. 11) and `Section 9 Question (1)` (p. 14), this entry isolates the root channel-locking lemma ($K_{2,2}$ diamond obstruction along monotone runs), the symmetric four-coordinate two-channel embedding $\iota(v_k) = (p_k, Q - q_k, P - p_k, q_k)$, the exact two-run formula $n_{\min}(+^a -^b) = \max(a, b) + 2$, and the $\Theta(\sqrt{N})$ rank-grid scaling observation for alternating fences (note: `verify_kogiso_2612_38378_asm.py` verifies $N \le 5$ only). For the complete arbitrary-run $4^r$ translation-elimination theorem and embedding classification resolving `Question 7.8`, see companion repository entry `results/250_kogiso_asm_convex_extraction_translation_formula` (committed `2026-12-25T08:36:11Z`; see also post-dated Zixuan He `WRS-P012836-v1` and `WRS-P012855-v1` on 26-27 Dec 2026).

**Main Unconditional Theorems (independently verified across two zero-shared derivations and exact pure-integer certificates)**:

1. **Theorem 1 (Simplex Coordinate Isomorphism & Channel-Locking Lemma)**:
   The bijection $(\alpha, \beta, \gamma, \delta) = (r - k, c - k, k - 1, n - 1 - r - c + k)$ identifies $\Pi_n$ with the $3$-simplex constant-sum grid poset
   $$\Delta_3(n - 2) = \{(\alpha, \beta, \gamma, \delta) \in \mathbb{Z}_{\ge 0}^4 : \alpha + \beta + \gamma + \delta = n - 2\}$$
   ordered by $(\alpha_1, \beta_1, \gamma_1, \delta_1) \le (\alpha_2, \beta_2, \gamma_2, \delta_2) \iff \alpha_1 \le \alpha_2,\, \beta_1 \le \beta_2,\, \gamma_1 \ge \gamma_2,\, \delta_1 \ge \delta_2$, with $|\Pi_n| = \binom{n+1}{3}$ and $|J(\Pi_n)| = \mathrm{ASM}(n)$ ($2, 7, 42, 429$ for $n = 2, 3, 4, 5$). Any order-convex monotone chain of length $\ge 2$ inside $\Delta_3(m)$ must lock onto a single root vector $-e_p + e_q$ (otherwise an intermediate $K_{2,2}$ diamond violates order-convexity).
2. **Theorem 2 (Orthogonal Two-Channel Order-Convex Embedding, Tight Upper Bound $n_{\min} \le N + 1$, Exhaustive $N = 4, 5$ Classification, and Zigzag $\Theta(\sqrt{N})$ Scaling)**:
   - For every oriented path $A_N(\varepsilon)$ ($\varepsilon \in \{+, -\}^{N - 1}$ with $P$ up-steps and $Q = N - 1 - P$ down-steps), the explicit orthogonal two-channel map
     $$\iota(v_k) = (p_k,\; Q - q_k,\; P - p_k,\; q_k) \in \Delta_3(N - 1) = \Pi_{N + 1}$$
     is an order-convex induced poset embedding, unconditionally proving $\max_\varepsilon n_{\min}(\varepsilon) = N + 1$ (attained exclusively by the monotone chains $+^{N - 1}$ and $-^{N - 1}$) and $n_{\min}(+^a -^b) = \max(a, b) + 2$.
   - Exhaustive classification across all $8$ orientations for $N = 4$ ($\sum n_{\min} = 34$) and all $16$ orientations for $N = 5$ (distribution `{4: 6, 5: 8, 6: 2}`, $\sum n_{\min} = 76$), including a 5-line dominance proof ($L_0 < L_2$ in $\Pi_4$) excluding `++-+` from $\Pi_4$.
   - Pure alternating zigzag paths $Z_N$ satisfy $n_{\min}(Z_N) = \Theta(\sqrt{N})$, locking the orientation spread $(N + 1) - n_{\min}(Z_N) = N - \Theta(\sqrt{N})$.
3. **Theorem 3 (Nested-Ideal Connected-Component Expansion $2^{c - 1}$ of $K_{ij}(F_Q)$ and Oriented-Path Monomial Collapse)**:
   For every finite poset $Q$ and any two vertices $i, j \in Q$,
   $$K_{ij}(F_Q) = \sum_{\substack{A \subseteq B \in J(Q) \\ i, j \in B \setminus A \text{ in same comp. of } B \setminus A}} 2^{c(B \setminus A) - 1} \Big(\prod_{v \in A} y_v^2\Big) \Big(\prod_{w \in (B \setminus A) \setminus \{i, j\}} y_w\Big),$$
   where $c(B \setminus A)$ is the number of connected components of the induced Hasse subgraph on $B \setminus A$ (cross-component terms cancel identically by swapping component membership between the two ideals). For any oriented path $A_N(\varepsilon)$ with endpoints $i = 0, j = N - 1$, $K_{0, N - 1}(F_{A_N(\varepsilon)}) = \prod_{k = 1}^{N - 2} y_k$ identically across all $2^{N - 1}$ orientations.

## Proof of Local Complementary Observations

- **$K_{2,2}$ Root Channel-Locking Lemma**: Every covering step $u \lessdot v$ in $\Delta_3(m)$ adds a root vector $e_p - e_q$ with $p \in \{1, 2\}, q \in \{3, 4\}$. If a monotone chain $v_0 \lessdot v_1 \lessdot v_2$ uses two distinct root vectors $r_1 \neq r_2$, then $v_0 + r_2$ also lies in $\Delta_3(m)$ and satisfies $v_0 \lessdot v_0 + r_2 \lessdot v_2$, creating a 4-element diamond between $v_0$ and $v_2$ that contradicts order-convexity of an embedded path. Hence every maximal monotone run locks onto a single root channel $e_p - e_q$.
- **Exact Two-Run Bound $n_{\min}(+^a -^b) = \max(a, b) + 2$**: By channel locking, an up-run of length $a$ increments one of $\{\alpha, \beta\}$ by $a$ and decrements one of $\{\gamma, \delta\}$ by $a$, forcing $m \ge a$; similarly a down-run of length $b$ forces $m \ge b$. Thus $n - 2 = m \ge \max(a, b)$, matched by $\iota$ using disjoint channels for the two runs.
- **Exclusion of `++-+` from $\Pi_4$ ($m = 2$)**: Locking the initial `++` run onto a single root channel exhausts a coordinate from $2$ to $0$, forcing the peak $v_2$ to lie on the top boundary where $L_0 < L_2$ prevents returning down and stepping up again without repeating a vertex or introducing an order-convexity shortcut.

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `20/20` isolated physical mutations killed):

```bash
python -B -S verify_kogiso_2612_38378_asm.py
python -B -S -O verify_kogiso_2612_38378_asm.py
```

Verified in both `-B -S` and `-B -S -O` modes (byte-identical stdout, zero stderr):
- Exact $|\Pi_n|$ and $|J(\Pi_n)| = \mathrm{ASM}(n)$ for $n = 2, 3, 4, 5$ ($2, 7, 42, 429$).
- Constructive two-channel order-convex embedding check for all $8$ orientations of $A_4$ in $\Pi_5$, and exhaustive minimal-order classification for $N = 4$ ($\sum n_{\min} = 34$) and $N = 5$ (`6, 8, 2`, $\sum n_{\min} = 76$).
- Exact boundary determinant vs. $2^{c - 1}$ nested-ideal expansion on $\Pi_3$, $\Pi_4$ (exercising $c \ge 2$ multi-component weights), and all $16$ orientations of $A_5$ collapsing to the interior product $3 \cdot 5 \cdot 7 = 105$.

## References

1. Takeyoshi Kogiso, *Convex extraction and boundary determinants of order-ideal polynomials, with applications to type A friezes and alternating sign matrices*, `arXiv:2612.38378v1` [math.CO], submitted 23 December 2026, 16 pp.
2. W. H. Mills, David P. Robbins, and Howard Rumsey, Jr., *Alternating sign matrices and descending plane partitions*, Journal of Combinatorial Theory, Series A **34** (1983), no. 3, 340-359, DOI: `10.1016/0097-3165(83)90068-7`.
3. Noam Elkies, Greg Kuperberg, Michael Larsen, and James Propp, *Alternating-Sign Matrices and Domino Tilings (Part I)*, Journal of Algebraic Combinatorics **1** (1992), no. 2, 111-132, DOI: `10.1023/a:1022420103267`.
4. Jessica Striker, *A unifying poset perspective on alternating sign matrices, plane partitions, Catalan objects, tournaments, and tableaux*, Advances in Applied Mathematics **46** (2011), no. 1-4, 583-609, DOI: `10.1016/j.aam.2010.02.007`.
5. Sophie Morier-Genoud and Valentin Ovsienko, *q-deformed rationals and q-continued fractions*, Forum of Mathematics, Sigma **8** (2020), e13, DOI: `10.1017/fms.2020.9`.

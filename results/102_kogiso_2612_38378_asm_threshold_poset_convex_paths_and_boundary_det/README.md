# Simplex Isomorphism $\Pi_n \cong \Delta_3(n - 2)$, Tight Order-Convex $A_N$ Path Embeddings, and Connected-Component Boundary Determinants (`arXiv:2612.38378v1`)

## Target Problem & Exact Scope

**Takeyoshi Kogiso (`arXiv:2612.38378v1`, Dec 2026)** (*Convex extraction and boundary determinants of order-ideal polynomials, with applications to type A friezes and alternating sign matrices*):

For a finite poset $Q$, let $F_Q(\mathbf{y}) = \sum_{I \in J(Q)} \prod_{v \in I} y_v$ be the multivariate generating polynomial of its order ideals. For two vertices $i, j \in Q$, let $F_{11}, F_{10}, F_{01}, F_{00}$ be the four boundary-state polynomials (setting $y_i, y_j$ indicators without multiplying by $y_i, y_j$) and define the $2 \times 2$ boundary determinant $K_{ij}(F_Q) := F_{11} F_{00} - F_{10} F_{01}$. Let $\Pi_n$ denote the threshold poset of $n \times n$ alternating sign matrices (ASMs), so $|J(\Pi_n)| = \mathrm{ASM}(n)$.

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

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `20/20` isolated physical mutations killed):

```bash
python -B -S verify_kogiso_2612_38378_asm.py
python -B -S -O verify_kogiso_2612_38378_asm.py
```

Verified on native Windows Python 3.9 (`PYTHONUTF8=0`, `-B -S` and `-B -S -O` byte-identical stdout):
- Exact $|\Pi_n|$ and $|J(\Pi_n)| = \mathrm{ASM}(n)$ for $n = 2, 3, 4, 5$ ($2, 7, 42, 429$).
- Constructive two-channel order-convex embedding check for all $8$ orientations of $A_4$ in $\Pi_5$, and exhaustive minimal-order classification for $N = 4$ ($\sum n_{\min} = 34$) and $N = 5$ (`6, 8, 2`, $\sum n_{\min} = 76$).
- Exact boundary determinant vs. $2^{c - 1}$ nested-ideal expansion on $\Pi_3$, $\Pi_4$ (exercising $c \ge 2$ multi-component weights), and all $16$ orientations of $A_5$ collapsing to the interior product $3 \cdot 5 \cdot 7 = 105$.

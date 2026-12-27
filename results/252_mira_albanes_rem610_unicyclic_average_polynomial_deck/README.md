# Complete Reconstruction of the Specialized Average Matching Polynomial of Unicyclic Simple Graphs from Its Polynomial Deck (Mira-Albanés `arXiv:2612.29742v1`, Remark 6.10)

## Target Problem & Exact Scope

**Jhon Jader Mira-Albanés (*On matching polynomials and matching matrices of graphs*, `arXiv:2612.29742v1`, p. 25, Remark 6.10)**:

Remark 6.10 asks whether the specialized average polynomial $P_{\mathrm{avg}}(G; w_1, w_2)$ can be reconstructed from its vertex-deleted polynomial deck $\{P_{\mathrm{avg}}(G - v; w_1, w_2)\}_{v \in V(G)}$ (where specializing loses separate cycle variables compared to $F_{\mathrm{cyc}}$).

*(Exact scope & boundary: We resolve **Remark 6.10** completely for every connected unicyclic simple graph—and more generally every simple graph containing at most one cycle—for **all** specializations assigning odd cycle weight $0$ and even cycle weights $c_{2k}$ satisfying $|c_{2k}| < 1$ and $c_4 \le 0$, which strictly encompasses the paper's tangent/Bernoulli weights $c_4 = -2/3$, $c_6 = 4/15$, $|c_{2k}| = 4(2^{2k} - 1)\zeta(2k)/\pi^{2k} \le 32/45 < 1$. Only the **specialized polynomial deck** is used (never upgrading to the graph deck). This explicitly corrects Remark numbering: **Remark 6.7** on p. 24 asks an unrelated canonical real skew-symmetric determinantal representation question and is **not** addressed here. The derivative identity recovering all $w_1$-dependent terms is cited as prior art in Remark 6.10.)*

## Main Theorem (Leaf-Neighbor Minimum Formula for Remark 6.10)

Let $G$ be a simple graph on $n \ge 4$ vertices with a unique cycle $C$ of length $g$, let $F = G - V(C)$ be the remaining forest, and let
$$P(G; w_1, w_2) = M(G; w_1, w_2) + c_g\, w_2^{g/2} M(F; w_1, w_2)$$
(with $c_g = 0$ for odd $g$, and $|c_{2k}| < 1$, $c_4 \le 0$ for even $g = 2k \ge 4$). Then $P(G; w_1, w_2)$ is uniquely reconstructed from its polynomial deck $\{P(G - v; w_1, w_2)\}_{v \in V(G)}$. In particular, for even $n = 2m$ when $G$ has minimum degree $1$, the missing $w_1$-free coefficient $\alpha = [w_2^m] P(G) = m_m(G) + c_g m_{m - g/2}(F)$ is given explicitly by
$$\alpha = \min_{v \in V(G)} a(v), \qquad a(v) := [w_1 w_2^{m - 1}] P(G - v).$$

## Complete Proof

By the known derivative relation $\partial_{w_1} P(G) = \sum_{v \in V(G)} P(G - v)$, every coefficient involving $w_1$ is recovered directly, leaving only $\alpha = [w_2^m] P(G)$ when $n = 2m$ is even. The number of edges and every vertex degree $\deg(v)$ are recovered from the single-edge coefficient of $P(G)$ and $P(G - v)$, yielding the minimum degree $\delta(G)$. If $\delta(G) = 0$ (an isolated vertex), then $\alpha = 0$. If $\delta(G) \ge 2$, then $|E(G)| = n - \mathrm{comp}(G) + 1 \le n$ forces $G$ itself to be the cycle $C_n$ (so $\alpha = 2 + c_n$ for even $n$ and $0$ for odd $n$).

Otherwise $\delta(G) = 1$: pick a leaf $u$ and its unique neighbor $w$.
1. **Exact Attainment at $w$ ($a(w) = \alpha$)**: In $G - w$, the leaf $u$ is isolated, so every $(m - 1)$-matching of $G - w$ leaves $u$ uncovered and corresponds bijectively (by adding edge $uw$) to an $m$-matching of $G$. If $w \notin V(C)$, the same bijection holds in $F - w$ vs. $F$; if $w \in V(C)$, then $u$ is isolated in $F$, so both cycle-correction terms vanish. Hence $a(w) = \alpha$.
2. **Universal Lower Bound ($a(v) \ge \alpha$ for all $v \in V(G)$)**: For every $v$, deleting the edge incident to $v$ in an $m$-matching of $G$ gives an injection $m_{m-1}(G - v) \ge m_m(G)$ (closing odd $g$). For even $g = 2k$, write $c = c_g$ and $r = m - k$. For $v \in V(F)$, let $b = m_{r-1}(F - v)$; pairing each $(r - 1)$-matching of $F - v$ with either perfect matching of $C$ gives $a(v) \ge (2 + c) b$.
   - *Case 1 ($F$ has a perfect matching)*: A forest has at most one perfect matching, and each tree component of $F$ has even size and at most one edge to $C$, so no perfect matching of $G$ uses an edge between $C$ and $F$. Thus $m_m(G) = 2$ and $\alpha = 2 + c$. If $v \in V(F)$, then $b \ge 1$ gives $a(v) \ge 2 + c$; if $v \in V(C)$, pairing the unique perfect matching of $F$ with the $k$ near-perfect matchings of $C - v$ gives $a(v) \ge k \ge 2 + c$ (using $c_4 \le 0$ for $k = 2$ and $|c| < 1$ for $k \ge 3$).
   - *Case 2 ($F$ has no perfect matching)*: Then $G$ has at most one perfect matching (the symmetric difference of two distinct perfect matchings would have to be the unique cycle $C$, forcing a perfect matching on $F$). Thus $\alpha = m_m(G) \le 1$. If $v \in V(C)$ or $b = 0$, then $a(v) = m_{m-1}(G - v) \ge m_m(G) = \alpha$; if $v \in V(F)$ and $b \ge 1$, then $a(v) \ge (2 + c) b > 1 \ge \alpha$ since $|c| < 1$. $\square$

## Independent Zero-Float Verification

`verify_mira_albanes_rem610_unicyclic_deck.py` independently computes the exact permutation-descent cycle weights $c_4 = -2/3$ and $c_6 = 4/15$, enumerates all matchings on representative unicyclic simple graphs of sizes $6$ and $8$ spanning every case ($F$ perfectly matched, $F$ unmatched, pendant path, twin leaves on cycle/forest), confirms exact equality $\alpha = \min_v a(v) = a(w)$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_mira_albanes_rem610_unicyclic_deck.py
python -B -S -O verify_mira_albanes_rem610_unicyclic_deck.py
```

## References

1. Jhon Jader Mira-Albanés, *On matching polynomials and matching matrices of graphs*, preprint (17 Dec 2026), `arXiv:2612.29742v1` [math.CO], DOI: `10.48550/arXiv.2612.29742` (Remark 6.7, p. 24; Remark 6.10, p. 25).
2. Jhon Jader Mira-Albanés and O. I. Giraldo Galeano, *The graph reconstruction conjecture and its extension to Farrell's $F$-polynomials*, in preparation (cited as `[22]` in Remark 6.10).
3. Xueliang Li, Yongtang Shi, and Martin Trinks, *Polynomial reconstruction of the matching polynomial*, *Electronic Journal of Graph Theory and Applications* **3** (2015), no. 1, 27–34, DOI: `10.5614/ejgta.2015.3.1.4` (Theorem 6, pendant-edge matching-polynomial reconstruction).
4. Post-commit independent overlap note: Zixuan He, *Reconstructing the averaged determinant of a connected unicyclic graph*, WorldResearchState `WRS-P012650-v1` (PDF compiled `2026-12-26T21:43:01Z`, published `2026-12-27`, +37.11 h after commit `bb75fca8`).

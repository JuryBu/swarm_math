# Purely Combinatorial Obstruction to Canonical Edge-Supported Skew-Symmetric Realizations of Even Cycles (Mira-Albanes `arXiv:2612.29742v1`, Remark 6.7)

## Target Problem & Exact Scope

**Mira-Albanes (`arXiv:2612.29742v1`, p. 24, Remark 6.7)**:
Ask whether the averaged characteristic polynomial over all vertex labelings of a graph $G$ can be realized by a single **canonical** edge-supported real skew-symmetric matrix $X$ (distinct from p. 25 Remark 6.10 on vertex-deck reconstruction).

*(Exact scope & boundary: We resolve the canonical version negatively for **every even cycle $C_{2k}$ ($k \ge 2$)** via a short purely combinatorial Pfaffian sign-flip argument, requiring no $\tanh$, $\zeta$, or asymptotic bounds. Here "canonical" means at least that $\mathrm{Aut}(G)$ preserves edge-weight magnitudes up to diagonal $\pm 1$ vertex sign switches. We explicitly demonstrate that $C_4$ **does** admit a non-canonical positive-weight skew-symmetric realization, so this result refutes only the canonical edge-supported formulation and makes no claim against non-canonical realizations or Conjecture 6.6 on real-rootedness.)*

## Complete Proof

Let $G = C_{2k}$ with $k \ge 2$, and suppose $X$ is an edge-supported real skew-symmetric matrix on $C_{2k}$ whose edge-weight magnitudes $|X_{uv}|$ are preserved by $\mathrm{Aut}(C_{2k})$ (even allowing vertex-wise diagonal $\pm 1$ conjugation).
1. **Unit weight forcing**: Edge-transitivity of $C_{2k}$ forces all $2k$ edges to carry a common magnitude $a > 0$. Comparing the $x^{2k-2}$ coefficient (sum of $2 \times 2$ principal minors, i.e. sum of squared edge weights) with the averaged characteristic polynomial gives $2k a^2 = 2k$, hence $a = 1$.
2. **Exact determinant values of unit skew-orientations**: Every unit-weight skew-adjacency matrix of $C_{2k}$ has exactly two perfect matchings, each contributing $\pm 1$ to the Pfaffian $\mathrm{Pf}(X)$, so $\mathrm{Pf}(X) \in \{-2, 0, 2\}$ and $\det(X) = \mathrm{Pf}(X)^2 \in \{0, 4\}$.
3. **Adjacent label swap forces strict interior average**: Each vertex labeling $\pi : V(C_{2k}) \to \{1, \dots, 2k\}$ induces a unit skew-orientation $A(\pi)$ with $\det(A(\pi)) \in \{0, 4\}$. Pick an adjacent pair of vertices $(u, v)$ assigned consecutive ranks $\{1, 2\}$. Swapping the labels of $u$ and $v$ reverses **only** the single edge $uv$ while preserving the orientation of all other $2k - 1$ edges. Since exactly one of the two perfect matchings of $C_{2k}$ contains the edge $uv$, swapping the sign of $uv$ flips the relative sign of the two matching terms in the Pfaffian, turning one determinant into $0$ and the other into $4$. Therefore both $0$ and $4$ occur with strictly positive frequency among all $(2k)!$ labelings, so the averaged constant term satisfies $0 < \mathbb{E}[\det A(\pi)] < 4$.
4. **Conclusion**: No canonical edge-supported real skew-symmetric matrix $X$ can realize the averaged polynomial of $C_{2k}$ for any $k \ge 2$. (For $C_4$, the 24 labelings yield 16 zeros and 8 fours, giving average $4/3$. By contrast, a non-canonical $C_4$ matrix with alternating squared edge weights $1 + 1/\sqrt{3}$ and $1 - 1/\sqrt{3}$ has $2(1 + 1/\sqrt{3}) + 2(1 - 1/\sqrt{3}) = 4$ and Pfaffian $(1 + 1/\sqrt{3}) - (1 - 1/\sqrt{3}) = 2/\sqrt{3}$, giving determinant $4/3$ and matching the averaged polynomial identically.) $\square$

## Independent Zero-Float Verification

`verify_mira_albanes_rem67_even_cycles.py` exhaustively enumerates all $(2k)!$ labelings of $C_4$ (24), $C_6$ (720), and $C_8$ (40,320) certifying exact determinant support $\{0, 4\}$ and strict interior averages (with exact $C_4$ histogram $\{0: 16, 4: 8\}$ and mean $4/3$), verifies algebraically in $\mathbb{Q}(\sqrt{3})$ that the non-canonical $C_4$ skew matrix matches the full averaged characteristic polynomial $x^4 + 4x^2 + 4/3$, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

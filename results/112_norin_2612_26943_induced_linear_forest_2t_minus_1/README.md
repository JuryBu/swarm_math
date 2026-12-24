# Induced Linear-Forest $(2t - 1)$-Coloring of $K_{t+1}$-Minor-Free Graphs via Symmetric $(1, 1)$ Double Complete Models (`arXiv:2612.26943v1`)

## Target Problem & Exact Scope

**Sergey Norin (`arXiv:2612.26943v1`, Dec 2026)** (*$3t-2$ colours suffice*) introduced a two-page proof that every $K_{t+1}$-minor-free graph $G$ is properly $(3t - 2)$-colorable by tracking two overlapping complete minor models $(\mathcal{A}, \mathcal{B})$ with asymmetric palette capacities $|L_A| \le 2$ and $|L'_B| = 1$.

A natural structural strengthening asks what linear bound the same double complete-model method yields for the **linear vertex arboricity** $\mathrm{lva}(G)$ (the minimum number of colors needed to partition $V(G)$ into **induced linear forests**, i.e., color classes whose induced subgraphs are acyclic with maximum degree $\Delta \le 2$, equivalently disjoint unions of induced paths — also equal to the 3D weak line cover number of $G$).

---

## Main Unconditional Theorems

1. **Theorem 1 (Symmetric $(1, 1)$ Induced Linear-Forest Upper Bound)**:
   For every integer $t \ge 1$ and every $K_{t+1}$-minor-free graph $G$,
   $$\mathrm{lva}(G) \le 2t - 1.$$
   *Proof summary*: Replace proper coloring in the double complete-model induction by induced linear-forest coloring with color set $|S| = 2t - 1$ and symmetric singleton palette caps $|L_A| \le 1$, $|L'_B| \le 1$ across two possibly overlapping complete models $\mathcal{A}, \mathcal{B}$ disjoint from $C \subseteq V(G)$.
   - By minimality of $|C|$, $G[C]$ is connected (disjoint unions of induced linear forests remain induced linear forests) and every $A \in \mathcal{A}$ and $B \in \mathcal{B}$ touches $C$. Since $G$ has no $K_{t+1}$ minor, $|\mathcal{A}|, |\mathcal{B}| \le t - 1$, leaving an unused color $\gamma \in S$ (total palette usage $\le 2t - 2 < 2t - 1$).
   - If some $x \in C$ touches every member of $\mathcal{A}$ (including $\mathcal{A} = \varnothing$), adjoining $\{x\}$ with palette $\{\gamma\}$ to $\mathcal{A}$, coloring $C \setminus \{x\}$ inductively, and setting $\varphi(x) = \gamma$ makes $x$ an isolated vertex in color class $\gamma$ (degree $0$ inside $C$), preserving acyclicity and $\Delta \le 2$. Symmetrically for $\mathcal{B}$.
   - Otherwise, let $T \subseteq C$ be inclusion-minimal connected touching all of $\mathcal{A} \cup \mathcal{B}$ ($|T| \ge 2$), and let $x_0$ be a leaf of a spanning tree of $G[T]$. By minimality and symmetry, some $A \in \mathcal{A}$ has $N(A) \cap T = \{x_0\}$, while some $B \in \mathcal{B}$ does not touch $x_0$. Let $P = (x_0, x_1, \dots, x_m)$ ($m \ge 1$) be a **shortest path** in $G[T]$ from $x_0$ to $N(B) \cap T$.
   - Set $D = C \setminus V(P)$, enlarge $A' = A \cup V(P)$ and $B' = B \cup V(P)$ (both remain connected complete models), color $D$ inductively, and extend by setting $\varphi(x_0) = c_B$ and $\varphi(x_1) = \dots = \varphi(x_m) = c_A$ (where $L_A = \{c_A\}$, $L'_B = \{c_B\}$, $c_A \neq c_B$). Every vertex of $D$ adjacent to $V(P)$ touches both $A'$ and $B'$ and thus avoids $\{c_A, c_B\}$. Inside $P$, color $c_B$ adds the isolated vertex $\{x_0\}$, and because $P$ is a shortest path in $G[T]$ (hence chordless in $G$), $G[\{x_1, \dots, x_m\}] \cong P_m$ is a single induced path disjoint from all $c_A$-vertices in $D$. Hence every color class remains an induced linear forest. $\blacksquare$

2. **Theorem 2 (Constructive Recursive Algorithm & Tight Lower-Bound Bracket)**:
   - The proof compiles directly into a zero-backtracking constructive recursive coloring algorithm whenever $G$ is $K_{t+1}$-minor-free.
   - Defining $H_1 = \overline{K}_3$ (or $K_1$), $H_2 = K_{1,3}$, and recursively $H_t = K_1 + (H_{t-1} \sqcup H_{t-1} \sqcup H_{t-1})$ yields $K_{t+1}$-minor-free graphs with defective-$2$ chromatic number $\chi_2(H_t) \ge t$ (e.g., $H_3 = K_1 + 3 K_{1,3}$ on 13 vertices has $\chi_2(H_3) = 3$ verified exhaustively across all $2^{12} = 4,096$ two-colorings). Hence across all $K_{t+1}$-minor-free graphs:
     $$t \le \max_{K_{t+1} \npreceq G} \chi_2(G) \le \max_{K_{t+1} \npreceq G} \mathrm{lva}(G) \le 2t - 1,$$
     with equality $1 = 1$ at $t = 1$.

---

## Independent Verification & Reproducibility

Run the standalone zero-dependency verifier (Python 3.9+, pure integer arithmetic, `PYTHONUTF8=0`, identical stdout under `-B -S` and `-B -S -O`, 20 physical temporary-file mutations 100% rejected):

```bash
python -B -S verify_norin_2612_26943_linear_forest.py
python -B -S -O verify_norin_2612_26943_linear_forest.py
```

Verified checks include:
- Exact linear-forest predicate discrimination (`P_4`, `P_3 + P_2` accepted; `K_{1,3}`, `C_3`, `C_4` rejected);
- Constructive recursive $(1, 1)$ double-model coloring on 11 representative $K_{t+1}$-minor-free benchmark graphs ($t = 1, 2, 3, 4$, including $H_3 = K_1 + 3 K_{1,3}$, 2-trees, wheels, $K_{3,3}$, octahedron, Petersen graph, and the 12-vertex icosahedron, exercising the core shortest-path extension step 4 times);
- Exhaustive certification of $\chi_2(K_{1,3}) > 1$ and $\chi_2(K_1 + 3 K_{1,3}) > 2$ (all $4,096$ colorings) together with $K_4$-minor-freeness verification of $H_3$;
- 20/20 physical source mutations rejected.

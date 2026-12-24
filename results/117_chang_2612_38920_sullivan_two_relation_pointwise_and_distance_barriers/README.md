# Universal Pointwise Coefficient Barrier and Complete Elimination of All `6,561` Uniform Bidirectional Distance Rules for the Two-Relation Inequality of Chang-Feng-Zhao (`arXiv:2612.38920v1`, Section 6)

## Target Problem & Exact Scope

**Jionghua Chang, Yaokun Feng, and Yueyue Zhao (`arXiv:2612.38920v1`, Dec 2026)** (*A two-relation inequality and Sullivan's second neighbourhood conjecture*, Theorems 1.3 and 1.4, Section 6) prove that for any finite non-empty set $V$ and any reflexive binary relations $A, B \subseteq V \times V$ satisfying $A \cap B^\top = \Delta_V$, setting the exact two-step envelope $C := A \circ B \cup B \circ A$, there exists $i \in V$ with $|C(i)| + 1 \ge |A(i)| + |B(i)|$ (and for any non-negative vertex weight $w$, some $i \in V$ with $w(C(i)) + w(i) \ge w(A(i)) + w(B(i))$).

In **Section 6**, the authors ask whether a suitable choice of relations $A, B$ (or an adaptation of their proof method) can deduce **Sullivan's second neighbourhood conjecture** (existence of a vertex $i$ with $d^{++}(i) + d^+(i) \ge 2 d^-(i)$ in every oriented simple digraph).

---

## Main Unconditional Obstruction Theorems

Independently constructed and cross-checked via two zero-shared derivations directly against the `arXiv:2612.38920v1` source (`C = AB \cup BA`):

1. **Theorem 1 (Universal Unit-Scale Pointwise and Weighted Coefficient Barrier)**:
   Define $R_i(w) := w(C(i)) + w(i) - w(A(i)) - w(B(i))$ and $S_i(w) := w(N^{++}(i)) + w(N^+(i)) - 2 w(N^-(i))$. Since $A \cup B \subseteq C$ (`Lemma 2.1(i)`), every off-diagonal coefficient $c_{ij} - a_{ij} - b_{ij}$ in $R_i(w)$ lies in $\{-1, 0, +1\}$ (attaining $-1$ when $a_{ij} = b_{ij} = c_{ij} = 1$). On the inward star $K_{1, n - 1}^{\mathrm{in}}$ with sink $z$, $S_z(w) = -2 \sum_{j \neq z} w(j)$, whereas for **every** valid reflexive pair $(A, B)$ on $V(K_{1, n - 1}^{\mathrm{in}})$ (regardless of how $(A, B)$ is selected),
   $$R_z(w) \ge -\sum_{j \neq z} w(j) > -2 \sum_{j \neq z} w(j) = S_z(w)$$
   whenever the total leaf weight is positive. Hence no unit-scale pointwise or weighted dominance inequality $S_i(w) \ge R_i(w)$ can hold across all digraphs.

2. **Theorem 2 (Complete Three-Digraph Elimination of All `6,561` Uniform Bidirectional Distance Rules)**:
   Consider any universal graph-independent rule defining $(A(D), B(D))$ solely from the ordered bidirectional distance type $(\operatorname{dist}_D(i, j), \operatorname{dist}_D(j, i))$ and satisfying $A(D) \cap B(D)^\top = \Delta_V$ on all oriented simple digraphs (no 2-cycles). For distances truncated at $\{1, 2, \ge 3\}$, removing the impossible $(1, 1)$ pair leaves $8$ non-diagonal types ($3$ asymmetric inverse pairs and $2$ symmetric types), yielding exactly $9^3 \times 3^2 = \mathbf{6,561}$ valid compatibility templates.
   Using three explicit strongly connected oriented simple digraphs of maximum exact distance $\le 3$ (vertices indexed from $0$, decimal adjacency bitmasks):
   - **`T6*`** (6-vertex diameter-2 tournament, rows `(14, 20, 56, 50, 33, 3)`, bad set $S_i < 0$ at `{1, 4, 5}`): collapses `6,561 -> 729` surviving templates (uniquely forcing `(2, 1) \in A \cap B` and `(1, 2) \notin A \cup B`).
   - **`T5`** (5-vertex diameter-3 Hamiltonian tournament, rows `(14, 28, 24, 16, 1)`, bad set `{2, 3, 4}`): collapses `729 -> 81` surviving templates.
   - **`D5`** (5-vertex diameter-3 Eulerian digraph, rows `(4, 4, 24, 16, 3)`, out/in-degree sequence `(1, 1, 2, 1, 2)`, bad set `{4}`): collapses **`81 -> 0`** surviving templates.

   Because no pair of vertices in `T6*`, `T5`, or `D5` has distance $> 3$ or is unreachable, **every** uniform rule depending solely on exact (untruncated) bidirectional distances across all digraphs restricts to one of these $6,561$ templates on $\{T_6^\star, T_5, D_5\}$ and therefore fails the witness inclusion $\{i : R_i(1) \ge 0\} \subseteq \{i : S_i(1) \ge 0\}$.

*Honest Scope Note*: These theorems unconditionally rule out unit-scale pointwise/weighted dominance and all uniform bidirectional distance rules. They neither disprove Sullivan's second neighbourhood conjecture itself nor rule out non-local global choices of $(A, B)$ (e.g., vertex-count-dependent or witness-dependent rules) or structural adaptations of the Chang-Feng-Zhao proof method.

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `12/12` isolated physical subprocess mutations killed):

```bash
python -B -S verify_chang_2612_38920_two_relation_barriers.py
python -B -S -O verify_chang_2612_38920_two_relation_barriers.py
```

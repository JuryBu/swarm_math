# Question 1.10 of Unger–Varadarajan–Weilacher (`arXiv:2601.19039v2`): Closed-Layer $q$-Toasts in Zero-Dimensional Dynamics

## Result Summary

This directory contains a complete affirmative resolution of **Question 1.10** of Spencer Unger, Narmada Varadarajan, and Felix Weilacher, *$G_\delta$ Circle Squaring* (`arXiv:2601.19039v2`), generalized to **every positive integer scale $q \ge 1$**, **every finite symmetric generating set**, and **every zero-dimensional Polish space $X$** (compact or noncompact):

- **General Closed-Layer Subdivision & $\omega$-Reindexing Theorem (All $q \ge 1$):** For any free continuous action of a finitely generated group $\Gamma$ on a zero-dimensional Polish space $X$ and any integer $q \ge 1$, every $q$-toast $(T_n)$ with $\mathbf{\Delta}^0_2$ layers can be converted—by **first subdividing each old layer into whole-piece closed blocks and then reindexing the resulting layers into order type $\omega$**—into a $q$-toast $(L_k)$ with **closed layers in the original topology of $X$**, preserving the exact multiset of pieces (counted with old layer index, zero pieces split or deleted) and preserving the old relative order whenever pieces from distinct old layers have distance $\le q$.
  - *Key Mechanisms:* Continuous distance-$h_n$ coloring assigns a unique root and finite shape $F \subseteq H_{h_n}$ to every piece; full-window decorations over $W_F = H_q F$ record either lower-layer closed block types or blanks (testing blanks directly via the $\mathbf{\Delta}^0_2$ complement $X \setminus T_i$, avoiding countable intersections); zero-dimensional $F_\sigma$-to-disjoint-closed partitioning yields closed root blocks $K$ whose finite translates $L_a = \bigcup_{f \in F} fK$ remain closed; finite transitive prerequisite closure guarantees an exact $\omega$-linearization where any order reversal occurs only between pieces at distance $> q$.
  - Combined with Theorem 1.8 of `arXiv:2601.19039v2`, every free continuous $\mathbb{Z}^d$-action ($d \ge 1$) on any zero-dimensional Polish space admits a closed-layer $q$-toast for every $q \ge 1$.
- **Exact Separation of the Literal $q = 1$ Endpoint from Positive Collars ($q \ge 2$):**
  - Under the printed Definition 2.6 inequality $\operatorname{dist}_G(T_n, \partial_i T_m) \ge q$, the literal $q = 1$ case is already an immediate corollary of continuous proper coloring (Bernshteyn, *Invent. Math.* 233 (2023), Lemmas 4.4–4.5), yielding clopen singleton layers (e.g., the two parity clopen cylinders on the dyadic adding machine with standard generating set $\{\pm 1\}$) and refuting the open-layer compactness remark on p. 5 at the $q = 1$ endpoint.
  - Conversely, for every $q \ge 2$, the compactness obstruction for open layers holds on every nonempty compact space with an infinite orbit, and applying the closed-layer theorem at $q = 2$ yields closed layers whose **ordinary $G$-connected components** satisfy a genuine one-step collar ($d(A, E) \le 1 \implies B_1(A) \subseteq E$) and co-piecewise orbit connectivity.

**Attribution:** The literal $q = 1$ clopen singleton solution follows directly from Bernshteyn (*Invent. Math.* 233 (2023), Lemmas 4.4–4.5); the starting $\mathbf{\Delta}^0_2$ $q$-toast for $\mathbb{Z}^d$-actions is Theorem 1.8 of Unger–Varadarajan–Weilacher (`2601.19039v2`), building on Gao–Jackson–Krohne–Seward (`2401.13866`, §4, Def. 4.11, Thm. 4.12, Cor. 4.13); collars, ordinary pieces, and whole-component thinning in specific constructions appear earlier in Marks–Unger (2017), Grebík–Rozhoň (`2103.08394`), Weilacher (2023), and Máthé–Noel–Pikhurko (`2202.01412v3`, §5 and Lemma 7.2). We do not claim GJKS *layered*/*continuous* toasts or connected-torus closed layers. The contribution here is the general all-scale closed-layer whole-piece subdivision and $\omega$-reindexing theorem for arbitrary $\mathbf{\Delta}^0_2$ $q$-toasts on zero-dimensional Polish spaces, together with the exact $q=1$ vs. $q \ge 2$ dichotomy and $q = 2$ ordinary-component collar corollary.

## Contents

- [`proof.md`](proof.md): Self-contained proof of Theorem 2.1, Corollary 2.6, the $q=1$ vs. $q \ge 2$ compactness dichotomy (Proposition 3.1), and the $q=2$ ordinary-component one-step collar corollary (Corollary 3.2), with verbatim Definition 2.6 verification and full literature attribution.
- [`verify_unger_closed_toast.py`](verify_unger_closed_toast.py): Primary zero-dependency pure Python 3.9 exact verifier ($4{,}560$ cyclic-graph local/pair checks, $735$ finite layer systems with $45$ genuine order reversals, $470$ primitive binary words, $3$ torus parity models, $243$ closed-cover difference partitions, and `33/33` single-line physical mathematical mutation kills).
- [`verify_unger_closed_toast_referee.py`](verify_unger_closed_toast_referee.py): Independent zero-shared-code clean-room Python 3.9 exact verifier ($3{,}072$ directed layer-pair/scale tests on $C_5$ with $532$ admissible, whole-piece inner-boundary checks, $3 \times C_{36}$ same-orbit inversions and cross-orbit multi-root blocks, $C_{11} \times C_7$ 2D torus power-piece check, lazy $4{,}097$-node DAG/$\omega$-linearization check, and `37/37` single-line physical mathematical mutation kills).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_unger_closed_toast.py
python -B -S -O verify_unger_closed_toast.py

python -B -S verify_unger_closed_toast_referee.py
python -B -S -O verify_unger_closed_toast_referee.py
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_unger_closed_toast.py` | `2ee975a3042dc1dbf86cbabf1cc656190949ef6472506d9b3001b24bd645dac5` | `938db238e4e81168` | `33/33` |
| `verify_unger_closed_toast_referee.py` | `88d49ae80a6be53a751c0b134c044d16150f2824310b8a013ac062f8a4adebeb` | `2e348ece142771aa` | `37/37` |

Total single-line physical mutations killed across both independent verifiers: **`70/70`**.

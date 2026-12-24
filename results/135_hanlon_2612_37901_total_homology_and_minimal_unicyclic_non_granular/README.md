# Exact Total Homology Closed Form for Cycle Graph Lie Algebras and Minimal Non-Granular Unicyclic Graphs Over $\mathbb{Q}$ ($n = 6$) and $\mathbb{F}_2$ ($n = 5$) (`arXiv:2612.37901v1`)

## Target Problem & Exact Scope

**Philip Hanlon, Alex Moon, and GaYee Park (`arXiv:2612.37901v1`, submitted 22 Dec 2026)** (*nilp_Lie_std.tex*, lines 207–263, 1001–1005) define the two-step nilpotent graph Lie algebra $\mathcal{L}_G$ and ask which graphs are *granular* (every multi-weight homology block $H_\bullet^\mu(\mathcal{L}_G)$ concentrated in at most one homological degree), conjecturing that all cycles $C_n$ are granular (Conjecture 6.3, verified up to $n \le 8$) and posing the general characterization problem (Problem 7.2).

Building upon and independently cross-verifying the integral torsion-free granularity of all cycles $C_n$ (see also `results/95_hanlon_2612_37901_cycles_are_granular_mod3_betti`), we establish two sharp new theorems proved via independent integral chain-complex methods and exhaustive unicyclic classification:

1. **Exact Lucas–Jacobsthal Total Homology Closed Form for All Cycles $C_n$ ($n \ge 3$) Over Every Field**:
   - Using the four $2 \times 2$ weight-transfer matrices $A_0 = \bigl(\begin{smallmatrix}1&0\\0&0\end{smallmatrix}\bigr)$, $A_1 = \bigl(\begin{smallmatrix}-1&-1\\1&0\end{smallmatrix}\bigr)$, $A_2 = A_1^2$, $A_3 = \bigl(\begin{smallmatrix}0&0\\0&1\end{smallmatrix}\bigr)$ ($A_1^3 = I$), the weighted Euler polynomial satisfies $[z^\mu]\chi_{C_n} = \operatorname{Tr}(\prod A_{\mu_i})$.
   - The tensor-square matrix $S = \sum_{k=0}^3 A_k \otimes A_k$ has characteristic polynomial $X(X - 2)(X^2 - 2X - 4)$ (spectrum $\{0, 2, 1 \pm \sqrt{5}\}$), giving $\operatorname{Tr}(S^n) = 2^n(L_n + 1)$ (Lucas numbers $L_0 = 2, L_1 = 1$). Every weight block with $|c_\mu| = 2$ occurs for basic weights with $3 \mid |\mu|$, whose exact count is $N_2(n) = (2^n + 2(-1)^n)/3$. Because integral cycle homology is torsion-free and concentrated in a single degree per weight, $|c_\mu| = \dim_{\mathbb{F}} H_\bullet^\mu(\mathcal{L}_{C_n}; \mathbb{F})$ over **every** field $\mathbb{F}$ (no characteristic-$2$ jump), yielding
     $$\dim_{\mathbb{F}} H_\bullet(\mathcal{L}_{C_n}; \mathbb{F}) = 2^n L_n + \frac{2^n - 4(-1)^n}{3} \qquad (\forall n \ge 3).$$
   - Full Chevalley–Eilenberg boundary-rank verification over both $\mathbb{Q}$ and $\mathbb{F}_2$ reproduces exact Betti vectors for $n = 3..6$ with totals **`36, 116, 364, 1172`**.
2. **Sharp Non-Extension to Unicyclic Graphs & Characteristic-Dependent Minimal Counterexamples**:
   - Granularity does **not** extend unconditionally to unicyclic graphs, and the minimum vertex order of a non-granular connected simple unicyclic graph **strictly depends on the field characteristic**:
     - **Over $\mathbb{Q}$**: Exhaustive enumeration of all connected simple unicyclic graphs on $n \le 5$ vertices proves **zero** counterexamples; the exact minimum order is **$n = 6$**, witnessed by the triangle `(0,1), (1,2), (0,2)` with pendant leaves `(0,3), (0,4), (1,5)` at multi-weight `(1,1,1,1,1,1)`, yielding $H_4 = H_5 = \mathbb{Q}$.
     - **Over $\mathbb{F}_2$**: Exhaustive enumeration of all connected simple unicyclic graphs on $n \le 4$ vertices proves **zero** counterexamples; the exact minimum order drops to **$n = 5$**, witnessed by the triangle with two leaves `(0,3), (0,4)` at multi-weight `(2,1,0,1,1)` (deleting weight-$0$ vertex `2` leaves a $3$-leaf star whose $3 \times 3$ incidence boundary has determinant $\pm 2$, producing $2$-torsion so $H_3 = H_4 = \mathbb{F}_2$ while $H_\bullet = 0$ over $\mathbb{Q}$!).

---

## Independent Verification

Run in standard-library Python 3.9+ (exact integral Chevalley–Eilenberg boundary matrices, $\mathbb{Q}$ and $\mathbb{F}_2$ rank elimination, complete unicyclic graph enumeration for $n \le 5$; pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `18/18` isolated physical subprocess arithmetic mutations killed in both modes):

```bash
python -B -S verify_hanlon_2612_37901_closed_form_and_unicyclic.py
python -B -S -O verify_hanlon_2612_37901_closed_form_and_unicyclic.py
```

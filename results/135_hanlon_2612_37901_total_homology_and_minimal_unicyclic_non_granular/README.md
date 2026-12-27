# Exact Total Homology Closed Form for Cycle Graph Lie Algebras and Minimal Non-Granular Unicyclic Graphs Over $\mathbb{Q}$ ($n = 6$) and $\mathbb{F}_2$ ($n = 5$) (`arXiv:2612.37901v1`)

## Priority and Literature Note

Prior to this directory's initial commit (`2026-12-24T23:45:40Z`), Constantin Mihai-Valentin (`https://github.com/mihai14feb/granular-trees-and-cycles`, commits `f51b4633` at `2026-12-24T05:43:47Z`, `cd201140` at `2026-12-24T09:03:45Z`, and `698c7764` at `2026-12-24T13:37:19Z`) independently formalized in Lean 4 the same arbitrary-field cycle total-homology closed form $2^n L_n + (2^n - 4(-1)^n)/3$, the positive-characteristic $(2p-1)$-leaf star obstruction, and the complete characteristic-zero classification of granular graphs via 86 minimal forbidden induced subgraphs (including the 6-vertex unicyclic obstruction $C_3$ with two leaves at one vertex and one leaf at a second vertex, together with the 2-torsion record on the 5-vertex unicyclic graph $C_3$ with two leaves at one vertex). In addition, Pranav Bijwe (`https://github.com/pranavbijwe/hanlon-moon-park-cycles-granular`, commit `10ab68b8` at `2026-12-24T17:29:06Z`) independently formalized Conjecture 6.3 in Lean 4, and the graded cycle Lie-Betti triangle for $n = 3, \dots, 8$ (row sums $36, 116, 364, 1172, 3756, 12116$) appears in OEIS sequence `A360572` (Samuel J. Bevins, 2023). Accordingly, this directory is retained purely as an independent derivation and executable cross-check, without claiming priority over those prior works.

## Target Problem & Exact Scope

**Philip Hanlon, Alex Moon, and GaYee Park (`arXiv:2612.37901v1`, submitted 22 Dec 2026)** (*On the Homology of 2-Step Nilpotent Lie Algebras Indexed by Trees*; *nilp_Lie_std.tex*, lines 207-263, Section 6 on p. 15, lines 997-1009; erroneously cited as "Problem 7.2" in the initial draft, whereas Section 7 on p. 16 is Acknowledgements) define the two-step nilpotent graph Lie algebra $\mathcal{L}_G$ and ask which graphs are *granular* (every multi-weight homology block $H_\bullet^\mu(\mathcal{L}_G)$ concentrated in at most one homological degree), posing **Problem 6.2** (general classification of granular graphs and their total homology) and **Conjecture 6.3** (all cycles $C_n$ are granular, verified up to $n \le 8$).

Building upon and independently cross-verifying the integral torsion-free granularity of all cycles $C_n$ (see also `results/95_hanlon_2612_37901_cycles_are_granular_mod3_betti`), we record an independent integral chain-complex derivation and exhaustive unicyclic verification of two results (see the Priority and Literature Note above for prior independent formalizations):

1. **Exact Lucas-Jacobsthal Total Homology Closed Form for All Cycles $C_n$ ($n \ge 3$) Over Every Field**:
   - Using the four $2 \times 2$ weight-transfer matrices $A_0 = \bigl(\begin{smallmatrix}1&0\\0&0\end{smallmatrix}\bigr)$, $A_1 = \bigl(\begin{smallmatrix}-1&-1\\1&0\end{smallmatrix}\bigr)$, $A_2 = A_1^2$, $A_3 = \bigl(\begin{smallmatrix}0&0\\0&1\end{smallmatrix}\bigr)$ ($A_1^3 = I$), the weighted Euler polynomial satisfies $[z^\mu]\chi_{C_n} = \operatorname{Tr}(\prod A_{\mu_i})$.
   - The tensor-square matrix $S = \sum_{k=0}^3 A_k \otimes A_k$ has characteristic polynomial $X(X - 2)(X^2 - 2X - 4)$ (spectrum $\{0, 2, 1 \pm \sqrt{5}\}$), giving $\operatorname{Tr}(S^n) = 2^n(L_n + 1)$ (Lucas numbers $L_0 = 2, L_1 = 1$). Every weight block with $|c_\mu| = 2$ occurs for basic weights with $3 \mid |\mu|$, whose exact count is $N_2(n) = (2^n + 2(-1)^n)/3$. Because integral cycle homology is torsion-free and concentrated in a single degree per weight, $|c_\mu| = \dim_{\mathbb{F}} H_\bullet^\mu(\mathcal{L}_{C_n}; \mathbb{F})$ over **every** field $\mathbb{F}$ (no characteristic-$2$ jump), yielding
     $$\dim_{\mathbb{F}} H_\bullet(\mathcal{L}_{C_n}; \mathbb{F}) = 2^n L_n + \frac{2^n - 4(-1)^n}{3} \qquad (\forall n \ge 3).$$
   - Full Chevalley-Eilenberg boundary-rank verification over both $\mathbb{Q}$ and $\mathbb{F}_2$ reproduces exact Betti vectors for $n = 3..6$ with totals **`36, 116, 364, 1172`**.
2. **Sharp Non-Extension to Unicyclic Graphs & Characteristic-Dependent Minimal Counterexamples**:
   - Granularity does **not** extend unconditionally to unicyclic graphs, and the minimum vertex order of a non-granular connected simple unicyclic graph **strictly depends on the field characteristic**:
     - **Over $\mathbb{Q}$**: Exhaustive enumeration of all connected simple unicyclic graphs on $n \le 5$ vertices proves **zero** counterexamples; the exact minimum order is **$n = 6$**, witnessed by the triangle `(0,1), (1,2), (0,2)` with pendant leaves `(0,3), (0,4), (1,5)` at multi-weight `(1,1,1,1,1,1)`, yielding $H_4 = H_5 = \mathbb{Q}$.
     - **Over $\mathbb{F}_2$**: Exhaustive enumeration of all connected simple unicyclic graphs on $n \le 4$ vertices proves **zero** counterexamples; the exact minimum order drops to **$n = 5$**, witnessed by the triangle with two leaves `(0,3), (0,4)` at multi-weight `(2,1,0,1,1)` (deleting weight-$0$ vertex `2` leaves a $3$-leaf star whose $3 \times 3$ incidence boundary has determinant $\pm 2$, producing $2$-torsion so $H_3 = H_4 = \mathbb{F}_2$ while $H_\bullet = 0$ over $\mathbb{Q}$!).

---

## Independent Verification

`verify_hanlon_2612_37901_closed_form_and_unicyclic.py` directly computes the rational and binary Chevalley-Eilenberg homology of $C_n$ for $n \in \{3, 4, 5, 6\}$, checks the path-to-cycle transfer trace identity through $n = 8$, and exhaustively verifies all unicyclic graphs of order $n \le 5$ together with the minimal non-granular witnesses of order $6$ over $\mathbb{Q}$ and order $5$ over $\mathbb{F}_2$.

Run in standard-library Python 3.9+ (exact integral Chevalley-Eilenberg boundary matrices, $\mathbb{Q}$ and $\mathbb{F}_2$ rank elimination, complete unicyclic graph enumeration for $n \le 5$; pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `18/18` isolated physical subprocess arithmetic mutations killed in both modes):

```bash
python -B -S verify_hanlon_2612_37901_closed_form_and_unicyclic.py
python -B -S -O verify_hanlon_2612_37901_closed_form_and_unicyclic.py
```

## References

1. Philip Hanlon, Alex Moon, and GaYee Park, *On the Homology of 2-Step Nilpotent Lie Algebras Indexed by Trees*, arXiv:2612.37901v1 [math.CO] (2026), https://arxiv.org/abs/2612.37901v1, https://doi.org/10.48550/arXiv.2612.37901.
2. Constantin Mihai-Valentin, *Granular trees and cycles: Lie algebra homology and exact ground-state degeneracy of the periodic Nicolai model*, Lean 4 formalization and preprint repository (2026), https://github.com/mihai14feb/granular-trees-and-cycles.
3. Pranav Bijwe, *Lean 4 formalization of cycle granularity (Conjecture 6.3 of Hanlon-Moon-Park)*, GitHub repository (2026), https://github.com/pranavbijwe/hanlon-moon-park-cycles-granular.
4. Samuel J. Bevins, *OEIS Sequence A360572: Triangle read by rows giving Betti numbers of 2-step nilpotent Lie algebras associated with cycle graphs*, The On-Line Encyclopedia of Integer Sequences (2023), https://oeis.org/A360572.
5. Bertram Kostant, *Lie algebra cohomology and the generalized Borel-Weil theorem*, Annals of Mathematics (2) 74 (1961), no. 2, 329-387, https://doi.org/10.2307/1970237.
6. Stefan Sigg, *Laplacian and homology of free two-step nilpotent Lie algebras*, Journal of Algebra 185 (1996), no. 1, 144-161, https://doi.org/10.1006/jabr.1996.0317.
7. Johannes Grassberger, Alastair King, and Paulo Tirao, *On the homology of free 2-step nilpotent Lie algebras*, Journal of Algebra 254 (2002), no. 2, 213-225, https://doi.org/10.1016/S0021-8693(02)00090-X.
8. S. G. Dani and Meera G. Mainkar, *Anosov automorphisms on compact nilmanifolds associated with graphs*, Transactions of the American Mathematical Society 357 (2005), no. 6, 2235-2251, https://doi.org/10.1090/S0002-9947-04-03518-4.
9. Meera G. Mainkar, *Graphs and two-step nilpotent Lie algebras*, Groups, Geometry, and Dynamics 9 (2015), no. 1, 55-65, https://doi.org/10.4171/GGD/305.
10. Marco Aldi, Andrew Butler, Jordan Gardiner, Daniele Grandini, Monica Lichtenwalner, and Kevin Pan, *On the cohomology of Lie algebras associated with graphs*, Journal of Pure and Applied Algebra 229 (2025), no. 1, Paper No. 107838, https://doi.org/10.1016/j.jpaa.2024.107838.
11. Marco Aldi, Thor Gabrielsen, Daniele Grandini, Joy Harris, and Kyle Kelley, *Independence polynomials of 2-step nilpotent Lie algebras*, Journal of Pure and Applied Algebra 230 (2026), no. 7, Paper No. 108169, https://doi.org/10.1016/j.jpaa.2025.108169.

# Exact Layer-by-Layer Maximality Criterion for Four-Slice Lifting and Uniform Non-Maximality Escape Families for Orthogonal Exponentials on the Unit Cube (Kolountzakis-Lev-Matolcsi `arXiv:2410.12387v2`, §5.3)

## Target Problem & Exact Scope

**Kolountzakis, Lev, and Matolcsi (`arXiv:2410.12387v2`, pp. 6-8, 12, §4.2, §5.3 & §6.1)**:

Let $D = \{v \in \mathbb{R}^d : \exists i,\; v_i \in \mathbb{Z} \setminus \{0\}\}$ be the exact orthogonality set of exponentials on $[0, 1]^d$ ($x \perp y \iff x - y \in D$). Let $k(d)$ be the minimum dimension $k$ such that a maximal orthogonal set of exponentials on $[0, 1]^d$ can be covered by finitely many $k$-dimensional affine subspaces (known: $k(3) = 2$ and $k(d) \le 2q + s$ for $d = 3q + s$, so $k(4) \le 3$).

*(Exact scope & boundary: We establish (1) **uniform non-maximality escape witnesses** across all dimensions $d \ge 3$ for the cyclic orthogonal families $W_d$ and for $d = 4, 5$ shifted-window cyclic families (showing they have covering dimension $d - 2$ yet fail maximality uniformly), and (2) the **exact necessary and sufficient layer-by-layer maximality criterion** for four-slice vertical liftings $A \times \{0\} \cup M \times \{1/2\} \cup L \times (\mathbb{Z} \setminus \{0\}) \cup L' \times (1/2 + \mathbb{Z} \setminus \{0\})$, clarifying that requiring three pairwise unions to be maximal is sufficient but not proved necessary, together with the rigorous finite-union product dimension lower bound $\dim_{\mathrm{cov}}(X \times (\mathbb{Z} \setminus \{0\})) = \dim_{\mathrm{cov}}(X) + 1$. We do **not** determine $k(4)$ or claim $k(4) = 4$; the original paper's $k(4) \le 3$ remains unchanged.)*

## Main Propositions

1. **Exact Four-Slice Lifting Criterion**: Under the pairwise slice orthogonality hypotheses $A \perp M$, $A \perp L'$, $M \perp L$, $L \perp L'$ in $\mathbb{R}^{d-1}$, define $E(S) := \{x \in \mathbb{R}^{d-1} : \forall s \in S,\; x \perp s\}$. A candidate point $(x, y) \in \mathbb{R}^d$ automatically has a nonzero integer last-coordinate difference from slices at congruent heights; hence the four-slice set is **maximal orthogonal** in $\mathbb{R}^d$ **if and only if** all four height-class escape sets vanish simultaneously:
   $$E(A \cup M \cup L') = \emptyset, \quad E(M \cup L \cup L') = \emptyset, \quad E(M \cup A \cup L) = \emptyset, \quad E(A \cup L \cup L') = \emptyset.$$
   (For all remaining heights $y \notin \tfrac{1}{2}\mathbb{Z}$, the admissible set is $E(A \cup M \cup L \cup L')$, automatically contained in each of the four.)
2. **Uniform Non-Maximality Escape Families ($d \ge 3$)**:
   - In the cyclic $(d - 2)$-dimensional family $W_d$ (slice $i$ has $\alpha_i \notin \mathbb{Z}$ at coordinate $i$, $0$ at coordinate $i - 1$, and nonzero integers elsewhere), distinct slices are pairwise orthogonal for all $d \ge 3$, yet **every** all-nonzero integer vector $z \in (\mathbb{Z} \setminus \{0\})^d$ is orthogonal to $0$ and to every slice of $W_d$ while lying outside $W_d$.
   - In the $d = 4, 5$ shifted-window periodic families (coordinate $i$ nonzero integer, next $d - 3$ coordinates nonzero integer shifts of $\alpha$, last two fixed $\alpha$), every point with one nonzero integer coordinate and $\alpha_j + 1$ elsewhere uniformly escapes every slice and $0$.

## Independent Zero-Float Verification

`verify_klm_cube_four_slice_iff.py` verifies exact orthogonality ($\exists$ nonzero integer coordinate difference, distinguishing it from $|x_i - y_i| \ge 1$ via $(0, 0)$ vs. $(3/2, 0)$), exhaustively checks pairwise orthogonality and uniform non-maximality escape vectors for $W_d$ ($d = 3, 4, 5, 6$) and the shifted-window periodic families ($d = 4, 5$) on finite grid slices, verifies all four height classes of the four-slice lifting criterion on an explicit finite model, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_klm_cube_four_slice_iff.py
python -B -S -O verify_klm_cube_four_slice_iff.py
```

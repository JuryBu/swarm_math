# Local Separator Degrees of Cycle Binomial Edge Ideals and Two-Component Cuts (KPT 2507.03889v2, Question 5.10)

## Summary

This directory resolves Question 5.10 of A. Kumar, J. Pomeroy, and L. Tran (*Binomial edge ideals of crown graphs*, `arXiv:2507.03889v2`) over an arbitrary field \(K\), and establishes a general componentwise exact formula for arbitrary pair cuts together with an exact fixed-support criterion for arbitrary cuts of any finite simple graph.

1. **Complete cycle formula and spectrum (Theorem A).** For every cycle \(C_n\) (\(n \ge 4\)), every field \(K\) (arbitrary characteristic, finite or infinite), and every cut set \(T \in \mathcal{C}(C_n)\),
   \[
   v_{P_T}(J_{C_n}) = \begin{cases}
   n - 2, & |T| \in \{0, 2\}, \\
   n - |T| + c_1(C_n - T), & |T| \ge 3,
   \end{cases}
   \]
   where \(c_1(C_n - T)\) is the number of singleton surviving components. This proves sharpness of the combinatorial upper bound at every cut with \(|T| \ge 3\) and yields the complete local \(v\)-number spectrum (\(\{2\}\) for \(C_4\), \(\{3\}\) for \(C_5\), \(\{4, 6\}\) for \(C_6\), and \([\lceil 2n/3 \rceil, n - (n \bmod 2)] \cap \mathbb{Z}\) for \(n \ge 7\)).
2. **Exact pair-cut decomposition for all graphs (Theorem B).** Whenever every deleted vertex \(t \in T\) meets exactly two surviving components of \(G - T\) (without any restriction on component count, cliques, isolated vertices, edges inside \(T\), or parallel bridges), \(v_T = \sum_{i=1}^c \max\{m_i, \deg_L(i)\}\), where \(m_i\) is the minimum admissible port-meeting support in component \(D_i\) and \(L\) is the simple component-merger graph.
3. **Arbitrary cuts and multiway formulas (§2–§3).** We prove an exact fixed-support visible-arm criterion via intersections of rank-one diagonal ideals \(I_{B_t(A)}\), derive a closed formula for any single multiway cut vertex \(T = \{t\}\) on arbitrary graphs (extending block-graph exactness of Das–Kumar–Kushwaha `2612.41228v1` Thm. 3.8), and give an exact residual-budget formula when higher-arity obligations after factoring out binary brackets are disjoint.

## Files

- `proof_kpt_2507_03889_q510_local_vnumbers.md` — Complete self-contained mathematical proof and literature attribution.
- `verify_kpt_2507_03889_q510_local_vnumbers.py` — Standalone zero-dependency exact rational & finite-field (\(\mathbb{Q}, \mathbb{F}_2, \mathbb{F}_3\)) verification and physical mutation test suite (`CPython 3.9+`, pure standard library, zero floating-point arithmetic).

## Reproducibility

```bash
python -B -S verify_kpt_2507_03889_q510_local_vnumbers.py
python -B -S -O verify_kpt_2507_03889_q510_local_vnumbers.py
python -B -S verify_kpt_2507_03889_q510_local_vnumbers.py --mutate
python -B -S -O verify_kpt_2507_03889_q510_local_vnumbers.py --mutate
```

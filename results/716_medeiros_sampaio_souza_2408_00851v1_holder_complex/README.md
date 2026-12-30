# Medeiros–Sampaio–Souza Remark 5.9: Weighted-Multigraph Normal Form for $b$-Reduced Hölder Complexes

## Problem Statement

Davi Lopes Medeiros, José Edson Sampaio, and Emanoel Souza (*Selecta Mathematica (N.S.)* **31** (2025), Article 82, DOI `10.1007/s00029-025-01076-z`, `arXiv:2408.00851v1`, Remark 5.9, first conjecture) conjectured that for every abstract Hölder complex $(G,\sigma)$ (a finite undirected loopless edge-weighted multigraph) and every threshold $b \ge 1$, all $b$-reduced Hölder complexes $(G_b, \sigma_b)$ obtained by maximal sequences of A-moves (contracting light bridges, $\sigma(e) \le b$) and B-moves (merging the endpoints of a heavy bundle containing at least one edge with $\sigma(e) > b$, deleting all heavy edges in the bundle, and turning each parallel light edge into a private weighted digon) are isomorphic as edge-weighted multigraphs.

## Main Results

- **Direct weighted-multigraph normal form $N_b(G)$ (`manuscript.md`, Sections 1–2)**: Let $H = \{e : \sigma(e) > b\}$, $D = H \cup \operatorname{Br}(G)$ (computed once on the initial graph), and $\mathcal{C}$ be the vertex components of $(V,D)$. Tracking $(V,D)$-connected vertex partitions $\pi$ via the intermediate graph $Q(\pi)$ proves that crossing-edge bridge status is preserved identically throughout reduction and every legal A- or B-move merges two $\pi$-blocks along a crossing edge in $D$ while leaving private digons inert. Hence every maximal reduction terminates at the unique edge-weighted multigraph $N_b(G) = Q(\mathcal{C})$ in exactly $|V|-|\mathcal{C}|$ steps (crediting the step-count potential and length formula to the authors' commented arXiv source).
- **Exact invariants and threshold compatibility (`manuscript.md`, Section 3)**: Establishes exact output counts ($|V'| = |\mathcal{C}| + s$, $|E'| = |E| - |D| + s$, component count unchanged), the cycle-rank identity $\beta_1(N_b(G)) = \beta_1(G) - \beta_1((V,H))$, and decreasing-threshold compatibility $N_c(N_b(G)) \simeq N_c(G)$ for all $c \le b$ (along with the explicit two-edge counterexample showing non-reversibility for $c < b$).

## Files

- `manuscript.md` — Complete self-contained mathematical proof of the first (combinatorial) conjecture of Remark 5.9 (revised to address all referee remarks).
- `verify_holder_complex.py` — Primary offline pure-standard-library verifier exhausting 16,822 weighted multigraphs on $n \in \{3..7\}$ vertices (91,248 states, 131,970 legal moves) plus 768 threshold compositions by exact relabeling, with `--mutate` physical single-line mutation self-test (`32/32` kills).
- `independent_verify_holder_complex.py` — Independent zero-shared-code verifier using disjoint-set Union-Find, exact `Fraction` rational weights, explicit vertex/edge growth witness under B-moves, all-history terminal canonicalization on multi-component graphs with isolated vertices and equal-weight parallel companions, exact cycle-rank identity checks, decreasing-threshold compatibility, and the non-reversibility counterexample ($c=1<b=2$ on a weight-2 digon), with `--mutate` physical single-line mutation self-test (`22/22` kills).

## Reproducibility

```sh
python -B -S verify_holder_complex.py
python -B -S -O verify_holder_complex.py
python -B -S verify_holder_complex.py --mutate
python -B -S -O verify_holder_complex.py --mutate
python -B -S independent_verify_holder_complex.py
python -B -S -O independent_verify_holder_complex.py
python -B -S independent_verify_holder_complex.py --mutate
python -B -S -O independent_verify_holder_complex.py --mutate
```

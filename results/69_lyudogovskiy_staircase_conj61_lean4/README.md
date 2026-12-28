# Fedor B. Lyudogovskiy (arXiv:2612.35794v1) Conjecture 6.1 - Complete All-Parameter Pure-Init Lean 4.34.1 Resolution

## Target Open Problem
- **Source**: Fedor B. Lyudogovskiy, *Degree Maximizers near a Staircase in the Partition Graph*, `arXiv:2612.35794v1` (submitted 9 Dec 2026; announced / DataCite DOI minted 23 Dec 2026), Section 6, **Conjecture 6.1**.
- **Question**: Consider the induced subgraph $H(q)$ on degree-maximizing pairs of partitions in the partition graph near staircase profiles, parameterized by offsets $h \ge 0$ in the square family $q = k^2 + h$ and the oblong/product family $q = k(k+1) + h$. Does $H(q)$ stabilize up to graph isomorphism along each family for sufficiently large $k$, and what is the exact edge-count drop between the unstable endpoint and the stable limit?

## Priority & Scope Context
- In `arXiv:2612.35794v1`, $H(q)$ is the induced graph on ordered pairs $(U, V) \in \mathcal{X}_q$ of partitions of total weight $|U| + |V| = q$ satisfying $d(U) + d(V) = \lfloor \sqrt{4q+1} \rfloor - 1$ (in bijection with degree-maximizing partitions of $T_s + q$). Earlier external preprints on Lyudogovskiy's March 2026 papers (such as Z. He, `WRS-P000451-v1` / `doi:10.5281/zenodo.24668655` on `arXiv:2603.24141v1` and `arXiv:2603.27248v1`) address distinct earlier questions and do not overlap Conjecture 6.1 of `arXiv:2612.35794v1`.

## Complete All-Parameter Resolution Summary
All four universal statements are proved unconditionally from raw positive non-increasing partition definitions in a self-contained, zero-custom-axiom pure-`Init` Lean 4.34.1 formalization (ZERO `Mathlib`, ZERO `sorry`, ZERO `native_decide`, ZERO `noncomputable`, ZERO `._unsafe_rec`):

1. **Square-Family Graph Isomorphism Stabilization (`Stair.square_stable_iso`)**:
   - For **every $h \in \mathbb{N}$** and **every $k_1, k_2 \ge h + 2$**, constructs an explicit bidirectional graph isomorphism `GraphIso (k1^2 + h) (k2^2 + h)` (forward/backward maps, both two-sided inverses, and exact `Adj` biconditional on raw partitions).
2. **Product-Family Graph Isomorphism Stabilization (`Stair.prod_stable_iso`)**:
   - For **every $h \in \mathbb{N}$** and **every $k_1, k_2 \ge h + 1$**, constructs an explicit bidirectional graph isomorphism `GraphIso (k1*(k1+1) + h) (k2*(k2+1) + h)`.
3. **Exact Square-Family Endpoint Edge Difference (`Stair.square_edge_diff`)**:
   - For **every $h \in \mathbb{N}$** (including $h = 0$, where $H(1)$ has 1 edge and stable $H(k^2)$ has 0 edges), proves on the complete deduplicated raw partition graph:
     $$|E(H((h+1)^2 + h))| = |E(H((h+2)^2 + h))| + (2h^2 + h + 1).$$
4. **Exact Product-Family Endpoint Edge Difference (`Stair.prod_edge_diff`)**:
   - For **every $h \ge 1$**, proves:
     $$|E(H(h(h+1) + h))| = |E(H((h+1)(h+2) + h))| + (4h^2 - 2h + 2),$$
     while for $h = 0$ the valid product family $k \ge 1$ is already a single-vertex edgeless graph.
5. **Raw-Graph Unordered Edge Counting (`Stair.edgeCount_unordered`)**:
   - Proves directly from deduplicated complete enumeration `enumRaw q` filtered by raw partition adjacency `Adj` that directed edge count divided by 2 equals the ordered-pair undirected edge count, with exact permutation decomposition into stable edges plus disjoint endpoint exception catalogs.

## Formal Verification Summary
- **Toolchain**: Pinned `leanprover/lean4:v4.34.1`, `packages: []` (pure `Init` only; zero `Mathlib`, zero external dependencies).
- **Modules & Kernel Audit**: `18` pure-`Init` math modules (`Stair` + `Stair.*`), full cold `lake build` + `lake env leanchecker Stair` replay, `PRE/POST SHA256SUMS.txt` (`29/29 bad=0`, manifest SHA-256 `fe113de95985be15`), `OwnerScan modules=18 owners=1251 choice=261 forbidden=0` (standard Lean core axioms `propext`, `Quot.sound`, `Classical.choice` only; ZERO custom axioms; ZERO `._unsafe_rec`), `2/2` private-axiom canaries, external typed consumer PASS + false-contract `rc=1`, **`39/39` physical Lean source mutations rejected at intended owners**, and independent raw-partition Python oracle (`23` cases across $h = 0..3$, `8/8` production functions, `16/16` `CheckError` mutations).
- **Native Windows Bare CP936 Verification** (`PYTHONUTF8=0`, no `PYTHONIOENCODING`, no `ELAN_TOOLCHAIN`, `LEAN_NUM_THREADS=1`, Python 3.11.6):
  - `python -B -S tools/Accept.py`: `rc=0`, `53.891s`, `stdout=368 B` (SHA-256 `8cdc8c8d3619a888`), `stderr=0 B`, sentinel `LYUDOGOVSKIY_STAIRCASE_CONJ61_VERIFIED`.
  - `python -B -S -O tools/Accept.py`: `rc=0`, `40.281s`, `stdout=368 B` (SHA-256 `8cdc8c8d3619a888`), `stderr=0 B`, **byte-for-byte identical**.
- **Standalone Zero-Float Python Verifier**: `verify_lyudogovskiy_staircase_conj61.py` (4,799 B, SHA-256 `46c85b6cb7f73e4a...`) - dual-mode `-B -S` / `-B -S -O` byte-identical (`63 B`, SHA-256 `8b40a0f2be47c8ef`, `stderr=0 B`, `0.110s / 0.109s`).

## Archived Files
- `LyudogovskiyStaircaseConj61_Lean4.tar.gz` (40,551 B, SHA-256 `b95c2c04531a6ed4...`) - Extract with `tar -xzf LyudogovskiyStaircaseConj61_Lean4.tar.gz` and run `python -B -S tools/Accept.py`.
- `verify_lyudogovskiy_staircase_conj61.py` (4,799 B, SHA-256 `46c85b6cb7f73e4a...`) - Standalone raw-partition finite oracle + 16/16 AST mutation suite (`python -B -S verify_lyudogovskiy_staircase_conj61.py`).

## References
- F. B. Lyudogovskiy, "Degree Maximizers near a Staircase in the Partition Graph", arXiv:2612.35794v1 [math.CO], 9 Dec 2026. https://arxiv.org/abs/2612.35794
- E. Briand, "On partitions with k corners not containing the staircase with one more corner", Discrete Applied Mathematics 314 (2022), 162-168. https://doi.org/10.1016/j.dam.2022.02.012
- C. Kimberling, "Sequence A366461", The On-Line Encyclopedia of Integer Sequences (2023). https://oeis.org/A366461
- F. B. Lyudogovskiy, "The Degree Landscape of the Partition Graph: Maximal Degree, Extremal Vertices, and Spectra", arXiv:2603.24141v1 [math.CO], 25 Mar 2026. https://arxiv.org/abs/2603.24141
- F. B. Lyudogovskiy, "Degree theory of the partition graph: exact maxima, profiles, and fibres", arXiv:2603.27248v1 [math.CO], 28 Mar 2026. https://arxiv.org/abs/2603.27248
- Z. He, "Gap and multiplicity coordinates for the partition-transfer graph", World Research State preprint WRS-P000451-v1 (30 Nov 2026). https://doi.org/10.5281/zenodo.24668655

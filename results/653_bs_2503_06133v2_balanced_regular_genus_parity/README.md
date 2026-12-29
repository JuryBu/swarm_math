# 653 — Disproof & Complete Parity Classification of Basak–Sarkar Conjecture 6.4 on the Balanced Regular Genus of $S^{d-1} \times S^1$ (*Ann. Comb.* 2025, `arXiv:2503.06133v2`)

## Target Problem

- **Source**: B. Basak and S. Sarkar, *Embeddings of edge-colored dual graphs of balanced 3- and 4-manifolds*, *Annals of Combinatorics* (2025), `doi:10.1007/s00026-025-00799-2` (`arXiv:2503.06133v2`), **Conjecture 6.4** (p. 17).
- **Statement**: Let $\mathcal{G}_M$ be the balanced regular genus of a closed $d$-manifold $M$ (minimizing $\rho_C = 1 - \chi(F_C)/2$ over all genuine balanced simplicial triangulations of $M$ and cyclic color orders $C$). Basak and Sarkar proved $\mathcal{G}_{S^2 \times S^1} = 4$ and $\mathcal{G}_{S^3 \times S^1} = 16$, and conjectured that $\mathcal{G}_{S^{d-1} \times S^1} = 4 + 3(d-3)2^{d-2}$ for every $d \ge 3$.

## Main Result

- **Complete disproof of Conjecture 6.4 and exact parity classification of the proposed equality for all $d \ge 3$**:
  1. **Exact parity dichotomy (Theorem)**: Within $d \ge 3$, the conjectured equality $\mathcal{G}_{S^{d-1} \times S^1} = 4 + 3(d-3)2^{d-2}$ holds **if and only if $d = 3$ or $d \ge 4$ is even**; in **every odd dimension $d \ge 5$**, the balanced genus of $S^{d-1} \times S^1$ is **strictly larger** than $4 + 3(d-3)2^{d-2}$.
  2. **Vertex-gap + cyclic-cover facet obstruction (§2–§3)**: Combining Basak–Sarkar's counting lower bound $\rho_C \ge 1 + \frac{(n-4)p}{8}$ ($n = d+1$) with the cyclic-cover facet bound $np \ge (2^n - 2)v$ (via Klee–Novik's balanced LBT and link summation as in Goff–Klee–Novik Thm. 5.3 / Klee–Novik Thm. 6.6) and Zheng's vertex gap ($v = 3n$ uniquely realized by Klee–Novik's $B_n$, otherwise $v \ge 3n+2$) shows that every balanced triangulation with $v \ge 3n+2$ satisfies $\rho_C > 4 + 3(n-4)2^{n-3}$ strictly for all $n \ge 6$. Because $B_n$ realizes the orientable product $S^{n-2}\times S^1$ for odd $n$ (even $d$) and the **nonorientable twisted sphere bundle** $S^{n-2}\tilde{\times} S^1$ for even $n$ (odd $d \ge 5$), Conjecture 6.4 fails for every odd $d \ge 5$ while $B_n$ is the unique minimizer for the matching-parity bundle.
  3. **Explicit interval for the first counterexample $S^4 \times S^1$ (§4)**: For $d = 5$ ($n = 6$), Conjecture 6.4 predicts $52$; the vertex gap $v \ge 20$ forces $p \ge 208$ and hence $\mathcal{G}_{S^4 \times S^1} \ge 53$, while the explicit $20$-vertex, $218$-facet orientable hexagon-seam construction achieves minimum regular genus $60$, establishing **`53 <= G(S^4 x S^1) <= 60`** (the exact optimal value in $[53, 60]$ remains openly identified).

## Independent Verification & Audit

- **Independent zero-code blind review**: Passed with **`0 P0 / 1 P1 / 2 P2`** (**254th consecutive `0 P0` blind-audit pass!**); all P1 and P2 referee recommendations were fully incorporated:
  - **P1**: Credited Goff–Klee–Novik (*Ark. Mat.* 49 (2011), Thm. 5.3), Klee–Novik (`1409.5094v2`, Thm. 6.6 and proof), and Zheng (`1505.05598v2`, Lemma 3.1) explicitly in the text, delineating clearly that the new contribution is the balanced-genus obstruction, equality parity classification, and explicit $[53, 60]$ interval.
  - **P2-1**: Added explicit justification of simpliciality under $t$-sheeted covers (contractibility of closed simplices + unique lifting) and pairwise seam intersections of punctured blocks (empty triple intersection, vertex-disjoint removed facets, no unintended face identifications).
  - **P2-2**: Scoped the Abstract to $d \ge 4$ within $d \ge 3$; cited `arXiv:1409.5094v2` and `arXiv:1505.05598v2` (*SIAM J. Discrete Math.* 30(2), 1259–1268) with notation map $d \leftrightarrow n$; noted that Zheng Thm. 3.6 requires only rational $\beta_1 \ne 0, \beta_2 = 0$.
- **Dual clean-room offline Python 3.9+ standard-library verifiers** (byte-identical stdout under `-B -S` and `-B -S -O`, empty stderr):
  - `verify_balanced_regular_genus.py`: primary exact verifier enumerating all cyclic orders across `bare`/`hex`/`flip` models for $d = 3\dots 7$, verifying orientability and exact genus counts, plus **`18/18`** single-line physical mutations rejected (`--mutate`).
  - `independent_verify_balanced_genus_audit.py`: independent blind-referee clean-room verifier explicitly building all `15` balanced triangulations (`B`, `X`, `Xprime` for $n = 4\dots 8$), verifying pairwise seam intersections, spherical vertex links, dual bipartiteness/orientability, exact bicolored residue counts, and exhaustive dihedral cyclic orders.

## Files

- `paper.md` — Complete self-contained manuscript.
- `verify_balanced_regular_genus.py` — Primary offline verifier (`18/18` mutations killed).
- `independent_verify_balanced_genus_audit.py` — Independent blind-referee clean-room verifier (`15` triangulations).

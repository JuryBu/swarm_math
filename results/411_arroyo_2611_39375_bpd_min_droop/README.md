# Arroyo-Gregory-Poudel (arXiv:2611.39375v1) Problems 4.1 and 4.2: Unit Rank Potential, Bipartiteness, and Pattern-Subgraph Obstructions for Reduced Bumpless Pipe Dreams

## Source Problem

J. Arroyo, A. Gregory, and P. Poudel, *A Graph on Reduced Bumpless Pipe Dreams*, [arXiv:2611.39375v1](https://arxiv.org/abs/2611.39375v1) (29 November 2026), §4.3, Problems 4.1 and 4.2 (p. 18):

1. **Problem 4.1 (first question):** If $u \le w$ in classical pattern containment, must the minimal-droop graph $H_w$ contain a subgraph isomorphic to $H_u$?
2. **Problem 4.1 (second question):** If $u$ occurs twice in $w$, must $H_w$ contain two distinct $H_u$ subgraphs?
3. **Problem 4.2 (bipartiteness clause):** Is the minimal-droop graph $H_w$ bipartite for every permutation $w \in S_n$?

## Main Results

We resolve all three questions completely (**No, No, Yes**), while leaving the separate diameter question of Problem 4.2 open:

- **Theorem 1 (All-Order Unit Rank Potential and Bipartiteness — Problem 4.2, Yes):** For any reduced bumpless pipe dream $B$, define the northwest flux $P_B(i,j) = \sum_{t=1}^i E_B(t,j)$ and the blank-supported potential
  $$F(B) = \sum_{B(i,j)=\text{blank}} \big(i + j - P_B(i,j)\big).$$
  Every forward minimal droop $B \to B'$ satisfies $F(B') = F(B) - 1$ identically across all four corner types and degenerate rectangles. Consequently, $F \bmod 2$ properly $2$-colours $H_w$ for every $w \in S_n$, and the exact graph distance from the Rothe tiling $B_0$ is $d_{H_w}(B_0, B) = F(B_0) - F(B)$.
- **Theorem 2 (Minimum-Order Pattern-Subgraph Counterexample — Problem 4.1, No):** For $u = 321465 \le w = 3241576$ (a single deletion of position $3$), $H_u \cong K_{1,4}$ has degree sequence $(4,1,1,1,1)$ while $H_w$ has degree sequence $(3,3,1,1,1,1)$, so $H_u$ does not embed into $H_w$ even as an ordinary (non-induced) subgraph, despite unconditional vertex-count monotonicity $|V(H_u)| \le |V(H_w)|$ (Fink–Mészáros–St. Dizier 2021). Host order $n = 7$ is exact minimum: all $3{,}600$ immediate-deletion pairs through $n \le 6$ admit ordinary subgraph embeddings. Appending arbitrary largest fixed points preserves the obstruction in every order $n \ge 7$.
- **Theorem 3 (Unbounded Multiplicity Collapse Family — Problem 4.1, No):** For every $k \ge 1$, the permutation $w_k = (k+1),(k+3),1,2,\dots,k,(k+2)$ contains exactly $k$ occurrences of $2413$, yet $H_{w_k} \cong H_{2413} \cong K_2$ has only a single edge (aligning with the unique-$132$ criterion of Stanley 2017 and Weigandt 2018). For edge-bearing patterns, $w_2 = 35124$ is exact minimum host order $5$. We further give an exact local anchor criterion characterizing when distinct $2413$ occurrences collapse onto the same Rothe-anchored minimal droop.

## Independent Verification

- Independent zero-code blind referee audit passed with `P0 = 0, P1 = 0` (all four `P2` attribution/clarity remarks incorporated into the proof manuscript), independently verifying via a row-mask enumerator all $328{,}843$ reduced moves through $S_7$, all $3{,}600$ embeddings through $S_6$, the $k=1,\dots,12$ family, and `30/30` physical mutations under both `python -B -S` and `python -B -S -O`.
- Accompanying pure-integer, zero-float Python 3.9+ stdlib verifier [`verify_arroyo_2611_39375_bpd_min_droop.py`](./verify_arroyo_2611_39375_bpd_min_droop.py) independently enumerates $S_1$–$S_7$ (with exact order-8 table confirmed), verifies all $3{,}600$ immediate-deletion embeddings through $n \le 6$, certifies both counterexamples and $w_k$, and kills `32/32` physical source mutations under both `python -B -S` and `python -B -S -O` with identical stdout SHA-256.

## Files

- [`proof_arroyo_2611_39375_bpd_min_droop.md`](./proof_arroyo_2611_39375_bpd_min_droop.md): Self-contained proof of Theorems 1–3 and finite minimality certificates.
- [`verify_arroyo_2611_39375_bpd_min_droop.py`](./verify_arroyo_2611_39375_bpd_min_droop.py): Pure-integer, zero-float Python 3.9+ verifier with 32 physical source mutations.

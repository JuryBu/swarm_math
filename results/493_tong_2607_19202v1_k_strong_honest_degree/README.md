# Tong (arXiv:2607.19202v1) Problem 4.11 (qndegrees): Degree-One Dichotomy for Higher-Arity Strong Honest Definitions

## Problem Statement

Let $T$ be a complete first-order theory, let $x = (x_1, \ldots, x_k)$ be a
$k$-tuple of object variable blocks ($k \ge 1$), and let $\varphi(x; y)$ be a
formula. In M. Tong, *Homogeneous hypergraph regularity lemmas via $k$-strong
honest definitions* (`arXiv:2607.19202v1`, Section 4, Definition 4.9
`\label{defnkSHDlegit}` and Problem 4.11 `\label{qndegrees}`; previously
Problem 5.4.11 in Tong's 2025 PhD thesis), a $k$-strong honest definition
scheme $(H(x; z_0), P_1(x_{-1}, y; z_1), \ldots, P_k(x_{-k}, y; z_k))$ has
degree $N$ if for every model $M \models T$, every finite scalar subset
$B \subseteq M$ with $|B| \ge 2$, and every $a \in M^x$, there exist $N$
witness lists $c^1, \ldots, c^N$ from $B$ such that for each $b \in B^{|y|}$
some branch $j \in \{1, \ldots, N\}$ contains $a$ and renders $\varphi(\cdot; b)$
constant on the cell $C(\cdot, b; c^j)$.

Having noted that $k = 1$ always collapses to degree one, Problem 4.11 asks
whether every formula admitting a finite-degree $k$-strong honest definition
always admits one of degree one (without assuming NIP).

## Main Results (`proof.md`)

We resolve Problem 4.11 completely across both the general and NIP regimes:

1. **Trace Decoding Obstruction (Section 2, Lemma 2)**:
   - Any degree-one scheme with $t = \sum_{i=0}^k |z_i|$ scalar witness
     coordinates defines the entire trace of $\varphi(a; y)$ on $B^{|y|}$ via
     the single formula $D(y; c) := \exists x'\,[C(x', y; c) \land \varphi(x'; y)]$.
   - Consequently, for every finite scalar set $B \subseteq M$ with $|B| \ge 2$,
     at most $|B|^t$ traces occur on $B^{|y|}$, forcing $\varphi(x; y)$ to be
     NIP.
2. **Negative Answer Without NIP — Exact Minimal Degree Two (Section 3, Theorem 1)**:
   - In the complete strongly $2$-distal theory $T_{\mathrm{RG}}$ of the
     countable random graph, the ternary formula
     $\varphi(x_1, x_2; y) := E(x_1, x_2) \land E(x_1, y)$ (essential in all
     three free variables) shatters every finite $B$ of size $n$ (giving $2^n$
     traces) and hence admits no degree-one scheme.
   - Encoding truth values via equality pairs $(u, u)$ / $(u, v)$ from $B$
     yields an explicit $2$-strong honest definition of degree $2$ valid in
     every graph (extending to all $k \ge 2$ via dummy object blocks).
3. **Positive Answer in NIP Theories via Face-Trace Synchronization (Section 4, Proposition 3)**:
   - Pruning unused branches (building on Tong, Remark 4.5) and applying
     formula-level UDTFS (Eshel–Kaplan, Theorem 14; theory-level NIP due to
     Chernikov–Simon, Theorem 15) to each face predicate $P_i((x_{-i}, z_i); y)$
     synchronizes the branch index simultaneously across all $k$ faces,
     reducing any finite-degree scheme to degree one (minimal whenever $T$ has
     a model with at least two elements, or under positive-degree convention).
   - **Corollary 4**: For fixed $k \ge 1$, a complete theory is NIP and
     strongly $k$-distal if and only if every $k$-partitioned formula admits a
     degree-one $k$-strong honest definition.
4. **Transversal Threshold Repair & Scope Boundaries (Section 5)**:
   - Records a strict-threshold repair ($q = 1 + \mathrm{VC}^*(\theta_{\Psi,N})$,
     $m_{\Psi,N} = |y| q$) using Matousek's $(p, q)$-theorem for the non-strict
     inequality printed in `[1, Fact 4.13]`.
   - Proves every formula in $T_{\mathrm{RG}}$ admits a finite-degree
     $k$-strong honest definition for $k \ge 2$ and isolates a finite
     tournament domination obstruction showing why Problem 4.15 (uniform
     finite-degree existence without NIP) and Problem 5.16 remain open.

## Provenance and Literature Attribution

- M. Tong (`arXiv:2607.19202v1`, Definition 4.9, Problem 4.11, Remark 4.5,
  Theorem 4.12; PhD thesis, Univ. of Leeds, 2025, Problem 5.4.11) defined
  $k$-strong honest definitions, recorded the $k = 1$ collapse and Mira
  Tartarotti's full-face conjunction remark, and posed Problem 4.11.
- A. Chernikov and P. Simon (`Trans. AMS` 367 (2015), Theorem 15) proved
  theory-level UDTFS for NIP theories; S. Eshel and I. Kaplan (`J. Math. Log.`
  21 (2021), Theorem 14) proved the formula-level UDTFS characterization;
  J. Matousek (`Discrete Comput. Geom.` 31 (2004), Theorem 4) established the
  strict-growth $(p, q)$-transversal theorem.
- The new contributions here are the degree-one trace-decoding obstruction,
  the exact degree-two essential counterexample in the random graph settling
  Problem 4.11 negatively in general, the face-trace synchronization reduction
  to degree one under NIP, and the explicit transversal threshold repair.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned **`0 P0`, `1 P1`, and `2 P2`**
(`MINOR_REVISION`; novelty audit confirmed no prior solution to the higher-arity
degree problem while noting partial overlap on preexisting ingredients), all
resolved 100% in `proof.md`:
- **P1**: Clarified the one-element-model edge case where $N = 0$ is vacuous
  under $0 \in \mathbb{N}$, stating explicitly that every finite-degree formula
  in an NIP theory admits a degree-one scheme, which is minimal whenever $T$
  has a model with at least two elements (or degrees are taken in $\mathbb{N}^+$),
  and fixing $(M, B, a)$ with $|B| \ge 2$ before selecting a used branch $j_0$.
- **P2-1**: Restricted the $|B|^t$ trace bound in Lemma 2 explicitly to finite
  scalar sets with $|B| \ge 2$ and handled one-element models separately in the
  padding argument.
- **P2-2**: Added explicit provenance attributions for Tong's 2025 thesis
  Problem 5.4.11, the known $k = 1$ collapse, Remark 4.5 (Mira Tartarotti),
  Chernikov–Simon Theorem 15 vs. Eshel–Kaplan Theorem 14, and objective wording
  on the Fact 4.13 discrepancy without priority claims.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_tong_2607_19202v1_k_shd_degree.py` | 12,271 | `0bac7fbdc5160737d3db12445ebd5adfa8df80943f8384a14f857a0a885ec801` | Exhaustive checks over all 74 labeled graphs on $n=2..4$ (738 pairs, 29,336 queries, 179,216 cell checks), 512 trace-decoding matrices, 4,096 face-synchronization spectra, 2,044 powerset traces, and 7-vertex tournament domination (`133 B`, SHA-256 `5763cce6aa65f89e...`) + `46/46` physical single-line mutations killed byte-identically (`175 B`, SHA-256 `b5ff0d60140087f7...`) |
| `verify_tong_2607_19202v1_referee.py` | 14,587 | `0a5c2a4d0383b92606ab753ce45362e2feaa2cabad55752805b880669e067c87` | Independent clean-room checks across 87 graph models (85,380 `(a,B)`, 316,823 `(a,B,b)` queries), integer Rado shattering for $n=2..10$, finite linear-order UDTFS synchronization (1,300 `(a,B,width)`, 7,750 queries, 52,894 cell hits, 40,160 mixed-union errors), 2..4-vertex tournaments (`437 B`, SHA-256 `8e7414164f38cf4d...`) + `48/48` physical single-line mutations killed byte-identically |

Total independent dual-mode physical source mutations killed: **`94 / 94`** (`0` survivors).

```sh
python -B -S verify_tong_2607_19202v1_k_shd_degree.py
python -B -S -O verify_tong_2607_19202v1_k_shd_degree.py --mutations
python -B -S verify_tong_2607_19202v1_referee.py
python -B -S -O verify_tong_2607_19202v1_referee.py
```

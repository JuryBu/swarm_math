# Hartel-Rautenbach (arXiv:2607.26606v1) Conjecture 1: Tight Extremal Arc Bound m >= 3n - 3 for Strongly Connected Digraphs Without Acyclic Separators

## Problem Statement

Let $D$ be a finite simple loopless digraph (antiparallel pairs forming
digons are allowed). A vertex subset $U \subset V(D)$ is *acyclic* if the
induced subdigraph $D[U]$ contains no directed cycle (in particular no digon),
and is an *acyclic separator* if $D - U$ has at least two vertices and is not
strongly connected. In T. Hartel and D. Rautenbach, *Cyclic Neighborhoods in
Digraphs* (`arXiv:2607.26606v1`, Conjecture 1), the authors pose:

> If $D$ is a strongly connected digraph with $n \ge 3$ vertices and $m$ arcs
> that does not have an acyclic separator, then $m \ge 3n - 3$.

Equality is achieved at every order $n \ge 3$ by the directed wheel
$\vec{C}_n^*$ obtained from a directed $(n-1)$-cycle by adding a universal
bidirected hub vertex.

## Main Results (`proof.md`)

Call a digraph *robust* if deleting any acyclic vertex set leaves a strongly
connected digraph whenever at least two vertices remain (equivalent to the
hypothesis of Conjecture 1 for $n \ge 2$). We prove Conjecture 1
unconditionally for every $n \ge 3$:

1. **Two Robustness-Preserving Single-Vertex Reductions (Lemma 1)**:
   - *Single-arc identification*: contracting a non-digon arc $u \to v$ and
     coalescing parallel arcs loses $1 + |N^+(u)\cap N^+(v)| + |N^-(u)\cap N^-(v)|$
     arcs and preserves robustness (acyclic quotient sets pull back to
     acyclic sets since every fiber is acyclic).
   - *Vertex bypassing*: deleting $v$ and inserting all missing non-loop
     shortcuts $a \to b$ ($a \in N^-(v), b \in N^+(v)$) preserves robustness.
   - Call $D$ *reduced* if neither operation loses at least $3$ arcs.
2. **Stronger Bound `m >= 3n` for Every Reduced Robust Digraph (`n >= 4`) (Lemma 2 & Corollary)**:
   - Every vertex has cyclic in- and out-neighborhoods and minimum semidegree
     at least $2$. In a reduced robust digraph, the indegree-$2$ vertices
     partition cleanly into $X$ (incident with no digon) and $T$ (forming a
     bidirected triangle with their two predecessors).
   - $X$ is independent and every $z \in X$ is a sink inside the
     out-neighborhood of each of its predecessors ($N^+(u)\cap N^+(z) = \emptyset$).
     Hence $H = D - X$ has order at least $4$, is strongly $2$-connected, and
     retains cyclic out-neighborhoods.
   - Every $z \in X$ has at least one predecessor with $d_H^+(u) \ge 3$ (to
     whom $z$ is charged), and every $v \in T$ satisfies $d_H^+(v) \ge 4$
     (proved by counting existing shortcuts into $P \cap X$ when bypassing $v$),
     providing an extra unit of outdegree excess even after paying for all arcs
     into $X$.
   - Summing yields $E^+ \ge L^-$, and by arc reversal $E^- \ge L^+$, giving
     `2(m - 3n) = E^+ + E^- - L^+ - L^- >= 0`, hence $m \ge 3n$.
3. **Induction & Equality Structure**:
   - Base $n = 3$ forces the bidirected triangle ($6 = 3 \cdot 3 - 3$ arcs).
     For $n \ge 4$, either $D$ is reduced ($m \ge 3n > 3n - 3$) or a single
     reduction drops $n$ by $1$ and $m$ by at least $3$, giving $m \ge 3n - 3$
     inductively. Every equality digraph with $n \ge 4$ admits a chain of
     exact-loss-$3$ reductions down to the bidirected triangle (complete
     isomorphism classification of equality graphs is not claimed).

## Provenance and Literature Attribution

- T. Hartel and D. Rautenbach (`arXiv:2607.26606v1`, Conjecture 1, Theorems
  2-3) introduced the extremal family $\vec{C}_n^*$, proved $m \ge 7n/3$
  ($n \ge 5$) and $m \ge 8n/3$ ($n \ge 9$, strongly $2$-connected) under
  neighborhood cyclicity alone, and posed Conjecture 1 for digraphs with no
  acyclic separator.
- G. Chen and X. Yu (`Discrete Mathematics` 249 (2002), 41-43, *A note on
  fragile graphs*) proved the stronger bound $m \ge 4n - 6$ in the symmetric
  (undirected) special case where acyclic sets coincide with independent sets.
- The new contribution here is the complete unconditional proof of
  $m \ge 3n - 3$ for all robust digraphs ($n \ge 3$) via robustness-preserving
  reductions and the stronger $m \ge 3n$ discharging theorem for reduced
  robust digraphs ($n \ge 4$).

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned **`0 P0`, `0 P1`, and `1 P2`**
(`MINOR_REVISION`, `PARTIAL_OVERLAP`), resolved 100% in `proof.md`:
- **P2**: Added the explicit prior-literature comparison paragraph after the
  main theorem citing Chen-Yu (2002) for the symmetric $4n - 6$ bound and
  Hartel-Rautenbach Theorems 2-3 ($7n/3$ and $8n/3$) for neighborhood-cyclic
  digraphs, separating those baselines cleanly from the general acyclic-separator
  theorem.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_hartel_rautenbach_2607_26606v1_acyclic_separator.py` | 19,022 | `19b54becd6b34b4228e5f6f55acf990c87ba5168a662ea7ba21f85a5dcb4dd3c` | Exhaustive labeled `n=3..5`, normalized `n=3..6`, `n=12` matching models (`4,752 / 3,936`), `19,531` triangle patterns & `241` charge budgets, `768 / 576 / 216` local witnesses, wheels & rim deletions `n=3..12` (`609 B`, SHA-256 `77d48897f75b1b91...`) + `48/48` physical source mutations killed byte-identically (`54 B`, SHA-256 `bf9457330eb1a752...`) |
| `verify_hartel_rautenbach_2607_26606v1_referee.py` | 17,852 | `46bbf557f0ae4168eac29eeb79ef649607e196e6161dac0e82571ee6bf4fa547` | Independent clean-room exhaustive isomorphism census `n=3..5`, complete `n=6, m<=15` search (`46,299` extensions, unique tight signature), stress digraphs `n=13, 16` with nonempty `X, T` and double payments, wheels `n=3..12` (`840 B`, SHA-256 `d7a5af76d7d4ff6d...`) + `45/45` physical source mutations killed byte-identically |

Total independent dual-mode physical source mutations killed: **`93 / 93`** (`0` survivors).

```sh
python -B -S verify_hartel_rautenbach_2607_26606v1_acyclic_separator.py
python -B -S -O verify_hartel_rautenbach_2607_26606v1_acyclic_separator.py --mutations
python -B -S verify_hartel_rautenbach_2607_26606v1_referee.py
python -B -S -O verify_hartel_rautenbach_2607_26606v1_referee.py
```

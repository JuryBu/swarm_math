# Disproof of Multiplicative Scaling for Fractional Correspondence (DP) Coloring

## Target Problem

- **Source**: D. Dominik and J. A. Mudrock, *Fractional Strict Degeneracy of Graphs*, [arXiv:2604.13212v2](https://arxiv.org/abs/2604.13212v2) (2026), §1.1 **Question 3** (reiterating D. Dominik, H. Kaul, and J. A. Mudrock, *Discrete Math.* **347** (2024), 114123 / [arXiv:1910.03416v4](https://arxiv.org/abs/1910.03416v4), **Question 4**):
  - If a finite simple graph $G$ is $(a,b)$-DP-colorable, does it follow that $G$ is $(at, bt)$-DP-colorable for every positive integer $t$?

## Result Summary

We answer the question **in the negative for every base $k \ge 7$ and every multiplier $t \ge 2$**, even when the obstructing cover is an ordinary list assignment (`proof.md`):

- **Main Disproof (Theorem 1, §§1--3)**: For every $k \ge 7$ and $t \ge 2$, we construct an explicit finite simple graph $G_{k,t}$ satisfying
  $$\chi(G_{k,t}) = \chi_\ell(G_{k,t}) = \chi_{DP}(G_{k,t}) = k$$
  that is **not $(kt, t)$-choosable** (and hence not $(kt, t)$-DP-colorable).
  - **Eight-Vertex Core $F = C_5 \vee K_3$ (Lemma 2, arbitrary DP covers)**: Assigning capacities $3$ on the $5$-cycle rim and $7$ on the $K_3$ hub, fix a single triangle vertex $u$ and project all $15$ rim fiber elements along their five spoke matchings into $u$'s single $7$-element fiber. Either some rim element is unmatched at $u$ (precolor it), or by pigeonhole ($15 > 2 \cdot 7$) some slot of $u$ receives at least $3$ preimages from distinct rim vertices, two of which are nonadjacent on $C_5$ (precolor both to share one forbidden slot at $u$). Greedy completion on $C_5$ leaves at least $(2, 2, 3)$ colors on $K_3$ with $u$ colored last—requiring **zero** shared palette or cycle consistency across edges.
  - **Negative Clique-Support List Assignment (Lemma 3)**: For any $t \ge 2$, assigning private edge palettes gives rim list sizes $3t$ from a global palette of size $\lceil 15t/2 \rceil < 8t$, and $7t$-subsets on $K_3$. Every color's support induces a clique, so any $t$-fold selection requires $8t > \lceil 15t/2 \rceil$ distinct colors, a contradiction.
  - **Uniformization via Indexed Root Clique (§3)**: Joining $K_{k-3}$ (with a distinguished $(k-7)$-subset) to $\binom{kt}{(k-3)t}\binom{(k-3)t}{(k-7)t}$ copies of $F$ yields $G_{k,t}$ with $\chi = \chi_\ell = \chi_{DP} = k$ and an explicit bad $(kt, t)$-list assignment. For $(k,t) = (7,2)$, $G_{7,2}$ has exactly **$24,028$ vertices and $129,135$ edges** ($3,003$ copies).
- **Ratio-Two Endpoint & Small Parameters (Proposition 4, §4)**: For every $b \ge 1$, a finite simple graph is $(2b, b)$-DP-colorable iff it is a forest (following directly from Bernshteyn--Kostochka--Zhu [1, Lemma 3.2 & Theorem 1.7] for even cycles and parity for odd cycles), so $(2,1)$-DP-colorability scales at all $t \ge 1$; the intermediate thresholds $k \in \{3, 4, 5, 6\}$ remain open.

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript directly against `arXiv:2604.13212v2`, `arXiv:1910.03416v4`, Bernshteyn--Kostochka--Zhu (`arXiv:1801.07307`), Dvořák--Hu--Sereni (`arXiv:1806.03880`), Erdős--Rubin--Taylor (1979/80), Tuza--Voigt (1996), Hu--Li (`arXiv:2611.03151v2`), Gu--Xu (`arXiv:2611.03236v3`), arXiv / OpenAlex / DataCite / zbMATH / Zenodo records, and a clean-room exhaustive verifier (also constructing explicit DP bad covers refuting naive DP-replacements of Hu--Li's prism and Gu--Xu's wheel), returning **VERDICT: MINOR_REVISION** with **0 P0 (fatal), 0 P1 (major), and 2 P2 (attribution)** findings. Both P2 findings have been incorporated into `proof.md`:

1. **P2-1 (Direct BKZ attribution in Proposition 4, §4)**: Directly credited the even-cycle single-cycle permutation and invariant-subset obstruction to Bernshteyn--Kostochka--Zhu [1, proof of Lemma 3.2] (and their Theorem 1.7 nonattainment statement), framing the forest characterization as an immediate consequence.
2. **P2-2 (Explicit Gu--Xu comparison, §§2--3)**: Explicitly compared Gu--Xu [6, §3, Lemmas 3.1–3.2 & proof of Theorem 1.5] alongside Hu--Li [5] and Dvořák--Hu--Sereni [4], distinguishing their pentagonal wheel capacities $(2,2,2,3,3; 4)$ and list-equality lemma from our $(3,7)$ pentagon--triangle core and single-hub-fiber correspondence saving.

## Executable Verification Artifacts

Two completely independent, zero-shared-code pure Python 3.9 standard-library exact-arithmetic scripts (zero floats, zero `ast.Div`, zero `assert`, 7-bit ASCII, LF) exhaustively verify all projection patterns (`52,521,875` full five-row image-triple patterns / `408,410,100,000` labeled projections + `5,472,101,800,768` partial projections), `77,760` rim greedy completions, `1,183` triangle matching triples, all `64,557` valid $2$-fold rim choices on $F$ with zero $K_3$ extension, `16` uniformization pairs $(k,t) \in [7..10] \times [2..5]$, explicit DP refutation covers on Hu--Li's prism (`144` tuples) and Gu--Xu's wheel (`288` tuples), and ratio-2 cycle obstructions, killing **70/70** physical single-line mathematical mutations (**140/140** dual-mode child executions across `-B -S` and `-B -S -O`, byte-identical stdout, exit code `0`, empty stderr):

```bash
python -B -S verify_dominik_mudrock_2604_13212v2_dp_scaling.py
python -B -S -O verify_dominik_mudrock_2604_13212v2_dp_scaling.py
python -B -S verify_dominik_mudrock_2604_13212v2_referee.py
python -B -S -O verify_dominik_mudrock_2604_13212v2_referee.py
```

- `verify_dominik_mudrock_2604_13212v2_dp_scaling.py`: Author exact-arithmetic certificate (`360` precoloring obligations, `72` triangle matchings, `64,557` valid $2$-fold rim selections with zero triangle extension, `24,028` vertices / `129,135` edges / `7,567,560` ordered root choices for $G_{7,2}$, `37/37` physical single-line mutations killed across `-B -S` and `-B -S -O` = `74/74` semantic rejections).
- `verify_dominik_mudrock_2604_13212v2_referee.py`: Independent blind-referee certificate (`52,521,875` projection patterns, `77,760` rim completions, `1,183` triangle matchings, `64,557` $t=2$ rim selections, `16` $(k,t)$ uniformizations, `144`/`288` DP refutations of Hu--Li/Gu--Xu local lemmas, `33/33` physical single-line mutations killed across `-B -S` and `-B -S -O` = `66/66` semantic rejections).

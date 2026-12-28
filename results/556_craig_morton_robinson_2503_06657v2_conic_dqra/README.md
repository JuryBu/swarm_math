# Problem 2.14 of Craig–Morton–Robinson (`arXiv:2503.06657v2` / *Order* 43, 2026): Conic Distributive Quasi Relation Algebras, Finite Odd Sugihara Chain Rigidity, and Countable Width-Two Split Counterexample

## Result Summary

This directory contains a complete resolution of **Problem 2.14** (all three questions, across both textual conventions) of Andrew Craig, Wilmari Morton, and Claudette Robinson, *Representability for distributive quasi relation algebras via nested sums* (*Order* **43**, article 19, 2026, DOI `10.1007/s11083-026-09732-5`; `arXiv:2503.06657v2`):

- **Resolution Across Conventions:** Both the preprint `arXiv:2503.06657v2` (lines 345–348) and the published *Order* PDF (§1, following `(In)`) display a forward-order first formula $r(l(a)l(b))$ alongside the standard reverse-order second formula $l(r(b)r(a))$, while the journal version restores the hypothesis *conic* in Question 3.
  - **Under the standard Galatos–Jipsen reverse-order dual product $u + v = r(l(v)l(u)) = l(r(v)r(u))$** (consistent with Galatos–Jipsen 2013 and the authors' subsequent `arXiv:2610.38984`), the published Problem 2.14 answers are **No, Yes, Yes** (nontrivial algebras; trivial one-element $S_1$ noted explicitly):
    1. **Q1 (Infinite, Conic, Totally Irreducible $e$) — No:** We construct a countable, width-two, conic DqRA with totally irreducible identity $e$ by splitting each translation $T_n$ of the two-periodic transformation monoid on $\mathbb{Z}$ into $T_n^- < T_n^+$ (with $e = T_0^0$ inserted between $T_0^-$ and $T_0^+$), multiplying translation tags by the $S_3$ monoid $\star$, keeping nontranslations as a singleton-fiber two-sided ideal, and lifting $(R, L, D)$ to $(r, l, d)$. Furthermore, every conic odd involutive FL-algebra satisfies $x \parallel y \Rightarrow x = r^2(y), y = r^2(x)$, proving width $\le 2$ is sharp and cyclic ($r = l$) algebras are always chains.
    2. **Q2 & Q3 (Finite, Conic) — Yes, Yes:** Every **finite conic odd involutive FL-algebra**—without assuming commutativity, idempotence, distributivity, or a third negation—is isomorphic to an odd Sugihara chain $S_{2k+1}$ (plus the trivial chain $S_1$), proved by endpoint absorption ($z > b \Rightarrow tz = zt = t$) and recursive interior peeling $(b, t)$.
    3. **Preprint v2 Literal Q3 (Omitting *conic*) — No:** Already refuted by the authors' own 4-element nonconic algebra $K_2$ ([1, Example 2.12]).
  - **Under the nonstandard forward-order first formula together with `(Di)`:** $F = l \circ d$ becomes an order and monoid automorphism commuting with $r$, forcing $r = l$ and hence linearity of every conic odd model—flipping Q1 to **Yes** (while Q2/Q3 remain unchanged).

**Attribution:** The two-periodic integer map base and its order/adjoint structure are due to Galatos–Jipsen (*Algebra Universalis* **68**, 2012, Fig. 1; **69**, 2013, §2 and Example 12); chain linearity for *commutative* conic odd/even involutive FL-algebras is proved in Jenei (*Studia Logica* **110**, 2022, Remark 8.4, with H-split in Thm. 6.3); the 4-element nonconic counterexample is Craig–Morton–Robinson ([1, Example 2.12]). The new contributions here are the noncommutative finite classification without idempotence or distributivity, the width-two pairing obstruction for noncyclic odd conic algebras, the three-tag translation splitting isolating $e$ as totally irreducible, and the exact analysis of the forward-order vs reverse-order dual product dichotomy.

## Contents

- [`proof.md`](proof.md): Self-contained proof covering both textual conventions, the finite endpoint-peeling classification, the width-two incomparability obstruction, the countable split two-periodic model, and transparent prior-work attribution.
- [`verify_craig_conic_dqra.py`](verify_craig_conic_dqra.py): Primary zero-dependency pure Python 3.9 exact verifier (exact odd Sugihara chains up to $S_{19}$, recursive peeling, 4-element nonconic diamond, untruncated split two-periodic integer map arithmetic across `29` inputs / `24,389` ordered triples checking all DqRA axioms and forward-order failure, and `59` single-line physical mathematical mutation tests).
- [`verify_craig_conic_dqra_referee.py`](verify_craig_conic_dqra_referee.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (`53` inputs / `148,877` ordered triples plus `2,500` seeded triples up to coordinate scale $10^{20}$, exhaustive lattice-and-multiplication search on orders `1..5` recovering uniquely $S_1, S_3, S_5$, full odd chain suite through $S_{25}$, 4-element nonconic full tables, forward-order `(Dp)` refutation at $(T_1^+, P_1)$, and `38` single-line physical mathematical mutation tests).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_craig_conic_dqra.py
python -B -S -O verify_craig_conic_dqra.py

python -B -S verify_craig_conic_dqra_referee.py
python -B -S -O verify_craig_conic_dqra_referee.py
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_craig_conic_dqra.py` | `8b8c735333dafd14664c321ad34692518093bc6e7636a2cc91f178e59cfbfb9e` | `42df45837ba78521` | `59/59` |
| `verify_craig_conic_dqra_referee.py` | `cb00ed2742f5de15c763e6a9e6b13e8645573d95ee06877980dd193de3e1336b` | `6e4a6036b5b242ad` | `38/38` |

Total single-line physical mutations killed across both independent verifiers: **`97/97`**.

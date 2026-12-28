# Question 7.8 of Pompili–Smertnig (`arXiv:2601.07520v1`): A Non-Krull Laurent Intersection Ring Over Every Nonfield Krull Domain and Every Field

## Result Summary

This directory contains a complete negative resolution of **Question 7.8** of Matteo Pompili and Daniel Smertnig, *Factoriality and Class Groups of Upper Cluster Algebras and Finite Laurent Intersection Rings: A Computational Approach* (`arXiv:2601.07520v1`): *"Is every LIR over a Krull domain a FLIR?"*

- **Main Theorem (Two-Variable Counterexample Over Every Nonfield Krull Domain):** Let $D$ be any nonfield Krull domain (Noetherian or not) with fraction field $K$, and let $c \in D$ be any nonzero nonunit. Define the unimodular monomial charts
  $$
  u_i = c^{i^2} x^{-2i} y, \qquad
  v_i = c^{i^2 - i} x^{1 - 2i} y, \qquad
  B_i = D[u_i^{\pm 1}, v_i^{\pm 1}] \quad (i \ge 0), \qquad
  A = \bigcap_{i \ge 0} B_i.
  $$
  The transition exponents of $c$ from chart $i$ to chart $j$ are $(j-i)^2$ and $(j-i)(j-i+1)$, both nonnegative for all integers $i, j$, proving mutual regularity (`Definition 3.1(i)–(iii)`) and $A[(u_i v_i)^{-1}] = B_i$. For any height-one prime $\mathfrak{p}$ of $D$ containing $c$, localizing at $D \setminus \mathfrak{p}$ and at $u_i v_i$ yields infinitely many pairwise distinct height-one primes $P_i = A \cap \mathfrak{p} B_i$ of $A$ all containing $c$ (separated by $u_i \in P_j \setminus P_i$ for all $j \neq i$). Hence $A$ fails the finite-character axiom and is not a Krull domain; by Pompili–Smertnig Proposition 3.4, $A$ admits **no finite atlas whatsoever** (not merely no finite subatlas of the displayed family). Two variables are minimal over nonfield Krull bases by Proposition 3.14.
- **Corollary (Three-Variable Counterexample Over Every Field $k$, Arbitrary Characteristic):** Specializing to $D = k[t], c = t$ and concatenating with the two-chart atlas $(t), (t+1)$ for the polynomial line $k[t]$ (Pompili–Smertnig Proposition 3.11 and the paragraph following Proposition 3.14) yields the three-variable $k$-atlas $\{(t, u_i, v_i), (t+1, u_i, v_i) : i \ge 0\}$ for the same non-Krull ring $A$ over every field $k$ (including $\operatorname{char} k = 2$, verified directly via integer-coefficient Bézout identities from $((t+1)-t)^{a+b-1}$).
- **Scope:** Neither the two-variable question over a field nor the existence of a non-Krull *upper cluster algebra* is claimed.

**Attribution:** The LIR/FLIR framework, Krull equivalence (Proposition 3.4), finite-subatlas criterion (Lemma 3.2), iterated chart concatenation (Proposition 3.11), and one-variable classification (Proposition 3.14) are due to Pompili and Smertnig (`arXiv:2601.07520v1`); weighted toric degenerations over polyhedra appear in Foster–Ranganathan (*Bull. LMS* 48 (2016), §4.1). The contribution here is the unimodular parabolic tangent/secant infinite atlas producing a genuine non-Krull LIR in two variables over every nonfield Krull domain and in three variables over every field.

## Contents

- [`proof.md`](proof.md): Self-contained proof of the main theorem (including non-Noetherian Krull base height-one localization, separation of $P_i$, irredundancy via $u_i/c$) and the arbitrary-characteristic three-variable field corollary.
- [`verify_pompili_lir_flir.py`](verify_pompili_lir_flir.py): Primary zero-dependency pure Python 3.9 exact verifier (exact symbolic basis-change identities, full $c$-exponent nonnegativity and separation across finite chart ranges, irredundancy witnesses $u_i/c$, arbitrary-characteristic Bézout lifting, and `31/31` single-line physical mathematical mutation kills via `--mutate`).
- [`verify_blind_referee_pompili_lir_flir.py`](verify_blind_referee_pompili_lir_flir.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (sparse integer-triple Laurent polynomial engine over $\mathbb{Z}, \mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$; `14,850` two-way exponent round trips, `5,445` ordered chart pairs, special-fiber reductions modulo $t$ and $p$, integer specializations $c = p^2$, `245` Bézout pairs across all 5 coefficient regimes, and `34/34` distinct single-line physical mathematical mutation kills across both modes = `68` child refusals).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_pompili_lir_flir.py
python -B -S -O verify_pompili_lir_flir.py
python -B -S verify_pompili_lir_flir.py --mutate
python -B -S -O verify_pompili_lir_flir.py --mutate

python -B -S verify_blind_referee_pompili_lir_flir.py
python -B -S -O verify_blind_referee_pompili_lir_flir.py
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_pompili_lir_flir.py` | `5c46a0ae20c601434e2f81b1d0b9fd7c4183387d8959da3a0a54202f778bc8c1` | `df914d968c342707` (`--mutate`: `37e4c00dabdd20db`) | `31/31` |
| `verify_blind_referee_pompili_lir_flir.py` | `9fc81cd298d9321bed79ad7e4ea5fbb456c5abeb21f9e00c3bc4cf5b7daaa60d` | `7171d3f769b9f055` (built-in `--mutate`) | `34/34` |

Total single-line physical mutations killed across both independent verifiers: **`65/65`**.

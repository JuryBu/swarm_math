# Open Question 5 of Wołoszyn (`arXiv:2505.09836v2`): Exact Kripke Frame Correspondence, Transitive Syntactic Decomposition, Non-Elementarity, and Strong Incompleteness of $\mathsf{Grz}^*$

## Result Summary

This directory contains a complete resolution of **Open Question 5** of Wojciech Aleksander Wołoszyn, *Grzegorczyk Logic Unlocked* (`arXiv:2505.09836v2`, §2), characterizing the Kripke frames of the penultimacy modal logic $L = \mathsf{K} + \Phi$ (where $\Phi$ is $(\Diamond p \land \Diamond \neg p) \to \Diamond(P(p) \lor P(\neg p))$, $P(p) = p \land \Diamond \neg p \land \Box(\neg p \to \Box \neg p)$) in ZFC with full powerset valuations:

- **Valuation-Free Correspondence on Arbitrary (Nontransitive) Frames (Theorem 1):** A frame $(W, R)$ validates $\Phi$ at $x$ if and only if for every pair of distinct $a, b \in S_x = R[x]$ and every choice at each $y \in S_x$ of either a weight-$0$ successor **star** ($\{yz : z \in S_y\}$) or a weight-$1$ **two-step walk** ($yRzRt$, where $z, t$ need not lie in $S_x$ and $t = y$ is permitted), the resulting undirected signed multigraph with edge $ab$ of weight $1$ contains a finite closed walk of odd weight (equivalently, contracting weight-$0$ components always produces an odd cycle, loops included).
- **Transitive Frame Characterization & Pure Syntactic Decomposition (Theorems 2 & 3):** On transitive frames, $\Phi$ holds if and only if (1) the loop-deleted relation $D = R \setminus \Delta$ is conversely well-founded (no nontrivial clusters and no infinite strictly ascending chains) and (2) each successor cone $S_x$ is path-connected under its induced arrows. Syntactically, a purely Hilbert-style derivation over $\mathsf{K4}$ proves the exact normal-logic identity
  $$
  \mathsf{K4} + \Phi = \mathsf{Go} + G_1,
  $$
  where $\mathsf{Go}$ is classical weak Grzegorczyk logic and $G_1$ is Shehtman's local connectedness axiom (Goldblatt–Hodkinson §12, equation `(12.4)`), which is formula-for-formula equivalent in $\mathsf{K}$ to $C(p) \to \Diamond((p\land\Diamond\neg p)\lor(\neg p\land\Diamond p))$.
- **Two Independent Non-Elementarity Proofs (Corollaries 4 & 5):** The frame class of $L$ is not first-order definable—neither via unbounded ascending chains nor even relative to transitive antisymmetric frames with strict height $\le 2$ (three-level directed path fences whose root successor cones break connectivity under compactness).
- **Strong Kripke Incompleteness & Non-Canonicity (Theorem 6):** Local satisfiability over $\operatorname{Fr}(\mathsf{K}+\Phi)$ is noncompact via an explicit modal distance-propagation family over finite path fences; thus neither $\mathsf{K}+\Phi$ nor $\mathsf{K4}+\Phi$ is strongly Kripke complete or canonical (leaving ordinary empty-premise Kripke completeness and FMP explicitly open).

**Attribution:** The penultimacy axiom $\Phi$, $\mathsf{S4}+\Phi = \mathsf{Grz}$, and Open Question 5 are Wołoszyn (`2505.09836v2`). Signed-graph balance is Harary (*Michigan Math. J.* **2**, 1953); weak Grzegorczyk logic $\mathsf{Go}$ and its reflexivization/infinite-depth properties are Litak (2006, Lemma 2.1, Thms. 2.2, 2.3, 2.9) and Goré–Ramanayake (*Studia Logica* 2012); the local connectedness axiom $G_1$ is Shehtman / Lucero-Bryan / Goldblatt–Hodkinson (*Studia Logica* **106**, 2018, §12 eq. `(12.4)` and §13); pure-ZF correspondence for classical $\mathsf{Grz}$ is Jeřábek (*MLQ* **50**, 2004). The new contributions here are the valuation-free signed-graph correspondence for arbitrary nontransitive frames, the full syntactic decomposition $\mathsf{K4}+\Phi = \mathsf{Go}+G_1$, the bounded-strict-height non-elementarity proof, and the noncompactness / strong incompleteness proof over unaugmented $\mathsf{K}$.

## Contents

- [`proof.md`](proof.md): Self-contained proof including the signed-graph balance correspondence with explicit ZFC choice markers, transitive characterization, purely syntactic Hilbert proof of $\mathsf{K4}+\Phi = \mathsf{Go}+G_1$ with explicit $\mathsf{K}$-equivalence to Goldblatt–Hodkinson §12 `(12.4)`, both non-elementarity proofs, and the strong incompleteness / non-canonicity theorem.
- [`verify_woloszyn_grz_star.py`](verify_woloszyn_grz_star.py): Primary zero-dependency pure Python 3.9 exact verifier (exhaustive all `66,066` labeled relations on `1..4` vertices—including all `65,536` 4-vertex graphs—comparing exact bit-parallel valuations against the signed-graph criterion and transitive structural check, optional `--five` full `291,968`-orbit / `33,554,432` 5-vertex check, separation examples, finite fences, and `36` single-line physical mathematical mutation tests).
- [`verify_woloszyn_grz_star_referee.py`](verify_woloszyn_grz_star_referee.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (exhaustive all `66,066` labeled relations / `263,714` pointed frames / `4,206,724` `(relation, root, valuation)` combinations on `1..4` vertices, exact Burnside 5-vertex orbit count `291,968`, 3-vertex out-of-cone two-step escape test, Hilbert bridge checks, fences up to length `20`, and `35` single-line physical mathematical mutation tests).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_woloszyn_grz_star.py
python -B -S -O verify_woloszyn_grz_star.py

python -B -S verify_woloszyn_grz_star_referee.py
python -B -S -O verify_woloszyn_grz_star_referee.py
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_woloszyn_grz_star.py` | `0a05117c69a950d63f56f447dc93af836d1cf2784c990619e95bd1ca6b20bb79` | `d65ceb783b9d8abb` | `36/36` |
| `verify_woloszyn_grz_star_referee.py` | `c9b4745a90d6f3cce1e8e42d2919982a44e526299485179540038dd4c5de8b38` | `68889f7cf393bd5b` | `35/35` |

Total single-line physical mutations killed across both independent verifiers: **`71/71`**.

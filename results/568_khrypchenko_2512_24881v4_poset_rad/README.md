# Problem 6.1 of Khrypchenko (`arXiv:2512.24881v4` / *JoNAS* 1(1), Paper 2): Exact Active-Component Criterion and Path-Support Classification for Proper Totally Compatible Structures on Incidence Radicals

## Result Summary

This directory contains a complete resolution of **Problem 6.1** of Mykola Khrypchenko, *Totally compatible structures on the radical of an incidence algebra*, Journal of Non-Associative Structures **1** (2026), no. 1, paper 2 (`DOI:10.46298/jonas.17219`, `arXiv:2512.24881v4`):

- **Exact All-Field Characterization & Obstruction Dimension (Theorem 1):** For a finite poset $X$ and any field $K$, let $G_2$ and $G_3$ be the graphs on the maximal chains of $X$ joining distinct chains sharing at least $2$ or $3$ points, respectively. Call a component *active* if it contains a chain of at least $4$ points, let $E$ and $P$ be the sets of active components of $G_3$ and $G_2$, and let $\pi : E \to P$ be the surjective containment map. Every totally compatible associative structure on $J = J(I(X, K))$ is proper **if and only if $\pi$ is injective**. More precisely, even when the set $\mathcal{A}$ of associative annihilator-valued bilinear laws is genuinely nonlinear (non-additive, witnessed explicitly on two disjoint covering edges by $u * u = v$ and $v \star v = u$), there are bijective coordinates
  $$
  \mathrm{TC} \cong \mathcal{A} \times K^E, \qquad \mathrm{Proper} \cong \mathcal{A} \times \pi^* K^P,
  $$
  giving exact scalar obstruction dimension $g = |E| - |P|$ and exact finite-field proper proportion $q^{-(|E| - |P|)}$ over $\mathbb{F}_q$. The criterion is computable in $O(n^4 \alpha(n^3))$ time via local $3$- and $4$-chain union-find without enumerating maximal chains.
- **Non-Heredity & Constructive Path-Support Classification (Theorem 4 & Proposition 5):** The good class is **not** closed under induced subposets (adjoining a greatest element to the bad $6$-point poset $Y$ repairs it into a good $7$-point poset), precluding any forbidden-subposet list (even infinite). Nevertheless, the exact collection of all induced-minimal bad vertex subsets in an arbitrary host $X$ is given uniformly by the path-support antichain formula $\min_\subseteq \bigcup_{\{A, B\}} \{S \in \mathcal{L}_2(A, B) : \forall T \in \mathcal{L}_3(A, B),\ T \not\subseteq S\}$ built purely from $3$- and $4$-point chains. Moreover, an explicit alternating fence-with-bottom construction supplies connected induced-minimal failures of height $4$ for **every cardinality $n \ge 6$** (with $3$ types at $n = 6$ and $4$ types at $n = 7$ across all $2,451$ unlabeled posets of order $\le 7$).

**Attribution:** The structural classifications of proper and general totally compatible structures (`Corollary 4.8`, `Theorem 5.12`), the sufficient condition (`Corollary 5.13`), the length-$\le 2$ case (`Proposition 5.19`), and the associativity and mutual-annihilation properties of triple-class multiplications (`Lemmas 5.3--5.5`) are due to Khrypchenko (`arXiv:2512.24881v4`); the errata to Examples 5.15–5.16 and Remark 4.9 / Lemma 2.1 are previously documented in the Lean formalization of §§1–5 (`google-deepmind/formal-papers-2025`, which explicitly leaves §6 open). The contribution here is the active-class linear functional separation (`Lemma 2`), the exact all-field iff criterion and $\mathcal{A} \times K^E$ coordinate split (`Theorem 1`), the path-support antichain classification (`Theorem 4`), and the infinite family of connected induced-minimal failures (`Proposition 5`).

## Contents

- [`proof.md`](proof.md): Self-contained proofs of Theorem 1, Lemma 2, Lemma 3, the non-additivity witness for $\mathcal{A}$, Theorem 4, and Proposition 5.
- [`verify_khrypchenko_poset_rad.py`](verify_khrypchenko_poset_rad.py): Primary zero-dependency pure Python 3.9 exact verifier (exhaustive audit of all `2,451` unlabeled posets of order $n \le 7$ confirming `3` failures at $n=6$ and `55` failures with `4` induced-minimal at $n=7$, direct matrix-unit equations, path-support antichain cross-checks, Proposition 5 infinite family, and `25/25` single-line physical mathematical mutation kills via `--mutate`).
- [`verify_blind_referee_khrypchenko_poset_rad.py`](verify_blind_referee_khrypchenko_poset_rad.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (direct raw matrix-unit linear and quadratic associativity solver over $\mathbb{F}_2$ and $\mathbb{F}_3$ on $Y_6$, $Y_6 + \top$, $Y_5$, two disjoint edges — exhaustive `28/256` over $\mathbb{F}_2$ and `121/6561` over $\mathbb{F}_3$ — and $Y_6 \sqcup e$ with simultaneous nonlinearity and $1/q$ proper proportion; exact canonical-labeling enumeration of all `2,451` posets for $n \le 7$; Proposition 5 verified on all induced subsets for $n = 6..14$; and `31/31` single-line physical mathematical mutation kills across both modes via `--mutate`).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_khrypchenko_poset_rad.py
python -B -S -O verify_khrypchenko_poset_rad.py
python -B -S verify_khrypchenko_poset_rad.py --mutate
python -B -S -O verify_khrypchenko_poset_rad.py --mutate

python -B -S verify_blind_referee_khrypchenko_poset_rad.py
python -B -S -O verify_blind_referee_khrypchenko_poset_rad.py
python -B -S verify_blind_referee_khrypchenko_poset_rad.py --mutate
python -B -S -O verify_blind_referee_khrypchenko_poset_rad.py --mutate
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_khrypchenko_poset_rad.py` | `6eb3af1280a6ae803c281484f49143fafb0f7daea9bcd151da99d1e3e8c14520` | `05e4c814fb6d17ab` (`--mutate`: `3df6d16c99693505`) | `25/25` |
| `verify_blind_referee_khrypchenko_poset_rad.py` | `91336485ea271dd1e3d75c1702203f597f84900fc64ed0a2bebd147a60efba1d` | `546c90fe93f4ebdb` (`--mutate`: `cf608323b3a8ac6f`) | `31/31` |

Total single-line physical mutations killed across both independent verifiers: **`56/56`**.

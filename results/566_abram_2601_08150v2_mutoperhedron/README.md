# Problem 9.18 of Abram–Bastidas–Dequêne–Morales–Park–Thomas (`arXiv:2601.08150v2`): Explicit Subset-Sum Realization of Every Mutoperhedron

## Result Summary

This directory contains a complete all-dimensional explicit solution of **Problem 9.18** of Antoine Abram, Jose Bastidas, Benjamin Dequêne, Alejandro H. Morales, Gihyeon Park, and Hugh Thomas, *Flows on graphs with cycles, locally gentle algebras, and the Mutoperhedron* (`arXiv:2601.08150v2`):

- **Closed-Form Support Function & Explicit Subset-Sum Realization (Theorem):** For every $c \ge 1$ and $n = c + 1$, define on $H = \{x \in \mathbb{R}^n : \sum_{i=1}^n x_i = 0\}$ the polytope
  $$
  P_c = \{x \in H : x(A) \le h(1_A) \quad (\varnothing \ne A \subsetneq [n])\},
  $$
  where for a binary word $a = (a_1, \dots, a_n) \in \{0, 1\}^n$ with transition indicators $t_i(a) = |a_i - a_{i+1}|$ ($1 \le i \le c$),
  $$
  h(a) = \sum_{i=1}^c t_i(a) - \sum_{1 \le i < j \le c} 4^{i-j} t_i(a) t_j(a).
  $$
  Retaining only the $n$ upper-lane blue flows modulo $\mathbb{R}\mathbf{1}$ gives an explicit linear and integral-lattice isomorphism between the reduced flow space of $H_{c,2}$ and $D = \mathbb{R}^n / \mathbb{R}\mathbf{1} = H^*$, sending each good nonexceptional route to its original upper-lane subset normal $[1_A]$.
- **Geometric Tail-Exchange Strict Height Drop (Exchange Lemma):** Every incompatibility witness (immediate opposite switch or separated entry/exit parity flip) admits a suffix-swap exchange $a + b = a' + b'$ strictly lowering the support sum $h(a) + h(b) > h(a') + h(b')$ (by at least $5/9$ in the immediate case and strictly positive in the separated case via geometric tails bounded by $1/3$).
- **Exact Normal Fan, Irredundancy, Symmetry, and Lattice Integrality:** Since distinct proper subsets give distinct primitive rays $[1_A]$ in $\mathbb{Z}^n / \mathbb{Z}\mathbf{1}$, every vertex has a maximal pairwise compatible active set of cardinality $c$, every maximal cone of the reduced cyclic DKK fan appears, every inequality supports a distinct facet, $P_c$ is simple and centrally symmetric, and $4^{c-1} P_c$ is an integral lattice polytope in $H \cap \mathbb{Z}^n$.

**Attribution:** The graph $H_{c,2}$, route incompatibility, unimodular prequotient cyclic DKK triangulation (`Theorems 6.21, 6.23`), reduced flow fan (`Section 7.1, Proposition 7.1`), abstract polytopality via projected brick-module Harder–Narasimhan polytopes (`Theorem 7.8`), signed-arc compatibility (`Definitions 9.6, 9.10; Lemma 9.12`), and the $c = 3$ numerical example (`Example 9.17`) are due to Abram–Bastidas–Dequêne–Morales–Park–Thomas (`arXiv:2601.08150v2`). Abstract polytopality is not claimed as new; the contribution here is the explicit upper-lane quotient lattice isomorphism and the all-dimensional closed-form support formula $h(a)$ realizing the exact outer normal fan with original upper-lane labels and lattice integrality.

## Contents

- [`proof.md`](proof.md): Self-contained proof of the upper-lane quotient lattice isomorphism, incompatibility word characterization, geometric tail-exchange strict drop lemma, exact normal fan equality, primitive ray distinctness, irredundancy, and $4^{c-1} P_c$ integrality.
- [`verify_abram_mutoperhedron.py`](verify_abram_mutoperhedron.py): Primary zero-dependency pure Python 3.9 exact verifier (exact flow-lattice isomorphism, word/graph/signed-arc incompatibility equivalence, exhaustive pair-exchange drops up to $c = 6$, full $c = 4$ enumeration of all $\binom{30}{4} = 27,405$ 4-tuples recovering the exact `120` integral vertices of $64 P_4$ and unimodular maximal cones, and `32/32` single-line physical mathematical mutation kills via `--mutate`).
- [`verify_blind_referee_abram_mutoperhedron.py`](verify_blind_referee_abram_mutoperhedron.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (exact integer signed flow balance minors for $c = 1..5$, three-way arc/word/walk incompatibility equivalence across all `10,794` unordered word pairs for $c = 1..6$, full vertex/facet/Hasse face lattice verification for $c = 1..4$ with $f_4 = (120, 240, 150, 30, 1)$ and `152` unimodular maximal cones `2+6+24+120`, exact point-by-point reproduction of `Example 9.17`'s `24` vertices, and `39/39` single-line physical mathematical mutation kills via `--mutate`).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_abram_mutoperhedron.py
python -B -S -O verify_abram_mutoperhedron.py
python -B -S verify_abram_mutoperhedron.py --mutate
python -B -S -O verify_abram_mutoperhedron.py --mutate

python -B -S verify_blind_referee_abram_mutoperhedron.py
python -B -S -O verify_blind_referee_abram_mutoperhedron.py
python -B -S verify_blind_referee_abram_mutoperhedron.py --mutate
python -B -S -O verify_blind_referee_abram_mutoperhedron.py --mutate
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_abram_mutoperhedron.py` | `6769cb2bd97cc2c153a33e1925aa9b49f434587ffd9ee6763c7275ecfae9f89e` | `ed071c680ef23676` (`--mutate`: `eef90f8aec965408`) | `32/32` |
| `verify_blind_referee_abram_mutoperhedron.py` | `a78d17fc30f9ce4e25ad67f138dc89ba5c4fdcb84c23bc0f3c1b6b36dd9b8544` | `64964669e32225f7` (`--mutate`: `2d74fa38822eec67`) | `39/39` |

Total single-line physical mutations killed across both independent verifiers: **`71/71`**.

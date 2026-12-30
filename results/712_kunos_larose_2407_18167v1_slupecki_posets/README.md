# Kunos–Larose–Pazmiño Pullas Question (7): A Minimum Height-One Non-Słupecki Idempotent-Trivial Poset

## Problem Statement

Ádám Kunos, Benoît Larose, and David Emmanuel Pazmiño Pullas (*Algebra Universalis* **86**(4) (2025), article 26, DOI `10.1007/s00012-025-00900-z`, `arXiv:2407.18167v1`, Section 6, Question (7)) asked whether every finite connected height-one poset with no element having a unique upper or lower cover (equivalently, every finite idempotent-trivial height-one poset) is Słupecki (that is, every surjective polymorphism of arity at least two is essentially unary).

## Main Results

- **Negative resolution and four-row explicit construction (`manuscript.md`, Section 1)**: For any incomplete bipartite height-one poset with disjoint levels $A,B$ of size at least two, a missing comparison $(s,t) \in A \times B$, and universal vertices $u \in A$, $v \in B$ ($u < b$ for all $b \in B$ and $a < v$ for all $a \in A$), an explicit four-row binary operation $f: P^2 \to P$ is isotone, surjective, and depends on both arguments. Whenever the comparability graph has minimum degree at least two (in particular for $K_{m,n} \setminus e$ with $m,n \ge 3$), $P$ is also idempotent trivial, hence not even binary Słupecki.
- **Self-contained section lemma (`manuscript.md`, Section 2)**: Using cubical multilinear extension to the one-dimensional comparability complex $G$ and cyclic centralizers in free groups via Cayley-tree translation axes, any isotone $h: P^k \to P$ on a connected height-one poset of minimum degree at least two admitting an isotone right inverse $e: P \to P^k$ ($he = 1$) factors as an automorphism after a coordinate projection. This recovers both idempotent triviality and the Słupecki property of complete bipartite orders $K_{m,n}$ ($m,n \ge 2$).
- **Sharpness and classification at minimum order six (`manuscript.md`, Section 3)**: Six is the minimum cardinality of a counterexample. Up to isomorphism and duality, there are exactly two six-element counterexamples, $K_{3,3} \setminus e$ (8 strict comparisons) and $K_{3,3} - 2K_2$ (7 strict comparisons), complementing the three positive six-element classes ($K_{2,4}$, $K_{3,3}$, and the six-crown $C_6$).

## Files

- `manuscript.md` — Complete self-contained mathematical proof (revised to address all referee remarks).
- `verify_slupecki.py` — Primary offline pure-standard-library finite certificate verifier covering the six-element witness table, arity-2 and arity-3 idempotent projection exhaustion, labelled census for $n \in \{4,5,6\}$, and `--mutate` physical single-cell mutation self-test (`36/36` kills).
- `independent_verify_slupecki.py` — Independent zero-shared-code exact verifier checking both minimal six-element counterexamples ($K_{3,3} \setminus e$ and $K_{3,3} - 2K_2$), the four-element leaf boundary remark ($K_{2,2} \setminus e$), arity-3 projection extension, twelve finite family instances ($K_{m,n} \setminus e$ and $K_{m,n} - 2K_2$ for $3 \le m,n \le 5$), independent binary idempotency and positive Słupecki exhaustion ($K_{2,2}$, $K_{2,3}$, $C_6$), exact isomorphism-plus-duality classification for $n \in \{4,5,6\}$, and `--mutate` physical single-line mutation self-test (`24/24` kills).

## Reproducibility

```sh
python -B -S verify_slupecki.py
python -B -S -O verify_slupecki.py
python -B -S verify_slupecki.py --mutate
python -B -S -O verify_slupecki.py --mutate
python -B -S independent_verify_slupecki.py
python -B -S -O independent_verify_slupecki.py
python -B -S independent_verify_slupecki.py --mutate
python -B -S -O independent_verify_slupecki.py --mutate
```

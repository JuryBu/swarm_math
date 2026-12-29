# Strongly T-Chordal Matroids Need Not Be Supersolvable (9-Point Minimal Rank-3 Counterexample)

## Problem Source
- **Paper**: A. LaClair, M. Mastroeni, J. McCullough, and I. Peeva, *Koszul graded Möbius algebras and strongly chordal graphs*, *Selecta Mathematica (N.S.)* **31**, article 29 (2025), DOI: `10.1007/s00029-025-01029-6`, `arXiv:2412.18499v1`.
- **Target**: **Open Problem 5.5** — asking whether every strongly T-chordal matroid is necessarily supersolvable.

## Main Result (Negative Resolution)
We give an explicit, simple, rank-$3$, $9$-point matroid $M$ representable over $\mathbb{F}_4 = \mathbb{F}_2[a]/(a^2+a+1)$ (containing the Fano plane as a $7$-point restriction) that is **strongly T-chordal** yet **not supersolvable**:
1. **Explicit construction**: The $9$ vectors $(1,0,0), (0,1,0), (0,0,1), (1,0,1), (0,1,1), (0,1,a), (1,1,0), (a,1,0), (1,1,1) \in \mathbb{F}_4^3$ yield $14$ lines ($2$ four-point, $6$ three-point, $6$ two-point), $14$ three-circuits, and $48$ four-circuits.
2. **One-triangle strong elimination certificate**: Under $0 \succ 1 \succ \cdots \succ 8$, the clean-pair graph has a unique triangle $012$; every four-circuit deleting a non-minimum element avoids $012$ and therefore admits a MAT-triple witness (all $144$ required deletions pass).
3. **No modular line**: Every one of the $14$ lines admits a disjoint mate line, so $M$ has no modular coatom and is not supersolvable, even though its characteristic polynomial splits as $(t-1)(t-4)^2$.
4. **Minimality and arbitrary rank $r \ge 3$**: Every simple matroid of rank $\le 2$ is supersolvable, an exhaustive search over all simple rank-$3$ strongly ordered systems on $\le 8$ points confirms $9$ points is minimal in rank $3$, and adjoining coloops extends the counterexample to every rank $r \ge 3$.

## Contents & Independent Verification
- `manuscript.md`: Complete, self-contained proof.
- `verify_strongly_t_chordal_matroid.py`: Primary offline pure Python 3.9+ standard-library verifier (exact $\mathbb{F}_4$ determinants, matroid axioms, all $144$ MAT-circuit deletions, modular-line obstruction, rank-$4$ coloop extension, exhaustive $\le 8$-point rank-$3$ minimality, and $28/28$ single-line mathematical mutations via `--mutate`).
- `independent_verify_strongly_t_chordal_matroid.py`: Zero-shared-code independent verifier written from scratch directly from the manuscript and original definitions (exact $\mathbb{F}_4$ reconstruction, $3{,}589$ augmentation pairs, Fano and affine-plane controls, independent ordered-prefix $\le 8$-point enumeration, and $25/25$ single-line physical mutations via `--mutate`).

```bash
python -B -S verify_strongly_t_chordal_matroid.py
python -B -S -O verify_strongly_t_chordal_matroid.py
python -B -S verify_strongly_t_chordal_matroid.py --mutate
python -B -S independent_verify_strongly_t_chordal_matroid.py
python -B -S -O independent_verify_strongly_t_chordal_matroid.py
python -B -S independent_verify_strongly_t_chordal_matroid.py --mutate
```

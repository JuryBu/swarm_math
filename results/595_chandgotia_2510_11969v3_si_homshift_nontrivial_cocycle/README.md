# Negative Resolution of Question 7.8 of Chandgotia–Gangloff–Hellouin de Menibus–Oprocha (`arXiv:2510.11969v3`)

## Problem Statement

In *On the cohomology of homshifts* (Trans. Amer. Math. Soc., `arXiv:2510.11969v3`, doi:`10.1090/tran/9934`), Nishant Chandgotia, Silvère Gangloff, Benjamin Hellouin de Menibus, and Piotr Oprocha ask in **Question 7.8** whether every strongly irreducible homshift $X_G^d$ ($d \ge 2$) is cohomologically trivial (equivalently, whether every continuous cocycle taking values in a finite group is cohomologous to a homomorphism).

## Main Result

We resolve **Question 7.8 in the negative** for every lattice dimension $d \ge 2$:

1. **Strongly irreducible homshift with nontrivial $\mathbb{Z}/2\mathbb{Z}$ cocycle (Theorem, §1–§3)**:
   For any $d \ge 2$, choose $k \ge 2$ with $2k > D_d = |\{v \in \mathbb{Z}^d : 1 \le \|v\|_1 \le 5\}|$ (for $d=2$, $D_2 = 60$ and $k = 31$), let $H$ be the Chebyshev-adjacency graph on the integral cubical shell $S = \{a \in \{-3,\dots,3\}^k : \|a\|_\infty = 3\}$, and let $G = H / \{\pm 1\}$ be its antipodal quotient.
   - Using one signed saturated coordinate label per lattice site plus integer 1-Lipschitz McShane extension, $X_H^d$ is strongly irreducible with $d_1$-gap $16$ for **arbitrary finite supports** (not merely rectangular block gluing).
   - Every edge and every closed 4-step walk in $G$ lifts uniquely and closes upstairs, so every global configuration in $X_G^d$ lifts to $X_H^d$, passing strong irreducibility with gap $16$ downstairs.
   - The explicit 12-step antipodal path $(3,0)\to(3,3)\to(-3,3)\to(-3,0)$ defines a periodic configuration of period $12e_1$ carrying nontrivial $\mathbb{Z}/2\mathbb{Z}$ monodromy, proving the continuous $\mathbb{Z}/2\mathbb{Z}$-cocycle is not cohomologous to any group homomorphism.
   - A categorical product variant $G \times K_{2d+1}$ removes all graph loops while preserving connectedness, strong irreducibility with gap $16$, and cocycle nontriviality.
2. **Upstairs FEP, two-dimensional box-extension separation, and cyclic $2$-group family (§4)**:
   - $X_H^d$ satisfies a uniform local extension criterion (the nearest-neighbour finite extension property, FEP) with radius $10$, yielding two-dimensional box extension for $X_H^2$ ($r=10$) and hence $\mathcal{E}_H^\square = 1$ and $\mathcal{E}_G^\square \cong \mathbb{Z}/2\mathbb{Z}$. Thus strong irreducibility does not imply box extension in dimension two.
   - Extending the construction to signed coordinate rotations on shells of radius $L = 3\cdot 2^t$ realizes every cyclic $2$-group $\mathbb{Z}/2^{t+1}\mathbb{Z}$ as the even square group of a strongly irreducible planar homshift.

## Files in This Directory

- `manuscript.md`: Complete, self-contained publication-grade mathematical manuscript (incorporating all independent zero-code blind audit refinements).
- `verify_si_homshift_nontrivial_cocycle.py`: Pure Python 3.9 standard-library offline exact verifier (33/33 single-line mathematical mutants killed; byte-identical under `-B -S` and `-B -S -O`).
- `verify_blind_audit_si_homshift.py`: Independent zero-shared-code blind-audit offline exact verifier written from scratch solely from `manuscript.md` (34/34 single-line mathematical mutants killed; byte-identical under `-B -S` and `-B -S -O`; 67/67 combined physical mutants killed).

## Independent Reproduction

```bash
python -B -S verify_si_homshift_nontrivial_cocycle.py
python -B -S verify_si_homshift_nontrivial_cocycle.py --mutate
python -B -S verify_blind_audit_si_homshift.py
python -B -S verify_blind_audit_si_homshift.py --mutate
```

# Balasubramanya–Fournier-Facio–Zaremsky Question 11.1: Failure of Meets in $\mathrm{Conf}_\rho(G)$ via Binary Product Delays

## Problem Statement

Sahana Balasubramanya, Francesco Fournier-Facio, and Matthew C. B. Zaremsky (*Hyperbolic actions of Thompson's group $F$ and generalizations*, *Algebraic Combinatorics* **9**(4) (2026), pp. 901–952, DOI `10.5802/alco.506`, `arXiv:2406.12982v2`, **Question 11.1**) showed that for a general semidirect product $G = H \rtimes \mathbb{Z}^n$ and character $\rho : \mathbb{Z}^n \to \mathbb{R}$, the poset $\mathrm{Conf}^*_\rho(G)$ of strict $\rho$-confining subsets and its cone $\mathrm{Conf}_\rho(G) = \mathrm{Conf}^*_\rho(G) \cup \{[H]\}$ are join semilattices (with joins given by intersections), and observed that while $\mathrm{Conf}^*_{\chi_0}(F_n)$ fails to be a meet semilattice due to uncountably many minimal elements, adjoining the bottom class $[H]$ supplies meets for those minimal elements. **Question 11.1** asks whether $\mathrm{Conf}_\rho(G)$ is a meet semilattice in general, and therefore a lattice.

## Main Results

- **Complete negative resolution across all ranks $n \ge 1$ and all nonzero characters $\rho$ (`manuscript.md`)**: For every $n \ge 1$, the finitely generated solvable (derived length $\le 4$) iterated restricted wreath product
  \[
  G = (D_\infty \wr \mathbb{Z}) \wr \mathbb{Z}^n = H \rtimes \mathbb{Z}^n,
  \qquad D_\infty = \langle u, v \mid u^2 = v^2 = 1 \rangle,
  \]
  admits for **every** nonzero character $\rho : \mathbb{Z}^n \to \mathbb{R}$ (discrete or dense) two strict $\rho$-confining **subgroups** $Q_u, Q_v \le H$ that have **no greatest common lower bound (meet) in the full poset $\mathrm{Conf}_\rho(G)$** (including $[H]$).
- **General delay stabilization criterion**: For any pair $P, Q$ in any $G = H \rtimes \mathbb{Z}^n$, the sequence of fixed-delay product closures $D_k = \bigcup_{i \ge 0} D_k^i$ ($D_k^{i+1} = D_k^i \cup T^k(D_k^i D_k^i)$) is cofinal among **all** common lower bounds; hence $[P] \wedge [Q]$ exists iff $[D_k]$ is eventually constant.
- **Quantifier diagonalization**: Fixing any candidate confining lower bound $M$ with absorption shift $s$ and product delay $d$, setting $k = d + 1$ yields an explicit confining lower bound $S_k$ permitting word lengths $\le 2^{\lfloor(j+h(x))/k\rfloor}$ at active negative outer sites. For every comparison shift $l \ge 0$, balanced binary multiplication inside $M$ produces an alternating word of exact length $2^t$ ($t = s + l + 1$) at outer height $-1$ with excess $kt - 1$, so $\lfloor (kt - 1)/k \rfloor = t - 1$ and $S_k$ caps word length at $2^{t-1} < 2^t$, proving $[S_k] \not\le [M]$.

## Verification

Two independent zero-shared-code Python 3.9+ standard-library verifiers check the infinite dihedral metric, dense/kernel height comparisons, full sparse wreath-product group multiplication and right conjugation, confining axioms, explicit S_k strict-chain monotonicity, diagonalization witnesses, and physical single-line mutant rejection:

```bash
python -B -S verify_confining_meet.py
python -B -S -O verify_confining_meet.py
python -B -S verify_confining_meet.py --mutate
python -B -S independent_verify_confining_meet.py
python -B -S -O independent_verify_confining_meet.py
python -B -S independent_verify_confining_meet.py --mutate
```

## Files

- `manuscript.md`: Complete, self-contained proof resolving Question 11.1 negatively for all $n \ge 1$ and all nonzero characters $\rho$, with explicit attribution of Balasubramanya (2020) Thm. 1.4 / BFZ Citation 6.7 and Examples 6.6 & 6.9.
- `verify_confining_meet.py`: Primary verifier checking dihedral spheres $0..24$, 98,784 dense-height membership tests, 131,594 binary product/shift absorption tests, 378 diagonalization witnesses, and 29/29 physical mutants killed.
- `independent_verify_confining_meet.py`: Independent zero-shared-code verifier implementing sparse inner wreath product and outer base group $H$ multiplication/inversion with explicit right shift $\sigma_z$ on $\mathbb{Z}^3$ samples, exact `math.isqrt` floors for irrational height $m + n\sqrt{2}$ with nontrivial kernel in rank 3 and tiny positive shifts ($169\sqrt{2}-239$, $577-408\sqrt{2}$), finite-word dihedral normal-form arithmetic, strict-chain and balanced-tree diagonal witnesses, and 24/24 physical mutants killed.
- `Dir724Lean4.tar.gz`: Self-contained Lean 4.34.1 + Mathlib4 (`d13f23b723b8a846827a245b89c10fc7d3f11612`) formalization archive (`Dir724Core` + `Challenge`, 33 exported theorems covering universal rank `n >= 1`, nonzero real characters, finite generation, and derived length `<= 4`; verified by native Windows `lake --wfail build` and `lake env leanchecker -v` with zero `sorry` and standard axioms only).

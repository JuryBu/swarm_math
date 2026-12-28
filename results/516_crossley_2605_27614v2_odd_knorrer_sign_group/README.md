# Disproof of Crossley's Diagonal-Quadratic Sign-Group Equivalence Conjecture (Conjecture 4.11)

## Target Problem

- **Source**: C. Crossley, *Odd Knorrer periodicity as a double cover*, [arXiv:2605.27614v2](https://arxiv.org/abs/2605.27614v2), Section 4.3, **Conjecture 4.11** (`main.tex`, lines 1501--1508, PDF p. 20; with Proposition 4.8 and Remarks 4.9--4.10 at lines 1453--1499):
  > For the universal diagonal quadratic potential $W = \sum_{i=1}^n a_i x_i^2$ on $\mathbb{A}^{2n} = \operatorname{Spec} \mathbb{C}[a_1,\dots,a_n,x_1,\dots,x_n]$ (with $|x_i|=1$, $|a_i|=0$), is the integrally graded equivariant matrix-factorization category $\mathcal{M}_G$ (where $G$ is the full sign group in odd dimension and the even-sign subgroup in even dimension) equivalent to $\mathcal{M}_H$ (where $H = \langle -1 \rangle$ is simultaneous negation)?

## Result Summary

Over $k = \mathbb{C}$, we completely classify all dimensions $n \ge 1$ and **disprove Conjecture 4.11 for every $n \ge 3$**, even as unenhanced abstract triangulated categories (`proof.md`):

- **Exact Classification Theorem (Sections 1--3)**: For $n \ge 1$, the following are equivalent: (i) $n \le 2$; (ii) $\mathcal{M}_G \simeq \mathcal{M}_H$ as enhanced categories; (iii) their triangulated homotopy categories are equivalent. For $n \le 2$, $G = H$ literally. For every $n \ge 3$, $\mathcal{M}_G$ and $\mathcal{M}_H$ are not even abstractly triangulated equivalent (no parameter-linearity or dg-enhancement hypothesis is needed).
- **Global Two-Idempotent Clifford Model (Section 2)**: Over the total parameter space $R = k[a_1,\dots,a_n]$, we prove an $R$-linear equivalence $\mathcal{M}_H \simeq \operatorname{Perf}(A)$, where $A = C \rtimes \langle h \rangle$ is the crossed product of the full Clifford algebra $C = \mathrm{Cl}_R(W)$ with parity ($h^2=1, h e_i = -e_i h$). Using the Koszul stabilization $Q = P \otimes \bigwedge V$ with $D = \sum x_i(l_i + a_i t_i)$, parameter differentiation $\partial_{a_i}$ on the total family gives null-homotopies for $x_i^2$, proving $T = Q \oplus (Q \otimes \mathrm{sgn})$ generates uniformly over all of $\operatorname{Spec} R$ (including the total degeneration $a = 0$), and the closed charge-zero $H$-equivariant block matrices yield formality with model $A$. Both $A$ and $L = k[y_1,\dots,y_n]\rtimes G$ ($\mathcal{M}_G \simeq \operatorname{Perf}(L)$ by Crossley Prop. 4.8) are iterated automorphism-type Ore extensions of finite global dimension $\le n$.
- **Unenhanced $K_0$-Rank Obstruction (Section 3)**: Applying Quillen's homotopy invariance for regular noetherian rings to the auxiliary nonnegative polynomial gradings on $A$ and $L$ yields
  $$K_0(\mathcal{M}_H) \cong \mathbb{Z}^2, \qquad K_0(\mathcal{M}_G) \cong \mathbb{Z}^{|G|}, \qquad |G| = 2^{2\lfloor(n-1)/2\rfloor+1}$$
  (e.g. $8$ vs. $2$ at $n=3,4$; $32$ vs. $2$ at $n=5,6$), ruling out any abstract triangulated equivalence for all $n \ge 3$.
- **Generic Brauer Obstruction & Degenerate Strata (Sections 4--5)**: Both natural enhancements share the same center $HH^0$ ($R$ for odd $n$, $R[u]/(u^2 - \prod a_i)$ for even $n$) and center fraction field $F$. Over $F$, the covering-stack algebra $L_F = \operatorname{End}_F(E)$ is split (index $1$), whereas $A_F \cong M_2(D)$ for the division algebra $D = C_0 \otimes_R K$ of index $d = 2^{\lfloor(n-1)/2\rfloor}$ (explicitly decomposed as a tensor product of quaternion symbols, with explicit non-square tame residues at $n=3,4$). Moreover, we compute the exact finite-length $K_0$ ranks $\ell(c), h(c)$ across all coordinate strata and prove via Hilbert series that for $n \ge 2$ the even corner $C_0$ has infinite projective dimension at the augmentation simple, so $D^b(\mathrm{mod}\text{-}C_0)$ cannot replace $\operatorname{Perf}(A)$ at $a = 0$.

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript against Crossley's official v2 PDF (`arXiv:2605.27614v2`), Quillen's K-theory for noncommutative regular rings, and the orbifold Clifford/HPD literature, returning **VERDICT: MINOR_REVISION** with **0 P0 (fatal), 2 P1 (scope/attribution), and 2 P2 (minor precision)** findings. All four items have been incorporated in `proof.md`:

1. **P1.1 (Total-family vs. specialized-fiber generation at $a=0$, Section 2)**: Clarified explicitly that generation holds on the total family including near $a = 0$, not after first specializing the potential to $W = 0$ on the fiber $a = 0$ (where $\partial_{a_i}$ does not descend and $x_1^2$ is not null-homotopic on $(k[x], 0)$).
2. **P1.2 (Attribution to Clifford/character-generator precedents, Section 2 & References)**: Added a dedicated comparison paragraph citing Guo--Romo (`arXiv:2111.00025`, §§4.2.1, 4.4, eqs. (4.76)--(4.82)), BDFIK (`arXiv:1409.5568`, Thm. 5.1(i)), Tu (*Compos. Math.* 150 (2014), Thm. 1.3), and Addington--Segal--Sharpe (`arXiv:1211.2446`, §§3.2.1, 4.2, 5), clearly delineating those fiberwise/isolated-singularity precedents from our integral-grading total-family model across $a=0$ and the resolution of Conjecture 4.11.
3. **P2.1 (Closed charge-zero equivariant block matrices, Section 2)**: Replaced "the constant maps" with "the closed, charge-zero, $H$-equivariant block matrices (constant in $x$, with coefficients in $R$)" and noted that not all constant matrices commute with $D$.
4. **P2.2 (Abstract phrasing of the generic Clifford ring, Abstract)**: Replaced "a division algebra" in the abstract with "a $2\times 2$ matrix algebra over a division algebra (hence Morita equivalent to a division algebra) of index $2^{\lfloor(n-1)/2\rfloor}$ (with $d=1$ for $n=1,2$)".

## Executable Verification Artifacts

Two completely independent, zero-shared-code pure Python 3.9 standard-library exact-arithmetic scripts (zero floats, zero `ast.Div`, zero `assert`, 7-bit ASCII, LF) verify all PBW/Clifford multiplications, matrix centralizers, centers, $n=1,2$ integral isomorphisms, quaternion tensor decompositions, $n=3,4$ tame residues, finite-length strata ranks $\ell(c), h(c)$, and Hilbert-series non-polynomiality across $1 \le n \le 6$, with **59/59** physical single-line mutations killed across both `-B -S` and `-B -S -O` (byte-identical stdout, exit code `0`, empty stderr):

```bash
python -B -S verify_crossley_2605_27614v2_knorrer.py
python -B -S -O verify_crossley_2605_27614v2_knorrer.py
python -B -S verify_crossley_2605_27614v2_referee.py
python -B -S -O verify_crossley_2605_27614v2_referee.py
```

- `verify_crossley_2605_27614v2_knorrer.py`: Author exact-arithmetic certificate ($1 \le n \le 6$, `27/27` physical single-line mathematical mutants killed in both `-B -S` and `-B -S -O`).
- `verify_crossley_2605_27614v2_referee.py`: Independent blind-referee certificate ($1 \le n \le 6$, `2,396,736` basis triples associativity check, prime-monomial symbolic $D^2$ and center checks, `32/32` physical single-line mutants killed in both `-B -S` and `-B -S -O`, `64` clean rejections).

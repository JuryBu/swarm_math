# Result 707 — Complete Resolution of Conjectures 4.24–4.26 of Li and Sundaram (*ECA*, 2025)

## Target Problems

- **Source paper**: Yifei Li and Sheila Sundaram, *Homology of Segre powers of Boolean and subspace lattices*, **Enumerative Combinatorics and Applications 5** (2025), no. 3, Article S2R19 (pp. 1–21), DOI: [10.54550/ECA2025V5S3R19](https://doi.org/10.54550/ECA2025V5S3R19), [arXiv:2408.08421v4](https://arxiv.org/abs/2408.08421v4).
- **Open conjectures (VoR p. 16)**:
  1. **Conjecture 4.24**: The coefficient $[e_n]\operatorname{ch}\widetilde H_{n-2}(B_n^{(t)})$ in the elementary basis expansion is always $1$.
  2. **Conjecture 4.25**: For every $t\ge 1$, there is an $S_n$-equivariant injection $\widetilde H_{n-2}(B_n^{(t)}) \hookrightarrow \widetilde H_{n-2}(B_n^{(t+1)})$.
  3. **Conjecture 4.26**: For all $t\ge 3$, every irreducible $S_n$-module occurring in $\widetilde H_{n-2}(B_n^{(t)})$ already occurs in $\widetilde H_{n-2}(B_n^{(2)})$.

## Main Results

**All three conjectures are affirmed in [manuscript.md](manuscript.md)**, together with rank-selected/cyclic-subgroup formulas, finite-field subspace-lattice cyclic traces, and a reconciliation of the quartic formula in [2, Prop. 4.23(3)] with the earlier FPSAC 2025 extended abstract [4, Prop. 4.13(3)]:

1. **Conjecture 4.24 (Corollary 2)**: Using $[e_n]\operatorname{ch}(\chi) = (-1)^{n-1}\chi(c)$ for an $n$-cycle $c$ (Proposition 1), Conjecture 4.24 follows directly from [2, Theorem 4.20(3)], and fixed-chain Euler traces extend it to all rank sets $J\subseteq[n-1]$: $[e_n]\operatorname{ch} V_t(J) = (-1)^{n-1+|J|}$.
2. **Conjecture 4.25 (Proposition 3)**: Repeating the last coordinate $s(x_1,\dots,x_t)=(x_1,\dots,x_t,x_t)$ and forgetting the last coordinate $r$ satisfy $rs=\mathrm{id}$, inducing a diagonal-equivariant direct-sum splitting $V_{t+1}(J) = \operatorname{im}s_* \oplus \ker r_*$ for every rank set $J$ and over arbitrary coefficient rings (including $\mathbb Z$).
3. **Conjecture 4.26 (Proposition 4)**: Projecting [2, Theorem 4.13(1)] onto the sign-isotypic component of the *first* coordinate alone isolates the exact $S_n^t$-direct summand $\varepsilon\boxtimes R^{\boxtimes(t-1)}$, which restricts on the diagonal to $(n!)^{t-2}$ copies of the regular representation $R=\mathbb Q[S_n]$. Already at $t=2$, every Specht irreducible $S^\lambda$ occurs with multiplicity at least $\dim S^\lambda$, proving full irreducible support for all $t\ge 2$.
4. **Extensions & errata reconciliation (§§3–5)**: Exact character formulas for powers of a long cycle and multiplication by $a\in\mathbb F_{q^n}^\times$ on subspace lattices (building on Stanley [5, 6] and Reiner–Stanton–White [7]), a characteristic-sensitive coordinate-swap counterexample showing $[e_2]\in\{1-2^t, 0\}\ne 1$ for $S_2\le\operatorname{GL}_2(q)$, and reconciliation of the $n=4$ coefficient formula in [2, Prop. 4.23(3)] with the correct expression already printed in [4, Prop. 4.13(3)].

## Files and Independent Verification

- [manuscript.md](manuscript.md): Complete self-contained short note.
- [verify_segre_characters.py](verify_segre_characters.py): Pure Python 3.9+ standard-library verifier checking full $e_\lambda$-expansions ($1\le n\le 6, 1\le t\le 4$), direct chain complexes and rational homology kernel traces across all rank sets, simplicial retractions, regular-sector projections, $\mathbb F_{16}$ Singer powers, and coordinate-swap traces (`33/33` physical single-line mathematical mutants killed under both `-B -S` and `-B -S -O`).
- [independent_verify_segre_characters.py](independent_verify_segre_characters.py): Zero-shared-code independent verifier checking (i) full $S_3$ and $S_4$ Specht irreducible character tables and exact Specht multiplicities confirming the $(n!)^{t-2}\dim S^\lambda$ regular-sector bound; (ii) exact `Fraction` identity reconciling FPSAC 2025 Prop. 4.13(3) with $(D_t-1+6k)/24$ and the $12^{t-2}-2^{t-2}$ ECA discrepancy; (iii) explicit $\mathbb Z$-linear chain-complex matrices verifying $RS=I$ and boundary commutation over $\mathbb Z$; (iv) odd-characteristic $\mathbb F_3^3$ Singer matrix (order 26) and $\mathbb F_3^2/\mathbb F_2^2$ coordinate-swap counterexamples (`22/22` physical mathematical mutants killed).

```bash
python -B -S verify_segre_characters.py
python -B -S verify_segre_characters.py --mutate
python -B -S independent_verify_segre_characters.py
python -B -S independent_verify_segre_characters.py --mutate
```

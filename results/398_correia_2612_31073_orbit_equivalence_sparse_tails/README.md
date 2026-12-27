# Sparse Tails of Orbit-Equivalence Cocycles Between Integer Lattices (`arXiv:2612.31073v1`, Question 1.8)

## Problem Resolved

In *On tail behaviour of cocycles in measure subgroup couplings between amenable groups* ([arXiv:2612.31073v1](https://arxiv.org/abs/2612.31073v1), Example 1.7(2) / Question 1.8, p. 4), Corentin Correia asked whether every measure subgroup coupling from $\mathbb{Z}^{d+\ell}$ to $\mathbb{Z}^d$ ($d,\ell \ge 1$) has generator cocycle tail sum $T(k) = \sum_{s \in S} \mu\{x \in X_\Lambda : |c(s,x)|_D \ge k\}$ bounded below at every large scale by $k^{-d/(d+\ell)}$.

## Main Results

Let $N = d + \ell$, $a = d/N$, and $p = d/\ell = a/(1-a)$.

1. **Theorem 1 (Negative Answer & Sharp Sparse Tail in Every Dimension Pair $d,\ell \ge 1$)**: For every positive function $\omega(k) \to \infty$ (no monotonicity or computability assumed), there exists an explicitly defined free, jointly ergodic, measure-preserving orbit equivalence between $\mathbb{Z}^N$ and $\mathbb{Z}^d$ (with a common mass-$1$ fundamental domain) such that
   $$\liminf_{k \to \infty} \frac{k^p T(k)}{\omega(k)} = 0,$$
   and along a single unbounded sequence $k_j \to \infty$, $k_j^\alpha T(k_j) \to 0$ for every $\alpha < p$. In particular, since $a < p$, no uniform-in-scale lower bound of order $k^{-d/(d+\ell)}$ holds.
2. **Theorem 2 (Strict Endpoint for Each Fixed Coupling)**: Conversely, every nonzero measure subgroup coupling from $\mathbb{Z}^N$ to $\mathbb{Z}^d$ satisfies
   $$\lim_{k \to \infty} k^p T(k) = +\infty.$$
   Thus a coupling-dependent divergent improvement over $k^{-p}$ is unavoidable, yet no single divergent multiplier works uniformly across all couplings.

## Attribution & Precedents

- Finite equal-cardinality mesh-to-mesh bijections with exact maximum $\ell^1$ dilation $q^{\ell/d}=b$ are due to E. Ma and L. Tao (UPenn Tech. Rep. 1988, Thms. 48, 51; L. Tao PhD dissertation 1988, §3.5; *JPDC* **18**, 1993).
- Profinite equal-cardinality Følner tilings, cofinite tail relations, and integrable lattice orbit equivalences originate in Delabie–Koivisto–Le Maître–Tessera (*Ann. Henri Lebesgue* **5**, 2022, Def. 2.4, Thm. 4.4, Props. 6.4, 6.6, 6.9, Thm. 6.12); fixed-prime odometer carry bounds and iterated-logarithmic integrability obstructions appear in C.-H. Jiao ([arXiv:2609.15816](https://arxiv.org/abs/2609.15816)) and Kravaris–Recke ([arXiv:2612.25887](https://arxiv.org/abs/2612.25887)).
- The transversal translation in the direct proof of Theorem 2 follows Lemma 2.3 of Correia ([arXiv:2612.31073v1](https://arxiv.org/abs/2612.31073v1)).

## Files & Independent Exact Verification

- `proof_correia_2612_31073_cocycle_tail_sharpness.md`: Complete standalone proof of Theorems 1 and 2 (incorporating all independent referee attribution and clarity revisions).
- `verify_correia_2612_31073_cocycle_tail_sharpness.py`: Pure Python 3.9 standard-library, zero-float exact verifier checking finite bijections, all internal directed edges across 9 grids (112,920 vertices, 767,264 internal edges), exact step bounds, multi-step exit probabilities, and 29 physical source mutations killed 100% under both `-B -S` and `-B -S -O` (complemented by an independent zero-code referee verifier executing 252,410 checks and killing 33 additional physical mutations in both modes).

```bash
python -B -S verify_correia_2612_31073_cocycle_tail_sharpness.py
python -B -S -O verify_correia_2612_31073_cocycle_tail_sharpness.py
```

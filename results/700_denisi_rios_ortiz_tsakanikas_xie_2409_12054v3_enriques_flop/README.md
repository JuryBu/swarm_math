# Smoothness of Flops of Enriques Manifolds

## Target Problem

- **Source:** F. A. Denisi, Á. D. Ríos Ortiz, N. Tsakanikas, and Z. Xie, *MMP for Enriques pairs and singular Enriques varieties*, *Journal de l'École polytechnique — Mathématiques* **13** (2026), 629–686, DOI [`10.5802/jep.334`](https://doi.org/10.5802/jep.334) (preprint [arXiv:2409.12054v3](https://arxiv.org/abs/2409.12054v3)), **Question 5.21** (p. 665; v3 p. 31).
- **Status:** Complete affirmative resolution for all algebraic boundary flops of Enriques manifolds (arbitrary index $d$, arbitrary $b_2$, arbitrary flopping locus).

## Main Result

Let $(Y, B_Y)$ be a projective log canonical pair over $\mathbb C$ with $Y$ an Enriques manifold, and let $Y \dashrightarrow Y^+$ be a $B_Y$-flop. Then the primitive Enriques variety $Y^+$ is smooth and therefore again an Enriques manifold of the same index $d$, with universal cover $X^+$ a projective irreducible holomorphic symplectic (IHS) manifold birational to $X$ and $\operatorname{ord}(K_{Y^+}) = d$.

- **Smoothness of the lifted target $X^+$ (Wall Test):** Applying the equivariant lift ([1, Lemma 3.2]) and terminating ordinary relative MMP ([1, Proposition 3.4, Lemma 4.15(iii)]) produces a smooth projective IHS auxiliary model with a small morphism $h: M \to X^+$. Taking an ample divisor $A_Y$ on $Y$, its strict transform $A_Y^+$ on the $\mathbb Q$-factorial variety $Y^+$ pulls back to $h^* g^* A_Y^+ = b^*[(X\to Y)^* A_Y]$ on $M$. If $h$ contracted any curve, the projective klt cone theorem on $(M, \epsilon E)$ would produce an effective negative-square extremal rational curve $C$ contracted by $h$; by Mongardi's wall-divisor theorem ([3, Lemma 1.4, Definition 1.2]), the dual wall $r^\perp$ misses the open birational Kähler cone $\mathcal{BK}_M$ containing $b^*[(X\to Y)^* A_Y]$, a contradiction (with an independent Torelli-free check for $b_2 \le 4$). Thus $h$ is an isomorphism and $X^+$ is smooth.
- **Freeness and descent:** The underlying variety $Y^+$ is terminal (hence klt) by $K_Y$-crepancy. Freeness of the cyclic $G$-action on smooth $X^+$ (for prime and composite $d$ alike) follows both directly from Takayama's fundamental-group invariance + SGA 1 Exposé XII Theorem 5.1 normalization uniqueness and independently from the Kollár–Szabó going-down theorem ([8, Prop. A.2]; cf. Macrì–Mongardi [7, Lemma 3.4]).

## Files and Reproducibility

| File | Description |
|---|---|
| `manuscript.md` | Self-contained proof, low-$b_2$ Torelli-free check, dual freeness arguments, and complete attribution ledger. |
| `verify_enriques_flop.py` | Primary finite arithmetic verifier for Lorentz root-orbit wall models, cyclic torsors, and equivariant incidence flags (19/19 physical single-line mutations rejected). |
| `independent_verify_enriques_flop.py` | Zero-shared-code independent verifier implementing exact rational Sylvester inertia on Beauville–Bogomolov-type lattices ($b_2=4, 6$), orthogonal wall-negativity and $b_2=4$ 1D-proportionality proofs, Galois subgroup lattice / composite-index freeness and Oguiso–Schröer $d\mid(n+1)$ top-form faithfulness checks, toric small-flop discrepancy invariance, and 22/22 physical single-line mutations rejected. |

*Note:* Both Python scripts certify supporting finite algebraic, lattice, and group-theoretic models; the complex-geometric proof resides in `manuscript.md`.

Run offline with Python 3.9+ standard library only:

```bash
python -B -S verify_enriques_flop.py
python -B -S verify_enriques_flop.py --mutate
python -B -S independent_verify_enriques_flop.py
python -B -S independent_verify_enriques_flop.py --mutate
```

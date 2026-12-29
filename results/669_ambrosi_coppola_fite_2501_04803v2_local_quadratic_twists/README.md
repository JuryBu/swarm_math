# Quadratic Twists over Residue Fields Need Not Lift to Completions Up to Isogeny

## Summary

This directory resolves negatively the open converse question posed immediately after Definition 1.3 in E. Ambrosi, N. Coppola, and F. Fité, *Geometrically simple counterexamples to a local-global principle for quadratic twists*, Math. Z. **311**, Article 64 (2025) (`doi:10.1007/s00209-025-03858-9`, `arXiv:2501.04803v2`): whether abelian varieties over a number field that are quadratic twists up to isogeny over residue fields at a density-one set of finite places (the *weak* local condition) must also be quadratic twists up to isogeny over the corresponding local completions on a density-one set of places (the *strong* local condition).

Key contributions:

1. **Explicit Four-Dimensional Counterexample (`dim = 4`)**: Over the biquadratic field $K = \mathbb{Q}(\sqrt{-2}, \sqrt{3})$ and its cyclic quartic extension $L = K(\zeta_{16})$ with $\mathrm{Gal}(L/K) = \langle \sigma \rangle \cong C_4$ ($\sigma(\zeta_{16}) = \zeta_{16}^3$) and unique quadratic subextension $F = K(i) = K(\sqrt{-3})$, let $E_1 : y^2 = x^3 - x$ (CM by $\mathbb{Q}(i)$) and $E_2 : y^2 = x^3 + 1$ (CM by $\mathbb{Q}(\sqrt{-3})$). Let $W_j/K$ be the $C_4$-twisted form of $E_j^2$ given by the integral rotation cocycle $R = \begin{pmatrix}0 & -1 \\ 1 & 0\end{pmatrix}$ ($R^2 = -I$, equivalently $\mathrm{Res}_{F/K}((E_j)_F^{\eta_{L/F}})$), and set $A = E_1^2 \times W_2$, $B = W_1 \times E_2^2$.
2. **Everywhere Good-Reduction Residue-Field Matching ($v \nmid 6$)**: For even Frobenius classes ($e = 0, 2$), $A$ and $B$ are $K_v$-isomorphic or unramified scalar quadratic twists over $K_v$ (hence over $\kappa_v$). For odd Frobenius classes ($e = 1, 3$), Frobenius acts nontrivially on both $i$ and $\zeta_3$, forcing $q = \#\kappa_v \equiv 3 \pmod 4$ and $q \equiv 2 \pmod 3$, so both reductions are supersingular with Frobenius polynomial $T^2 + q$; both fourfolds share Weil polynomial $(T^4 - q^2)^2$ and are $\kappa_v$-isogenous by Tate's theorem.
3. **Positive-Density Generic-Fiber Obstruction ($1/2$)**: Because $\mathrm{End}^0((E_1)_{\overline{K_v}}) = \mathbb{Q}(i) \not\cong \mathbb{Q}(\sqrt{-3}) = \mathrm{End}^0((E_2)_{\overline{K_v}})$, the geometric isotypic factors cannot mix over $\overline{K_v}$. For any odd class and any Frobenius lift $h \in G_{K_v}$, the square $h^2$ fixes $F$, kills any character $\chi : G_{K_v} \to \{\pm 1\}$ (even ramified), and acts by $-I$ on the first block of $B$ versus $+I$ on $A^\chi$, forcing $U = -U = 0$ — in fact no quadratic extension of $K_v$ makes $A$ and $B$ isogenous. By Chebotarev's density theorem, the failure set has density $1/2$.
4. **Sharp Dimension Minimality**: By Fité, *Math. Ann.* **388** (2024), Theorem 1.1, in dimensions $1 \le g \le 3$ the weak local condition implies a global quadratic twist up to isogeny (hence the strong condition), so $\dim = 4$ is sharp. This phenomenon is distinct from the four-dimensional strong-local-but-not-global counterexamples of Fité (§6.2), Ambrosi–Coppola–Fité (§1.4), and Mauri (`arXiv:2607.20397v1`, Remark 4.27).

## Contents

- `paper.md`: Complete, self-contained mathematical proof with full field-theoretic descent, special-fiber Weil polynomial calculation, generic-fiber $h^2$-obstruction, and sharp dimension minimality.
- `verify_local_quadratic_twists.py`: Exact offline pure-Python verifier checking $\mathbb{Q}(\zeta_{16})$ subgroup stabilizers, symbolic $\mathbb{Z}[T, q, a, b]$ Kronecker Weil polynomials, 8-dimensional CM descent operators, split primes $5 \le p < 600$, and `21/21` physical single-line mutation kills.
- `independent_verify_local_quadratic_twists.py`: Independent zero-shared-code offline exact verifier checking $\mathbb{Z}[z]/(z^8+1)$ Galois structure, signed two-coset Weil-restriction induction, all `93` rational primes $5 \le p < 500$ (relative classes `41/6/39/7`, degree-one witnesses `97, 83, 73, 11`), exhaustive cubic-extension point counts over $\mathbb{F}_{11^3}$ and $\mathbb{F}_{59^3}$, and `28/28` physical single-line mutation kills.

## Verification

Run both independent verifiers under Python 3.9+ (pure standard library, offline, byte-identical under `-B -S` and `-B -S -O`):

```bash
python -B -S verify_local_quadratic_twists.py
python -B -S verify_local_quadratic_twists.py --mutate
python -B -S independent_verify_local_quadratic_twists.py
python -B -S independent_verify_local_quadratic_twists.py --mutate
```

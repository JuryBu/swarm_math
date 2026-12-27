# Geneticity of Five-Dimensional Monogenic Principal Train Algebras of Rank Five (`arXiv:2612.40145v1`, Question 5.13)

## Overview

In *Monogenic principal train algebras need not be genetic* (`arXiv:2612.40145v1`, Section 5.7, Question 5.13 & Remark 5.14), D. Piontkovski and F. Zitan ask whether every finite-dimensional commutative monogenic principal train algebra of rank 5 over an infinite field $K$ of characteristic $\neq 2,3$ is genetic (having constructed five-dimensional monogenic non-genetic examples at rank 6, whereas Abraham's six-dimensional rank-5 non-genetic example is not monogenic).

This directory establishes three unconditional theorems over every infinite field $K$ with $\operatorname{char} K \neq 2,3$ (explicitly including $\operatorname{char} K = 5$):

1. **Theorem 1 (Complete Dimension-Five Resolution):** Every five-dimensional commutative monogenic principal train algebra of rank 5 over $K$ is genetic. Consequently, any counterexample to Question 5.13 must have dimension at least 6.
2. **Theorem 2 (Arbitrary-Dimension Codimension-Two Square-Zero Ideal Theorem):** In arbitrary finite dimension, if a commutative monogenic principal train algebra $A$ of rank at most 5 has a square-zero ideal $J \subseteq N = \ker\omega$ with $\dim A/J = 2$ (even after scalar extension to $\overline{K}$), then $A$ is genetic.
3. **Theorem 3 (Full Suttles-Kernel Obstruction in Dimension Six):** If $N$ is the five-dimensional Suttles algebra, then **no** choice of $e^2 - e \in N$ and $E = L_e|_N \in \operatorname{End}(N)$ (all 25 entries unrestricted) makes $A = Ke \oplus N$ both monogenic and of rank at most 5. All 54 nonzero quartic polarization rows reduce over $\mathbb{Q}$ to 14 exact forms with signed $14\times 14$ integer minor $+2^{14} = +16384$ and exact $\mathbb{Z}$-lifts, preserving rank 14 and nullity 11 in every odd characteristic and forcing the 3-dimensional quotient $A/N^2$ to be non-monogenic.

### Honest Scope
- Question 5.13 in general dimension $\dim A \ge 6$ remains open; our results narrow any minimal 6-dimensional counterexample to a 5-dimensional nilpotent kernel avoiding the Suttles table, containing no 4-dimensional square-zero ideal of $A$, and admitting no $E$-invariant line inside $\operatorname{Ann}(N)$ over $\overline{K}$.

## Files
- [proof.md](proof.md): Complete standalone paper with full proofs of Theorems 1–3, the unreduced exceptional-law coefficients, the 5D rank-5 monogenic witness (extending `[PZ, Prop. 5.1]` at $\mu=0$ by $nv=z$), and the Suttles integral-minor certificate.
- [verify_rank5_monogenic_train.py](verify_rank5_monogenic_train.py): Zero-float, stdlib-only exact rational/integer verification script reproducing the divided-coefficient expansion, the 5D rank-5 witness, Abraham's non-genetic control, the exceptional 4D kernel identities, and the 54-row Suttles rank-14 / minor-$2^{14}$ certificate with 12/12 physical source mutation self-kills in both `-B -S` and `-B -S -O` modes.

## Verification
```bash
python -B -S verify_rank5_monogenic_train.py
python -B -S -O verify_rank5_monogenic_train.py --mutate
```

## Priority & Attribution Note

- **Audited commit**: `2f8c9785c31e1db9c6a12d87c8e40b217a3ddcab` (`2026-12-26T20:31:35Z`), addressing Question 5.13 of D. Piontkovski and F. Zitan, *Monogenic principal train algebras need not be genetic*, `arXiv:2612.40145v1` (`2026-12-24T01:22:05Z`).
- **Tracker status & companion-paper isolation**: As of `2026-12-27` UTC, no external resolution of Question 5.13 appears across S1-S10; both public problem trackers listing the question—IsItSolved `posed-7239` (announced `2026-12-25`, `open`, `0` holders, `0` reports) and MathDB `#415355` (`ga035a10c41a`, `2026-12-25T04:25:35Z`, `open`, `0` solutions)—remain unsolved. Contemporaneous Zenodo preprints by H. C. Jung (`10.5281/zenodo.25639552` / `25680209`) address Questions 9.1-9.3 of Piontkovski and Zitan's distinct companion preprint `arXiv:2612.40168v1` (Engel weight-zero ideals and Lyubich train algebras), not `arXiv:2612.40145v1` Question 5.13.
- **Classical context**: As noted in `[PZ, Remark 5.14(b)]`, M. Ouattara (1991) established dimension-five geneticity only under the additional *power-associative* hypothesis, whereas Theorem 1 here requires no power-associativity assumption.

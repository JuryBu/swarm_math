# Bottom-Row Refinement of the Compact Queue-Inversion Formula for ASEP Polynomials

## Overview

This directory contains a complete affirmative proof of **Conjecture 5.6** and a literal finite reversible tableau model for **Question 6.3** of Olya Mandelshtam, *Probabilistic operators for non-attacking tableaux and a compact formula for the symmetric Macdonald polynomials* (*Forum of Mathematics, Sigma* **13**, 2025, e146; `doi:10.1017/fms.2025.10090`; `arXiv:2401.17223v3`).

## Main Results

- **Theorem (Conjecture 5.6):** For every weak composition `alpha` of length `n`, the generating function `g_alpha(X_n; q, t)` of sorted nonattacking queue-inversion tableaux whose bottom row realizes species configuration `alpha` equals the monic ASEP polynomial `f_alpha(X_n; q, t)` in `Q(q, t)[x_1, ..., x_n]`, matching the Corteel-Mandelshtam-Williams multiline queue weight and satisfying the full Hecke/qKZ exchange and rotation relations.
- **Reversible Jack Limit Models (Question 6.3):** For positive parameters `kappa > 0`, `x_i > 0`, we exhibit both an irreducible reversible continuous-time Markov chain on diagram prefixes whose occupation-time trace on complete tableaux has stationary bottom-row marginal `J_{lambda, alpha} / J_lambda(x; kappa)`, and an explicit reversible nearest-neighbor-proposal chain on compositions using auxiliary tableau rejection tests (clearly distinguishing these literal stationary-marginal models from a canonical local ring exclusion rule).

## Proof Architecture

1. **Two-Arrival Delayed-Vertical Identity (Section 2, Eq. (3)):** On a circular service set `S` with generic weight parameter `z`, when arrival `u in S` has a currently available vertical site while `v not in S`, delaying `u` behind `v` preserves the exact pair weight via `K_{S'}(v, y) = K_S(v, y) + K_S(v, u) K_{S'}(u, y)` (`S' = S \ {u}`), complementing the nontrivial-pairing interchange of `[CMW, Lemma 2.1]`.
2. **Single-Species Order Invariance (Corollary):** By adjacent transpositions on distinct arrivals `U` of one species with prescribed output set `D subseteq S`, the sum of pairing weights emitting `D` is independent of arrival order, allowing vertical-first (CMW) order and sorted-tableau chain order to be equated block by block.
3. **Backward Species-Fixed Induction (Section 3):** Fixing occupied sites and species labels at every row eliminates chain-identity dependence by backward induction over remaining row-species blocks, proving `g_alpha = f_alpha` before summing over configurations or specializing `(q, t)`.

## Contents

- `manuscript.md`: Self-contained mathematical paper incorporating all independent referee revisions (explicitly distinguishing Mandelshtam's introductory shorthand `(1.3)` and `Def. 5.1` notation from the operational conventions, and crediting `[M, v2 Cor. 5.5]`, `[M-IPAM]`, and `[BDW]`'s vertical-first signed-tableau rule).
- `verify_coquinv_asep.py`: Primary offline pure-stdlib Python 3.9+ verifier (exact rational checks of the two-arrival identity, component-by-component `g_alpha = f_alpha` and qKZ/Hecke identities across repeated parts and holes including Mandelshtam Example 5.7, reversible Jack prefix/trace and bond-rejection chains, and 35 physical single-line mathematical mutation checks).
- `audit_verify_coquinv_asep.py`: Independent zero-shared-code offline pure-stdlib Python 3.9+ verifier (18,252 circular two-arrival comparisons, 4,563 exact `Z[z, t]` polynomial identities, independent bottom-up tableau vs top-down CMW queue checks across shapes up to `(3, 3, 1, 0)` and Example 5.7 (`145` tableaux vs `105` queues), independent Jack trace/rejection verification reproducing Example 6.2, and 35 physical single-line mathematical mutation checks).

## Reproduction

```bash
python -B -S verify_coquinv_asep.py
python -B -S -O verify_coquinv_asep.py
python -B -S verify_coquinv_asep.py --mutate
python -B -S -O verify_coquinv_asep.py --mutate

python -B -S audit_verify_coquinv_asep.py
python -B -S -O audit_verify_coquinv_asep.py
python -B -S audit_verify_coquinv_asep.py --mutate
python -B -S -O audit_verify_coquinv_asep.py --mutate
```

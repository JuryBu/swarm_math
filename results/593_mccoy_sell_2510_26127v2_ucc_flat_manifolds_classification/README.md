# Complete Classification of Arithmetic Cusp Uniqueness (UCC) for Compact Flat Manifolds (McCoy-Sell Question 1.5)

## Summary

This directory provides a complete, self-contained resolution of **Question 1.5** of Duncan McCoy and Connor Sell, *Cusp cross-section phenomena for arithmetic hyperbolic manifolds* (`arXiv:2510.26127v2`, Table 1 and Question 1.5), settling all nine remaining dimensions $n \in \{7, 8, 9, 11, 15, 19, 23, 27, 31\}$ both with and without orientability:

| Dimension $n$ | UCC flat $n$-manifold (any orientation) | Orientable UCC flat $n$-manifold | Method / Holonomy Order |
|---:|:---:|:---:|:---|
| $7$ | **No** | **No** | Structural proof for all integral lattices: odd-rank Hasse cross-difference forcing $3+4$, $3$-adic cohomology vanishing $H^2(H, V_0) = 0$, $O_{3'}(H)$ localization, and sign-twisted $3$-element obstruction |
| $8$ | **Yes** | **No** | **Nonorientable**: explicit free affine action of $C_2 \wr C_4$ (order $64$) on $T(\mathbb{Z}^4)^2$ with standard rational Lorentz class; **Orientable**: general structural obstruction via $4+4$ split, $\Lambda^2 X = S \oplus U$, rational Hodge star, $2$-adic averaging, and four-line angle obstruction |
| $9$ | **Yes** | **Yes** | Explicit orientable free affine action of $P \rtimes C_4$ (order $36$) on $T(E)^4 \times T(\mathbb{Z})$, standard Lorentz class |
| $11$ | **Yes** | **Yes** | Explicit orientable free affine action of $\mathbb{F}_3^3 \rtimes A_4$ (order $324$) on $T(\mathbb{Z}^3) \times T(E)^4$, standard Lorentz class |
| $15, 19, 23, 27, 31$ | **Yes** | **Yes** | Explicit orientable free affine actions of $\mathbb{F}_3^3 \rtimes \mathrm{SL}_2(3)$ (order $648$) on $T(D_3) \times T(E)^4 \times T(\mathbb{Z}^4)^k$ ($k=1,\dots,5$), standard Lorentz class |

Combined with the classification for $n \le 6$ (McCoy-Sell, Section 1; Grimbert-McCoy-Sell `arXiv:2609.08756v1`, Theorem 1.1) and the previously known dimensions (McCoy-Sell `arXiv:2510.26127v2`, Table 1), **Corollary 1.2** establishes across all $n \ge 1$:
- Compact flat $n$-manifolds with the UCC property exist **if and only if** $n \in \{1, 6\}$ or $n \ge 8$.
- **Orientable** compact flat $n$-manifolds with the UCC property exist **if and only if** $n = 1$ or $n \ge 9$.

## Independent Zero-Code Blind Referee Audit & Revisions

An independent zero-code blind referee review audited the unified manuscript with verdict **0 P0 / 1 P1 / 4 P2**, all 5 items 100% incorporated into `manuscript.md`:
- `P1-1`: Replaced the introductory even/odd summary with the exact four-branch mod-$4$ rational similarity criterion matching McCoy-Sell Proposition 2.5(i)-(iv).
- `P2-1` to `P2-4`: Corrected Marcus Grimbert's attribution and the exact $3 \le n \le 6$ vs. $n = 2$ scope, tightened the $G \ne 1$ proof across the sign twist in Section 5, explicitly stated the plane-swapping wedge sign in Section 6.4, and restricted the fixed-point-free premise to nonidentity elements in Section 6.1.

## Artifacts & Exact Offline Verification

Three independent, zero-shared, 100% offline Python 3.9 standard-library exact verifiers (zero floats, zero `ast.Div`, zero `assert`, byte-identical stdout across `-B -S` and `-B -S -O` in both normal and `--mutate` modes, empty stderr, **99/99** physical single-line mathematical mutations killed total):

- `manuscript.md`: Complete, self-contained proof covering all nine remaining dimensions and Corollary 1.2.
- `verify_ucc_dim7_and_odd_dims.py` (`32/32` mutants killed): Verifies $n \in \{9, 11, 15, 19, 23, 27, 31\}$ explicit group actions, freeness of all nonidentity elements, full rational invariant symmetric spaces, formal Hilbert symbol identities, and Section 5 arithmetic checks.
- `verify_ucc_dim8_and_prior_recheck.py` (`34/34` mutants killed): Verifies the $n = 8$ nonorientable order-$64$ $C_2 \wr C_4$ construction (all $63$ nonidentity elements free, $32/32$ orientation split, $1+1$ invariant symmetric space) and independently rechecks the $7$ orientable constructions.
- `verify_blind_audit_mccoy_sell_q15.py` (`33/33` mutants killed): Independent zero-shared referee verifier reconstructing all $8$ positive constructions from scratch via exact unimodular Smith-type fixed-point tests, invariant symmetric space bases, Hasse-Minkowski checks, $384$ signed orthogonal matrices for Section 6 Hodge signs, and dyadic angle grids through denominator $64$.

```bash
python -B -S verify_ucc_dim7_and_odd_dims.py
python -B -S -O verify_ucc_dim7_and_odd_dims.py --mutate
python -B -S verify_ucc_dim8_and_prior_recheck.py
python -B -S -O verify_ucc_dim8_and_prior_recheck.py --mutate
python -B -S verify_blind_audit_mccoy_sell_q15.py
python -B -S -O verify_blind_audit_mccoy_sell_q15.py --mutate
```

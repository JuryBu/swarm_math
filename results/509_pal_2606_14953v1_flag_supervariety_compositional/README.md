# Alternating Ranks of Flag-Preserving Pairs and Resolution of Pal's Conjecture 6.1.11

## Target Problem

- **Source**: A. Pal, *Cohomology of Flag Superschemes and Syzygies of Compositional Varieties*, [arXiv:2606.14953v1](https://arxiv.org/abs/2606.14953v1), Section 6.1, Conjecture 6.1.11 (`\label{conj:Y-always-comp}`, `2026-abhikpal-compositional-superflag.tex`, lines 2033–2036, PDF p. 29).
- **Question**: For a $t$-step partial flag supervariety $X = \mathbf{Flag}(p_1|q_1, \dots, p_t|q_t; V)$ of type $\tau$ (determined by the decreasing order of superdimensions $\delta_i = p_i - q_i$), is the incidence image $Y \subseteq \mathrm{Hom}(V_0, V_1) \times \mathrm{Hom}(V_1, V_0)$ always a compositional variety $Y(\Delta_\bullet)$ whose admissible defining parameters satisfy $\Delta_h = \sum_i c_i^h p_i + d_i^h q_i$ with integer coefficients $c_i^h, d_i^h \in \mathbb{Z}$ depending solely on the type $\tau$?

## Result Summary

We settle both clauses of Conjecture 6.1.11 completely over $\mathbb{C}$ at the set-theoretic level (`proof.md`):

- **Set-Theoretic Compositionality & Exact Sharp Formula (All $t \ge 1$, Affirmative)**: For every $t$-step partial flag supervariety, the incidence image $Y$ is set-theoretically a compositional variety $Y(D_\bullet)$ whose simultaneous sharp corank lower bounds are given explicitly by
  \[D_{s,k} = \max_{L \ge i_1 \ge \cdots \ge i_k \ge 0} (-1)^s \sum_{j=1}^k (-1)^{j-1} x_{i_j} \qquad (L = t+1,\; x_i = p_i - q_i,\; x_0 = 0),\]
  stabilizing for $k > L$. The proof moves internal balanced $(u_i, u_i)$ pieces to an unrestricted top $(K, K)$ quotient via vector-bundle closedness and generic spectral splitting (without assuming pointwise semisimplicity), establishes sufficiency at all (including singular) points by bottom peeling on nested kernel-image filtrations, and identifies the coarsest linearity fan of the sharp bounds as the normal fan of the Minkowski sum $\sum_{s, k \le L} P_{s,k}$ of the coefficient polytopes.
- **Sharp vs. Admissible Dichotomy ($t \le 2$ vs. $t \ge 3$)**:
  - For **$t \le 2$**, an admissible type-dependent $\mathbb{Z}$-linear presentation always exists (by relaxing the length-two $A$-cap to the length-one cap and fixing nominal runs via the type's tie rule), even though the sharp bound itself can already develop an intra-type wall at $t = 2$.
  - For **every $t \ge 3$**, the linearity clause of Conjecture 6.1.11 is **FALSE**, even allowing arbitrary non-sharp admissible parameters! Along the fixed-type affine line $a=4, d=2$, $c \in \{3, 6, 7\}$ (padded by $t-3$ balanced $(1,1)$ layers for $t > 3$), explicit matrix witnesses violating solely $gf$ at $c = 6, 7$ force $\Delta_{gf} = c$ (hence $3$ at $c = 3$), whereas a witness violating solely $f$ at $c = 3$ forces $\Delta_f = 4$ and therefore $\Delta_{gf} \ge 4$ by Pal's admissibility monotonicity, contradiction.
- **Scope Note**: The theorem resolves $Y$ as an algebraic set; no claim is made regarding radical ideal generation by the defining minors, scheme-theoretic image equations, or sheaf cohomology/Tor groups.

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript against the official arXiv v1 TeX source (`2026-abhikpal-compositional-superflag.tex`, 160,993 bytes, SHA-256 `08a9e004e7cb09ba3efe2707b4246aa0f551d50d79588981ad346d515e2faf6a`; v2 confirmed HTTP 404) and public literature indexes, reporting **0 P0 (fatal), 0 P1 (major), and 3 P2 (minor)** items (priority classification: `OVERLAP_SUBSTANTIAL` in classical nilpotent cyclic-quiver/AIII orbit geometry of Deng–Du, Ohta, Henderson, Sam–Snowden one-step geometry, and Pal Proposition 6.1.6; no prior disproof of Conjecture 6.1.11 or full mixed-layer sharp fan found). All three minor revisions are incorporated in `proof.md`:

1. **P2.1 (Weak-face nominal runs, Section 1 & Section 2)**: Explicitly separated dropping zero-excess layers in the geometric reduction from retaining nominal zero-size runs under the type's tie rule (`larger index first` at $x_i = x_{i-1}$) when fixing uniform $\mathbb{Z}$-linear coefficients across weak boundary faces for $t \le 2$.
2. **P2.2 (Finite-to-infinite attainment vs. tail upper bounds, Section 1)**: Explicitly separated simultaneous attainment of all ranks for $k > h$ (via an invertible balanced $(K, K)$ summand on the generic quotient) from the tail rank upper bounds at arbitrary special points (via actual rank monotonicity).
3. **P2.3 (Refined attribution, Section 2 & Prior results)**: Added Sam–Snowden (`arXiv:2108.00504`, §4.2 Prop. 4.3, §5.1 Thm. 5.1) for primary decomposition and one-step geometry, cited Pal Prop. 6.1.6 for appended balanced padding, and distinguished the standard Minkowski normal-fan identity and classical nilpotent degeneration ideal from the specific alternating-sum formula, arbitrary internal balanced reduction, and all-presentations obstruction.

## Exact Independent Verification

Two independently authored pure Python 3.9 standard-library exact-arithmetic scripts (zero shared code, zero floating point, zero assertions, zero true division, exact integer/Fraction arithmetic and physical single-line source mutation killing) accompany the proof:

| Script | Size (bytes) | SHA-256 | Independent checks & physical mutants killed |
|---|---:|---|---|
| `verify_pal_2606_14953v1_compositional.py` | 7,632 | `b16e109e4a276c25d9fd09520ef622b3dad87efcb6a542c2b5bf77e0dbed2d37` | 7,500 three-way formula/DP/bottom-peeling checks across 625 four-layer profiles, 2,304 exhaustive $\mathbb{F}_2$ flag-incidence checks on 256 matrix pairs, exact wall-crossing matrix witnesses ($c=3,6,7$); **`--mutants` kills 32/32** physical single-line mathematical mutants in both modes |
| `verify_pal_2606_14953v1_referee.py` | 14,336 | `9df3f8ef43fe1016355b7ebb1eef9084e46c7f95b4d4aa81f4f66642e785904f` | 2,800 mixed-layer profiles (brute-force alternating-sum vs. bottom peeling), 2,449 concrete $\mathbb{F}_2$ incidence comparisons (957 positive, 230 simultaneously extremal), 584 two-step relaxed-cap / 32 type-order checks, exact fraction-free RREF on $c=3,6,7$ and $t=3,4$ witnesses, $t=2$ sharp kink witness; **30/30** physical single-line mathematical mutants killed in both modes |

Both scripts exit with code `0`, empty `stderr`, and byte-identical `stdout` across normal and optimized CPython 3.9 runs (`62/62` combined physical one-line mathematical mutants killed across both modes):

```bash
python -B -S verify_pal_2606_14953v1_compositional.py
python -B -S -O verify_pal_2606_14953v1_compositional.py
python -B -S verify_pal_2606_14953v1_compositional.py --mutants
python -B -S -O verify_pal_2606_14953v1_compositional.py --mutants
python -B -S verify_pal_2606_14953v1_referee.py
python -B -S -O verify_pal_2606_14953v1_referee.py
```

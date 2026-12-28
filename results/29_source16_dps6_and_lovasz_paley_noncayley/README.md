# 4x4 Matrix Multiplication (Two-Sided Cut Rank Bound & DPS48 <=6-Term Algebraic Irreducibility) and Lovasz Conjecture (Paley-Port Non-Cayley Infinite Family)

- **Target Problems**: Complex 4x4 Matrix Multiplication Tensor Rank <= 47 vs 48 (`conjectures.io/problems/math30catalog-source16`, Epoch AI FrontierMath `Math30.MatrixBoolean.Statement16`); Lovasz Conjecture (Hamiltonicity of Non-Cayley Vertex-Transitive Graphs)
- **Audit Classification**: PARTIAL_OVERLAP (truncation automorphism identity `Aut(T(Gamma)) ~= Aut(Gamma)` & arc-transitive VT criterion established in Alspach-Dobson 2015; complementary `DPS48` `F_2` 24-pair parity obstruction in `Keven-Crick/dps48-parity-obstruction-lean4` at -327,549 s; intra-repo order-360 `M_10` sibling in `results/21_*` at -16,137 s)
- **Formal Verification**: Independent zero-float zero-Div deterministic Python 3.9+ verifiers & clean-room independent audit
- **Initial Commit Timestamp (UTC)**: 2026-12-22T10:26:15Z (1797935175)

## Summary

1. **4x4 Matrix Multiplication (`source16` / `DPS48`)**:
   - Proves a field-independent two-sided isolation cut rank identity applicable to non-rigid `<4, 4, 4>` bilinear schemes without cyclic symmetry (verified against sharpness realizations and 47-term synthetic negative controls).
   - **Algebraic `<= 6`-Term Irreducibility Certificate for `DPS48`**: Proves across all `sum_{k=1..6} C(48, k) = 14,196,868` subsets of size `<= 6` in the Dumas-Pernet-Sedoglavic rational 48-multiplication scheme `DPS48` (certified over `F_3` and `F_5`, hence over `Q` by specialization -- NOT by brute-force enumeration of 14,196,868 subsets, but via full two-leg Khatri-Rao rank `48/48/48`, complete `3+3` projective circuit enumeration of size `3..6` per slot intersecting in exactly `32` exceptional 6-subsets, and 3-slice `48 x 48` Koszul alternating matrix rank `12 > 2*(6 - 1) = 10` on every exceptional 6-subset) that every `<= 6`-term subset has tensor rank equal to its cardinality. Consequently, reducing `DPS48` to 47 terms requires modifying at least 7 terms. (Complements Keven Crick's 2026-12-18 `F_2` parity obstruction on the 24-pair paired-core `DPS48` family.)
2. **Lovasz Conjecture (Paley-Port Truncations & Cubic `PSL_2` Coset Graphs)**:
   - Constructs explicit Paley-port truncations `X_q` of order `q(q + 1)` with full automorphism group `PSigmaL_2(q)` (building on Alspach-Dobson 2015 truncation automorphism theory `Aut(T(Gamma)) ~= Aut(Gamma)`) and proves non-Cayleyness via sharply 2-transitive involution fixed-point obstructions for every odd prime power `q == 1 (mod 4)`, `q >= 9`, with explicit Hamiltonian cycle lifting from quotient complete graphs (standalone `verify_lovasz_paley_port_noncayley_family.py` tests primes `13 <= p <= 257`, `p == 1 mod 4`, while `verify_source16_lovasz_cleanroom_audit.py` additionally verifies prime-power `X_9` with `|Aut(X_9)| = 720` and `X_13` with `|Aut(X_13)| = 1092`).
   - Certifies 6 explicit cubic non-Cayley `PSL_2(11)`, `PSL_2(13)`, and `PSL_2(17)` coset graphs with explicit Hamilton cycles and `D_{2m}` non-abelian covering tree-switching (distinct from `results/21_lovasz_360_noncayley_and_tutte_shore15_audit` on order-360 `M_10` coset graphs).

## Primary & Secondary References

- A. Novikov et al., "AlphaEvolve: A coding agent for scientific and algorithmic discovery," `arXiv:2506.13131` (2025-06-16), DOI: `10.48550/arXiv.2506.13131` (complex rank-48 `<4, 4, 4>` scheme).
- J.-G. Dumas, C. Pernet, and A. Sedoglavic, "A non-commutative algorithm for multiplying 4x4 matrices using 48 non-complex multiplications," `arXiv:2506.13242` (v1 2025-06-16, v7 2026-07-27), DOI: `10.48550/arXiv.2506.13242` (`DPS48`; follow-ups `arXiv:2603.18699`, `arXiv:2609.12027`; table `fmm.univ-lille.fr/4x4x4.html`).
- A. Fawzi et al., *Nature* 610(7930):47-53 (2022), DOI: `10.1038/s41586-022-05172-4` (AlphaTensor `AT47` over `F_2`); M. Kauers and J. Moosbauer, `arXiv:2212.01175` (2022), DOI: `10.48550/arXiv.2212.01175`.
- K. Crick, `Keven-Crick/dps48-parity-obstruction-lean4` (2026-12-18T15:27:06Z, `delta_sec = -327,549 s`), Zenodo DOI: `10.5281/zenodo.25389447`.
- L. Lovasz, "Problem 11," in *Combinatorial Structures and their Applications (Proc. Calgary Internat. Conf., 1969)*, Gordon and Breach, New York (1970), p. 497.
- B. Alspach and E. Dobson, "On automorphism groups of graph truncations," *Ars Math. Contemp.* 8(1):215-223 (2015), DOI: `10.26493/1855-3974.665.4b6`; H. H. Glover and D. Marusic, *J. Eur. Math. Soc.* 9:775-787 (2007), DOI: `10.4171/jems/96`.

## Scope and Honest Boundaries

All three scripts run deterministically with zero floating-point arithmetic and zero `ast.Div`. Neither a 47-term complex `4x4` scheme nor a rank lower bound of 48 is claimed; the unrestricted Lovasz Conjecture remains open.

## Verification Artifacts

- `verify_source16_cut_bound_and_dps6_fullrank.py` (28,039 B, SHA-256 `e0f07b9d445a7cae...`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_source16_cut_bound_and_dps6_fullrank.py`)
- `verify_lovasz_paley_port_noncayley_family.py` (36,811 B, SHA-256 `07a5180c40e322b0...`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_lovasz_paley_port_noncayley_family.py`, primes `13 <= p <= 257`)
- `verify_source16_lovasz_cleanroom_audit.py` (81,039 B, SHA-256 `1a46f01d23250c61...`) -- Zero-float clean-room Python 3.9+ audit (`python3 -B -S verify_source16_lovasz_cleanroom_audit.py`, 30/30 mutations, incl. `X_9` and `X_13`)

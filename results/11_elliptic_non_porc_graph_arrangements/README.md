# Disproof of Fixed-Characteristic PORC for q-Deformed Graphic Arrangements via Elliptic Curve Coding

- **Target Problem**: Tongyu Nian (arXiv:2612.27943v1) Section 8 Questions (1) and (2)
- **Classification**: Open Problem (Complete Disproof of Question 8(2) Fixed-Characteristic PORC; Clique-Gluing and Suspension Preservation Operations for Question 8(1))
- **Formal Verification**: Lean 4.34.1 pure Init projective-coding and Gaussian-Vandermonde non-PORC core (24 modules, 423 decls, 291 theorems, 0 custom axioms) + orbit-circuit Python replay
- **Initial Timestamp**: 2026-12-22T00:58:50Z (commit `0e6ccb255ca0`, Unix `1797901130`)

## Summary

Addressing Section 8 of Tongyu Nian, *On the Polynomiality of Characteristic Polynomials of q-Deformations* (`arXiv:2612.27943v1`), this entry unconditionally answers Question 8(2) in the negative: for prime `p = 5`, it encodes the smooth elliptic curve `E: Y^2 Z = X^3 - X Z^2` via a 26-point projective incidence configuration into a single `K_4`-free simple graph `G_E` whose `T = q^3` specialization `(q - 1)^|V| |PGL_3(F_q)| (#E(F_q) - 1)` for `q = 5^k` exhibits Frobenius trace `(-1 + 2i)^k + (-1 - 2i)^k` and therefore fails to be a polynomial in `5^k` on every arithmetic progression `k equiv r (mod m)` (`m >= 1`). For Question 8(1), it establishes clique-sum gluing and iterated-cone preservation theorems for `q`-deformed graphic arrangement counting functions.

## Scope and Honest Boundaries

1. **Question 8(1) vs. Question 8(2) Scope**: Question 8(2) (whether for every fixed graph `G` and prime `p` there exists `m >= 1` making `chi(A_G^{p^k}, T)` polynomial in `p^k` and `T` on each residue class `k mod m`, and whether point-line configurations attached to elliptic curves over `F_{p^k}` break PORC) is completely resolved. For Question 8(1), clique-gluing and iterated suspension provide structural operations preserving/controlling polynomiality, whereas a complete necessary-and-sufficient graph-theoretic characterization of all polynomiality graphs remains open.
2. **Lean 4 Core vs. Orbit-Circuit Descriptor Replay and Arrangement Bridge**: As documented in `EllipticNonPORCCore_Lean4/README.md`, pure-Init Lean 4.34.1 proves `K_4`-freeness of the gadget blocks (`CB13.all_K4_free`), clique-sum and cone identities (`CB13.clique_sum_gluing`, `CB13.cone_identity`), Gaussian-integer Frobenius factorization `(1 + 2i)(1 - 2i) = 5` and non-divisibility (`CB13.no_five_factors`), and finite-difference / Vandermonde exclusion of polynomiality on arbitrary arithmetic progressions (`CB13.no_polynomial_AP`, `CB13.vandermonde`). Characteristic-polynomial coefficients `chi(A_{G_E}^q, T)`, the geometric bijection from `T = q^3` arrangement complement points to projective realizations of `K_4`-free graphs, and full materialization of the 58-digit graph `G_E` (`5835743019617304772628585479388377371220158577275157086208` vertices; verified via 143 degree groups and 6,149 orbit-circuit coefficient weights in `python/verify_an internal pre-publication audit identifier.py`) lie outside the Lean 4 declarations. See companion sibling `results/10_graphic_monomial_q_deformation` for `arXiv:2612.28574v1`.

## Verification Artifacts

- `EllipticNonPORCCore_Lean4.tar.gz` (30,076 B, SHA-256 `e3957b25ed0a890c9acc93fd2bece0f4718e440b200947373b28ed0a5ea70318`) -- Pure-Init Lean 4.34.1 core and standalone Python orbit-circuit verifier (`python -B -S python/verify_an internal pre-publication audit identifier.py`).

## References

1. Tongyu Nian, *On the Polynomiality of Characteristic Polynomials of q-Deformations*, preprint (17 Dec 2026), `arXiv:2612.27943v1` [math.CO], https://arxiv.org/abs/2612.27943v1 (Section 8, Questions (1)-(2)).
2. Tongyu Nian, Shuhei Tsujie, Ryo Uchiumi, and Masahiko Yoshinaga, *q-Deformation of Chromatic Polynomials and Graphical Arrangements*, The Electronic Journal of Combinatorics **33** (2026), no. 3, Paper No. P3.63, DOI: `10.37236/14149` (`arXiv:2412.08290v2`).
3. David G. Glynn, *Rings of geometries II*, Journal of Combinatorial Theory, Series A **49** (1988), no. 1, 26-66, DOI: `10.1016/0097-3165(88)90027-1`.
4. Nathan Kaplan, Susie Kimport, Rachel Lawrence, Luke Peilen, and Max Weinreich, *Counting arcs in projective planes via Glynn's algorithm*, Journal of Geometry **108** (2017), no. 3, 1013-1029, DOI: `10.1007/s00022-017-0391-1`.
5. Peter Orlik and Hiroaki Terao, *Arrangements of Hyperplanes*, Grundlehren der mathematischen Wissenschaften, vol. 300, Springer-Verlag, Berlin, 1992, DOI: `10.1007/978-3-662-02772-1`.

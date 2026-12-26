# Numerically Flat Bundles on Projective Torus and Principal-Bundle GIT Quotients in Arbitrary Characteristic (arXiv:2612.41353v1, §1.2)

## Result Summary

Addressing the positive-characteristic essential-surjectivity question raised in Section 1.2 of
Arjun Paul, *On Numerically Flat Bundles on GIT Quotients* (`arXiv:2612.41353v1`), we establish
global exact tensor equivalence `r^natural : NF(Q) -> NF(X)` (and isomorphism of `S`-fundamental
group schemes `pi_1^S(X) -> pi_1^S(Q)`) in arbitrary characteristic for:

1. **Main Theorem (Theorem 1(1) — Arbitrary-Dimension Torus Quotients):** Every projective GIT
   quotient `q : U -> Q = X //_L T` of a smooth projective variety `X` by a torus `T` with
   `U != empty`, with **no smoothness assumption on `Q`**, **no reducedness/freeness assumption on
   stabilizers** (allowing infinitesimal `mu_p` stabilizers), and **no codimension bound on the
   unstable locus `X \ U`**. The proof combines bounded parallel transport on normalized projective
   action graphs, schematic trivialization of stabilizers via the quotient torus `T / T_x`,
   weight-zero frame lifting over singular affine charts, and DVR polyhedral semistable replacement
   extending the generic comparison isomorphism and its inverse across all unstable divisors.
2. **Main Theorem (Theorem 1(2) — Principal-Bundle Quotients):** Every connected reductive GIT
   quotient whose semistable quotient `q : U -> Q` is an fppf `G`-torsor (using strict henselian
   DVR sections for replacement).
3. **Applications and Honest Scope Boundaries:**
   - **Proposition 2:** Self-contained Artin-thickening proof that any connected reductive `G` acts
     trivially on the full (possibly nonreduced) numerically trivial Picard scheme `Pic^tau_{X/k}`
     (with explicit attribution to birational `Pic^tau`-invariance in `hexagon:2612.00016v1`, Thm. A).
   - **Corollary 3:** Full equivalence for arbitrary connected reductive `G` when `dim X <= 2`
     (via birational ruledness, cf. Brion 2021 Cor. 3 / Rem. 5.2(iii), Weil extension, and Luroth).
   - **Proposition 4:** Descent of all Albanese, finite-etale (Biswas–Hogadi–Parameswaran), and
     prime-to-`p` Neron–Severi rank-one bundles, isolating a potential `p`-primary Neron–Severi
     obstruction. The unrestricted higher-dimensional non-torus, non-torsor question in positive
     characteristic remains open.

## Files

- `proof_paul_2612_41353_charp_git_nf.md`: Complete, self-contained English proof incorporating
  all referee attributions and precision clarifications.
- `verify_paul_2612_41353_charp_git_nf.py`: Pure Python 3.9 standard-library, zero-float finite
  witness and 22-mutant physical source mutation suite (verified in both `python -B -S` and
  `python -B -S -O`).

## Reproduction

```bash
python -B -S verify_paul_2612_41353_charp_git_nf.py
python -B -S -O verify_paul_2612_41353_charp_git_nf.py
python -B -S verify_paul_2612_41353_charp_git_nf.py --mutate
python -B -S -O verify_paul_2612_41353_charp_git_nf.py --mutate
```

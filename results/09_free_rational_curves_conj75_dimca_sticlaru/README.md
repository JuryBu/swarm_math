# Resolution of Sticlaru's Free Rational Curves Conjecture 7.5 and the Even-Degree C_{2k} Subfamily of Dimca-Sticlaru Conjecture 4.5

- **Target Problem**: Gabriel Sticlaru (arXiv:2612.21035v1) Section 7.2 Conjecture 7.5; Alexandru Dimca and Gabriel Sticlaru (arXiv:1504.01242v4 / Math. Res. Lett. 24 (2017), 1023-1042) Conjecture 4.5 (Proposition 4(i) subfamily C_{2k})
- **Classification**: Open Problem (Sticlaru Conjecture 7.5 Completely Solved; Proposition 4(i) Subfamily of Dimca-Sticlaru Conjecture 4.5 Solved)
- **Formal Verification**: Lean 4.34.1 pure Init commutative-ring syzygy and Saito-determinant core (20 modules, 552 lines, 240 decls, 128 theorems, 0 custom axioms)
- **Initial Timestamp**: 2026-12-22T00:58:50Z (commit `0e6ccb255ca0`, Unix `1797901130`)

## Summary

Proves Conjecture 7.5 of Gabriel Sticlaru (`arXiv:2612.21035v1`, Section 7.2) for the rational plane curve family `C_{a,b}: f(x,y,z) = y z^{ab-1} - (x z^{a-1} - y^a)^b = 0` across all integers `a >= 2, b >= 2`: for `b >= 3`, `C_{a,b}` is free with exponents `(a, ab - 1 - a)` (implying the unconditional Tjurina-deficit equality `mu - tau = 2b - 5` in Proposition 7.6 for `a = 2, b >= 3`), and for `b = 2`, `C_{a,2}` is nearly free with exponents `(a, a, a)` and unique minimal syzygy relation `z T_y - y T_z = d(q + a - 1) x rho`. Under cyclic coordinate permutation `f_{2,b}(z, x, y) = -((z y - x^2)^b - x y^{2b-1})`, the slice `a = 2, b >= 3` settles the `Proposition 4(i)` unicuspidal even-degree subfamily `C_{2k}` (`k = b >= 3`) of Conjecture 4.5 in Dimca and Sticlaru (*Math. Res. Lett.* **24** (2017), 1023-1042; `arXiv:1504.01242v4`).

## Scope and Honest Boundaries

1. **Exact Scope on Dimca-Sticlaru (2017) Conjecture 4.5**: Conjecture 4.5 (`conj40`) of Dimca and Sticlaru (2017) covers four rational cuspidal curve families (`Proposition 2(i)`, `Proposition 3`, `Proposition 4(i)`, and the Fibonacci family `Proposition 4(ii)`). The projective equivalence `a = 2, b >= 3` resolves **only** the `Proposition 4(i)` subfamily `C_{2k}: (z y - x^2)^k - x y^{2k-1} = 0` (`k >= 3`); the remaining three families of Conjecture 4.5 are not addressed here.
2. **Lean 4 Core vs. Characteristic-Zero Geometric Bridge**: As detailed in `FreeRationalCurveConj75Core_Lean4/README.md`, the pure-Init Lean 4.34.1 core verifies the formal polynomial derivatives, Euler identity, division-free Jacobian syzygies `rho, sigma` (`b >= 3`), cross-product cofactor `rho x sigma = q^2 grad(f)`, Saito determinant `det(E, rho, sigma) = d q^2 f`, boundary syzygies `rho, T_y, T_z` with relation `z T_y - y T_z = D_0 x rho` (`b = 2`), and projective transport to `-DS(b; x, y, z)` over arbitrary commutative rings `R`. The geometric passage over `C[x,y,z]` (irreducibility/reducedness of `f`, coprimality `gcd(grad f) = gcd(rho) = 1`, Saito's freeness theorem in characteristic 0, Cech local cohomology `H^1_m(M(f))_{3a-3}` for near-freeness at `b = 2`, and the Milnor/Tjurina interpretation of Proposition 7.6) is established by the accompanying analytic argument rather than Mathlib scheme/cohomology declarations.

## Verification Artifacts

- `FreeRationalCurveConj75Core_Lean4.tar.gz` (21,260 B, SHA-256 `8be5988eb36008e87339e433556049578d9440bb162f3927aa3b5aea6d44f36b`) -- Pure-Init Lean 4.34.1 core and standalone integer polynomial verifier (`python -B -S python/verify_free_curve_conj75_core.py`).

## References

1. Gabriel Sticlaru, *Maximal Tjurina line arrangements: pencils, direction hubs and the Dimca--Sticlaru conjecture for d - r <= 40*, preprint (13 Dec 2026), `arXiv:2612.21035v1` [math.AG], https://arxiv.org/abs/2612.21035v1 (Section 7.2, Proposition 7.4, Conjecture 7.5, and Proposition 7.6).
2. Alexandru Dimca and Gabriel Sticlaru, *Free divisors and rational cuspidal plane curves*, Mathematical Research Letters **24** (2017), no. 4, 1023-1042, DOI: `10.4310/mrl.2017.v24.n4.a5` (`arXiv:1504.01242v4`, Section 4, Proposition 4(i) and Conjecture 4.5).
3. Alexandru Dimca and Gabriel Sticlaru, *Free and Nearly Free Curves vs. Rational Cuspidal Plane Curves*, Publications of the Research Institute for Mathematical Sciences **54** (2018), no. 1, 163-179, DOI: `10.4171/prims/54-1-6` (`arXiv:1505.00666v3`).
4. Alexandru Dimca and Gabriel Sticlaru, *On the Freeness of Rational Cuspidal Plane Curves*, Moscow Mathematical Journal **18** (2018), no. 4, 659-666, DOI: `10.17323/1609-4514-2018-18-4-659-666` (`arXiv:1802.06688v2`).
5. Kyoji Saito, *Theory of logarithmic differential forms and logarithmic vector fields*, Journal of the Faculty of Science, the University of Tokyo, Section IA, Mathematics **27** (1980), no. 2, 265-291.

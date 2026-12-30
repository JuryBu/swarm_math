# Francone Conjecture 1.0.3: Exact Signs in Generalized Spherical-Minor Identities and the \((E_6, F_4)\) Counterexample

## Problem Statement

Luca Francone (*Journal of Pure and Applied Algebra* **229**(7), 107989 (2025), DOI `10.1016/j.jpaa.2025.107989`, `arXiv:2407.15114v2`, **Conjecture 1.0.3**; also Conjecture 11.0.4 of his doctoral thesis) established fundamental quadratic identities (Theorem 1.0.2) among generalized spherical minors for minimal-rank spherical pairs \((G, \widehat{G})\) with a sign coefficient \(\epsilon_b \in \{\pm 1\}\) for each free generator \(b\) of the spherical dominant-weight monoid, and conjectured that \(\epsilon_b = (-1)^{|U_b|}\) universally.

## Main Results

- **Disproof of Conjecture 1.0.3 at \((E_6, F_4)\) (`manuscript.md`)**: Under Francone's exact compatible pinnings, positive systems, and representatives in `arXiv:2407.15114v2` §§4.2–4.7 (with no rescaling of minors), the two fundamental spherical generators for \((E_6, F_4)\) have opposite signs despite both having \(|U_b| = 5\):
  - \(b = \varpi_1\): \(\epsilon_{\varpi_1} = -1 = (-1)^5\);
  - \(b = \varpi_6\): \(\epsilon_{\varpi_6} = +1 \neq (-1)^5 = -1\).
  Theorem 1.0.2 itself remains completely unaffected.
- **Complete exact sign table across all minimal-rank spherical pairs**:
  - \((H \times H, H)\) diagonal: \(|U_b| = 2\), \(\epsilon_b = +1\) (via pullback of Fomin–Zelevinsky Theorem 1.17);
  - \((\mathrm{SL}_{2n}, \mathrm{Sp}_{2n})\) (\(n \ge 2\), \(b = \varpi_{2k}\), \(1 \le k < n\)): \(|U_b| = 3\), \(\epsilon_b = -1\);
  - \((\mathrm{Spin}_{2n}, \mathrm{Spin}_{2n-1})\) (\(n \ge 4\), \(b = \varpi_1\)): \(|U_b| = n\), \(\epsilon_b = (-1)^n\);
  - \((\mathrm{Spin}_7, G_2)\) (\(b = \varpi_3\)): \(|U_b| = 4\), \(\epsilon_b = +1\);
  - \((E_6, F_4)\): \(\epsilon_{\varpi_1} = -1\), \(\epsilon_{\varpi_6} = +1\).
- **Two independent derivations & low-rank clarifications**: We derive the universal lift-comparison formula \(\epsilon_b = (-1)^{N(y, vh) + N(w, yh)}\) in Geck's minuscule basis (with Francone's convention \(t = -1\)), corroborate the \((E_6, F_4)\) counterexample directly from the folded raising operators on the 27-dimensional representation without comparing lifts, record the explicit \(D_3 \simeq A_3\) node correspondence for \((\mathrm{SO}_6, \mathrm{SO}_5)\), and prove why \((\mathrm{SO}_5, \mathrm{SO}_4)\) is not a minimal-rank pair.

## Verification

Two independent zero-shared-code Python 3.9+ standard-library verifiers check every sign, invariant functional, full quadratic identity, low-rank check, and physical mutant rejection:

```bash
python -B -S verify_spherical_minor_signs.py
python -B -S -O verify_spherical_minor_signs.py
python -B -S verify_spherical_minor_signs.py --mutate
python -B -S independent_verify_spherical_minor_signs.py
python -B -S -O independent_verify_spherical_minor_signs.py
python -B -S independent_verify_spherical_minor_signs.py --mutate
```

## Files

- `manuscript.md`: Complete proof of the exact sign classification across all minimal-rank spherical pairs, the \((E_6, F_4)\) \(\varpi_6\) counterexample to Conjecture 1.0.3, the direct 27-dimensional folded-operator check, and low-rank qualifications.
- `verify_spherical_minor_signs.py`: Primary minuscule weight-basis verifier covering \(A_3, A_5, A_7, D_3, D_4, D_5, B_3, E_6\), diagonal \(\mathrm{SL}_2\), excluded \(B_2/D_2\), and 33/33 single-line physical mutants killed.
- `independent_verify_spherical_minor_signs.py`: Independent zero-shared-code explicit integer matrix verifier constructing full \(27 \times 27\) Chevalley matrices for both \(E_6\) minuscule modules, checking Serre relations, computing exact `Fraction` RREF rank-26 folded nullspaces, evaluating full quadratic identities on a dense 22-factor nondegenerate \(E_6\) group element (every term nonzero at \(w=e\)), verifying infinite families \(A_{2n-1}/C_n\) (\(2 \le n \le 12\)), \(D_n/B_{n-1}\) (\(3 \le n \le 12\)), \(D_3 \simeq A_3\), and \(B_3/G_2\) \(8 \times 8\) spin matrices, and killing 24/24 single-line physical mutants.

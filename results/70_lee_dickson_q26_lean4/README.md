# K. S. Enoch Lee (arXiv:2609.10228v1) Question 26 - Complete Pure-Init Lean 4.34.1 Resolution

## Target Open Problem
- **Source**: K. S. Enoch Lee, *A note on generalized distributive sets of a finite Dickson nearfield*, `arXiv:2609.10228v1`, **Question 26** (with Definition 25 and Example 12 control).
- **Question**: In a finite Dickson near-field $DN(q, n)$ with kernel/distributivity subspace $D$ associated to an element $b$, is the fixed-subfield condition $B$ ($D = K_0$) equivalent to the existence of a primitive normal element in $D$?

## Complete Resolution Summary
We resolve **both interpretations (ambient-order `Aamb` and relative-order `Arel`)** in a completely self-contained, zero-custom-axiom pure-`Init` Lean 4.34.1 formalization (ZERO `Mathlib`, ZERO `sorry`, ZERO `native_decide`, ZERO `partial`, ZERO `._unsafe_rec`):

1. **Unconditional Disproof under Ambient-Order Definition 25 (`unconditional_counterexample`, `explicit_relative_primitive`, `exact_counts`)**:
   - In the explicit 6-dimensional finite Dickson near-field over $\mathbb{F}_7$ modulo $X^6 + X^4 + 5X^3 + 4X^2 + 6X + 3$ (with generator $g = \bar{X}$ of exact order $7^6 - 1 = 117,648$, full field laws, six-coset Dickson multiplication, associativity, left distributivity, and two-sided inverses all proved directly in the Lean kernel!), take $b = g^{26}$, yielding $(s, t, \mu) = (2, 4, 2)$.
   - The subspace $D = \{(r, 2t, 3t, 4t, t, t) : r, t \in \mathbb{F}_7\}$ has exact cardinality $49$ and equals the fixed subfield $K_0 = \operatorname{Fix}(x \mapsto x^{49})$ (so $B$ is **TRUE**).
   - Every nonzero element of $D$ satisfies $x^{48} = 1$, hence **no** element of $D$ can have ambient multiplicative order $117,648$ (so $A_{\mathrm{amb}}$ is **FALSE**, refuting $B \to A_{\mathrm{amb}}$ unconditionally without any external theorems!).
   - Simultaneously proves that $u = (0, 2, 3, 4, 1, 1) \in D$ has exact relative multiplicative order $48 = 7^2 - 1$ in the underlying field $\mathbb{F}_{7^6}^\times$ (matching Definition 25 / `Arel`; its twisted Dickson-nearfield multiplicative order is $12$) and complete Frobenius orbit $\{u, u^7\}$ forming an $\mathbb{F}_7$-basis of $D$ (`u_exactOrder48`, `explicit_relative_primitive`).
2. **Example 12 Non-Counterexample Control (`example12_control`)**:
   - At $b = g^{75073}$ ($1+b = g^{27850}$, $(s, t, \mu) = (1, 4, 1)$), $D$ also has 49 elements, yet $(0,0,6,5,1,1) \in D$ escapes $D$ under both Frobenius and squaring, so both $B$ and $A_{\mathrm{amb}}$ are **FALSE** (making $B \to A_{\mathrm{amb}}$ vacuously true, NOT a counterexample).
3. **Complete General Three-Row Truth Table & Relative-Order Equivalence (`TheoremA`, `three_rows`, `TheoremB`)**:
   - Establishes from first principles (including characteristic 2 without dividing by 2, freshman binomial law, monic root bound via synthetic division, and full Frobenius orbit bases) the complete trichotomy for general Dickson near-fields:
     - $\mu = n$: $A_{\mathrm{amb}} = \text{True}$, $B = \text{True}$, $B \to A_{\mathrm{amb}} = \text{True}$;
     - $\mu < n$ and $D = K_0$: $A_{\mathrm{amb}} = \text{False}$, $B = \text{True}$, $B \to A_{\mathrm{amb}} = \text{False}$;
     - $\mu < n$ and $D \ne K_0$: $A_{\mathrm{amb}} = \text{False}$, $B = \text{False}$, $B \to A_{\mathrm{amb}} = \text{True}$ (vacuous).
   - Under the relative-order interpretation, proves $A_{\mathrm{rel}} \leftrightarrow B$ (`TheoremB`, with the Lenstra-Schoof primitive normal basis existence theorem passed cleanly as an explicit hypothesis `T.LenstraSchoofPNB`, NEVER postulated as an axiom!).

## Formal Verification Summary
- **Toolchain**: Pinned `leanprover/lean4:v4.34.1`, `packages: []` (pure `Init` only; zero `Mathlib`, zero external dependencies).
- **Modules & Kernel Audit**: `18` pure-`Init` math modules + aggregator (`LeeDicksonQ26`), full cold `lake build` + `lake env leanchecker -v` replay (`18/18`), `PRE/POST SHA256SUMS.txt` (`26/26 bad=0`, manifest SHA-256 `f4330e98ab5b07d2`), `OwnerScan forbidden=0 indexed=478` (standard Lean core axioms only; ZERO custom axioms; ZERO `._unsafe_rec`), `2/2` private-axiom canaries, typed external consumer `rc=0` + false-contract `rc=1`, **`28/28` physical Lean source mutations rejected at intended declarations**, and independent Python cross-check + `6/6` `CheckError` controls.
- **Native Windows Bare CP936 Verification** (`PYTHONUTF8=0`, no `PYTHONIOENCODING`, no `ELAN_TOOLCHAIN`, `LEAN_NUM_THREADS=1`, Python 3.11.6):
  - `python -B -S tools/Accept.py`: `rc=0`, `97.422s`, `stdout=288 B` (SHA-256 `e5c6b2d7da3ecffa`), `stderr=0 B`, sentinel `LEE_DICKSON_Q26_VERIFIED`.
  - `python -B -S -O tools/Accept.py`: `rc=0`, `63.312s`, `stdout=288 B` (SHA-256 `e5c6b2d7da3ecffa`), `stderr=0 B`, **byte-for-byte identical**.
- **Standalone Zero-Float Python Verifier**: `verify_lee_dickson_q26.py` (3,260 B, SHA-256 `18ae9a1cbf932eb2...`) - dual-mode `-B -S` / `-B -S -O` byte-identical (`28 B`, SHA-256 `2e0e7aff4cd26926`, `stderr=0 B`, `0.047s / 0.047s`, `FIXED_TWO_EXAMPLES_VERIFIED`).

## Archived Files
- `LeeDicksonQ26_Lean4_corrected.tar.gz` (36,942 B, SHA-256 `75f84397766ebb94...`) - Extract into a fresh directory (`mkdir LeeDicksonQ26 && tar -xzf LeeDicksonQ26_Lean4_corrected.tar.gz -C LeeDicksonQ26`) and run `python -B -S tools/Accept.py`.
- `verify_lee_dickson_q26.py` (3,260 B, SHA-256 `18ae9a1cbf932eb2...`) - Standalone exact arithmetic verifier for both 6-dimensional examples (`python -B -S verify_lee_dickson_q26.py`).

## References
- K. S. Enoch Lee, "A note on generalized distributive sets of a finite Dickson nearfield", arXiv:2609.10228v1 [math.RA], 9 Sep 2026. https://arxiv.org/abs/2609.10228
- P. Djagba, "On the generalized distributive set of a finite nearfield", Journal of Algebra 542 (2020), 130-161. https://doi.org/10.1016/j.jalgebra.2019.09.020
- H. W. Lenstra, Jr. and R. J. Schoof, "Primitive normal bases for finite fields", Mathematics of Computation 48(177) (1987), 217-231. https://doi.org/10.1090/S0025-5718-1987-0866111-3
- T. E. Hull and A. R. Dobell, "Random Number Generators", SIAM Review 4(3) (1962), 230-254. https://doi.org/10.1137/1004061
- G. Pilz, Near-Rings: The Theory and Its Applications, 2nd ed., North-Holland, Amsterdam, 1983.

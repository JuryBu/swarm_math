# Berge-Fulkerson and Fan-Raspaud Labeled 5-Cut Shore Census (Orders 7..15) and Erdos Problem #699 Finite Krawtchouk Jet and Modular Patch Certificates

- **Target Problem**: Berge-Fulkerson and Fan-Raspaud Conjectures (5-Cut Snark Shores of Orders 7..15); Erdos Problem #699 (Common Prime Factors >= i of Binomial Coefficients C(n, i) and C(n, j), OEIS A399402)
- **Classification**: PARTIAL_OVERLAP (Substantial Prior External Literature on Both Targets: Hongmin Li 2026-11-08 and Eriksson 2026-12-21 on BF 5-Cuts; Chhoda 2026-10-07, trureturing 2026-09-29, Lee 2026-10-27, Jongsma Palomar 2026-12-14, Zining Li 2026-12-18, and Martini 2026-12-20 on Erdos #699)
- **Formal Verification**: Zero-float deterministic Python 3.9+ finite census and finite-certificate replay verifiers (no mechanical proof of infinite asymptotic bounds)
- **Initial Timestamp**: 2026-12-22T07:19:14Z (commit `0ae39092d9f2aa6c0d050bf6246c79a9342b31ac`)

## Summary

1. **Berge-Fulkerson and Fan-Raspaud Labeled 5-Cut Shore Census**: `verify_berge_fulkerson_fan_raspaud_5cut.py` constructs the column-labeled 5-cut odd-mask universes (`56` masks for Berge-Fulkerson, `380` masks for Fan-Raspaud) and exhaustively checks that all `3,294` local 5-robust shores of odd orders `7, 9, 11, 13, 15` reduce to 5-vertex caps in minimal cyclically 5-edge-connected Berge-Fulkerson counterexamples (while recording that the order-5 cycle shore `C_5` is not reducible), and certifies `11/13/15`-vertex forbidden local configurations for Fan-Raspaud via bridge-tree compatibility and 6 connected repair caps.
2. **Erdos Problem #699 Finite Krawtchouk and Modular Certificates**: `verify_erdos699_double_sided_transfer.py` replays exact finite polynomial/Krawtchouk Taylor-vanishing certificates at indices `i in {8, 14, 20}` (`90, 99, 204` vanishing coefficients), checks `118,141` direct upper-patch triples, and verifies `481,855` bounded-quarter modular candidates (confirming the sole V-survivor `(n, i, j) = (16, 3, 7)` has `gcd(560, 11440) = 80` with prime factor `5 >= 3`).
3. **Clean-Room Independent Audit**: `verify_bf_fr_and_erdos699_cleanroom_audit.py` independently re-verifies the finite 5-cut shore census and the finite Krawtchouk/patch certificates with `20/20` live destructive source-mutation controls.

## Scope and Honest Boundaries

1. **Finite Certificate Scope on Erdos #699 (Correction of Asymptotic Overclaim)**: As stated explicitly on line 1 of `verify_erdos699_double_sided_transfer.py` (`"Exact replay of finite certificates, not a search proof of infinite bounds"`), the scripts in this directory do **not** mechanically prove infinite or asymptotic prime-gap deductions (such as `h < 2^(-30) n^(1/3)`, `h <= c*sqrt(n)`, `4n >= j^2` for all n, or `n >= C*j^(2-alpha)`). Only the finite polynomial identities and finite modular/gcd patches are machine-verified here.
2. **Extensive Prior External Work (`PARTIAL_OVERLAP`)**:
   - **Erdos #699**: Prior external deposits include `the-omega-institute/trureturing` (`Erdos699AdjacentCores` / `Erdos699DenominatorGap`, 2026-09-29, `-7,246,914 s`), Adhiraj Chhoda (`10.5281/zenodo.23217290`, 2026-10-07, `-6,510,964 s`, claiming a proof for every `i >= 10`, which covers `i = 14, 20`), Paul J. Lee (`Paulee314/erdos699`, `10.5281/zenodo.25306666`, 2026-10-27, `-4,857,091 s`, exhaustive verification to `n <= 2.2 * 10^12` and `j <= 4 * 10^9`), `lefttosolve2/open-math-agents` (`Erdos699.erdos_699.R1.H1`, 2026-11-28), Yi Yu (`10.5281/zenodo.24733268`, 2026-12-01), Jonathan Agustin (`10.5281/zenodo.25121503`, 2026-12-12), Edwin Jongsma (`PALOMAR-2026-12-14-000063`, 2026-12-14, `-652,206 s`, 15 Lean 4 partial theorems), Zining Li (`10.5281/zenodo.25341167`, 2026-12-18, `-365,533 s`, exhaustive verification to `N <= 2 * 10^10` and `j_min >= 1,371,245`), and Nicolas Fernando Martini (`rolottr/erdos-699-binomial-gcd`, 2026-12-20, `-145,635 s`, 30 Lean 4 theorems including central band and `i = 3` cubic families).
   - **Berge-Fulkerson 5-Cuts**: Prior external work by Hongmin Li (`10.5281/zenodo.24054912`, 2026-11-08, `-3,774,174 s`) eliminated 9 of the 13 Macajova-Mazzuoccolo-Tabarelli cycle-separating 5-cut boundary-type pairs across all orders, and Lluis Eriksson (`AIRR ARR-2026-3EAXQC0AB980Y8PK`, 2026-12-21, `-112,754 s`) established transfer-matrix and 2/3-cut gluing closures.
3. **Open Conjectures**: The full Berge-Fulkerson, Fan-Raspaud, and Erdos #699 conjectures remain open.

## Verification Artifacts

- `verify_berge_fulkerson_fan_raspaud_5cut.py` (`28,425` B, SHA-256 `77e55d3589cdce95c9096bd14d88adb76b2f251deef393cd0ae13d1173d886ae`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_berge_fulkerson_fan_raspaud_5cut.py`)
- `verify_erdos699_double_sided_transfer.py` (`22,253` B, SHA-256 `7c9cf28d4428043bc0922f1eefa0589ab8db7c97af2dd7dfe92dea7d1b6fbb71`) -- Zero-float deterministic Python 3.9+ finite-certificate verifier (`python3 -B -S verify_erdos699_double_sided_transfer.py`)
- `verify_bf_fr_and_erdos699_cleanroom_audit.py` (`74,837` B, SHA-256 `23b4c8536faefcc2a99721292b53921f2cbab01bb7c907d139ecc90ae0c76184`) -- Zero-float deterministic Python 3.9+ clean-room verifier (`python3 -B -S verify_bf_fr_and_erdos699_cleanroom_audit.py`)

## References

1. Delbert R. Fulkerson, *Blocking and anti-blocking pairs of polyhedra*, Mathematical Programming 1(1) (1971), 168-194. https://doi.org/10.1007/bf01584085
2. Paul D. Seymour, *On Multi-Colourings of Cubic Graphs, and Conjectures of Fulkerson and Tutte*, Proceedings of the London Mathematical Society s3-38(3) (1979), 423-460. https://doi.org/10.1112/plms/s3-38.3.423
3. Genghua Fan and Andre Raspaud, *Fulkerson's Conjecture and Circuit Covers*, Journal of Combinatorial Theory, Series B 61(1) (1994), 133-138. https://doi.org/10.1006/jctb.1994.1039
4. Edita Macajova and Giuseppe Mazzuoccolo, *Reduction of the Berge-Fulkerson conjecture to cyclically 5-edge-connected snarks*, Proceedings of the American Mathematical Society 148(11) (2020), 4645-4652. https://doi.org/10.1090/proc/15057
5. Hongmin Li, *Route-coherent Kempe closure and cycle-separating 5-cuts in a minimum counterexample to the Berge-Fulkerson conjecture*, Zenodo preprint (2026-11-08). https://doi.org/10.5281/zenodo.24054912
6. Paul Erdos and George Szekeres, *Some number theoretic problems on binomial coefficients*, Acta Arithmetica 34(1) (1978), 1-9. https://doi.org/10.4064/aa-34-1-1-9
7. Adhiraj Chhoda, *A gcd problem of Erdos and Szekeres for binomial coefficients: every index i >= 10*, Zenodo preprint (2026-10-07). https://doi.org/10.5281/zenodo.23217290
8. Paul J. Lee, *Erdos Problem #699: no counterexample below 2.2 x 10^12, and none with j <= 4 x 10^9*, Zenodo / GitHub (2026). https://doi.org/10.5281/zenodo.25306666
9. Edwin Jongsma, *Erdos Problem #699 -- Verified Partial Results in Lean 4*, Palomar Registry `PALOMAR-2026-12-14-000063` (2026-12-14). https://github.com/dionyziuz/erdos699-palomar
10. Zining Li, *Computational and Formal Advances on the Erdos-Szekeres Binomial GCD Conjecture (Erdos Problem #699)*, Zenodo preprint (2026-12-18). https://doi.org/10.5281/zenodo.25341167

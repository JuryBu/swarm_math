# Tatiana Gateva-Ivanova & Violeta N. Ivanova-Rohling (arXiv:2612.33450v1) Open Question 2.3 — Complete Pure-Init Lean 4.34.1 Disproof

## Target Open Problem
- **Source**: Tatiana Gateva-Ivanova and Violeta N. Ivanova-Rohling, *Algebras defined by Lyndon words and Artin-Schelter regularity II* (`arXiv:2612.33450v1`, 20 Dec 2026), **Open Question 2.3** (Section 2, lines 996-998 of primary TeX).
- **Question**: For a connected set $N$ of Lyndon words satisfying conditions (C1)-(C3) with associated minimal forbidden word antichain $W$, if an atom $\ell \in N$ shares the exact same multidegree as a genuine 2-chain overlap $w$, must the Lie ambiguity associated to that overlap fail to resolve strictly downward under the Gröbner-Shirshov relation (1.9)? (Theorem 2.1 proves resolvability/obstruction bounds up to 8 atoms.)

## Complete Resolution Summary
Completely formalized in a self-contained, zero-custom-axiom pure-`Init` Lean 4.34.1 project (`packages: []`, ZERO `Mathlib`, ZERO `sorry`, ZERO `native_decide`, ZERO `partial`, ZERO `._unsafe_rec`), refuting Open Question 2.3 unconditionally via **two independent explicit counterexamples** (a sharper **3-letter, 9-atom** counterexample directly adjacent to Theorem 2.1's 8-atom threshold, plus a **4-letter, 11-atom** counterexample), with every infinite-length condition, overlap certificate, all-degree associative confluence, Lie quotient table, linear independence, and degree-3 negative control proved directly in the Lean kernel:

1. **Two Independent Kernel Refutations (`Three.refutes`, `Four.refutes`, `Gateva.all_lengths_C3`)**:
   - **3-letter 9-atom counterexample** ($a < b < c$, atoms by degree `3, 3, 2, 1`, `14` forbidden words, `46` pre-chains / `38` true 2-chains): overlap `aacb` shares exact multidegree `(2, 1, 1)` with atom `aabc`, yet its Lie ambiguity resolves directly to `[abac]`, a strictly smaller forbidden word (`Three.witness_resolves`, `Three.refutes`).
   - **4-letter 11-atom counterexample** ($x < y < z < t$, atoms by degree `4, 4, 2, 1`, `22` forbidden words, `94` pre-chains / `78` true 2-chains): overlap `xyzt` shares exact multidegree `(1, 1, 1, 1)` with atom `xzyt`, yet its Lie ambiguity resolves strictly downward to `[xytz] + [xtyz]` with `xtyz < xytz < xyzt` (`Four.witness_resolves`, `Four.refutes`).
   - **Arbitrary-length C1-C3 & Connectivity (`Gateva.all_lengths_C3`)**: Proved unconditionally for words of **all** lengths (never substituting bounded enumeration up to length 8 for the universal theorem).

2. **All-Degree Associative Confluence, Quotient Tables, Independence & Negative Control**:
   - **Strict (1.9) Lie Certificates (`Three/Four.allOverlapCertificates`)**: Exhaustively covers all `46` pre-chains (`38` true, `234`/`167` marked bracket-tree terms) and `94` pre-chains (`78` true, `399`/`282` terms) against the kernel-computed overlap list.
   - **All-Degree Associative Confluence (`Three.associative_confluence`, `Four.associative_confluence`)**: Full Newman/diamond confluence across **all** degrees using `3,125` and `5,341` strictly lower associative context certificates plus arbitrary-position overlap/disjoint/containment classification (`Position`, `Normal`).
   - **Explicit Lie Quotient Tables & Dual-Functional Linear Independence (`Three/Four.quotient_products`, `Three/Four.independent`)**: All `81` and `121` bracket table entries certified modulo the homogeneous Lie ideal (`136` and `174` marked corrections), `729` and `1,331` ordered Jacobi triples verified, and integer linear independence of the `9` and `11` standard atoms proved via explicit dual linear functionals annihilating all relation contexts.
   - **Degree-3 Negative Control (`Control.ideal`, `Control.no_lower_resolution`)**: On $N = \{a, b, c, ac, acb\}$, proves `[acb]` belongs to the generated ideal yet admits no strictly lower marked resolution, cleanly separating ideal membership from Gröbner-Shirshov resolvability.

## Native Bare Windows Verification & Reproducibility
- **Archive**: `GatevaLyndonQ23_Lean4-final-v2.tar.gz` (`118,954` bytes, SHA-256 `618ee101924a2db4fddc4a79d297bdeaaa0c1def9efe44174e23f617b715a0d3`, `101` files, `SHA256SUMS.txt` `100/100 bad = 0`, `90` business modules + `Gateva` aggregator = `91` modules).
- **Companion Standalone Verifier**: `verify_gateva_lyndon_q23.py` (`2,669` bytes, SHA-256 `9d9ffaba12248bc7165231957bc8fdb9c2e66a2174a5257c116f917d64d27042`).
- **Native Bare Windows Verification (`CP936`, Python `3.11.6`, `PYTHONUTF8=0`, unset `PYTHONIOENCODING` & `ELAN_TOOLCHAIN`, `LEAN_NUM_THREADS=1`, Lean `4.34.1`, strict serial)**:
  - `tools/Accept.py` dual-mode (`-B -S` / `-B -S -O`): `272.5s` / `268.3s`, `rc = 0`, `stderr = 0 B`, byte-identical `452 B` stdout (SHA-256 `cd2bf8fad1880a32`);
  - Isolated `verify_gateva_lyndon_q23.py` (internally executing both `-B -S` and `-B -S -O` serially and verifying `MODES_MATCH`): `539.4s`, `rc = 0`, `stderr = 0 B`, **`541 B` stdout (SHA-256 `b04575cde1f3968b`, cross-platform byte-identical to Linux!)**.
  - `PRE/POST SHA256SUMS.txt`: `100/100 bad = 0` (`84ec24a5241253d7`).
  - `lake build` (`0` warnings) & `leanchecker`: `91/91` modules replayed.
  - `OwnerScan`: `90` owners, `4,881` declarations (`1,236` private, `1,419` generated, `forbidden = 0`); standard Lean core axiom union `{Classical.choice, Quot.sound, propext}`; `2/2` private-axiom canaries caught.
  - External typed consumer: `rc = 0`; false-contract control: `rc = 1`; `34/34` physical Lean source mutations + `13/13` Python mutations rejected at intended checks.
  - Completion sentinel: `GATEVA_LYNDON_Q23_VERIFIED`.

```bash
python -B -S verify_gateva_lyndon_q23.py
python -B -S verify_gateva_lyndon_q23.py --finite-only
```

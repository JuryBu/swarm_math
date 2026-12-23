# Gil, Liang, Odetola & Weiner (arXiv:2609.01562v1) Conjecture 7.4 — Complete Unconditional Pure-Init Lean 4.34.1 Resolution

## Target Open Problem
- **Source**: Juan Gil, Zhenni Liang, Ayodeji Odetola, and Michael Weiner, *Traffic on a grid*, `arXiv:2609.01562v1`, Section 7, **Conjecture 7.4** (also indexed on `Lean4Human` and `IsItSolved` `IIS-L-23527`).
- **Question**: In the $n \times n$ northeast lattice grid with a single anti-diagonal obstruction $B = (a, n - a)$ ($0 < a < n$), determine the exact threshold $n_0$ such that for every $n \ge n_0$ and every anti-diagonal obstruction $B$, the unique grid points maximizing traffic $f_B(A)$ are the two boundary corners $(1, 1)$ and $(n - 1, n - 1)$ (conjectured threshold: $n \ge 496$, with failure at $n = 495$).

## Complete Resolution Summary
We prove **Conjecture 7.4 unconditionally for all $n \ge 496$ and all $0 < a < n$**, together with **exact sharpness at $n = 495$**, in a completely self-contained, zero-transcendental pure-`Init` Lean 4.34.1 formalization (ZERO `Mathlib`, ZERO `sorry`, ZERO custom axioms, ZERO external black-box hypotheses):

1. **First-Principles Grid Walk Semantics & Signed Propositions 7.1–7.2**:
   - Defines exact inductive northeast grid walks (`Gil.Walk`), proves completeness and duplicate-freeness of enumeration, exact comparable-pair path factorization, reflection symmetry, and the signed interior monotonicity properties for all $n \ge 2$.
2. **Direct Strict Off-Candidate Exclusion (`4/5` vs `9/10` Gap)**:
   - Proves directly in integer arithmetic that every off-candidate grid point $A \notin \{(1,1), (n-1,n-1)\}$ on non-central layers obeys $f_B(A) < \frac{4}{5} f(1,1) < \frac{9}{10} f(1,1) < f_B(1,1)$, establishing strict exclusivity rather than mere existence of a maximizer.
3. **Zero-Transcendental Scalar Proof Across All $n \ge 496$**:
   - **Finite Window ($496 \le n \le 2999$)**: Exact Pascal recursion, exact integer division, and unimodal peak stopping bridge certified directly in the Lean 4 kernel (`2,187,244` full-row points cross-checked in Python, closest non-corner pair at $(497, 241)$).
   - **Infinite Tail ($n \ge 3000$)**: Parity-generic centered product induction, common-denominator integer rescaling, and explicit rational sum-of-squares (SOS) positivity certificate (ZERO `exp`, `log`, or Stirling approximations!).
4. **Main Exclusivity Theorem & Exact Sharpness at $n = 495$**:
   - `conjecture_7_4_all_n_ge_496` & `maximizing_iff`: For every $n \ge 496$ and every anti-diagonal obstruction $(a, n-a)$ ($0 < a < n$), the maximizing set on the grid is **exactly** $\{(1,1), (n-1,n-1)\}$.
   - `conjecture_7_4_sharp_at_495`: Against the exact same traffic function, $n = 495$ with obstruction $(240, 255)$ strictly beats $(1, 1)$, certifying $n_0 = 496$ is sharp.

## Independent Verification & Native Windows Reproducibility
- **Pure-Init Lean 4.34.1 Archive**: `GilGridTrafficConj74_Lean4.tar.gz` (26,930 B, SHA-256 `1b43f86e0c893def...`) — 13 Lean modules, 21 manifest-tracked files (`PRE/POST SHA256SUMS.txt 21/21 bad=0`), `OwnerScan forbidden=0` across `188` roots (standard Lean core axioms only: `Classical.choice`, `Quot.sound`, `propext`; ZERO custom axioms), external typed consumer PASS + false-contract `rc=1`, `2/2` private-axiom canaries, `34/34` physical Lean source mutations rejected at target declarations.
- **Native Windows Bare CP936 Verification** (`PYTHONUTF8=0`, no `PYTHONIOENCODING`, no `ELAN_TOOLCHAIN`, `LEAN_NUM_THREADS=1`, Python 3.11.6):
  - `python -B -S tools/Accept.py`: `rc=0`, `62.359s`, `stderr=0 B`, sentinel `GIL_GRID_TRAFFIC_CONJ74_VERIFIED`.
  - `python -B -S -O tools/Accept.py`: `rc=0`, `63.875s`, `stderr=0 B`, byte-identical across all 44 deterministic lines (differing only in the wall-clock elapsed line).
- **Standalone Zero-Float Python Verifier**: `verify_gil_grid_traffic_conj74.py` (3,501 B, SHA-256 `bd5fb2dc0941c45b...`) — dual-mode `-B -S` / `-B -S -O` byte-identical (`111 B`, SHA-256 `f57fa8d886337a85`, `stderr=0 B`).

## Archived Files
- `GilGridTrafficConj74_Lean4.tar.gz` (26,930 B, SHA-256 `1b43f86e0c893def...`) — Extract with `tar -xzf GilGridTrafficConj74_Lean4.tar.gz` and run `python -B -S tools/Accept.py`.
- `verify_gil_grid_traffic_conj74.py` (3,501 B, SHA-256 `bd5fb2dc0941c45b...`) — Run `python -B -S verify_gil_grid_traffic_conj74.py`.

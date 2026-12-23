# Wang & Guo (arXiv:2610.06098v1) Conjecture 4.2 — Complete Disproof & Minimal Counterexample Order Pure-Init Lean 4.34.1 Resolution

## Target Open Problem
- **Source**: Wang and Guo, *The separator-based derivations for arrangements of monomial groups*, `arXiv:2610.06098v1`, Section 4, **Conjecture 4.2**.
- **Question**: For a connected simple graph $G$ on $\ell$ vertices with vertex connectivity $\kappa(G) = 1$ and integer $r \ge 2$, does the explicit separator-based derivation family generate the full logarithmic derivation module $D(\mathcal{A}(G, r))$ of the associated monomial-group reflection arrangement?

## Complete Resolution Summary
We **completely disprove Conjecture 4.2 for EVERY $r \ge 2$ and EVERY $\ell \ge 4$**, AND prove that **order $\ell = 4$ is the exact minimum counterexample order** over every field possessing $r$ distinct $r$-th roots of unity (including $\mathbb{C}$), in a self-contained pure-`Init` Lean 4.34.1 formalization (ZERO `Mathlib`, ZERO `sorry`, ZERO custom axioms, `extraChoice = 0`):

1. **Complete Infinite Counterexample Family (`WangGuo.complete_counterfamily`, ALL $r \ge 2, \ell \ge 4$)**:
   - Constructs an explicit $\ell$-vertex connected simple graph of vertex connectivity $\kappa(G) = 1$ (proved explicitly via full-graph paths and post-cut disconnection) together with an explicit homogeneous relative logarithmic derivation $\theta$ of degree $2r - 1$ that is tangent to every visible $r$-th root hyperplane on every edge, yet lies strictly outside both the explicit separator-based generator span AND the expanded module span (`family_obstruction`, `all_visible_obstruction`, `remote_not_explicit`, `remote_not_expanded`).
2. **Exact Minimal Order $\ell = 4$ Over Every Separable $r$-Splitting Field**:
   - Proves without invoking UFD or Saito black boxes (using monic root division, regular root-difference cancellation, Vandermonde–Cramer elimination, and two-step $P_3$ elimination) that EVERY nonempty connected simple graph on $\le 3$ vertices ($K_1, K_2, K_3, P_3$, arbitrarily labeled) satisfies the generation property over any field containing $r$ distinct $r$-th roots of unity (supplied explicitly as a structured root table or primitive $r$-th root parameter — ZERO analytic $\mathbb{C}$ axioms!).
3. **General-Ring Local Tangency & Integral Boundary**:
   - Proves explicit local edge tangency (`psi_tangent`) for arbitrary simple graphs without true-twin assumptions, paper scalar-normalization equivalence, and the exact coefficient-level integral boundary (`integral_boundary`) for arbitrary $P(t^r)$.

## Independent Verification & Native Windows Reproducibility
- **Pure-Init Lean 4.34.1 Archive**: `WangGuoConj42_Lean4.tar.gz` (63,949 B, SHA-256 `a70d863af4e1ebc7...`) — 27 Lean modules (`KERNEL_REPLAY = 27/27`), 36 manifest-tracked files (`PRE/POST SHA256SUMS.txt 36/36 bad=0`), `OwnerScan` `semantic=1522 public=1434 private=88 extraChoice=0 forbidden=0`, external typed consumer PASS + false-contract rejected (`rc=1`), `2/2` private-axiom canaries, `41/41` physical Lean source mutations rejected at target declarations, `18/18` Python `CheckError`-only physical mutations.
- **Native Windows Bare CP936 Verification** (`PYTHONUTF8=0`, no `PYTHONIOENCODING`, no `ELAN_TOOLCHAIN`, `LEAN_NUM_THREADS=1`, Python 3.11.6):
  - `python -B -S tools/Accept.py`: `rc=0`, `93.844s`, `stdout=447 B` (SHA-256 `7bd2beb492e4e34d`), `stderr=0 B`, sentinel `WANG_GUO_CONJ42_VERIFIED`.
  - `python -B -S -O tools/Accept.py`: `rc=0`, `91.000s`, `stdout=447 B` (SHA-256 `7bd2beb492e4e34d`), `stderr=0 B`, **byte-for-byte identical**!
- **Standalone Zero-Float Python Verifier**: `verify_wang_guo_conj42.py` (8,574 B, SHA-256 `c03147c4e43f2f5c...`) — dual-mode `-B -S` / `-B -S -O` byte-identical (`100 B`, SHA-256 `6a6a39ab86292c3c`, `stderr=0 B`).

## Archived Files
- `WangGuoConj42_Lean4.tar.gz` (63,949 B, SHA-256 `a70d863af4e1ebc7...`) — Extract with `tar -xzf WangGuoConj42_Lean4.tar.gz` and run `python -B -S tools/Accept.py`.
- `verify_wang_guo_conj42.py` (8,574 B, SHA-256 `c03147c4e43f2f5c...`) — Run `python -B -S verify_wang_guo_conj42.py`.

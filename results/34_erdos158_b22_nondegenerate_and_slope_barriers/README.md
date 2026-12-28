# Erdos #158 (Infinite B_2[2] Sets): Reversible Origin Charging, Exact [117, 264] Prefix Plateaus & Relaxed Model Barriers

- **Target Problem**: Erdos-Sarkozy-Sos Problem #158 (Infinite B_2[2] Sets, liminf A(x)/sqrt(x) = 0)
- **Classification**: Verified Partial Advance (PARTIAL_OVERLAP with 1337isnot1337/solved-conjectures and INTERNAL_OVERLAP with Dirs 27/43/48/49/50; Clean-Room Certified with Zero Critical/Major Defects)
- **Formal Verification**: Independent zero-float deterministic Python 3.9+ verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22T12:06:35Z (commit a48a3fbcb8d011e458148eaaba6cf830a5b27286; identifier sanitization commit a2b9947dce4f69da96e6f40f76b7570f04e4d9a8 at 2026-12-22T17:08:30Z)

## Summary

Advances the structural and finite-window analysis of infinite B_2[2] sets (Erdos-Sarkozy-Sos 1994, Problem 9): (1) establishes all-prefix harmonic bounds H_N/4 < C_N < 1 + H_{N-1}/4, reversible origin-point K_{s,t} rectangle charging (s + t >= 3), 3-AP conflict center deletion, and cross-band Bessel label-variance identities alongside explicit scale-decoupling counterexamples (4S + {0, 1} with M_4 = 0, M_3 = C(q, 4), and 4t-point blocks with C_4 = 0, M_3 = 1,485 at t = 21, p = 23); (2) constructs synchronous multiplicative slot 2-colorings (Y = 101, Y = 30*5^36 + 1, Y = 6*5^32 + 1) proving sharp 1/3 non-bipartite triangle and relaxed-model barriers separating relaxed deletion/bipartite models from integer B_2[2] sets; (3) certifies 14 consecutive exact finite prefix plateaus across L in [117, 264] (smoke check F_65 = 13/4; exact values F_261 = 3 via a unique 28-point witness, F_262 = 392/131, F_263 = 784/263, and F_264 = 98/33, cross-checked by dual bitboard and frequency-array solvers). Passed independent clean-room audit with 32/32 live destructive source mutations (and 52 internal mutations in the primary verifier).

## Primary References and Prior External/Internal Work

- P. Erdos, A. Sarkozy, V. T. Sos, "On Sum Sets of Sidon Sets, 1", J. Number Theory 47 (1994), 329-347, doi:10.1006/jnth.1994.1040 (Problem 9, pp. 346-347; Erdos Problem #158).
- Prior external overlap (`PARTIAL_OVERLAP`): Cinna Davis and OpenAI Codex, `github.com/1337isnot1337/solved-conjectures` (`results/erdos-158-two-representations/`, Issue #1136, PR #1909): commit `7ba10fca0da5` (`2026-12-12T18:45:37Z`, `-840,058 s`) proved a deterministic infinite B_2[2] power construction achieving uniform counting bounds `x^(sqrt(6)-2) * exp(-C*sqrt(log x)) <= A(x) <= x^(sqrt(6)-2)` together with a non-degenerate rectangle-counting digit mutual-information theorem (`boxes.md`, `power.md`), and commit `462ce7ac1da4` (`2026-12-22T09:31:23Z`, `-9,312 s`, 2.59 hours before Dir 34) formally proved the two-representation construction in Lean 4 (`Erdos158TwoRepresentations.lean`, `Boxes.lean`). Dir 34's `[117, 264]` exact prefix plateaus, origin-point K_{s,t} charging, and multiplicative slot barriers are distinct from `solved-conjectures`.
- Intra-repo lineage: Extends Dir 27 (`-6,020 s`) and is extended on finite prefix ceilings by Dir 43 (`+8,689 s`, `L = 459`), Dir 48 (`+13,623 s`, `L = 622`), Dir 49 (`+20,427 s`, `< 1.9475`), and Dir 50 (`+20,427 s`, `< 1.93137`).

## Scope and Honest Boundaries

Both scripts run deterministically with zero floating-point arithmetic. Note: an earlier draft summary referred to `L = 80 (16/5 = 3.20 witness)`, which is superseded inside both archived scripts here by the exact `[117, 264]` plateau table (`F_264 = 98/33`). The full Erdos #158 conjecture (`liminf A(x)/sqrt(x) = 0` for every infinite B_2[2] set) remains open.

## Verification Artifacts

- `verify_erdos158_b22_nondegenerate_and_slope.py` (22,293 B, SHA-256 `7e8f832669d4f6ca...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos158_b22_nondegenerate_and_slope.py`)
- `verify_erdos158_b22_cleanroom_audit.py` (45,766 B, SHA-256 `01fa2d964d88f59a...`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos158_b22_cleanroom_audit.py`)

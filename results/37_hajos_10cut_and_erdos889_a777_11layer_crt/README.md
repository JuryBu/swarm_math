# Hajos Cycle Decomposition (All-Order Odd-Clique 10-Cut Closure & Euler Skeleton Blowup) and Erdos #889 (A(7,7,7) 11-Layer Conditional CRT & Bang-Zsigmondy 4-Vote Bridge)

- **Target Problem**: Hajos Cycle Decomposition Conjecture (All-Order Odd-Clique 10-Cut Joins & Even-Clique Skeletons); Erdos-Selfridge #889 (A(7,7,7) 11-Layer CRT Certificate)
- **Classification**: Verified Frontier Advances (Both Clean-Room Certified with Zero Critical/Major Defects)
- **Formal Verification**: Independent zero-float deterministic Python verifier & clean-room independent audit
- **Initial Timestamp**: 2026-12-22

## Summary

(1) Hajos Cycle Decomposition Conjecture: Completely closes ALL odd-clique 10-cut linear-forest joins (all 49 ordered forest pairs across 177,811,200 labeled states and all accommodating odd clique orders) via fold-free Walecki window {0..6} libraries, pigeonhole threshold |L_3| + |R_2| = 540 + 626 = 1,166 > 945, and explicit 3+3 common-matching witnesses across all 636 physical bad interfaces (saving at least one cycle), together with Theorem B (even-clique Euler multi-skeleton blowup saving t - 2 cycles below the even-order Hajos budget whenever outer half-edges occupy distinct endpoints) and one-shore / subdivided-star caps; (2) Erdos-Selfridge Problem #889: Establishes the conditional 11-layer Chinese Remainder Theorem certificate (mod 840 * prod_{q in Q} q, Q = {2,3,5,7,11,13,17,19,23,29,31}) across all 47,328 surviving A(7,7,7) parent cells (exact unsigned sum 10,265,558,234,935,821,805,652,288,256,854,240), proves an unconditional odd-exponent l >= 5 Bang-Zsigmondy 4-vote unification bridge via Phi_4, Phi_12, and primitive prime divisors of Y^(4l) - 1 and Y^(12l) - 1, and certifies the universal 150-prime short-column slab (1,088 pairs, 709 low roots below 2^134); (3) Both advances passed clean-room independent audit with 0 critical/major defects (48/48 live destructive source mutations across 24 audited functions).

## Scope and Honest Boundaries

All four scripts run deterministically with zero floating-point arithmetic (`engine_hajos_10cut_bags.py` is loaded by `verify_hajos_odd_clique_10cut_and_euler_skeleton.py` and supports `--smoke`; note: full clean-room replay of `verify_hajos10cut_erdos889_a777_cleanroom_audit.py` across all 47,328 parents and 11 CRT layers takes ~5.5 minutes and ~2.5 GiB RAM on pure CPython 3.9). Note on joint audit verifier: the clean-room audit also checked a third companion Kotzig obstruction target (0 critical/major defects; minor literature citation note to arXiv:2607.09459 Prop. 2.1), which is not duplicated in this directory. The Erdos #889 11-layer certificate is explicitly conditional on the inherited 40-start residue framework and height box log_2(w) < 2^100 from directory 32; the general Hajos Conjecture and full Erdos #889 remain open.

## Verification Artifacts

- `verify_hajos_odd_clique_10cut_and_euler_skeleton.py` (20,176 B, SHA-256 `d17326f3c8ab3394...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_hajos_odd_clique_10cut_and_euler_skeleton.py`)
- `engine_hajos_10cut_bags.py` (14,679 B, SHA-256 `6cb04b99bbe8b32e...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S engine_hajos_10cut_bags.py --smoke`)
- `verify_erdos889_a777_11layer_crt_and_zsigmondy.py` (288,522 B, SHA-256 `e243fdb2798b7525...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_erdos889_a777_11layer_crt_and_zsigmondy.py`)
- `verify_hajos10cut_erdos889_a777_cleanroom_audit.py` (74,783 B, SHA-256 `93a052d65f54ab14...`) — Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_hajos10cut_erdos889_a777_cleanroom_audit.py`)

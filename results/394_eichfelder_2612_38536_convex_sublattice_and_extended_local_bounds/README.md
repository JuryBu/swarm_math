# Convex Sublattice Characterization and Extended Local Bound Sets (Eichfelder–Hoff 2612.38536v1, Open Questions 1 & 2)

## Summary

This directory provides a complete conditional resolution of the two open questions in the conclusion of G. Eichfelder and D. Hoff, *Existence and uniqueness of local bound sets in multiobjective optimization* (`arXiv:2612.38536v1`).

1. **Compact convex classification (Theorem 3 & Theorem 4).** For a full-dimensional compact convex body \(K \subset \mathbb{R}^m\), canonical local upper bound sets are finite for all finite external inputs if and only if \(K\) is join-closed (dually meet-closed for lower bounds, and a sublattice for two-sided finiteness). Necessity is already tested by coordinatewise truncation boxes \(D_v\). For bounded polytopes, any irredundant facet with two positive outer-normal entries forces a continuum of local upper maxima after at most \(m-2\) interior updates; hence two-sided finiteness reduces precisely to classical bimonotone polyhedra.
2. **Projected incremental algorithm and prior art (§4).** We relate the branch-top map \(T(v)\) to the decreasing projection of Dlask (*Ann. Oper. Res.* 340, 2024), isolate the strict open-branch emptiness filter that discards tangential weak slices, prove uniqueness for finite interior inputs (including an explicit compact join-closed convex body lacking a closed lower representation without meet-closure), and clarify exact conditions for nonconvex uniqueness.
3. **Extended-real bounds, labelled ideal strata, and exact global approximation (Theorem 5 & §5–§6).** We classify unbounded closed convex bodies \(B \subset \mathbb{R}^m\) in \(P = [-\infty, +\infty]^m\) (including necessity under finite real external inputs via local real sentinels), formulate a \(3^m\) labelled-stratum model for searches on ideal faces, exhibit sharp closed-data and mixed-endpoint obstructions, and construct a certified two-sided update scheme for the unbounded efficient line \(f(t) = (t, -t)\) with exact compactified Hausdorff error \(2^{-r}\) after dyadic level \(r\).

## Files

- `proof_eichfelder_2612_38536_local_bounds_q1q2.md` — Complete self-contained mathematical proof and literature attribution.
- `verify_eichfelder_2612_38536_local_bounds_q1q2.py` — Standalone zero-dependency exact rational verification and physical mutation test suite (`CPython 3.9+`, pure standard library, zero floating-point arithmetic).

## Reproducibility

```bash
python -B -S verify_eichfelder_2612_38536_local_bounds_q1q2.py
python -B -S -O verify_eichfelder_2612_38536_local_bounds_q1q2.py
python -B -S verify_eichfelder_2612_38536_local_bounds_q1q2.py --mutate
python -B -S -O verify_eichfelder_2612_38536_local_bounds_q1q2.py --mutate
```

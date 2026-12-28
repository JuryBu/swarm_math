# Lovasz Conjecture: 15 Non-Cayley 360-Vertex M_10 Coset Graphs (Explicit Hamiltonian Cycles and Spoke Extremals) and Clean-Room Audit of Tutte 15-Vertex 5-Cut Shores

- **Target Problem**: Lovasz Conjecture (1969/1970, Problem 11: Hamiltonian paths and cycles in connected vertex-transitive graphs); Tutte 3-Flow Conjecture (15-Vertex 5-Cut Shores Clean-Room Audit)
- **Classification**: INTERNAL_OVERLAP (Zero External Preemptions on M_10 Order-360 Non-Cayley Hamiltonian Certificates; Same-Commit Split with Dir 20 on Tutte Shore-15; Prior External Shore-<=11 Preprint by Fischetti Noted)
- **Formal Verification**: Zero-float deterministic Python 3.9+ finite certificate verifiers and clean-room audit (no Lean/Coq proof)
- **Initial Timestamp**: 2026-12-22T05:57:18Z (commit `8fcecb4142d8536074957323315264b025856a84`)

## Summary

1. **Lovasz Conjecture (Order-360 M_10 Non-Cayley Coset Graphs)**: `verify_lovasz_360_noncayley_and_spokes.py` verifies an embedded zlib/base85 graph corpus (`certificate-sha256: ab585483065bc88b46e5fff4be82f5119dae090c63dd9da0e9f7b2eb9cb05396`) of 47 connected graphs, featuring 15 non-Cayley vertex-transitive coset graphs of order 360 arising from the 720-element Mathieu group M_10 acting on cosets of order-2 subgroups (2 quartic graphs: `M-1-4-36`, `M-1-4-38`; 13 quintic graphs: `M-1-4-37`, `M-1-4-84`, `M-1-4-96`, `M-1-4-104`, `M-1-4-117`, `M-1-4-121`, `M-1-4-126`, `M-1-4-198`, `M-1-4-202`, `M-1-80`, `M-1-81`, `M-36-42`, `M-5-36`). For each of the 15 graphs it certifies `|Aut(G)| = 720`, non-Cayleyness via absence of regular subgroups of order 360, and two explicit Hamiltonian cycle witnesses (`30` tours total), alongside 4 classic non-Hamiltonian vertex-transitive benchmarks (`P`, `TP`, `C`, `TC`), 23 generalized Petersen graphs (`2,612` rectangle 8-cycle endpoints), and spoke extremal ratios (`GP(17,4) = 14/17`, `GP(37,6) = 30/37`).
2. **Joint Clean-Room Independent Audit**: `verify_tutte15_and_lovasz360_cleanroom_audit.py` independently audits both the 15 order-360 M_10 coset graphs (reconstructed directly from P^1(F_9) twisted fractional linear transformations) and all simple 15-vertex 5-cut Tutte 3-Flow shores with `20/20` live destructive source-mutation controls.

## Scope and Honest Boundaries

1. **Intra-Repository Split (`INTERNAL_OVERLAP`)**: The primary verifier for Tutte 15-vertex 5-cut shores (`verify_tutte_3flow_shore15_all_simple.py`) resides in `results/20_vizing_h3_and_tutte_3flow_shore13` and was committed simultaneously with this directory in commit `8fcecb4142d8536074957323315264b025856a84` (`delta_sec = 0`). Follow-on non-Cayley Paley-type Lovasz checks appear in `results/29_source16_dps6_and_lovasz_paley_noncayley`.
2. **Prior External Tutte Shore Context**: Prior external work by Matteo Fischetti (2026-12-07, Zenodo `10.5281/zenodo.24928913`) established Z_3-connectivity of 5-edge-cut shores of orders <= 11 in simple 5-regular 4-edge-connected graphs.
3. **Identifier Sanitization Artifact**: Commit `0ae39092d9f2aa6c0d050bf6246c79a9342b31ac` performed a bulk regex replacement that altered stdout labels `"M10:"` to `"MUT10:"` in `verify_lovasz_360_noncayley_and_spokes.py` and `"LOVASZ_WAVE3"` to `"LOVASZ_LOVASZ_360"` in `verify_tutte15_and_lovasz360_cleanroom_audit.py`; mathematical graph checks are unaffected. The full Lovasz Conjecture and full Tutte 3-Flow Conjecture remain open.

## Verification Artifacts

- `verify_lovasz_360_noncayley_and_spokes.py` (`43,694` B, SHA-256 `47db15856409445c2f8cf421418d9b8efea40c35850ec4da0c5c87194e441726`) -- Zero-float deterministic Python 3.9+ verifier (`python3 -B -S verify_lovasz_360_noncayley_and_spokes.py`)
- `verify_tutte15_and_lovasz360_cleanroom_audit.py` (`53,389` B, SHA-256 `e84071b7155327d07dea357071fbeba509552bc9a7bfeaf8f019c95bbabcce27`) -- Zero-float deterministic Python 3.9+ clean-room audit verifier (`python3 -B -S verify_tutte15_and_lovasz360_cleanroom_audit.py`)

## References

1. Laszlo Lovasz, *Problem 11*, in *Combinatorial Structures and their Applications* (Proceedings of the Calgary International Conference, Calgary, Alberta, June 1969), Gordon and Breach, New York (1970), 243-246.
2. Klavdija Kutnar and Dragan Marusic, *Hamiltonicity of vertex-transitive graphs of order 4p*, European Journal of Combinatorics 29(2) (2008), 423-438. https://doi.org/10.1016/j.ejc.2007.02.002
3. Primoz Potocnik, Pablo Spiga, and Gabriel Verret, *Cubic vertex-transitive graphs on up to 1280 vertices*, Journal of Symbolic Computation 50 (2013), 465-477. https://doi.org/10.1016/j.jsc.2012.09.002
4. Martin Kochol, *An Equivalent Version of the 3-Flow Conjecture*, Journal of Combinatorial Theory, Series B 83(2) (2001), 258-261. https://doi.org/10.1006/jctb.2001.2054
5. Matteo Fischetti, *On Tutte's 3-flow conjecture: five-edge-cut shores of order at most eleven are Z_3-connected in simple 5-regular 4-edge-connected graphs*, Zenodo preprint (2026-12-07). https://doi.org/10.5281/zenodo.24928913

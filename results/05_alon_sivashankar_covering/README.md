# Alon-Sivashankar Pseudoshattering Pairs: Top-Residue Staged Formalization Core

- **Target Problem**: Noga Alon and Varun Sivashankar, *Pseudoshattering Pairs* (arXiv:2606.25055v1, Section 5)
- **Classification**: Staged Formalization Core (Asymptotic Threshold Lemmas for k = b*q + b - 1; Partial Overlap)
- **Formal Verification**: Lean 4.34.1 pure Init (23 math + 2 probe/tool .lean files; 194 math source declarations and 137 source theorems/lemmas; 560 kernel-owned constants in owner.txt, 215 zero-axiom; 0 custom axioms)
- **Initial Timestamp**: 2026-12-22 (2026-12-22T00:58:50Z, commit 0e6ccb255ca05c31ee0a4f92f3e13d2bd5b489a5)

## Summary

Develops a staged Lean 4.34.1 core and exact Python certificates toward the large-q top-residue problem (`k = b*q + b - 1`, `b >= 4`, `q >= q_0(b)`) for pairwise cyclic ("pseudoshattering") vectors in `[b]^k`, posed in Section 5 of Alon and Sivashankar (arXiv:2606.25055v1).

## Scope, Small-q Counterexamples, and Priority Disclosures

- **Domain and small-q threshold correction**: The paper studies cyclic pairs in `[b]^k` (not subcube covering). Moreover, `m_b(b*q + b - 1) = N_b(b*q + b - 1)` holds only for sufficiently large `q`, **not** for all `q`: at `b = 3, q = 1, k = 5`, `m_3(5) = 4 > 3 = N_3(5)` (verified in the bundled Python verifier inside the archive), and at `q = 0`, `N_b(b - 1) = 0 < 1 = m_b(b - 1)`. For `b = 3`, Alon and Sivashankar (arXiv:2606.25055v1, Theorem 4.3) already proved `m_3(3q + 2) = N_3(3q + 2)` for all `q >= 5`.
- **Staged Lean 4 scope**: As explicitly stated in the archive's internal README, this package is a **staged formalization and does NOT contain an unconditional end-to-end Lean 4 theorem proving `m_b(k) = N_b(k)`**. It formalizes factorial-ratio bounds, canonical forest obstruction, modular interval tiling, single/double long-block involutions, a 20x20 Bareiss positive-minor certificate (`k = 10`), conditional deficit charging (`charge_top`), and explicit asymptotic threshold lemmas `direct19` (`b <= q`, `q >= 19`) and `envelope86` (`q >= 86`). Bridges to actual finite clique rotation-orbit cardinalities, uniform slice permutation expectations, and full spectral Hoffman bounds remain unclosed in Lean 4.
- **Post-hoc external overlap note**: Henry Chan Jung independently deposited *Lower-Support Stability in the Top Residue Class for Pseudoshattering Pairs* on Zenodo (`10.5281/zenodo.25617437`, 2026-12-25T00:46:06Z, +258,436 s after this commit), treating `b >= 4` for `q >= q_0(b)`.

## Verification Artifacts

- `AlonSivashankarTopResidueCore_Lean4.tar.gz` (59,401 B, SHA-256 `be4d4ad19f6bf5d28346fb1417e53fe84d908be7bfd191cb0dccf768d1eb8103`) -- Pure-Init Lean 4.34.1 staged core (`tar -xzf AlonSivashankarTopResidueCore_Lean4.tar.gz`, then the bundled Python verification script inside the archive).

## References

- N. Alon and V. Sivashankar, "Pseudoshattering Pairs," preprint (2026-06-23), arXiv:2606.25055v1 (`10.48550/arXiv.2606.25055`).
- A. J. W. Hilton and E. C. Milner, "Some intersection theorems for systems of finite sets," *Q. J. Math.* 18 (1967), no. 1, 369-384. DOI: `10.1093/qmath/18.1.369`.
- G. O. H. Katona, "A simple proof of the Erdos-Chao Ko-Rado theorem," *J. Combin. Theory Ser. B* 13 (1972), no. 2, 183-184. DOI: `10.1016/0095-8956(72)90054-8`.
- S. Shelah, "A combinatorial problem; stability and order for models and theories in infinitary languages," *Pacific J. Math.* 41 (1972), no. 1, 247-261. DOI: `10.2140/pjm.1972.41.247`.
- N. Sauer, "On the density of families of sets," *J. Combin. Theory Ser. A* 13 (1972), no. 1, 145-147. DOI: `10.1016/0097-3165(72)90019-2`.
- L. Gargano, J. Korner, and U. Vaccaro, "Small probability spaces: qualitative independence and beyond," in *Proc. 1991 IEEE International Symposium on Information Theory (ISIT)* (1991), pp. 325-325. DOI: `10.1109/isit.1991.695152`.

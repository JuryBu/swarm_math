# Unboundedness Dichotomy, Low-Dimensional Finiteness, and Explicit Counterexample for Agarwal-Chbili-Gupta (arXiv:2612.37195v1) Question 6.4 (Pure-Init Lean 4.34.1)

- **Target Problem**: Anshu Agarwal, Nafaa Chbili, and Raju Kumar Gupta, *Crystallizations Through the Lens of Involutions*, `arXiv:2612.37195v1` (submitted 2026-12-22), Section 6, Question 6.4 (p. 18)
- **Classification**: Open Problem (Complete Unboundedness Dichotomy across All Orientable & Non-Orientable Dimensions + Explicit Disproof of the Minimum-Vertex Attainment Question via L(5,2) -- Independently Audited & Pure-Init Lean 4.34.1 Certified)
- **Formal Verification**: Self-contained pure-Init Lean 4.34.1 archive (`packages: []`, 22 modules, 607 mathematical declarations using at most `propext`/`Quot.sound`, ZERO `Classical.choice`, ZERO `sorry`, ZERO `._unsafe_rec`, 22/22 `leanchecker` kernel replay, 20/20 physical Lean mutations rejected, 2/2 private axiom canaries rejected, external read-only consumer passed, native Windows verified `42.613s rc=0 stderr=""`, sentinel `AGARWAL_Q64_CRYSTALLIZATION_VERIFIED`) + independent zero-float Python 3.9+ verifier (`234 B` exact dual-mode, 16/16 semantic mutations killed)
- **Initial Timestamp**: 2026-12-23 (`2026-12-23T16:28:53Z`, commit `fd07b5c912fb`)

## Summary

Addresses Question 6.4 of Agarwal, Chbili, and Gupta (`arXiv:2612.37195v1`) for crystallizations (contracted edge-colored involution graphs) of closed connected PL n-manifolds, covering BOTH orientable and non-orientable (non-bipartite) manifolds without any bipartiteness assumption:

1. **Exact Dimension Dichotomy & Two Independent Pure-Init Lean 4 Unboundedness Proofs (n >= 3)**:
   - For `n = 1`, every contracted 2-colored graph has 2 vertices and trivial vertex stabilizer.
   - For `n = 2`, fixing the Euler characteristic `chi = 3 - p` bounds the entire color group order explicitly by `(2p)!` via constructive finite injection encoding (so the stabilizer spectrum is finite).
   - For every `n >= 3` and every contracted `(n+1)`-colored involution graph (orientable or non-orientable), we formalize TWO logically independent constructive Lean 4 proofs that finite chains of proper dipole insertions drive every vertex stabilizer order strictly above any bound `B`:
     - `unbounded_via_coprime_products`: constructs arbitrary pairwise-coprime cycle schedules and proves exact finite group enumeration, minimal permutation order divisibility, and orbit-stabilizer equality (`2^(m-1) > B*(N_0 + 2m)`).
     - `stabilizer_unbounded` / `stabilizer_card_unbounded`: constructs a permanent half-length-1 cycle followed by a half-length-(B+1) cycle in exactly `B + 2` insertions, yielding `B + 1` distinct stabilizing actions directly.
2. **Explicit Counterexample Disproving Minimum-Vertex Attainment via Lens Space L(5,2)**:
   - For the 16-vertex minimal crystallization `M_{2,3}` of the lens space `L(5,2)`, Lean certifies `|G_16| >= 128` via 8 explicit stabilizing color words on vertex 0 paired with 16 explicit vertex-transitivity words and a left-inverse decoder.
   - For the 20-vertex crystallization `K_{5,2}` of `L(5,2)`, Lean certifies the exact group order `|G_20| = 100` via two commuting 10-element dihedral factors with trivial intersection, complete reachability, and exact left-inverse normal-form recovery.
   - Together with uniqueness of `M_{2,3}` (Basak-Datta 2014), `100 < 128 <= |G_16|` strictly refutes the question of whether the minimal color-group order `a(M)` is always realized by a minimum-vertex crystallization.

## Scope and Honest Boundaries

- **Mechanically Certified in Pure-Init Lean 4.34.1**: All graph-theoretic proper dipole insertions and exact functional inverse cancellations (without bipartiteness), contractedness preservation across all deleted-color residual graphs, both independent unboundedness proofs for every `n >= 3`, complete `n = 1, 2` finiteness bounds, and the exact combinatorial group-order inequalities `100 = |G_20| < 128 <= |G_16|` (including Euler characteristic `chi = 2` for all eight 3-colored vertex links) are 100% kernel-checked by Lean 4.34.1 and `leanchecker` with zero `Mathlib`, zero `Classical.choice`, and zero `sorry`.
- **Explicit External PL Literature Bridges (Not Re-Proved Inside Lean)**: Translating these certified graph-theoretic theorems to closed PL manifolds invokes two standard peer-reviewed PL-topology theorems explicitly separated in the package documentation:
  1. Ferri and Gagliardi, *Crystallisation moves*, Pacific J. Math. 100 (1982), Defs. 4-5 and Main Theorem (proper dipole insertions/cancellations preserve the represented closed connected PL manifold).
  2. Basak and Datta, *Minimal crystallizations of 3-manifolds*, Electron. J. Combin. 21(1) (2014), Thm. 6(i), Fig. 3(b), and Rem. 24 (`M_{2,3}` is the unique 16-vertex minimal crystallization of `L(5,2)` up to relabeling, and `K_{5,2}` represents `L(5,2)`).
  The package does NOT claim to compute the global minimum `a(L(5,2))` (only `a(L(5,2)) <= 100 < 128 <= |G_16|`) nor to formalize PL homeomorphism invariance inside Lean.
- **Priority Note**: Live primary-source verification on 2026-12-23 against arXiv (`2612.37195v1`, submitted 2026-12-22) and public formal-mathematics registries confirmed no prior public resolution.

### Four-Part Scope Breakdown of Question 6.4 and Sibling Cross-Reference

- **Resolved Sub-Questions (2 of 4)**: (a) Unboundedness vs. finiteness of vertex-stabilizer orders `s(Gamma)` across crystallizations (finite for `n = 1, 2`; unbounded via constructive proper-dipole chains for every `n >= 3`, orientable or non-orientable); and (b) negative resolution (counterexample on `L(5,2)`) of whether the minimum color-group order `a(M)` is always attained by a vertex-minimal crystallization (`|G(K_{5,2})| = 100 < 128 <= |G(M_{2,3})| = 12,288`).
- **Remaining Open Sub-Questions (2 of 4)**: (c) Determining the exact set of integers realizable as `s(Gamma)` for a fixed closed PL manifold `M`; and (d) characterizing those closed PL manifolds `M` that achieve the lower bound `a(M) = 2*k(M) + 2`.
- **Topological Attribution for `K_{5,2}` & Sibling Directory 202**: Uniqueness of the 16-vertex minimal crystallization `M_{2,3}` of `L(5,2)` is due to Basak and Datta (2014), while the 20-vertex crystallization `K_{5,2} = G(2,5,2,1)` of `L(5,2)` comes from the 2-bridge branched-covering construction of Mulazzani and Vesnin (2001, Section 6). Subsequent sibling directory 202 (`2026-12-25`) additionally evaluates the exact full group order `|G(M_{2,3})| = 12,288` and the general formula `|G(2,p,q,1)| = 4*p^2`.

## Verification Artifacts

- `AgarwalQ64Crystallization_Lean4.tar.gz` (33,470 B, SHA-256 `0acbd7cbc54d44872d7626d3c80e6b7fd34cc764de327afb1e92c3903988dc91`) -- Pure-Init Lean 4.34.1 verification bundle (`tar -xzf AgarwalQ64Crystallization_Lean4.tar.gz` then `python -B -S tools/Accept.py`)
- `verify_agarwal_q64_crystallization_lean4.py` (9,350 B, SHA-256 `73a9b6b5a6835454894940c56081259f58eba3f900a238ffc6f161c49b689478`) -- Zero-float deterministic Python 3.9+ verifier (`python -B -S verify_agarwal_q64_crystallization_lean4.py`, byte-identical to `tools/Verify.py`)

## References

1. Anshu Agarwal, Nafaa Chbili, and Raju Kumar Gupta, *Crystallizations Through the Lens of Involutions*, arXiv preprint `arXiv:2612.37195v1` (2026-12-22). DOI: `10.48550/arXiv.2612.37195`
2. Massimo Ferri and Carlo Gagliardi, *Crystallisation moves*, Pacific Journal of Mathematics 100(1) (1982), 85-103. DOI: `10.2140/pjm.1982.100.85`
3. Javier Bracho and Luis Montejano, *The combinatorics of colored triangulations of manifolds*, Geometriae Dedicata 22(3) (1987), 303-328. DOI: `10.1007/bf00147939`
4. Michele Mulazzani and Andrei Vesnin, *The many faces of cyclic branched coverings of 2-bridge knots and links*, Atti del Seminario Matematico e Fisico dell'Universita di Modena 49 (2001), 177-215; arXiv preprint `arXiv:math/0106164v1` (Section 6).
5. Biplab Basak and Basudeb Datta, *Minimal Crystallizations of 3-Manifolds*, The Electronic Journal of Combinatorics 21(1) (2014), Paper P1.61, 25 pp. DOI: `10.37236/3956`

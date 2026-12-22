# Swarm Math — Timestamped Archive of Verified Mathematical Results

A public, timestamped repository recording independently verified mathematical theorems, counterexamples, structural advances, and formal verification cores (pure-Init Lean 4.34.1 and deterministic zero-float Python verifiers).

## Verification Policy

1. **Honest Scope Separation**: Every entry explicitly separates what is mechanically certified (pure-Init Lean 4.34.1 kernel theorems or exact integer/rational Python certificates) from paper-level analytical or algebraic-geometric bridges, as well as remaining open cases.
2. **Priority Transparency**: Any entry for which prior external resolution is known is explicitly labeled as an *Independent Compact Reproof (Non-Priority)* with full attribution.
3. **Reproducibility**: All Lean 4 archives are self-contained (`packages: []`, Lean `v4.34.1`, zero `sorry`, zero custom axioms) and include `SHA256SUMS` and `tools/Accept.py`. All Python verifiers use only the standard library with zero floating-point arithmetic.

## Catalog (Initial Batch — 2026-12-22)

| Directory | Target Problem / Literature | Classification | Verification Artifact |
|---|---|---|---|
| [01_central_slice_postnikov_icm2018](results/01_central_slice_postnikov_icm2018/README.md) | Postnikov (ICM 2018) Problem 10.3; Olarte–Santos (Selecta Math. 2022) | Open Problem (Infinite Family Solved & Prior Main Theorem Corrected) | Pure-Init Lean 4.34.1 |
| [02_exact_volume_valuation_rank_drop](results/02_exact_volume_valuation_rank_drop/README.md) | Dang–Favre (Ann. of Math. 2021) Thm 2; Abboud–Xie (arXiv:2608.09275) | Major Research Advance (Sharp Bound <= n-1 across All Dimensions) | Pure-Init Lean 4.34.1 |
| [03_bhmpw_char_p_local_h_disproof](results/03_bhmpw_char_p_local_h_disproof/README.md) | Brändén–Huh–Matherne–Proudfoot–Wang (arXiv:2610.20234v1) | Open Problem (Complete Disproof for Every Prime p and All d >= 4) | Pure-Init Lean 4.34.1 |
| [04_kalai_1974_cascade_conjecture](results/04_kalai_1974_cascade_conjecture/README.md) | Kalai (1974); Soberón (arXiv:2605.21305v2) Conjecture 2 | Classic Open Problem (Two Complete Infinite Families Solved) | Pure-Init Lean 4.34.1 |
| [05_alon_sivashankar_covering](results/05_alon_sivashankar_covering/README.md) | Alon–Sivashankar (arXiv:2606.25055v1) Section 5 | Open Problem (Complete Infinite Family Solved) | Pure-Init Lean 4.34.1 |
| [06_polytope_support_disjointness_odd_girth](results/06_polytope_support_disjointness_odd_girth/README.md) | Original Cross-Domain Structural Theory (Polytopes / Zero-Sum Games / Gray Codes) | Original Structural Theory | Pure-Init Lean 4.34.1 |
| [07_set_partition_anti_ramsey_q61](results/07_set_partition_anti_ramsey_q61/README.md) | Janjić–Kamčev–Tukara (arXiv:2612.30376v1) Question 6.1 | Open Problem (Completely Solved, Zero Exceptions) | Pure-Init Lean 4.34.1 |
| [08_matroid_base_polytope_extension_complexity](results/08_matroid_base_polytope_extension_complexity/README.md) | Minhao Liu (arXiv:2611.33631v2) Section 7.3 Question 3 Part B | Open Problem (All-Power Family Solved + Exact Record xc(Delta(2,6)^2) = 24) | Pure-Init Lean 4.34.1 |
| [09_free_rational_curves_conj75_dimca_sticlaru](results/09_free_rational_curves_conj75_dimca_sticlaru/README.md) | arXiv:2612.21035v1 Conjecture 7.5; Dimca–Sticlaru (arXiv:1504.01242v4 / MRL 2017) Conj. 4.5 | Classic + Recent Open Problem (Completely Solved) | Pure-Init Lean 4.34.1 |
| [10_graphic_monomial_q_deformation](results/10_graphic_monomial_q_deformation/README.md) | Tongyu Nian (arXiv:2612.28574v1) Section 7 (2)-(3) | Open Problem (Solved with Explicit Counterexample & Exact Wheel/Cone Spectra) | Pure-Init Lean 4.34.1 |
| [11_elliptic_non_porc_graph_arrangements](results/11_elliptic_non_porc_graph_arrangements/README.md) | Tongyu Nian (arXiv:2612.27943v1) Section 8 Questions (1)-(2) | Open Problem (Complete Disproof of Q8(2) & Structure Theorems for Q8(1)) | Pure-Init Lean 4.34.1 |
| [12_frobenius_monoid_op310_counterexample](results/12_frobenius_monoid_op310_counterexample/README.md) | Mahsa Shahzamanian (arXiv:2612.27017v1) Open Problem 3.10 | Open Problem (Complete Disproof via Minimal 19-Element Counterexample) | Pure-Init Lean 4.34.1 |
| [13_subset_intersection_psd_rank_n9](results/13_subset_intersection_psd_rank_n9/README.md) | OpenProblemsInNLA Problem PF-01 | Open Problem Progress (New Unconditional World Record: [5, 6] for n = 9) | Zero-Float Python Verifier |
| [14_jc2_complex_trinomials_and_quadrinomials](results/14_jc2_complex_trinomials_and_quadrinomials/README.md) | Two-Dimensional Jacobian Conjecture (GGV Canonical Slice & Infinity Blowup Trees) | Frontier Breakthrough (Fifteen-Consecutive Clean-Room Certified Infinite Families, Slope-1 Margin q >= W + 2 & Odd q = W + 1) | Zero-Float Python Verifier |
| [15_regular_ngon_nr01_quadratic_white_vizing](results/15_regular_ngon_nr01_quadratic_white_vizing/README.md) | OpenProblemsInNLA NR-01 (33<=n<=42); White's Conjecture (1980); Vizing Independence Conjecture | Verified Open-Problem Advances (Three Independently Audited Results) | Zero-Float Python Verifier |
| [16_independent_compact_reproof_3x3_border_rank18](results/16_independent_compact_reproof_3x3_border_rank18/README.md) | Conjectures.io Math30Catalog.source18 (Prior full Lean 4 solution by JenW1N, submitted 2026-11-19, approved 2026-12-12) | Independent Compact Reproof (Explicitly Non-Priority) | Pure-Init Lean 4.34.1 |
| [17_char5_nagata_automorphism_wildness](results/17_char5_nagata_automorphism_wildness/README.md) | Nagata's Conjecture (1972) in Characteristic 5 (extending Shigeru Kuroda, arXiv:2609.14611v2, char k >= 7) | Major Open Problem (First Resolution of Characteristic 5 — Both Independent Proofs Clean-Room Certified + Pure-Init Lean 4 Algebraic Core) | Pure-Init Lean 4.34.1 |
| [18_all_prime_cusp_bound_and_char5_generalized_nagata](results/18_all_prime_cusp_bound_and_char5_generalized_nagata/README.md) | Positive-Characteristic Shestakov-Umirbaev Cusp Cancellation (all primes p > 0) & Generalized Nagata Automorphisms sigma_k / F_{h,c} in Characteristic 5 | Major Open Problem Extension (Universal All-Prime Theorem + Infinite Family in Characteristic 5 — Clean-Room Certified) | Zero-Float Python Verifier |
| [19_all_pge5_generalized_nagata_frhc](results/19_all_pge5_generalized_nagata_frhc/README.md) | Higher-Degree Generalized Nagata Automorphisms F_{r,h,c} over Arbitrary Fields of Characteristic p >= 5 (extending Kuroda, arXiv:2609.14611v2, without p nmid r,n,d or n >= r-1) | Major Open Problem Extension (All Primes p >= 5 Two-Parameter Infinite Family — Clean-Room Certified) | Zero-Float Python Verifier |
| [20_vizing_h3_and_tutte_3flow_shore13](results/20_vizing_h3_and_tutte_3flow_shore13/README.md) | Vizing Independence Conjecture (Delta = 3, h = 3); Tutte 3-Flow Conjecture (13-Vertex 5-Cut Shores) | Verified Open-Problem Advances (Both Clean-Room Certified with Zero Critical/Major Defects) | Zero-Float Python Verifier |
| [21_lovasz_360_noncayley_and_tutte_shore15_audit](results/21_lovasz_360_noncayley_and_tutte_shore15_audit/README.md) | Lovasz Conjecture (Non-Cayley Vertex-Transitive Graphs of Order 360); Tutte 3-Flow Conjecture (15-Vertex 5-Cut Shores) | Verified Open-Problem Advances (Both Clean-Room Certified with Zero Critical/Major Defects) | Zero-Float Python Verifier |
| [22_erdos_889_single_saturated_column_and_jc2_audit](results/22_erdos_889_single_saturated_column_and_jc2_audit/README.md) | Erdos-Selfridge Problem #889 (v_0(n) -> infinity); 2D Jacobian Conjecture (2q > 5W Band) | Verified Open-Problem Advances (Both Clean-Room Certified with Zero Critical/Major Defects) | Zero-Float Python Verifier |
| [23_berge_fulkerson_5cut_and_erdos_699_double_sided](results/23_berge_fulkerson_5cut_and_erdos_699_double_sided/README.md) | Berge-Fulkerson & Fan-Raspaud Conjectures (5-Cut Snark Shores); Erdos Problem #699 (Greatest Prime Factor of Binomial Coefficients) | Verified Open-Problem Advances (Both Clean-Room Certified with Zero Critical/Major Defects) | Zero-Float Python Verifier |

## Integrity Checksums

See [`SHA256SUMS.txt`](SHA256SUMS.txt) for SHA-256 digests of all archived files.

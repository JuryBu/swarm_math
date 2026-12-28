# Zixuan Wang & Weili Guo (arXiv:2610.06098v1) Conjecture 4.2 -- Complete Disproof & Minimal Counterexample Order Pure-Init Lean 4.34.1 Resolution

## Target Open Problem
- **Source**: Zixuan Wang and Weili Guo, *The separator-based derivations for arrangements of monomial groups*, `arXiv:2610.06098v1` (5 Oct 2026), Section 4, **Conjecture 4.2**.
- **Question**: For an arbitrary simple connected graph $G$ on $\ell$ vertices with vertex connectivity $\kappa(G)$ and integer $r \ge 2$, do the basic derivations $x_1^{r-1}\cdots x_\ell^{r-1}\eta_{-1}, \eta_0, \eta_1, \dots, \eta_{\kappa(G)}$, the neighborhood derivations $\theta_v^{N(v)}$ ($v \in V(G)$), and a finite family of separator-based derivations $\theta_C^{T,1}$ (for vertex separators $T$ and components $C \in \mathcal{C}(T)$) always generate the full logarithmic derivation module $D(\mathcal{A}_G)$ of the monomial-group reflection arrangement $\mathcal{A}_G$ of type $G(r, r, \ell)$ (Definition 1.1 with $r = p$, i.e., $Q(\mathcal{A}_G) = \prod_{\{i,j\} \in E(G)}(x_i^r - x_j^r)$ without coordinate hyperplanes)? (Disproved already on the $\kappa(G) = 1$ connected slice for every $r \ge 2$ and every $\ell \ge 4$, with $\ell = 4$ certified as the exact minimum counterexample order.)

## Complete Resolution Summary
We **completely disprove Conjecture 4.2 for EVERY $r \ge 2$ and EVERY $\ell \ge 4$**, AND prove that **order $\ell = 4$ is the exact minimum counterexample order** over every field possessing $r$ distinct $r$-th roots of unity (including $\mathbb{C}$), in a self-contained pure-`Init` Lean 4.34.1 formalization (ZERO `Mathlib`, ZERO `sorry`, ZERO custom axioms, `extraChoice = 0`):

1. **Complete Infinite Counterexample Family (`WangGuo.complete_counterfamily`, ALL $r \ge 2, \ell \ge 4$)**:
   - Constructs an explicit $\ell$-vertex connected simple graph of vertex connectivity $\kappa(G) = 1$ (proved explicitly via full-graph paths and post-cut disconnection) together with an explicit homogeneous relative logarithmic derivation $\theta$ of degree $2r - 1$ that is tangent to every visible $r$-th root hyperplane on every edge, yet lies strictly outside both the explicit separator-based generator span AND the expanded module span (`family_obstruction`, `all_visible_obstruction`, `remote_not_explicit`, `remote_not_expanded`).
2. **Exact Minimal Order $\ell = 4$ Over Every Separable $r$-Splitting Field**:
   - Proves without invoking UFD or Saito black boxes (using monic root division, regular root-difference cancellation, Vandermonde-Cramer elimination, and two-step $P_3$ elimination) that EVERY nonempty connected simple graph on $\le 3$ vertices ($K_1, K_2, K_3, P_3$, arbitrarily labeled) satisfies the generation property over any field containing $r$ distinct $r$-th roots of unity (supplied explicitly as a structured root table or primitive $r$-th root parameter -- ZERO analytic $\mathbb{C}$ axioms!).
3. **General-Ring Local Tangency & Integral Boundary**:
   - Proves explicit local edge tangency (`psi_tangent`) for arbitrary simple graphs without true-twin assumptions, paper scalar-normalization equivalence, and the exact coefficient-level integral boundary (`integral_boundary`) for arbitrary $P(t^r)$.

## Independent Verification & Native Windows Reproducibility
- **Pure-Init Lean 4.34.1 Archive**: `WangGuoConj42_Lean4.tar.gz` (63,949 B, SHA-256 `a70d863af4e1ebc74e7970838635265bd616d62973961398da5f6ecd302b2ebb`) -- 27 Lean modules (`KERNEL_REPLAY = 27/27`), 36 manifest-tracked files (`PRE/POST SHA256SUMS.txt 36/36 bad=0`), `OwnerScan` `semantic=1522 public=1434 private=88 extraChoice=0 forbidden=0`, external typed consumer PASS + false-contract rejected (`rc=1`), `2/2` private-axiom canaries, `41/41` physical Lean source mutations rejected at target declarations, `18/18` Python `CheckError`-only physical mutations.
- **Native Windows Bare CP936 Verification** (`PYTHONUTF8=0`, no `PYTHONIOENCODING`, no `ELAN_TOOLCHAIN`, `LEAN_NUM_THREADS=1`, Python 3.11.6):
  - `python -B -S tools/Accept.py`: `rc=0`, `93.844s`, `stdout=447 B` (SHA-256 `7bd2beb492e4e34d`), `stderr=0 B`, sentinel `WANG_GUO_CONJ42_VERIFIED`.
  - `python -B -S -O tools/Accept.py`: `rc=0`, `91.000s`, `stdout=447 B` (SHA-256 `7bd2beb492e4e34d`), `stderr=0 B`, **byte-for-byte identical**!
- **Standalone Zero-Float Python Verifier**: `verify_wang_guo_conj42.py` (8,574 B, SHA-256 `c03147c4e43f2f5c460a8762af1216daf43c42e5c4d0df20a5811a245a5ac3d0`) -- dual-mode `-B -S` / `-B -S -O` byte-identical (`100 B`, SHA-256 `6a6a39ab86292c3c`, `stderr=0 B`).

## Archived Files
- `WangGuoConj42_Lean4.tar.gz` (63,949 B, SHA-256 `a70d863af4e1ebc74e7970838635265bd616d62973961398da5f6ecd302b2ebb`) -- Extract with `tar -xzf WangGuoConj42_Lean4.tar.gz` and run `python -B -S tools/Accept.py`.
- `verify_wang_guo_conj42.py` (8,574 B, SHA-256 `c03147c4e43f2f5c460a8762af1216daf43c42e5c4d0df20a5811a245a5ac3d0`) -- Run `python -B -S verify_wang_guo_conj42.py`.

## References

1. Z. Wang and W. Guo, *The separator-based derivations for arrangements of monomial groups*, arXiv:2610.06098v1 (2026). URL: https://arxiv.org/abs/2610.06098v1
2. P. Orlik and H. Terao, *Arrangements of Hyperplanes*, Grundlehren der mathematischen Wissenschaften 300, Springer-Verlag, Berlin (1992). DOI: 10.1007/978-3-662-02772-1
3. K. Saito, *Theory of logarithmic differential forms and logarithmic vector fields*, Journal of the Faculty of Science, the University of Tokyo, Section IA, Mathematics 27 (1980), no. 2, 265--291.
4. P. H. Edelman and V. Reiner, *Free hyperplane arrangements between A_{n-1} and B_n*, Mathematische Zeitschrift 215 (1994), no. 1, 347--365. DOI: 10.1007/bf02571719
5. R. P. Stanley, *Supersolvable lattices*, Algebra Universalis 2 (1972), no. 1, 197--217. DOI: 10.1007/bf02945028
6. M. Feigin, Z. Wang, and M. Yoshinaga, *Integral expressions for derivations of multiarrangements*, International Journal of Mathematics 36 (2025), no. 4, Art. 2450085. DOI: 10.1142/s0129167x2450085x
7. T. Abe and H. Terao, *Multiple addition, deletion and restriction theorems for hyperplane arrangements*, Proceedings of the American Mathematical Society 147 (2019), no. 11, 4835--4845. DOI: 10.1090/proc/14592
8. T. Hoge, T. Mano, G. Rohrle, and C. Stump, *Freeness of multi-reflection arrangements via primitive vector fields*, Advances in Mathematics 350 (2019), 63--96. DOI: 10.1016/j.aim.2019.04.044
9. M. Cuntz and P. Mucksch, *MAT-free Reflection Arrangements*, The Electronic Journal of Combinatorics 27 (2020), no. 1, Art. P1.28. DOI: 10.37236/8820
10. M. Torielli and S. Tsujie, *Freeness of Hyperplane Arrangements between Boolean Arrangements and Weyl Arrangements of Type B_l*, The Electronic Journal of Combinatorics 27 (2020), no. 3, Art. P3.10. DOI: 10.37236/9341
11. T. N. Tran and S. Tsujie, *MAT-free graphic arrangements and a characterization of strongly chordal graphs by edge-labeling*, Algebraic Combinatorics 6 (2024), no. 6, 1447--1467. DOI: 10.5802/alco.319
12. T. Abe, L. Kuhne, P. Mucksch, and L. Muhlherr, *Projective dimension of weakly chordal graphic arrangements*, Algebraic Combinatorics 8 (2025), no. 1, 157--174. DOI: 10.5802/alco.403

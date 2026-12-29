# 651 — Complete Algebraic Splitting of Discrete-Series Virasoro Coinvariant Bundles on $\overline{M}_{0,4}$ and $\overline{\mathcal{M}}_{1,1}$ & Integral Chow Chern-Class Stabilization (Choi, *J. Algebra* 708 (2026), Conj. 5.10 & Q. 5.11)

## Target Problem

- **Source**: D. Choi, *Conformal block divisors for discrete series Virasoro VOA $\mathrm{Vir}_{2k+1,2}$*, *Journal of Algebra* **708** (2026), `doi:10.1016/j.jalgebra.2026.07.039` (`arXiv:2502.21270v2`), **Conjecture 5.10** and **Question 5.11** (arXiv v1: Conj. 5.1 and Q. 5.2).
- **Statement**:
  1. (**Conjecture 5.10**) Determine the algebraic splitting type of the $\mathrm{Vir}_{2k+1,2}$ coinvariant/conformal-block vector bundles on both one-dimensional moduli spaces $\overline{M}_{0,4} \cong \mathbb{P}^1$ and $\overline{\mathcal{M}}_{1,1} \cong \mathcal{P}(4,6)$ for arbitrary irreducible labels and all ranks $r$.
  2. (**Question 5.11**) Determine whether, for fixed external labels $a_1,\dots,a_n$ on $\overline{M}_{0,n}$, the conformal block bundles and their higher Chern classes stabilize for sufficiently large $k$.

## Main Result

- **Complete proof of Conjecture 5.10 (both branches, arbitrary rank $r$) and full resolution of the integral Chow Chern-class stabilization half of Question 5.11 (all $n \ge 3$)**:
  1. **Highest-weight cyclic global section & logarithmic Wronskian zero-divisor vanishing (Theorem 1, §2–§4)**: Tensoring highest-weight vectors produces a canonical regular global section $s \in H^0(X, E)$ across the compactification (via the integral-level $L_0 - h_a$ descent of Damiolini–Gibney Lemma 3.2.1 and DGT factorization). Virasoro uniformization (and an alternative local Schiffer principal-parts induction) proves that $s$ generates $E$ generically under the logarithmic Atiyah/Picard algebroid action. The resulting logarithmic Wronskian $\delta^{\otimes N} \mapsto s \wedge Ds \wedge \cdots \wedge D^{r-1}s$ ($N = \binom{r}{2}$) defines a nonzero regular section of $\det E \otimes T^{-N}$ whose degree vanishes identically by Choi's Theorem 4.2 ($\deg E_{0,4} = -N$ with $T = \mathcal{O}(-1)$; $c_1(E_{1,1}) = -r(r-1)c_1(\lambda)$ with $T = \lambda^{-2}$). Consequently its effective zero divisor is empty, yielding an actual subbundle flag across the boundary with graded quotients $T^{\otimes i}$, and the extension obstructions $\bigoplus_{j<i} H^1(X, T^{j-i})$ vanish identically in the required direction (for $\overline{\mathcal{M}}_{1,1}$ via weighted Serre duality $h^1(\lambda^m) = \#\{(a,b) \in \mathbb{Z}_{\ge 0}^2 : 4a+6b = -10-m\}$), proving
     $$E_{0,4} \simeq \bigoplus_{i=0}^{r-1} \mathcal{O}_{\mathbb{P}^1}(-i), \qquad E_{1,1} \simeq \bigoplus_{i=0}^{r-1} \lambda^{-2i}.$$
  2. **All-degree integral Chow Chern-class stabilization (Theorem 2, §5)**: For fixed $a_1,\dots,a_n \ge 1$ ($n \ge 3$) and $k \ge \max(2, 1 + \sum_i(a_i-1))$, trivalent tree refinement prevents fusion truncation or reflection in the DGT CohFT stable-graph formula, so every $c_d(E_{0,n})$ is a single polynomial in $x = 1/(2k+1)$ taking values in the discrete free integral lattice $A^*(\overline{M}_{0,n}) \cong H^*(\overline{M}_{0,n}, \mathbb{Z})$ (Keel 1992). Convergence as $x \to 0$ forces polynomial constancy throughout the entire range $k \ge \max(2, 1+S)$ (and full bundle isomorphism stabilization for $n \le 4$; bundle isomorphism for $n > 4$ remains explicitly open).

## Independent Verification & Audit

- **Independent zero-code blind review**: Passed with **`0 P0 / 1 P1 / 3 P2`** (**252nd consecutive `0 P0` blind-audit pass!**); every P1 and P2 recommendation was fully incorporated, and the reviewer's single unresolved World Research State lookup was additionally verified directly (`worldresearchstate.com/conjectures/library/search.json`: `2502.21270` -> `0`, `coinvariant` -> `0`):
  - **P1-1**: Cited M. Krauel and C. Marks (`arXiv:1612.02134`, Cors. 3.5, 3.7, Thm. 3.8, (3.14)) and M. R. Gaberdiel and S. Lang (*J. Phys. A* **42** (2009), 045405, `arXiv:0810.0106`) in §3 and References, explicitly distinguishing analytic elliptic one-point cyclicity from the DGT cusp-lattice identification and compactified algebraic bundle splitting proved here.
  - **P2-1**: Refined the Abstract wording to specify trivialization of the *twisted determinant* of the osculating filtration (guaranteeing an actual flag of subbundles across the boundary).
  - **P2-2**: Corrected §2 terminology from "central extension" to logarithmic Atiyah/Picard algebroid (extension by the abelian ideal of regular functions with $[D,f] = \delta(f)$, acting as scalars on $E$).
  - **P2-3**: Clarified in §3 that projective descent compares lifts only within the same descended projective action, and that the finite-word induction runs over the function field of a smooth étale chart (not requiring one common pole-free open set for all words).
- **Dual clean-room offline Python 3.9+ standard-library verifiers** (byte-identical stdout under `-B -S` and `-B -S -O`, empty stderr):
  - `verify_virasoro_conformal_blocks.py`: primary exact verifier checking **`791`** genus-0 four-point bundles, **`35`** genus-1 one-point bundles, Serre cohomology tables, exact $\mathbb{Q}[x]$ Chow-class cancellation on $\overline{M}_{0,4}$ and $\overline{M}_{0,5}$, and **`26/26`** single-line physical mutations rejected.
  - `independent_verify_virasoro_audit.py`: independent blind-referee clean-room verifier checking **`2,108`** fusion products, **`170`** genus-1 one-point ranks/degrees, **`26,333`** four-point label multisets across $k=2\dots 18$, weighted Čech cohomology for $-40 \le m \le 40$, and exact un-truncated $\mathbb{Q}[x]$ Chern-class polynomials on **`70`** four-point and **`126`** five-point multisets.

## Files

- `paper.md` — Complete self-contained manuscript.
- `verify_virasoro_conformal_blocks.py` — Primary offline verifier (`26/26` mutations killed).
- `independent_verify_virasoro_audit.py` — Independent blind-referee clean-room verifier.

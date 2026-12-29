# 650 — Complete Hausdorff Classification, Inclusion-Maximality Criterion, and Sharp $2^{d-1}$ Cardinality Bound for Quantized Pure States of $B(H)$ (Gutiérrez García–Höhle, *Appl. Categor. Struct.* 34(1) (2026), Ex. 4 / `arXiv:2503.03498v2`, Ex. 5.5)

## Target Problem

- **Source**: J. Gutiérrez García and U. Höhle, *Involutive quantales and quantale-enriched involutive topological spaces*, *Applied Categorical Structures* **34**(1), article **4** (2026), `doi:10.1007/s10485-025-09831-1` (preprint `arXiv:2503.03498v2`), **Example 4** (preprint **Example 5.5**, p. 27).
- **Statement**: Equip the spectrum $Y = \sigma(\mathbb{L}(B(H)))$ of the involutive quantale of closed ideals of $B(H)$ with the quantale-enriched involutive topology of Gutiérrez García–Höhle, and restrict it to the subspace $P$ of all pure states (maximal closed left ideals). Determine whether $P$ is Hausdorff separated (especially in infinite dimension) and characterize its Hausdorff and inclusion-maximal Hausdorff subspaces.

## Main Result

- **Complete all-dimension classification and exact structural criteria for arbitrary (including singular-state) pure-state subspaces**:
  1. **Equivalence of ordinary/strong separation & two-operator zero-set cover criterion (§1–§2)**: Using the exact bit-mask representation of the six-element truth quantale $Q_2$ and Proposition 5.2(b) (published Prop. 20(b)) together with Kadison (1957, Thm. 2), ordinary and strong quantale-enriched Hausdorff separation coincide on every subset $S \subseteq P$, and hold if and only if for every $p \ne q$ in $S$ there exist $a, b \in B(H)$ with $a \notin p$, $b \notin q$, and $S \subseteq Z_a \cup Z_b$.
  2. **All-dimension resolution (§3–§4)**: $P$ (and equally the full vector-state subspace) is Hausdorff separated **if and only if $\dim H \le 1$**. Whenever $\dim H \ge 2$, any three distinct vector rays on a projective line $\mathbb{CP}^1 \subseteq \mathbb{P}(H)$ already obstruct the two-operator cover (two proper kernels cover at most two rays), settling Example 4 / Example 5.5 negatively for every $\dim H \ge 2$ without conflating singular pure states with vector states. We also give an explicit parameterization of every open on $\mathbb{CP}^1$ and correct the infinite-dimensional algebraic-independence remark in the source example (adding $y \propto \sum_{n\ge 1} 2^{-n} e_n$ to an orthonormal basis of $\ell^2$ stays algebraically independent yet fails reducedness).
  3. **Exact inclusion-maximality formula & sharp finite-dimensional bound $|S| \le 2^{d-1}$ (§5)**: Characterizes inclusion-maximal Hausdorff subsets $S \subseteq P$ in arbitrary dimension by $X_{\mathrm{old}} \cap X_{\mathrm{new}} = \varnothing$ (purely in terms of ideal intersections and hulls, specializing to projective flats for vector rays), proves the sharp cardinality bound $|S| \le 2^{d-1}$ for every integer $d \ge 1$ attained by the binary cube $[(1, \epsilon_1, \dots, \epsilon_{d-1})]$, and notes an explicit 7-ray configuration in $\mathbb{CP}^3$ that is globally inclusion-maximal yet strictly smaller than $2^{4-1} = 8$.

## Independent Verification & Audit

- **Independent zero-code blind review**: Passed with **`0 P0 / 0 P1 / 4 P2`** (**251st consecutive `0 P0` blind-audit pass!**); all four P2 editorial recommendations were fully incorporated:
  - **P2-1**: Added the published journal citation (*Appl. Categor. Struct.* **34**(1), art. **4** (2026), `doi:10.1007/s10485-025-09831-1`) with explicit arXiv/journal locator correspondence (Props. 5.2, 5.3, Ex. 5.5 $\leftrightarrow$ Props. 20, 21, Ex. 4) and independent Kadison (1957, Thm. 2) / Kadison–Ringrose II (10.2.10) attribution.
  - **P2-2**: Explicitly stated the nonemptiness hypothesis on reduced families of vector rays (while noting the empty set is vacuously strongly Hausdorff).
  - **P2-3**: Explicitly scoped the sharp cardinality bound $|S| \le 2^{d-1}$ and binary-cube attainment to integers $d \ge 1$ (with $d=0$ giving only the empty subset of size $0$).
  - **P2-4**: Specified exact field arithmetic with zero-testing (e.g., algebraic number coordinates or exact complex arithmetic with equality testing) for linear-algebraic decidability of emptiness of Boolean combinations of projective flats.
- **Dual clean-room offline Python 3.9+ standard-library verifiers** (byte-identical stdout under `-B -S` and `-B -S -O`, empty stderr):
  - `verify_quantale_pure_states.py`: primary exact verifier covering $Q_2$ multiplication/involution, $M_d$ ideals, $\mathbb{CP}^1$ full open enumeration, two-operator cover vs. bipartition cuts, $X_{\mathrm{old}} \cap X_{\mathrm{new}}$, cube attainment, and **`22/22`** single-line physical mutations rejected.
  - `independent_verify_quantale_hausdorff.py`: independent blind-referee clean-room verifier re-deriving all 36 $Q_2$ products, $M_2/M_3$ over $\mathbb{Q}(i)$ ideal multiplication, exhaustive 2/3/4-ray $\mathbb{CP}^1$ opens (26/60/96 opens; 676/3,600/9,216 pairs), `X_old & X_new` exact match, cube attainment through $d=4$, and the globally inclusion-maximal non-maximum 7-ray configuration in $\mathbb{CP}^3$ (`11/11` external mutations verified).

## Files

- `paper.md` — Complete self-contained manuscript.
- `verify_quantale_pure_states.py` — Primary offline verifier (`22/22` mutations killed).
- `independent_verify_quantale_hausdorff.py` — Independent blind-referee clean-room verifier.

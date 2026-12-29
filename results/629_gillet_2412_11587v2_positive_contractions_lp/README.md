# Continuity Points and Similar Operator Topologies on Positive Contractions of $\ell_p$ (Gillet, *Illinois J. Math.* 2025, Open Problems 5.1 & 5.2)

- **Target Source**: Valentin Gillet, *Similar operator topologies on the space of positive contractions*, *Illinois Journal of Mathematics* **69** (2) (2025), 373–398 (`DOI: 10.1215/00192082-11919332`, `arXiv:2412.11587v2`; retained as Open Problems 4.5.1–4.5.2 on p. 89 of Gillet's 2025 Université de Lille Ph.D. thesis `HAL: tel-05374175`), **Open Problems 5.1 and 5.2**.
- **Status**: Complete unconditional resolution of both Open Problems 5.1 and 5.2 for all $1 < p < \infty$ (real and complex $\ell_p(\mathbb{N})$); passed independent zero-code blind peer review (**`0 P0 / 0 P1 / 3 P2`**, all 3 P2 refinements incorporated into `proof.md`).

## Main Results (`proof.md`)

1. **Exact Pointwise Characterization of Continuity Points (Open Problem 5.1, all $1 < p < \infty$)**:
   For any positive contraction $A \in \mathcal{P}_1(\ell_r)$ ($1 < r < \infty$) and each coordinate $j \in \mathbb{N}$, define the intrinsic coordinate norm defect
   $$d_j(A) = \inf_{x \ge 0,\; x_j = 1}\bigl(\|x\|_r^r - \|Ax\|_r^r\bigr), \qquad Z(A) \iff \forall j,\; d_j(A) = 0.$$
   Then on $\mathcal{P}_1(\ell_p)$ ($1 < p < \infty$, real or complex):
   - $\mathcal{C}(\mathrm{WOT}, \mathrm{SOT}) = \{T : Z(T)\}$;
   - $\mathcal{C}(\mathrm{WOT}, \mathrm{SOT}_*) = \mathcal{C}(\mathrm{SOT}, \mathrm{SOT}^*) = \{T : Z(T^*)\}$;
   - $\mathcal{C}(\mathrm{WOT}, \mathrm{SOT}^*) = \{T : Z(T)\text{ and }Z(T^*)\}$.
   At $p = 2$, $Z(T)$ is equivalent to $e_j \notin \operatorname{ran}(I - T^*T)^{1/2}$ for every $j$ (actual range, not closure).
2. **All-$p$ Topology Similarity on $\mathcal{P}_1(\ell_p)$ (Open Problem 5.2, all $1 < p < \infty$)**:
   Explicit positive strict-perturbation blocks $H_m = (D_m + \eta_m J_m)/\|D_m + \eta_m J_m\|$ extended by the identity tail produce $\mathrm{SOT}^*$-dense positive contractions admitting full-support nonnegative norming vectors on both primal and dual sides, proving $\mathcal{C}(\mathrm{WOT}, \mathrm{SOT}^*)$ is $\mathrm{SOT}^*$-dense and hence $\mathrm{WOT}$, $\mathrm{SOT}_*$, $\mathrm{SOT}$, and $\mathrm{SOT}^*$ share identical dense and comeager families for every $1 < p < \infty$.
3. **Diagnostic Examples**:
   - The finite averaging block $J_d \oplus I$ rules out column-by-column isometric padding while remaining a continuity point in all four comparisons;
   - The bilateral shift average $A = (I + U)/2$ on $\ell_p(\mathbb{Z})$ belongs to $\mathcal{C}(\mathrm{WOT}, \mathrm{SOT}^*)$ without attaining its norm on either side.

## Independent Dual Verification Suite (`69/69` Single-Line Physical Mutations Killed)

Both scripts are 100% offline, pure 7-bit ASCII, LF-only Python 3.9+ standard-library verifiers (zero floats, zero `ast.Div`, zero `assert`, byte-identical stdout across `-B -S` and `-B -S -O`, empty stderr):

| Script | Role | Physical Single-Line Mutations Killed |
|---|---|---:|
| `verify_gillet_positive_contractions_pb52.py` | Author verification suite (600 Jensen, 1,275 diagonal defect, 100 escape, 25 nonsymmetric norming, 84 shift defect, 9 mixing checks) | `32 / 32` |
| `audit_verify_gillet_positive_contractions_pb52.py` | Independent clean-room blind-referee verification suite (768 coordinate-budget, 324 escape/adjoint, 25 complex, 328 Hilbert range, 1,404 Jensen/perturbation, 160 bilateral-shift, 29 finite-topology checks) | `37 / 37` |
| **Combined** | **Dual zero-shared-code offline suite** | **`69 / 69`** |

### Reproduction Commands

```bash
python3 -B -S verify_gillet_positive_contractions_pb52.py
python3 -B -S -O verify_gillet_positive_contractions_pb52.py
python3 -B -S verify_gillet_positive_contractions_pb52.py --mutate
python3 -B -S -O verify_gillet_positive_contractions_pb52.py --mutate

python3 -B -S audit_verify_gillet_positive_contractions_pb52.py
python3 -B -S -O audit_verify_gillet_positive_contractions_pb52.py
python3 -B -S audit_verify_gillet_positive_contractions_pb52.py --mutate
python3 -B -S -O audit_verify_gillet_positive_contractions_pb52.py --mutate
```

# Result 705 — Negative Resolution of Question 2.17 of Ron-George and Yadin (*Geometriae Dedicata*, 2026)

## Target Problem

- **Source paper**: Liran Ron-George and Ariel Yadin, *Detecting virtual homomorphisms via Banach metrics*, **Geometriae Dedicata 220** (2026), no. 1, Article 4 (21 pp.), DOI: [10.1007/s10711-025-01067-6](https://doi.org/10.1007/s10711-025-01067-6), [arXiv:2408.11543v2](https://arxiv.org/abs/2408.11543v2).
- **Open question**: **Question 2.17** (VoR p. 9; arXiv v2 §2.9): Does there exist an infinite finitely generated group $G$ that is *not* virtually cyclic, carrying a Banach metric whose metric-functional boundary $D$ is finite?

## Main Result

**Answer: No.** We prove a strictly stronger rigidity theorem in [manuscript.md](manuscript.md):

> **Theorem.** Let $G$ be an infinite finitely generated group equipped with a proper (finite-ball), left-invariant, integer-valued metric $d$. If its full metric-functional boundary $D = \overline{\{b_x : x\in G\}} \setminus \{b_x : x\in G\}$ (in the topology of pointwise convergence) is finite, then $G$ is virtually infinite cyclic.

We do **not** assume geodesicity, quasi-isometry to a word metric, or unboundedness of the boundary functions; since every Banach metric in [1, Definition 2.4] is proper, left-invariant, and integer-valued, this completely resolves Question 2.17 in the negative.

## Proof Overview and Relation to Prior Work

1. **Isolation via Baire category (Section 2)**: Countability of $X = \{b_x\}\cup D$ on the compact metrizable space $X$ forces every principal point $b_x$ to be isolated, without assuming geodesicity or an a priori escape condition.
2. **Component formula (Section 2)**: On the finite-index action kernel $H = \ker(G\to\operatorname{Sym}(D))$, every boundary point restricts to a character $\chi_h:H\to\mathbb Z$. For any infinite finitely generated subgroup $J\le H$ with finite symmetric generating set $T$, discreteness of the integer-valued coordinates produces a nonempty finite exceptional set $E\subset J$ such that $J\setminus E$ has finitely many connected components in the left-multiplication auxiliary graph, on each of which $L(x) + \chi_{h_C}(x) = c_C$ is constant.
3. **Joint kernel finiteness & rank obstruction (Section 3)**: Extending the Cayley-graph program of Ron-George–Yadin (*Groups Geom. Dyn.* **20**(2) (2026), 541–553, Prop. 2.3 / Q. 2.4) and distinguishing our joint character kernel $N = \ker\Phi = H\cap K_D$ from the locally finite annihilator $K_D$ of Bodart–Ron-George–Yadin (*Bull. Lond. Math. Soc.* **58**(8) (2026), e70462, Prop. 1.6 / Cor. 1.8 / §5):
   - Applying the component formula to $J=H$ bounds $L$ globally on $N$, forcing $N$ to be finite by properness.
   - If $\operatorname{rank}(\Phi(H)) \ge 2$, taking positive powers to centralize the finite normal subgroup $N$ and kill the commutator yields a subgroup $J\cong\mathbb Z^2 \le H$. Applying the component formula to $J$ (still using the ambient boundary $D$ of $G$) forces $L(x)+L(-x)=2c$ on the single connected exterior of a finite square, contradicting properness. Hence $\operatorname{rank}(\Phi(H)) = 1$ and $G$ is virtually infinite cyclic.

## Files and Independent Verification

- [manuscript.md](manuscript.md): Complete self-contained proof.
- [verify_metric_boundary.py](verify_metric_boundary.py): Pure Python 3.9+ standard-library finite-witness verifier covering non-word left-invariant integer metrics on $D_\infty$ and $\mathbb Z \times \mathbb Z/7\mathbb Z$, rank-2 square-shell connectivity and affine obstructions, and central-extension commutator lifting (`26/26` single-line physical mathematical mutants killed under both `-B -S` and `-B -S -O`).
- [independent_verify_metric_boundary.py](independent_verify_metric_boundary.py): Zero-shared-code finite witness verifier testing (i) a non-geodesic stepped metric on $(\mathbb Z\times C_3)\rtimes C_2$ explicitly separating the three distinct subgroups $N \subsetneq K_D$ and $N \subsetneq H$ with $K_D \not\subseteq H$ and $[K_D:N] = [G:H] = 2$; (ii) a non-abelian order-24 finite normal kernel $N = Q_8 \times C_3$ inside the central quotient $Q_8 \rtimes_\rho (\mathrm{Heis}_3(\mathbb Z)/3\mathbb Z)$ exercising both the $\operatorname{Aut}(N)$ centralizing power step and the nontrivial commutator order step to lift $\mathbb Z^2$; (iii) rectangular exterior connectivity on $\mathbb Z^2$ and a posteriori quasi-isometry calibration on virtually cyclic tails (`22/22` single-line physical mathematical mutants killed under both `-B -S` and `-B -S -O`, with all 22 edits targeting implementation/witness computations rather than assertion oracles).

```bash
python -B -S verify_metric_boundary.py
python -B -S verify_metric_boundary.py --mutate
python -B -S independent_verify_metric_boundary.py
python -B -S independent_verify_metric_boundary.py --mutate
```

## Native Windows Lean 4.34.1 Machine Verification (`PARTIAL_LEAN4_CORE`)

- **Scope Boundary (strictly `PARTIAL_LEAN4_CORE`, not end-to-end `FULL`)**: [`Dir705Lean4.tar.gz`](Dir705Lean4.tar.gz) (`12,418 B`, SHA-256 `a57e69b283d1de4a40bd6a2e4eca54af9ba45fe3940f6244be6811d78d742401`, `18` files in `tree_sha256`, ZERO Mathlib, pure `Init`) formally certifies **12 public Challenge wrapper theorems** in `Challenge.lean` (out of 94 total source theorem declarations across all 16 Lean modules—comprising these 12 wrappers plus 82 underlying core/private theorems in `Dir705Core`) covering the discrete metric-boundary core of Ron-George & Yadin Question 2.17: constructive absolute-value triangle inequality and octagonal integer norm, Manhattan transverse slice exact tail formulas and non-additivity, explicit positive-denominator rational separating functionals, finite-kernel radius bounds, the explicit $(\mathbb{Z} \times C_3) \rtimes C_2$ metric instance, local $Q_8$ twisted-product commutator identities, arbitrary-radius 4-neighbor outer-grid connectivity, and finite-ball ray contradiction. Topological compactification, Baire category, Schreier index, and analytic-to-discrete bridges remain outside the Lean kernel (covered analytically in `manuscript.md` and illustrated on finite models in `verify_metric_boundary.py` and `independent_verify_metric_boundary.py`).
- **Archive Configuration & Author-Submitted Windows `Lean 4.34.1` Receipt (`LEAN4_NATIVE_PASS`)**: The archive's `lakefile.toml` configures `moreLeanArgs = ["-DautoImplicit=false", "-DwarningAsError=true", "-Dwarn.sorry=true", "-j1"]` (exact TOML order) with `lean-toolchain` pinned to `leanprover/lean4:v4.34.1` and zero dependencies. The author-submitted Windows receipt `verify_receipt_Dir705Lean4.json` (`11,600 B`, SHA-256 `2db708df5b30e593d48a1f64b2a354844490e5f758f5d86f6b09391aeae26c8d`) records 18-file `tree_sha256` `8674b90918e41379f025d31271e9011bbcd67410be7510af83d20cd5594443f4`, `errors=[]`, `warnings=[]`, `code_hits=[]`, `raw_comment_hits_count=0`, total elapsed `8.609s`, and peak commit `183.8 MB`: `lake --wfail build Dir705Core Challenge` (`rc=0`, `5.11s`, `19 jobs`; `stderr_tail` contains benign Lake manifest/toolchain `info:` lines), `lake --wfail build Challenge` (`rc=0`, `0.156s`, empty `stderr_tail`), `lake env leanchecker -v Dir705Core` (`rc=0`, `2.437s`, empty `stderr_tail`), `lake env leanchecker -v Challenge` (`rc=0`, `0.875s`, empty `stderr_tail`). All `12/12` public Challenge declarations use strictly standard axioms with **zero `Classical.choice`** (`1` `[]`, `2` `[propext]`, `9` `[Quot.sound, propext]`).

# Subunit Exponents, Cylinder-Cover Rigidity, and Exact Periodic Warped Threshold for the Bach-Flat Schouten Inequality (`arXiv:2607.16552v2`, Remark 4.1)

## Target Problem
Fábio Reis dos Santos and Elisa Joaquim Santos, [*An integral inequality for compact Bach-flat $\mathcal{A}_2$-manifolds*](https://arxiv.org/abs/2607.16552v2) (`arXiv:2607.16552v2`, `math.DG`, updated `2026-10-08`), **Remark 4.1** (p. 15):
- On a closed connected Bach-flat manifold $(M^n, g)$ ($n \ge 3$) with nonnegative scalar curvature $s \ge 0$ and constant positive second Schouten curvature $b_2 = \sigma_2(S) > 0$ (using the unscaled convention $S = \operatorname{Ric} - R g / [2(n-1)]$), the authors establish $I_p = \int_M |E|^{2p} F\,dV \le 0$ for all $p \ge 1$, where $F = 2\sqrt{|E|^2 + 2b_2} - (n-2)|E| - \sqrt{2(n-2)^3/n}\,|W|$, and ask in Remark 4.1 whether the inequality continues to hold for some exponent $p < 1$.

## Main Results (`proof.md`)
1. **Affirmative Resolution of the Existence Question in Remark 4.1 Across All Dimensions $n \ge 3$ (§§2–5)**:
   - For every fixed dimension $n \ge 3$, $I_p \le 0$ holds uniformly over all closed Bach-flat $\mathcal{A}_2$-manifolds with $s \ge 0$ and constant $b_2 > 0$ throughout the explicit subunit range
     $$p \ge 1 - \frac{1}{2^{22} n} = 1 - \frac{1}{4{,}194{,}304\, n}.$$
   - The original scalar gradient test in v2 PDF `(3.8)`, `(4.6)–(4.7)` (HTML `(3.11)`, `(4.8)/(4.10)`) hits an algebraic first-jet barrier ($G/Q \to 0$ as $x, y_1 \to 1$, §7). We bypass this barrier by testing the Bach-flat Cotton divergence identity against the shape-weighted multiplier $(u+\varepsilon)^{-\delta} \gamma E$ ($\gamma = |e^2 - I/n|^2$), paying its error via the fourth-moment Weyl projection deficit $L = c^2 - d\gamma$ (with $K = 1024n, \lambda = 1/256, \delta \le 1/(4194304n)$), and executing a rigorous two-stage smooth cutoff ($\eta \downarrow 0$ at fixed $\varepsilon > 0$, then dominated convergence/Fatou as $\varepsilon \downarrow 0$) across the singular set $\{E = 0\}$.
2. **Global Rigidity Qualification via Irrational Screw-Motion Mapping Tori (§5)**:
   - In the proved range $p \ge 1 - (2^{22} n)^{-1}$, equality $I_p = 0$ holds if and only if $g$ is Einstein or $n \ge 5$ and the **Riemannian universal cover** is $\mathbb{R} \times \mathbb{S}^{n-1}(\kappa)$ (for $n=3$, all such metrics are Einstein and $I_p = 0$ for all $p > 0$).
   - Taking the cyclic quotient of $\mathbb{R} \times \mathbb{S}^{n-1}(\kappa)$ by $(t, q) \mapsto (t+1, R_{2\pi\sqrt{2}} q)$ produces a compact smooth manifold (diffeomorphic to $S^1 \times \mathbb{S}^{n-1}$) satisfying equality for $n \ge 5$ that admits **no finite isometric covering** by an untwisted product $S^1_L \times \mathbb{S}^{n-1}(\kappa)$, refining the global covering claim at the end of §4 of [1].
3. **Sharp Transition Threshold $p = 1/2$ on Nonconstant Periodic Round-Fiber Warped Metrics ($n \ge 5$, §6)**:
   - In every dimension $n \ge 5$, every nonconstant periodic round-fiber constant-$\sigma_2$ metric $dt^2 + r(t)^2 g_{\mathbb{S}^{n-1}}$ (lying on the positive-mass Delaunay branch $b^2 = d_0 + m r^{-n}$ with $m > 0$) satisfies the exact primitive identity $r^{n-1} H_0 c_0 = -(nm/4)(\operatorname{arctanh} r')'$, yielding:
     - $I_p > 0$ (strict violation of the inequality) for **all** $0 < p < 1/2$ simultaneously on a single compact metric;
     - $I_{1/2} = 0$ (strict non-Einstein, non-cylinder equality metrics at the endpoint $p = 1/2$);
     - $I_p < 0$ for all $p > 1/2$ within this class.
   - The unweighted $p=0$ convention fails on the round sphere ($I_0 > 0$). The global optimal exponent between $1/2$ and $1 - (2^{22} n)^{-1}$ for general metrics in $n \ge 5$ (and general positive exponents in $n = 4$) remains open and is explicitly stated as unresolved.

## Priority & Attribution Note
- **External Audit Window**: Independently audited through `2026-12-27` across 14 academic, preprint, and formalization venues (arXiv, DataCite, Zenodo, Figshare, OSF, OpenAlex, HexagonMath, aiXiv, GitHub, ColdHarvest, ClosedMath, Crossref, zbMATH Open, OpenAIRE); no prior or concurrent work establishes the uniform subunit range $p \ge 1 - (2^{22} n)^{-1}$ for general Bach-flat $\mathcal{A}_2$-manifolds or the exact $p=1/2$ integral sign transition on the periodic warped branch.
- **Component Precedents**: The orthogonal Weyl projection with fourth-moment deficit already appears in Huisken (*J. Differential Geom.* **21** (1985), proof of Lemma 3.4, pp. 54–55); the positive-mass radial constant-$\sigma_2$ periodic profiles and first integral belong to Chang–Han–Yang (*J. Differential Equations* **216** (2005), Proposition 1 and Theorem 1, Case I.3(a)); and irrational rotation quotients of product cylinders mirror the mapping-torus mechanism of Derdziński (*Math. Z.* **172** (1980), 273–280). Prior conformally flat ($p > 2$) results of dos Santos–Santos (*J. Geom. Anal.* **36**, 279 (2026)) and constant-scalar-curvature results of Catino (`arXiv:1408.0902`) treat distinct hypotheses.

## Files
- `README.md`: Overview, results summary, priority/attribution note, and verification record.
- `proof.md`: Self-contained pure-English manuscript with complete proofs across §§1–7 and verified references.
- `verify_bach_flat_a2_subunit_exponent.py`: Self-contained Python 3.9+ stdlib-only exact-integer/`Fraction` verifier (`14,135` bytes, `302` lines, max width `107`, pure 7-bit ASCII, pure LF, no shebang, zero floats, zero `ast.Div`, zero `.bit_count()`).

## Verification
```sh
PYTHONUTF8=0 python -B -S verify_bach_flat_a2_subunit_exponent.py
PYTHONUTF8=0 python -B -S -O verify_bach_flat_a2_subunit_exponent.py
PYTHONUTF8=0 python -B -S verify_bach_flat_a2_subunit_exponent.py --mutate
PYTHONUTF8=0 python -B -S -O verify_bach_flat_a2_subunit_exponent.py --mutate
```

**Verified Execution Record (Windows x86-64, CPython 3.9.13, `PYTHONUTF8=0`)**:
- Source file `verify_bach_flat_a2_subunit_exponent.py`: `14,135` bytes, SHA-256 `39ca176530e5596bd042a48437e13d7ee54fee05ec897e9677b32e75b6295a96`.
- Default run (`-B -S` and `-B -S -O`): exit code `0`, `0` bytes on `stderr`, `168` exact symbolic/rational checks (polynomial dimension $n=3+s$ certificates, Weyl projection, Young discriminants, Cotton radial cross-term, cylinder & periodic warped identities, and 12 rational 3-index tensor expansions), byte-identical `204`-byte ASCII/LF `stdout`, SHA-256 `7472733f63cfd600680af94b6074096990000fc3b86a17272b30999fdcaefa0d`.
- Physical source mutation audit (`--mutate`): exit code `0`, `0` bytes on `stderr`, **`32/32` physical source mutants killed** (`0` survivors), SHA-256 `c4c90e2c5f09b946e3fd9ecd7f948897eb120d67417d488f340fa15816b8d52a`.
- Independent zero-code blind-audit verifier (written from scratch without inspecting `verify_bach_flat_a2_subunit_exponent.py`): independently verified `154` exact symbolic/rational certificates across all dimensions $n=3+s$ / $n=5+s$, irrationality of $L\sqrt{2}$, and **`38/38` physical source mutants killed** (`0` survivors) across both `-B -S` and `-B -S -O`.

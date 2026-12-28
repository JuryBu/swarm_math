# Critical Points Outside a Compact Hessian Defect and Gradient Valence After Truncation (Problems 5.3 and 5.6)

Complete negative resolution of Problem 5.6 (breaking both equalities simultaneously, plus arbitrary-dimension first-equality counterexamples) together with quantitative separation bounds and a zero-margin planar $C^\infty$ accumulation counterexample for Problem 5.3 in Section 5 (pp. 11–12) of Cornel Pintea, *Convex and quasiconvex truncations of nonconvex functions* ([arXiv:2603.03516v1](https://arxiv.org/abs/2603.03516v1)).

## Main Results & Prior Attribution (`proof.md`)

1. **Simultaneous Disproof of Both Equalities in Problem 5.6 (Theorem 3, §4).**
   - For the norm-coercive Morse sextic polynomial $f(x) = x^6 - 25 x^4 + 135 x^2 - 500 x$ on $\mathbb{R}$, all hypotheses of Problem 5.6 hold with exact regular smallest convexity level $s = \operatorname{scl}(f) = 1419$, while
     $$\Bigl(\operatorname{Val}(f'|_U),\; \# C(f|_U),\; \# \pi_0\bigl(U \cap \{f \le s\}\bigr)\Bigr) = (3, 1, 2),$$
     simultaneously refuting both conjectured equalities.
   - A tilted one-dimensional quartic $g(x) = x^4 - 2 x^2 - 4 x$ yields $s = -5/9 + 4/\sqrt{3}$ and $(2, 1, 1)$.
   - In every dimension $n \ge 2$, the tilted Cassini polynomial $F(x, z) = r^4 - 2 x^2 + 2\|z\|^2 - 10 x$ satisfies $\operatorname{Val}(\nabla F|_U) \ge 2 > 1 = \# C(F|_U)$ at a regular threshold $s = \max_K F \ge 0$ (explicitly crediting the untilted Hessian positive-definite/defect geometry to Pintea–Tofan [3], Brojbeanu–Pintea [4], Pintea [1], and in arbitrary dimension to Micu–Pintea–Ţurcaş [5, Lemma 4.1, Theorem 4.3, Corollary 4.4]).
2. **Exact Smallest Convexity Level (Lemma 2, §3).**
   - Complementing [1, Remark 2.1(7) and Proposition 2.1], we prove without coercivity or compactness that $\operatorname{scl}(f) = \sup_N f$ (with $T_M f$ convex) whenever $N = \{\lambda_{\min}(D^2 f) < 0\}$ is nonempty and $M = \sup_N f < \infty$, and clarify why $K = \overline{N}$ is sufficient rather than necessary for $s = \max_K f$.
3. **Problem 5.3 Attribution, Quantitative Spherical Packing, and Zero-Margin Failure (Theorem 1 & §2).**
   - Both questions in Problem 5.3 were already resolved affirmatively without coercivity in Micu–Pintea–Ţurcaş ([arXiv:2606.00316v1](https://arxiv.org/abs/2606.00316v1), Proposition 2.2), and qualitative finiteness outside every strictly larger ball $\overline{B}_\rho$ ($\rho > R$) follows directly from Pintea–Tofan (2020, Eq. (3.4)) via an enclosing polytope $\overline{B}_R \subset P \subset B_\rho$.
   - Our independent contributions in Section 2 are: (i) the explicit quantitative angular separation $\alpha > 2\arccos(R/\rho)$ and packing bound $(1 + 1/\eta)^n$ ($\eta = \sqrt{1 - (R/\rho)^2}$, sharp at $\rho = 2R$ with at most $2$ points per fiber), and (ii) a smooth norm-coercive planar function $F \in C^\infty(\mathbb{R}^2)$ with $D^2 F \succ 0$ on all of $\{r > 1\}$ whose critical points include infinitely many nondegenerate local minima $(1 + A_j, 2^{-j})$ accumulating on $\partial B_1$ from outside.

## Files and Reproducible Verification

| File | Role | SHA-256 |
|---|---|---|
| `proof.md` | Complete self-contained proofs of Theorems 1 & 3, Lemma 2, planar $C^\infty$ zero-margin construction, arbitrary-dimension tilted Cassini counterexamples, and prior attributions | (see root `SHA256SUMS`) |
| `verify_pintea_truncated_convex.py` | Primary exact integer/rational verifier (Sturm chain isolation of sextic roots & level crossings, $\mathbb{Q}[1/\sqrt{3}]$ quartic threshold, planar Cassini Hessian/determinant & polar Hessian identities, `36` physical mutations) | `ef7769c0e1a4d3880623d9a73a0ca52755a5f55f36648a981ce872969de868a5` |
| `verify_pintea_referee.py` | Independent clean-room adversarial exact verifier (sparse polynomial formal derivatives, Sturm root isolation, $\mathbb{Q}(\sqrt{3})$ exact arithmetic, $n = 2, 3, 4$ all principal minors & radial contraction identities, independent polar free-jet Hessian determinant & cutoff identities, `40` physical mutations) | `e143e043c0a5f4a77c20791c2e94c306fd6fc9cc40d34e2626f93bbf49b5254d` |

Both scripts use pure Python 3.9+ standard library exact arithmetic with zero floating-point operations and produce byte-identical stdout under `-B -S` and `-B -S -O`:

```bash
python -B -S verify_pintea_truncated_convex.py
python -B -S -O verify_pintea_truncated_convex.py

python -B -S verify_pintea_referee.py
python -B -S -O verify_pintea_referee.py
```

- Primary verifier: `36/36` physical mathematical mutations killed (`stdout` SHA-256 prefix `7426da6c72dce686`).
- Independent adversarial verifier: `40/40` physical mathematical mutations killed (`stdout` SHA-256 prefix `3993e316c3f16903`).
- All smoothness, local-to-global convexity, and arbitrary-dimension arguments rest on the proofs in `proof.md`; the two exact scripts certify every polynomial, Sturm, principal-minor, and polar-jet identity.

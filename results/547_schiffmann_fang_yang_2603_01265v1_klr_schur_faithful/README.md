# A Stratumwise Detection Theorem for the KLR-Schur Algebra of Coherent Sheaves on the Projective Line (Conjecture 3.6)

Complete affirmative resolution of Conjecture 3.6 (`conj:PolyRep`, p. 27) of Olivier Schiffmann and Fang Yang, *KLR-Schur algebra of coherent sheaves on the projective line: Tilting and PBW bases* ([arXiv:2603.01265v1](https://arxiv.org/abs/2603.01265v1)), over $\mathbb{C}$ with rational Borel–Moore homology and blockwise inverse limits over cofinal Harder–Narasimhan windows.

## Main Results & Prior Attribution (`proof.md`)

1. **Full-Class Faithfulness via Single-Window Stratumwise Detection (Theorem).**
   - For every nonzero effective class $\alpha$ (pure torsion, positive rank, or arbitrary mixed torsion) and every cofinal global window $Y_m = \mathrm{Coh}_\alpha^{I_m}$, every nonzero correspondence class $b_m \in H_i^{BM}(Z_{\lambda\mu}|_{Y_m})$ is detected by the restriction of a genuine global ordinary class $x \in H^*(X_\mu)$, proving faithfulness of the polynomial representation of $A_\alpha^{1/2}$ without any uniform bound on witness homological degrees across windows.
   - **Four-step mechanism:** (i) isolate the leading closed HN stratum $S_{V, t}$ where output single-flag purity ([SY, Corollary 2.8 & Lemma 1.1]) makes closed pushforward $H_*^{BM}(X_{\lambda, S}) \hookrightarrow H_*^{BM}(X_{\lambda, U})$ injective; (ii) pass to the splitting torsor and stratum framing torus $T = T_V \times T_t$, proving $H_*^T(Z_{\mathrm{fr}})$ is torsion-free over $H_T^*(\mathrm{pt})$ (Lemma 1) via cumulative-length stratification, equivariant iterated affine bundles ($\operatorname{Ext}^1(U_j, \text{torsion}) = 0$), hyperquot purity ([SY, Lemma 2.7]), and [MM, Lemma 2.9]; (iii) over the ordered fixed base $B = (\mathbb{P}^1)^t$ (accommodating support collisions), apply confluent Hermite interpolation ($\det M = \prod k! \prod (u_j - u_i)^{(N+1)^2} \ne 0$) to the two Künneth components of global tautological Chern characters to recover every component idempotent, divisor-drop class, and torsion-support generator over $\operatorname{Frac} H_T^*(\mathrm{pt})$ (Lemma 2); (iv) pair with Poincaré-dual monomials along the input projective factor $Q_w$ (without integrating over $B$) in inverse proper pushforward coordinates (requiring no smoothness on $Z_{\mathrm{fr}}$).
2. **Scope and Relationship to Prior Work.**
   - Pure torsion ($\operatorname{rk} \alpha = 0$) is already established in Maksimau–Minets (*IMRN* 2023, [arXiv:2010.01419](https://arxiv.org/abs/2010.01419), Proposition 3.15); noncritical quiver hearts are covered by Przeździecki ([arXiv:1907.03679v1](https://arxiv.org/abs/1907.03679v1), Proposition 4.4) and Varagnolo–Vasserot ([arXiv:0901.3992](https://arxiv.org/abs/0901.3992), Lemma 1.8(a)). Our contribution resolves the critical-slope $\nu = 1/2$ conjecture across all positive-rank and mixed-torsion classes within a single window at a time, and records the sharp count $10B + 3$ of nonempty relative-position strata in window $Y_{B+1}$ for [SY, Example 2.14].

## Files and Reproducible Verification

| File | Role | SHA-256 |
|---|---|---|
| `proof.md` | Complete self-contained geometric proof of the Theorem, Lemmas 1–2, Example 2.14 sharp counts, and prior attributions | (see root `SHA256SUMS`) |
| `verify_schiffmann_fang_yang_klr_schur.py` | Primary exact integer/polynomial verifier (Example 2.14 sharp windows $B = 0..9$ and explicit sheaf constructions, localized correspondence full-rank matrices across 6 positive-rank/mixed/torsion classes `9/98/50/98/196/36`, multi-jump & repeated-divisor global Chern spans, `33` physical mutations) | `6d627feec85912e8ca8bbd33577713f9ef0ab0df0e377b6b6171c0fafb2381ea` |
| `verify_schiffmann_fang_yang_referee.py` | Independent clean-room adversarial exact verifier (`480` explicit window-index witness grids for $B = 0..9$, Kronecker $(1,1)$ regular open localization countercheck, `15` exact Bareiss confluent Hermite determinant/rank controls, exact operator ranks `9/16/18/72/256` plus diagonal collision pullback `128` & distinct-word `(2,1)` rank `36`, `--mutate` `35` physical mutations) | `cc6e4bab5275f4386acdb17b243bf0efea74f1637283c69babe75e177b2c18e0` |

Both scripts use pure Python 3.9+ standard library exact arithmetic with zero floating-point operations and produce byte-identical stdout under `-B -S` and `-B -S -O`:

```bash
python -B -S verify_schiffmann_fang_yang_klr_schur.py
python -B -S -O verify_schiffmann_fang_yang_klr_schur.py

python -B -S verify_schiffmann_fang_yang_referee.py
python -B -S -O verify_schiffmann_fang_yang_referee.py
python -B -S verify_schiffmann_fang_yang_referee.py --mutate
python -B -S -O verify_schiffmann_fang_yang_referee.py --mutate
```

- Primary verifier: `33/33` physical mathematical mutations killed (`stdout` SHA-256 prefix `ee37de5aa10e54e6`).
- Independent adversarial verifier: `35/35` physical mathematical mutations killed (default `stdout` SHA-256 prefix `7e2c67536fa8cc38`, `--mutate` SHA-256 prefix `0df5f8c9c2ac288e`).
- Finite exact rank, Hermite, and witness-grid computations cross-check concrete strata; the all-class faithfulness theorem rests on the geometric proof in `proof.md`.

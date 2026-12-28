# Strict Decrease of the Numerical Index in Every Free Ultrapower (Question 3.7)

Complete negative resolution of Question 3.7 of Monika, Tattwamasi Amrutam, and Purbayan Dey, *On the convergence of numerical index via operator openings and ultraproducts* ([arXiv:2603.21311v2](https://arxiv.org/abs/2603.21311v2)), over both the real and the complex scalar fields and simultaneously for every free ultrafilter on $\mathbb{N}$.

## Main Results (`proof.md`)

1. **Single-Block Penalized Renorming & Exact $\ell_1$-Diffuse Ultrapower Splitting (Theorem 1).** For any finite-dimensional fiber $(E, h) = (\mathbb{K}^d, h)$ with $h(e_s) = 1$ and $h \le b := \|\cdot\|_1 \le C h$, equipping $W = \ell_1(\mathbb{N}; E)$ with the equivalent lattice norm $N(x) = \sup_j \bigl(b(x_j) + \sum_{i \ne j} h(x_i)\bigr) = R(x) + \sup_j \delta(x_j)$ ($\delta = b - h$) yields the uniform source lower bound $n(X) \ge C^{-2}$ across all bounded operators $T \in \mathcal{L}(X)$. Extending Cabello Sánchez's unpenalized moving-atom decomposition along $\Gamma = \mathbb{N}^{\mathbb{N}}/\mathcal{U}$, we prove that the penalized ultrapower norm retains an exact, error-free isometric $\ell_1$-direct-sum splitting $(X_{\mathcal{U}}, N_{\mathcal{U}}) = (\ell_1(\Gamma; E), R + \sup_\gamma \delta) \oplus_1 (D, R_{\mathcal{U}})$ for every free ultrafilter $\mathcal{U}$ on $\mathbb{N}$. Lifting fiber operators $B \in \mathcal{L}(E)$ coordinatewise on $D$ and by zero on the atomic summand establishes $n(X_{\mathcal{U}}) \le n(E, h)$.
2. **Explicit Strict Separation in Both Scalar Fields (Corollary 2).**
   - **Real scalars ($\mathbb{R}$):** Taking $E = \ell_2^2$ ($C = \sqrt{2}$) and the quarter-turn $J(s,t) = (-t,s)$ gives $n(X) \ge 1/2 > 0 = n(X_{\mathcal{U}})$ for every free ultrafilter $\mathcal{U}$ on $\mathbb{N}$.
   - **Complex scalars ($\mathbb{C}$):** Taking $E = \ell_{4/3}^2$ ($C = 2^{1/4}$) and the shift $B(s,t) = (t,0)$ gives $27 - 256 u(1-u)^3 = (4u-1)^2[16(1-u)^2 + 8(1-u) + 3] \ge 0$, hence $n(X) \ge 1/\sqrt{2} > 3^{3/4}/4 \ge n(X_{\mathcal{U}})$ (fourth powers $64/256 > 27/256$) for every free ultrafilter $\mathcal{U}$ on $\mathbb{N}$.
   - A finite-factor variant ($X_k$ on $k$ blocks, packaged via $c_0$- or $\ell_1$-sums) yields analogous strict drops for ultraproducts of finite-dimensional spaces.
3. **Full Gap Continuity at Both Counterexamples (Proposition 3).** Using the $\ell_1$-basis constant $K = C$, symmetric unit-sphere gap convergence $Q(X, Y_m) \to 0$ forces Banach–Mazur distortion $k_m \to 1$ and hence $n(Y_m) \to n(X)$ (via Finet–Martín–Payá and the sharp symmetric Bishop–Phelps–Bollobás modulus of Chica et al.), showing that the hypothesis of [arXiv:2603.21311v2, Theorem 3.6(ii)] is not necessary for its conclusion.

## Files and Reproducible Verification

| File | Role | SHA-256 |
|---|---|---|
| `proof.md` | Complete self-contained mathematical proof and literature attributions | (see root `SHA256SUMS`) |
| `verify_monika_2603_21311v2_num_index.py` | Primary exact rational/integer verifier (2,500 dual-face tests across 32 exposed vertices, exact fourth-power separation $27/256 < 64/256$, rotation/homogeneous-coefficient/diffuse-splitting/gap bounds, 35 physical mutations) | `297a7b03c2a3b7acd5b428594f3ea6929daf493b7b2c9991806838e0a60f6e4c` |
| `verify_monika_2603_21311v2_referee.py` | Independent adversarial exact verifier (exact polyhedral $K=3..6$ non-diagonal nilpotent operator norm/radius ratios $K/(K+1)$ over 5,436 indicator vectors, 1,904 mixed-state dilution checks, 1,681 polynomial calculus grid checks, 324 Gaussian-rational phase tests, 40 physical mutations) | `6920f05737c2c70e461d4959ec7fa70ec84b9d1c9a7cee203f6e44d6ddf12ac4` |

Both scripts use pure Python 3.9+ standard library exact arithmetic with zero floating-point operations and produce byte-identical stdout under `-B -S` and `-B -S -O`:

```bash
python -B -S verify_monika_2603_21311v2_num_index.py
python -B -S -O verify_monika_2603_21311v2_num_index.py
python -B -S verify_monika_2603_21311v2_num_index.py --mutations

python -B -S verify_monika_2603_21311v2_referee.py
python -B -S -O verify_monika_2603_21311v2_referee.py
python -B -S verify_monika_2603_21311v2_referee.py --mutations
```

- Primary verifier: `35/35` physical mathematical mutations killed (`--mutations` stdout SHA-256 prefix `4e4e786d81dc06f9`).
- Independent adversarial verifier: `40/40` physical mathematical mutations killed (`--mutations` stdout SHA-256 prefix `58c3d4a84a1dec78`).
- Finite verifications serve as adversarial diagnostics; universal claims over all free ultrafilters rest on the infinite-dimensional proofs in `proof.md`.

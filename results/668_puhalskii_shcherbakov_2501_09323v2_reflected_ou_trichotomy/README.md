# Complete Recurrence–Transience Classification for Reflected Graph Ornstein–Uhlenbeck Diffusions

## Summary

This directory resolves Conjecture 1 and corrects Lemma 5.2 of A. Puhalskii and V. Shcherbakov, *A diffusion limit for Markov chains with log-linear interaction on a graph*, Markov Processes Relat. Fields **31** (2025), no. 2, 127–142 (`doi:10.61102/1024-2953-mprf.2025.31.2.003`, `arXiv:2501.09323v2`), establishing the complete recurrence–transience classification for the normally reflected diffusion
$$dX(t) = (\alpha I + \beta A) X(t)\,dt + \sqrt{2}\,dB(t) + dL(t)$$
on the positive orthant $[0, \infty)^n$ for every finite connected simple undirected graph $G = (V, E)$ with $n = |V| \ge 2$ and every starting point $x \in [0, \infty)^n$.

Key contributions:

1. **Refutation of the Spectral-Threshold Transience Claim (Conjecture 1, Part 3)**: At the positive-interaction spectral threshold $\alpha < 0$, $\alpha + \beta \nu(G) = 0$, the diffusion is **null recurrent**, not transient as conjectured in [PS, §6]. Transverse Gaussian integrability along the Perron eigenvector $v > 0$ gives uniformly bounded-above-and-below cross-sectional mass, infinite total Gibbs mass, and $O(R^{-1})$ cutoff energy. Parts 1 and 2 hold as stated, and Part 3 holds once the spectral inequality is made strict ($\alpha + \beta \nu(G) > 0$).
2. **Counterexample to Lemma 5.2 (Necessity Direction)**: For $G = K_3$, $\alpha = 0$, $\beta = -c < 0$, the continuous orthant Gibbs integral evaluates explicitly to $Z = \pi^{3/2}/(2c^{3/2}) < \infty$, refuting the necessity of $\alpha < 0$ in [PS, Lemma 5.2] (and for $K_2$, $\alpha = -1, \beta = -2$, $-D$ is not ambiently positive definite yet the orthant density is integrable).
3. **Complete Graph-Combinatorial Classification on the Competitive Axis ($\alpha = 0, \beta < 0$)**: Define the maximum neighborhood deficiency $d = \max_{\emptyset \neq I \text{ indep.}}(|I| - |N(I)|)$ and the maximum length $\ell$ of a strictly nested chain $I_1 \subsetneq \cdots \subsetneq I_\ell$ of nonempty independent sets attaining $d$. Via logarithmic-shell prefix-gap expansion and homogeneous soft-to-hard Gibbs scaling, the shell mass scales as $B(t) \asymp e^{dt} t^{\ell - 1}$. Matching upper bounds (radial cutoffs) and lower bounds (an explicit globally injective family of curves exploring the optimal-layer simplex shares with exact Jacobian $J \asymp e^{dt} t^{\ell - 1}$ and Cauchy–Schwarz capacity bound) prove:
   - **Positive recurrent** iff $d < 0$;
   - **Transient** iff $d > 2$, or $d = 2$ and $\ell \ge 3$;
   - **Null recurrent** in all remaining cases (including $d = 2, \ell \in \{1, 2\}$).
   An explicit family of trees (center with 3 leaves plus $q \in \{0, 1, 2\}$ length-2 arms) realizes $d = 2$ with $\ell = q + 1$, exhibiting the sharp null-recurrent-to-transient transition at $\ell = 2 \to 3$.

## Contents

- `paper.md`: Complete, self-contained proof (zero-current Dirichlet form reversibility, Fukushima decomposition, Girsanov transfer to every starting point, spectral-boundary null recurrence, logarithmic-shell scaling, and curve-family capacity lower bound).
- `verify_reflected_ou_trichotomy.py`: Exact rational/algebraic offline verifier checking generator/current identities, Perron spectra, all `771` connected labelled graphs on `n = 2..5` vertices, the 8-vertex $\ell = 3$ curve Jacobian, and `20/20` physical single-line mutation kills.
- `independent_verify_reflected_ou_trichotomy.py`: Independent zero-shared-code offline exact verifier checking Green's identities, exact quadratic-field Perron positivity on 5 graphs, brute-force $(d, \ell)$ and prefix-gap identities across `16` graph families (`15,882` ordered independent sets), `12` multi-affine curve-family Jacobian grids across $\ell = 1..4$, Beta-integral reduction for $K_3$, and `30/30` physical single-line mutation kills.

## Verification

Run both independent verifiers under Python 3.9+ (pure standard library, offline, byte-identical under `-B -S` and `-B -S -O`):

```bash
python -B -S verify_reflected_ou_trichotomy.py
python -B -S verify_reflected_ou_trichotomy.py --mutate
python -B -S independent_verify_reflected_ou_trichotomy.py
python -B -S independent_verify_reflected_ou_trichotomy.py --mutate
```

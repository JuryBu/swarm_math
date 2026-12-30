# Recovering Full Branch Expansions from the Magnetic Steklov Spectrum on a Surface

## Problem Source
- **Paper**: Mihajlo Cekić and Anna Siffert, *Magnetic Steklov problem on surfaces*, *Journal of Functional Analysis* **289** (2025), no. 12, article 111159, 47 pp., DOI: `10.1016/j.jfa.2025.111159`, `arXiv:2410.08591v2`.
- **Target**: **§1.5 Perspectives** (published VoR p. 9, `magnetic-steklov.tex:272`), asking whether the unlabelled magnetic Steklov spectrum $\mathrm{Spec}(\Lambda_{g,A,q})$ uniquely determines all inverse-power asymptotic coefficients $(b_k^{(j)})_{k \ge 0}$ in Theorem A under the hypotheses of Theorem C(2) (distinct boundary lengths and normalized fluxes avoiding $1/4, 3/4 \bmod 1$).

## Main Results
1. **Complete Affirmative Resolution for Intrinsic Marked-Lattice Pairs (No Length-Independence Needed)**:
   - Rewriting each branch in the gauge-invariant physical energy coordinate $x = a_j n + u_{j,\pm}$ as $\lambda_{j,\pm}(n) \sim x + H_{j,\pm}(x)$ ($H_{j,\pm}(x) = \sum_{d \ge 1} h_{j,\pm,d} x^{-d}$), we prove that within the class of [1, Theorem C(2)], $\mathrm{Spec}(\Lambda_{g,A,q})$ uniquely determines for every boundary length $\ell(N_j)$ the complete marked-lattice multiset $\{(a_j\mathbb{Z}+u_{j,+}, H_{j,+}), (a_j\mathbb{Z}+u_{j,-}, H_{j,-})\}$—assigning each complete series to its exact affine lattice when $\alpha_j \notin \{0,1/2\}$, and recovering the exact unordered pair of complete series (counted with multiplicity) in one common $x$-coordinate when $\alpha_j \in \{0,1/2\}$.
   - **Step 1 (Commensurability Windows & Joint Jet Extraction)**: Partition steps into rational-ratio classes with common period $T$. Using one-dimensional irrational-rotation equidistribution and a finite union bound $\sum 6\delta/a' < 1$ over foreign classes (requiring no multi-dimensional rational independence), isolate positive-lower-density windows $(x_n-\delta, x_n+\delta)$ containing precisely the branches passing through $x_n = v + nT$, and recover the exact multiset of *complete* formal marks $m_v(H)$ via lexicographic recursive limits.
   - **Step 2 (Step-Descending Complex Character Inversion)**: Process circles in strictly decreasing step order $a$ via $F_a(H) = \frac{a}{T}\sum_{v \in V} m'_v(H) e^{2\pi i v/a}$. All smaller steps $a' < a$ vanish identically by geometric-sum cancellation ($0 < a'/a < 1 \implies e^{2\pi i a'/a} \ne 1$, $(e^{2\pi i a'/a})^{T/a'} = 1$). When $\theta \in (0,1/2)\setminus\{1/4\}$, the $2\times 2$ real system $F_a(H) = c_+ z + c_- \bar{z}$ has determinant $-\sin(4\pi\theta) \ne 0$, uniquely recovering $(c_+, c_-)$; when $\theta \in \{0,1/2\}$, $F_a(H)/z = c_+ + c_-$ recovers the combined multiplicity cleanly.
2. **Sharpness of the Orientation Quotient (Immediate Corollary of [1, Prop. 2.1 & Thm. A])**:
   - Physically prescribed directional signs $b_k^{(j)}(+1)$ are not audible even at zero flux ($\alpha = 0, p = 0$): on the Euclidean unit disk with $A_t = it(1-x^2-y^2)(x\,dy - y\,dx), q = 0$, complex conjugation makes $\pm A_t$ strictly isospectral while flipping $b_2(+1) = t \mapsto -t$ (explicitly credited to [1, Proposition 2.1, Theorem A, Remark 5.1]).

## Contents & Independent Verification
- `manuscript.md`: Complete short paper incorporating all independent referee refinements (explicit restriction to pairs in the [1, Theorem C(2)] class, explicit $n = |n_{\mathrm{signed}}|$ and integer lift $p_j$ conventions, coincident half-flux common-$x$ clarification, and precise role-by-role attribution to [1, Lemma 4.1 Step 1, Lemmas 4.3/4.5/4.6, Remark 5.1], [2, Prop. 6.3 Step 3], and Girouard--Parnovski--Polterovich--Sher [3, Remark 2.10]).
- `verify_magnetic_steklov_branches.py`: Primary offline pure Python 3.9+ standard-library exact rational/cyclotomic verifier checking $160$ radial Riccati coefficient equalities, $308$ exact marked-lattice cyclotomic inversions, $120$ unlabelled window Lagrange reconstructions, quarter-flux cancellation, and `24/24` physical single-line mathematical mutations (`--mutate`).
- `independent_verify_magnetic_steklov.py`: Zero-shared-code independent verifier written from scratch directly from `manuscript.md`, verifying exact radial variational energy integrals $\int_0^1 r^{2n-1} b(r)\,dr$ and $\int_0^1 r^{2n-1} b(r)^2\,dr$ (independent of the Riccati ODE), direct $2\times 2$ cyclotomic-field determinant inversion $\det = -\sin(4\pi\theta)$ on fresh multi-step commensurate systems (period $T=30$ and $T=60$), exact $8\times 8$ lower-triangular binomial reindexing matrix inversion $M(a,h) M(a,h)^{-1} = I_8$ plus half-flux order-by-order mismatch counterexample, Vandermonde Gaussian-elimination jet recovery under crossing $O(x^{-6})$ identical-mark perturbations, and `22/22` independent physical single-line mathematical mutations (`--mutate`).

```bash
python -B -S verify_magnetic_steklov_branches.py
python -B -S -O verify_magnetic_steklov_branches.py
python -B -S verify_magnetic_steklov_branches.py --mutate
python -B -S independent_verify_magnetic_steklov.py
python -B -S -O independent_verify_magnetic_steklov.py
python -B -S independent_verify_magnetic_steklov.py --mutate
```

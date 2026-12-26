# Quadratic-Size Rational PSD Witnesses for Rank Loss in the Real Elliptope (`arXiv:2612.40367v1`, Section 5)

## Overview

In *The Grothendieck Landscape for a Class of SDPs* (`arXiv:2612.40367v1`, Section 5, Lemma 5.1 & Proposition 5.2), Z. Liu, B. Ma, and J. Zhang ask whether polynomial-size positive semidefinite (PSD) cost matrices exist for which *every* rank-$r$ feasible point on the real elliptope $\mathcal{E}_m$ incurs an $\Omega(1/r)$ relative objective loss relative to the full SDP optimum, and what the sharp order of the minimum witness size is.

Defining $N_c(r) = \min\{m : \exists\, 0 \neq A \succeq 0,\; 1 - v_r(A)/v_\infty(A) \ge c/r\}$, this directory establishes:

1. **Theorem 1 (Order-Sharp Quadratic Matrix-Order Bounds Across $0 < c < 1/16$):**
   - For every $d > r \ge 1$, the integer Pythagorean PSD cost $\sum_{i<j, s=\pm 1}\|3x_i + 4s x_j + 5y_{ij}^s\|^2$ on $d^2$ vertices achieves $1 - v_r/v_\infty \ge \frac{36(d-r)}{625 r(d-1)}$ (giving $N_{18/625}(r) \le 4r^2$ at $d=2r$). Replacing $(3,4,5)$ by rational Pythagorean triples proves $N_c(r) = \Theta_c(r^2)$ for every fixed $0 < c < 1/16 = 0.0625$, matching the Pataki extreme-point lower bound $N_c(r) \ge T_{r+1} = (r+1)(r+2)/2$.
   - Using one auxiliary per pair ($T_d = d(d+1)/2$ vertices), $(3,4,5)$ certifies exact minimum matrix orders $N_{9/5000}(r) = (r+1)(r+2)/2$ for $1 \le r \le 15$, and $(20,21,29)$ extends exactness to $r=16$ ($N_{9/5000}(16) = 153$).
2. **Independent Response-Free Sparse Tight-Frame Proof:** On $d^2$ vertices ($d = 2r+1$) with no auxiliary response variables, factor-norm duality $v_r(A) = \max (\mathbb{E}\sqrt{u^\top Q u})^2$ yields $1 - v_r/v_\infty \ge 9/(5000r)$ without spherical designs or random sampling.
3. **Constraint Graphs, Ball Relaxation & Rational KKT/Hessian Certificates:** Explicit sufficient order $n \ge 4(\Delta+1)r^2$ (and $4(\Delta+1)^3$ at $r=\Delta+1$) for Proposition 5.2 constraint graphs, equivalence under $0 \le X_{ii} \le 1$, and exact rational full-tangent KKT/LDL Hessian certificates distinguishing the linear local-trap threshold $2r$ from the quadratic representation-loss threshold $T_{r+1}$.

### Honest Positioning Against Prior Art
- As detailed in Section 7 of [proof.md](proof.md), lifting Vértesi--Pál's 2008 distance-sum $Z$-family (`arXiv:0712.4225`, p. 6; combined with Cohn--Kumar universal optimality) to an integer PSD objective already yields a quadratic-order corollary for coefficients $c < (17\sqrt{2}-24)/2 \approx 0.020815$. Our elementary Welch-bound and tight-frame constructions strictly extend the certified quadratic-order range across all $0 < c < 1/16 = 0.0625$ (including $18/625 = 0.0288$), eliminate universal-optimality dependencies, certify exact minimum orders $N_{9/5000}(r) = T_{r+1}$ through $r=16$, and provide exact rational second-order certificates. Approaching the sharp Grothendieck constant $\gamma(r)$ at minimal matrix order remains open.

## Files
- [proof.md](proof.md): Complete standalone paper with all proofs, explicit Vértesi--Pál comparison, and exact rational certificates.
- [verify_elliptope_sdp_mr.py](verify_elliptope_sdp_mr.py): Zero-float, stdlib-only exact rational verifier covering the tight-frame/projector bounds, exact small orders, local axial & simplex KKT/LDL Hessians (`29/29` physical source mutations killed in both `-B -S` and `-B -S -O` modes).

## Verification
```bash
python -B -S verify_elliptope_sdp_mr.py
python -B -S -O verify_elliptope_sdp_mr.py --mutate
```

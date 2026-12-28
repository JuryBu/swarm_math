# Exact Collapse of Equal-Volume Fibers and Complete Identification of the Smooth Wasserstein--Ebin Length Pseudodistance

## Target Problem

- **Source**: M. Bauer, P. W. Michor, and F.-X. Vialard, *The Wasserstein--Ebin Metric: A Geometric Lift of Unbalanced Optimal Transport to the space of Riemannian metrics*, [arXiv:2605.27086v1](https://arxiv.org/abs/2605.27086v1) (2026), Definitions 5.1, 5.3, Theorem 5.6, Lemmas 5.13--5.14, and the open nondegeneracy question immediately following Lemma 5.14 (pp. 21--22):
  On a closed smooth connected $d$-manifold $M$ with fixed transport background $b$ and reaction parameter $\Lambda > 0$, consider the smooth dynamic Wasserstein--Ebin (WE) length pseudodistance $d_{\mathrm{WE}}^b(g, k)$ induced by the kinetic energy
  $$\mathcal{E}(g, v, h) = \int_0^1 \int_M \Bigl(|v|_b^2 + \frac{d\Lambda}{4}\operatorname{tr}\bigl[(g^{-1}h)^2\bigr]\Bigr)\rho_g\,dt, \qquad \partial_t g = -\mathcal{L}_v g + h.$$
  Is the ambient WE geodesic distance nondegenerate on the space of Riemannian metrics $\operatorname{Met}(M)$ (in particular, does it separate metrics with the same Riemannian volume density)?

## Result Summary

We answer the open nondegeneracy question of Bauer, Michor, and Vialard **completely in the negative for every dimension $d \ge 2$**, establishing the exact global identity (`proof.md`):

$$d_{\mathrm{WE}}^b(g, k) = D_b(\rho_g, \rho_k) \qquad \text{for all smooth } g, k \in \operatorname{Met}(M),$$

where $D_b$ is the smooth Wasserstein--Fisher--Rao (WFR) length distance between the Riemannian volume densities $\rho_g, \rho_k$ with the same background metric $b$ and reaction parameter $\Lambda > 0$:

- **Exact Dimension Dichotomy (Theorem, §1)**: When $d = 1$, a volume density uniquely determines the metric, so $d_{\mathrm{WE}}^b$ is nondegenerate. When $d \ge 2$, the zero-distance equivalence classes are **precisely the equal-volume fibers** $\{\,k : \rho_k = \rho_g\,\}$, each of which has diameter strictly equal to $0$ (despite BMV's lower bound for unequal densities and restricted orbit result Lemma 5.14).
- **Standalone Smooth Flat $2$-Torus Counterexample with Two Independent Exact-Endpoint Repairs (§2)**: For the nonisometric unit-area flat tori $I$ and $Q_{1/2} = S_{1/2}^T S_{1/2}$ on $\mathbb{R}^2/\mathbb{Z}^2$ (separated by shortest-geodesic counts $4 \ne 2$), a high-frequency small-amplitude shear transport leg $P_t(x,y) = (x + tF(y), y)$ achieves $h = 0$ and horizontal action $O(n^{-2})$ while matching $Q_{1/2}$ outside return strips of area $\le \delta = 1/n$. Two distinct smooth exact-endpoint repairs drive total energy to $0$:
  1. **Volume-preserving SPD log repair**: stays inside the constant-density fiber at all intermediate times with total action $O(n^{-2} + \delta \log^2(1/\delta)) = O(\log^2 n / n)$.
  2. **Elementary narrow-band radial repair**: scales down only the thin return strips (never the bulk) with total action $O(n^{-2} + n^{-1})$ and no matrix logarithm.
- **Compactly Supported Local Null Moves & Full Equal-Volume Fiber Collapse (§§3--4)**: For any coordinate-cube transvection $A = I + a e_i \otimes dx^j$ ($i \ne j$, $a \in C_c^\infty$), an explicit globally smooth compactly supported transport-plus-repair homotopy yields $d_{\mathrm{WE}}^b(g, A^\top g A) = 0$ without resetting $b$. For arbitrary $g, k$ with $\rho_g = \rho_k$ in $d \ge 2$, setting $B = \exp(\frac{1}{2}\log(g^{-1}k))$ and applying a partition-of-unity factorization plus constructive Gaussian elimination and compactly supported $2\times 2$ cutoff transvections decomposes $B = A_1 \cdots A_N$ globally (without requiring a global frame, Moser's theorem, or any connectedness assumption), collapsing every equal-volume fiber to diameter $0$.
- **Conformal Lifting of WFR Paths & Material-Density Diagnostic (§§5--6)**: Lifting smooth WFR density paths via the conformal minimizing source of BMV Theorem 5.6 ($\widehat{g}(t)$ with $h = (2f/d)\widehat{g}$) matches the density action identically, and concatenating a zero-length fiber leg gives $d_{\mathrm{WE}}^b \le D_b$, combining with BMV Lemma 5.13 for exact equality. Section 6 clarifies the sharp material compactness estimates ($\sup_t \|\Phi_t^*\rho_{g_t} - \rho_g\|_{L^1} \to 0$ vs. Eulerian $L^1$ failure $2\alpha/\pi$ on the circle) and why neither Clarke's Ebin nondegeneracy nor Goldstein--Grochulska--Hajłasz Theorem 1.2 applies.

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript directly against `arXiv:2605.27086v1` (both TeX source and PDF), OpenAlex / DataCite / Zenodo / zbMATH / Crossref citing records (verifying both OpenAlex citing preprints `2510.02039v2` and `2610.09235v1` as non-preempting), Goldstein--Grochulska--Hajłasz `arXiv:2312.13078`, Michor--Mumford, Clarke, Modin, and an independently written exact verifier, returning **VERDICT: MINOR_REVISION** with **0 P0 (fatal), 0 P1 (major), and 2 P2 (local precision/attribution)** findings. Both P2 findings have been incorporated into `proof.md`:

1. **P2-1 (Explicit material density in the §6 $L^1$ estimate)**: Clarified that the $q_t$ estimate yields uniform-in-time $L^1$ convergence of the **pulled-back material densities** $\sup_{t\in[0,1]} \|\Phi_t^*\rho_{g_t} - \rho_g\|_{L^1} \to 0$, contrasting this explicitly with Eulerian endpoint densities via the circle pure-transport example $P_t(x) = x + t\alpha\sin(2\pi n x)/(2\pi n)$ (material pullback equal to $dx$, Eulerian $L^1$ difference $2\alpha/\pi$).
2. **P2-2 (Exact theorem citations, §§1, 5--6, Refs. [1, 5])**: Cited BMV Theorem 5.6 explicitly for the infinitesimal volume-density Riemannian submersion and conformal minimizing source (alongside Lemma 5.13 for the distance lower bound), and cited Goldstein--Grochulska--Hajłasz Theorem 1.2 specifically for the large-set prescribed derivative comparison.

## Executable Verification Artifacts

Two completely independent, zero-shared-code pure Python 3.9 standard-library exact-arithmetic scripts (zero floats, zero `ast.Div`, zero `assert`, 7-bit ASCII, LF) verify **1,047** exact algebraic/analytic relations (390 + 657) across the flat-torus counterexample, both exact-endpoint repairs, variable-coefficient local null moves, compactly supported $\mathrm{SL}(d)$ transvection factorizations (including cutoff transition zones), conformal density-lift action matching, elliptic orthogonality, and material estimates, with **64/64** physical single-line mathematical mutations (**128/128** child executions across `-B -S` and `-B -S -O`) killed (byte-identical stdout, exit code `0`, empty stderr):

```bash
python -B -S verify_bauer_michor_vialard_2605_27086v1_we.py
python -B -S -O verify_bauer_michor_vialard_2605_27086v1_we.py
python -B -S verify_bauer_michor_vialard_2605_27086v1_referee.py
python -B -S -O verify_bauer_michor_vialard_2605_27086v1_referee.py
```

- `verify_bauer_michor_vialard_2605_27086v1_we.py`: Author exact-arithmetic certificate (`390` exact relations, `36/36` physical single-line mutations killed across both `-B -S` and `-B -S -O` = `72/72` semantic refusals).
- `verify_bauer_michor_vialard_2605_27086v1_referee.py`: Independent blind-referee certificate (`657` exact relations including dyadic bump convolution bounds, noncommuting whole-factor transvection reconstructions, and elliptic cross-term cancellation; `28/28` physical single-line mutations killed across both `-B -S` and `-B -S -O` = `56/56` semantic refusals).

# Conjecture 4.1 of Katz (`arXiv:2502.09773v2` / *Mathematics* 14:1450): Disproof of Basic Harmonic Cohomology Doubling via Symplectic-Star Vanishing, Smooth Horizontal Transport, and Branched-Quotient Collapse

## Result Summary

This directory contains a complete disproof and sharp degreewise replacement of **Conjecture 4.1** of Gabriel Katz, *Contact de Rham cohomology and Hodge structures transversal to the Reeb foliations* (`arXiv:2502.09773v2`, §4; published as Conjecture 2 in *Mathematics* **14** (2026), 1450, DOI `10.3390/math14091450`):

- **Printed Operator Vanishes Identically ($\Delta_b \equiv 0$):** Equations (4.1)–(4.3) of `2502.09773v2` (and (5)–(7) of *Mathematics* **14**:1450) define the transverse star $\star_b$ via the inverse of the skew-symmetric symplectic pairing $\omega = d\beta|_{\xi_\beta}$ (no metric or $J_b$). By the classical Koszul–Brylinski identity (calibrated explicitly in 2D by $\delta_b(x\,dy)=+1, \delta_b(y\,dx)=-1$ for $K_1(dx,dy)=+1$), $\delta_b = [L_0, d]$ locally in Darboux coordinates, whence $\Delta_b = d\delta_b + \delta_b d \equiv 0$ up to the boundary on the entire basic complex $B^\bullet(X, v)$.
- **Smooth Horizontal Transport & Basic-to-Ordinary Quasi-Isomorphism:** For any compact smooth manifold $X$ with boundary carrying a vector field $v$ with a smooth strict Lyapunov function $f$ ($df(v) > 0$), embedding $X$ via its Lyapunov graph $j(x)=(x, f(x))$ into a complete extension on $Y \times \mathbb{R}$ solves $\iota_w u = 0$, $\mathcal{L}_w u = \eta$ smoothly in all degrees without boundary exit times, proving that $B^\bullet(X, v) \hookrightarrow \Omega^\bullet(X)$ is a DGA quasi-isomorphism.
- **Exact Replacement Criterion & Disproof:** For every compact connected smooth manifold $X$ with boundary carrying a traversing Reeb field (or closed basic transverse symplectic form),
  $$
  H^k(\ker \Delta_b, d) \cong H^k(X; \mathbb{R}).
  $$
  Thus the conjectured doubling $H^k(X;\mathbb{R}) \oplus H^{k-1}(X;\mathbb{R})$ holds in degree $k$ **if and only if $b_{k-1}(X) = 0$**, failing in degree $k = 1$ for **every** nonempty connected manifold (including the boundary-generic contact solid ball $D^3$ and solid torus $D^2 \times S^1$).
- **Alternative Transverse Riemannian Operator & Branched-Quotient Collapse:** Replacing the skew star by a genuine transverse Riemannian star gives no doubling on closed smooth quotients $M \times [0,1]$, gives genuine Cappell–DeTurck–Gluck–Miller doubling on smooth oriented quotients with nonempty smooth boundary, and **still fails** on the explicit boundary-generic contact flow on $\mathrm{Annulus} \times S^1$ ($1 \le x^2 + t^2 \le 4$, $\beta = dt + x\,d\theta$): smooth jet matching at the inner concave folds forces each angular Fourier mode difference to satisfy $D_m'' = m^2 D_m$ with $D_m(1) = D_m'(1) = 0$, collapsing the branched harmonic complex to the unbranched dimensions $(1, 2, 1)$ instead of $(1, 3, 3)$.

**Attribution:** The symplectic star identity is classical (Brylinski 1988 Thm. 2.2.1; Tseng–Yau 2012 (2.6)–(2.8)); the distinction between basic symplectic and Riemannian stars is explicit in Raźny (*Geom. Dedicata* 217:58 (2023), §2); smooth-boundary Riemannian harmonic cohomology doubling is due to Cappell–DeTurck–Gluck–Miller (`math/0508372`, Thm. 1); boundary-genericity, trajectory-space cohomology, and the scalar clock lemma are due to Katz (`1407.1345` Def. 2.1, `1407.2984` Thm. 5.1, `2309.14604` Lem. 6.1). The contribution here is identifying the literal symplectic-star vanishing in Katz's printed equations, proving all-degree smooth horizontal transport without exit times and the resulting DGA quasi-isomorphism $H^\bullet(B^\bullet) \cong H^\bullet(X;\mathbb{R})$, disproving Conjecture 4.1 across all boundary-generic contact flows, and proving branched flat-metric collapse on $\mathrm{Annulus} \times S^1$.

## Contents

- [`proof.md`](proof.md): Self-contained proof of Theorem 1.1 (with 2D sign calibration and editorial context), Lemma 2.1, Theorem 2.2, Corollary 2.3, contact fold counterexamples, nonprojectable positive-definite metric check ($dt^2 + (2+t)^2 dx^2$), and Proposition 3.1 (branched flat-metric collapse).
- [`verify_katz_harmonic_cohom_double.py`](verify_katz_harmonic_cohom_double.py): Primary zero-dependency pure Python 3.9 exact verifier (`624` Darboux exterior-symbol comparisons in dimensions $2, 4, 6$, Fourier/interval/cylinder rank checks, convex/concave folds, 4-edge incidence matching, nonproduct pullback metric, polynomial transport inverse, and `28/28` single-line physical mathematical mutation kills via `--mutate`).
- [`verify_katz_harmonic_referee.py`](verify_katz_harmonic_referee.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (`912` signed symplectic symbols under both inverse conventions including polarized quadratic cross-symbols, `8` shearing-flow horizontal transport families, exact $m=0,1,2,5,11$ Fourier jet controls, metric/nonprojectable checks, and `36/36` single-line physical mathematical mutation kills).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_katz_harmonic_cohom_double.py --mutate
python -B -S -O verify_katz_harmonic_cohom_double.py --mutate

python -B -S verify_katz_harmonic_referee.py
python -B -S -O verify_katz_harmonic_referee.py
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_katz_harmonic_cohom_double.py` | `8b082c5e4ad8f15081b00b3e9c9763f5783c8c7efb73ea4a8d90f19207c006da` | `573cce4016459284` (`--mutate`: `b0a7157c813a8c64`) | `28/28` |
| `verify_katz_harmonic_referee.py` | `5b139cbf57e89d1a058cc84dcf146aebdf5e3ba284c34e2eef4cfc5b3e175e5c` | `502c13e76b2bd5d5` | `36/36` |

Total single-line physical mutations killed across both independent verifiers: **`64/64`**.

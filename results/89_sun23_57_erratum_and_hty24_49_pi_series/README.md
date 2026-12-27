# Independent Proof of van Hoeij-Tsai-Ye (`arXiv:2410.19289v2` Sec. 4 (4.9)) / Corrected Sun (2023) $1/\pi$ Series and Erratum Counter-Certificate to Literal `arXiv:2009.04379v4` eq. (5.7)

## Priority & Literature Disclosure (`PREEMPTED` on the Corrected Series by Yerem Park, 17 Dec 2026)

- **Prior Formal Proof of the Corrected $1/\pi$ Series**: Prior to this repository commit (`6a4f08ac`, `2026-12-24T15:58:04Z`), **Yerem Park** (*Proof of Z.-W. Sun's six conjectural $F_n(x)$ series for $1/\pi$*, Zenodo, deposited `2026-12-17T13:34:51Z`, `-613,393 s` / 7.10 days earlier, concept DOI https://doi.org/10.5281/zenodo.25322627, version DOI https://doi.org/10.5281/zenodo.25322628) formally verified all six open $F_n(x)$ series from Zhi-Wei Sun's 2023 *Colloquium Mathematicum* paper in Lean 4 (`v4.36.0` / Mathlib), including `Sun.series_5_7` (equivalent to 24 times eq. (4.9) of van Hoeij, Tsai, and Ye). Priority for proving the corrected $1/\pi$ evaluation therefore belongs to Yerem Park; this directory is retained as an independent classical beta-kernel / $\Gamma_0(3)$ modular derivation with pure-stdlib exact rational certificates.
- **Timestamped Priority on the Literal eq. (5.7) Erratum Certificate**: Park's deposit states the corrected $\binom{2n}{n}$ formula directly without analyzing the literal printed eq. (5.7) of `arXiv:2009.04379v4` (p. 16) omitting $\binom{2k}{k}$. Our rational upper-bound disproof (`< 1958630540/257150047 < 8 < 12 < RHS`) preceded subsequent independent erratum notes by Vedran Mendusic and Santiago Pineda Montoya (Zenodo DOI https://doi.org/10.5281/zenodo.25640132, 25 Dec 2026, `+105,146 s`; Hexagon Math `2612.07946v1`, Section 8) and Vamshi Jandhyala (Zenodo DOI https://doi.org/10.5281/zenodo.25671436, 27 Dec 2026, `+202,819 s`).

## Target Problem & Exact Scope Separation

We explicitly separate two distinct formulas in the literature involving the polynomials
$$F_n(x) = \sum_{j=0}^n \binom{n}{j}\binom{n+2j}{2j}\binom{2j}{j} x^{n-j}:$$

1. **Literal Author-Manuscript Formula (`arXiv:2009.04379v4`, p. 16, eq. (5.7) -- missing outer $\binom{2k}{k}$)**:
   $$\sum_{k=0}^\infty (24k+5)\left(\frac{2}{135}\right)^k F_k\!\left(-\frac{27}{8}\right) \stackrel{?}{=} \frac{3(5\sqrt{6}+4\sqrt{15})}{2\pi}.$$
   - **Rigorous Disproof (Erratum Certificate)**: Using the exact identity $\sum_{n\ge 0} F_n(x)t^n = (1-xt)^{-1}\,{}_2F_1(1/3,2/3;1;27t/(1-xt)^3)$ and exact rational term-ratio bounds, the literal LHS is strictly bounded above by $1958630540 / 257150047 < 8$, whereas the RHS is strictly greater than $12$ ($\sqrt{6} > 12/5$, $\sqrt{15} > 15/4$, $\pi < 22/7$). Thus the literal printed equation without $\binom{2k}{k}$ is false (note that Conjecture 5.3 on the following page of the same manuscript includes $\binom{2k}{k}$ throughout).

2. **Corrected Formula (`arXiv:2410.19289v2`, van Hoeij-Tsai-Ye, Sec. 4 eq. (4.9), multiplied by 24; matching Sun's Conjecture 5.3)**:
   $$\sum_{k=0}^\infty (24k+5)\left(\frac{2}{135}\right)^k \binom{2k}{k} F_k\!\left(-\frac{27}{8}\right) = \frac{3(5\sqrt{6}+4\sqrt{15})}{2\pi}.$$
   - **Complete Unconditional Proof by Two Independent Zero-Code-Shared Derivations**:
     - **Bivariate Horn System & Analytic Continuation via Beta-Moment Kernel**: Establishes exact all-order annihilation of $G(u,v) = \sum_{j,l\ge 0} \frac{(j+3l)!}{j!\,l!^3 4^{j+l}}\binom{2j+2l}{j+l}u^j v^l$ by $(\mathcal{P}, \mathcal{Q})$. Because the double series diverges at $(u_0, v_0) = (-1/5, 8/135)$ along the $j=0$ column ($27V = 8/5 > 1$), the independent cold audit rigorously bridges the univariate series and the curve pullback via the integral kernel $G(u,v) = \int_0^1 (1-su)^{-1}\,{}_2F_1(1/3,2/3;1;27sv/(1-su)^3)\,d\mu(s)$ ($d\mu(s) = ds/(\pi\sqrt{s(1-s)})$), proving uniform sub-unity argument along both the cubic curve segment $[0, z_0]$ and the radial segment to $(-1/5, 8/135)$.
     - **Genus-0 Cubic Curve Pullback & Symmetric-Square Reduction**: Along $U(z) = z(z-2)/3,\; V(z) = 4z(z-3)^2/(27(z+6))$ ($z_0 = 1 - \sqrt{2/5}$), the 4th-order Picard-Fuchs system splits into $\operatorname{Sym}^2(\mathcal{L}_2)$ with exact rational weight-conversion identity $h(z) = J(z)g(z) + F(z)Lg(z)$, certified to all orders by polynomial degree bounds and exact rational elimination.
     - **$\Gamma_0(3)$ Modular Parameterization, Cusp Polar Bounds & Exact CM Cancellation**: With $P(\tau) = (\eta(\tau)/\eta(3\tau))^4$ and $z(\tau) = 18P/(P^2+3P+9)$, both integer modular polynomials $\Phi_{P,2}(X,Y)$ and $\Phi_{P,5}(X,Y)$ are certified identically zero beyond explicit cusp-pole order bounds (not merely truncated $q$-series). Along the CM chain $\tau_2 = i/\sqrt{30} \to 5\tau_2 \to \tau_1 = 10\tau_2 = W_3(\tau_2)$, the resultant isolates $P(\tau_1) = \frac{3}{2}(3+\sqrt{5})(3+2\sqrt{2})$ uniquely, and second-order implicit differentiation yields $E_2^*(\tau_1)/a(\tau_1)^2 = (-30 + 25\sqrt{2} + 4\sqrt{5})/30$, making all four $\mathbb{Q}(\sqrt{2},\sqrt{5})$-components of the transcendental period $a(\tau_1)^2$ cancel to exact $(0,0,0,0)$ and leaving exact $\frac{3(5\sqrt{6}+4\sqrt{15})}{2\pi}$.

## Independent Zero-Shared Verification

Both standalone zero-float standard-library Python 3.9+ verifiers share zero source code, pass natively on Windows (`PYTHONUTF8=0`, empty `stderr`, byte-identical `-B -S` and `-B -S -O` outputs), and reject all physical source mutations via `stdin`:

| Script | Role | Dual-Mode `-B -S` / `-B -S -O` | Stdout SHA-256 (16 hex) | Physical Mutations Killed |
| :--- | :--- | :---: | :---: | :---: |
| `verify_hty24_49_primary.py` | Primary derivation verifier | Byte-identical (`411 B` LF, `rc=0`) | `e7bc3f754a22f029` | `20 / 20` |
| `verify_independent_cold_audit_hty24_49.py` | Independent zero-shared cold audit + literal (5.7) disproof | Byte-identical (`234 B`, `rc=0`) | `680832e49985d921` | `24 / 24` |

## Scope, Attribution & References

The finite certificates (rational elimination, modular polynomial cusp-bound expansions, resultant factorization, CM root isolation, and 4-component algebraic cancellation) are exact zero-float integer/rational computations; classical analytical theorems for Dedekind $\eta$, Eisenstein $E_2^*$, and Gauss ${}_2F_1$ are invoked at the paper level.

1. Zhi-Wei Sun, *Some new series for $1/\pi$ motivated by congruences*, Colloquium Mathematicum **173** (2023), no. 1, 89-109, https://doi.org/10.4064/cm9017-2-2023 (arXiv:2009.04379v4).
2. Mark van Hoeij, Wei-Lun Tsai, and Dongxi Ye, *The Modularity of Z.-W. Sun's Conjectural Formulas for $1/\pi$*, Proceedings of the American Mathematical Society (2024), https://doi.org/10.1090/proc/17095 (arXiv:2410.19289v2).
3. Yerem Park, *Proof of Z.-W. Sun's six conjectural $F_n(x)$ series for $1/\pi$*, Zenodo (17 Dec 2026), https://doi.org/10.5281/zenodo.25322627.
4. Vedran Mendusic and Santiago Pineda Montoya, *Code for ten papers on Sun's series for $1/\pi$ with trinomial coefficients and double sums*, Zenodo (25 Dec 2026), https://doi.org/10.5281/zenodo.25640132.
5. Vamshi Jandhyala, *Proofs of four conjectural series of Zhi-Wei Sun for $1/\pi$*, Zenodo (v3, 27 Dec 2026), https://doi.org/10.5281/zenodo.25140660.

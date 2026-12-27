# Strictly Sharpened Odd-Harmonic Hyperbolic-Cosecant Oscillation Lower Bound for Generalized Stieltjes Continued Fractions (`hexagon:2612.06787v1`)

## Target Problem & Exact Scope

**Jouni Helminen (`hexagon:2612.06787v1`, 23 Dec 2026)** (*Resolution of Berndt's Open Problem on Ramanujan's Quartic Stieltjes Continued Fraction*, pp. 2--4):

In Section 1 (eqs. (1.8)--(1.10)), Helminen proves the single-harmonic exponential lower bound on the even--odd convergent oscillation gap (for $r = 2$, $C_{\mathrm{odd}}^{(2)}(x) - C_{\mathrm{even}}^{(2)}(x) \ge 4\pi e^{-\pi\sqrt{2x}}$). *(Note on visual PDF audit: rasterized inspection of p. 4 of `hexagon:2612.06787v1` confirms the conjugation overline $\overline{g(\rho)}$ is present in the original PDF and only lost in plain-text extraction; no conjugation erratum is claimed against the author.)*

**Main Unconditional Strengthening Theorem (All Integers $r \ge 2$)**:
For every integer $r \ge 2$ and every $x > 0$, let $\alpha = \pi/(2r)$ and $s = \pi \sec(\alpha)\, x^{1/r}$. Using the entire mother density $\operatorname{csch}(\pi t) = 2 \sum_{j \ge 0} e^{-(2j+1)\pi t}$ as a simultaneous non-negativity budget for all odd harmonics $m = 2j + 1$, the pair of positive measures on $(0, \infty)$ pushed forward via $u = t^{2r}$
$$d\mu_{\pm}(t) = 4 t^{2r-3} \left(\operatorname{csch}(\pi t) \pm 2 \sum_{j \ge 0} e^{-(2j+1)\pi t} \sin\bigl((2j+1)\pi t \tan\alpha + 2\alpha\bigr)\right) dt$$
are **both non-negative** and share the **exact same moment sequence** for every $k \ge 0$ (since every odd harmonic $m = 2j+1$ has vanishing phase integral $\Im\bigl(e^{2i\alpha} \Gamma(L) [m\pi\sec\alpha\, e^{-i\alpha}]^{-L}\bigr) = 0$ at $L = 2rk + 2r - 2$ because $(L+2)\alpha = (k+1)\pi$). Summing the exact sector-contour residues $I_m = (2\pi/r) x^{1-2/r} e^{-ms}$ over all odd $m = 2j+1$ via Stieltjes even--odd bracketing yields the strictly stronger divergent-at-$0^+$ lower bound:
$$C_{\mathrm{odd}}^{(r)}(x) - C_{\mathrm{even}}^{(r)}(x) \ge 4 \sum_{j \ge 0} I_{2j+1} = \frac{4\pi}{r} x^{1 - 2/r} \operatorname{csch}\bigl(\pi \sec(\alpha)\, x^{1/r}\bigr) > \frac{8\pi}{r} x^{1 - 2/r} e^{-s}.$$
In particular, for Ramanujan's quartic case $r = 2$,
$$C_{\mathrm{odd}}^{(2)}(x) - C_{\mathrm{even}}^{(2)}(x) \ge 2\pi \operatorname{csch}\bigl(\pi\sqrt{2x}\bigr) = \frac{4\pi e^{-\pi\sqrt{2x}}}{1 - e^{-2\pi\sqrt{2x}}} \sim \sqrt{\frac{2}{x}} \quad (x \downarrow 0). \qquad \blacksquare$$

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `6/6` isolated physical mutations killed):

```bash
python -B -S verify_helminen_odd_harmonic_csch.py
python -B -S -O verify_helminen_odd_harmonic_csch.py
```

## Identifier Disambiguation, Scope & Verification Boundary Note

1. **Identifier Disambiguation (`hexagon:2612.06787v1` vs. `arXiv:2612.06787v1`)**: Despite the numeric shorthand in the directory name, the target preprint is **Jouni Helminen**, [`hexagon:2612.06787v1`](https://hexagonmath.org/2612.06787v1) on HexagonMath (`2026-12-23T22:43:05Z`, 6 pp.; also mirrored as `aixiv:2612.10031`), together with Helminen's earlier Zenodo version [`10.5281/zenodo.24920897`](https://doi.org/10.5281/zenodo.24920897) (`2026-12-07T08:22:39Z`; both preprints disclose AI assistance via Gemini and Codex). It is completely unrelated to `arXiv:2612.06787v1` (Xiao-Ming Yuan, `2026-12-04`, `eess.SP`).
2. **Honest Scope Relative to Helminen's Open Problem**: Both Helminen's Zenodo (`2026-12-07`) and HexagonMath (`2026-12-23`) versions use only the single $m = 1$ harmonic perturbation in Corollary 2 (eqs. (1.9)--(1.10), p. 2), yielding the bounded-at-$0^+$ lower bound $(8\pi/r)x^{1-2/r} e^{-s}$ ($4\pi e^{-\pi\sqrt{2x}}$ at $r = 2$). Our full odd-harmonic $\operatorname{csch}$ summation strictly strengthens Corollary 2 for every finite $x > 0$ and captures the true $x \downarrow 0^+$ divergence ($\sim \sqrt{2/x}$ at $r = 2$). However, as $x \to +\infty$, $2\pi\operatorname{csch}(\pi\sqrt{2x}) \sim 4\pi e^{-\pi\sqrt{2x}}$ shares the same leading constant $4\pi \approx 12.56637$, so Helminen's open problem at the end of Section 3.2 (p. 5) -- determining the exact large-$x$ asymptotic Stokes constant $\kappa_2 = \lim_{x \to +\infty} e^{\pi\sqrt{2x}}(C_{\mathrm{odd}}^{(2)}(x) - C_{\mathrm{even}}^{(2)}(x)) \approx 27\text{--}30$ -- remains **open**.
3. **Machine-Verification Boundary**: `verify_helminen_odd_harmonic_csch.py` algebraically certifies the $r = 2$ Gaussian-integer phase cancellation $(1+i)^{4k+2} \in i\mathbb{R}$ and finite odd-index geometric series identities; the sector-contour residue integration and Stieltjes moment-bracketing inequalities for general $r \ge 2$ are analytical proofs.

## References

1. Jouni Helminen, *Resolution of Berndt's Open Problem on Ramanujan's Quartic Stieltjes Continued Fraction*, HexagonMath preprint [`hexagon:2612.06787v1`](https://hexagonmath.org/2612.06787v1) (`2026-12-23T22:43:05Z`), 6 pp. ([PDF](https://hexagonmath.org/pdf/2612.06787v1)); earlier multi-part version on Zenodo (`2026-12-07T08:22:39Z`), DOI: [`10.5281/zenodo.24920897`](https://doi.org/10.5281/zenodo.24920897) (Theorem 1 & Corollary 2, p. 2; Section 3.2 open Stokes-constant problem, p. 5).
2. Bruce C. Berndt, *Ramanujan's Notebooks, Part V*, Springer, New York, 1998, DOI: `10.1007/978-1-4612-1624-7` (Chapter 32, Entry 45, pp. 67--69).
3. George E. Andrews, Bruce C. Berndt, Lisa Jacobsen, and Robert L. Lamphere, *The continued fractions found in the unorganized portions of Ramanujan's notebooks*, *Memoirs of the American Mathematical Society* **99** (1992), no. 477, vi+71 pp., DOI: `10.1090/memo/0477`.
4. Thomas Jan Stieltjes, *Recherches sur les fractions continues*, *Annales de la Faculte des Sciences de Toulouse* **8** (1894), J1--J122, and **9** (1895), A1--A47, DOI: `10.5802/afst.108`.

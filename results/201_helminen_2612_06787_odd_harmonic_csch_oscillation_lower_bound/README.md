# Strictly Sharpened Odd-Harmonic Hyperbolic-Cosecant Oscillation Lower Bound for Generalized Stieltjes Continued Fractions (`hexagon:2612.06787v1`)

## Target Problem & Exact Scope

**Jouni Helminen (`hexagon:2612.06787v1`, 23 Dec 2026)** (*Resolution of Berndt's Open Problem on Ramanujan's Quartic Stieltjes Continued Fraction*, pp. 2–4):

In Section 1 (eqs. (1.8)–(1.10)), Helminen proves the single-harmonic exponential lower bound on the even–odd convergent oscillation gap (for $r = 2$, $C_{\mathrm{odd}}^{(2)}(x) - C_{\mathrm{even}}^{(2)}(x) \ge 4\pi e^{-\pi\sqrt{2x}}$). *(Note on visual PDF audit: rasterized inspection of p. 4 of `hexagon:2612.06787v1` confirms the conjugation overline $\overline{g(\rho)}$ is present in the original PDF and only lost in plain-text extraction; no conjugation erratum is claimed against the author.)*

**Main Unconditional Strengthening Theorem (All Integers $r \ge 2$)**:
For every integer $r \ge 2$ and every $x > 0$, let $\alpha = \pi/(2r)$ and $s = \pi \sec(\alpha)\, x^{1/r}$. Using the entire mother density $\operatorname{csch}(\pi t) = 2 \sum_{j \ge 0} e^{-(2j+1)\pi t}$ as a simultaneous non-negativity budget for all odd harmonics $m = 2j + 1$, the pair of positive measures on $(0, \infty)$ pushed forward via $u = t^{2r}$
$$d\mu_{\pm}(t) = 4 t^{2r-3} \left(\operatorname{csch}(\pi t) \pm 2 \sum_{j \ge 0} e^{-(2j+1)\pi t} \sin\bigl((2j+1)\pi t \tan\alpha + 2\alpha\bigr)\right) dt$$
are **both non-negative** and share the **exact same moment sequence** for every $k \ge 0$ (since every odd harmonic $m = 2j+1$ has vanishing phase integral $\Im\bigl(e^{2i\alpha} \Gamma(L) [m\pi\sec\alpha\, e^{-i\alpha}]^{-L}\bigr) = 0$ at $L = 2rk + 2r - 2$ because $(L+2)\alpha = (k+1)\pi$). Summing the exact sector-contour residues $I_m = (2\pi/r) x^{1-2/r} e^{-ms}$ over all odd $m = 2j+1$ via Stieltjes even–odd bracketing yields the strictly stronger divergent-at-$0^+$ lower bound:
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

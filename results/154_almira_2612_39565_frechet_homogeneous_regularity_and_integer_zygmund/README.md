# Homogeneous Fréchet Regularity, Integer-Resonance Zygmund Continuation, and Mixed-Step Equivalence Without Measurability (`arXiv:2612.39565v1`)

## Target Problem & Exact Scope

In **J. M. Almira** (`arXiv:2612.39565v1`, `main_4.tex` lines 89-106, 203-220, 408-425, 457-469, 514-516), the author asks whether a real-valued function $f$ on an arbitrary interval $I \subseteq \mathbb{R}$ (with **no** continuity, measurability, or local boundedness assumed) satisfying the equal-step $(n+1)$-th order difference bound $|\Delta_h^{n+1} f(x)| \le \varepsilon h^{(n+1)p}$ ($0 < p < 1$, $s = (n+1)p$) splits as $f = P + g$ with a generalized polynomial $P$ of degree $\le n$ and classical homogeneous regularity on $g$, and whether the equal-step bound is equivalent to the mixed-step bound $|\Delta_{h_1}\cdots\Delta_{h_{n+1}} f(x)| \le C \varepsilon (h_1 \cdots h_{n+1})^p$. We prove both questions affirmatively in the **homogeneous** interpretation (explicitly noting that the non-homogeneous global bounded-distance interpretation fails on $\mathbb{R}$, e.g. $x_+^s$, and recording the bibliographic correction Gajda 1990 rather than 1991):

1. **Pathology Removal Without Measurability & Endpoint Continuation**:
   - Using the signed mixed-difference expansion $\sum_{S \subseteq \{1,\dots,m\}} (-1)^{|S|} \tau_{H_S} \Delta_{-K_S}^m$ ($H_S = \sum_{i \in S} h_i$, $K_S = \sum_{i \in S} h_i / i$) and iterative linear additive-defect projection $A h(x) = \lim_{j \to \infty} 2^{-j} \tilde{h}(2^j x)$ from $\ell = n$ down to $1$, we subtract a global generalized polynomial $P$ ($\deg \le n$) so that $g = f - P$ is locally bounded on a nondegenerate subinterval.
   - Finite-step extrapolation by fixed step $h_0 = (v-u)/(2m)$ via $\Delta^m$ proves uniform boundedness on any bounded interval $I$ without querying endpoints; dyadic Vandermonde-Newton iteration then forces uniform continuity of $g$ up to the endpoints (including integer resonance $s = k \in \mathbb{Z}$).
2. **Classical Homogeneous Regularity Across All $s = (n+1)p \in (0, n+1)$ (Including Integer Resonance)**:
   - A compactness proof of the 1D Whitney inequality gives $\|g - p_J\|_J \le C_n \varepsilon |J|^s$ on every closed subinterval $J \subseteq \bar{I}$.
   - Taking limits **strictly for super-resonant coefficients $d > s$** constructs a fixed ordinary polynomial $B$ so that $G = g - B$ admits a classical $C^{\lfloor s \rfloor}$ jet whose $\lfloor s \rfloor$-th derivative is globally $(s - \lfloor s \rfloor)$-Hölder for non-integer $s$, and satisfies the global Zygmund bound $|\Delta_h^2 G^{(k-1)}(x)| \le C \varepsilon h$ for integer $s = k$.
3. **Mixed-Step Equivalence with Sharp Logarithmic Resonance Cancellation**:
   - For continuous $\varphi$ with $|\Delta_h^2 \varphi| \le M h$ and $0 < u \le v$, the midpoint identity $\Delta_u \Delta_v \varphi(x) = \Delta_{(u+v)/2}^2 \varphi(x) - \Delta_{(v-u)/2}^2 \varphi(x+u)$ plus secant-slope doubling proves $|\Delta_u \Delta_v \varphi| \le M u (2 + \log_2(v/u))$.
   - Integrating $k - 1$ steps and using $(u/v)^{k(m-k)/m} (1 + \log_2(v/u)) = O(1)$ proves $|\Delta_{h_1} \cdots \Delta_{h_m} f| \le C \varepsilon (h_1 \cdots h_m)^p$ across both non-integer and integer-resonant $s$.

---

## Independent Verification

Run in standard-library Python 3.9+ (dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 8/8 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_almira_2612_39565_frechet.py
python -B -S -O verify_almira_2612_39565_frechet.py
```

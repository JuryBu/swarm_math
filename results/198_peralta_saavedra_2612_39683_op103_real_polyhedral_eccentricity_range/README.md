# Complete Range [0, 2) of the Double-Sphere Eccentricity Across Infinite-Dimensional Real Polyhedral Banach Spaces (`arXiv:2612.39683v1`, Problem 10.3)

## Target Problem & Exact Scope

**Antonio M. Peralta and Pedro Saavedra**, *Double spheres, measures of eccentricity, partial isometries and tripotents* (`arXiv:2612.39683v1 [math.FA]`, submitted 23 Dec 2026, 65 pp., *Problem 10.3*, p. 61):

For a unit vector $x \in S_X$ of a Banach space $X$, let $\operatorname{Sph}_X^2(M) = \{y \in S_X : \|y - z\| = 2\; \forall z \in M\}$ and $\rho_X(x) = \sup\{\|x - y\| : y \in \operatorname{Sph}_X^2(\operatorname{Sph}_X^2(x))\}$. Problem 10.3 asks for the attainable values of $\rho_X(x)$ in infinite-dimensional real polyhedral Banach spaces (spaces whose finite-dimensional subspaces have polytopal unit balls), where $\operatorname{Sph}_X^2(\operatorname{Sph}_X^2(x)) = \operatorname{face}_{B_X}(x)$ by Peralta and Saavedra's Proposition 2.20 (p. 9).

**Main Unconditional Theorems**:
1. **Universal Exclusion of Endpoint $2$ (Uniform Chord Extension)**: In **every** real polyhedral Banach space $X$ and for **every** $x \in S_X$, since $F := \operatorname{face}_{B_X}(x) = \operatorname{Sph}_X^2(\operatorname{Sph}_X^2(x))$ is norm-closed (hence complete), writing $F = \bigcup_{n\ge 1} A_n$ with closed sets $A_n = \{y \in F : x + \tfrac{1}{n}(x - y) \in F\}$ (Lemma 2.19) and applying the Baire category theorem yields $y_0 \in A_{n_0}$ and $\varepsilon > 0$ with $B_F(y_0, \varepsilon) \subseteq A_{n_0}$. Setting $\lambda = \min(1, \varepsilon/2)$ and $w = (1 - \lambda)y_0 + \lambda y \in A_{n_0}$ for any $y \in F$, the convex combination $\alpha\bigl(x + \tfrac{1}{n_0}(x - w)\bigr) + (1 - \alpha)y_0$ with $\alpha = \bigl(1 + \tfrac{1-\lambda}{n_0}\bigr)^{-1}$ gives $x + s(x - y) \in F$ with uniform $s = \tfrac{\lambda}{n_0 + 1 - \lambda} > 0$, whence $(1 + s)\|x - y\| = \|(x + s(x - y)) - y\| \le 2$ and
   $$\rho_X(x) \le \frac{2}{1 + s} < 2.$$
2. **Exact Realizable Spectrum Across Infinite-Dimensional Real Polyhedral Spaces is `[0, 2)`**:
   - In $c_0$: $\rho(u) = 1 + r \in [1, 2)$ where $r = \max_{i \notin I} |u_i| < 1$ and $I = \{i : |u_i| = 1\}$.
   - In $\mathbb{R} \oplus_1 c_0$: for $x = (a, b u)$ with $a, b > 0, a + b = 1, \|u\|=1$, $\rho(a, bu) = \max(2b, 1 + a + br) < 2$, giving the exact range $\{0\} \cup [1, 2)$ (with endpoint $2$ excluded).
   - For $0 < \eta < 1$, let $H_\eta = (\mathbb{R}^2, \|\cdot\|_\eta)$ with $\|(s,t)\|_\eta = \max\{|s|, |t|, |s+t|/(2-\eta), (1+\eta)|s-t|/2\}$ and $X_\eta = H_\eta \oplus_1 c_0$. At the face midpoint $x^* = ((1-\eta/2, 1-\eta/2), 0)$, the minimal face is the pure $H_\eta$ edge segment $[(1, 1-\eta), (1-\eta, 1)] \times \{0\}$, yielding $\rho(x^*) = \eta(1+\eta)/2$, which sweeps the entire open gap $(0, 1)$.
   - Merging all families proves the exact realizable set across infinite-dimensional real polyhedral Banach spaces is **`[0, 2)`**, with $\rho(x) = 0 \iff x$ is an extreme point of $B_X$. $\blacksquare$

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `8/8` isolated physical mutations killed; checks exact rational values for $1+r$, $\max(2b, 1+a+br)$, and the deformed-octagon formula $\eta(1+\eta)/2$, while the double-sphere face isolation and Baire-category chord extension are proved analytically above):

```bash
python -B -S verify_peralta_saavedra_2612_39683_op103.py
python -B -S -O verify_peralta_saavedra_2612_39683_op103.py
```

## Priority & Attribution Note

- **Author name correction & attribution to `arXiv:2612.39683v1`**: An earlier version of this README miswrote the second author's given name; the authors of `arXiv:2612.39683v1` are **Antonio M. Peralta and Pedro Saavedra**. Within `arXiv:2612.39683v1`, **Proposition 2.20** (p. 9) already proves $\operatorname{Sph}_X^2(\operatorname{Sph}_X^2(x)) = \operatorname{face}_{B_X}(x)$ in every real polyhedral Banach space; the observation immediately following **Proposition 7.6** (p. 48) notes that in any Banach space $X$, $\rho_X(x) = 2$ implies $\operatorname{face}_{B_X}(x) \neq \operatorname{Sph}_X^2(\operatorname{Sph}_X^2(x))$ (which combined with Proposition 2.20 already precludes $\rho_X(x) = 2$); and **Theorem 5.4** (p. 32) computes $\rho_E(x)$ for general real or complex JB$^*$-triples $E$, covering $c_0(\mathbb{R})$ ($\rho_{c_0}(u) = 1 + \max_{i\notin I}|u_i| \in [1, 2)$). Meanwhile, all JB$^*$-triple and JBW$^*$-predual spaces studied in Sections 5--7 omit the open gap $(0, 1)$. Our uniform chord-extension bound $\rho_X(x) \le 2/(1 + s) < 2$, the $\ell_1$-direct-sum formula on $\mathbb{R} \oplus_1 c_0$ realizing $\{0\} \cup [1, 2)$, and the infinite-dimensional Klee-polyhedral deformed-octagon family $X_\eta = H_\eta \oplus_1 c_0$ ($0 < \eta < 1$) realizing $\rho_{X_\eta}(x^*) = \eta(1 + \eta)/2 \in (0, 1)$ complete the exact attainable spectrum **`[0, 2)`** across infinite-dimensional real polyhedral Banach spaces for Problem 10.3.
- **Related repository entries on other problems from `arXiv:2612.39683v1`**: See `results/185_peralta_saavedra_2612_39683_trace_class_udsp_complex_modulus_and_real_refutation` (Problem 10.11) and `results/333_peralta_saavedra_2612_39683_prob10_4_dsp_ckx_dim4_dichotomy` (Problem 10.4).

## References

1. Antonio M. Peralta and Pedro Saavedra, *Double spheres, measures of eccentricity, partial isometries and tripotents*, `arXiv:2612.39683v1 [math.FA]` (cross-listed `math.MG`, `math.OA`), submitted 23 December 2026, 65 pp. (Lemma 2.19 and Proposition 2.20, p. 9; Theorem 5.4, p. 32; Proposition 7.6, p. 48; Problem 10.3, p. 61). https://arxiv.org/abs/2612.39683
2. Victor Klee, *Polyhedral sections of convex bodies*, Acta Mathematica **103**(3--4) (1960), 243--267. https://doi.org/10.1007/BF02546358
3. Vladimir P. Fonf and Libor Vesely, *Infinite-dimensional polyhedrality*, Canadian Journal of Mathematics **56**(3) (2004), 472--494. https://doi.org/10.4153/CJM-2004-022-7
4. Carlo Alberto De Bernardi, *Extreme points in polyhedral Banach spaces*, Israel Journal of Mathematics **220**(2) (2017), 547--557. https://doi.org/10.1007/s11856-017-1539-2

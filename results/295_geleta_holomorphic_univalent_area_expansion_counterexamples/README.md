# Explicit Holomorphic Univalent Counterexamples Refuting Geleta Conjecture 1, Theorems 4.3-4.6, and Corollary 4.1 (`arXiv:2601.14717v1`)

## Target Problem & Exact Scope

**Hunduma Legesse Geleta (*The Effect of Planar Harmonic Mappings on the Lebesgue Measure of Sets*, `arXiv:2601.14717v1` [math.CV], 2026-01-21, pp. 2, 8-11, Conjecture 1, Theorems 4.3-4.6 & Corollary 4.1)**:
Studies Euclidean area non-expansion $\mathrm{Area}(f(E)) \le \mathrm{Area}(E)$ for sense-preserving univalent harmonic self-maps $f : \mathbb{D} \to \mathbb{D}$ across general measurable sets (Conjecture 1, without fixing $0$), locally compact sets (Theorem 4.3), small-measure sets $|E| < \delta$ (Theorem 4.4), convex sets star-shaped at the origin (Theorem 4.5 & Corollary 4.1), and Hardy-space conditions (Theorem 4.6).

*(Exact scope & boundary: We construct **two explicit rational holomorphic univalent self-maps of $\mathbb{D}$** that refute all five specified assertions cleanly:
1. $f_r(z) = r(z - \frac{1}{2})/(1 - \frac{z}{2})$ refutes Conjecture 1 (area ratio $36864/30625 > 1$ at $r = 4/5$, and even the surjective automorphism $r = 1$ expands $B(1/2, 1/4)$);
2. $f(z) = (2z + z^2)/3$ (holomorphic, univalent on $\mathbb{D}$, $f(0) = 0$, bounded polynomial satisfying the Hardy condition) has Jacobian $J_f(z) = \frac{4}{9}|1 + z|^2 \ge 169/144 > 1$ everywhere on $K = \overline{B}(3/4, 1/8)$, yielding **arbitrarily small positive-measure counterexample subdisks** inside $K$ (refuting Theorems 4.3 and 4.4 for every $\delta > 0$) as well as an explicit **origin-star-shaped convex sector** $S = \{re^{i\theta} : 0 \le r \le 9/10, |\theta| \le \pi/6\}$ with exact area excess $> 33/2500 > 0$ (refuting Theorem 4.5, Corollary 4.1, and Theorem 4.6).
We explicitly note that this does **not** refute the Koh-Kovalev conjecture for **origin-centered concentric disks** (N.-T. Koh and L. V. Kovalev, *Bull. Lond. Math. Soc.* 43(1) (2011), 91-96, DOI `10.1112/blms/bdq083`, `arXiv:0911.0623v3`; cf. Deguang Zhong and David Kalaj, *Sharp mean-width and Jacobian bounds for Euclidean and hyperbolic harmonic maps*, `arXiv:2609.09316v1` [math.CV], 2026-09-08), and prove that a univalent $C^1$ map is area non-expanding on all measurable sets iff $J_f \le 1$ everywhere.)*

## Exact Proof

1. **Möbius counterexample to Conjecture 1**:
   For $f_r(z) = r(z - 1/2)/(1 - z/2)$ and $E = \overline{B}(1/2, 1/4)$, symmetry across $\mathbb{R}$ maps $E$ onto the disk with real diameter endpoints $f_r(1/4) = -2r/7$ and $f_r(3/4) = 2r/5$, of radius $12r/35$. Thus $\mathrm{Area}(f_r(E))/\mathrm{Area}(E) = (48r/35)^2$, which equals $36864/30625 > 1$ at $r = 4/5$ (and $2304/1225 > 1$ at $r = 1$).
2. **Origin-fixing polynomial $f(z) = (2z + z^2)/3$ refuting Theorems 4.3-4.6 & Corollary 4.1**:
   - On $\mathbb{D}$, $|f(z)| < (2 + 1)/3 = 1$, $f(0) = 0$, $(f(z) - f(w))/(z - w) = (2 + z + w)/3 \ne 0$ (univalent), $f'(z) = (2 + 2z)/3 \ne 0$ (sense-preserving), and $f$ is a bounded polynomial (zero co-analytic part, trivially in Hardy space).
   - On $K = \overline{B}(3/4, 1/8)$, $|1 + z| \ge 13/8$, so $J_f(z) = \frac{4}{9}|1 + z|^2 \ge 169/144 > 1$ pointwise (average $131/96$). For **any** $\delta > 0$, choosing a sufficiently small closed subdisk $D \subset K$ gives $0 < \mathrm{Area}(D) < \delta$ and $\mathrm{Area}(f(D)) \ge \frac{169}{144}\mathrm{Area}(D) > \mathrm{Area}(D)$, refuting Theorems 4.3 and 4.4.
   - On the convex origin-star-shaped sector $S = \{r e^{i\theta} : 0 \le r \le \rho = 9/10, |\theta| \le \pi/6\}$, integrating $(J_f(re^{i\theta}) - 1)r\,dr$ gives $\rho^2(c_0 + c_1 \cos\theta)$ with $c_0 = -5/18 + \rho^2/9 = -169/900$ and $c_1 = 8\rho/27 = 4/15$. Since $4 c_0^2 < 3 c_1^2$, the radial integrand is strictly positive at every angle $|\theta| \le \pi/6$ (as $\cos\theta \ge \sqrt{3}/2$). Integrating over $[-\pi/6, \pi/6]$ gives
     $$\mathrm{Area}(f(S)) - \mathrm{Area}(S) = \rho^2\left(c_1 + \frac{\pi}{3} c_0\right) > \rho^2\left(c_1 + \frac{4}{3} c_0\right) = \frac{33}{2500} > 0$$
     (using $c_0 < 0$ and $\pi < 4$), refuting Theorem 4.5, Corollary 4.1, and Theorem 4.6. $\square$

## Independent Zero-Float Verification

`verify_geleta_harmonic_area_counterexamples.py` verifies all exact rational identities with zero floating-point arithmetic ($36864/30625 > 1$, $2304/1225 > 1$, minimum Jacobian $169/144 > 1$, mean Jacobian $131/96$, strict radial positivity $4 c_0^2 < 3 c_1^2$, and exact area excess lower bound $33/2500 > 0$), and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## Priority & Attribution Note

- **Primary target**: Hunduma Legesse Geleta, *The Effect of Planar Harmonic Mappings on the Lebesgue Measure of Sets*, `arXiv:2601.14717v1` [math.CV] (submitted 2026-01-21, 13 pp.), Conjecture 1 (p. 2), Theorems 4.3-4.6, and Corollary 4.1 (pp. 8-11). (Note that Remarks on pp. 6-8 of `arXiv:2601.14717v1` internally refer to Theorem 4.1 as "Theorem 3.2".)
- **Origin-centered disk literature**: The concentric-disk area conjecture originates in N.-T. Koh and L. V. Kovalev, *Area contraction for harmonic automorphisms of the disk*, *Bull. Lond. Math. Soc.* 43(1) (2011), 91-96, DOI `10.1112/blms/bdq083` (`arXiv:0911.0623v3`), and its origin-centered disk case is studied via mean-width bounds in Deguang Zhong and David Kalaj, *Sharp mean-width and Jacobian bounds for Euclidean and hyperbolic harmonic maps*, `arXiv:2609.09316v1` [math.CV] (2026-09-08), which cites Geleta (`arXiv:2601.14717v1`) without refuting Conjecture 1, Theorems 4.3-4.6, or Corollary 4.1.

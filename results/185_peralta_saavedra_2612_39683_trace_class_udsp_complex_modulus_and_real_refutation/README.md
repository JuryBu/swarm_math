# Complete Resolution of Problem 10.11 (`arXiv:2612.39683v1`): Dimension-Free UDSP of $C_1(H)$ with Exact Complex Modulus and Refutation of the Real Linear Modulus

## Target Problem & Exact Scope

In **Antonio M. Peralta and Pedro Saavedra**, *Double spheres, measures of eccentricity, partial isometries and tripotents* (`arXiv:2612.39683v1`, submitted 23 Dec 2026), Section 10 (p. 62), Problem 10.11 asks:

> *Let $H$ be a non-zero Hilbert space. Does $C_1(H)$ have the UDSP? If so, can the modulus in Proposition 9.13 be used independently of the dimension of $H$?*

Recall that Proposition 9.13 gives the scalar $L_1$-moduli $\delta_{\mathbb{R}}(\varepsilon) = \varepsilon$ (real scalars) and $\delta_{\mathbb{C}}(\varepsilon) = 2 - \sqrt{4 - \varepsilon^2}$ (complex scalars). We resolve both questions completely across all real and complex Hilbert spaces (finite-dimensional, separable, and non-separable):

1. **Affirmative Universal UDSP with the Exact Complex Modulus (All Real & Complex $H \neq \{0\}$)**:
   For every non-zero real or complex Hilbert space $H$, every extreme point $e \in \partial_e(B_{C_1(H)})$ (reduced by isometric left/right unitary or orthogonal multiplication to a rank-one projection $p = \xi\xi^*$), and every $a \in B_{C_1(H)}$, there exists a genuine antipode $v \in \mathrm{Sph}^2_{C_1(H)}(p)$ ($\|v\|_1 = 1$, $\|p - v\|_1 = 2$) satisfying
   $$\|a - v\|_1^2 + \|p - a\|_1^2 \le 4.$$
   Consequently, $C_1(H)$ enjoys the uniform double sphere property (UDSP) over both $\mathbb{R}$ and $\mathbb{C}$ with the dimension-free modulus $\delta_{\mathbb{C}}(\varepsilon) = 2 - \sqrt{4 - \varepsilon^2}$ of Proposition 9.13.
   - **Proof Outline**: For $a = t S \rho$ ($t = \|a\|_1 \in (0, 1]$, $\rho = |a|/t \ge 0$ of trace $1$), pass to $a^*$ if necessary so that $\dim \ker(p - a) \le \dim \ker(p - a)^*$ (Hilbert dimension, covering non-separable spaces), and extend the polar partial isometry of $p - a$ to a global isometry $U$ with $U^*(p - a) = |p - a|$. Put $c = \operatorname{Re}\operatorname{tr}(U^* p)$ and $b = -\operatorname{Re}\operatorname{tr}(U^* a)/t$, so $d = \|p - a\|_1 = c + tb$. Choose a unitary/orthogonal $R$ acting non-trivially on at most $\mathrm{span}\{\xi, U\xi\}$ such that $R(U\xi) = \xi$ and $\operatorname{Re} R \ge cI$, and set $V = RU$, $v = -V\rho$. Then $Vp = p$, $p - v = V(p + \rho)$ has trace norm $2$, and on the realified Hilbert-Schmidt sphere the three unit vectors $h = S\sqrt{\rho}$, $k = -U\sqrt{\rho}$, $l = -V\sqrt{\rho}$ satisfy $(h, k) = b$, $(k, l) \ge c$, and $\|a - v\|_1 \le \|th - l\|_2$. Spherical angle triangle inequality for $b + c \ge 0$ yields $d^2 + \|a - v\|_1^2 \le 4 - (\sqrt{1-b^2} - \sqrt{1-c^2})^2 \le 4$; for $b + c < 0$, $d \le 1 - t$ and $\|a - v\|_1 \le 1 + t$ give $d^2 + \|a - v\|_1^2 \le 2 + 2t^2 \le 4$.
2. **Exact Refutation of the Real Linear Modulus $\delta_{\mathbb{R}}(\varepsilon) = \varepsilon$ for All $\dim H \ge 2$**:
   - Note that antipodes of $p = E_{11}$ need **not** be block-diagonal (for instance, the negative rank-one projection $v = -\frac{1}{2}\bigl(\begin{smallmatrix}1&1\\1&1\end{smallmatrix}\bigr)$ satisfies $\|v\|_1 = 1$ and $\|p - v\|_1 = 2$).
   - Instead, any norming functional $F$ for $p - v$ ($\|F\| \le 1$, $\operatorname{Re}\operatorname{tr}(F^*(p - v)) = 2$) satisfies $F\xi = F^*\xi = \xi$ and $v = -F|v|$, forcing the universal first-row ball constraint $\|v^*\xi + \xi/2\| \le 1/2$ for **every** $v \in \mathrm{Sph}^2_{C_1(H)}(p)$.
   - Taking $a = E_{12}$ and $\varepsilon = 7/5$ (so $\|p - a\|_1 = \sqrt{2} > 7/5$) yields, for every $v \in \mathrm{Sph}^2_{C_1(H)}(p)$,
     $$\|a - v\|_1 \ge \|(a - v)^*\xi\| \ge \frac{\sqrt{5} - 1}{2} > \frac{3}{5} = 2 - \varepsilon,$$
     strictly refuting $\delta_{\mathbb{R}}(\varepsilon) = \varepsilon$ whenever $\dim H \ge 2$ (while in dimension $1$ the real modulus holds trivially).

## Verification

Run `python -B -S verify_peralta_saavedra_2612_39683_trace_class_udsp.py` and `python -B -S -O verify_peralta_saavedra_2612_39683_trace_class_udsp.py` (standard library only, exact rational arithmetic, 10 physical source-level mutations verified and rejected in both normal and `-O` modes).

## Priority & Attribution Note

- **Primary source verification**: Verified against **Antonio M. Peralta and Pedro Saavedra**, *Double spheres, measures of eccentricity, partial isometries and tripotents*, `arXiv:2612.39683v1` (`2026-12-23T18:29:01Z`, 65 pp.): Definition 9.1 (p. 56), Lemma 9.12 and Proposition 9.13 (p. 58, `\label{prop:ell1-udsp}`), and Problem 10.11 (p. 62, `\label{prob:C1-udsp}`; p. 62 discloses Anthropic Claude assistance in proofreading and checking arguments).
- **External registry & priority status**: Timestamped in commit `dc2e21ac862ea3e125c8d30f75ad58e92244630d` (`2026-12-25T03:28:38Z`). Problem 10.11 was listed as an open problem on IsItSolved (`#p7180` / `posed-7180`, `2026-12-24T11:12:20.374Z`, `status="open"`, zero holders or reports), with zero external solution collisions.

## References

1. Antonio M. Peralta and Pedro Saavedra, *Double spheres, measures of eccentricity, partial isometries and tripotents*, `arXiv:2612.39683v1` [math.FA], submitted 23 Dec 2026 (65 pp.), DOI: [`10.48550/arXiv.2612.39683`](https://doi.org/10.48550/arxiv.2612.39683) (Definition 9.1, p. 56; Lemma 9.12 & Proposition 9.13, p. 58; Problem 10.11, p. 62; IsItSolved `#p7180`).
2. Charles Akemann and Bernard Russo, *Geometry of the unit sphere of a $C^*$-algebra and its dual*, Pacific Journal of Mathematics **32** (1970), no. 3, 575--585, DOI: [`10.2140/pjm.1970.32.575`](https://doi.org/10.2140/pjm.1970.32.575).
3. Michiya Mori, *Tingley's problem through the facial structure of operator algebras*, Journal of Mathematical Analysis and Applications **466** (2018), no. 2, 1281--1298, DOI: [`10.1016/j.jmaa.2018.06.050`](https://doi.org/10.1016/j.jmaa.2018.06.050).

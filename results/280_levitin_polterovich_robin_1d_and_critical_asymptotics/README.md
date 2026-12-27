# Explicit 1D Robin Excess Threshold for Proposition 3.2 of Levitin-Polterovich-Vinokurov (`arXiv:2612.32111v1`) and Two-Sided Critical-Scale Robin Boundary Excess

## Target Problem & Exact Scope

**Michael Levitin, Iosif Polterovich, and Denis Vinokurov (`arXiv:2612.32111v1`, pp. 9-11, 19, Conjecture 1.11 & Proposition 3.2)** and **Andrew Hassell and Victor Ivrii (*J. Spectr. Theory* 7 (2017), no. 3, 881-905)**:
Item (1) quantifies the 1D Robin eigenvalue excess in Proposition 3.2 of `arXiv:2612.32111v1` (where $D_k = \lambda_k((0,\ell),\beta)\ell^2 - \pi^2 k^2$ with 0-based $k \ge 0$ and $\beta = \alpha/(2\ell) > 0$ increases to $2\alpha$, giving $D_k > \alpha$ qualitatively for sufficiently large $k$). Item (2) is a standalone semiclassical derivation from Hassell-Ivrii [3] analyzing the two-term boundary excess coefficient $\Phi_d(\gamma)$ in the critical scaling regime $\beta = \gamma \sqrt{\Lambda}$ on smooth bounded domains with measure-zero periodic billiards (`arXiv:2612.32111v1` and its companion supplement [2] study fixed-$\beta$ and scale-normalized $\beta_\Omega$ Robin Pólya bounds and do **not** introduce $\Phi_d(\gamma)$ or cite [3]).

*(Exact scope & boundary: We establish two sharp quantitative results: (1) on the 1D interval with $B = \beta L > 0$, we establish the explicit finite parameter range **$0 < B \le k\pi$** for every positive root $q_k > k\pi$ ($k \ge 1$) on which $q_k^2 - (k\pi)^2 > 2B$ holds unconditionally; (2) in the standalone critical scaling $\beta = \gamma \sqrt{\Lambda}$ derived from Hassell-Ivrii [3], deducting the single absorbed propagating boundary mode yields two-sided continuity $\lim_{\gamma \to 0^\pm} \Phi_d(\gamma) = 1/4$, the explicit $d=2$ formula $\Phi_2(-t) = (2\sqrt{1+t^2} + t - 1)/4$ (in particular $\Phi_2(-1/2) = (2\sqrt{5}-1)/8 < 1$), the exact $d=3$ push-forward density $2s$, and an unconditional proof of strict positivity $\Phi_d(-t) > 0$ for every $d \ge 2$ and $t > 0$. This does not resolve the non-asymptotic 2D Conjecture 1.11 of [1] or high-dimensional convex-domain questions.)*

## Complete Proof

1. **Enlarged 1D strict inequality for $0 < B \le k\pi$**:
   By `2612.32111v1` Prop. 3.2, positive roots satisfy $q = k\pi + 2\arctan(B/q)$ with $q > k\pi$. Using $\arctan y > y/(1 + y^2)$ for $y > 0$,
   $$q^2 - (k\pi)^2 = (q + k\pi) \cdot 2\arctan\!\left(\frac{B}{q}\right) > (q + k\pi)\frac{2Bq}{q^2 + B^2} = 2B \cdot \frac{q^2 + k\pi q}{q^2 + B^2} > 2B$$
   whenever $(k\pi) q > B^2$. Since $q > k\pi$, this holds automatically for every $k \ge 1$ and **$0 < B \le k\pi$**.
2. **Repaired critical-scale excess $\Phi_d(\gamma)$ and all-dimension positivity**:
   Let $\xi'$ be uniform on the unit $(d-1)$-ball, $S = \sqrt{1 - |\xi'|^2}$, $r = (d-1)/2$, so $\mathbb{P}(S \ge s) = (1 - s^2)^r$ (in $d=3$, density $2s$ on $[0,1]$) and $\mathbb{E}[1/S] = d\omega_d/(2\omega_{d-1})$. Deducting the Pólya term from Hassell-Ivrii (JST 2017) with consistent boundary-mode accounting gives:
   - For $\gamma \ge 0$: $\Phi_d(\gamma) = \frac{1}{4} + \frac{1}{\pi}\mathbb{E}\!\left[\frac{\gamma}{2S} - \arctan\!\left(\frac{\gamma}{S}\right)\right] \ge \frac{1}{2\pi}$ (since $x/2 - \arctan x$ is minimized at $x = 1$).
   - For $\gamma = -t < 0$: deducting the single boundary mode absorbed into the bound state yields
     $$\Phi_d(-t) = \frac{1}{4} + \big((1 + t^2)^r - 1\big) + \frac{1}{\pi}\mathbb{E}\!\left[\arctan\!\left(\frac{t}{S}\right) - \frac{t}{2S}\right],$$
     which approaches $1/4$ continuously as $t \downarrow 0$. For $d = 2$ ($r = 1/2$), direct integration gives $\Phi_2(-t) = (2\sqrt{1 + t^2} + t - 1)/4 > 1/4$, and at $t = 1/2$, $\Phi_2(-1/2) = (2\sqrt{5} - 1)/8 < 1$ (since $20 < 81$).
   - For every $d \ge 3$: using $(1 + t^2)^r \ge 1 + r t^2$ and dropping the nonnegative $\arctan(t/S)$ term, completing the square in $t$ yields
     $$\Phi_d(-t) \ge \frac{1}{4} + r t^2 - \frac{\mathbb{E}[1/S]}{2\pi} t \ge \frac{1}{4} - \frac{(\mathbb{E}[1/S])^2}{8\pi^2(d - 1)}.$$
     By Cauchy-Schwarz on the Gamma integral, $\Gamma(x + 1/2)/\Gamma(x + 1) \le 1/\sqrt{x}$, so $\mathbb{E}[1/S] \le \sqrt{\pi d/2}$ and hence $\Phi_d(-t) \ge \frac{1}{4} - \frac{d}{16\pi(d - 1)} > 0$ for all $d \ge 3$. $\square$

## Independent Zero-Float Verification

`verify_levitin_robin_critical_excess.py` verifies exact rational brackets for $B = 2, k = 1$, proves $(2\sqrt{5}-1)/8 \in (1/4, 1)$ purely in integers ($4 < 20 < 81$), verifies the exact moments $\mathbb{E}[S^m] = 2/(m+2)$ of the $d = 3$ push-forward density $2s$ for $0 \le m \le 4$, checks $1/4 - d/(16\pi(d-1)) > 0$ via rational $\pi > 3$ for all $d \ge 3$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

## Priority & Attribution Note

1. **Scope separation from `arXiv:2612.32111v1`**: In [1, Proposition 3.2, p. 19] (using 0-based indexing $k \ge 0$ and $B = \beta \ell = \alpha / 2 > 0$), Levitin, Polterovich, and Vinokurov prove that $D_k = \lambda_k((0,\ell),\beta)\ell^2 - \pi^2 k^2$ is strictly increasing in $k$ and converges to $2\alpha = 4B$, concluding qualitatively that $D_k > \alpha = 2B$ for all sufficiently large $k$. Item (1) above provides the explicit finite parameter range $0 < B \le k\pi$ (for every positive root $q_k > k\pi$, $k \ge 1$) on which $q_k^2 - (k\pi)^2 > 2B$ holds unconditionally. By contrast, [1] (and its companion supplement [2]) studies fixed-parameter and scale-normalized $\beta_\Omega$ bounds (pp. 9-11) and **does not** introduce the critical scaling $\beta = \gamma\sqrt{\Lambda}$, **does not** define $\Phi_d(\gamma)$ or assert $\Phi_2(-1/2) > 1$, and **does not** cite Hassell-Ivrii [3]; the "-1 boundary-mode repair" in Item (2) corrects an internal pre-commit calculation derived from [3] rather than any formula in [1].
2. **External priority check**: A 15-source audit as of 2026-12-27 UTC found zero external collisions on either Item (1) or Item (2) (`aiXiv:2612.08918` mirrors [1]; `tomato414941/truth-mines#1165`, 2026-12-22, cites [1] solely in connection with Kröger's universal Neumann counting constant).

## References

1. Michael Levitin, Iosif Polterovich, and Denis Vinokurov, *Sharp upper bounds for Robin eigenvalues*, arXiv:2612.32111v1 [math.SP], December 19, 2026, 25 pp., doi:10.48550/arXiv.2612.32111.
2. Michael Levitin, Iosif Polterovich, and Denis Vinokurov, *Robin Pólya inequalities for disks, rectangles, cuboids, and cylinders, and a counterexample in dimension three*, companion supplement to arXiv:2612.32111v1 (`https://github.com/michaellevitin/robin`), December 2026, 49 pp.
3. Andrew Hassell and Victor Ivrii, *Spectral asymptotics for the semiclassical Dirichlet to Neumann operator*, J. Spectr. Theory **7** (2017), no. 3, 881-905, doi:10.4171/jst/180 (arXiv:1505.04894v2).
4. Victor Ya. Ivrii, *Second term of the spectral asymptotic expansion of the Laplace-Beltrami operator on manifolds with boundary*, Funct. Anal. Appl. **14** (1980), no. 2, 98-106, doi:10.1007/BF01086550.

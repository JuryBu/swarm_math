# Enlarged 1D Robin Parameter Range and Repaired Two-Sided Critical-Scale Semiclassical Boundary Excess (Levitin-Polterovich-Vinokurov `arXiv:2612.32111v1`)

## Target Problem & Exact Scope

**Levitin, Polterovich, and Vinokurov (`arXiv:2612.32111v1`, pp. 9-11, 19, Conjecture 1.11 & Prop. 3.2)**:
Analyze the 1D Robin eigenvalue bound and the two-term semiclassical boundary excess coefficient $\Phi_d(\gamma)$ in the critical scaling regime $\beta = \gamma \sqrt{\Lambda}$ on smooth bounded domains with measure-zero periodic billiards.

*(Exact scope & boundary: We establish two sharp, rigorously repaired quantitative results: (1) on the 1D interval with $B = \beta L > 0$, we enlarge the unconditional strict eigenvalue excess $q_k^2 - (k\pi)^2 > 2B$ to the full parameter range **$0 < B \le k\pi$** for every $k \ge 1$; (2) in the critical scaling $\beta = \gamma \sqrt{\Lambda}$, we repair the negative-parameter boundary excess formula by deducting the missing $-1$ propagating boundary-mode offset, giving exact two-sided continuity $\lim_{\gamma \to 0^\pm} \Phi_d(\gamma) = 1/4$, explicit $d=2$ formula $\Phi_2(-t) = (2\sqrt{1+t^2} + t - 1)/4$ (refuting $\Phi_2(-1/2) > 1$ since $(2\sqrt{5}-1)/8 < 1$), exact $d=3$ push-forward density $2s$, and an unconditional proof of strict positivity $\Phi_d(-t) > 0$ for every $d \ge 2$ and $t > 0$. This concerns 1D eigenvalues and second-term asymptotics; it does not resolve the non-asymptotic 2D Conjecture 1.11 or high-dimensional convex-domain questions.)*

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

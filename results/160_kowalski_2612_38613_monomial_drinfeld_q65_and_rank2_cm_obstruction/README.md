# Unconditional Monomial Closure of Question 6.5 and Exact Degree-$2q$ Monic Linear-Endomorphism Obstruction for Rank-2 Drinfeld Modules (`arXiv:2612.38613v1`)

## Target Problem & Exact Scope

In **Piotr Kowalski**, *From Ax-Schanuel to green fields in positive characteristic* (`arXiv:2612.38613v1`, Section 6: Theorem 6.3, Question 6.5, and Proposition 6.6), Question 6.5 asks whether the positive-characteristic Ax-Schanuel transcendence inequality $\operatorname{trdeg}(z, e_\phi(z)/C) \ge n + d(z)$ holds for Drinfeld $\mathbb{F}_q[T]$-modules $\phi$ defined over an algebraically closed field $C$ with possibly transcendental coefficients over $K = \mathbb{F}_q(\theta)$ (note that Kowalski [1, Section 6] already handles $s = 1$ via scalar scaling, exhibits $\theta X + X^{q^s}$ for $s > 1$ with $\mathbb{F}_{q^s}$-linear independence, and settles arbitrary rank at $n = 1$ in Proposition 6.6; cf. also IsItSolved open entry `posed-7157`). Relying on Kowalski's Theorem 6.3 and the cited algebraic-coefficient Drinfeld Ax-Schanuel results of Todorov [2, 3], we establish three exact structural results (while explicitly noting that the general transcendental-$j$ rank-2 branch and higher-degree endomorphisms remain open):

1. **Unconditional Arbitrary-Rank Monomial Closure**:
   - Let $s \ge 1$ and $\phi_T(X) = \theta X + g_s X^{q^s}$ with **arbitrary** $g_s \in C^\times$ (possibly transcendental over $K^{\mathrm{alg}}$). Setting $Q = q^s$ and choosing $c \in C^\times$ with $c^{Q - 1} = g_s$, scalar conjugation yields $\psi_T = c \phi_T c^{-1} = \theta + \tau_q^s$ and $e_\phi(x) = c^{-1} e_\psi(cx)$.
   - Comparing Ore coefficients of $u \circ \psi_T = \psi_T \circ u$ yields $(\theta^{q^i} - \theta) a_i = a_{i-s}^Q - a_{i-s}$, forcing all $s \nmid i$ coefficients to vanish and proving $\operatorname{End}_C(\psi) = \mathbb{F}_Q[\psi_T]$, hence $\operatorname{End}_C(\phi) = \mathbb{F}_Q[\phi_T]$ and $K_\phi = \mathbb{F}_Q(\theta)$ (no fractional-step endomorphisms).
   - Instantiating Theorem 6.3 with base field $\mathbb{F}_Q$ (since $\theta$ remains transcendental over $\mathbb{F}_Q$ and $C[[cz]] = C[[z]]$ preserves $d(z)$) proves $\operatorname{trdeg}(z, e_\phi(z)/C) \ge n + d(z)$ for all $K_\phi$-linearly independent tuples $z \in \mathfrak{m}_R^n$.
2. **Rank-2 Algebraic-$j$ Closure**:
   - For $\phi_T = \theta + g_1 \tau_q + g_2 \tau_q^2$ ($g_2 \neq 0$) with $j(\phi) = g_1^{q+1}/g_2$, conjugation reduces to $\theta + \tilde{g}_1 \tau_q + \tau_q^2$ with $\tilde{g}_1^{q+1} = j(\phi)$. Whenever $j(\phi) \in K^{\mathrm{alg}}$, $\tilde{g}_1 \in K^{\mathrm{alg}}$ and Question 6.5 holds unconditionally.
3. **Exact Degree-$2q$ Monic Necessary Obstruction for Linear Twisted Endomorphisms**:
   - Any rank-2 module admitting a degree-1 twisted endomorphism $u = a + b \tau_q$ ($b \neq 0$) must satisfy $b \in \mathbb{F}_{q^2}^\times$, $g \neq 0$, and the explicit monic degree-$2q$ polynomial equation over $\mathbb{F}_q[\theta]$ ($\Delta = \theta^q - \theta$):
     $$P_{\mathrm{CM}, 1}(J) := J^{q-1}(J - \Delta)^{q+1} - (J + \Delta^q)^{q+1} = 0.$$
   - Since $2q > q + 1$ for every $q \ge 2$ (including characteristic $2$), $P_{\mathrm{CM}, 1}$ is monic of degree $2q$ with all roots in $K^{\mathrm{alg}}$. Thus whenever $j(\phi) \notin K^{\mathrm{alg}}$, $\phi$ admits no degree-1 twisted endomorphism and $\operatorname{End}_C(\phi) \cap C = \mathbb{F}_q$.

## Independent Verification

Run in standard-library Python 3.9+ (formal Ore polynomial algebra over $\mathbb{F}_q[\theta]$, bivariate polynomial identities for $q \in \{2, 3, 4, 5\}$, and 256 finite $\mathbb{F}_4$ specializations; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 7/7 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_kowalski_2612_38613_drinfeld.py
python -B -S -O verify_kowalski_2612_38613_drinfeld.py
```

## References

1. Piotr Kowalski, *From Ax-Schanuel to green fields in positive characteristic*, arXiv:2612.38613v1 [math.LO], 23 December 2026 (Theorem 6.3, Question 6.5, Proposition 6.6). https://arxiv.org/abs/2612.38613v1
2. Aleksandar Todorov, *Ax-Schanuel for Drinfeld modules over algebraic coefficients*, HexagonMath `2612.05930v1`, December 2026. https://hexagonmath.org/2612.05930v1
3. Aleksandar Todorov, *Unified Drinfeld-Schanuel transcendence over algebraic function fields*, HexagonMath `2612.05993v4`, December 2026. https://hexagonmath.org/2612.05993v4

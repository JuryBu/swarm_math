# Thermodynamic Formalism for Full $2M$-Dimensional One-Symbol Potentials on the Dyck Shift (`arXiv:2612.39679v1`)

## Target Problem & Exact Scope

In **Sebasti\'an A. Ram\'irez and Bruno Yemini**, *Coexistence of equilibrium states on the Dyck shift* (`arXiv:2612.39679v1 [math.DS]`, Dec 2026), Definition 1.1 restricts to bilateral potentials $\mathcal{B}$ (independent of unmatched bracket colors), while Example 1.2(c) and Remark 6.3 highlight non-bilateral potentials such as $\mathbf{1}_{[x_0 = \beta_1]} \notin \mathcal{B}$.

We completely resolve the thermodynamic formalism across the full $2M$-dimensional space $F_1(\Sigma_D)$ of positive-weight one-symbol potentials ($u_i = e^{\phi(\alpha_i)} > 0$, $v_i = e^{\phi(\beta_i)} > 0$, $M \ge 2$, $U = \sum u_i$, $V = \sum v_i$, $W = \sum u_i v_i$, $S = \max(U, V)$), explicitly noting that general multi-coordinate H\"older potentials outside $F_1(\Sigma_D)$ remain open:

1. **Exact Partition Generating Function & Global Topological Pressure**:
   The weighted admissible-word generating function is
   $$G(z) = \frac{D(z)}{(1 - U z D(z))(1 - V z D(z))}, \qquad D(z) = 1 + W z^2 D(z)^2.$$
   Since $U V - W = \sum_{i \neq j} u_i v_j > 0$, we have $S > \sqrt{W}$, placing the unique dominant pole strictly inside the branch radius $1/(2\sqrt{W})$ and giving $P_{\Sigma_D}(\Phi) = \log(S + W/S)$.
2. **Tower-Conditional KL Uniqueness & Complete Phase Trichotomy**:
   Using the measurable shift-equivariant bijection recording colors only on opening brackets (and boundary-chord expectation $o(n)$ without requiring finite mean chord length), the conditional entropy $h(X) = h(Y) + H(C_0 \mid Y, C_{-\infty}^{-1})$ yields exact tower-peeling uniqueness of the paired-chord kernel $b_i = u_i v_i / W$ and free-bracket kernel $a_i = u_i / U$ on i.i.d. skeleton walks:
   - $U > V$: unique equilibrium state $\mu_\alpha^*$; $U < V$: unique equilibrium state $\mu_\beta^*$;
   - $U = V$: exactly two ergodic equilibrium states $\mu_\alpha^*, \mu_\beta^*$ (with zero neutral equilibrium states on $A_0$).
3. **Natural Shadow Non-Product vs. Abstract Bernoullicity & Exact Entropy Difference**:
   Whenever $(v_1, \dots, v_M)$ is non-constant, the natural shadow on $\Sigma_\alpha$ is strictly non-product (two-cell covariance $q(p-q)(b_i - a_i) \neq 0$), yet $(\Sigma_D, \sigma, \mu_\alpha^*)$ is a measurable factor of a finite-alphabet Bernoulli shift and therefore abstractly Bernoulli by Ornstein's factor theorem. On $U = V$, the exact isomorphism invariant is
   $$h(\mu_\alpha^*) - h(\mu_\beta^*) = \frac{U^2 - W}{U(U^2 + W)} \sum_{i=1}^M (v_i \log v_i - u_i \log u_i).$$

## Verification

Run `python -B -S verify_dyck_nonbilateral_thermodynamics.py` and `python -B -S -O verify_dyck_nonbilateral_thermodynamics.py` (standard library only, exact rational and stack-word enumeration cross-checks, 14 physical source-level mutations verified and rejected in both modes).

## References

1. Sebastian A. Ramirez and Bruno Yemini, *Coexistence of equilibrium states on the Dyck shift*, `arXiv:2612.39679v1`, December 23, 2026. https://arxiv.org/abs/2612.39679v1

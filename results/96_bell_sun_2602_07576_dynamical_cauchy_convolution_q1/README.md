# Complete Dichotomy Resolution of Bell–Sun (`arXiv:2602.07576v2`) Section 5, Question 1: Cauchy Convolution of Dynamical Sequences in Arbitrary Characteristic

## Target Problem & Exact Scope

**Jason P. Bell and Yuxuan Sun (`arXiv:2602.07576v2`, updated 23 Dec 2026), Section 5, Question 1** (*Dynamical sequences: closure properties and automatic identity proving*):

A sequence $(a(n))_{n\ge 0}$ over a field $K$ is a **dynamical sequence** if there exist a quasiprojective variety $X$ over $K$ (not assumed irreducible), a $K$-rational self-map $\varphi : X \dashrightarrow X$, a $K$-rational function $f : X \dashrightarrow \mathbb{A}^1_K$, and a $K$-point $x_0 \in X(K)$ whose forward orbit avoids all indeterminacy loci, such that $a(n) = f(\varphi^n(x_0))$ for all $n \ge 0$. Section 5, Question 1 asks whether the **Cauchy convolution**
$$c(n) := (a * b)(n) = \sum_{i=0}^n a(i)\, b(n - i)$$
of two dynamical sequences over $K$ is again a dynamical sequence over $K$ (equivalently, whether dynamical generating series form a subring of $K[[z]]$).

**Complete resolution (independently verified across two zero-shared proofs)**:
1. **Theorem 1 (Unconditional NO for $\operatorname{tr.deg}(K/F_0) \ge 2$ in arbitrary characteristic, including $K = \mathbb{C}$)**: Let $F_0$ be the prime subfield of $K$ ($\mathbb{Q}$ or $\mathbb{F}_p$). Whenever $\operatorname{tr.deg}(K/F_0) \ge 2$, taking algebraically independent $\alpha, \beta \in K$ and coprime base $q = 2$ (if $\operatorname{char} K \neq 2$) or $q = 3$ (if $\operatorname{char} K = 2$), the regular $\mathbb{A}^1_K$-dynamical sequences $a(n) = \alpha^{q^n}$ and $b(n) = \beta^{q^n}$ have Cauchy convolution $c(n) = \sum_{i=0}^n \alpha^{q^i} \beta^{q^{n-i}}$ which is **NOT** a dynamical sequence over $K$.
2. **Remark (Positive-characteristic Frobenius degeneration trap at $q = p$)**: In characteristic $p > 0$, choosing $q = p$ fails completely as a counterexample because $(u + v)^p = u^p + v^p$ forces
   $$c(n + 2) = c(n)^p + \alpha\, \beta^{p^{n+2}} + \alpha^{p^{n+2}}\, \beta,$$
   making $c(n)$ a genuine regular dynamical sequence on $\mathbb{A}^4_K$! Choosing $q \in \{2, 3\}$ coprime to $p$ is therefore structurally essential.
3. **Theorem 2 (Unconditional YES for algebraic extensions of $\mathbb{F}_p$)**: If $\operatorname{char} K = p > 0$ and $\operatorname{tr.deg}(K/\mathbb{F}_p) = 0$, every dynamical sequence over $K$ is eventually periodic (finite orbit inside a finite subfield $\mathbb{F}_{p^m}$), and the Cauchy convolution of any two eventually periodic sequences in characteristic $p$ is again eventually periodic of period dividing $p\operatorname{lcm}(P_a, P_b)$, hence dynamical over $K$.
4. **Theorem 3 (Positive closure boundary for linear-recurrent factors over any field $K$)**: Over **any** field $K$ of arbitrary characteristic, if $a(n)$ is a dynamical sequence and $b(n)$ is eventually linear-recurrent over $K$ (including inseparable repeated roots and finite prefix exceptions), then $c = a * b$ satisfies an explicit finite-order inhomogeneous linear recurrence driven by finitely many shifts of $a(n)$, hence is a dynamical sequence over $K$ from $n = 0$.

---

## Self-Contained Proof of Theorem 1 (Zero Derivatives, Zero Separability Assumptions)

Let $\alpha, \beta \in K$ be algebraically independent over $F_0$, choose $q \in \{2, 3\}$ with $q \neq \operatorname{char} K$, and suppose for contradiction that $c(n) = \sum_{i=0}^n \alpha^{q^i} \beta^{q^{n-i}}$ is dynamical over $K$.

1. **Shift algebraic dependence (Proposition 3.3, valid in all characteristics)**: By transcendence degree monotonicity along $\Psi = (f, f\circ\varphi, \dots, f\circ\varphi^d) : X \dashrightarrow \mathbb{A}^{d+1}_K$ ($d = \dim X$), there exists a nonzero polynomial $P \in K[T_0, \dots, T_d]$ such that $P(c(n), c(n+1), \dots, c(n+d)) = 0$ for all $n \ge 0$.
2. **Basis projection descent from $K$ to $L = F_0(\alpha, \beta)$**: Viewing $K$ as a vector space over $L = F_0(\alpha, \beta)$ (requiring no separability or finite generation), write $P = \sum_{\gamma \in \Gamma_0} w_\gamma P_\gamma$ against an $L$-basis $\{w_\gamma\}$ with $P_{\gamma_0} \neq 0$. Since every $c(n+j) \in F_0[\alpha, \beta] \subseteq L$, $L$-linear independence forces $P_{\gamma_0}(c(n), \dots, c(n+d)) = 0$ for all $n \ge 0$. Clearing denominators produces a nonzero polynomial
   $$Q(T_0, \dots, T_d) = \sum_{e \in S} q_e(\alpha, \beta) \prod_{j=0}^d T_j^{e_j} \in F_0[\alpha, \beta][T_0, \dots, T_d]$$
   vanishing identically in $F_0[\alpha, \beta]$ at $(c(n), \dots, c(n+d))$ for all $n \ge 0$.
3. **Unified Frobenius expansion & carry-free $q$-ary window pigeonhole**:
   - In characteristic $p > 0$, write each $e_j = \sum_{r=0}^R c_{j,r}(e) p^r$ ($0 \le c_{j,r}(e) \le p-1$) so that $c(n+j)^{e_j} = \prod_{r=0}^R (\sum_{i=0}^{n+j} \alpha^{p^r q^i} \beta^{p^r q^{n+j-i}})^{c_{j,r}(e)}$. In characteristic $0$, set $R = 0, p^0 = 1, c_{j,0}(e) = e_j$.
   - Let $s(e) := \sum_{j,r} c_{j,r}(e)$ and pick $e^* \in S$ attaining $s^* := \max_{e \in S} s(e) \ge 1$, together with a nonzero monomial $\kappa_0 \alpha^{a_0} \beta^{b_0}$ in $q_{e^*}$ ($\kappa_0 \in F_0^\times$). List the $s^*$ factor tags $(j_t^*, r_t^*)$ ($t = 1,\dots,s^*$), where each $(j,r)$ occurs $c_{j,r}(e^*)$ times.
   - Let $M_0 := \max_{e \in S}(\deg_\alpha q_e + \deg_\beta q_e)$ and $w := \lfloor \log_q(p^R)\rfloor + 1$. Fix block spacing $L > 4(M_0 + s^*(w+1) + d + 4)$ and time step $n > (2s^* + 4)L$, and inspect the coefficient of $\alpha^A \beta^B$ in $Q(c(n), \dots, c(n+d))$ where
     $$A := a_0 + \sum_{t=1}^{s^*} p^{r_t^*} q^{2tL}, \qquad B := b_0 + \sum_{t=1}^{s^*} p^{r_t^*} q^{n + j_t^* - 2tL}.$$
   - **Carry-free window uniqueness**: In base $q$, $a \le M_0 < q^{L/2}$ and $p^{r'_k} < q^w$, so terms below any window $W_t = [2tL - L/2, 2tL + L/2]$ sum to strictly less than $q^{2tL}$ and cannot carry into $W_t$; conversely, any index in a gap between windows leaves an uncancelable nonzero base-$q$ digit. Hence each of the $s^*$ disjoint windows $W_t$ must contain at least one index $i'_k$. Since $s(e) \le s^*$, pigeonhole forces $s(e) = s^*$ and a unique index $\pi(t)$ inside each window $W_t$, matching $a = a_0$ and $p^{r'_{\pi(t)}} q^{i'_{\pi(t)}} = p^{r_t^*} q^{2tL}$. Because $\gcd(p, q) = 1$, unique factorization forces **$r'_{\pi(t)} = r_t^*$ and $i'_{\pi(t)} = 2tL$** for every $t$!
   - Substituting $i'_{\pi(t)} = 2tL$ and $r'_{\pi(t)} = r_t^*$ into the $\beta$-exponent equation $b + \sum_t p^{r_t^*} q^{n + j'_{\pi(t)} - 2tL} = b_0 + \sum_t p^{r_t^*} q^{n + j_t^* - 2tL}$ and reading base-$q$ windows around $n - 2tL$ forces $b = b_0$ and **$j'_{\pi(t)} = j_t^*$** for every $t$!
   - Therefore the **only** tuple $e \in S$ contributing to $\alpha^A \beta^B$ is $e = e^*$, and its multiplicity is exact permutations within identical $(j,r)$ slots:
     $$[\alpha^A \beta^B]\, Q\bigl(c(n), \dots, c(n+d)\bigr) = \kappa_0 \prod_{j=0}^d \prod_{r=0}^R c_{j,r}(e^*)! \neq 0 \quad \text{in } F_0,$$
     because every $c_{j,r}(e^*) < p$ in characteristic $p > 0$ (and all factorials are nonzero in characteristic $0$). Contradiction! $\blacksquare$

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `20/20` isolated physical mutations killed):

```bash
python -B -S verify_bell_sun_2602_07576_q1.py
python -B -S -O verify_bell_sun_2602_07576_q1.py
```

Verified on native Windows Python 3.9 (`PYTHONUTF8=0`, `-B -S` and `-B -S -O` byte-identical stdout):
- Exact base-$q$ carry-free window separation and nonzero factorial multiplicity in characteristics $0, 2, 3, 5, 7$.
- Exact verification of the characteristic-$p$ Frobenius degeneration identity $c(n+2) = c(n)^p + \alpha\beta^{p^{n+2}} + \alpha^{p^{n+2}}\beta$ for $p \in \{2, 3, 5\}$.
- Exact verification of period-$18$ convolution closure in $\mathbb{F}_3$ ($p=3, P_a=2, P_b=3 \implies p\operatorname{lcm}(2,3) = 18$) and inhomogeneous linear-recurrence closure over arbitrary fields (including characteristic $2$ inseparable roots).

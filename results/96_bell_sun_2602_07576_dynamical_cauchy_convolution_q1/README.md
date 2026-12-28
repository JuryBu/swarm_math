# Positive-Characteristic Dichotomy and Linear-Recurrent Closure for Bell-Sun (arXiv:2602.07576v2) Section 5, Question 1 on Cauchy Convolutions of Dynamical Sequences

## Target Problem & Exact Scope

**Jason P. Bell and Yuxuan Sun (`arXiv:2602.07576v2`, revised 23 Dec 2026; v1 submitted 7 Feb 2026), Section 5, Question 1 (`\label{quest:1}`, p. 21)** (*Dynamical sequences: closure properties and automatic identity proving*):

Over a field $K$, a sequence $(a(n))_{n \ge 0}$ in $K$ is a **dynamical sequence** if there exist a quasiprojective variety $X$ (possibly reducible, defined over an overfield $K' \supseteq K$), a rational self-map $\varphi : X \dashrightarrow X$, a rational observable $f : X \dashrightarrow \mathbb{A}^1$, and a starting point $x_0 \in X$ avoiding the indeterminacy loci along its forward orbit such that $a(n) = f(\varphi^n(x_0)) \in K$ for all $n \ge 0$. Section 5, Question 1 asks whether the **Cauchy convolution**
$$c(n) := (a * b)(n) = \sum_{i=0}^n a(i)\, b(n - i)$$
of two dynamical sequences over $K$ is necessarily a dynamical sequence over $K$.

**Exact scope established here (and remaining open boundary)**:
1. **Characteristic zero ($\operatorname{char} K = 0$)**: Already resolved negatively over **every** field of characteristic zero by Zixuan He (`WRS-P010353-v1`, 19 Dec 2026) via the integer squaring orbit $a(n) = 2^{2^n}$; see Priority & Attribution Note below.
2. **Theorem 1 (Positive-characteristic negative answer for $\operatorname{tr.deg}(K/\mathbb{F}_p) \ge 2$, uniform across all characteristics)**: Let $F_0$ be the prime subfield of $K$. Whenever $\operatorname{tr.deg}(K/F_0) \ge 2$, choosing algebraically independent $\alpha, \beta \in K$ and base $q = 2$ (if $\operatorname{char} K \neq 2$) or $q = 3$ (if $\operatorname{char} K = 2$), the regular $\mathbb{A}^1_K$-dynamical sequences $a(n) = \alpha^{q^n}$ and $b(n) = \beta^{q^n}$ have Cauchy convolution $c(n) = \sum_{i=0}^n \alpha^{q^i} \beta^{q^{n-i}}$ which is **not** a dynamical sequence over $K$ (nor over any overfield $K' \supseteq K$).
3. **Remark (Frobenius degeneration at $q = p$ in characteristic $p > 0$)**: Unlike characteristic zero, both Zixuan He's integer sequence $2^{2^n} \bmod p$ (eventually periodic in $\mathbb{F}_p$) and the base-$p$ pair $\alpha^{p^n}, \beta^{p^n}$ fail to produce counterexamples in characteristic $p > 0$: $(u + v)^p = u^p + v^p$ forces $c(n + 2) = c(n)^p + \alpha \beta^{p^{n+2}} + \alpha^{p^{n+2}} \beta$, realizing $c(n)$ as a regular dynamical sequence on $\mathbb{A}^4_K$. Choosing $\gcd(p, q) = 1$ is therefore essential.
4. **Theorem 2 (Affirmative closure over algebraic extensions of $\mathbb{F}_p$)**: If $\operatorname{char} K = p > 0$ and $\operatorname{tr.deg}(K/\mathbb{F}_p) = 0$ (with geometric data defined over an algebraic extension of $\mathbb{F}_p$), every dynamical sequence over $K$ is eventually periodic, and the Cauchy convolution of any two eventually periodic sequences in characteristic $p$ is eventually periodic of period dividing $p \operatorname{lcm}(P_a, P_b)$, hence dynamical over $K$.
5. **Theorem 3 (Linear-recurrent factor closure in arbitrary characteristic)**: Over any field $K$ of arbitrary characteristic, if $a(n)$ is dynamical and $b(n)$ is eventually linear-recurrent over $K$ (including inseparable repeated roots), then $c = a * b$ is a dynamical sequence over $K$ from $n = 0$.
6. **Remaining open case**: Positive characteristic $\operatorname{char} K = p > 0$ with $\operatorname{tr.deg}(K/\mathbb{F}_p) = 1$ (e.g., $K = \mathbb{F}_p(t)$ or $\overline{\mathbb{F}_p(t)}$) remains open.

## Priority & Attribution Note

**Partial external priority concession (characteristic zero)**: Five days prior to this directory's commit (`7d46d0224a2b86264cdde1091d8314334f144d37`, `2026-12-24T18:15:26Z`), **Zixuan He** (University of Glasgow) published *Two obstructions to representing sequences by rational dynamics* (`WRS-P010353-v1`, first public `2026-12-19`, PDF compiled `2026-12-18T14:23:50Z`, `https://worldresearchstate.com/research/papers/WRS-P010353/v/1/`), proving in Theorem 1 that $a_n = 2^{2^n}$ has non-dynamical Cauchy square over **every** field $K$ of characteristic zero. Priority for the negative answer to Question 1 in characteristic zero belongs to Zixuan He (and covers $\operatorname{tr.deg}(K/\mathbb{Q}) \in \{0, 1\}$ as well as $\ge 2$). Because $2^{2^n} \bmod p$ is eventually periodic in $\mathbb{F}_p$, `WRS-P010353-v1` does not address positive characteristic $\operatorname{char} K = p > 0$; the positive-characteristic dichotomy (Theorems 1 and 2 and the $q = p$ Frobenius collapse) and general linear-recurrent convolution closure (Theorem 3) are the distinct contributions of this directory.

## Proof

### Proof of Theorem 1

Let $\alpha, \beta \in K$ be algebraically independent over the prime subfield $F_0$, fix $q \in \{2, 3\}$ with $q \neq \operatorname{char} K$, and suppose $c(n) = \sum_{i=0}^n \alpha^{q^i} \beta^{q^{n-i}}$ is realized by a dynamical system $(X, \varphi, f, x_0)$ of dimension $d = \dim X$ defined over some overfield $K' \supseteq K$.

1. **Shift algebraic dependence (Bell-Sun Proposition 3.3)**: The rational map $(f, f \circ \varphi, \dots, f \circ \varphi^d) : X \dashrightarrow \mathbb{A}^{d+1}_{K'}$ has image closure of dimension $\le d$, so there exists a nonzero polynomial $P \in K'[T_0, \dots, T_d]$ vanishing at $(c(n), \dots, c(n + d))$ for all $n \ge 0$.
2. **Vector-space descent to $F_0[\alpha, \beta]$**: Choosing a basis $\{w_\gamma\}$ of $K'$ as a vector space over $L := F_0(\alpha, \beta)$ (requiring no separability or finite generation) and expanding $P = \sum_\gamma w_\gamma P_\gamma$, the fact that $c(n + j) \in L$ forces every nonzero coordinate $P_{\gamma_0} \in L[T_0, \dots, T_d]$ to vanish on $(c(n), \dots, c(n + d))$. Clearing denominators yields a nonzero polynomial $Q(T_0, \dots, T_d) = \sum_{e \in S} q_e(\alpha, \beta) \prod_{j=0}^d T_j^{e_j} \in F_0[\alpha, \beta][T_0, \dots, T_d]$ vanishing identically at $(c(n), \dots, c(n + d))$ for all $n \ge 0$.
3. **Frobenius digit expansion and carry-free base-$q$ windows**: In characteristic $p > 0$, write $e_j = \sum_{r=0}^R c_{j,r}(e) p^r$ ($0 \le c_{j,r}(e) \le p - 1$), so $c(n + j)^{e_j} = \prod_{r=0}^R (\sum_{i=0}^{n+j} \alpha^{p^r q^i} \beta^{p^r q^{n+j-i}})^{c_{j,r}(e)}$ (in characteristic $0$, set $R = 0, p^0 = 1, c_{j,0}(e) = e_j$). Put $s(e) := \sum_{j,r} c_{j,r}(e)$, pick $e^* \in S$ maximizing $s^* := \max_{e \in S} s(e) \ge 1$, pick a nonzero term $\kappa_0 \alpha^{a_0} \beta^{b_0}$ in $q_{e^*}$ ($\kappa_0 \in F_0^\times$), and list the $s^*$ factor tags $(j_t^*, r_t^*)$ ($1 \le t \le s^*$) where $(j, r)$ appears $c_{j,r}(e^*)$ times. With $M_0 := \max_{e \in S}(\deg_\alpha q_e + \deg_\beta q_e)$ and $w := \lfloor \log_q(p^R) \rfloor + 1$ (or $1$ in char $0$), fix $L > 4(M_0 + s^*(w + 1) + d + 4)$ and $n > (2s^* + 4)L$, and inspect the coefficient of $\alpha^A \beta^B$ in $Q(c(n), \dots, c(n + d))$ for
   $$A := a_0 + \sum_{t=1}^{s^*} p^{r_t^*} q^{2tL}, \qquad B := b_0 + \sum_{t=1}^{s^*} p^{r_t^*} q^{n + j_t^* - 2tL}.$$
   In any candidate summand $\alpha^a \beta^b \prod_{k=1}^{s(e)} \alpha^{p^{r'_k} q^{i'_k}} \beta^{p^{r'_k} q^{n + j'_k - i'_k}}$ matching $\alpha^A \beta^B$, $a \le M_0 < q^{L/2}$ and $s(e) p^{r'_k} < s^* q^w < q^{L/4}$, so terms below any window $W_t = [2tL - L/2, 2tL + L/2]$ sum to strictly less than $q^{2tL}$ and cannot carry into $W_t$, while any term outside $\bigcup_{t=1}^{s^*} W_t$ (above $M_0$) leaves an uncancelable nonzero base-$q$ digit outside the windows. Hence each of the $s^*$ disjoint windows $W_t$ contains at least one $i'_k$. Since $s(e) \le s^*$, pigeonhole forces $s(e) = s^*$, $a = a_0$, and a unique index $\pi(t)$ per window satisfying $p^{r'_{\pi(t)}} q^{i'_{\pi(t)}} = p^{r_t^*} q^{2tL}$; since $\gcd(p, q) = 1$, unique factorization gives $r'_{\pi(t)} = r_t^*$ and $i'_{\pi(t)} = 2tL$. Reading base-$q$ windows around $n - 2tL$ in the $\beta$-exponent equation $b + \sum_t p^{r_t^*} q^{n + j'_{\pi(t)} - 2tL} = B$ then forces $b = b_0$ and $j'_{\pi(t)} = j_t^*$ for every $t$. Thus only $e = e^*$ contributes, with coefficient
   $$[\alpha^A \beta^B]\, Q\bigl(c(n), \dots, c(n + d)\bigr) = \kappa_0 \prod_{j=0}^d \prod_{r=0}^R c_{j,r}(e^*)! \neq 0 \quad \text{in } F_0,$$
   since $c_{j,r}(e^*) < p$ in characteristic $p > 0$. Contradiction.

### Proof of Theorems 2 and 3

- **Theorem 2**: When $\operatorname{char} K = p > 0$ and the system $(X, \varphi, f, x_0)$ is defined over an algebraic extension of $\mathbb{F}_p$, the finitely many coefficients defining $X$, $\varphi$, $f$, and the coordinates of $x_0$ generate a finite field $\mathbb{F}_{p^m}$. Because $X(\mathbb{F}_{p^m})$ is finite, the forward orbit $(\varphi^n(x_0))_{n \ge 0}$ is eventually periodic, so $a(n)$ and $b(n)$ have rational generating series $A(z) = \frac{U_a(z)}{1 - z^{P_a}}$ and $B(z) = \frac{U_b(z)}{1 - z^{P_b}}$ in $K(z)$. Setting $L = \operatorname{lcm}(P_a, P_b)$, $(1 - z^{P_a})(1 - z^{P_b})$ divides $(1 - z^L)^2$, and in characteristic $p \ge 2$ we have $(1 - z^L)^2 \mid (1 - z^L)^p = 1 - z^{pL}$. Hence $(A \cdot B)(z) = \frac{\widetilde{U}(z)}{1 - z^{pL}}$ is eventually periodic of period dividing $pL$, which is realizable on a finite zero-dimensional variety (or cyclic permutation polynomial on $\mathbb{A}^1_K$).
- **Theorem 3**: Over any field $K$, if $b(n)$ satisfies $\sum_{u=0}^r \gamma_u b(n + r - u) = 0$ ($\gamma_0 = 1$) for all $n \ge N_0$, then $B(z) = \frac{Q(z)}{C(z)}$ where $C(z) = 1 + \gamma_1 z + \dots + \gamma_r z^r$ and $M := \max(\deg Q, r) < N_0 + r + 1$. Multiplying $C(z) \sum_{n \ge 0} c(n) z^n = Q(z) \sum_{n \ge 0} a(n) z^n$ equates coefficients for all $n \ge 0$ to an inhomogeneous recurrence $c(n + M) = -\sum_{u=1}^r \gamma_u c(n + M - u) + \sum_{v=0}^{\deg Q} q_v a(n + M - v)$. Augmenting the state space $X \times X_1 \times \dots \times X_M$ (tracking $\varphi^n(x_0), \dots, \varphi^{n+M}(x_0)$) by $\mathbb{A}^M_K$ storing $(c(n), \dots, c(n + M - 1))$ updates rationally without division by zero and outputs $c(n)$ for every $n \ge 0$. $\blacksquare$

## Independent Verification

Run with Python 3.9+ standard library only (dual-mode byte-identical stdout, zero stderr):

```bash
python3 -B -S verify_bell_sun_2602_07576_q1.py
python3 -B -S -O verify_bell_sun_2602_07576_q1.py
```

The verifier checks base-$q$ carry-free window separation across characteristics $0, 2, 3, 5, 7$, the $q = p$ Frobenius dynamical collapse identity, positive-characteristic periodic convolution closure, and inhomogeneous linear-recurrence closure (including inseparable roots in characteristic $2$), killing `20/20` physical mutations.

## References

1. Jason P. Bell and Yuxuan Sun, *Dynamical sequences: closure properties and automatic identity proving*, arXiv:2602.07576v2 [cs.SC] (revised 23 December 2026; v1 submitted 7 February 2026; to appear in *Journal of Symbolic Computation*), https://arxiv.org/abs/2602.07576v2.
2. Zixuan He, *Two obstructions to representing sequences by rational dynamics*, World Research State preprint `WRS-P010353-v1`, 19 December 2026, https://worldresearchstate.com/research/papers/WRS-P010353/v/1/.

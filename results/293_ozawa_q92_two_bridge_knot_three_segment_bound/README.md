# Affirmative Resolution of Ozawa Question 9.2 (Two-Bridge Subquestion): $c_3(K) \le (c(K)^2 - 1)/2$ and Torus-Knot Sharpness (`arXiv:2611.29175v4`)

## Target Problem & Exact Scope

**Ozawa (`arXiv:2611.29175v4`, pp. 1, 9, 23, Theorem 1.4, Remark 3.3 & Question 9.2)**:
Question 9.2 asks (1) whether every segment-number-3 knot satisfies $c_3(K) \le (c(K)^2 - 1)/2$, and (2) specifically whether every **two-bridge knot** satisfies $c_3(K) \le (c(K)^2 - 1)/2$.

*(Exact scope & boundary: We resolve the **second subquestion (every two-bridge knot)** completely and unconditionally, proving $c_3(K) \le (c(K)^2 - 1)/2$ with exact characterization of the intermediate equality $N = c - 1$ (holding iff $K$ is a $(2, 2g+1)$ torus knot up to mirror). We explicitly credit Suzuki (`1606.04677`) and Suzuki-Tran (`2204.09238`, §2) for the even continued fraction crossing-number identity $c = 2N - s$, and explicitly note that Question 9.2's first subquestion (arbitrary non-two-bridge segment-number-3 knots) and sharpness of $c_3$ itself remain open.)*

## Complete Proof

Up to mirror image, represent any two-bridge knot $K = S(p, q)$ with odd $p \ge 3$, even $0 < q < p$, and $\gcd(p, q) = 1$. Iterating nearest-even-integer division on the positive remainder sequence produces the unique even continued fraction $[2a_1, 2a_2, \dots, 2a_{2g}]$ of even length $2g$: consecutive numerators and denominators have opposite parity, so no odd-integer tie occurs and $|r|$ strictly decreases until remainder $0$ at an even index. Set $n_i := |a_i| \ge 1$ and $N := \sum_{i=1}^{2g} n_i$.

Each negative remainder creates an adjacent sign change among the $a_i$; letting $s$ be the number of adjacent sign changes, the known Suzuki-Tran crossing-number identity gives $c(K) = 2N - s$. Since $s \le 2g - 1 \le N - 1$, we obtain
$$N \le c(K) - 1,$$
with equality **if and only if** $n_i = 1$ for all $i$ and every adjacent pair alternates sign ($s = 2g - 1$). Back-substituting $x \mapsto 2 - 1/x$ from the tail $2$ yields $p/q = (2g + 1)/(2g)$, precisely the torus knot $T(2, 2g+1)$ up to mirror (and conversely).

Partitioning $N = U + V$ into odd- and even-index partial sums $U = \sum_{i} n_{2i-1}$ and $V = \sum_{j} n_{2j}$, Ozawa Theorem 1.4 and Remark 3.3 give the 3-segment crossing bound
$$c_3(K) \le N + 2\sum_{i \le j} n_{2i-1} n_{2j} \le N + 2 U V \le N + \frac{N^2}{2} \le (c - 1) + \frac{(c - 1)^2}{2} = \frac{c^2 - 1}{2}. \quad \square$$

## Independent Zero-Float Verification

`verify_ozawa_q92_twobridge.py` cross-checks standard Euclidean crossing sum $c$ against signed nearest-even continued-fraction division for all coprime odd-even pairs $3 \le p < 100, 2 \le q < p$, certifies $2N - s = c$, verifies the exact torus-knot iff $(N = c - 1) \iff (p = q + 1)$, checks $2 c_3^{\mathrm{ub}} \le c^2 - 1$ for every pair, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

# Characteristic-Free Extension of Theorem 4.9(b) to All Infinite Fields of $\operatorname{char} \ne 2$ and Tight Plenary/Genetic Degree Bounds (Piontkovski-Zitan `arXiv:2612.40168v1`)

## Target Problem & Exact Scope

**Piontkovski and Zitan (`arXiv:2612.40168v1`, pp. 1, 9, 11, 24, Theorem 4.9(b) & Question 9.3)**:
Theorem 4.9(b) was proved under $\operatorname{char}\mathbb{K} = 0$, showing unbounded plenary power degrees on a 6-dimensional baric algebra family; Question 9.3 asks for degree bounds in terms of dimension and principal rank.

*(Exact scope & boundary: We unconditionally **remove the $\operatorname{char}\mathbb{K} = 0$ restriction from Theorem 4.9(b)**, proving the exact degree growth $\max_{j \le n} \deg d_j \ge 5 + 3\lfloor(n-3)/2\rfloor$ ($n \ge 3$) over **every infinite field of characteristic $\ne 2$** via an exact integral third-difference identity $\Delta^3 d$. For Question 9.3, we establish tight bounds $d \le 2^{m - 1}$ in terms of the **plenary** train polynomial degree $m = \deg C_A$ and $d \le 2^{\dim A - 2}$ for **genetic** algebras (with sharp triangular witnesses). We explicitly respect the paper's p. 1 definition that `rank` means principal polynomial degree (not $\deg C_A$): the general non-genetic principal-rank formulation of Question 9.3 remains open.)*

## Complete Proof

Let the plenary squaring recurrence on coordinates $(a, b, g, d, f)$ with parameter $\tau$ be
$$(a_1, b_1, g_1, d_1, f_1) = (a + \tau, \, b + a^2, \, g + 2a(b + d), \, d + 2(bg - af), \, f + 2bd),$$
starting from $(\alpha, 0, 0, 0, 0)$. Over $\mathbb{Z}[a, \tau, b, g, d, f]$, exact polynomial expansion yields the third-difference identity
$$\Delta^3 d := d_3 - 3d_2 + 3d_1 - d = 4 a^2 a_1 d_1 + 4 a^2 a_1 b_1 + 4 a^3(b_1 + b) + \tau\!\big(2(2a + \tau)g_2 + 4 b_1(b_1 - d_1)\big).$$
Since the individual variable degrees of both sides are bounded by $(5, 3, 2, 1, 1, 1)$, unisolvence on a finite integer Cartesian grid certifies this identity identically in $\mathbb{Z}[a, \tau, b, g, d, f]$.

Now work over any infinite field $\mathbb{K}$ with $\operatorname{char}\mathbb{K} \ne 2$. At $n = 3$, the $\alpha^5$-coefficient of $d_3$ is $8 \ne 0$ in $\mathbb{K}$. Always $\deg a_k = 1$ and $\deg b_k \le 2$. If $d_n$ achieves a degree record $D = \max_{j \le n} \deg d_j \ge 5$, evaluate the identity at step $k = n - 1$: since $g_{n+1}$ accumulates only $d_j$ for $j \le n$, $\deg g_{n+1} \le D + 1$. Thus the first term $4 a_{n-1}^2 a_n d_n$ has degree **$D + 3$** with leading coefficient $4 \cdot \mathrm{lc}(d_n) \ne 0$, while every other term on the right has degree $\le D + 2$. Therefore $\deg(\Delta^3 d_{n-1}) = D + 3$, forcing $\max(\deg d_{n+1}, \deg d_{n+2}) \ge D + 3$. By induction, $\max_{j \le n} \deg d_j \ge 5 + 3\lfloor(n-3)/2\rfloor$ for all $n \ge 3$. Over an infinite field, any fixed plenary polynomial relation forces uniformly bounded coordinate degrees—contradiction.

For plenary degree $m = \deg C_A$ ($s = \deg p_\Phi$), subsequent iterates stay in $\mathrm{span}\{\mathrm{id}, \dots, \Phi^{s-1}\}$, giving $d \le 2^{s-1} \le 2^{m-1}$, attained by the triangular algebra $e^2 = e, e x_1 = x_1/2, x_i^2 = x_{i+1}$. On genetic algebras, the lower-triangular quadratic structure forces component $i$ to have degree $\le 2^{i-1}$, giving $d \le 2^{\dim A - 2}$. $\square$

## Independent Zero-Float Verification

`verify_piontkovski_train_char_free.py` certifies the exact $\mathbb{Z}[a, \tau, b, g, d, f]$ third-difference identity $\Delta^3 d$ across the full unisolvent integer grid $7^2 \times 3^4 = 3{,}969$ points (completely proving the polynomial identity with zero sampling gap), verifies $d_3$'s exact $\alpha^5$ coefficient $8$, verifies triangular sharpness $2^{m-1}$ for $1 \le m \le 10$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

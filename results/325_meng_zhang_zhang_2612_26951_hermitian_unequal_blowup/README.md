# Exact 32-State Laurent Difference Table, Critical Characterization, and All-Phase Sufficient Bound for Unequal-Cell Hermitian Blow-Ups (`arXiv:2612.26951v1`, Section 7)

## Target Problem & Exact Scope

**Xianhao Meng, Jiaqi Zhang, and Zhiyuan Zhang**, *Sharp Four-Sided Hermitian Extremal Cases on Directed 4-Cycles and Unequal Blow-Ups*, `arXiv:2612.26951v1 [math.CO]` (submitted 16 December 2026; DOI `10.48550/arXiv.2612.26951`), **Section 7 (*Concluding remarks*, pp. 13–14)**:
In studying spectral radii of Hermitian adjacency matrices of mixed graphs under chord-reorientation operations on blown-up directed $4$-cycles with cell orders $(a, b, c, d)$ (both for the mixed graph and its complement, across unit-modulus phases $z$ with $t = z + z^{-1} \in [-1, 1]$), Section 7 (p. 14) asks which unequal cell-order tuples $(a, b, c, d)$ preserve spectral monotonicity across the reorientation family.

*(Exact scope & boundaries: We prove four unconditional exact algebraic and analytic results over all positive integer cell orders $(a, b, c, d)$ and all phases $|t| \le 1$:*
1. ***Complete 32-State Symbolic Difference Table**: Over $\mathbb{Z}[a, b, c, d, X, z, z^{-1}]$, we derive and certify all $2 \times 2 \times 2 \times 4 = 32$ unmerged characteristic-polynomial differences between output and input quotient matrices across both chord directions $\sigma$, both sides (original and shifted complement), both $\varepsilon \in \{0, 1\}$, and all four $\tau$ arc states.*
2. ***Exact Necessary and Sufficient Criterion at the Critical State ($t = 1, \varepsilon = \tau = 1$)**: For $b \ge d$, if $b \ge 2d$ then the top eigenvalue strictly decreases; if $d \le b < 2d$, non-decrease holds **if and only if***
   $$4 b^2 d^2 D^2 - 6 b^2 d h^2 D (a + c) - 2 h^2 (b - d) Q a c \le 0,$$
   *where $h = 2d - b$, $D = 8bd - b^2 - 4d^2 > 0$, $Q = -b^3 + 6b^2 d + 12 b d^2 - 8 d^3 > 0$.*
3. ***All-Phase Sufficient Bound (with Explicit Scalar Repair)**: Writing $M = \max(b, d)$, $m = \min(b, d)$, $h = 2m - M > 0$, every tuple satisfying $s = a + c \ge 12 M m^2 / h^2$ exhibits strict top-eigenvalue increase across all $32$ states and all $|t| \le 1$ (including $t = \pm 1$ and $s$-equality endpoints), using the exact lower bound $1 + t(2 - t^2) \ge -1$ (avoiding the false intermediate inequality $1 + t(2 - t^2) \ge 0$, which fails at $t = -4/5$ with value $-11/125$).*
4. ***Same-Sum Separation Witnesses**: For $(b, d) = (3, 2)$ and $a + c = 27$, the unbalanced tuple $(1, 3, 26, 2)$ strictly decreases at the critical state, whereas the balanced tuple $(13, 3, 14, 2)$ strictly increases across **all** $32$ states and **all** phases $|t| \le 1$.*
*Exact scope boundary: This does NOT constitute a complete necessary-and-sufficient classification of all cell-order tuples $(a, b, c, d)$ in the intermediate window $1/2 < b/d < 2$ when $a + c < 12 M m^2 / h^2$.)*

## Complete Proof

### 1. Exact Quotient Matrices and 32-State Laurent Difference Identities
Let the directed $4$-cycle $0 \to 1 \to 2 \to 3 \to 0$ have cell orders $(a, b, c, d)$, diagonal chord $(0, 2)$ in state $s \in \{0, 1, 2, 3\}$ (absent, forward, reverse, bidirectional), and chord $(1, 3)$ in state $k \in \{0, 1, 2, 3\}$. The equitable quotient matrix (similar to the Hermitian quotient matrix) has $(i, j)$-entry equal to cell order $n_j$ times the arc weight in $\{0, z, z^{-1}, 1\}$ for $i \ne j$, and $0$ on the diagonal (shifted by $+I$ on the complement side, giving diagonal entry $n_i$).

Setting $t := z + z^{-1}$, $\Phi := t[b(3 - t^2) - d]$, and $g := d(1 + t) + b(1 - t - t^2)$, direct 24-term Leibniz expansion of $\det(X I - Q_{\text{out}}) - \det(X I - Q_{\text{in}})$ in $\mathbb{Z}[a, b, c, d, X, z, z^{-1}]$ yields, for direction $\sigma = (2 \to 0)$ (and with $b, d$ swapped for $\sigma = (0 \to 2)$), after factoring out $ac$:
- Original, $\varepsilon = 0$: $-[X^2 - \Phi X + bd \cdot (0,\; 2t - 1,\; t^2 - 1)]$ for $\tau \in \{0, 3, \{1,2\}\}$;
- Original, $\varepsilon = 1$: $(2 - t)[bd \cdot (0,\; 2,\; t) - X g]$;
- Complement, $\varepsilon = 0$: $(2 - t)[bd \cdot (4 - t^2,\; 2 - t^2,\; 2 + t - t^2) - X g]$;
- Complement, $\varepsilon = 1$: $-[X^2 - (b + d + \Phi) X + bd \cdot (t(4 - t^2),\; 1 + t(2 - t^2),\; t(2 + t - t^2))]$.

All $32$ unmerged identities hold identically in $\mathbb{Z}[a, b, c, d, X, z, z^{-1}]$. Deleting cell $0$ leaves a common principal $3 \times 3$ submatrix, so Cauchy interlacing gives $\lambda_2(\text{out}) \le \lambda_1(\text{in})$. Thus at the largest input root $\lambda_1(\text{in})$, a strictly positive difference polynomial forces strict top-eigenvalue decrease, while a strictly negative difference polynomial forces strict top-eigenvalue increase.

### 2. Exact Critical-State Characterization ($t = 1, \varepsilon = \tau = 1$)
Without loss of generality assume $b \ge d$. At $t = 1, \varepsilon = \tau = 1$, the difference simplifies to $ac[2bd - (2d - b) X]$.
- If $b \ge 2d$, then $2d - b \le 0$ and $X = \lambda_1(\text{in}) > 0$ gives $2bd - (2d - b)X > 0$, forcing strict decrease for all $a, c > 0$.
- If $d \le b < 2d$, set $h = 2d - b > 0$, $\lambda^* = 2bd / h$, $D = 8bd - b^2 - 4d^2 > 0$, and $Q = -b^3 + 6b^2 d + 12 b d^2 - 8 d^3 > 0$. Substituting $X = \lambda^*$ into the input characteristic polynomial $p(X)$ modulo $z^2 - z + 1 = 0$ yields the exact identity
  $$h^4 D \, p(\lambda^*) = bd \bigl[4 b^2 d^2 D^2 - 6 b^2 d h^2 D (a + c) - 2 h^2 (b - d) Q a c\bigr].$$
  The leading principal minors of $\lambda^* I - B_{\text{in}}$ have positive first two minors; the third minor has the sign of $2dD - 3h^2 c$. If the third minor is non-positive, $a > 0$ makes the bracket strictly negative (so $\lambda_1(\text{in}) > \lambda^*$); otherwise Sylvester's criterion certifies $\lambda_1(\text{in}) \ge \lambda^*$ if and only if $p(\lambda^*) \le 0$, i.e., if and only if the bracket is $\le 0$.

### 3. All-Phase Sufficient Bound and Same-Sum Separation
Let $M = \max(b, d)$, $m = \min(b, d)$, $h = 2m - M > 0$, and $s = a + c \ge 12 M m^2 / h^2$. For every $|t| \le 1$ and both directions:
- $g(t)$ is concave in $t$, so $g(t) \ge \min(g(-1), g(1)) = h > 0$;
- $\Phi(t) \le 0$ for $t \le 0$, and $\Phi(t) < 2M$ for $t \in [0, 1]$ (since $t(3 - t^2) \le 2$).
- **Original side**: From the $2 \times 2$ principal block, $\lambda \ge \sqrt{M \max(a, c)} \ge \sqrt{6} M m / h$.
  - For $\varepsilon = 1$: $\lambda g \ge \sqrt{6} M m > 2bd$ and $2 - t > 0$, so difference $< 0$.
  - For $\varepsilon = 0$: if $t \le 0$, constant coefficients $\ge -3bd$ and $\lambda^2 \ge 6M^2$, giving $\lambda^2 - \Phi \lambda + c_0 \ge 6M^2 - 3M^2 > 0$; if $t \ge 0$, $\lambda(\lambda - 2M) - bd \ge (5 - 2\sqrt{6}) M^2 > 0$, so difference $< 0$.
- **Complement side**: The shifted top root satisfies $\mu \ge s$ (row-sum/principal $2 \times 2$ bound) and $\mu > \max(a, c) \ge 6M$.
  - For $\varepsilon = 0$: $\mu g \ge s h \ge 12 M m^2 / h \ge 12 bd > 4bd$, so difference $< 0$.
  - For $\varepsilon = 1$: $b + d + \Phi < 4M$, and across all three $\tau$ states on $|t| \le 1$ the constant coefficient satisfies $t(4 - t^2) \ge -3$, $1 + t(2 - t^2) \ge -1$ (using $|t| \le 1$ and $2 - t^2 \le 2$, repairing the false claim $\ge 0$ refuted by $t = -4/5 \mapsto -11/125$), and $t(2 + t - t^2) \ge -2$, so uniformly $\ge -3bd$. Hence $\mu(\mu - 4M) - 3M^2 > 6M(2M) - 3M^2 = 9M^2 > 0$, giving difference $< 0$.

**Balanced vs. unbalanced same-sum witnesses ($b = 3, d = 2, a + c = 27$)**:
- For $(1, 3, 26, 2)$ at the critical state: $p(X) = X^4 - 167 X^2 + 292 X$, $q(X) = X^4 - 167 X^2 + 266 X + 312$, $p(12) = 192 > 0$; exact rational shifted-polynomial bracketing isolates $\lambda_1(\text{in}) \in [3129768, 3129769] / 262144$ strictly above $\lambda_1(\text{out}) \in [3129634, 3129635] / 262144$ (strict decrease).
- For $(13, 3, 14, 2)$: at the critical state $p(X) = X^4 - 323 X^2 + 1072 X$ has exact top root $16$, while $q(X) = X^4 - 323 X^2 + 890 X + 2184$ has top root in $[4221321, 4221322] / 262144 > 16$ (strict increase). Moreover, across ALL $|t| \le 1$ and both directions: $g \ge 1$, $\Phi \le 5$ (for $0 \le t \le 1/2$, $\Phi \le 7t \le 7/2$; for $1/2 \le t \le 1$, $3(3t - t^3) - 2t \le 5$; swapped direction is smaller). On original side, $\varepsilon = 0$ has $\lambda \ge \sqrt{42} > 6$ so $\lambda(\lambda - 5) > 6 = bd$ ($t \ge 0$) and $\lambda^2 > 18$ ($t \le 0$); $\varepsilon = 1$ has $\lambda \ge \sqrt{182} > 12 = 2bd$. On complement side, $\varepsilon = 0$ has $\mu \ge 27 > 4bd$; $\varepsilon = 1$ has $\mu \ge 14, b + d + \Phi \le 10, \mu(\mu - 10) \ge 56 > 18 = 3bd$. Thus $(13, 3, 14, 2)$ strictly increases across ALL $32$ states and ALL $|t| \le 1$. $\square$

## Independent Zero-Float Verification

`verify_meng_zhang_zhang_2612_26951_hermitian.py` certifies with exact integer Laurent polynomials and exact integer rational arithmetic (zero floats): all 32 unmerged symbolic difference identities in $\mathbb{Z}[a, b, c, d, X, z, z^{-1}]$, exact homogeneous symbolic verification of the critical identity $h^4 D p(\lambda^*) = bd[\dots]$, exact rational shifted-root brackets separating $(1, 3, 26, 2)$ (strict decrease) and $(13, 3, 14, 2)$ (strict increase), exact verification of the repaired scalar counterexample $1 + t(2 - t^2) = -11/125$ at $t = -4/5$, plus kills 6 source-level physical mutations in `-B -S` and `-B -S -O` modes.

## Attribution Note & References

- **Clarification on the scalar lower-bound repair**: The false intermediate inequality $1 + t(2 - t^2) \ge 0$ (refuted at $t = -4/5$ with value $-11/125$ and replaced by the sharp bound $1 + t(2 - t^2) \ge -1$ on $[-1, 1]$) arose solely in an internal working draft of our own complement-side ($\varepsilon = 1$) proof and **does not appear anywhere in Meng, Zhang, and Zhang (`arXiv:2612.26951v1`)**.
- **References**:
  1. Xianhao Meng, Jiaqi Zhang, and Zhiyuan Zhang, *Sharp Four-Sided Hermitian Extremal Cases on Directed 4-Cycles and Unequal Blow-Ups*, `arXiv:2612.26951v1 [math.CO]` (2026), 19 pp., DOI `10.48550/arXiv.2612.26951` (note: the source paper includes an author generative-AI disclosure on p. 19 regarding GPT-6 verification/editing assistance).

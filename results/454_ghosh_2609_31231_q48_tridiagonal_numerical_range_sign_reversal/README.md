# Sign Reversal and Exact Classification for the Degree-19 Criterion of a 5x5 Tridiagonal Numerical Range (Ghosh-Birbonshi-Ojha-Paul arXiv:2609.31231v1, Question 4.8)

- **Target problem**: Arobinda Ghosh, Riddhick Birbonshi, Sarita Ojha, and Kallol Paul, *On the shape of the numerical range of some tridiagonal matrices*, `arXiv:2609.31231v1` (2026), Section 4, pp. 9--15, especially (4.3)--(4.6), (4.8)--(4.10), and **Question 4.8** (p. 15): for $a > 0$, $s > 0$, and a real root $r$ of the printed degree-19 polynomial $v(t) = 0$ in (4.8), are $R_2(r)$ and $T_2(r)$ always non-negative?
- **Status & honest scope (domain distinction)**:
  - In [1, Section 4], the defining passage preceding (4.3)--(4.6) first imposes $\gamma_2(r) = 0$ before defining $R_2, T_2$ (and the primed expressions $R_2', T_2'$ when $\beta_5 = 0$), whereas [1, Question 4.8] states only the printed polynomial equation $v(r) = 0$ from (4.8). Because the printed (4.10) contains a single-column misprint at degree 18,
    $$\gamma_2(r) - 32 a^2 r^2 v(r) = 32 a^2 s^2 (s^2 - 1) r^{20},$$
    the printed locus $\{v(r) = 0\}$ and the true discriminant locus $\{\gamma_2(r) = 0\}$ do not agree unless $s = 1$ (since $v(0) = 2a^4 > 0$ excludes $r = 0$ from $\{v = 0\}$).
  - Write $E_{+1}, E_{-1}$ on $\{h > 0\}$ for the natural real extensions of the right-hand sides of (4.3)--(4.4) (which coincide with $R_2, T_2$ on the original domain $\{\gamma_2 = 0, h > 0\}$). We resolve Question 4.8 cleanly under all three readings:
    1. **Literal Question 4.8 evaluated via the natural real extensions $E_\pm$ on $\{v = 0, h > 0\}$: Negative** (Theorem 1 gives a real root of $v(r) = 0$ with $h > 0$ and $\max(E_{+1}, E_{-1}) < -20/73$; Theorem 2 gives a complete polynomial sign classification on $\{v = 0, h > 0\}$, showing in particular strict positivity whenever $s > 1$).
    2. **Intersection of the original defining domain $\{\gamma_2 = 0\}$ with $\{v = 0\}$**: This intersection occurs if and only if $s = 1$. At the Theorem 1 counterexample ($s = 1/9$), $\gamma_2 < 0$, so the original symbols $R_2, T_2$ are undefined there rather than negative; on the intersection ($s = 1, h > 0$), both quantities are nonnegative by Theorem 3.
    3. **Corrected discriminant locus $\{\gamma_2 = 0\}$: Positive** (Theorem 3 proves nonnegativity of both signed endpoints $E_\pm$ whenever $\gamma_2 = 0$ and $h > 0$, alongside the attributed $h = 0$ primed branch from [1]).
  - **Caveats**: This entry resolves Question 4.8 and the eliminant error in (4.10); it does not claim a full ellipse-shape classification for all five-dimensional tridiagonal matrices in [1].

**Abstract.** On the literal zero set of the degree-19 polynomial $v(r)$ printed in [1, (4.8)], the natural real extensions $E_{+1}, E_{-1}$ of the right-hand sides of [1, (4.3)--(4.4)] can both be strictly negative at the same point even though their defining radicals are real and nonzero. The counterexample has integer subdiagonal $(-3, 1, -27, 9)$; its unique positive parameter $y = a^2$ is determined by $22y^2 + 7844y - 524097 = 0$ and is irrational since $10375^2 = 107{,}640{,}625 < 7844^2 + 4\cdot 22\cdot 524097 = 107{,}648{,}872 < 107{,}661{,}376 = 10376^2$, whence $a = \sqrt{y} \notin \mathbb{Q}$. The failure arises from a single misprinted coefficient in the eliminant [1, (4.10)], creating a domain conflict between the defining assumption $\gamma_2 = 0$ before (4.3) and the literal hypothesis $v = 0$ in Question 4.8. We provide an exact polynomial sign classification for $E_\pm$ on the printed locus $\{v = 0, h > 0\}$ and prove nonnegativity on the corrected discriminant locus $\{\gamma_2 = 0\}$.

## 1. Two Endpoints of a Quadratic Discriminant

Let $a, s > 0$ and $r \in \mathbb{R}$. Consider the real tridiagonal matrix $M$ of order five with diagonal zero, superdiagonal $(a, a, a, a)$, and subdiagonal $z = (r, sr^2, r^3, sr^4)$, in that order. The numerical range of $M$ is $\{u^* M u : u \in \mathbb{C}^5, \|u\|_2 = 1\}$. Here we study the explicit algebraic scalars associated with two support directions of this set.

For $-1 \le x \le 1$, set
$$U_j(x) = a^2 + z_j^2 + 2a z_j x \quad (1 \le j \le 4), \qquad P = \sum_{j=1}^4 U_j, \qquad Q = U_1 U_3 + U_1 U_4 + U_2 U_4, \qquad D = P^2 - 4Q.$$
Define $b_1, \dots, b_5$ by coefficient comparison:
$$P(x) = b_1 + b_2 x, \qquad D(x) = b_3 + b_4 x + b_5 (2x^2 - 1).$$
These coincide identically with the five polynomials $\beta_1(r), \dots, \beta_5(r)$ in [1, Section 4, p. 10]. Putting $x = \cos(2\theta)$, the squared moduli of the four upper off-diagonal entries of $2 H_\theta = e^{i\theta} M + e^{-i\theta} M^*$ are $U_1, U_2, U_3, U_4$. Expanding the leading principal determinants successively along the last row gives $d_0 = 1$, $d_1 = \lambda$, $d_{j+1} = \lambda d_j - U_j d_{j-1}$, and hence
$$\det(\lambda I - 2 H_\theta) = d_5(\lambda) = \lambda(\lambda^4 - P\lambda^2 + Q).$$

Write $h = b_5 = \beta_5$ and $d = b_4 = \beta_4$. Whenever $h > 0$, define the natural real extensions of the right-hand sides of [1, (4.3)--(4.4)] by
$$E_e = P(e) + \frac{d + 4eh}{2\sqrt{2h}} \qquad (e \in \{+1, -1\}).$$
In [1, Section 4], the passage immediately preceding (4.3)--(4.6) assumes $\gamma_2(r) = 0$ and defines $R_2 = E_{+1}$, $T_2 = E_{-1}$ on $\{\gamma_2 = 0, h > 0\}$ (and the primed expressions $R_2' = P(+1) + \sqrt{b_3}$, $T_2' = P(-1) + \sqrt{b_3}$ when $\gamma_2 = 0, h = 0$). By contrast, [1, Question 4.8] states only the printed equation $v(r) = 0$ from [1, (4.8)]. Writing $y = a^2$ and $v(r) = \sum_{j=0}^{19} c_j r^j$, the exact printed coefficients of (4.8) (and of the bracketed factor in (4.10)) are:

| $j$ | $c_j$ | $j$ | $c_j$ |
|---:|:---|---:|:---|
| 19 | $2s^5$ | 9 | $8ys^3 - 2s - 4ys + 2s^3$ |
| 18 | $s^2 - 3s^4$ | 8 | $-2ys^4 - 2y - 2s^2$ |
| 17 | $2s^3 - 2s^5$ | 7 | $8ys + 2s - 4ys^3$ |
| 16 | $2s^4 - 2s^2$ | 6 | $2y^2 s^2 - 4ys^2 + 4y$ |
| 15 | $4s^3 - 2s^5$ | 5 | $2ys^3 + 4y^2 s$ |
| 14 | $0$ | 4 | $-2y - 4y^2 s^2$ |
| 13 | $-2ys^3 - 8s^3 + 2s^5 + 2s$ | 3 | $-2ys - 4y^2 s$ |
| 12 | $-2ys^4$ | 2 | $-4y^2$ |
| 11 | $2ys + 4s^3 - 2s$ | 1 | $4y^2 s$ |
| 10 | $2s^2 + 4ys^4 - 4ys^2 - 2s^4$ | 0 | $2y^2$ |

## 2. A Simultaneous Counterexample on the Printed Locus

**Theorem 1.** *Let $r = -3$, $s = 1/9$, and $a = \sqrt{y}$, where $y$ is the unique positive root of $22y^2 + 7844y - 524097 = 0$ (which is irrational, so $a \notin \mathbb{Q}$). Then $v(r) = 0$, $h > 0$, and the natural real extensions $E_{+1}, E_{-1}$ of the right-hand sides of [1, (4.3)--(4.4)] satisfy*
$$\max(E_{+1}, E_{-1}) < -\frac{20}{73}.$$
*In particular, Question 4.8 read literally with $E_\pm$ evaluated on $\{v = 0, h > 0\}$ has a negative answer; under the original defining assumption $\gamma_2 = 0$ prior to (4.3), one has $\gamma_2 < 0$ at this point, so the original symbols $R_2, T_2$ are undefined rather than negative.*

**Proof.** Let $f(y) = 22y^2 + 7844y - 524097$. Then $f'(y) = 44y + 7844 > 0$ for all $y > 0$, while $f(57) = -5511 < 0$ and $f(58) = 4863 > 0$. Thus $f$ has a unique positive root $y \in (57, 58)$, defining $a = \sqrt{y} > 0$ without approximation. Its discriminant is $7844^2 + 4 \cdot 22 \cdot 524097 = 107{,}648{,}872$, which lies strictly between $10375^2 = 107{,}640{,}625$ and $10376^2 = 107{,}661{,}376$, proving $y \notin \mathbb{Q}$ and hence $a \notin \mathbb{Q}$. Substituting $r = -3, s = 1/9$ directly into the coefficient table of $v$ yields $3v(-3) = -16 f(y)$, so $v(-3) = 0$.

Here $z = (-3, 1, -27, 9)$, so the four quadratic factors are $U_1 = y + 9 - 6ax$, $U_2 = y + 1 + 2ax$, $U_3 = y + 729 - 54ax$, and $U_4 = y + 81 + 18ax$. Forming $P = \sum U_j$ and $D = P^2 - 4Q$ directly gives
$$(b_1, b_2, b_3, d, h) = \bigl(4y + 820,\ -40a,\ 4(y^2 + 804y + 160729),\ -16a(13y + 2849),\ 296y\bigr).$$
Since $y > 0$ and $a > 0$, we have $h = 296y > 0$ and $\sqrt{2h} = 4a\sqrt{37} > 0$. Therefore
$$E_e = 4y + 820 - \frac{2(13y + 2849)}{\sqrt{37}} + e(4\sqrt{37} - 40)a \qquad (e = \pm 1).$$
Since $36 < 37$ and $37 \cdot 12^2 = 5328 < 5329 = 73^2$, we have $6 < \sqrt{37} < 73/12 < 10$. Also $57 < y < 58 < 8^2$, so $a < 8$ and $|4\sqrt{37} - 40|a = (40 - 4\sqrt{37})a < 16 \cdot 8 = 128$, while the subtracted positive term exceeds $2(13 \cdot 57 + 2849) \cdot 12 / 73$. Combining these inequalities yields
$$\max(E_{+1}, E_{-1}) < 4 \cdot 58 + 820 + 128 - \frac{24(13 \cdot 57 + 2849)}{73} = -\frac{20}{73}.$$
Since $s = 1/9 < 1$, identity (1) below shows $\gamma_2 = 32 a^2 s^2 (s^2 - 1) r^{20} < 0$ at this root. This proof makes no assumption that $E_\pm$ represent actual squared semiaxes of the numerical range. $\square$

**Domain exit remark.** The printed zero set $\{v = 0\}$ can even exit the real domain $\{h > 0\}$ of (4.3)--(4.4). With $r = -3$ and $s = 2/9$, direct substitution gives $3v(-3) = -14(37y^2 + 11996y - 1542942)$ and $h = -304y$. The bracketed quadratic is strictly increasing on $(0, \infty)$ with values $-11986$ at $y = 98$ and $7299$ at $y = 99$; its unique positive root satisfies $v(-3) = 0$ and $h < 0$, so the radicals $\sqrt{2h}$ are not real there.

## 3. The Missing Coefficient and Exact Sign Classification on the Printed Locus

Set $\gamma = 8h(b_3 - h) - d^2$ (matching $\gamma_2(r)$ in [1, (4.1)]). The following polynomial identities pinpoint the source of the discrepancy:
$$\begin{aligned}
D &= (U_1 + U_2 - U_3 - U_4)^2 + 4 U_2 U_3, \\
\gamma &= 32 a^2 r^2 \bigl\{ v(r) + s^2 (s^2 - 1) r^{18} \bigr\}.
\end{aligned} \tag{1}$$

**Proof of (1).** The first identity follows immediately by expanding $P^2 - 4Q = (U_1 + U_2 + U_3 + U_4)^2 - 4(U_1 U_3 + U_1 U_4 + U_2 U_4)$. For the second, write $U_j(x) = A_j + B_j x$ with $A_j = a^2 + z_j^2$, $B_j = 2a z_j$, and set $F = A_1 + A_2 - A_3 - A_4$, $G = B_1 + B_2 - B_3 - B_4$. The constant, linear, and quadratic coefficients of $D(x) = C + dx + Hx^2$ are
$$C = b_3 - h = F^2 + 4 A_2 A_3, \qquad d = 2FG + 4(A_2 B_3 + B_2 A_3), \qquad H = 2h = G^2 + 4 B_2 B_3.$$
Hence $\gamma = 4HC - d^2$. Canceling $F^2 G^2$ yields
$$\gamma = 16 \bigl\{ (F B_2 - G A_2)(F B_3 - G A_3) - (A_2 B_3 - B_2 A_3)^2 \bigr\}. \tag{2}$$
Using $A_i B_j - B_i A_j = 2a(z_j - z_i)(a^2 - z_i z_j)$ and substituting $z = (r, sr^2, r^3, sr^4)$ yields every coefficient in the table of $v(r)$ for $\gamma/(32 a^2 r^2)$ except at degree $j = 18$ (i.e., $r^{20}$ in $\gamma$), where the true coefficient is $-2s^4$ rather than the printed $s^2 - 3s^4$. Thus $\gamma - 32a^2 r^2 v(r) = 32a^2 s^2(s^2 - 1)r^{20}$ for all $r \ne 0$, and at $r = 0$ both sides vanish. As a one-point check against [1, (4.10)], at $(a, s, r) = (1, 2, 1)$ one has $\gamma - 32a^2 r^2 v = 384 \ne 0$. $\square$

Since $v(0) = 2a^4 > 0$ for $a > 0$, no root of $v(r) = 0$ has $r = 0$. Consequently, a point $(a, s, r)$ with $a, s > 0$ satisfies both $v(r) = 0$ and $\gamma(r) = 0$ **if and only if $s = 1$**.

**Theorem 2 (exact sign test on the printed locus).** *For every real root $r$ of the printed equation $v(r) = 0$ with $a, s > 0$ and $h > 0$, set $K_e = d + 4eh$ and*
$$J_e = h Q(e) - a^2 r^{20} s^2 (1 - s^2) \qquad (e \in \{+1, -1\}).$$
*Then for the natural real extension $E_e$:*
1. $E_e < 0$ *if and only if* $K_e < 0$ *and* $J_e < 0$;
2. $E_e = 0$ *if and only if* $K_e \le 0$ *and* $J_e = 0$;
3. $E_e > 0$ *in all remaining cases.*

*In particular, whenever $s > 1$, every real root of $v(r) = 0$ automatically satisfies $h > 0$ and $E_{+1} > 0$, $E_{-1} > 0$.*

**Proof.** At $e = \pm 1$, $U_j(e) = (a + e z_j)^2 \ge 0$, so $P(e) \ge 0$ and $Q(e) \ge 0$. Set $N = 2\sqrt{2h}\, P(e) \ge 0$; then $2\sqrt{2h}\, E_e = N + K_e$. Since $D(e) = P(e)^2 - 4Q(e) = b_3 + h + ed$, direct expansion gives
$$N^2 - K_e^2 = 8h P(e)^2 - (d + 4eh)^2 = 32h Q(e) + \gamma = 32 J_e + 32a^2 r^2 v(r).$$
On $\{v(r) = 0\}$, we have $N^2 - K_e^2 = 32 J_e$. If $K_e < 0$, then $N - K_e > 0$, so $N + K_e$ has the same sign as $J_e$. If $K_e = 0$, then $N + K_e = N \ge 0$, vanishing iff $N = 0$, which is equivalent to $J_e = 0$. If $K_e > 0$, then $N + K_e > 0$ unconditionally (even when $J_e = 0$). This proves (1)--(3). Finally, if $s > 1$ and $v(r) = 0$, then $r \ne 0$ (as $v(0) = 2a^4 > 0$), so $\gamma = 32a^2 s^2(s^2 - 1)r^{20} > 0$ by (1). By the first identity of (1), $C = D(0) \ge 4 U_2(0) U_3(0) > 0$, whence $8hC = \gamma + d^2 > 0$ forces $h > 0$. Then $J_e = h Q(e) + a^2 r^{20} s^2(s^2 - 1) > 0$, giving $E_e > 0$ for both $e = \pm 1$. $\square$

## 4. Nonnegativity on the Corrected Discriminant Locus

**Theorem 3.** *Assume $a, s > 0$, $r \in \mathbb{R}$, and $\gamma = 0$. Then:*
1. *$h \ge 0$ (attributed to [1, Lemma 4.2]).*
2. *Whenever $h > 0$, both signed endpoints $R_2 = E_{+1}$ and $T_2 = E_{-1}$ are nonnegative.*
3. *Whenever $h = 0$, one has $d = 0$ and $b_3 > 0$ ([1, Remark 4.3]), and the primed expressions $R_2' = P(+1) + \sqrt{b_3}$ and $T_2' = P(-1) + \sqrt{b_3}$ are strictly positive (nonnegativity is [1, Lemma 4.4], with strict positivity immediate from its proof).*

**Proof.** On $\{\gamma = 0\}$, $8h D(0) = d^2$ with $D(0) \ge 4 U_2(0) U_3(0) > 0$, confirming $h \ge 0$. For the non-degenerate branch $h > 0$, define the real affine function $L(x) = (d + 4hx)/(2\sqrt{2h})$. Expanding $D(x) - L(x)^2$ gives $\gamma/(8h) = 0$, so $D(x) = L(x)^2$ identically. Evaluating at $e = \pm 1$, we have $P(e) \ge 0$ and $P(e)^2 - L(e)^2 = 4Q(e) \ge 0$, whence $|L(e)| \le P(e)$ regardless of the sign of $L(e)$. Therefore $E_e = P(e) + L(e) \ge 0$. When $h = 0$, $\gamma = 0$ forces $d = 0$ and $b_3 = D(0) > 0$, so $P(e) + \sqrt{b_3} \ge \sqrt{b_3} > 0$. $\square$

**Boundary and sharpness remarks.**
- **Intersection $s = 1$**: Theorem 3 applies to all real roots of the printed $v(r) = 0$ when $s = 1$ (where $\{\gamma = 0, r \ne 0\}$ and $\{v = 0\}$ agree; compare [1, Remark 4.7] for $a = s = 1$, which cites Chien--Nakazato [2]). Strict positivity cannot replace nonnegativity: at $a = s = r = 1$ (a Hermitian matrix), $b = (8, 8, 24, 32, 8)$, $\sqrt{2h} = 4$, and $E_{+1} = 24$, $E_{-1} = 0$.
- **Origin $r = 0$**: The line $r = 0$ lies on $\{\gamma = 0, h = 0\}$ (with $b = (4y, 0, 4y^2, 0, 0)$ and $R_2' = T_2' = 6a^2$, as noted in the proof of [1, Lemma 4.5]) but never on $\{v = 0\}$ since $v(0) = 2a^4 > 0$. When fixing the degree-19 polynomial inside the braces of (4.10), one should distinguish its zero set from the full locus $\{\gamma = 0\}$ containing $r = 0$.
- **Singular and principal-root scope**: Away from $\{\gamma = 0\}$, the unprimed formulas have a zero denominator at $h = 0$ and are non-real for $h < 0$; the primed formulas apply only on $\{\gamma = 0, h = 0\}$. Moreover, in [1, (4.9)], the largest eigenvalue uses the principal square root $\sqrt{D} = |L|$, not the signed $L$; Theorem 3 certifies nonnegativity of the two signed endpoint expressions themselves without assuming that $P + L$ selects the larger eigenvalue at every angle $\theta$, and Theorem 1 does not imply that a true squared semiaxis of a numerical range is negative.

## Independent Exact Verification

Two independent zero-floating-point Python 3.9+ standard-library verifiers (no shared code) are archived in this directory:

```sh
python -B -S verify_ghosh_2609_31231_q48.py
python -B -S -O verify_ghosh_2609_31231_q48.py
python -B -S verify_ghosh_2609_31231_q48_referee.py
python -B -S -O verify_ghosh_2609_31231_q48_referee.py
```

1. `verify_ghosh_2609_31231_q48.py`: verifies the polynomial identities on `1,225` $(a,s,r)$ nodes and `3,675` pencil evaluations, both algebraic witnesses ($s = 1/9$ with strict upper bound $-20/73$ and $s = 2/9$ with $h < 0$), exact boundary controls ($a = s = r = 1$ and $r = 0$), the $(1, 2, 1)$ misprint check ($384$), and rejects `28/28` physical source-code mutations identically in `-B -S` and `-B -S -O` modes.
2. `verify_ghosh_2609_31231_q48_referee.py` (independent zero-shared-code referee verifier): independently reconstructs $\det(\lambda I - 2H_\theta)$ via both 5x5 Leibniz expansion and continuant recursion over the exact 5-variable integer polynomial ring $\mathbb{Z}[a, s, r, x]$, checks all five $\beta_i$ and all 20 printed coefficients of $v(r)$, verifies $\gamma - 32a^2 r^2 v = 32a^2 s^2(s^2 - 1)r^{20}$, verifies all sign-test cells, both algebraic witnesses, and singular/Hermitian boundaries, and rejects `43/43` physical source-code mutations identically in `-B -S` and `-B -S -O` modes.

## References

1. Arobinda Ghosh, Riddhick Birbonshi, Sarita Ojha, and Kallol Paul, *On the shape of the numerical range of some tridiagonal matrices*, `arXiv:2609.31231v1` (2026), Section 4, pp. 9--15, especially Lemma 4.2, Remark 4.3, Lemma 4.4, Lemma 4.5, Remark 4.7, (4.3)--(4.10), and Question 4.8. DOI: [10.48550/arXiv.2609.31231](https://doi.org/10.48550/arXiv.2609.31231).
2. Mao-Ting Chien and Hiroshi Nakazato, *The numerical range of a tridiagonal operator*, J. Math. Anal. Appl. **373** (2011), no. 1, 297--304. DOI: [10.1016/j.jmaa.2010.07.025](https://doi.org/10.1016/j.jmaa.2010.07.025).

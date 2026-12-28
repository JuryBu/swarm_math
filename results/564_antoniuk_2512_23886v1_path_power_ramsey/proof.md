# Mixed Runs in Vertex Colourings of Powers of Paths

## Abstract

We refute the deterministic path-power monochromatic edge conjecture of Antoniuk, Dudek, and Ruciński (Conjecture 6.2 of `arXiv:2512.23886v1`; Conjecture 22 of *Electron. J. Combin.* **33**(4), P4.26 (2026)) already for three colours and radius $m = 3$: repeating the $9$-letter periodic word `011200122` yields exactly one monochromatic edge per three vertices in **every** colour class, instead of the conjectured one edge per two vertices, defeating any additive constant $c(m)$. For all $k \ge 2$ and $m \ge k + 1$, we determine the exact asymptotic extremal constant $\gamma_{k,m}$ by applying piecewise-linear Jensen convexity separately to monochromatic run lengths and inter-run gaps, finding that the optimal average run length lies on the $1/k$-grid rather than on the integers and is achieved simultaneously in every colour by combining a length cycle of period $k$ with a colour cycle of coprime period $k + 1$. This gives the sharp asymptotic minimum for **both** the maximum density among all nonempty colour classes and the density of a largest-by-cardinality colour class (which can differ on a single finite word), as well as the sharp total monochromatic edge count $\gamma_{k,m} L + O_{k,m}(1)$. Using the Pell family $m(m+1) = 5a(a+1)$, we show that strict failure persists for arbitrarily large radii $m$ at fixed $k = 2$. Finally, we distinguish the deterministic conjecture from the companion random-augmentation over-threshold conjecture (Conjecture 6.1 / 21), improving the general upper bound to $1/\gamma_{k,m}$ and proving exact equality along a new infinite family $m(m+1) = 5a^2 + 1$ with nonintegral real minimizers.

---

## 1. The Counterexample

Let $P_L^m$ be the $m$-th power of the $L$-vertex path: its vertex set is $\{1, \ldots, L\}$, with an edge between distinct positions $a, b$ whenever $|a - b| \le m$. In a $(k + 1)$-colouring of $V(P_L^m)$ into colour classes $V_0, \ldots, V_k$, write $v_j = |V_j|$ and $e_j = |E(P_L^m[V_j])|$. Following Antoniuk, Dudek, and Ruciński [1], define
$$
f(x) = \frac{\binom{x}{2} + \binom{m - k x + 1}{2}}{x}, \qquad
\ell_{k,m} = \min \operatorname*{argmin}_{1 \le i \le m,\ i \in \mathbb{Z}} f(i), \qquad
\binom{u}{2} := \frac{u(u - 1)}{2},
$$
where $\binom{u}{2}$ is the untruncated quadratic polynomial (without taking positive parts). Conjecture 6.2 of `arXiv:2512.23886v1` (Conjecture 22 in the published journal version [1, p. 27]; distinct from Problem 6.2 of their earlier paper [3]) asks whether for every $k \ge 2$ and $m \ge k + 1$ there exists a constant $c(m) > 0$ such that every $(k+1)$-partition of $P_L^m$ has some colour class $j$ satisfying $e_j \ge f(\ell_{k,m}) v_j - c(m)$.

Take $k = 2$ and $m = 3$. The polynomial values at $i = 1, 2, 3$ are $f(1) = 1$, $f(2) = 1/2$, and $f(3) = 2$ (using $\binom{-2}{2} = 3$), so $\ell_{2,3} = 2$ and $f(\ell_{2,3}) = 1/2$. Consider the $9$-letter periodic word
$$
\mathbf{w} = \texttt{011200122},
$$
consisting of six runs of alternating lengths $1, 2, 1, 2, 1, 2$ coloured cyclically $0, 1, 2, 0, 1, 2$. Between any two successive runs of the same colour there are exactly $3$ intervening vertices of the other two colours, including across the period seam; hence no monochromatic edge bridges distinct runs. Over $N$ complete periods ($L = 9N$), **every** colour class $j \in \{0, 1, 2\}$ has exactly $v_j = 3N$ vertices and $e_j = N$ induced edges, giving
$$
e_j - f(\ell_{2,3}) v_j = N - \frac{3}{2} N = -\frac{N}{2} \qquad (j = 0, 1, 2).
$$
Since $-N/2 \to -\infty$ simultaneously in all three colour classes, Conjecture 22 fails for every constant $c(3)$. Moreover, $1/3$ is asymptotically sharp already by an elementary double count: each of the $L - 3$ consecutive $4$-tuples forms a $K_4$ and hence contains at least one monochromatic edge, while every edge of length $d \in \{1, 2, 3\}$ lies in at most $4 - d \le 3$ such windows, forcing $\sum_j e_j \ge (L - 3)/3$.

---

## 2. The Exact Extremal Constant

Fix integers $k \ge 2$ and $m \ge k + 1$. Let $D : [0, \infty) \to [0, \infty)$ be the piecewise-linear interpolation of $i \mapsto \binom{i}{2}$ at the nonnegative integers. Let $B : [0, \infty) \to [0, \infty)$ be the piecewise-linear interpolation of $i \mapsto \binom{m - i + 1}{2}$ at $i = 0, 1, \ldots, m$, and set $B(y) = 0$ for all $y \ge m$. Both $D$ and $B$ are convex, and $B$ is nonincreasing. For integers $k \le t \le m$, writing $t = k a + b$ with $0 \le b < k$, define
$$
G(t) := \frac{k D(t/k) + k \binom{m - t + 1}{2}}{t} = \frac{k \binom{a}{2} + b a + k \binom{m - t + 1}{2}}{t}, \qquad
\gamma_{k,m} := \min_{k \le t \le m} G(t).
$$

Note that on a single finite word, the **maximum density across all nonempty colour classes**, $\max_{j : v_j > 0} e_j / v_j$, and the **density of a largest-by-cardinality colour class**, $\max_{j : v_j \ge L/(k+1)} e_j / v_j$, can differ (for instance, at $m = 3$ in `ABBBAACCA`, the largest class `A` has density $2/4$ whereas `B` has density $3/3$). Theorem 1 proves that both statistics have the exact same asymptotic extremal limit $\gamma_{k,m}$.

**Theorem 1.** Let $k \ge 2$ and $m \ge k + 1$.
1. *(Single-class lower bound)* Every vertex subset $A \subseteq V(P_L^m)$ of size $|A| \ge L / (k + 1)$ spans at least $\gamma_{k,m} |A| - m(m + 1)$ edges in $P_L^m$.
2. *(Simultaneous balanced attainment)* There exists a periodic $(k + 1)$-colouring of period $(k + 1) t$ (where $t$ minimizes $G$) in which every colour class has exact per-period density $\gamma_{k,m}$ in the doubly infinite word (and $\gamma_{k,m} v_j + O_{k,m}(1)$ edges on any finite prefix $P_L^m$).
3. *(Exact limits and criterion)* Consequently, both the minimax nonempty-class density and the minimax largest-class density converge to $\gamma_{k,m}$:
$$
\lim_{L \to \infty} \min_{\text{colourings}} \max_{j : v_j > 0} \frac{e_j}{v_j}
= \lim_{L \to \infty} \min_{\text{colourings}} \max_{j : v_j \ge L/(k+1)} \frac{e_j}{v_j}
= \gamma_{k,m},
$$
and the minimum total number of monochromatic edges in a $(k + 1)$-colouring of $P_L^m$ is $\gamma_{k,m} L + O_{k,m}(1)$. In particular, Conjecture 22 of [1] holds at a given pair $(k, m)$ if and only if $f(\ell_{k,m}) \le \gamma_{k,m}$.

**Binary normalization (following [1, Lemma 17 / v1 Lemma 4.1]).** Given a nonempty subset $A \subseteq V(P_L^m)$, mark the positions of $A$ and represent the binary word by alternating nonempty marked logical runs $S_1, \ldots, S_h$ of lengths $x_i = |S_i| \ge 1$ and unmarked gaps $T_0, T_1, \ldots, T_h$ of lengths $y_i = |T_i| \ge 0$ (starting from maximal physical runs; internal artificial gaps of length $0$ may be retained between adjacent logical runs). We claim there is a rearrangement of the $|A|$ marks with no more marked edges in $P_L^m$ satisfying:
- $1 \le x_i \le m$ for all $1 \le i \le h$;
- $y_i \le m$ and $x_i + y_i \ge m$ for all $1 \le i \le h - 1$;
- $y_i + x_{i+1} \ge m$ for all $1 \le i \le h - 2$.

We process runs from left to right at index $i = 1, 2, \ldots$, maintaining the **processed-prefix invariant** that for every $j < i$: $1 \le x_j \le m$, $y_j \le m$, $x_j + y_j \ge m$, and (whenever $j < h - 1$) $y_j + x_{j+1} \ge m$. At the current run $S_i$:

1. *Trim oversize run:* While $x_i > m$, move the rightmost mark of $S_i$ across the gap $T_i$ to the front of $S_{i+1}$ (if $i = h$, split off a new final run $S_{h+1}$ of length $1$ separated by an empty gap $T_h$ of length $0$, incrementing $h$). For a single mark crossing $y$ blanks, its old left $m$-window held $m$ marks; its new left $m$-window holds at most $(m - y)_+$ marks, while its right $m$-window gains at most $\min(m, y)$ marks, and no other pair of marks changes distance. Note that if $i = h$ is split, the previously exempt gap $T_{h-1}$ now lies at index $h - 1 < h_{\text{new}} - 1$ and requires $y_{h-1} + x_h \ge m$; this holds automatically because the retained segment $S_h$ has length exactly $m$.
2. *Cap internal gap:* If $i < h$ and $y_i > m$, shift $S_{i+1}$ left so that $y_i = m$ and add the excess $y_i - m$ blanks to $T_{i+1}$. Then $S_{i+1}$ remains at distance $> m$ from all marks to its left and moves farther from all marks to its right.
3. *Enforce $x_i + y_i \ge m$:* If $i < h$ and $x_i + y_i < m$, pull $u = \min(m - x_i - y_i, x_{i+1})$ initial marks of $S_{i+1}$ across $T_i$ to the end of $S_i$. Every moved mark was already at distance $< m$ from all of $S_i$; no earlier run comes into range because $y_{i-1} + x_i \ge m$ when $i > 1$ (including when $S_i$ was just exposed by splitting a previous final run, in which case $x_i = m$); internal distances among the moved marks are unchanged; and distances to marks farther right can only increase. Also $x_i + u \le m - y_i \le m$. If $S_{i+1}$ is exhausted, delete it, merge $T_i$ and $T_{i+1}$, and return to Step 2 if the merged gap is still internal.
4. *Enforce $y_i + x_{i+1} \ge m$:* If $i < h - 1$ and $y_i + x_{i+1} < m$, shift $S_{i+1}$ right by $u = \min(m - y_i - x_{i+1}, y_{i+1})$ blanks. Since $x_i + y_i \ge m$, the $s$-th mark of $S_{i+1}$ initially has $m - y_i - s + 1$ neighbours in $S_i$, and after shifting right by $u \le m - y_i - x_{i+1}$ it loses exactly $u$ neighbours in $S_i$ while gaining at most $u$ neighbours to its right (older left marks move even farther away, and $y_i + u \le m$). If $T_{i+1}$ is exhausted, merge $S_{i+1}$ with $S_{i+2}$ (removing $T_{i+1}$) and repeat Step 4; note that any oversize merged run created here is the **unprocessed** successor $S_{i+1}$ (never $S_i$), which Step 1 trims back to $m$ on the next advance without violating $y_i + x_{i+1} \ge m$.

Each internal retry in Steps 3–4 decreases the number of runs or gaps, while each outer advance from $i$ to $i + 1$ permanently fixes a nonempty marked segment $S_i$ of size $1 \le x_i \le m$; hence the procedure terminates with all normalization constraints satisfied and no increase in marked edges.

**Proof of (1) (Lower bound).** Apply binary normalization to $A$. Each run $S_i$ ($1 \le x_i \le m$) induces a clique of $\binom{x_i}{2} = D(x_i)$ edges. For every $1 \le i \le h - 2$, both $x_i \ge m - y_i$ and $x_{i+1} \ge m - y_i$, so the pairs with zero-based offsets $p, q \ge 0$ from the facing ends of $S_i, S_{i+1}$ satisfying $p + q \le m - y_i - 1$ give exactly $\binom{m - y_i + 1}{2} = B(y_i)$ cross edges (also $0$ when $y_i = m$). These internal cliques and consecutive-run bridges are pairwise edge-disjoint; discarding nonconsecutive bridges and compensating for the potentially missing bridge at the last internal gap $y_{h-1}$ and the trailing exterior gap $y_h$ (each bounded by $\binom{m+1}{2}$; for $h = 1$ only $y_1$ is compensated) costs at most $2 \binom{m+1}{2} = m(m + 1)$ edges. Hence
$$
|E(P_L^m[A])| \ge \sum_{i=1}^{h} \bigl(D(x_i) + B(y_i)\bigr) - m(m + 1).
$$
We have $\sum_{i=1}^h x_i = |A|$ and $\sum_{i=1}^h y_i = L - |A| - y_0 \le L - |A| \le k |A|$. Setting $s := |A|/h \ge 1$ and applying Jensen's inequality separately to the convex functions $D$ and $B$ (using that $B$ is nonincreasing) yields
$$
|E(P_L^m[A])| \ge h \bigl(D(s) + B(k s)\bigr) - m(m + 1) = \frac{D(s) + B(k s)}{s} |A| - m(m + 1).
$$
For $1 \le s \le m/k$, all breakpoints of both $D(s)$ and $B(k s)$ lie on the grid $s = t/k$ ($k \le t \le m$); on each grid subinterval $[t/k, (t+1)/k]$, the numerator $D(s) + B(ks)$ is affine, so $[D(s) + B(ks)]/s$ is of the form $c + d/s$ and attains its minimum at an endpoint. For $s \ge m/k$, $B(k s) = 0$ and $D(s)/s$ is nondecreasing because $D$ is convex with $D(0) = 0$. Therefore $\inf_{s \ge 1} [D(s) + B(ks)]/s = \min_{k \le t \le m} G(t) = \gamma_{k,m}$, proving (1).

**Proof of (2) and (3) (Discrete difference, balanced construction, and total edges).** For $k \le t < m$, put $a = \lfloor t/k \rfloor$. Stepping $t \mapsto t + 1$ increases $k D(t/k)$ by $a$ (including when $t + 1$ reaches the next multiple of $k$) and decreases $k \binom{m - t + 1}{2}$ by $k(m - t)$. Simplifying $G(t + 1) - G(t)$ yields
$$
\frac{2 t (t + 1)}{k} \bigl(G(t + 1) - G(t)\bigr) = t(t + 1) + a(a + 1) - m(m + 1).
$$
The right-hand side is strictly increasing in $t$ and positive at $t = m$. Hence the smallest minimizer $t^* \in \{k, \ldots, m\}$ of $G$ is the least integer $t$ with $t(t + 1) + \lfloor t/k \rfloor (\lfloor t/k \rfloor + 1) \ge m(m + 1)$. Putting $r := m - t^*$ and $a^* := \lfloor t^*/k \rfloor$, we necessarily have $r \le a^*$: otherwise $r \ge a^* + 1$ implies $m(m + 1) - t^*(t^* + 1) = 2 t^* r + r(r + 1) > a^*(a^* + 1)$, contradicting the choice of $t^*$.

Write $t^* = k a^* + b^*$ ($0 \le b^* < k$). Construct the doubly infinite periodic $(k + 1)$-colouring as follows: cycle the $k + 1$ colours in order $0, 1, \ldots, k$ across run indices, while independently cycling a list of $k$ run lengths consisting of $k - b^*$ copies of $a^*$ and $b^*$ copies of $a^* + 1$ (whose sum is $t^*$). Since $\gcd(k, k + 1) = 1$, a joint period has $k(k + 1)$ runs and $(k + 1) t^*$ vertices, and every colour visits each of the $k$ length slots exactly once per period, giving $t^*$ vertices and $k D(t^*/k)$ internal clique edges per period (every run has length $\le \lceil m/k \rceil \le m$). Between any two consecutive runs of the same colour lie $k$ intervening runs of total length $t^*$; since every run has length $\ge a^* \ge r = m - t^*$, each consecutive pair of runs of the same colour forms exactly $\binom{r+1}{2}$ cross edges (also $0$ when $r = 0$). Nonconsecutive runs of the same colour are separated by at least $2 t^* + a^* \ge t^* + r = m$ intervening vertices, so they span no edges. Thus in the doubly infinite word, every colour class has exactly $k D(t^*/k) + k \binom{r+1}{2} = t^* \gamma_{k,m}$ edges per $t^*$ vertices. Truncating to a finite prefix $P_L^m$ removes at most $\binom{m+1}{2}$ seam edges from the infinite past and changes counts by $O_{k,m}(1)$ for a partial period. Together with (1) (applied to a largest-by-size colour class, whose size is $\ge L/(k+1)$ so the additive loss $m(m+1)/v_j \to 0$), this proves both limits and the iff criterion $f(\ell_{k,m}) \le \gamma_{k,m}$.

Finally, for the total monochromatic edge count $E$ of any $(k+1)$-colouring of $P_L^m$, concatenate all $k + 1$ cyclic colour-name shifts of the word into a word of length $(k + 1) L$. Every colour now has size exactly $L$, and the $k$ seams introduce at most $k \binom{m+1}{2}$ new monochromatic edges in total. Applying (1) to all $k + 1$ colours yields $(k + 1) E + k \binom{m+1}{2} \ge (k + 1) (\gamma_{k,m} L - m(m + 1))$, matching the periodic upper bound up to $O_{k,m}(1)$. $\square$

---

## 3. Unbounded-Radius Failure Family

**Proposition 2.** For $k = 2$, there exist infinitely many radii $m$ for which Conjecture 22 of [1] fails strictly.

*Proof.* Consider the positive integer solutions $(m, a)$ to $m(m + 1) = 5 a(a + 1)$, seeded at $(m_0, a_0) = (5, 2)$ and generated by
$$
(m, a) \longmapsto (9 m + 20 a + 14,\ 4 m + 9 a + 6),
$$
corresponding to multiplying $(2m + 1) + (2a + 1)\sqrt{5}$ (of norm $-4$) by the unit $9 + 4\sqrt{5}$ (of norm $+1$). Both coordinates increase without bound. For $k = 2$, the untruncated polynomial difference satisfies
$$
2 \bigl(f(i + 1) - f(i)\bigr) = 5 - \frac{m(m + 1)}{i(i + 1)},
$$
which vanishes at $i = a$, so $a$ and $a + 1$ tie for the integer minimum of $f$, giving $\ell_{2,m} = a$ and $f(\ell_{2,m}) = f(a) = f(a + 1)$. Since $a \ge 2$, we have $(2a + 1)(2a + 2) \le 5a(a + 1) < (3a + 1)(3a + 2)$, hence $2a + 1 \le m \le 3a + 1$, so $0 \le r := m - (2a + 1) \le a$. At $t = 2a$ and $t = 2a + 1$, the discrete monotonicity test compares $5a^2 + 3a < 5a^2 + 5a < 5a^2 + 7a + 2$, showing that $t^* = 2a + 1$ is the unique minimizer of $G$. Alternating runs of lengths $a$ and $a + 1$ give internal edge sum $\binom{a}{2} + \binom{a+1}{2}$ (matching the sum of the two endpoint clique numerators) and bridge sum $2 \binom{r+1}{2} = \binom{r+2}{2} + \binom{r}{2} - 1$ (strictly $1$ less than the sum of the two endpoint bridge polynomials, valid also at $r = 0$ where $\binom{0}{2} = 0$). Dividing by $2a + 1$ yields
$$
\gamma_{2,m} = G(2a + 1) = f(a) - \frac{1}{2a + 1} < f(\ell_{2,m}). \qquad \square
$$

---

## 4. Relation to Random Augmentation (Conjecture 6.1 / 21)

Conjecture 6.1 of `arXiv:2512.23886v1` (Conjecture 21 of [1]) predicts that for each fixed $k \ge 2$ and all sufficiently large $m$, the over-threshold exponent for $m$-th powers of Hamiltonian cycles in randomly augmented Pósa–Seymour graphs equals $\bar{\eta}_{k,m} = 1 / f(\ell_{k,m})$. Refuting the deterministic sufficient route (Conjecture 22) does **not** refute Conjecture 21, because a sparse colouring of $P_L^m$ does not automatically embed in every dense host.

**Proposition 3.** In the large-$m$ range of [1, Theorem 6], assuming $\bar{\eta}_{k,m}$ exists (the convention of [1]),
$$
\frac{1}{f(\ell_{k,m})} \le \bar{\eta}_{k,m} \le \frac{1}{\gamma_{k,m}} \le \frac{1}{f(\lambda_{k,m})}.
$$
Moreover, along the infinite $k = 2$ Pell sequence $m(m + 1) = 5 a^2 + 1$ generated from $(2, 1)$ by $(m, a) \mapsto (9m + 20a + 4, 4m + 9a + 2)$ (starting with $(42, 19)$ inside the range $m \ge 3$), the real minimizer $\lambda_{2,m} = \sqrt{a^2 + 1/5}$ is nonintegral, yet $\gamma_{2,m} = f(\ell_{2,m}) = f(a)$, so $\bar{\eta}_{2,m}$ exists and equals $1/f(\ell_{2,m})$ for all sufficiently large terms in this sequence.

*Proof.* The lower bound $1/f(\ell_{k,m})$ is [1, Theorem 6], and $\gamma_{k,m} \ge f(\lambda_{k,m})$ holds because $D(x) \ge \binom{x}{2}$ and $B(y) \ge \binom{m - y + 1}{2}$ on the admissible grid $k \le t \le m$. For the sharpened upper bound $1/\gamma_{k,m}$, fix $\mu > 0$, set $C = m(m+1)$ and $d = 1/\gamma_{k,m} + \mu$, choose an integer $v_0 > d C / (\mu \gamma_{k,m})$, and let $L = (k + 1) v_0$. Take $\epsilon > 0$ small enough that $n - (k + 1)\lceil 2\epsilon n \rceil > (L - 1)(k + 1)\lceil 2\epsilon n \rceil$ for all large $n$, and form the balanced $(k+1)$-partite host of [1, §3] with $\lceil 2\epsilon n \rceil$ exceptional vertices per part joined to all vertices in their own part (giving $\delta(G) > (\frac{k}{k+1} + \epsilon) n$). Deleting all $W = (k+1)\lceil 2\epsilon n \rceil$ exceptional vertices from a hypothetical $m$-th power of a Hamilton cycle splits the cycle into at most $W$ intervals, so some interval has length $\ge L$ and contains a part subset $A$ of size $v \ge v_0$ whose $\ge \lceil \gamma_{k,m} v - C \rceil$ induced $P_L^m$-edges must all come from the random graph $G(n, p)$. At $p = n^{-d}$, the expected number of embeddings of any fixed induced type on $v \in [v_0, L]$ vertices is at most $n^v p^{\gamma_{k,m} v - C} = n^{dC - \mu \gamma_{k,m} v} = o(1)$. Summing over the finitely many graph types of order $\le L$ gives the $0$-statement at $1/\gamma_{k,m}$.

For $m(m+1) = 5a^2 + 1$ with $a \ge 2$ (multiplying $(2m+1) + 2a\sqrt{5}$ of norm $+5$ by $9 + 4\sqrt{5}$), we have $5(a-1)a < 5a^2 + 1 < 5a(a+1)$ so $\ell_{2,m} = a$, while $5a^2 - 3a < 5a^2 + 1 < 5a^2 + 3a$ and $2a \le m$, so $t^* = 2a$ minimizes $G$ and $\gamma_{2,m} = G(2a) = f(a) = f(\ell_{2,m})$. Matching $1$- and $0$-statements at the same rational exponent establish existence and equality in [1, Definition 3] for all sufficiently large terms. The general case of Conjecture 21 remains open. $\square$

---

## Related Literature

The binary normalization procedure originates in Antoniuk–Dudek–Ruciński [1, Lemma 17] and their $2$-colour work [3, Lemma 2.2]; the discrete total-edge objective and its large-radius continuum limit $\lim_{m \to \infty} \gamma_{k,m} / m = \sqrt{k^2 + 1} - k$ were studied by Antoniuk–Reiher [2, Section 4, Theorem 4.1]. Distinct optimization problems on path powers include two-part canonical MaxCut (Alcon, Faria, de Figueiredo, Kowada, and Marques [4]) and multicolourings allowing at most one non-independent colour class (Ellumkalayil and Naduvath [5]); neither governs unrestricted $(k+1)$-colourings where every colour class may span monochromatic edges (as in `011200122`).

---

## References

1. S. Antoniuk, A. Dudek, and A. Ruciński, *Powers of Hamiltonian cycles in randomly augmented Pósa–Seymour graphs*, *Electron. J. Combin.* **33**(4) (2026), Paper No. P4.26, [DOI:10.37236/15044](https://doi.org/10.37236/15044); preprint [arXiv:2512.23886v1](https://arxiv.org/abs/2512.23886v1) (v1 Lemma 4.1 and Conjectures 6.1–6.2 correspond to journal Lemma 17 and Conjectures 21–22).
2. S. Antoniuk and C. Reiher, *Sets and partitions minimising small differences*, [arXiv:2410.23868](https://arxiv.org/abs/2410.23868), Section 4, Theorem 4.1.
3. S. Antoniuk, A. Dudek, and A. Ruciński, *Powers of Hamiltonian cycles in randomly augmented Dirac graphs: the complete collection*, *J. Graph Theory* **104** (2023), 811–835, [DOI:10.1002/jgt.23001](https://doi.org/10.1002/jgt.23001); preprint [arXiv:2204.10738](https://arxiv.org/abs/2204.10738).
4. L. Alcon, L. Faria, C. M. H. de Figueiredo, L. A. B. Kowada, and S. R. Marques, *Canonical cuts of path powers*, *Contrib. Discrete Math.* **19**(3) (2024), [DOI:10.55016/ojs/cdm.v19i3.72392](https://doi.org/10.55016/ojs/cdm.v19i3.72392).
5. J. Ellumkalayil and S. Naduvath, *On the defective colouring of powers of paths*, *Theory Appl. Graphs* **8**(2) (2021), Article 3, [DOI:10.20429/tag.2021.080203](https://doi.org/10.20429/tag.2021.080203).

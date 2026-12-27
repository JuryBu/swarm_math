# Disproof of the $K_n / K_{1,n-1}$ Variance-Maximizer Suggestion, $\frac{\pi^2}{6}n^2$ Asymptotic Amplification, and Exact Odd-Order Minimizers for Probabilistic Metric Dimension (Geneson-Lu-Worley `arXiv:2612.35538v1`, Question 8.6)

## 1. Target Problem, Exact Model, and Scope Boundaries

- **Source Preprint**: Jesse Geneson, Haojun Lu, and Kyle Worley, *Probabilistic metric dimension of graphs*, `arXiv:2612.35538v1` (submitted 20 December 2026; 33 pages; Def. 2.4 p. 5, Thm. 3.1 p. 6, Prop. 3.5 & Cor. 3.6 p. 8, Question 8.6 p. 30).
- **Exact Probabilistic Model**: For a finite simple connected graph $G = (V, E)$ of order $n \ge 2$ and notion $\ast \in \{\mathrm{std}, e, m\}$ (resolving vertices $V$, edges $E$ with $d(s, xy) = \min(d(s, x), d(s, y))$, or $V \cup E$), sample vertices $s_1, s_2, \dots$ i.i.d. uniformly **with replacement** from $V$, let $S_t = \{s_1, \dots, s_t\}$ (deduplicated set), and define $M^\ast(G) := \min\{t \ge 0 : S_t \text{ is } \ast\text{-resolving}\}$. Letting $N_k^\ast(G)$ be the number of non-$\ast$-resolving $k$-subsets of $V$, $a_k^\ast := N_k^\ast(G) / \binom{n}{k}$, and $H_m := \sum_{j=1}^m \frac{1}{j}$ ($H_0 = 0$), Theorem 3.1 and Proposition 3.5 of `arXiv:2612.35538v1` (following Wild-Janson-Wagner-Laurie for the profile/collector formulas) give:
  $$\mathbb{E}[M^\ast] = \sum_{k=0}^{n-1} c_k a_k^\ast, \qquad \mathbb{E}[(M^\ast)^2] = \sum_{k=0}^{n-1} W_k a_k^\ast, \qquad \operatorname{Var}(M^\ast) = \mathbb{E}[(M^\ast)^2] - \mathbb{E}[M^\ast]^2,$$
  where $c_k := \frac{n}{n-k}$ and $W_k := \frac{n(n+k)}{(n-k)^2} + \frac{2 n^2}{n-k}(H_n - H_{n-k})$.
- **Target Question (Question 8.6, p. 30)**:
  > *"Which graphs of order $n$ minimize and maximize $\operatorname{Var}(M^\ast)$? For the standard notion, $K_n$ and $K_{1,n-1}$ have the same variance $\sum_{i=1}^{n-2} \frac{ni}{(n-i)^2}$, and small cases suggest that they are the maximizers."*
- **Explicit Scope and Prior-Art Boundaries**:
  - We do **not** claim to have determined the exact global maximizers for all $n$, the even-order minimizers, or a classification for the mixed notion $\ast = m$.
  - The closed-form variances of $P_n, C_n, K_n$ appear in `arXiv:2612.35538v1` Cor. 3.6 (p. 8), and the equality $\operatorname{Var}(M(K_{1,n-1})) = \operatorname{Var}(M(K_n))$ is stated directly in Question 8.6 (p. 30). The characterization of graphs whose every $2$-subset resolves vertices (paths and odd cycles) is classical (Garijo, González, and Márquez, *DMTCS* **15**(3) (2013), p. 4, doi:10.46298/dmtcs.615 for $\operatorname{res}(G) \le 2$; cf. Jannesari and Omoomi, `arXiv:1103.3570` (2011) for randomly $2$-dimensional graphs). None of those prior facts are claimed as novel.
  - *Repository cross-reference*: Standard-notion odd-cycle minimality (the standard part of Theorem 3) was previously established in `results/255_geneson_lu_worley_tree_expectation_and_unique_odd_cycle_variance`. The new contributions in this directory are the unconditional disproof of the $K_n / K_{1,n-1}$ maximizer suggestion (Theorem 1, resolving the $\dim \le n - 3$ regime left open in `results/255`), the asymptotic $\frac{\pi^2}{6}n^2$ variance amplification (Theorem 2), and the edge-notion $\operatorname{Var}(M^e)$ odd-order uniqueness and even-order $P_n$ vs. $C_n$ crossover (Theorem 3).
  - **What is proved here**: (1) an unconditional disproof of the $K_n / K_{1,n-1}$ standard variance-maximizer suggestion for **every** prime $q \equiv 1 \pmod 4$ with $q \ge 149$ ($n = 2q + 1$) via an analytic tail proof ($q \ge 256$) plus exact rational finite bridge ($149 \le q \le 241$), together with a strictly smaller explicit counterexample at order **$n = 291$**; (2) an asymptotic amplification construction achieving $\limsup_{n\to\infty} \frac{1}{n^2}\max_{|V(G)|=n}\operatorname{Var}(M(G)) \ge \frac{\pi^2}{6}$ (at least $\frac{\pi^2}{\pi^2 - 6} \approx 2.5505$ times the $\frac{\pi^2}{6} - 1$ constant of $K_n$ and $K_{1,n-1}$); and (3) a complete proof that for every odd $n \ge 5$, the odd cycle $C_n$ is the unique minimizer of both $\operatorname{Var}(M(G))$ and $\operatorname{Var}(M^e(G))$, together with the exact $P_n$ vs. $C_n$ crossover at even $n \ge 12$.

---

## 2. Theorem 1: Unconditional Disproof of the $K_n / K_{1,n-1}$ Maximizer Suggestion (All $q \ge 149$ and $n = 291$)

### 2.1 Construction and Exact Resolving-Set Structure of $G_q$
For any prime $q \equiv 1 \pmod 4$ ($q \ge 5$), let $P_q$ be the Paley graph on $\mathbb{F}_q$ (strongly regular with parameters $(q, \frac{q-1}{2}, \frac{q-5}{4}, \frac{q-1}{4})$, verified from the quadratic-character sum $\sum_{z \neq y} \chi((z-x)/(z-y)) = -1$). Define a simple connected graph $G_q$ of order $n = 2q + 1$ with vertex set $\{a_x, b_x : x \in \mathbb{F}_q\} \cup \{w\}$ by:
- replacing each $x \in \mathbb{F}_q$ by an independent fiber $\{a_x, b_x\}$ of size $2$;
- connecting both vertices of fiber $x$ to both vertices of fiber $y$ whenever $x y \in E(P_q)$;
- connecting $w$ **only** to $\{a_x : x \in \mathbb{F}_q\}$ (and not to any $b_x$).

Then $G_q$ has **diameter $2$** (including $q = 5$, since nonadjacent vertices of $P_q$ always have $(q-1)/4 \ge 1$ common neighbors, while adjacent vertices have distance $1$). In any diameter-$2$ graph, the resolving set of $\{u, v\}$ is $D(u, v) = \{u, v\} \cup (N(u) \triangle N(v))$:
- **Near-twin fiber pairs** $\{a_x, b_x\}$ ($q$ pairs): $D(a_x, b_x) = \{w, a_x, b_x\}$ of size $3$.
- **Cross-fiber pairs** $\{u_x, v_y\}$ ($x \neq y$, $2q(q-1)$ pairs): excluding fibers $x, y$, the symmetric difference of neighborhoods in $P_q$ has $\frac{q-1}{2}$ vertices contributing $q - 1$ fiber vertices; adding $u_x, v_y$, plus the two opposite copies in fibers $x, y$ when $x y \in E(P_q)$, plus $w$ when $u \neq v$, yields exact size $|D(u_x, v_y)| = q + 1 + 2\cdot\mathbf{1}[xy \in E(P_q)] + \mathbf{1}[u \neq v] \ge q + 1$.
- **Pairs with $w$**: $|D(w, a_x)| = q + 1$ ($q$ pairs) and $|D(w, b_x)| = q + 2$ ($q$ pairs).
Hence there are **exactly $2 q^2$ non-near-twin pairs**, each with $|D(u, v)| \ge q + 1$, so at most $\binom{n - (q + 1)}{k} = \binom{q}{k}$ subsets of size $k$ fail to resolve it.

### 2.2 Exact Two-Sided Variance Bounds
Let $A_k$ be the number of $k$-subsets $S \subseteq V(G_q)$ omitting $w$ and missing at least one full fiber $\{a_x, b_x\}$. Complementing inside the $2q$ fiber vertices gives
$$A_k = \binom{2q}{k} - [t^k](2t + t^2)^q = \binom{2q}{k} - \binom{q}{k - q} 2^{2q - k}$$
(with $\binom{q}{m} = 0$ outside $0 \le m \le q$). Every subset counted by $A_k$ fails to resolve some near-twin pair, while any remaining non-resolving $k$-subset fails to resolve one of the $2 q^2$ non-near-twin pairs. Thus
$$A_k \le N_k(G_q) \le A_k + B_k, \qquad B_k := \min\!\left(\binom{n}{k} - A_k,\; 2 q^2 \binom{q}{k}\right).$$
Writing $\mu(F) := \sum_{k=0}^{n-1} c_k \frac{F_k}{\binom{n}{k}}$ and $S(F) := \sum_{k=0}^{n-1} W_k \frac{F_k}{\binom{n}{k}}$ (both linear with strictly positive weights), $\mu(A) \le \mathbb{E}[M] \le \mu(A) + \mu(B)$ and $S(A) \le \mathbb{E}[M^2] \le S(A) + S(B)$ yield
$$\operatorname{Var}_{\mathrm{LB}}(G_q) := S(A) - \bigl(\mu(A) + \mu(B)\bigr)^2 \;\le\; \operatorname{Var}(M(G_q)) \;\le\; S(A) + S(B) - \mu(A)^2.$$

### 2.3 Complete Universal Proof for All Primes $q \equiv 1 \pmod 4$, $q \ge 149$
**Theorem 1.** *For every prime $q \equiv 1 \pmod 4$ with $q \ge 149$, $\operatorname{Var}(M(G_q)) > \operatorname{Var}(M(K_{2q+1})) = \operatorname{Var}(M(K_{1,2q}))$.*

**Proof (Analytic Tail $q \ge 256$ + Exact Finite Bridge $149 \le q \le 241$).**
1. **Analytic tail ($q \ge 256$)**: Embed the i.i.d. draws into a rate-$n$ Poisson clock so each vertex's first-arrival time is an independent $\mathrm{Exp}(1)$ clock (marks independent of inter-arrival times). Let $T$ be the discrete stopping time governed by $A_k$ ($\mathbb{E}[T] = \mu(A)$, $\mathbb{E}[T^2] = S(A)$), and let $Y$ be the corresponding continuous Poisson time: $Y = \min(E_w,\; \max_{1 \le i \le q} E_i)$, where $E_w \sim \mathrm{Exp}(1)$ and $E_1, \dots, E_q \stackrel{\text{i.i.d.}}{\sim} \mathrm{Exp}(2)$ are mutually independent. Hence $\mathbb{P}(Y > t) = e^{-t}(1 - (1 - e^{-2t})^q)$. Set $I_q := \prod_{j=1}^q \frac{2j}{2j+1}$ and $L_q := \sum_{j=0}^q \frac{1}{2j+1}$. Using the Beta integral $J(a) := \int_0^1 x^{a-1}(1 - x^2)^q\,dx = \frac{1}{a}\prod_{j=1}^q \frac{2j}{a+2j}$ ($J(1) = I_q$, $J'(1) = -I_q L_q$), survival integration yields $\mathbb{E}[Y] = 1 - I_q$, $\mathbb{E}[Y^2] = 2(1 - I_q L_q)$, and
   $$v_q := \operatorname{Var}(Y) = 1 - 2 I_q (L_q - 1) - I_q^2.$$
   Given $T$, $Y$ is a sum of $T$ independent $\mathrm{Exp}(n)$ intervals, so $\mathbb{E}[Y] = \mathbb{E}[T]/n$ and $\operatorname{Var}(Y) = (\operatorname{Var}(T) + \mathbb{E}[T])/n^2$, giving
   $$\frac{\mu(A)}{n} = 1 - I_q, \qquad \frac{\operatorname{Var}(T)}{n^2} = \frac{S(A) - \mu(A)^2}{n^2} = v_q - \frac{1 - I_q}{n}.$$
   Clearly $I_q$ decreases with $q$. Direct algebra gives $(I_{q+1}(L_{q+1} - 1) - I_q(L_q - 1))/I_q = (\frac{2q+2}{2q+3} - (L_q - 1))/(2q+3)$, so $I_{q+1}(L_{q+1} - 1) \le I_q(L_q - 1) \iff \frac{2q+2}{2q+3} \le L_q - 1$, which holds for all $q \ge 256$ since $L_{256} - 1 \in [2.756293, 2.756294) > 2$. Hence $v_q$ is **increasing** for $q \ge 256$, and exact rational evaluation gives $v_q \ge v_{256} \in [0.692049, 0.692050) > \frac{69}{100}$.

   Put $h := \lfloor q / 8 \rfloor \ge 32$. For $0 \le k \le h < q$, $A_k = \binom{2q}{k}$ so $(\binom{n}{k} - A_k)/\binom{n}{k} = k/n$; for $h < k \le q$, $\binom{q}{k}/\binom{n}{k} \le 2^{-k}$ and $n - k \ge q + 1$; for $k > q$, $B_k = 0$. Thus
   $$\frac{\mu(B)}{n} = \sum_{k=0}^{q} \frac{B_k}{(n - k)\binom{n}{k}} \le \frac{h(h+1)}{2 n(n - h)} + \frac{2 q^2 \cdot 2^{-h}}{q + 1}.$$
   For $q \ge 256$ ($h \ge 32$), the first term is at most $\frac{1}{480} + \frac{1}{60 q} \le \frac{11}{5120} < \frac{3}{1000}$ and the second is $< \frac{2(8h+7)}{2^h} \le \frac{526}{2^{32}} < \frac{1}{1000}$ (decreasing for $h \ge 32$), giving $\frac{\mu(B)}{n} < \frac{1}{100}$. Therefore, using $\mu(A)/n < 1$ and $n \ge 513$,
   $$\frac{\operatorname{Var}(M(G_q))}{n^2} \ge v_q - \frac{1 - I_q}{n} - 2\frac{\mu(A)}{n}\frac{\mu(B)}{n} - \left(\frac{\mu(B)}{n}\right)^2 > \frac{69}{100} - \frac{1}{513} - \frac{2}{100} - \frac{1}{10000} > \frac{65}{100}.$$
   Meanwhile, setting $j = n - i$, for every $n \ge 2$,
   $$\frac{\operatorname{Var}(M(K_n))}{n^2} = \sum_{j=2}^{n-1} \frac{1 - j/n}{j^2} < \sum_{j=2}^{10} \frac{1}{j^2} + \frac{1}{10} < \frac{65}{100}$$
   (using $\sum_{j > 10} j^{-2} \le \int_{10}^\infty x^{-2}\,dx = 1/10$). Hence $\operatorname{Var}(M(G_q)) > \operatorname{Var}(M(K_n))$ for all primes $q \equiv 1 \pmod 4$, $q \ge 256$.
2. **Exact finite bridge ($149 \le q \le 241$)**: Across all $9$ primes $q \equiv 1 \pmod 4$ in $[149, 255]$ (`149, 157, 173, 181, 193, 197, 229, 233, 241`), exact zero-float rational evaluation of the coarse lower-bound gap $\operatorname{Var}_{\mathrm{LB}}(G_q) - \operatorname{Var}(M(K_{2q+1}))$ yields strictly positive margins exceeding `290.158788, 859.899590, 2238.177515, 3051.526082, 4427.134725, 4927.908373, 9735.484330, 10438.257838, 11912.765279`, respectively. Combining (1) and (2) completes the universal proof. $\square$

### 2.4 Strictly Smaller Explicit Counterexample at Order $n = 291$
Delete $\{145, 146, 147, 148\}$ from $P_{149}$ to obtain an induced $145$-vertex base graph $H_{145}$, blow up each vertex into an independent fiber $\{a_x, b_x\}$, and attach $w$ adjacent precisely to $\{a_x : x \in V(H_{145})\}$, giving a connected diameter-$2$ graph $G_{291}$ of order **$n = 291$**. Every near-twin fiber pair has resolving set $\{a_x, b_x, w\}$. Grouping all `42,050` non-near-twin pairs by $h = 291 - |D(u, v)| \in \{138, \dots, 149\}$ yields exact counts:
- All non-near-twin pairs $c_h$: `(628, 628, 3132, 3132, 6576, 6576, 6753, 6753, 3300, 3300, 636, 636)`;
- Non-near-twin pairs whose equalizer $V \setminus D(u, v)$ contains $w$, $c_h^w$: `(0, 628, 0, 3132, 0, 6576, 0, 6608, 0, 3300, 0, 636)`.

Exact zero-float rational arithmetic certifies:
- With the coarse union bound $B_k = \min(\binom{291}{k} - A_k,\; \sum_h c_h \binom{h}{k})$:
  $$\operatorname{Var}_{\mathrm{LB}}(G_{291}) \in [52834.751304,\; 52834.751305), \qquad \operatorname{Var}(M(K_{291})) \in [52794.754599,\; 52794.754600),$$
  and directly subtracting the two exact fractions gives the **coarse lower-bound gap**
  $$\operatorname{Var}_{\mathrm{LB}}(G_{291}) - \operatorname{Var}(M(K_{291})) \in [39.996705,\; 39.996706),$$
  which already proves $\operatorname{Var}(M(G_{291})) - \operatorname{Var}(M(K_{291})) \ge 39.996705 > 0$.
- **Strengthened true-gap lower bound**: Notice that the singleton $\{w\}$ fails to resolve any two $a$-vertices and does not belong to $A_1$, which alone raises the second-moment lower bound by $W_1 / 291 = 872 / 84100$ and pushes the true gap strictly above `40.007073`. More strongly, every non-resolving $k$-subset outside $A_k$ with $k < 145$ **must contain $w$** (otherwise it misses at least one full fiber and already lies in $A_k$), so for $k < 145$ one may tighten $B_k$ by intersecting with $\sum_h c_h^w \binom{h-1}{k-1}$. Using this sharper upper bound on $\mathbb{E}[M]$ (still with $S(A)$) certifies the **true variance gap**
  $$\operatorname{Var}(M(G_{291})) - \operatorname{Var}(M(K_{291})) \ge 161.491847.$$
*(We do not claim $n = 291$ is the minimum counterexample order; exhaustive checking over all unlabeled connected graphs of order $n \le 7$ shows no counterexample for $n \le 7$.)*

---

## 3. Theorem 2: Asymptotic Variance Amplification to $\frac{\pi^2}{6} n^2$

Fix an integer $r \ge 1$ and let $q \equiv 1 \pmod 4$ be a prime with $q \ge \max(5, 2r)$. Partition $\mathbb{F}_q$ into $r$ balanced blocks $V_1, \dots, V_r$ of sizes $m_c \in \{\lfloor q/r \rfloor, \lceil q/r \rceil\}$. Construct a graph $G_{q,r}^+$ of order $n = 2q + r + 1$ from the Paley twin blowup $P_q[2 K_1]$ by adding:
- $r$ independent marker vertices $w_1, \dots, w_r$, where $w_c$ is adjacent precisely to $\{a_x : x \in V_c\}$;
- one universal vertex $z$ adjacent to **all** other $2q + r$ vertices.

**Theorem 2.** *For every fixed integer $r \ge 1$,*
$$\lim_{\substack{q \to \infty \\ q \equiv 1 \pmod 4 \text{ prime}}} \frac{\operatorname{Var}(M(G_{q,r}^+))}{n^2} = \sum_{j=1}^{r} \frac{1}{j^2}.$$
*Taking the supremum over $r \ge 1$ yields*
$$\limsup_{n \to \infty} \frac{\max_{|V(G)| = n} \operatorname{Var}(M(G))}{n^2} \ge \frac{\pi^2}{6} \approx 1.644934,$$
*which is at least $\frac{\pi^2}{\pi^2 - 6} \approx 2.5505$ times the limiting constant $\frac{\pi^2}{6} - 1 = \lim_{n\to\infty}\frac{\operatorname{Var}(M(K_n))}{n^2}$.* *(We do not claim the ratio strictly exceeds $\frac{\pi^2}{\pi^2 - 6}$, that every finite $r$ attains this ratio, or that the limsup equals $\pi^2/6$.)*

**Proof.** Because $z$ is universal, $G_{q,r}^+$ has diameter $2$ (note that adding $z$ shortens distance $3$ between distinct markers to $2$). Every near-twin fiber pair $\{a_x, b_x\}$ ($x \in V_c$) has resolving set $D(a_x, b_x) = \{a_x, b_x, w_c\}$. Every non-near-twin pair $\{u, v\}$ has resolving set of size at least $\alpha n$, where $\alpha := \frac{1}{8(r+1)}$ uniformly for all $r \ge 1$ and $q \ge \max(5, 2r)$:
- cross-fiber pairs: $|D(u_x, v_y)| \ge q + 1$;
- two distinct markers $w_c, w_d$: $|D(w_c, w_d)| = m_c + m_d + 2 \ge 2\lfloor q/r \rfloor + 2$;
- marker $w_c$ vs. fiber vertex $u_x$: distinguished by $\{w_c, u_x\}$ plus at least $\frac{q-1}{2}$ vertices $b_y$ ($y \in N_{P_q}(x)$), giving $|D(w_c, u_x)| \ge \frac{q+3}{2}$;
- universal vertex $z$ vs. any other vertex $u$: the **entire resolving set** $D(z, u)$ consists of $\{z, u\}$ together with all non-neighbors of $u$ (at least $n - 1 - \deg(u) \ge q + r - 1$ non-neighbors), giving total size $|D(z, u)| \ge q + r + 1 \ge q + 2$.
Since $n \le 3q$ and $m_c + m_d + 2 \ge 2q / r$, every bound exceeds $n / (8(r + 1))$.

Let $T_W := \min\{t : \{w_1, \dots, w_r\} \subseteq S_t\}$ be the coupon-collector time for the $r$ markers, $T_{\mathrm{tw}}$ the time to resolve all $q$ near-twin pairs, and $T_{\mathrm{nt}}$ the time to resolve all non-near-twin pairs; then $M = \max(T_{\mathrm{tw}}, T_{\mathrm{nt}})$.
1. **Exact variance and fourth moment of $T_W$**: Collecting the $r$ markers decomposes into $r$ independent geometric stages $\mathrm{Geom}(j/n)$ ($j = r, \dots, 1$), so $\operatorname{Var}(T_W) = n^2 \sum_{j=1}^r \frac{1}{j^2} - n H_r$. For $U \sim \mathrm{Geom}(p)$ (counting the success draw), $\mathbb{E}[U^4] = (24 - 36p + 14p^2 - p^3)/p^4 \le 24/p^4$; Minkowski's inequality gives $\|T_W\|_4 = O_r(n)$.
2. **$L^2$ bound on $T_{\mathrm{nt}}$**: By the union bound over at most $n^2 / 2$ non-near-twin pairs, $\mathbb{P}(T_{\mathrm{nt}} > t) \le \min(1,\; \frac{n^2}{2}(1 - \alpha)^t)$. Splitting $\mathbb{E}[T_{\mathrm{nt}}^2] = \sum_{t \ge 0} (2t + 1)\mathbb{P}(T_{\mathrm{nt}} > t)$ at $t_0 = \lceil 3 \alpha^{-1} \log n \rceil$ gives $\|T_{\mathrm{nt}}\|_2 = O_r(\log n)$.
3. **Exact block-race bound on $\mathbb{P}(T_{\mathrm{tw}} < T_W)$**: Clearly $T_{\mathrm{tw}} \le T_W$. If $T_{\mathrm{tw}} < T_W$, then for at least one block $c \in \{1, \dots, r\}$ of size $m = m_c = \Theta_r(q)$, all $m$ fibers in $V_c$ are hit before $w_c$ is sampled. Observing only draws that hit either $w_c$ or an unseen fiber of $V_c$: when $j$ fibers of $V_c$ remain unseen (and $w_c$ is unseen), the next relevant new species belongs to an unseen fiber with exact probability $\frac{2j}{2j+1}$ (independent of all other draws). Hence the exact probability that all $m$ fibers of $V_c$ beat $w_c$ is
   $$I_m = \prod_{j=1}^{m} \frac{2j}{2j+1}.$$
   Since $\left(\frac{2j}{2j+1}\right)^2 = \frac{4j^2}{4j^2 + 4j + 1} \le \frac{j}{j+1}$ for every $j \ge 1$, telescoping gives $I_m^2 \le \frac{1}{m+1}$, i.e., $I_m \le \frac{1}{\sqrt{m+1}}$. By a union bound over the $r$ blocks (requiring no independence across blocks),
   $$\mathbb{P}(T_{\mathrm{tw}} < T_W) \le \sum_{c=1}^{r} \frac{1}{\sqrt{m_c + 1}} = O_r(q^{-1/2}).$$
4. **Concluding in $L^2$**: Since $0 \le T_W - T_{\mathrm{tw}} \le T_W \cdot \mathbf{1}_{T_{\mathrm{tw}} < T_W}$, Cauchy-Schwarz gives
   $$\|T_W - T_{\mathrm{tw}}\|_2 \le \|T_W\|_4 \cdot \mathbb{P}(T_{\mathrm{tw}} < T_W)^{1/4} = O_r(n q^{-1/8}).$$
   Since $0 \le M - T_{\mathrm{tw}} \le T_{\mathrm{nt}}$, Minkowski's inequality gives $\|M - T_W\|_2 \le \|T_W - T_{\mathrm{tw}}\|_2 + \|T_{\mathrm{nt}}\|_2 = o_r(n)$. Because centering $X \mapsto X - \mathbb{E}[X]$ is a contraction in $L^2$, $|\sqrt{\operatorname{Var}(M)} - \sqrt{\operatorname{Var}(T_W)}| \le \|M - T_W\|_2 = o_r(n)$. Dividing by $n$, squaring, and taking $q \to \infty$ (with $r$ fixed; infinitely many primes $q \equiv 1 \pmod 4$ exist) proves the limit $\sum_{j=1}^r \frac{1}{j^2}$, and taking $\sup_{r \ge 1}$ gives $\ge \frac{\pi^2}{6}$. $\square$

---

## 4. Theorem 3: Unique Odd-Order Minimizers for Standard and Edge Notions

**Theorem 3.** *Let $G$ be a connected simple graph of order $n \ge 3$.*
1. *For every odd $n \ge 5$, the odd cycle $C_n$ is the **unique** minimizer of both $\operatorname{Var}(M(G))$ and $\operatorname{Var}(M^e(G))$, attaining the sharp lower bound*
   $$\operatorname{Var}(M(C_n)) = \operatorname{Var}(M^e(C_n)) = \frac{n}{(n - 1)^2}.$$
   *At $n = 3$, $P_3$ and $C_3$ tie at $\frac{3}{4}$.*
2. *For every even $n \ge 4$, no connected graph attains $\frac{n}{(n - 1)^2}$ under either the standard or edge notion. Furthermore, comparing $P_n$ and $C_n$ (whose variances are $\frac{3(n-2)}{(n-1)^2}$ and $\frac{n/2}{(n/2 - 1)^2}$, respectively, as in `arXiv:2612.35538v1` Cor. 3.6): $\operatorname{Var}(M(P_n)) < \operatorname{Var}(M(C_n))$ for $n \in \{4, 6, 8, 10\}$, whereas $\operatorname{Var}(M(C_n)) < \operatorname{Var}(M(P_n))$ for all even $n \ge 12$. (We do not claim that the true even-order minimizer must lie in $\{P_n, C_n\}$.)*

**Proof.**
1. **Universal lower bound for non-paths**: If there exists a single vertex $s$ forming a $\mathrm{std}$-resolving set $\{s\}$, every nonempty BFS distance layer from $s$ contains at most one vertex, forcing $G \cong P_n$. Likewise, if $\{s\}$ is an edge-resolving set, every outward tree edge from layer $d$ to $d+1$ lies at distance $d$ from $s$, so each layer produces at most one new vertex; simple-graph edges can only lie within a layer or between adjacent layers, and any non-tree edge would duplicate a tree edge's distance, again forcing $G \cong P_n$ (conversely an endpoint of $P_n$ resolves both vertices and edges). Thus for every non-path $G$, the discovery rank $J$ at which $S_t$ first resolves satisfies $J \ge 2$ deterministically. Conditioning on the uniform discovery order $\pi$, the waiting times $X_k \sim \mathrm{Geom}((n-k)/n)$ after the $k$-th distinct vertex are mutually independent and independent of $\pi$, so the law of total variance gives
   $$\operatorname{Var}(M^\ast) = \mathbb{E}\!\left[\sum_{k=0}^{J-1} \operatorname{Var}(X_k)\right] + \operatorname{Var}\!\left(\sum_{k=0}^{J-1} \mathbb{E}[X_k]\right) \ge \operatorname{Var}(X_0) + \operatorname{Var}(X_1) = 0 + \frac{n}{(n-1)^2},$$
   with **strict inequality** whenever $\mathbb{P}(J \ge 3) > 0$ (i.e., whenever some $2$-subset fails to $\ast$-resolve). Equality holds for a non-path iff **every $2$-subset of $V(G)$ is $\ast$-resolving** ($J \equiv 2$).
2. **Maximum degree $\le 2$ under universal $2$-resolving**: Suppose a vertex $x$ has three distinct neighbors $y_1, y_2, y_3$.
   - *(Standard notion, cf. Garijo-González-Márquez / Jannesari-Omoomi)*: For $\{x, y_1\}$ to distinguish $y_2, y_3$, exactly one of $y_2, y_3$ is adjacent to $y_1$. Repeating for $y_2, y_3$ forces the induced subgraph on $\{y_1, y_2, y_3\}$ to be $1$-regular on $3$ vertices, impossible.
   - *(Edge notion)*: Under $\{x, y_1\}$, both edges $x y_2$ and $x y_3$ have distance vector $(0, 1)$, so $\{x, y_1\}$ fails to edge-resolve $\{x y_2, x y_3\}$, contradiction.
   Hence any non-path attaining $\frac{n}{(n-1)^2}$ has $\Delta(G) \le 2$ and must be a cycle $C_n$.
3. **Cycles and paths**: Labeling vertices and edges (by left endpoint) of $C_n$ by $\mathbb{Z}/n\mathbb{Z}$, the reflection through $s$ acts as $i \mapsto 2s - i$ on vertices and $i \mapsto 2s - 1 - i$ on edges, swapping every pair of distinct equidistant objects. The composition of reflections for $s_1 \neq s_2$ is translation by $2(s_2 - s_1)$, which fixes a vertex or edge iff $2(s_2 - s_1) \equiv 0 \pmod n$. Hence for odd $n \ge 3$, every $2$-subset resolves both vertices and edges ($J \equiv 2$), attaining $\frac{n}{(n-1)^2}$; for even $n = 2k \ge 4$, the $k$ antipodal pairs fail under both notions ($N_2 = N_2^e = k > 0$). For paths $P_n$, $N_0 = 1, N_1 = n - 2, N_k = 0$ ($k \ge 2$) under both notions, giving $\operatorname{Var}(M(P_n)) = \operatorname{Var}(M^e(P_n)) = \frac{3(n-2)}{(n-1)^2}$, which ties $C_3$ at $n = 3$ and strictly exceeds $\frac{n}{(n-1)^2}$ for all $n \ge 4$ ($3(n-2) - n = 2n - 6 > 0$). Finally, for even $n = 2k \ge 4$, $\operatorname{Var}(M(P_{2k})) - \operatorname{Var}(M(C_{2k})) = \frac{f(k)}{(2k-1)^2(k-1)^2}$ where $f(k) = 2k^3 - 14k^2 + 17k - 6$ is negative for $k \in \{2, 3, 4, 5\}$ ($n \in \{4, 6, 8, 10\}$) and strictly positive for all $k \ge 6$ ($n \ge 12$, since $f(6) = 24$ and $f(k+1) - f(k) = 6k^2 - 22k + 5 > 0$ for $k \ge 6$). $\square$

---

## References

1. D. Garijo, A. González, and A. Márquez, *The resolving number of a graph*, Discrete Math. Theor. Comput. Sci. **15**(3) (2013), 1–12, doi:10.46298/dmtcs.615.
2. J. Geneson, H. Lu, and K. Worley, *Probabilistic metric dimension of graphs*, preprint (20 December 2026), `arXiv:2612.35538v1 [math.CO]`.
3. M. Jannesari and B. Omoomi, *Characterization of Randomly $k$-Dimensional Graphs*, preprint (2011), `arXiv:1103.3570`.
4. M. Wild, S. Janson, S. G. Wagner, and D. Laurie, *Coupon collecting and transversals of hypergraphs*, Discrete Math. Theor. Comput. Sci. **15**(2) (2013), 259–270, doi:10.46298/dmtcs.608.

# Complete Resolution of Open Problem 4 ("Other Targets") in Freudenberg and Schürenberg (`arXiv:2612.34504v1`): Exact Minimal Reachable Spread Under the Doubling Rule

## 1. Bibliographic Target, Problem Statement, and Prior-Art Boundaries

- **Source Preprint**: Tom Freudenberg and Torben Schürenberg (University of Bremen), *Fair balancing of numbers under the doubling rule*, `arXiv:2612.34504v1`, posted `2026-12-21T10:50:28Z`, 19 pages (`math.CO; cs.DM; math.NT`).
- **Target Open Problem** (Section 6, *Conclusion and open problems*, p. 18, bullet 4; `main.tex` lines 1417–1418):
  > *Other targets.* When an initial distribution $d$ cannot be made fair, what is the smallest difference between a maximal and a minimal count in a state reachable from $d$?
- **Prior-Art Boundaries**:
  - The source preprint `arXiv:2612.34504v1` establishes the fair-reachability characterization (Theorems 1–2), invariance of $\operatorname{odd}(\gcd s)$ and monotonicity of $k_{\mathrm{odd}}(s)$ (Section 2), the binary absorption / two-field / measuring-cup primitives (Section 4.4, Lemmas 4.3–4.5), unit-token reduction and the piggy-bank algorithm (Section 4.5, Lemma 4.6 & Algorithm 2), and two-token reduction (Section 4.6, Lemma 4.7). Related literature such as Frei–Rossmanith–Wehner (FUN 2021), Jäger–Lehtilä (`arXiv:2504.03039`), IMO 1994 Shortlist C3, Chang–Sederberg, and Björner–Lovász–Shor chip-firing study concentration/emptying objectives or edge-firing rules rather than the exact minimal reachable spread under this doubling rule; the power-of-two criterion for $k = 2$ equalizing is classical and not claimed as novel.
  - The main new contributions here are: (i) the exact full-GCD scaling isomorphism (Lemma 1), (ii) the generalized ascending two-level piggy-bank retirement (Lemma 2) and even-sum single-odd retirement proving $\Delta(\hat{d}) = \Delta^+(\hat{d}) = 2$ for every unreachable primitive initial distribution on $k \ge 3$ fields (Theorem 1), (iii) the unified exact $k = 2$ minimal-spread formula including the pre-periodic $2$-adic tail (Theorem 2), and (iv) the exact worst-case extremal spread formula $\Delta_{\max}(N, k)$ (Theorem 3).

### Summary of Main Results

For any $k \ge 2$ and any strictly positive initial distribution $d = (d_1, \dots, d_k) \in \mathbb{Z}_{>0}^k$ with sum $N = \sum_{i=1}^k d_i$, define the **minimal reachable spread** (allowing moves that empty a field, per Definition 1.1) and the **minimal positive reachable spread** (forbidding empty fields):
$$\Delta(d) := \min\bigl\{\max(s) - \min(s) : s \in \mathbb{Z}_{\ge 0}^k \text{ reachable from } d\bigr\}, \qquad \Delta^+(d) := \min\bigl\{\max(s) - \min(s) : s \in \mathbb{Z}_{>0}^k \text{ reachable from } d\bigr\}.$$

Let $G := \gcd(d_1, \dots, d_k)$ be the **full** greatest common divisor of $d$ (including its $2$-adic factor), and set $\hat{d} := d / G \in \mathbb{Z}_{>0}^k$ ($\gcd(\hat{d}) = 1$) and $\hat{N} := N / G = \hat{q} k + \hat{r}$ ($0 \le \hat{r} < k$, $\hat{q} \ge 1$). Write $\operatorname{odd}(n)$ for the odd part of $n$, $k_{\mathrm{odd}}(s)$ for the number of odd coordinates of $s$, and $k_{\mathrm{odd}}(\hat{T})$ for the number of odd coordinates of the fair state $\hat{T}$ of $(\hat{N}, k)$ (namely $\hat{r}$ if $\hat{q}$ is even and $k - \hat{r}$ if $\hat{q}$ is odd).

1. **Exact Full-GCD Scaling Isomorphism (Lemma 1)**: $\Delta(d) = G \cdot \Delta(\hat{d})$ and $\Delta^+(d) = G \cdot \Delta^+(\hat{d})$.
2. **Complete Resolution for $k \ge 3$ (Theorem 1)**: $\Delta(d) = \Delta^+(d) = G \cdot \delta(\hat{d})$, where
   $$\delta(\hat{d}) = \begin{cases} 0 & \text{if } \hat{r} = 0 \text{ and } \operatorname{odd}(\hat{q}) = 1, \\ 1 & \text{if } \hat{r} > 0 \text{ and } k_{\mathrm{odd}}(\hat{d}) \ge k_{\mathrm{odd}}(\hat{T}), \\ 2 & \text{otherwise (equivalently, whenever } \hat{d} \text{ cannot reach } \hat{T}\text{).} \end{cases}$$
   Every unreachable primitive initial distribution on $k \ge 3$ fields has minimal reachable spread strictly equal to $2$, attained constructively without emptying any field in $\mathcal{O}(\hat{N}\log k \log \hat{N})$ moves (odd $\hat{N}$) and $\mathcal{O}(\hat{N}^2 \log \hat{N})$ moves (even $\hat{N}$).
3. **Complete Unified Resolution for $k = 2$ (Theorem 2)**: For $d = (x, y) \in \mathbb{Z}_{>0}^2$ with $\hat{N} = (x+y)/G = 2^e M$ ($e \ge 0$, $M$ odd) and $\hat{x} = x/G$,
   $$\Delta(d) = \Delta^+(d) = \begin{cases} 0 & \text{if } M = 1, \\ G \cdot \min\Bigl(\bigl\{|\hat{N} - 2(2^t \hat{x} \bmod \hat{N})| : 0 \le t < e\bigr\} \cup \bigl\{2^e |M - 2(2^j \hat{x} \bmod M)| : 0 \le j < \operatorname{ord}_M(2)\bigr\}\Bigr) & \text{if } M > 1. \end{cases}$$
   *(Note: the union is always nonempty because $\operatorname{ord}_M(2) \ge 1$, handling $e = 0$ cleanly without taking the minimum of an empty set.)*
4. **Extremal Worst-Case Spread for $k \ge 3$ (Theorem 3)**:
   $$\Delta_{\max}(N, k) := \max_{\substack{d \in \mathbb{Z}_{>0}^k \\ \sum d_i = N}} \Delta(d) = \max_{\substack{G \mid N \\ G \le \lfloor N/k \rfloor}} G \cdot \delta_{\max}(N/G, k),$$
   with an explicit closed form for $\delta_{\max}(M, k) \in \{0, 1, 2\}$ and explicit witnesses.

---

## 2. Preliminaries and Exact Game Rules

Following Freudenberg and Schürenberg (`arXiv:2612.34504v1`, Section 1.2 p. 2, Section 2 p. 4, Sections 4.4–4.6 pp. 10–14):
- There are $k \ge 2$ fields $F_1, \dots, F_k$ and $N \ge k$ tokens. A *state* is $s \in \mathbb{Z}_{\ge 0}^k$ with $\sum s_i = N$; an *initial distribution* is strictly positive ($d \in \mathbb{Z}_{>0}^k$).
- **Doubling rule (Definition 1.1)**: For distinct $i \ne j$ with $s_i \ge s_j \ge 1$, moving from $F_i$ to $F_j$ replaces $(s_i, s_j)$ by $(s_i - s_j, 2 s_j)$. Equality $s_i = s_j$ is legal and empties $F_i$ (an empty field remains $0$ forever); we analyze both $\Delta(d)$ (allowing emptying moves) and $\Delta^+(d)$ (strictly positive trajectories) simultaneously.
- **Fair state**: For $N = qk + r$ ($q \ge 1, 0 \le r < k$), the unique fair multiset $T$ has $r$ entries $q + 1$ and $k - r$ entries $q$ (spread $\le 1$).
- **Invariants (Section 2)**: $\operatorname{odd}(\gcd(s))$ is invariant, and $k_{\mathrm{odd}}(s)$ is nonincreasing.
- **Fair-reachability criterion for $k \ge 3$ (Theorems 1 and 2, pp. 5, 8)**: $d \in \mathbb{Z}_{>0}^k$ reaches $T$ iff $\operatorname{odd}(\gcd(T)) = \operatorname{odd}(\gcd(d))$ and $k_{\mathrm{odd}}(T) \le k_{\mathrm{odd}}(d)$.
- **Constructive primitives from `arXiv:2612.34504v1`**:
  - *Binary absorption* (Section 4.4, Lemma 4.3, p. 10): If $P$ holds $m \ge 1$, $U > Dm$, and $V > (D-1)m$ ($D \ge 1$), then in $\ell = \lfloor \log_2 D \rfloor + 1$ moves between $\{U, V\}$ and $P$, $U$ pays $Dm$, $V$ pays $(2^\ell - 1 - D)m$, $P$ becomes $2^\ell m$, and no field is emptied.
  - *Two-field game* (Section 4.4, Lemma 4.4, p. 11): On two fields with odd sum $M = x + y$, doubling the smaller field yields $x \mapsto 2^j x \bmod M$; if $x$ is a power of $2$, the pair reaches $\{(M-1)/2, (M+1)/2\}$ in $< M$ moves.
  - *Measuring cup* (Section 4.4, Lemma 4.5, p. 11): If $Z$ holds even $c > 0$, $P$ is odd, and $F > c$, then moving $F \to Z$ followed by the two-field game on $(Z, P)$ until $Z$ returns to $c$ transfers $c$ tokens from $F$ to $P$ without altering $Z$, any other field, positivity, or $k_{\mathrm{odd}}$.
  - *Unit-token reduction* (Section 4.5, Lemma 4.6, p. 12): On $\ge 3$ positive fields with odd sum and $\gcd = 1$, moves among them reach a field holding $1$ without emptying any field.
  - *Two-token reduction* (Section 4.6, Lemma 4.7, p. 14): On $k \ge 3$ positive fields with $\gcd = 1$, at least one even field, and at least two odd fields, moves reach a field holding $2$ without emptying any field or changing $k_{\mathrm{odd}}$.

---

## 3. Exact Full-GCD Scaling Isomorphism

### Lemma 1 (Exact Full-GCD Scaling Isomorphism)
Let $k \ge 2$, $d \in \mathbb{Z}_{>0}^k$, $G = \gcd(d_1, \dots, d_k)$, and $\hat{d} = d / G \in \mathbb{Z}_{>0}^k$. Then $s \mapsto s / G$ is an isomorphism between the directed reachable state graphs from $d$ and from $\hat{d}$, preserving strict positivity and scaling spread by $G$. Hence $\Delta(d) = G \cdot \Delta(\hat{d})$ and $\Delta^+(d) = G \cdot \Delta^+(\hat{d})$.

**Proof.** If $G \mid s$, then for any legal move $(s_i, s_j) \mapsto (s_i - s_j, 2 s_j)$ we have $G \mid (s_i - s_j)$ and $G \mid 2 s_j$, so every state reachable from $d$ lies in $G\mathbb{Z}_{\ge 0}^k$. Conversely, $G\hat{s}_i \ge G\hat{s}_j \ge 1 \iff \hat{s}_i \ge \hat{s}_j \ge 1$ and $(G\hat{s}_i - G\hat{s}_j, 2 G\hat{s}_j) = G(\hat{s}_i - \hat{s}_j, 2\hat{s}_j)$. Dividing every state along a directed path by $G$ gives a bijection of directed move sequences preserving positivity and scaling $\max(s) - \min(s)$ by $G$. $\square$

*(Remark: Note that $G$ is the **initial** full GCD, not a move invariant — e.g. $(2, 3, 7) \to (2, 6, 4) \to (4, 4, 4)$ increases the $2$-part of $\gcd$. Nevertheless the full GCD $G$ governs scaling: $d = (2, 2, 14)$ has $\operatorname{odd}(\gcd d) = 1$ yet $G = 2$ and $\hat{d} = (1, 1, 7)$ has $\Delta(\hat{d}) = 2$, forcing $\Delta(d) = 4$.)*

---

## 4. Complete Resolution for $k \ge 3$

We generalize the piggy-bank routine of **Section 4.5, Algorithm 2** (pp. 13–14 of `arXiv:2612.34504v1`) to retire two adjacent even target levels $e_1$ and $e_1 + 2$ in ascending order.

### Lemma 2 (Generalized Ascending Piggy-Bank Lemma)
Let $k' \ge 3$, let $e_1 \ge 2$ be even, set $o = e_1 + 1$ and $e_2 = e_1 + 2$, and let $a, b \ge 0$ satisfy $a + b = k' - 1$. Suppose $s \in \mathbb{Z}_{>0}^{k'}$ satisfies $\gcd(s) = 1$ and $\sum_{i=1}^{k'} s_i = a e_1 + o + b e_2$. Then from $s$ one can reach the multiset target $S^* = (e_1^a, o^1, e_2^b)$ in $\mathcal{O}((\sum s_i)\log k' \log(\sum s_i))$ moves without emptying any field.

**Proof.** The sum $N' := a e_1 + o + b e_2$ is odd. Form the ordered sequence of $k' - 2$ even retirement targets consisting of the first $k' - 2$ entries of $(e_1, \dots, e_1, e_2, \dots, e_2)$ ($a$ copies of $e_1$ followed by $b$ copies of $e_2$), leaving final unretired even target $e_{\mathrm{last}} = e_2$ if $b \ge 1$ or $e_1$ if $b = 0$.

Maintain the set of active fields (initially all $k'$). At each round with $m \ge 3$ active fields and current even target $t \in \{e_1, e_2\}$, two invariants hold:
1. The active sum $S_{\mathrm{act}}$ is odd and $\gcd(\text{active}) = 1$: in round $1$ by hypothesis; in subsequent rounds all retired counts are even (keeping $S_{\mathrm{act}}$ odd) while the piggy bank $P$ holds a power of $2$ (forcing $\gcd(\text{active}) = 1$).
2. $S_{\mathrm{act}} \ge m t - 1$: while $t = e_1$, there remain $a' \ge 1$ copies of $e_1$, $b$ copies of $e_1 + 2$, and one $e_1 + 1$ ($a' + b + 1 = m$), so $S_{\mathrm{act}} = m e_1 + 2 b + 1 > m t - 1$; once all $a$ copies of $e_1$ are retired and $t = e_2$, $S_{\mathrm{act}} = (m - 1)e_2 + (e_2 - 1) = m t - 1$.

Execute one round of **Section 4.5, Algorithm 2**:
- Apply Lemma 4.6 (p. 12) to the $m \ge 3$ active fields to obtain an active piggy bank $P$ holding $1$.
- Let $V \ge U$ be the two largest active fields other than $P$. If $s_U < t$, then the other $m - 3$ active fields hold at most $t - 1$ each, so $s_U + s_V \ge (m t - 1) - 1 - (m - 3)(t - 1) = 3t + m - 5 \ge 3t - 2$. Repeatedly move $s_U$ from $V$ to $U$ while $s_U < t$: before each step $s_U \le t - 1$ implies $s_V \ge 2t - 1 > s_U$ (legal, strictly positive); upon exit, $t \le s_U \le 2t - 2$ and $s_V \ge t$. Relabel $U, V$ if needed so $t \le s_U \le s_V$.
- Set $D = s_U - t \ge 0$. If $D \ge 1$, then $s_U = t + D > D$ and $s_V \ge s_U > D - 1$; Lemma 4.3 (p. 10) absorbs $D$ from $U$ with helper $V$ into $P$, setting $s_U = t$ and leaving $P$ a power of $2$. Retire $U$.

After $k' - 2$ rounds, two active fields remain ($P$, a power of $2$, and one other) with odd sum $o + e_{\mathrm{last}}$; Lemma 4.4 (p. 11) brings them to $\{o, e_{\mathrm{last}}\}$ without emptying a field. The move-count analysis follows Section 4.5, Algorithm 2 (pp. 13–14), yielding $\mathcal{O}(N' \log k' \log N')$ moves. $\square$

*(Remark: Ascending order $e_1$ before $e_2$ is essential; for $(2, 2, 3, 4)$ targeting $(2, 3, 4, 2)$ with $e_1 = 2, e_2 = 4$, attempting to retire $t = 4$ first violates the active-sum guard $S_{\mathrm{act}} = 11 < 4 \cdot 4 - 1 = 15$.)*

### Theorem 1 (Exact Minimal Reachable Spread for $k \ge 3$)
Let $k \ge 3$, $d \in \mathbb{Z}_{>0}^k$, $G = \gcd(d)$, $\hat{d} = d / G$, and $\hat{N} = \sum \hat{d}_i = \hat{q} k + \hat{r}$ ($0 \le \hat{r} < k$). Then $\Delta(d) = \Delta^+(d) = G \cdot \delta(\hat{d})$, where $\delta(\hat{d}) = 0$ if $\hat{r} = 0$ and $\operatorname{odd}(\hat{q}) = 1$; $\delta(\hat{d}) = 1$ if $\hat{r} > 0$ and $k_{\mathrm{odd}}(\hat{d}) \ge k_{\mathrm{odd}}(\hat{T})$; and $\delta(\hat{d}) = 2$ otherwise.

**Proof.** By Lemma 1 reduce to primitive $\hat{d}$ with $\hat{m} := k_{\mathrm{odd}}(\hat{d}) \ge 1$ and fair state $\hat{T}$.
1. **Fair cases and lower bound $\Delta(\hat{d}) \ge 2$**: By Theorems 1–2 of `arXiv:2612.34504v1`, $\hat{d}$ reaches $\hat{T}$ (without emptying any field) precisely in the first two cases, giving $\Delta(\hat{d}) = \Delta^+(\hat{d}) \in \{0, 1\}$. When $\hat{d}$ cannot reach $\hat{T}$, any reachable $s \in \mathbb{Z}_{\ge 0}^k$ with $\max(s) - \min(s) \le 1$ cannot contain $0$ (otherwise $\sum s_i \le k - 1 < \hat{N}$) and must therefore be a permutation of $\hat{T}$, contradiction; hence $\Delta^+(\hat{d}) \ge \Delta(\hat{d}) \ge 2$.
2. **Quotient floor $\hat{q} \ge 2$**: For unreachable $\hat{d}$, $\hat{N} \ge \hat{m} + 2(k - \hat{m}) = 2k - \hat{m}$. If $\hat{q} = 1$, either $\hat{r} = 0$ ($\hat{d} = \hat{T}$) or $\hat{r} > 0$ ($k + \hat{r} \ge 2k - \hat{m} \implies \hat{m} \ge k - \hat{r} = k_{\mathrm{odd}}(\hat{T})$), contradicting unreachability. Thus $\hat{q} \ge 2$ (so odd $\hat{q} \ge 3$, and even $\hat{q}$ with $\hat{r} = 0$ has $\operatorname{odd}(\hat{q}) > 1 \implies \hat{q} \ge 6$).
3. **Odd $\hat{N}$ ($\Delta^+(\hat{d}) \le 2$)**: Target $S^* = (e_1^a, o^1, e_2^b)$ ($a, b \ge 1$, $a + b = k - 1$):
   - *Subcase A1 ($\hat{q}$ even)*: $\hat{r}$ is odd and $\hat{r} = k_{\mathrm{odd}}(\hat{T}) > \hat{m} \ge 1$, so $3 \le \hat{r} \le k - 1$. Set $e_1 = \hat{q} \ge 2$, $b = (\hat{r} - 1)/2 \ge 1$, $a = k - 1 - b \ge 1$; sum is $k\hat{q} + 2b + 1 = \hat{N}$.
   - *Subcase A2 ($\hat{q}$ odd)*: $\hat{q} \ge 3$ and $k - \hat{r} \ge 3$ is odd. Set $e_1 = \hat{q} - 1 \ge 2$, $a = (k - 1 - \hat{r})/2 \ge 1$, $b = (k - 1 + \hat{r})/2 \ge 1$; sum is $k\hat{q} + b - a = \hat{N}$.
   Lemma 2 reaches $S^*$ strictly positively in $\mathcal{O}(\hat{N}\log k \log \hat{N})$ moves.
4. **Even $\hat{N}$ ($\Delta^+(\hat{d}) \le 2$)**: Here $\hat{m} \ge 2$ is even.
   - *Phase 0*: If $\hat{m} = k$ (so $k \ge 4$ is even and entries are not all equal), one move between distinct odd coordinates $x < y$ yields $(2x, y - x)$, creating two positive even fields while retaining $k - 2 \ge 2$ odd fields and $\gcd = 1$.
   - *Phase 1*: Apply Lemma 4.7 (Section 4.6, p. 14) to create a field $Z = 2$ without emptying any field or changing $k_{\mathrm{odd}}$.
   - *Phase 2*: Pick distinct odd fields $P_1, Y$ and set odd retirement target $o_1$ and remaining $(k - 1)$-target $S_{\mathrm{rem}}$:
     - *B1 ($\hat{q}$ even, $\hat{r} = 0$, $\hat{q} \ge 6$)*: $o_1 = \hat{q} + 1$, $S_{\mathrm{rem}} = ((\hat{q}-1)^1, \hat{q}^{k-2})$.
     - *B2 ($\hat{q}$ even, $\hat{r} > 0$, $4 \le \hat{r} \le k - 1$, $k \ge 5$)*: $o_1 = \hat{q} + 1$, $S_{\mathrm{rem}} = (\hat{q}^{k-1-\hat{r}/2}, (\hat{q}+1)^1, (\hat{q}+2)^{(\hat{r}-2)/2})$.
     - *B3 ($\hat{q}$ odd, $\hat{q} \ge 3$, $k - \hat{r} \ge 4$ even, $k \ge 4$)*: $o_1 = \hat{q}$, $S_{\mathrm{rem}} = ((\hat{q}-1)^{(k-2-\hat{r})/2}, \hat{q}^1, (\hat{q}+1)^{(k-2+\hat{r})/2})$.
     While $s_{P_1} > o_1$, use Lemma 4.5 (cup $Z = 2$) to move $2$ from $P_1$ to $Y$. While $s_{P_1} < o_1$, use $Z = 2$ to move $2$ from any donor $F \notin \{Z, P_1\}$ holding $\ge 3$ to $P_1$; a donor exists because otherwise $\hat{N} \le (o_1 - 2) + 2(k - 1) = o_1 + 2k - 4$, contradicting $\hat{N} - (o_1 + 2k - 4) = (k-1)(\hat{q}-2) + 1 \ge 9$ (B1), $(k-1)(\hat{q}-2) + \hat{r} + 1 \ge 5$ (B2), and $(k-1)(\hat{q}-2) + \hat{r} + 2 \ge 5$ (B3).
   - *Phase 3*: Retire $P_1 = o_1$. The remaining $k - 1$ active fields have odd sum $\hat{N} - o_1$ and $\gcd = 1$ (odd divisor of $s_Z = 2$). For B1 with $k = 3$, Lemma 4.4 finishes $\{Z, Y\}$ to $\{\hat{q}-1, \hat{q}\}$; for B1 with $k \ge 4$, Section 4.5 Algorithm 2 (equivalently Lemma 2 with $e_1 = \hat{q}-2, a = 0, b = k - 2, o = \hat{q}-1$) reaches $S_{\mathrm{rem}}$; for B2 and B3, Lemma 2 reaches $S_{\mathrm{rem}}$. Total moves $\mathcal{O}(\hat{N}^2 \log \hat{N})$ (from Lemma 4.7 plus $\mathcal{O}(\hat{N})$ cup transfers). Thus $\Delta(\hat{d}) = \Delta^+(\hat{d}) = 2$. $\square$

---

## 5. Complete Unified Resolution for $k = 2$

### Theorem 2 (Exact Minimal Reachable Spread for $k = 2$)
Let $d = (x, y) \in \mathbb{Z}_{>0}^2$ with $G = \gcd(x, y)$, $\hat{x} = x / G$, and $\hat{N} = (x + y)/G = 2^e M$ ($e \ge 0$, $M$ odd). Then
$$\Delta(d) = \Delta^+(d) = \begin{cases} 0 & \text{if } M = 1, \\ G \cdot \min\Bigl(\bigl\{|\hat{N} - 2(2^t \hat{x} \bmod \hat{N})| : 0 \le t < e\bigr\} \cup \bigl\{2^e |M - 2(2^j \hat{x} \bmod M)| : 0 \le j < \operatorname{ord}_M(2)\bigr\}\Bigr) & \text{if } M > 1. \end{cases}$$

**Proof.** By Lemma 1 reduce to primitive $\hat{d} = (\hat{x}, \hat{N} - \hat{x})$ ($\gcd(\hat{x}, \hat{N}) = 1$). From any unequal positive state $(r, \hat{N} - r)$, the unique doubling move sends the first coordinate to $(2r) \bmod \hat{N}$ ($2r$ if $2r < \hat{N}$; $2r - \hat{N}$ if $2r > \hat{N}$), yielding the directed sequence $r_t = (2^t \hat{x}) \bmod \hat{N}$ until $r_t \in \{0, \hat{N}/2\}$. If $M = 1$ ($e \ge 1$), $\hat{x}$ is odd and $r_{e-1} = \hat{N}/2$, reaching $(\hat{N}/2, \hat{N}/2)$ with spread $0$ (subsequent emptying cannot improve $0$). If $M > 1$, $M \nmid 2^t \hat{x}$ for all $t \ge 0$, so $r_t \notin \{0, \hat{N}/2\}$ forever and every reachable state is strictly positive ($\Delta = \Delta^+$). For $0 \le t < e$, $v_2(r_t) = t$ yields distinct pre-periodic tail states with spreads $|\hat{N} - 2 r_t|$; for $t = e + j$ ($j \ge 0$), $r_{e+j} = 2^e (2^j \hat{x} \bmod M)$ traverses a pure cycle of length $\operatorname{ord}_M(2)$ with spreads $2^e |M - 2(2^j \hat{x} \bmod M)|$. Taking the minimum over the nonempty union of tail and cycle spreads and scaling by $G$ proves the theorem. $\square$

*(Examples: $d = (3, 14)$ has $e = 0, M = 17$, empty tail set, cycle $\{3, 6, 12, 7, 14, 11, 5, 10\}$, $\Delta = 3$; $d = (5, 7)$ has $e = 2, M = 3$, tail spreads $\{2, 8\}$, cycle spread $\{4\}$, showing the pre-periodic tail strictly beats the periodic cycle with $\Delta(5, 7) = 2$.)*

---

## 6. Extremal Worst-Case Spread for $k \ge 3$

### Theorem 3 (Worst-Case Minimal Reachable Spread)
For every $k \ge 3$ and $N \ge k$,
$$\Delta_{\max}(N, k) := \max_{\substack{d \in \mathbb{Z}_{>0}^k \\ \sum d_i = N}} \Delta(d) = \max_{\substack{G \mid N \\ G \le \lfloor N/k \rfloor}} G \cdot \delta_{\max}(N/G, k),$$
where for $M = qk + r \ge k$ ($0 \le r < k$), the primitive maximum $\delta_{\max}(M, k)$ equals:
- $0$ if $r = 0$ and $\operatorname{odd}(q) = 1$;
- $2$ if $r = 0$ and $\operatorname{odd}(q) > 1$ (witness $(1, \dots, 1, M - k + 1)$);
- $1$ if $r > 0$ and ($q = 1$, or $M$ odd with $k_{\mathrm{odd}}(T) = 1$, or $M$ even with $k_{\mathrm{odd}}(T) = 2$);
- $2$ otherwise (witness $(2, \dots, 2, M - 2k + 2)$ when $M$ is odd; $(1, 2, \dots, 2, M - 2k + 3)$ when $M$ is even).

**Proof.** The feasible full-GCD layers are precisely $G \mid N$ with $G \le \lfloor N/k \rfloor$, each realized by $G\hat{d}$ for primitive $\hat{d}$ summing to $M = N/G$. By Theorem 1, every case of $\delta_{\max}(M, k)$ is exact: in the last branch, $M$ odd with $k_{\mathrm{odd}}(T) \ge 3$ gives $M - 2k + 2 \ge 3$ odd ($\gcd = 1$, $k_{\mathrm{odd}} = 1 < k_{\mathrm{odd}}(T)$), and $M$ even with $k_{\mathrm{odd}}(T) \ge 4$ gives $M - 2k + 3 \ge 5$ odd ($\gcd = 1$, $k_{\mathrm{odd}} = 2 < k_{\mathrm{odd}}(T)$). $\square$

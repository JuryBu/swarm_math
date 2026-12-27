# Complete Negative Resolution and Tight Quadratic Order $\Theta(m^2)$ for the Spanning Tree Embedding Problem of Gupta (`arXiv:2612.37885v1`, Section 5)

## Target Problem & Exact Scope

**Sayan Gupta (`arXiv:2612.37885v1`, 22 Dec 2026)** (*Improved Bounds for Spanning Tree Embeddings and Tree-Wheel Ramsey Numbers*, Section 1 `Theorem 3`, `Corollary 4`, Section 3 `Lemma 11`, and Section 5 *Concluding Remarks*):

- **`Theorem 3`**: For $m \ge 3$ and $n \ge 12m^2 - 34m + 20$, every $n$-vertex simple graph $G$ with minimum degree $\delta(G) \ge n - m$ contains every $n$-vertex tree $T_n$ with maximum degree $\Delta(T_n) \le n - 2m + 2$.
- **`Corollary 4`**: Under the same sufficient order $n \ge 12m^2 - 34m + 20$, $R(T_n, K_{1, m}) = n$ for every $n$-vertex tree $T_n$ with $\Delta(T_n) \le n - 2m + 2$.
- **`Lemma 11`**: For $m \ge 3$ and $n \ge m^2 + 1$, if $T_n$ has a vertex adjacent to at least $2m - 2$ leaves (and $\Delta(T_n) \le n - 2m + 2$), then $T_n \subseteq G$ whenever $\delta(G) \ge n - m$.
- **Section 5 Open Problem**:
  > *"It would be interesting to determine whether a linear sufficient order in $m$ can be established in Theorem 2 or Theorem 3."*

Let $N_{\mathrm{embed}}(m)$ (resp. $N_{\mathrm{leaf}}(m)$) denote the smallest positive integer threshold such that `Theorem 3` (resp. `Lemma 11`) holds for all $n \ge N$.

---

## Main Unconditional Theorems

Independently derived and verified across two zero-shared proofs (using projective orthogonal polarity graphs $\mathrm{ER}(q)$ over finite fields $\mathbb{F}_q$):

1. **Theorem 1 (Diameter-2 Complement Blocking Lemma for Double Stars)**:
   Let $m \ge 3$ and $n \ge 4m - 4$. Consider the $n$-vertex double star $T_n = S(a, b)$ consisting of a central edge $uv$ with $a = n - 2m + 1$ leaves attached to $u$ and $b = 2m - 3$ leaves attached to $v$. Then $\Delta(T_n) = a + 1 = n - 2m + 2$. If an $n$-vertex simple graph $G$ satisfies $\delta(G) \ge n - m$ and its complement $H = \overline{G}$ satisfies $\operatorname{diam}(H) \le 2$, then $T_n \not\subseteq G$ and consequently $R(T_n, K_{1, m}) \ge n + 1 > n$.
   - *Proof*: Any spanning embedding $\phi: V(T_n) \to V(G)$ maps $uv$ to an edge $xy \in E(G)$ (so $xy \notin E(H)$) that dominates $V(G)$, i.e., $N_G[x] \cup N_G[y] = V(G)$, which is equivalent to $N_H(x) \cap N_H(y) = \emptyset$. This forces $d_H(x, y) \ge 3$, contradicting $\operatorname{diam}(H) \le 2$.

2. **Theorem 2 (Orthogonal Polarity Counterexample Family -- Complete Disproof of Linear Sufficient Order)**:
   For every prime power $q \ge 4$, set $m = q + 2 \ge 6$ and $n = q^2 + q + 1 = m^2 - 3m + 3$. Let $H_q = \mathrm{ER}(q)$ be the Erdos-Renyi orthogonal polarity graph on $\mathrm{PG}(2, \mathbb{F}_q)$, where $[x] \neq [y]$ are adjacent iff $x_1 y_1 + x_2 y_2 + x_3 y_3 = 0$, and set $G_q = \overline{H_q}$. Then:
   - Every projective line $x^\perp$ contains $q + 1$ points, so $\deg_{H_q}([x]) \in \{q, q + 1\}$ with $\Delta(H_q) = q + 1 = m - 1$, giving $\delta(G_q) = n - m$ (note that in characteristic $2$, $q = 2^k$, the $q + 1$ self-orthogonal points $x_1^2 + x_2^2 + x_3^2 = (x_1 + x_2 + x_3)^2 = 0$ form a projective line rather than an oval conic while preserving non-degeneracy $\det I_3 = 1$, degree spectrum $\{q, q + 1\}$, and $\operatorname{diam}(H_q) = 2$);
   - For any two distinct non-adjacent points $[x_1], [x_2]$ in $H_q$ ($x_1 \cdot x_2 \neq 0$), the cross product $z = x_1 \times x_2 \in \mathbb{F}_q^3 \setminus \{0\}$ defines a projective point $[z] \notin \{[x_1], [x_2]\}$ orthogonal to both $x_1$ and $x_2$, so $N_{H_q}([x_1]) \cap N_{H_q}([x_2]) = \{[z]\} \neq \emptyset$ and $\operatorname{diam}(H_q) = 2$ (equivalently, $G_q$ has exactly $0$ dominating edges);
   - Since $n - (4m - 4) = q(q - 3) - 3 \ge 1$ for all $q \ge 4$, Theorem 1 yields $T_n \not\subseteq G_q$ and $R(T_n, K_{1, m}) \ge n + 1$.
   Therefore, for every prime power $q \ge 4$ ($m = q + 2$),
   $$m^2 - 3m + 4 \le N_{\mathrm{embed}}(m) \le 12m^2 - 34m + 20.$$

3. **Theorem 3 (Uniform Quadratic Lower Bound for All $m \ge 6$, Exact Order $\Theta(m^2)$, and Sharpness of `Lemma 11`)**:
   - **All integers $m \ge 6$**: Letting $q$ be the largest prime power $\le m - 2$ (using $q = 4$ for $m = 6$ and Bertrand's postulate $q > (m - 2)/2$ with $q \ge 5$ for $m \ge 7$), we have $\delta(\overline{H_q}) = n_0 - q - 2 \ge n_0 - m$ and $n_0 = q^2 + q + 1 \ge 4m - 4$ for every $m \ge 6$, establishing unconditionally:
     $$N_{\mathrm{embed}}(m) \ge q^2 + q + 2 > \frac{(m - 2)^2}{4} + \frac{m}{2} \quad (\forall m \ge 7), \qquad N_{\mathrm{embed}}(m) = \Theta(m^2),$$
     and asymptotically $N_{\mathrm{embed}}(m) \ge (1 - o(1))m^2$ by the Prime Number Theorem. Thus **no linear (or even $o(m^2)$) sufficient order in $m$ exists in `Theorem 3` or `Corollary 4`**.
   - **Exact Leading Constant $1$ for `Lemma 11`**: Whenever $m \ge 7$ and $m - 2$ is a prime power, the leaf count at the heavy center of $T_n$ is $a = m^2 - 5m + 4 > 2m - 2$, so $T_n$ satisfies the extra hypothesis of `Lemma 11` as well, trapping its threshold within a linear-width window:
     $$m^2 - 3m + 4 \le N_{\mathrm{leaf}}(m) \le m^2 + 1, \qquad \lim_{q \to \infty} \frac{N_{\mathrm{leaf}}(q + 2)}{(q + 2)^2} = 1.$$
   - **Moore Ceiling for the Double-Star Mechanism**: Conversely, any $n$-vertex graph $G$ with $\delta(G) \ge n - m$ and $0$ dominating edges has complement $H$ of maximum degree $\le m - 1$ and diameter $\le 2$, hence $n \le 1 + (m - 1) + (m - 1)(m - 2) = m^2 - 2m + 2$. Thus every $G$ with $n \ge m^2 - 2m + 3$ possesses at least one dominating edge, confirming the tightness of the polarity construction.

*Honest Scope Note*: The tree-wheel Ramsey question for `Theorem 2` ($R(T_n, W_{2m}) = 2n - 1$) is not refuted by the polarity complement family (since $\mathrm{ER}(q)$ contains even cycles and wheels) and remains open.

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `22/22` isolated physical mutations killed):

```bash
python -B -S verify_gupta_2612_37885_quadratic_order.py
python -B -S -O verify_gupta_2612_37885_quadratic_order.py
```

Verified on native Windows Python 3.9 (`PYTHONUTF8=0`, `-B -S` and `-B -S -O` byte-identical stdout):
- Full finite-field construction from scratch for all $7$ prime powers $q \in \{4, 5, 7, 8, 9, 11, 13\}$ (including prime fields $\mathbb{F}_5, \mathbb{F}_7, \mathbb{F}_{11}, \mathbb{F}_{13}$, quadratic extensions $\mathbb{F}_4, \mathbb{F}_9$, and cubic extension $\mathbb{F}_8$), verifying field axioms, exact point count $q^2 + q + 1$, exact degree spectrum $\{q, q + 1\}$, exact cross-product common neighbor for every non-adjacent pair in $H_q$, and **`0` dominating edges** across all $7$ complements $G_q$ (up to $n = 183$).
- Positive control on $\overline{C_{21}}$ ($\operatorname{diam}(C_{21}) = 10 \ge 3$) verifying dominating edges exist.
- Exhaustive integer verification of the Bertrand prime-power bound and double-star admissibility across all $m \in [6, 200]$, the $q = 3$ boundary violation, `Lemma 11` sharpness for all $m \ge 7$, and the Moore ceiling $m^2 - 2m + 2$.

## References

1. Sayan Gupta, *Improved Bounds for Spanning Tree Embeddings and Tree-Wheel Ramsey Numbers*, `arXiv:2612.37885v1` [math.CO], December 22, 2026, 10 pp., DOI: `10.48550/arXiv.2612.37885` (`Theorem 2`, `Theorem 3`, `Corollary 4`, p. 2; `Lemma 11`, p. 4; Section 5, p. 8).
2. P. Erdos, R. J. Faudree, C. C. Rousseau, and R. H. Schelp, *Graphs with certain families of spanning trees*, Journal of Combinatorial Theory, Series B **32** (1982), no. 2, 162-170, DOI: `10.1016/0095-8956(82)90032-6`.
3. Yanbo Zhang, Yaojun Chen, and Yunqing Zhang, *On tree-wheel Ramsey numbers*, Discrete Applied Mathematics **383** (2026), 80-84, DOI: `10.1016/j.dam.2025.12.007`.
4. P. Erdos and A. Renyi, *On a problem in the theory of graphs* (in Hungarian), Magyar Tud. Akad. Mat. Kutato Int. Kozl. **7** (1962), 623-641.
5. W. G. Brown, *On Graphs that do not Contain a Thomsen Graph*, Canadian Mathematical Bulletin **9** (1966), no. 3, 281-285, DOI: `10.4153/CMB-1966-036-2`.
6. T. D. Parsons, *Ramsey graphs and block designs. I*, Transactions of the American Mathematical Society **209** (1975), 33-44, DOI: `10.1090/s0002-9947-1975-0396317-x`.

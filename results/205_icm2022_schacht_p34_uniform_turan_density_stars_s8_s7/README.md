# Exact Uniform Turan Densities for 3-Uniform Stars S_8 and S_7 (ICM 2022 Mathias Schacht Problem 3.4)

- **Target problem**: Mathias Schacht, *Restricted problems in extremal combinatorics*, in *Proceedings of the International Congress of Mathematicians 2022*, Vol. 6, EMS Press (2023), pp. 4646--4658 (Problem 3.4, p. 4650; see also Problem 4.3(ii), p. 4653), doi:10.4171/ICM2022/193: determine the uniform Turan density $\pi_{\therefore}(S_k)$ of the $k$-star $S_k$ (a $3$-uniform hypergraph consisting of a center vertex and $k$ leaves, with all $\binom{k}{2}$ edges containing the center and two leaves).
- **Prior frontier**: Christian Reiher, Vojtech Rodl, and Mathias Schacht (*J. Eur. Math. Soc.* **20** (2018), 1139--1159) gave a palette construction showing $\pi_{\therefore}(S_k) \ge (k^2 - 5k + 7)/(k - 1)^2$ for all $k \ge 3$ and proved equality for $k = 3$. Ander Lamaison (`arXiv:2408.09643v1`, Theorem 1.1) reduced $\pi_{\therefore}(F)$ to the supremum density of $F$-free palettes, Ander Lamaison and Zihao Wu (`arXiv:2409.03699v1`) proved optimality for $k \ge 48$, and Hao Lin and Wenling Zhou (`arXiv:2510.12576v2`, Theorem 1.2 & Conjecture 5.1) proved $\pi_{\therefore}(S_k) = (k^2 - 5k + 7)/(k - 1)^2$ for all $k \ge 9$, leaving $k \in \{4, 5, 6, 7, 8\}$ open. (Because the lower-bound palette is also $(\vec{\therefore})$-uniformly dense and $\pi_{\vec{\therefore}}(S_k) \le \pi_{\therefore}(S_k)$, our exact upper bounds for $k = 8$ and $k = 7$ simultaneously give $\pi_{\vec{\therefore}}(S_8) = 31/49$ and $\pi_{\vec{\therefore}}(S_7) = 7/12$ in Problem 4.3(ii).)
- **Status & honest scope**:
  - **Unconditional exact resolution of the two highest open cases $k = 8$ and $k = 7$**:
    $$\pi_{\therefore}(S_8) = \frac{31}{49}, \qquad \pi_{\therefore}(S_7) = \frac{7}{12}.$$
  - **Caveats**: This proof certifies $S_8$ and $S_7$ only; it does not resolve $S_4, S_5$, or $S_6$, and does not claim resolution of the entire ICM problem.

## Proof Overview

1. **Positive-support KKT reprojection**: Suppose for contradiction that an $S_k$-free palette has density $> L_k = (n^2 - 3n + 3)/n^2$ where $n = k - 1$. Maximizing the homogeneous cubic weight polynomial over the compact simplex yields a maximum $\Lambda > L_k$ supported on $C' \subseteq C$. Reprojecting the six directed relations strictly from induced triples $A' = A \cap (C')^3$ (so zero-weight colors cannot fabricate phantom projections) and applying interior KKT perturbations $e_u - e_v$ together with Euler's homogeneous identity gives
   $$W_1(v) + W_2(v) + W_3(v) = 3\Lambda > 3 L_k \qquad (\forall v \in C'),$$
   while $S_k$-freeness forbids adjacent equal colors $(v, v, b)$ and $(b, v, v)$ (non-adjacent $(v, b, v)$ remains allowed and counted with exact multiplicity).
2. **Real-weighted exponential clock reciprocal lemma**: On any loopless digraph (allowing anti-parallel arcs) with positive vertex weights summing to $1$ and no transitive tournament subgraph $T_{n+1}$ (subgraph, not induced), independently draw exponential clocks $X_u \sim \mathrm{Exp}(z_u)$ and pre-select each vertex's heavier side $N_v$ of mass $\mu_v$. Inserting selected vertices (those ringing first outside $N_v$) to the front/back of a linear order constructs a transitive tournament subgraph, giving $\sum_v z_v/(1 - \mu_v) \le n$ directly for real weights without rational approximation. Applying this to the $23$-layer, $12$-layer, and $13$-coupled doubled digraph yields
   $$\mathbb{E}[(1 - x)^{-1}] \le n, \qquad \mathbb{E}[(1 - y)^{-1}] \le n, \qquad \mathbb{E}[(2 - y - s)^{-1} + (2 - x - t)^{-1}] \le n.$$
3. **Missing-pair inclusion-exclusion & per-box three-position deficit splitting**: Sampling three colors i.i.d. from $w$ gives $\Lambda \le 1 + \mathbb{E}[F]$ with $F = f(a, s) + f(b, c) + f(d, t)$ and $f(u, v) = uv - (u + v)/2$. Using $W_3 \le \min(r, xs)$, $W_2 \le xy$, $W_1 \le \min(r, yt)$ where $r = 1 - 1/n$, every box $[i, I] \times [j, J] \times [p, P] \times [q, T]$ has excess $D = U + V + W - 3L_k$ (empty if $D < 0$), forcing box-dependent lower floors $as \ge (U - D)_+$, $bc \ge (V - D)_+$, $dt \ge (W - D)_+$ that eliminate the global-floor failure point $(6/7, 1/5, 1, 1/4)$ of the earlier Lin--Zhou envelope.
4. **Normal-box bounds & tangent-point exact quadratic completion**: Setting $h = (n - 2)/(2n)$, $A = h/n^2$, $B = 4A$, $G = (6n - 9)/n^2$, and $R(x, y, s, t) = A/(1 - x) + A/(1 - y) + B/(2 - y - s) + B/(2 - x - t) - G$, exact Taylor expansion around $(r, r, r, r)$ gives
   $$R - f(x, s) - f(x, y) - f(y, t) = h\!\left(\frac{u^2}{1 - x} + \frac{v^2}{1 - y} + \frac{H^2}{2 - y - s} + \frac{J'^2}{2 - x - t}\right) - uH - vJ' + uv,$$
   where $u = x - r, v = y - r, H = y + s - 2r, J' = x + t - 2r$. Completing squares on $H$ and $J'$ leaves at least $(u + v)^2/2 \ge 0$ whenever $i, j, p, q \ge 1/2$, $f(i, j) \ge g^+(m_2)$, and $4h^2 \ge \max((1 - i)(2 - j - p + 2h), (1 - j)(2 - i - q + 2h))$. Every positive-support point satisfies $x, y \le 1 - w_v < 1$, avoiding boundary singularities pointwise.
5. **Exact zero-floating-point rational closed-box partition**: Pure integer/Fraction dyadic bisection covers $[0, 1]^4$ completely with zero unresolved boxes:
   - **$k = 8$ ($n = 7, L = 31/49$)**: `1,325` leaves (`199` Empty, `1,090` Normal, `36` Tangent), `1,324` internal splits, max depth `22`, exact total volume `1`.
   - **$k = 7$ ($n = 6, L = 7/12$)**: `14,077` leaves (`984` Empty, `12,625` Normal, `468` Tangent), `14,076` internal splits, max depth `30`, exact total volume `1`.

## Independent Verification

Run with Python 3.9+ (pure standard library, zero floating-point arithmetic, offline):

```sh
python -B -S verify_schacht_p34_s8_s7.py
python -B -S -O verify_schacht_p34_s8_s7.py
```

Verified byte-identically in both `-B -S` and `-B -S -O` modes on native Windows CPython 3.9 (`rc = 0`, `stderr = 0 B`, `stdout = 288 B`, `SHA-256 = 47f6b29072ed8a5edc5e8854bff3c02b4b80a3146db07713b67ef06eadf6538c`): generates the full dyadic partition trees for $k = 8$ and $k = 7$, independently replays every leaf from root integer path coordinates using separate check routines, verifies exact partition volume $1$, verifies the old Lin--Zhou envelope failure point, exhaustively checks the weighted exponential clock law on all $64$ $3$-vertex digraphs, and rejects all $27/27$ physical source-code mutations in both modes.

## Priority & Attribution Note

An external-priority and primary-source bibliography audit as of 2026-12-27 UTC verified zero external collisions on the exact uniform Turan densities $\pi_{\therefore}(S_8) = 31/49$ and $\pi_{\therefore}(S_7) = 7/12$. An earlier version of the target-problem line mislisted the title and pagination of Mathias Schacht's ICM 2022 contribution (conflating it with his 2016 *Annals of Mathematics* paper); the published ICM 2022 chapter is *Restricted problems in extremal combinatorics*, Vol. 6, pp. 4646--4658, Problem 3.4 on p. 4650.

## References

- Mathias Schacht, *Restricted problems in extremal combinatorics*, in *Proceedings of the International Congress of Mathematicians 2022*, Vol. 6, EMS Press (2023), pp. 4646--4658 (Problem 3.4, p. 4650; Problem 4.3(ii), p. 4653), doi:10.4171/ICM2022/193.
- Christian Reiher, Vojtech Rodl, and Mathias Schacht, *On a Turan problem in weakly quasirandom $3$-uniform hypergraphs*, *Journal of the European Mathematical Society (JEMS)* **20** (2018), no. 5, 1139--1159, doi:10.4171/JEMS/784.
- Ander Lamaison, *Palettes determine uniform Turan density*, `arXiv:2408.09643v1` (`2024-08-19`), Theorem 1.1 (p. 4).
- Ander Lamaison and Zihao Wu, *The uniform Turan density of large stars*, `arXiv:2409.03699v1` (`2024-09-05`).
- Hao Lin and Wenling Zhou, *Turan density of stars in uniformly dense hypergraphs*, `arXiv:2510.12576v2` (`2026-05-07`), Theorem 1.2 (p. 2) & Conjecture 5.1 (p. 19).

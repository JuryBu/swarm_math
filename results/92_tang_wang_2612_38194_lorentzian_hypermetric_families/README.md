# Sharp Vertex-Merged Hypermetric Constants and Subvariety Bounds for Tang-Wang (arXiv:2612.38194v1) Conjecture 1.6

## Target Problem & Exact Scope

**Hao Tang and Larry X.W. Wang (`arXiv:2612.38194v1`, submitted 23 Dec 2026), Conjecture 1.6 and Proposition 1.7** (*Sharp optimal bounding constants of bounded ratios for Lorentzian matrices*):

Let $\mathcal{L}_n^+$ denote the cone of entrywise positive real symmetric $n \times n$ Lorentzian matrices (matrices having at most one positive eigenvalue). For an integer vector $h = (h_1, \dots, h_n) \in \mathbb{Z}^n$ with $\sum_{i=1}^n h_i = 1$ and $d(h) := \frac{1}{2}(\sum_{i=1}^n h_i^2 - 1) > 0$, define the hypermetric ratio
$$R_h(P) := \prod_{i=1}^n p_{ii}^{h_i(h_i - 1)/2} \prod_{1 \le i < j \le n} p_{ij}^{h_i h_j}, \qquad C(h) := \sup_{P \in \mathcal{L}_n^+} R_h(P).$$
Conjecture 1.6 asks whether $C(h) \le 2^{d(h)}$ for every hypermetric vector $h$; by Proposition 1.7 and Proposition 4.1 of Tang and Wang, this is equivalent to $C(u_s) = 2^s$ for $u_s = (1^{s+1}, (-1)^s)$ across all $s \ge 1$, or equivalently $\sup \mathcal{F}_s(a, b, q) = 1$ in the Euclidean ball-distance representation
$$\mathcal{F}_s(a, b, q) := \frac{\bigl(\prod_{1 \le i < j \le s} |a_i - a_j|^2\bigr)\bigl(\prod_{k=1}^s q_k\bigr)\bigl(\prod_{1 \le k < l \le s}(|b_k - b_l|^2 + q_k + q_l)\bigr)}{\prod_{i=1}^s \prod_{k=1}^s (|a_i - b_k|^2 + q_k)}.$$

**Exact scope established here** (general non-coinciding, non-collapsed configurations for $s \ge 4$ remain open):
1. **Theorem 1 (Vertex-merged hypermetric family $h = (-s, 1^{s+1})$ for all $s \ge 1$)**:
   $$C\bigl((-s, 1^{s+1})\bigr) = \left(1 + \frac{1}{s}\right)^{\binom{s+1}{2}},$$
   attained on the boundary $\partial \mathcal{L}_{s+2}^+$ by the explicit symmetric matrix $P_*$ ($p_{00} = s$, $p_{0i} = s$, $p_{ii} = 0$, $p_{ij} = s + 1$ for $1 \le i \neq j \le s + 1$) of exact Sylvester inertia $(n_+, n_-, n_0) = (1, s, 1)$, matching $\frac{1}{2} C_B(s + 2)$ in Theorem 1.5 of Tang and Wang.
2. **Theorem 2 (Coinciding-center and collapsed-negative equal-radius subvarieties of Conjecture 1.6)**:
   - On the coinciding-center subvariety $a_i = b_i$ ($1 \le i \le s$, $q_i > 0$), $\mathcal{F}_1(a_1, a_1, q_1) = 1$ and for all $s \ge 2$,
     $$\mathcal{F}_s(a, a, q) = \prod_{1 \le i < j \le s} \left(1 - \frac{q_i q_j}{(|a_i - a_j|^2 + q_i)(|a_i - a_j|^2 + q_j)}\right) < 1.$$
   - On the collapsed-negative equal-radius subvariety $b_1 = \dots = b_s = b$ and $q_1 = \dots = q_s = q > 0$,
     $$\mathcal{F}_s(a, b\mathbf{1}, q\mathbf{1}) \le 2^{-s}\left(1 + \frac{1}{s}\right)^{\binom{s+1}{2}} < 1 \qquad (\forall\, s \ge 2),$$
     with equality $\mathcal{F}_1 = 1$ at $s = 1$, $a_1 = b$.
3. **Remark (Order of light-cone Mobius reduction)**: Sending the $(s+1)$-th positive point to infinity must precede affine-hull centering; at $s = 1$, evaluating $P_{uv} = |x_u - x_v|^2 + q_u + q_v$ on uncentered finite points $(x_1, q_1) = (0, 0)$, $(x_2, q_2) = (2, 0)$, $(x_3, q_3) = (1, 2)$ gives $\frac{1}{2} R_{(1,1,-1)}(P) = \frac{4 \cdot 2}{3 \cdot 3} = \frac{8}{9} < 1$, whereas sending $x_2 \to \infty$ first gives $q_3 / (|x_1 - x_3|^2 + q_3) \to 1$ as $x_1 \to x_3$.

## Priority & Attribution Note

Committed on `2026-12-24T16:55:24Z` (commit `3c2c6fcbb097dcdb9c48eee7aeef47a461501f79`). Note that Theorem 1 specializes the vertex-merged bridge corresponding to half of the constant $C_B(s + 2)$ proved by Tang and Wang (`arXiv:2612.38194v1`, Theorem 1.5) in order to bound the collapsed-negative subvariety of Conjecture 1.6. Subsequent external work registered Conjecture 1.6 as an open numerical search target (`github.com/nahatav/nontheorems`, commit `70deb11b3a04`, `2026-12-26T23:31:32Z`, status `open`) or analyzed Proposition 5.4 on pure clique-web lower bounds (Henry Chan Jung, `10.5281/zenodo.25646351`, `2026-12-26T03:48:44Z`), which is disjoint from the hypermetric families treated here.

## Proof

### Proof of Theorem 1

Let $P \in \mathcal{L}_{s+2}^+$ be indexed by $\{0, 1, \dots, s + 1\}$ with weight vector $h = (-s, 1, \dots, 1)$. By scale and positive diagonal congruence invariance $P \mapsto D P D$ (since $\sum_j h_j = 1$ gives total homogeneity $h_i(h_i - 1) + h_i(1 - h_i) = 0$ in each $d_i > 0$), normalize $p_{00} = s$ and $p_{0i} = s$ for all $1 \le i \le s + 1$. Since $P$ has at most one positive eigenvalue and $p_{00} = s > 0$, the Schur complement
$$S := P_{\{1,\dots,s+1\}} - \frac{1}{s} (s\mathbf{1})(s\mathbf{1})^{\mathsf{T}} = (p_{ij} - s)_{1 \le i, j \le s+1}$$
must be negative semidefinite ($S \preceq 0$). Hence $-S \succeq 0$, so there exist vectors $w_1, \dots, w_{s+1}$ in a Euclidean space satisfying $\langle w_i, w_j \rangle = s - p_{ij}$. In particular $\|w_i\|^2 = s - p_{ii} < s$, so $u_i := w_i / \sqrt{s}$ satisfy $\|u_i\| < 1$, $p_{ij} = s(1 - \langle u_i, u_j \rangle)$, and
$$\sum_{1 \le i < j \le s+1} p_{ij} = \frac{s}{2}\left((s + 1)s + \sum_{i=1}^{s+1} \|u_i\|^2 - \left\|\sum_{i=1}^{s+1} u_i\right\|^2\right) \le \frac{s(s + 1)^2}{2},$$
with equality on $\partial \mathcal{L}_{s+2}^+$ when $\|u_i\| = 1$ ($p_{ii} = 0$) and $\sum u_i = 0$ with $\langle u_i, u_j \rangle = -1/s$ ($p_{ij} = s + 1$). Applying AM-GM across the $\binom{s+1}{2}$ positive entries $p_{ij}$ ($1 \le i < j \le s + 1$) gives
$$R_{(-s, 1^{s+1})}(P) = s^{-\binom{s+1}{2}} \prod_{1 \le i < j \le s+1} p_{ij} \le \left(1 + \frac{1}{s}\right)^{\binom{s+1}{2}}.$$
For the boundary witness $P_*$ ($p_{00} = p_{0i} = s$, $p_{ii} = 0$, $p_{ij} = s + 1$), eliminating index $0$ leaves Schur complement $S_* = J_{s+1} - (s + 1)I_{s+1}$ with eigenvalues $0$ (multiplicity $1$) and $-(s + 1)$ (multiplicity $s$), so $P_*$ has Sylvester inertia $(1, s, 1)$ and $P_* + \varepsilon J_{s+2}$ ($\varepsilon \downarrow 0^+$) approaches the supremum inside $\mathcal{L}_{s+2}^+$.

### Proof of Theorem 2

1. **Coinciding centers ($a_i = b_i$)**: If $a_i = a_j$ for some $i < j$, then $\mathcal{F}_s(a, a, q) = 0 < 1$. When $a_1, \dots, a_s$ are pairwise distinct, the $i = k$ diagonal factors cancel, leaving $1$ for $s = 1$ and for $s \ge 2$ the $\binom{s}{2}$ pair factors ($d_{ij} := |a_i - a_j|^2 > 0$):
   $$\frac{d_{ij}(d_{ij} + q_i + q_j)}{(d_{ij} + q_i)(d_{ij} + q_j)} = 1 - \frac{q_i q_j}{(d_{ij} + q_i)(d_{ij} + q_j)} \in (0, 1).$$
2. **Collapsed negative centers with equal radii ($b_k = b$, $q_k = q > 0$)**: Identifying the $s$ identical rows/columns of weight $-1$ in $u_s = (1^{s+1}, (-1)^s)$ reduces $R_{u_s}(P)$ directly to $R_{(-s, 1^{s+1})}(\widetilde{P})$ on the compressed $(s + 2) \times (s + 2)$ Lorentzian submatrix $\widetilde{P}$. Hence Theorem 1 yields
   $$\mathcal{F}_s(a, b\mathbf{1}, q\mathbf{1}) \le 2^{-s} C\bigl((-s, 1^{s+1})\bigr) = \left(2^{-1} \left(1 + \frac{1}{s}\right)^{(s+1)/2}\right)^s.$$
   For $t > 0$, $\varphi(t) := \frac{t + 1}{2}\ln(1 + 1/t)$ has $\varphi'(t) = \frac{1}{2}(\ln(1 + 1/t) - 1/t) < 0$ and $\varphi(1) = \ln 2$, so $\varphi(s) < \ln 2$ for every $s \ge 2$, proving $2^{-s}(1 + 1/s)^{\binom{s+1}{2}} < 1$. Q.E.D.

## Independent Verification

Run with Python 3.9+ standard library only (zero floating-point operations, zero division operators, dual-mode byte-identical stdout):

```bash
python3 -B -S verify_tang_wang_38194_families.py
python3 -B -S -O verify_tang_wang_38194_families.py
```

The verifier checks the exact rational constants $C((-s, 1^{s+1}))$, strict inequality $2^{-s}C < 1$ for $s \ge 2$ and equality at $s = 1$, Schur-complement eigenstructure across $s = 1 \dots 8$, coinciding-center and block-collapsed configurations, the $8/9$ pre-normalization witness, and `18/18` physical source mutations.

## References

1. Hao Tang and Larry X.W. Wang, *Sharp optimal bounding constants of bounded ratios for Lorentzian matrices*, arXiv:2612.38194v1 [math.CO], submitted 23 December 2026, https://arxiv.org/abs/2612.38194v1.
2. Petter Branden and June Huh, *Lorentzian polynomials*, Annals of Mathematics 192 (2020), no. 3, 821-891.

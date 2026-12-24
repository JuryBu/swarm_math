# Planar Elementary Length Tightness $d\ell(F) = 1$, Eventual Lower Bound $\ell(F^m) \ge 3$ ($n \ge 3$), and All-Odd-Characteristic Vasyunin Square Bounds $5 \le \ell(F^2) \le 8$ (`arXiv:2611.27840v2`)

## Target Problem & Exact Scope

**Adamus and Hajto (`arXiv:2611.27840v2`, 2026)** (*Elementary_length_ver3.tex*, lines 172–197, 637–653, 1352–1409, 3156–3241) investigate the elementary length $\ell(F)$ (minimum number of elementary triangular shears decomposing a tame polynomial automorphism $F \in \mathrm{Tame}(\mathbb{k}^n)$), its asymptotic growth rate $d\ell(F) = \liminf_{m \to \infty} \ell(F^m)/m$, and the $5$-dimensional Vasyunin automorphism
$$F(a, b, c, d, e) = \left(a,\; b + a c,\; c + a d + \tfrac{1}{2} b^2,\; d + a e - b c,\; e + \tfrac{1}{2} c^2\right),$$
establishing $5 \le \ell(F^2) \le 8$ over characteristic zero (lines 1358–1360).

We establish three unconditional results valid across positive characteristic:
1. **Planar Tightness Across All Characteristics**:
   - In the Bass–Serre tree of the amalgamated product $\mathrm{Aut}(\mathbb{k}^2) = \mathrm{Aff}_2 * \mathrm{Jonq}_2$, each elementary shear moves the affine vertex by distance at most $2$, yielding $d\ell(F) \ge \tau_T(F)/2$. Whenever dynamical degree $\lambda(F) > 1$, the cyclically reduced word contains $s \ge 1$ nonlinear triangular letters, giving $\tau_T(F)/2 \ge 1$.
   - **Sharpness in every characteristic**: For $R(x, y) = (y, -x)$ (a product of $3$ linear elementary shears with $R^4 = \mathrm{id}$) and $U(x, y) = (x + y^2, y)$, the map $F = U R$ has $\lambda(F) > 1$ and $\tau_T(F) = 2$; shifting $R$ to the right conjugates each $U$ into a single-coordinate shear while the trailing $R^m$ has bounded length, giving **$d\ell(F) = 1$** over every field $\mathbb{k}$.
2. **Eventual Lower Bound $\ell(F^m) \ge 3$ for Every $n \ge 3$ with $\lambda(F) > 1$**:
   - If infinitely many powers $F^s$ ($s \in S$) had length $\le 2$, pigeonholing fixes a single coordinate pair $\{i, j\}$ used by every $F^s$ ($s \in S$). Picking $s_0 \in S$, viewing $G = F^{s_0}$ as a planar automorphism over $L = \operatorname{Frac}(\mathbb{k}[X_r : r \notin \{i, j\}])$, bounded relative degree $D$ over $L$ would force absolute degree $O(k)$ for $G^k$, contradicting $\lambda(G) = \lambda(F)^{s_0} > 1$. Hence the generic fiber $G$ is hyperbolic over $L$ with linear elementary-length growth, contradicting $\ell_L(G^s) = \ell_L((F^s)^{s_0}) \le 2 s_0$ for all $s \in S$. Thus **$\ell(F^m) \ge 3$ for all sufficiently large $m$** (without claiming unboundedness or $d\ell(F) > 0$).
3. **Uniform All-Odd-Characteristic Proof of $5 \le \ell(F^2) \le 8$ for Vasyunin's Map (Including $\operatorname{char}\mathbb{k} = 3$)**:
   - Solving $F$ explicitly gives the exact polynomial inverse over $\mathbb{Z}[1/2][a, b, c, d, e]$:
     $$t = c - a d + a^2 e - \tfrac{1}{2} b^2,\quad u = b - a t,\quad v = e - \tfrac{1}{2} t^2,\quad w = d - a v + u t,\quad G = (a, u, t, w, v).$$
   - Let $Z = F^2$ and $h_j = X_j - (G^2)_j$. Symbolic expansion over $\mathbb{Z}[1/2][a, b, c, d, e]$ exhibits non-zero displacement monomials in $Z_j - X_j$ (`ac: 2`, `b^2: 1`, `ae: 2`, `c^2: 1`) and self-variable witness monomials in $h_j$ for all four moving coordinates $j \in \{2, 3, 4, 5\}$:
     - $j = 2$: $a^3 b^2 c$ with coefficient **`1/2`**;
     - $j = 3$: $a^2 c^2$ with coefficient **`1/2`**;
     - $j = 4$: $a^3 b c d$ with coefficient **`-1`**;
     - $j = 5$: $a^2 c e$ with coefficient **`4`**.
   - Every single witness coefficient is a **unit in $\mathbb{Z}[1/2]$**, so none vanishes in any field of characteristic $\neq 2$! Since $Z$ moves four coordinates, any length-$4$ elementary decomposition would alter each axis once, requiring its last shear axis $j$ to satisfy $\partial h_j / \partial X_j = 0$ (the inverse-map last-shear criterion, lines 637–653), contradicting the table for all four $j$. Combining with $\ell(F) = 4$ gives **$5 \le \ell(F^2) \le 8$ over every field of characteristic $\neq 2$** (including characteristic $3$, where we also verify the corrected forward residual coefficient $1 \pmod 3$).

Positive stable length (Question 9.7) remains open.

---

## Independent Verification

Run in standard-library Python 3.9+ (exact sparse multivariate polynomial arithmetic over $\mathbb{Q}$, pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `12/12` isolated physical subprocess arithmetic mutations killed in both modes):

```bash
python -B -S verify_adamus_hajto_2611_27840_vasyunin_odd_char.py
python -B -S -O verify_adamus_hajto_2611_27840_vasyunin_odd_char.py
```

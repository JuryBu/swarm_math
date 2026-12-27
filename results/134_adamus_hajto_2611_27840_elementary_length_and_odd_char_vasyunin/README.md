# Planar Elementary Length Tightness $d\ell(F) = 1$, Eventual Lower Bound $\ell(F^m) \ge 3$ ($n \ge 3$), and All-Odd-Characteristic Vasyunin Square Bounds $5 \le \ell(F^2) \le 8$ (`arXiv:2611.27840v2`)

## Target Problem & Exact Scope

This directory addresses Question 9.7 (p. 43) and sharpens Remark 9.5 (p. 42) of **Elzbieta Adamus and Zbigniew Hajto**, *Elementary length of polynomial automorphisms in dimension at least three* (`arXiv:2611.27840v2`, 2026; *Elementary_length_ver3.tex*, lines 172-197, 637-653, 1352-1409, 3156-3241), who investigate the elementary length $\ell(F)$ (minimum number of elementary triangular shears decomposing a tame polynomial automorphism $F \in \mathrm{Tame}(\mathbb{k}^n)$), its asymptotic growth rate $d\ell(F) = \liminf_{m \to \infty} \ell(F^m)/m$, and the $5$-dimensional Vasyunin automorphism
$$F(a, b, c, d, e) = \left(a,\; b + a c,\; c + a d + \tfrac{1}{2} b^2,\; d + a e - b c,\; e + \tfrac{1}{2} c^2\right),$$
establishing $5 \le \ell(F^2) \le 8$ over characteristic zero (Proposition 5.7, p. 18, lines 1358-1360).

Note that Remark 9.5 (p. 42) of `arXiv:2611.27840v2` already establishes over an arbitrary field $\mathbb{k}$ that $d\ell_J(F) \le d\ell(F) \le 4\,d\ell_J(F)$ in dimension $n = 2$ (hence $\lambda(F) > 1 \implies d\ell(F) \ge 1$ in every characteristic) and exhibits $1 \le d\ell(U_D \rho) \le 4$. Item 1 below sharpens that planar upper bound to the exact equality $d\ell(U \circ R) = 1$ over every field $\mathbb{k}$, while Items 2 and 3 establish positive-characteristic lower bounds for higher-dimensional iterates and for the five-dimensional Vasyunin square $F^2$:

1. **Planar Tightness Across All Characteristics (Sharpening Remark 9.5)**:
   - In the Bass-Serre tree of the amalgamated product $\mathrm{Aut}(\mathbb{k}^2) = \mathrm{Aff}_2 * \mathrm{Jonq}_2$, each elementary shear moves the affine vertex by distance at most $2$, yielding $d\ell(F) \ge \tau_T(F)/2$. Whenever dynamical degree $\lambda(F) > 1$, the cyclically reduced word contains $s \ge 1$ nonlinear triangular letters, giving $\tau_T(F)/2 \ge 1$ (recovering the Remark 9.5 lower bound).
   - **Sharpness in every characteristic**: For $R(x, y) = (y, -x)$ (a product of $3$ linear elementary shears with $R^4 = \mathrm{id}$) and $U(x, y) = (x + y^2, y)$, the map $F = U R$ has $\lambda(F) > 1$ and $\tau_T(F) = 2$; shifting $R$ to the right conjugates each $U$ into a single-coordinate shear while the trailing $R^m$ has bounded length, sharpening $[1, 4]$ to the exact equality **$d\ell(F) = 1$** over every field $\mathbb{k}$.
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
   - Every single witness coefficient is a **unit in $\mathbb{Z}[1/2]$**, so none vanishes in any field of characteristic $\neq 2$ (whereas the characteristic-zero witnesses $-3/2$ and $3$ of Proposition 5.7 vanish modulo $3$). Since $Z$ moves four coordinates, any length-$4$ elementary decomposition would alter each axis once, requiring its last shear axis $j$ to satisfy $\partial h_j / \partial X_j = 0$ (the inverse-map last-shear criterion, lines 637-653), contradicting the table for all four $j$. Combining with $\ell(F) = 4$ gives **$5 \le \ell(F^2) \le 8$ over every field of characteristic $\neq 2$** (including characteristic $3$, where we also verify the corrected forward residual coefficient $1 \pmod 3$).

Positive stable length in general (Question 9.7) remains open.

---

## Independent Verification

`verify_adamus_hajto_2611_27840_vasyunin_odd_char.py` symbolically verifies the two-sided inverse of the five-dimensional Vasyunin map $F$, the four dyadic-unit monomial coefficients $(1/2, 1/2, -1, 4) \in (\mathbb{Z}[1/2])^\times$ in $X - G^2(X)$ (non-vanishing modulo every odd prime $p \ge 3$), the modulo-3 residual obstruction eliminating length-4 factorizations of $F^2$, and the order-4 planar rotation identity $R^4 = \mathrm{id}$; the general-$m$ amalgamated-product word-length argument for Item 1 and the $n \ge 3$ lower bound $\ell(F^m) \ge 3$ in Item 2 are analytic proofs in this README.

Run in standard-library Python 3.9+ (exact sparse multivariate polynomial arithmetic over $\mathbb{Q}$, pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `12/12` isolated physical subprocess arithmetic mutations killed in both modes):

```bash
python -B -S verify_adamus_hajto_2611_27840_vasyunin_odd_char.py
python -B -S -O verify_adamus_hajto_2611_27840_vasyunin_odd_char.py
```

## References

1. Elzbieta Adamus and Zbigniew Hajto, *Elementary length of polynomial automorphisms in dimension at least three*, arXiv:2611.27840v2 [math.AG] (2026), https://arxiv.org/abs/2611.27840v2, https://doi.org/10.48550/arXiv.2611.27840.
2. Elzbieta Adamus and Zbigniew Hajto, *Strongly nilpotent automorphisms are Pascal finite*, Journal of Algebra 711 (2027), 922-937, https://doi.org/10.1016/j.jalgebra.2026.09.038 (arXiv:2604.11693v1).
3. Elzbieta Adamus and Zbigniew Hajto, *On the Jung-van der Kulk decomposition into Pascal finite factors*, Revista Matematica Complutense (2026), https://doi.org/10.1007/s13163-026-00611-6 (arXiv:2607.09340v1).
4. Hyman Bass, Edwin H. Connell, and David Wright, *The Jacobian conjecture: Reduction of degree and formal expansion of the inverse*, Bulletin of the American Mathematical Society (N.S.) 7 (1982), no. 2, 287-330, https://doi.org/10.1090/S0273-0979-1982-15032-7.
5. Gary H. Meisters and Czeslaw Olech, *Strong nilpotence holds in dimensions up to five only*, Linear and Multilinear Algebra 30 (1991), no. 4, 231-255, https://doi.org/10.1080/03081089108818109.
6. Jean-Philippe Furter, *On the length of polynomial automorphisms of the affine plane*, Mathematische Annalen 322 (2002), no. 2, 401-411, https://doi.org/10.1007/s002080100276.
7. Ivan P. Shestakov and Ualbai U. Umirbaev, *The tame and the wild automorphisms of polynomial rings in three variables*, Journal of the American Mathematical Society 17 (2004), no. 1, 197-227, https://doi.org/10.1090/S0894-0347-03-00440-5.
8. Michiel de Bondt, *Homogeneous Keller maps*, PhD thesis, Radboud University Nijmegen (2009), ISBN 978-90-9024336-8.
9. Jeremy Blanc and Jean-Philippe Furter, *Length in the Cremona group*, Annales Henri Lebesgue 2 (2019), 187-257, https://doi.org/10.5802/ahl.18.
10. Stephane Lamy, *Combinatorics of the tame automorphism group*, Annales de la Faculte des Sciences de Toulouse: Mathematiques (6) 28 (2019), no. 1, 145-207, https://doi.org/10.5802/afst.1597.
11. Stephane Lamy and Piotr Przytycki, *Acylindrical hyperbolicity of the three-dimensional tame automorphism group*, Annales Scientifiques de l'Ecole Normale Superieure (4) 52 (2019), no. 2, 367-392, https://doi.org/10.24033/asens.2390.

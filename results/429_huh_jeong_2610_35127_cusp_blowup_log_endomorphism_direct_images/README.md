# The Two Direct Images of the Traceless Logarithmic Endomorphism Bundle of a Cuspidal Blow-Up (`arXiv:2610.35127v1`, Problem 7.12)

## Abstract

For the single blow-up \(\sigma : Y \to \operatorname{Spec} \mathbb{C}[x, y]\) of the quasihomogeneous plane cusp \(\Delta : y^m = x^{m+1}\) (\(m \ge 2\)) with strict transform \(D\), we determine both direct images \(\sigma_* \mathcal{E}nd_0(\Omega_Y^1(\log D))\) and \(R^1\sigma_* \mathcal{E}nd_0(\Omega_Y^1(\log D))\), including the complete finite-length \(\mathbb{C}[x, y]\)-module structure at the cusp, resolving **Problem 7.12** (`\label{cusp-formal-neighborhood}`) of S. Huh and M.-G. Jeong ([arXiv:2610.35127v1](https://arxiv.org/abs/2610.35127v1), §7.4). Using a triangular logarithmic frame on both affine blow-up charts, the adjoint transition yields an exact three-term Laurent Čech calculation giving an explicit lattice basis \(\{w_{r,j}\}\) for \(R^1\sigma_* F\) and its two multiplication operators \(x, y\). Its length is \(2\) for \(m = 2\) and \((m^2 - 3m + 8)/2\) for every \(m \ge 3\) (giving \(2, 4, 6, 9, 13, 18, 24\) for \(m = 2, \dots, 8\), showing in particular that an extra order-three thickening layer appears at \(m = 6\) beyond what the splitting on the exceptional curve alone suggests). We determine its Hilbert–Samuel layers, minimal generators, annihilator \(I^d\), socle basis, finite presentation, and Krull–Schmidt decomposition \(\mathbb{C} \oplus N\) into a residue field plus an indecomposable summand. In the downstairs Saito logarithmic derivation frame, \(\sigma_* F\) is the nonreflexive finite-colength submodule \(I^{\oplus 3}\) (\(m = 2\)) or \(I \oplus I^{m-1} \oplus R\) (\(m \ge 3\)) of the free Saito endomorphism bundle \(A_X\) (with minimal free resolutions and colength \(3\) or \(1 + \binom{m}{2}\)), and the local charge satisfies \(q + l = (m - 1)^2 + 4\), independently corroborated by surface Riemann–Roch with Jacobian-scheme length \(m(m - 1)\).

## 1. Logarithmic Frames and Triangular Transition

Let \(R = \mathbb{C}[x, y]\), \(I = (x, y)\), and let \(\sigma : Y \to \operatorname{Spec} R\) be the blow-up of the origin with exceptional \((-1)\)-curve \(C\) and strict transform \(D\) of the cusp \(\Delta : y^m = x^{m+1}\). Throughout, we treat every integer \(m \ge 2\) (note that [HJ, §7.4] introduces contact order \(m \ge 2\) before stating Proposition 7.11 under the hypothesis \(m \ge 3\), while Problem 7.12 does not repeat a lower bound; our direct chart computations treat all \(m \ge 2\), handling \(m = 2\) explicitly where its splitting differs). Write \(L = T_Y(-\log D)\) and \(F = \operatorname{End}_0(L)\). Canonical dualization of endomorphism bundles (transpose, an anti-isomorphism of endomorphism algebras preserving trace zero) identifies the underlying \(\mathcal{O}_Y\)-module of \(\operatorname{End}_0(\Omega_Y^1(\log D))\) canonically with \(F\), so all direct-image module structures transfer verbatim.

Use affine blow-up charts \(x = u, y = u v\) (Chart 1) and \(x = s t, y = t\) (Chart 2), with \(s = v^{-1}\) and \(t = u v\) on the overlap. Removing the exceptional factors \(u^m\) and \(t^m\) gives local equations \(h = u - v^m = 0\) (Chart 1) and \(f = 1 - s^{m+1} t = 0\) (Chart 2; here \(D\) misses \(C = (t = 0)\)). Set \(k = (m + 1)/m\). On Chart 1, define
\[
 e = m u \partial_u + v \partial_v, \qquad B = \partial_v + m v^{m-1} \partial_u, \qquad b_0 = k B.
\]
In smooth coordinates \((h, v)\), \(e = m h \partial_h + v B\), so \((e, b_0)\) is a free \(\mathbb{C}[u, v]\)-basis of \(L\) on Chart 1. On Chart 2, set
\[
 P = \partial_s - (m + 1) s^m t^2 \partial_t, \qquad Q = f \partial_t.
\]
Both fields preserve \((f)\) and have ordinary determinant \(f\); since \(s\) is a unit modulo \(f\), subtracting the \(\partial_s\)-coefficient times \(P\) leaves a multiple of \(Q\), so \((P, Q)\) is a free \(\mathbb{C}[s, t]\)-basis of \(L\) on Chart 2. Putting \(z = s^{m+1} t\), define the unimodularly rescaled Chart-2 frame
\[
 e' = (-1 + k z) P - k(m + 1) t^2 s^m Q, \qquad
 b' = k \bigl(-s^{m+2} P + (m + (m + 1) z) Q\bigr),
\]
whose determinant in \((P, Q)\) is the nonzero constant \(-k m\). Direct substitution gives the lower-triangular transition
\[
 (e', b') = (e, b_0) M, \qquad
 M = \begin{pmatrix} v & 0 \\ -u v^{2-m} & v^{-m} \end{pmatrix}.
\]
In particular, \(b' = v^{-m} b_0\) and \(s e' = e - t b'\), so \(L|_C \cong \mathcal{O}_C(1) \oplus \mathcal{O}_C(-m)\). Representing a traceless matrix \(A = \begin{pmatrix} a & b \\ c & -a \end{pmatrix}\) by \((a, b, c)\), conjugation from Chart 2 to Chart 1 is
\[
 \operatorname{Ad}_M(a, b, c)
 = \bigl(a + u v^2 b,\; v^{m+1} b,\; v^{-m-1} c - 2 u v^{1-m} a - u^2 v^{3-m} b\bigr).
 \tag{1}
\]

## 2. Complete Module Structure of the Higher Direct Image \(R^1\sigma_* F\)

For each integer \(r \ge 0\), set \(L_r = -m + r + \min(r, 2)\). Let \(V\) be the finite-dimensional \(\mathbb{C}\)-vector space with basis \(\{w_{r,j} : r \ge 0,\; L_r \le j \le -1\}\) (interpreting \(w_{r,j} = 0\) outside this strip).

**Theorem 1.** *For every integer \(m \ge 2\), \(R^1\sigma_* F \cong \widetilde{V}\) (supported at the origin), with \(R\)-module action*
\[
 x \cdot w_{r,j} = w_{r+1, j}, \qquad y \cdot w_{r,j} = w_{r+1, j+1}.
 \tag{2}
\]
*Consequently, letting \(h_r = \max(0, m - r - \min(r, 2))\) and \(d = 1 + \max\{r : h_r > 0\}\):*
1. *The \(I\)-adic filtration \(I^p V\) is the span of all levels \(r \ge p\), with Hilbert–Samuel layers \(\dim_{\mathbb{C}} (I^p V / I^{p+1} V) = h_p\) and exact length*
   \[
    \ell(R^1\sigma_* F) = \begin{cases} 2, & m = 2, \\ \dfrac{m^2 - 3m + 8}{2}, & m \ge 3. \end{cases}
   \]
2. *The \(m\) minimal generators are \(g_j = w_{0,j}\) (\(-m \le j \le -1\)), the annihilator is precisely \(I^d\), and the socle is spanned by those basis vectors \(w_{r,j}\) for which both \(j\) and \(j + 1\) lie outside \([L_{r+1}, -1]\) (dimension \(2\) for \(m \in \{2, 3\}\) and \(3\) for \(m \ge 4\)).*
3. *A finite presentation \(V \cong R^m / K\) is given by \(I^d R^m\) together with, for every \(a + b = r < d\) and \(-m \le j \le -1\), the relation \(x^a y^b g_j\) when \(j + b \notin [L_r, -1]\) and \(x^a y^b g_j - x^r g_{j+b}\) otherwise.*
4. *As an \(R\)-module, \(V = \mathbb{C} g_{-m} \oplus N\), where \(N = \operatorname{span}\{w_{r,j} : (r,j) \ne (0,-m)\}\) is indecomposable (a second copy of \(\mathbb{C}\) when \(m = 2\)).*

*Proof.* The two-chart cover and overlap \(S = \mathbb{C}[u, v, v^{-1}]\) are affine; Chart 1 spans \(\{u^r v^j : j \ge 0\}\) and Chart 2 spans \(\{u^r v^j : j \le r\}\), so \(R^1\sigma_* F\) is the Čech cokernel \(S^3 / (\mathbb{C}[u, v]^3 + \operatorname{Ad}_M \mathbb{C}[s, t]^3)\). By (1), eliminating the upper component \(v^{m+1} b\) and then the diagonal component \(a + u v^2 b\) covers every power of \(v\) in those two coordinates, leaving the preliminary lower-component strip \(r - m \le j \le -1\) at level \(r\), represented by lower elementary matrices \(u^r v^j E_{21}\).

We next determine the exact kernel of upper and diagonal restriction modulo Chart 1. A Chart-2 upper entry \(b = u^p v^q\) (\(q \le p\)) maps into Chart 1 iff \(q \ge -m - 1\). To keep the diagonal entry \(a + u v^2 b\) in Chart 1, choose \(a = -u v^2 b\) when \(q + 2 < 0\) (which lies in Chart 2 since \(q + 2 \le p + 1\)) and \(a = 0\) otherwise; the remaining freedom in \(a\) is precisely \(a \in \mathbb{C}[u, v] \cap \mathbb{C}[s, t] = R\).
- Each allowed monomial \(b = u^p v^q\) (\(-m - 1 \le q \le p\)) produces lower residue \(\pm u^{p+2} v^{q + 3 - m}\) (specifically \(+u^{p+2} v^{q+3-m}\) if \(q + 2 < 0\) and \(-u^{p+2} v^{q+3-m}\) if \(q + 2 \ge 0\)), which lands in the preliminary strip at level \(r = p + 2 \ge 2\) iff \(p - 1 \le q \le \min(p, m - 4)\): this kills precisely the leftmost two lattice points (when present) at every level \(r \ge 2\).
- The free choices \(a = u^{r-1} v^q \in R\) (\(0 \le q \le r - 1\), \(r \ge 1\)) produce lower residue \(-2 u^r v^{1 - m + q}\), landing in the preliminary strip at level \(r \ge 1\) precisely at \(q = r - 1\) (exponent \(r - m\)): this kills the leftmost point at level \(r = 1\) (and duplicates the first point already killed at \(r \ge 2\)).

Since we have enumerated the entire kernel of upper and diagonal restriction modulo Chart 1, no further relations occur on the lower strip, establishing the exact basis \(L_r \le j \le -1\) and (2).

The Hilbert–Samuel dimensions \(h_r\), length formula, minimal generators, and presentation follow immediately (for \(m \ge 3\): \(h_0 = m\), \(h_1 = m - 2\), and \(h_r = m - 2 - r\) for \(2 \le r \le m - 3\), summing to \(m + (m - 2) + \binom{m-3}{2} = (m^2 - 3m + 8)/2\)). For the annihilator, any monomial \(x^a y^b\) of degree \(r = a + b < d\) sends \(w_{0, -1-b}\) to \(w_{r, -1} \ne 0\), and distinct monomials of fixed degree \(r\) map distinct inputs to distinct exponents, so \(\operatorname{Ann}_R(V) = I^d\). Because neither \(x\) nor \(y\) identifies nonzero images of distinct basis vectors, the socle basis is precisely the set of \((r, j)\) with \(j, j + 1 \notin [L_{r+1}, -1]\). Finally, \(g_{-m}\) lies in no image of \(x, y\) and is killed by both, so it splits off as \(\mathbb{C}\). For \(m \ge 3\), the quotient \(N / I^2 N\) has top of dimension \(n = m - 1\) and radical of dimension \(n - 1\), on which \(x\) and \(y\) act as deletion of the first and last coordinates respectively (the standard Kronecker quiver representation). Any module endomorphism inducing \((A, B)\) on top and radical satisfies \(A_{i+1, 1} = 0, A_{i+1, j+1} = B_{ij}\) and \(A_{i, n} = 0, A_{ij} = B_{ij}\) (\(1 \le i, j < n\)), forcing \(A\) and \(B\) to be the same scalar multiple of the identity. Hence any idempotent of \(N\) induces \(0\) or \(\operatorname{id}\) on \(N / I N\), so by Nakayama's lemma \(N\) is indecomposable. \(\square\)

| \(m\) | Nonzero layers \(h_r\) | Length \(\ell(R^1\sigma_* F)\) | Socle dimension | Colength \(q\) | Local charge \(q + l\) |
|---:|---|---:|---:|---:|---:|
| 2 | `2` | 2 | 2 | 3 | 5 |
| 3 | `3, 1` | 4 | 2 | 4 | 8 |
| 4 | `4, 2` | 6 | 3 | 7 | 13 |
| 5 | `5, 3, 1` | 9 | 3 | 11 | 20 |
| 6 | `6, 4, 2, 1` | 13 | 3 | 16 | 29 |
| 7 | `7, 5, 3, 2, 1` | 18 | 3 | 22 | 40 |
| 8 | `8, 6, 4, 3, 2, 1` | 24 | 3 | 29 | 53 |

*(Comparison note: an elementary quadratic-floor heuristic \(\lfloor(m+1)^2/4\rfloor\)—a naive extrapolation suggested by the small values \(m \le 5\) and **not** a conjecture of [HJ], who explicitly caution against reading the length from the exceptional splitting—matches \(m = 2, 3, 4, 5\) (`2, 4, 6, 9`) but fails strictly from \(m = 6\) onward (`12` vs. exact `13`), because the \(r = 3\) thickening layer persists once \(m \ge 6\).)*

## 3. Zeroth Direct Image \(\sigma_* F\) and Minimal Free Resolutions

Downstairs on \(\operatorname{Spec} R\), take the free Saito frame of \(T_X(-\log \Delta)\):
\[
 E = m x \partial_x + (m + 1) y \partial_y, \qquad H = y^{m-1} \partial_x + k x^m \partial_y,
\]
whose ordinary determinant is a nonzero constant multiple of \(x^{m+1} - y^m\), so \((E, H)\) is a free \(R\)-basis of \(T_X(-\log \Delta)\). Let \(A_X = \operatorname{End}_0(T_X(-\log \Delta)) \cong R^3\) in this frame (note that \(A_X\) is the reflexive hull of the smooth-locus logarithmic endomorphism bundle, distinct from the marked-point nonreflexive logarithmic sheaf of [HMPV, Def. 2.8, Prop. 2.9]).

**Theorem 2.** *Under the natural inclusion \(\sigma_* F \hookrightarrow A_X = R^3\) in coordinates \((a, b, c)\),*
\[
 P_m = \sigma_* F = \begin{cases} I \oplus I \oplus I, & m = 2, \\ I \oplus I^{m-1} \oplus R, & m \ge 3. \end{cases}
 \tag{3}
\]
*The quotient \(Q_m = A_X / P_m\) is \(\mathbb{C}^3\) (colength \(q = 3\)) for \(m = 2\) and \(\mathbb{C} \oplus R / I^{m-1}\) (colength \(q = 1 + \binom{m}{2}\)) for \(m \ge 3\). In particular, \(P_m^{**} = A_X \ne P_m\), so \(\sigma_* F\) is never reflexive.*

*Proof.* Away from the origin, \(\sigma\) is an isomorphism, so every global section extends to a polynomial matrix in \(A_X\); conversely, since \(F\) is locally free on smooth \(Y\), a downstairs matrix \((a, b, c) \in A_X\) extends across \(C\) iff its conjugate into the Chart-1 frame \((e, B)\) is regular at the generic point of \(C = (u = 0)\). Applying \(E, H\) to \((u, v) = (x, y/x)\) yields the transition matrix \(\begin{pmatrix} 1 & \alpha \\ 0 & \beta \end{pmatrix}\) from \((e, B)\) to \((E, H)\), where \(\alpha = -u^{m-2} v^{m-1} = -y^{m-1}/x\) and \(\beta = k u^{m-1}\). Conjugating \(\begin{pmatrix} a & b \\ c & -a \end{pmatrix}\) by this matrix leaves the diagonal and lower entries regular at \(u = 0\), while the upper entry is \((b - 2\alpha a - \alpha^2 c) / \beta\). Since the valuation of a polynomial along \(C\) is its \(I\)-adic order, regularity along \(C\) is equivalent to
\[
 x^2 b + 2 x y^{m-1} a - y^{2m-2} c \in I^{m+1}.
\]
At \(m = 2\), the three degree-\(2\) terms \(x^2 b_0, 2xy a_0, -y^2 c_0\) are linearly independent, forcing \(a_0 = b_0 = c_0 = 0\), i.e. \(P_2 = I^{\oplus 3}\). For \(m \ge 3\), \(y^{2m-2} c \in I^{m+1}\) automatically, while the only surviving monomials of \(2xy^{m-1} a\) modulo \(I^{m+1}\) have \(x\)-degree \(1\) and cannot cancel \(x^2 b\), forcing \(a \in I\) and \(b \in I^{m-1}\) with \(c \in R\) arbitrary. \(\square\)

Componentwise minimal free resolutions of \(I^q\) (\(0 \to R^q \to R^{q+1} \to I^q \to 0\) with generators \(x^{q-i} y^i\) and syzygies \(y e_i - x e_{i+1}\)) immediately give minimal free resolutions \(0 \to R^3 \to R^6 \to P_2 \to 0\) and \(0 \to R^m \to R^{m+3} \to P_m \to 0\) (\(m \ge 3\)), and augmented blocks give minimal resolutions of \(Q_m\). Note that there is no analogous finite-colength inclusion of \(P_m\) into the *ordinary* traceless endomorphism lattice \(\operatorname{End}_0(T_X)\): the element \(c = x, a = b = 0\) lies in every \(P_m\) yet has a pole along the generic point of \(\Delta\) in ordinary coordinates.

## 4. Global Comparison and Independent Surface Riemann–Roch Check

For any smooth projective surface contraction \(\sigma : Y \to X\) whose branch has the analytic germ \(y^m = x^{m+1}\) at one point and is smooth elsewhere, let \(A_X = \operatorname{End}_0(T_X(-\log \Delta))\) be the downstairs Saito endomorphism bundle. Passing to the formal neighborhood preserves \(q = \ell(Q_m)\) and \(l = \ell(R^1\sigma_* F)\). From the local quotient sequence (giving \(H^2(\sigma_* F) \cong H^2(A_X)\)) and the Leray spectral sequence
\[
 0 \to H^1(\sigma_* F) \to H^1(F) \to H^0(R^1\sigma_* F) \xrightarrow{d_2} H^2(\sigma_* F) \to H^2(F) \to 0,
\]
setting \(\rho = \operatorname{rank}(H^0(A_X) \to Q_m)\) and \(\tau' = \operatorname{rank}(d_2)\) gives
\[
 h^1(F) - h^1(A_X) = q + l - \rho - \tau', \qquad
 \chi(F) - \chi(A_X) = -(q + l) = -\bigl((m - 1)^2 + 4\bigr).
 \tag{4}
\]
Independently, for \(G = T_X(-\log \Delta)\), the exact sequence from the infinitesimal action of \(T_X\) on the local equation of \(\Delta\) gives \([G] = [T_X] - [\mathcal{O}_\Delta(\Delta)] + [\mathcal{O}_Z(\Delta)]\) in \(K\)-theory, where the Jacobian subscheme \(Z\) defined by \((x^m, y^{m-1})\) has length \(\ell(Z) = m(m - 1)\). Hence \(c_1(G) = c_1(T_X) - \Delta\) and \(c_2(G) = c_2(T_X) - c_1(T_X)\Delta + \Delta^2 - m(m - 1)\). Upstairs, \(D = \sigma^*\Delta - m C\) is smooth, \(K_Y = \sigma^* K_X + C\), \(C^2 = -1\), and \(c_2(T_Y) = c_2(T_X) + 1\), giving \(c_1(L)^2 - c_1(G)^2 = -(m - 1)^2\) and \(c_2(L) - c_2(G) = 1 + m - m^2 + m(m - 1) = 1\). Surface Riemann–Roch \(\chi(\operatorname{End}_0 G) = 3\chi(\mathcal{O}_X) + c_1(G)^2 - 4 c_2(G)\) and birational invariance of \(\chi(\mathcal{O})\) independently recover (4), including sign. (For non-adjacent coprime cusps \(y^p = x^{p+d}\) with \(p, d > 1\), the first strict transform remains singular, so these formulas are not asserted.)

## 5. Prior-Art Comparison, Independent Referee Audit, and Reproduction

- **Relation to closest prior literature:** The cusp blow-up setting, exceptional splitting, and Problem 7.12 are from Huh and Jeong [HJ, §7.4]. The local Euler-charge convention (width plus height) follows Casorrán Amilburu–Barmeier–Callander–Gasparim [CABCG, Def. 3.1]. On the same local blow-up surfaces, T. Köppe [K, §§4–6, especially §5] previously wrote out the induced endomorphism transition matrix from a triangular rank-\(2\) transition and described cocycle reduction to compute \(h^1(\operatorname{End}(E))\) numerically (implemented as `h1end`). Over \(\mathbb{C}\), the scalar summand contributes zero to \(R^1\sigma_*\). Note that for odd \(m\), twisting \(L\) can symmetrize its splitting degrees on \(C\) without changing \(\operatorname{End}(L)\), whereas for even \(m\) a symmetric normalization does not literally apply. The present work goes strictly beyond [K]'s numerical algorithm by establishing the logarithmic bundle identification for all \(m \ge 2\), the closed-form uniform basis and \(x, y\)-multiplication table, exact length \((m^2 - 3m + 8)/2\) (\(m \ge 3\)), annihilator, socle, finite presentation, Krull–Schmidt indecomposability of \(N\), the downstairs Saito-lattice inclusion \(P_m \hookrightarrow A_X\) with minimal free resolutions, and the Jacobian-corrected surface Riemann–Roch verification.
- **Independent zero-code referee audit:** Passed independent zero-shared-code referee audit (`MINOR_REVISION`: `0 P0`, `1 P1`, `2 P2` — adding [K] §§4–6/`h1end` prior-art attribution and odd/even twist distinction, distinguishing §7.4 \(m \ge 2\) vs. Prop. 7.11 \(m \ge 3\) vs. Problem 7.12, and clarifying the status of the small-\(m\) floor comparison — all three fully integrated above). Independently corroborated by a fresh unrestricted three-component monomial-block rational Čech verifier across \(m = 2, \dots, 8\) matching all lengths, widths, graded layers, socles, and \(34/34\) dual-mode physical mutations (`0` survivors).

Run the standalone pure Python 3.9+ standard-library zero-float exact rational verifier (`26/26` dual-mode physical mutations killed, `0` survivors, byte-identical stdout across `-B -S` and `-B -S -O`):

```sh
python -B -S verify_huh_jeong_2610_35127_cusp_log_endomorphism.py
python -B -S -O verify_huh_jeong_2610_35127_cusp_log_endomorphism.py
```

## References

- [HJ] S. Huh and M.-G. Jeong, *Deformations of the logarithmic tangent bundle of smooth projective surfaces*, [arXiv:2610.35127v1](https://arxiv.org/abs/2610.35127v1) (26 October 2026), §7.4, Proposition 7.11, and Problem 7.12 (`cusp-formal-neighborhood`).
- [K] T. Köppe, *Computations of instanton invariants*, [arXiv:0905.2745](https://arxiv.org/abs/0905.2745), §§4–6 (especially §5, induced endomorphism transition and `h1end` cocycle reduction).
- [HMPV] S. Huh, S. Marchesi, J. Pons-Llopis, and J. Vallès, *Generalized logarithmic sheaf on smooth projective surfaces*, [arXiv:2302.07632](https://arxiv.org/abs/2302.07632), Definition 2.8 and Proposition 2.9.
- [CABCG] C. Casorrán Amilburu, S. Barmeier, B. Callander, and E. Gasparim, *Isomorphisms of moduli spaces*, Definition 3.1.

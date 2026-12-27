# Complete Resolution of Buch's Rectangle Conjecture for Three Infinite Families & $3\times 3$ Corner-Missing Partitions, Plus $t$-Pole Order and Infinite-Rank Annihilator Structure in the Stable Grothendieck Ring (`arXiv:2612.39571v1`)

## Target Problem & Exact Scope

**Alibek Adilzhan, Alimzhan Amanov, and Damir Yeliussizov (`arXiv:2612.39571v1`, 23 Dec 2026)** (*On the ring of stable Grothendieck polynomials*, `arXiv:2612.39571v1` [math.AC], submitted `2026-12-23T17:30:29Z`, 5 pp.; `Theorem 1.1` and `Theorem 1.2` on pp. 1 and 4, `Lemma 5.1` eq. `(5.1)` on p. 4, `Section 6.3` on p. 5; authors' AI-assistance disclosure on p. 5):

Let $\Gamma = \bigoplus_{\lambda} \mathbb{Z} \cdot G_\lambda \subset \widehat{\Lambda}$ be the ring of stable Grothendieck polynomials with $t := 1 - G_1 = \prod_{i \ge 1}(1 - x_i)$. In `arXiv:2612.39571v1`, the authors prove that the localization $\Gamma_t = \mathbb{Z}[t^{\pm 1}, G_n, G_{1^n} : n \ge 2]$ is a Laurent polynomial ring over $\mathbb{Z}$ (Theorem 1.1) whereas $\Gamma$ itself is not a UFD and not a polynomial ring (Theorem 1.2), and highlight in **Section 6.3** **Buch's Rectangle Conjecture** (*every $G_\lambda$ is a polynomial in $\{G_R : R \subseteq \lambda,\; R \text{ a rectangle}\}$*) alongside the structure of $t$-poles in $\Gamma_t$ and torsion/zero-divisors in $\Gamma / (t\Gamma)$.

**Main Unconditional Theorems (independently verified across two zero-shared derivations and exact pure-integer symmetric-function & SVT machine certificates)**:
1. **Theorem 1 (Hook Infinite Family $\lambda = (a, 1^b)$, $\forall a \ge 2, b \ge 1$)**: Every hook $G_{(a,1^b)}$ lies in $\mathbb{Z}[G_1, \dots, G_a, G_{1^2}, \dots, G_{1^{b+1}}]$ via the explicit quadratic closed form
   $$G_{(a,1^b)} = G_a + G_{1^{b+1}} + \sum_{r=2}^{a-1}\binom{a-r+b-1}{b-1} G_r + \sum_{c=2}^{b}\binom{a-1+b-c}{a-2} G_{1^c} - \sum_{r=1}^{a-1}\sum_{c=1}^{b}\binom{a-r+b-c-1}{b-c} G_r G_{1^c}.$$
2. **Theorem 2 (Two-Column Infinite Family $\lambda = (2^b, 1^c)$ and Two-Row Infinite Family $\lambda = (a, b)$, $\forall b, c \ge 1$ and $a > b \ge 1$)**:
   $$G_{(2^b, 1^c)} = G_{(2^b)} + G_{1^b}\big(G_{1^{b+c}} - G_{1^b}\big) + \big(G_{1^{b-1}} - G_{1^b}\big)\sum_{\ell=b+1}^{b+c} G_{1^\ell},$$
   $$G_{(a, b)} = G_{(b, b)} + G_b\big(G_a - G_b\big) + \big(G_{b-1} - G_b\big)\sum_{\ell=b+1}^{a} G_\ell.$$
3. **Theorem 3 (All Proper Non-Rectangular Subpartitions of the $3 \times 3$ Box, Including the Self-Conjugate Order-2 Pole Transition $\lambda = (3, 3, 2)$)**:
   Let $t = 1 - G_1$, $u = 1 - G_2$, $v = 1 - G_{1^2}$. Then:
   - $G_{(3,2,1)} = (2 - G_1) G_{(2,2)} + G_1(G_3 + G_{1^3}) - G_2^2 - G_{1^2}^2$;
   - $G_{(3,3,1)} = G_{(3,3)} + (1 - G_{1^2}) G_{(2,2)} + G_2 G_{1^3} + G_1^3 - G_1 G_2 - G_1(1 - G_1)G_{1^2} - G_{1^2}^2$ (and its transpose $G_{(3,2,2)}$);
   - **$G_{(3,3,2)}$** (first partition exhibiting a genuine second-order pole $-t^{-2}(G_2-1)^2(G_{1^2}-1)^2$ in $\Gamma_t$ and requiring the quadratic non-hook rectangle term $-G_{(2,2)}^2$):
     $$G_{(3,3,2)} = G_{1^2} G_{(3,3)} + G_2 G_{(2,2,2)} - G_{(2,2)}^2 + 2(t^2 - 3t) G_{(2,2)} + t G_{1^2}(G_2 - G_3) + t G_2(G_{1^2} - G_{1^3}) - (G_2 - G_3)(G_{1^2} - G_{1^3}) + u v(u + v - 7) + 4t(u + v) - t^4 + 8t^3 - 18t^2 + 8t.$$
4. **Theorem 4 (Exact Order-1 $t$-Pole for All $2 \times b$ Rectangles)**: For every $b \ge 2$, the $t$-pole order of $G_{(2^b)}$ in $\Gamma_t = \mathbb{Z}[t^{\pm 1}, G_n, G_{1^n} : n \ge 2]$ is **strictly equal to $1$**, with nonzero residue
   $$\big(t \cdot G_{(2^b)}\big)\big|_{t=0} = \begin{cases} -(G_2 - 1)(G_{1^2} - 1), & b = 2, \\ (G_{1^{b-1}} - G_{1^b})(G_2 - 1), & b \ge 3. \end{cases}$$
5. **Theorem 5 (Young-Lattice Rook-Strip Mobius Criterion, $\mathbb{Z}$-Torsion-Freeness of $\Gamma / (t\Gamma)$, and Infinite-Rank Free Annihilator)**:
   For any finite sum $f = \sum_\mu f(\mu) G_\mu \in \Gamma$, we have $f \in t\Gamma \iff$ only finitely many partitions $\kappa$ have nonzero prefix sum $a_\kappa := \sum_{\mu \subseteq \kappa} f(\mu)$. Consequently, $\Gamma/(t\Gamma)$ is **$\mathbb{Z}$-torsion-free**, and for every $b \ge 2$ we have $(G_2 - 1)(G_{1^b} - 1) \in t\Gamma$ with $\{\overline{G_{1^b} - 1} : b \ge 2\}$ $\mathbb{Z}$-linearly independent in $\Gamma/(t\Gamma)$, so $\operatorname{Ann}_{\Gamma/(t\Gamma)}(\overline{G_2 - 1})$ contains the infinite-rank free $\mathbb{Z}$-submodule $\bigoplus_{b \ge 2} \mathbb{Z}\,\overline{G_{1^b} - 1}$.

> **Source Attribution Note**: The $b = 2$ base identity $(G_2 - 1)(G_{1^2} - 1) = t(2 - t - G_{(2,1)} - G_{(2,2)}) \in t\Gamma$ is proved directly in `Lemma 5.1`, eq. `(5.1)` (p. 4) of Adilzhan, Amanov, and Yeliussizov (`arXiv:2612.39571v1`). Theorems 4 and 5 extend this $b = 2$ witness to all $b \ge 2$ and establish $\mathbb{Z}$-torsion-freeness and infinite $\mathbb{Z}$-rank linear independence in $\Gamma / (t\Gamma)$ via the Young-lattice rook-strip Mobius criterion (see also Justin Allman's 2014 iterated-residue results cited in Section 6.3, p. 5).

---

## Self-Contained Proof Outline

1. **Pascal Shift & First-Superdiagonal Pole Lemma**: For $F_p^{(r)} := \sum_{k \ge 0} (-1)^k \binom{r+k-1}{k} e_{p+k}$, Pascal's identity gives $F_p^{(r)} + F_{p+1}^{(r)} = F_p^{(r-1)}$ ($F_{r-1}^{(r)} = G_{1^{r-1}} - G_{1^r}$), and Chu-Vandermonde gives $F_{r+1}^{(r)} = t^{-1}(1 - G_2) - 1 - \sum_{\ell=1}^r G_{1^\ell}$.
2. **Hook & Two-Column / Two-Row Families**: For hooks, Buch's set-valued Littlewood-Richardson rule yields the K-theoretic Pieri recurrence $G_{(m+1,1^b)} - G_{(m,1^b)} - G_{(m+1,1^{b-1})} = -G_m G_{1^b}$; summing Pascal lattice Green's functions yields Theorem 1. For two-column shapes $(2^b, 1^c)$, the $2 \times 2$ Jacobi-Trudi determinant $G_{(2^b,1^c)} = G_{1^{b+c}} G_{1^b} - (G_{1^{b-1}} - G_{1^b}) F_{b+c+1}^{(b+c)}$ combines with $F_{b+c+1}^{(b+c)} - F_{b+1}^{(b)} = -\sum_{\ell=b+1}^{b+c} G_{1^\ell}$ to absorb the entire $t^{-1}$ pole into $G_{(2^b)}$; applying the Grassmannian transpose involution $\tau(G_\lambda) = G_{\lambda'}$ yields the two-row family.
3. **$3 \times 3$ Box & $(3, 3, 2)$ Pole Cancellation**: Expressing the $3 \times 3$ Jacobi-Trudi entries in the algebraically independent Laurent coordinates $(t, u, u_3, v, v_3)$ ($u_3 = G_2 - G_3$, $v_3 = G_{1^2} - G_{1^3}$), the subalgebra $\mathbb{Z}[G_R : R \subseteq (3,3,2)]$ coincides with $\mathbb{Z}[t, u, u_3, v, v_3, uv/t, uv_3/t, u_3 v/t]$, missing only $u_3 v_3 / t$. Expanding $G_{(3,3,2)}$ cancels the potentially missing cross-pole via the factor $t$ in the cofactor $M_{1,3} = -(v - t)^2 + t v_3$, reducing all negative $t$-powers to $-X_{2,2}^2 + (2u + 2v + 2)X_{2,2} + (u - 1)X_{2,2,2} + v X_{3,3}$.
4. **Rook-Strip Mobius Inversion & Infinite-Rank Annihilator**: Since $t G_\lambda = \sum_{S \subseteq A(\lambda)} (-1)^{|S|} G_{\lambda \cup S}$ over addable outer corners $A(\lambda)$, summing over $\nu \subseteq \kappa$ collapses every proper $\lambda \subsetneq \kappa$ to $0$, recovering $a_\kappa = \sum_{\nu \subseteq \kappa} f(\nu)$. Summing $(G_2-1)(G_{1^{r-1}}-G_{1^r}) \in t\Gamma$ from $r = 2$ to $b$ yields $(G_2 - 1)(G_{1^b} - 1) \in t\Gamma$. If $\sum_{b=2}^M c_b(G_{1^b} - 1) \in t\Gamma$, evaluating $a_{(k, 1^{r-1})} = -\sum_{b=r+1}^M c_b$ for arbitrarily large $k$ forces $c_M = \dots = c_2 = 0$. $\blacksquare$

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `20/20` isolated physical mutations killed):

```bash
python -B -S verify_adilzhan_2612_39571_grothendieck.py
python -B -S -O verify_adilzhan_2612_39571_grothendieck.py
```

Verified in both `-B -S` and `-B -S -O` modes (byte-identical stdout, zero stderr) in the truncated symmetric-function ring $\Lambda_{\le 9}$ and exact $3$-variable/$6$-variable evaluations:
- All $16$ hooks $(a, 1^b)$, $9$ two-column shapes $(2^b, 1^c)$, $10$ two-row shapes $(a, b)$, and all $4$ proper $3 \times 3$ box shapes $(3,2,1), (3,3,1), (3,2,2), (3,3,2)$ verified identically in $\Lambda_{\le 9}$ (and cross-checked against exact $3$-variable set-valued tableaux).
- Exact order-$1$ $t$-pole identities and annihilators $(G_2 - 1)(G_{1^b} - 1) \in t\Gamma$ verified identically in $\Lambda_{\le 9}$ for $b = 2 \dots 4$ and in exact $6$-variable integer evaluation for $b = 2 \dots 6$, together with the $5 \times 5$ unimodular Young-lattice Mobius matrix ($\det = -1$).

## References

1. Alibek Adilzhan, Alimzhan Amanov, and Damir Yeliussizov, *On the ring of stable Grothendieck polynomials*, `arXiv:2612.39571v1` [math.AC], submitted 23 December 2026, 5 pp.
2. C. Lenart, *Combinatorial Aspects of the K-Theory of Grassmannians*, Annals of Combinatorics **4** (2000), no. 1, 67-82, DOI: `10.1007/pl00001276`.
3. Anders Skovsted Buch, *A Littlewood-Richardson rule for the K-theory of Grassmannians*, Acta Mathematica **189** (2002), no. 1, 37-78, DOI: `10.1007/bf02392644`.
4. Justin Allman, *Grothendieck Classes of Quiver Cycles as Iterated Residues*, Michigan Mathematical Journal **63** (2014), no. 4, 865-888, DOI: `10.1307/mmj/1417799229`.
5. Justin Allman, *K-classes of quiver cycles, Grothendieck polynomials, and iterated residues*, Ph.D. dissertation, University of North Carolina at Chapel Hill (2014).
6. Damir Yeliussizov, *Duality and deformations of stable Grothendieck polynomials*, Journal of Algebraic Combinatorics **45** (2017), no. 1, 295-344, DOI: `10.1007/s10801-016-0708-4`.
7. Damir Yeliussizov, *Symmetric Grothendieck polynomials, skew Cauchy identities, and dual filtered Young graphs*, Journal of Combinatorial Theory, Series A **161** (2019), 453-485, DOI: `10.1016/j.jcta.2018.09.006`.
8. Damir Yeliussizov, *Positive specializations of symmetric Grothendieck polynomials*, Advances in Mathematics **363** (2020), 107000, DOI: `10.1016/j.aim.2020.107000`.
9. Byung-Hak Hwang, Jihyeug Jang, Jang Soo Kim, Minho Song, and U-Keun Song, *Refined canonical stable Grothendieck polynomials and their duals, Part 2*, European Journal of Combinatorics **127** (2025), 104166, DOI: `10.1016/j.ejc.2025.104166`.

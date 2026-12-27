# Sharp Collapse Theorems and Nonlinear-Coordinate Infinite-Order Counterexample for Characteristic-2 Identity-Jacobian Automorphisms $\mathrm{JI}_3(K)$ (`arXiv:2612.39502v1`)

## Target Problem & Exact Scope

**Elzbieta Adamus, Zbigniew Hajto, and Qiyue Tang**, *Orders of polynomial automorphisms with constant Jacobian matrix in dimension three* (`arXiv:2612.39502v1 [math.AG]`, cross-listed `math.AC`, submitted 23 December 2026, 32 pp.; `JI_CJ_arXiv.tex` lines 118--150, 1318--1325, 1397--1405, 2198--2204; Theorem 1.1 on p. 2, Question 5.14 on p. 16, Example 6.2 on p. 17, and Section 7.3 on p. 26) prove that every finite-order element of $\mathrm{JI}_3(K)$ over a field $K$ of characteristic $2$ (polynomial automorphisms of $K[x, y, z]$ with Jacobian matrix $JF = I_3$) has order dividing $16$ (and dividing $8$ when a geometric fixed point exists), leaving Question 5.14 open on whether every $2$-power order divides $8$ (or $4$ with a fixed point).

Complementing the non-triangulable order-$8$ family in `results/119_adamus_2612_39502_char2_ji3_order8_nontriang_family` (Question 5.14 in general remains open), we separate **unconditional** order collapses in $\mathrm{JI}_3(K)$ from collapses that **strictly require a finite-order hypothesis**, and conjugate Example 6.2 of `arXiv:2612.39502v1` into an infinite-order origin-fixing element of $\mathrm{JI}_3(K)$ preserving a nonlinear coordinate subalgebra.

## Proof

1. **Unconditional Collapses (No Finite-Order Hypothesis Required)**:
   - *Single Frobenius degree and $\deg F \le 2$ ($F^4 = \mathrm{id}$)*: In characteristic $2$, $JF = I_3$ forces every monomial of $F - X$ to have all even exponents, so every $\deg F \le 2$ element has the pure Frobenius-additive form $X + c + M X^{[2]}$. More generally, for $F(X) = X + c + T(X)$ with $T(X) = M X^{[2^e]}$ ($e \ge 1$), distinctness of homogeneous degrees $2^{ej}$ in the formal inverse $\sum_{j \ge 0} T^j$ forces $T^N = 0$ whenever $F \in \mathrm{GA}_3(K)$. Over the perfection $\overline{K}$, $V_k = \operatorname{span}_{\overline{K}}(\operatorname{im} T^k)$ satisfies $V_{k+1} \subsetneq V_k$ whenever $V_k \neq \{0\}$ (by $2^e$-semilinearity and surjectivity of Frobenius on $\overline{K}$), forcing $V_3 = \{0\}$, i.e., $T^3 = 0$. Since $T$ is additive and $c + c = 0$, $F^2(X) = X + T(c) + T^2(X)$ and $F^4(X) = X + T^3(c) + T^4(X) = X$. (If only $\det JF = 1$ is imposed, $G = (x + 1, y + x, z + xy)$ has order $8$.)
   - *Displacement in a fixed $1$-dimensional constant subspace ($F^2 = \mathrm{id}$)*: After $K$-linear coordinate change, $F(x, y, z) = (f_1(x, y, z), y, z)$ with $\partial_x f_1 = 1$ and $f_1 \in \mathrm{Aut}_{K[y,z]}(K[y,z][x])$, forcing $f_1 = x + b(y, z)$ with $b \in K[y^2, z^2]$, so $F^2 = \mathrm{id}$.
2. **Finite-Order Collapses (Finite-Order Hypothesis Strictly Necessary)**:
   - *Displacement in a fixed $2$-dimensional constant subspace ($F^4 = \mathrm{id}$)*: If $F \in \mathrm{JI}_3(K)$ has finite order and displacement in a $2$-dimensional $K$-subspace, linear coordinate change fixes $z$ and induces a finite $2$-power-order automorphism of $\overline{K(z)}[x, y]$ in $\mathrm{JI}_2(\overline{K(z)})$; Jung--van der Kulk free-product conjugation over the algebraically closed field $\overline{K(z)}$ (avoiding imperfect-field obstructions) reduces $F$ to triangular form of order dividing $4$. (Full $3$D displacement allows order $8$, e.g., $F = (x + 1, y + x^2, z + x^2 y^2) \in \mathrm{JI}_3(K)$.)
   - *Invariant nonlinear polynomial coordinate subalgebra ($F^8 = \mathrm{id}$, or $F^4 = \mathrm{id}$ with a geometric fixed point)*: If $F \in \mathrm{JI}_3(K)$ has finite order and preserves $\overline{K}[f]$ for a coordinate $f$, then $F^*(f) = f + b$ ($b \in \overline{K}$), so $(F^2)^*(f) = f$ (and $F^*(f) = f$ if a geometric fixed point exists); applying the plane bound over $\overline{\overline{K}(f)}$ yields $(F^2)^4 = F^8 = \mathrm{id}$ (resp. $F^4 = \mathrm{id}$).
3. **Infinite-Order Origin-Fixing Counterexamples When Finite Order Is Omitted**:
   - *Two-coordinate shear (Adamus--Hajto--Tang, Example 6.2, p. 17)*: Specializing Example 6.2 of `arXiv:2612.39502v1` to $p = 2$ (with $X_1 \leftrightarrow y, X_2 \leftrightarrow x$), $H = (u, y + u^2, z)$ where $u = x + y^2$ lies in $\mathrm{JI}_3(K)$, fixes $(0, 0, 0)$, and moves only $(x, y)$, yet $\deg(H^k) = (2^{2k-1}, 2^{2k}, 1) \to \infty$, showing the finite-order hypothesis in Step 2a cannot be dropped.
   - *Nonlinear-coordinate-preserving conjugate $S H S$*: Conjugating $H$ by the involutive shear $S = (x, y, z + x^2) \in \mathrm{JI}_3(K)$ produces $S H S \in \mathrm{JI}_3(K)$ with nontrivial third-coordinate displacement, fixing $(0, 0, 0)$ and fixing the nonlinear coordinate $f = z + x^2$ ($(S H S)^*(f) = f$), while retaining infinite order, showing the finite-order hypothesis in Step 2b cannot be dropped even with a fixed point.

## Priority & Attribution Note

- **Source Attribution**: The target preprint is by **Elzbieta Adamus, Zbigniew Hajto, and Qiyue Tang** (`arXiv:2612.39502v1`, 23 December 2026; Claude and ChatGPT disclosed on p. 31 for discussion, symbolic checks, bibliography verification, and editing; an earlier header in this file abbreviated the authors to `E. Adamus, Z. Hajto, and Q. Tang`, and sibling directory `results/119_*` misexpanded `E. Adamus` and `Q. Tang`). The two-variable shear $H = (u, y + u^2, z)$ ($u = x + y^2$) is **Example 6.2** (p. 17) of Adamus, Hajto, and Tang (`arXiv:2612.39502v1`), credited to them directly; its nonlinear-coordinate conjugate $S H S$ and the unconditional vs. finite-order collapse dichotomy above are the new contributions of this entry.

## Independent Verification

Run in standard-library Python 3.9+ (exact $\mathbb{F}_2[x, y, z]$ sparse polynomial arithmetic verifying $JF = I_3$ and exact order $8$ for $(x + 1, y + x^2, z + x^2 y^2)$, non-identity Jacobian control $(x + 1, y + x, z + xy)$, order $4$ on the two sample quadratic shears $(x, y + x^2, z + y^2)$ and $(x + 1, y + x^2, z + y^2)$, invariance of $f = z + x^2$ under $S H S$, and exact degree growth $(2^{2k-1}, 2^{2k}, 1)$ of $H^k$ for $k = 1, \dots, 5$; general $3 \times 3$ Frobenius nilpotency $T^3 = 0$ and the Jung--van der Kulk finite-order collapses follow analytically from Steps 1--2; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, $11/11$ physical subprocess mutations killed in both modes):

```bash
python -B -S verify_adamus_hajto_tang_2612_39502_char2_ji3.py
python -B -S -O verify_adamus_hajto_tang_2612_39502_char2_ji3.py
```

## References

1. Elzbieta Adamus, Zbigniew Hajto, and Qiyue Tang, *Orders of polynomial automorphisms with constant Jacobian matrix in dimension three*, `arXiv:2612.39502v1 [math.AG]`, submitted 23 December 2026, 32 pp. (Theorem 1.1, p. 2; Question 5.14, p. 16; Example 6.2, p. 17; Section 7.3, p. 26). https://arxiv.org/abs/2612.39502
2. Heinrich W. E. Jung, *Uber ganze birationale Transformationen der Ebene*, Journal fur die reine und angewandte Mathematik **184** (1942), 161--174. https://doi.org/10.1515/crll.1942.184.161
3. W. van der Kulk, *On polynomial rings in two variables*, Nieuw Archief voor Wiskunde (3) **1** (1953), 33--41.
4. Shigeru Kuroda, *Polynomial Automorphisms of Characteristic Order and Their Invariant Rings*, Transformation Groups **30**(1) (2025), 299--329. https://doi.org/10.1007/s00031-022-09764-2
5. Shigeru Kuroda, *On Exponentiality of Automorphisms of $\mathbf{A}^n$ of Order $p$ in Characteristic $p > 0$*, Transformation Groups **31**(3) (2026), 3179--3207. https://doi.org/10.1007/s00031-026-09996-6
6. Elzbieta Adamus, Pawel Bogdan, Teresa Crespo, and Zbigniew Hajto, *Pascal finite polynomial automorphisms*, Journal of Algebra and Its Applications **18**(07) (2019), 1950124. https://doi.org/10.1142/S021949881950124X

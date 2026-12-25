# Sharp Collapse Theorems and Infinite-Order Counterexamples for Characteristic-2 Identity-Jacobian Automorphisms $\mathrm{JI}_3(K)$ (`arXiv:2612.39502v1`)

## Target Problem & Relation to `results/119_*`

**E. Adamus, Z. Hajto, and Q. Tang (`arXiv:2612.39502v1`, 23 Dec 2026)** (*JI_CJ_arXiv.tex*, lines 118–150, 1318–1325, 1397–1404, 2198–2204, Question 5.14) prove that every finite-order element of $\mathrm{JI}_3(K)$ in characteristic $2$ (polynomial automorphisms of $K[x,y,z]$ with identical Jacobian matrix $JF = I_3$) has order dividing $16$ (and dividing $8$ when a geometric fixed point exists), leaving open whether the factor-$2$ gap ($8$ vs. $16$ generally; $4$ vs. $8$ with a fixed point) can be bridged.

Complementing the order-$8$ non-triangulable construction in `results/119_adamus_2612_39502_char2_ji3_order8_nontriang_family`, this entry rigorously separates **unconditional** order collapses from those that **strictly require a finite-order hypothesis**, supplying explicit infinite-order counterexamples when the finite-order quantifier is omitted (Question 5.14 in general remains open):

1. **Unconditional Collapses (No Finite-Order Hypothesis Required)**:
   - **Single Frobenius Degree / $\deg F \le 2$ ($F^4 = \mathrm{id}$)**: In characteristic $2$, $JF = I$ forces every monomial in $F - X$ to have all even exponents; thus any $\deg F \le 2$ map has the pure Frobenius-additive form $X + c + M X^{[2]}$. For any $F(X) = X + c + M X^{[2^e]}$ ($e \ge 1$) with $T(X) = M X^{[2^e]}$, formal inversion $(I + T)^{-1} = \sum_{j \ge 0} T^j$ has distinct homogeneous degrees $2^{ej}$, so polynomial invertibility forces $T^N = 0$; strict descent of images over $\overline{K}$ forces $T^3 = 0$, hence $F^4 = \mathrm{id}$. (Boundary control: if only $\det J = 1$ is required, $G = (x+1, y+x, z+xy)$ has order $8$.)
   - **Displacement Contained in a Fixed $1$-Dimensional Constant Subspace ($F^2 = \mathrm{id}$)**: After linear change of coordinates, only one coordinate moves via a univariate automorphism over $K[y,z]$ with Jacobian $1$, hence a translation of order $\le 2$.
2. **Finite-Order Collapses (Finite-Order Hypothesis Strictly Necessary)**:
   - **Displacement Contained in a Fixed $2$-Dimensional Constant Subspace ($F^4 = \mathrm{id}$)**: Assuming $F$ has finite order, linear coordinate change leaves one coordinate $z$ fixed, reducing to a finite $2$-power-order automorphism of $\overline{K(z)}[x,y]$; applying van der Kulk's free-product decomposition and Bass–Serre tree center fixing over the algebraic closure $\overline{K(z)}$ (avoiding any imperfect-field obstacle, with polynomial identities descending directly) forces $F^4 = \mathrm{id}$. (Inclusion direction is essential: $F = (x+1, y+x^2, z+x^2y^2) \in \mathrm{JI}_3$ has full $3$D displacement span and exact order $8$.)
   - **Invariant Nonlinear Polynomial Coordinate Subalgebra ($F^8 = \mathrm{id}$; $F^4 = \mathrm{id}$ with a Geometric Fixed Point)**: Assuming $F$ has finite order and $F^*(\bar{K}[f]) = \bar{K}[f]$ for a (possibly nonlinear) polynomial coordinate $f$, $F^*(f) = f + b$ implies $(F^2)^*(f) = f$ (and $F^*(f) = f$ if a geometric fixed point exists); applying the plane lemma over $\overline{\bar{K}(f)}$ forces $F^8 = \mathrm{id}$ (resp. $F^4 = \mathrm{id}$).
3. **Explicit Infinite-Order Counterexamples Showing Finite Order Cannot Be Dropped**:
   - The composition of two elementary shears $H = (u, y + u^2, z)$ with $u = x + y^2$ lies in $\mathrm{JI}_3$, fixes the origin, and has displacement contained in the first $2$ coordinates, yet $\deg(H^k) = (2^{2k-1}, 2^{2k}, 1)$ grows strictly without bound (infinite order).
   - Conjugating $H$ by the involutive shear $S = (x, y, z + x^2)$ yields $S H S \in \mathrm{JI}_3$, still fixing the origin and preserving the **nonlinear** polynomial coordinate $f = z + x^2$, yet still of **infinite order**.

---

## Independent Verification

Run in standard-library Python 3.9+ (exact $\mathbb{F}_2[x,y,z]$ polynomial ring arithmetic, Jacobian matrix verification, exact order-$4$/$8$ iterations, and degree-growth verification of $H$ and $SHS$ up to $k=5$; pure 7-bit ASCII, LF, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `11/11` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_adamus_hajto_tang_2612_39502_char2_ji3.py
python -B -S -O verify_adamus_hajto_tang_2612_39502_char2_ji3.py
```

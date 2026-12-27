# Infinite Family of Pairwise Non-Conjugate Non-Triangulable Order-8 Automorphisms of $\mathbb{A}^3_K$ in Characteristic 2 (`arXiv:2612.39502v1`)

## Target Problem & Exact Scope

**Elzbieta Adamus, Zbigniew Hajto, and Qiyue Tang (`arXiv:2612.39502v1`, 23 Dec 2026)** (*Orders of polynomial automorphisms with constant Jacobian matrix in dimension three*) construct non-triangulable automorphisms of extremal order $p^3$ with Jacobian matrix $I_3$ in `Section 7.3` (`Proposition 7.11`) strictly under the odd-characteristic hypothesis $p > 2$ (fixing $b = (X_1^p - X_1)^p$), whereas their all-characteristic order-$p^3$ example in `Section 7.4` (`Example 7.17`) is triangular and `Section 5.4` (`Question 5.14`) leaves open whether every $2$-power order in $\operatorname{JI}_3(K)$ in characteristic $2$ divides $8$ (or $4$ with a geometric fixed point).

Here we give a complete, self-contained characteristic-$2$ construction of an **infinite family $\{F_r\}_{r \ge 1}$ of order-$8$ automorphisms in $\operatorname{JI}_3(K)$** over every field $K$ of characteristic $2$, characterize the exact parameter subring $K[x^4 + x^2]$, and prove full-group non-triangulability in $\mathrm{GA}_3(\overline{K})$ and pairwise non-conjugacy via a two-step Jung-van der Kulk unique-coordinate-line argument.

*Honest Scope Note*: This construction is a new characteristic-$2$ family outside Section 7.3 of `arXiv:2612.39502v1`; it does **not** settle `Question 5.14` (upper bounds on all $2$-power orders in $\operatorname{JI}_3(K)$).

---

## Main Unconditional Theorems

Independently constructed and cross-verified via two zero-shared derivations over an arbitrary field $K$ of characteristic $2$ ($k = \overline{K}$, coordinates $(x, y, z)$, and $q := b(x)y + z^2$):

1. **Theorem 1 (Exact Parameter Subring & Order-$8$ Law)**:
   For $b \in K[x]$ and $r \ge 1$, define
   $$F_r(x, y, z) := \bigl(x + 1,\; y + 1 + b(x)^{2r - 1} x^4 q^4,\; z + x^2 + b(x)^r x^2 q^2\bigr).$$
   - **Jacobian Identity**: $J_{F_r} = I$ holds if and only if $b' = 0$, i.e. $b \in K[x^2]$ (even over imperfect fields $K$).
   - **Necessity of Translation Invariance**: If $0 \neq b(x + 1) \neq b(x)$, degree tracking in $K(x)[q_0, z_0]$ yields $\deg q_n = 4^n$ and $\deg z_n = 2 \cdot 4^{n - 1}$ for all $n \ge 1$, so $F_r$ has infinite order.
   - **Exact Finite-Order Parameter Ring**: $K[x^2] \cap K[x^2 + x] = K[x^4 + x^2]$. For every non-constant $b \in K[x^4 + x^2] \setminus K$ and every $r \ge 1$, putting $\sigma = F_r^*$ and $U = \sigma^2$:
     $$\sigma q = q + b + x^4, \qquad U q = q + 1, \qquad U^2(x, y, z) = \bigl(x,\; y + b^{2r - 1},\; z + b^r\bigr),$$
     so $F_r^4 \neq \mathrm{id}$, $F_r^8 = \mathrm{id}$ (with explicit polynomial inverse $F_r^7$), and the fourth difference ideal is $(b^{2r - 1}, b^r) = (b^r)$ (valid for all $r \ge 1$, including $r = 1$).

2. **Theorem 2 (Characteristic-$2$ Planar Order-$4$ Unique Stable Coordinate Line Lemma)**:
   Over any field $E$ of characteristic $2$, if $g \in \mathrm{Aut}_E E[u, v]$ has exact order $4$ and stabilizes a one-variable coordinate subring $E[u]$, then $E[u]$ is the **unique** $g$-stable coordinate subring of $E[u, v]$.
   *Proof*: In the Jung-van der Kulk amalgamated-product coset tree for $\mathrm{Aut}_E E[u, v] = A *_C T$, any $g$-fixed affine vertex gives a linear part $M$ with $(M - I)^4 = 0$ and $M \neq I$ (translations have order $\le 2$ in characteristic $2$), hence a single nontrivial $2 \times 2$ unipotent Jordan block with a unique invariant dual line; thus every fixed affine vertex has at most one fixed triangular neighbor. Two distinct fixed triangular vertices would create a fixed affine vertex on their simple connecting path with two fixed triangular neighbors, contradiction. (This proof accommodates affine order-$4$ automorphisms such as $(u + 1, v + u)$ without appealing to odd-characteristic rigidity.)

3. **Theorem 3 (Full-Group Non-Triangulability in $\mathrm{GA}_3(\overline{K})$ via Two-Step Locking)**:
   For every non-constant $b \in K[x^4 + x^2] \setminus K$ and every $r \ge 1$, $F_r$ is **not triangulable in the full group $\mathrm{GA}_3(\overline{K})$**:
   - Assuming triangulation in arbitrary polynomial coordinates $(Y_1, Y_2, Y_3)$ ($B = k[Y_1, Y_2]$, $w = Y_3$), the fourth difference ideal forces $(C) = (b^r)$ and hence $b(x)^r \in B \implies x \in B$.
   - Over $E = \overline{k(x)}$, $D = B \otimes_{k[x]} E$ satisfies $D[w] = E[q, z]$; normality plus univariate Luroth and $\mathbb{P}^1_E \to \mathbb{P}^1_E$ surjectivity yield $D = E[S]$. Applying **Theorem 2 a first time** to the order-$4$ planar automorphism $U$ gives $D = E[q]$, whence faithful descent and $z$-degree comparison force $B = k[x, q]$ (simultaneously eliminating every polynomial $Y_2$ of positive degree $m \ge 1$ in the $U^2$-invariant $\xi = (z/c)^2 + z/c$ without relying on unreduced Artin-Schreier genus bounds, where quintic cancellation $qt^2 + t^3 = (qt)^2$ can drop fiber genus to $1$).
   - Applying **Theorem 2 a second time** to the order-$4$ automorphism $\sigma|_B$ on the unreduced $2$-dimensional ring $B = k[x, q] = k[Y_1, Y_2]$ gives $k[x] = k[Y_1]$ unconditionally (covering constant shift $d(Y_1) = d_0 \neq 0$ as well).
   - Finally, at any root $b(\alpha) = 0$, $b' = 0$ forces $dq = b\,dy = 0$ on the hyperplane $x = \alpha$, so $dY_1 \wedge dY_2 = 0$ on $x = \alpha$, contradicting invertibility of the Jacobian of $(Y_1, Y_2, Y_3)$.

4. **Theorem 4 (Pairwise Non-Conjugacy via Exact Fixed-Scheme Multiplicity)**:
   Fix any non-constant $b = u_0 \prod_\alpha (x - \alpha)^{e_\alpha} \in K[x^4 + x^2] \setminus K$. The fixed-point scheme $\operatorname{Fix}(F_r^4)$ is defined by $(b^r)$, so the local ring at the generic point of each irreducible plane component $x = \alpha$ has length exactly $r e_\alpha = r \operatorname{ord}_\alpha b$ (equal to $2r$ for $b = x^4 + x^2$, and $4r$ for $b = (x^4 + x^2)^2$). Conjugacy preserves this finite multiset of generic lengths and in particular its minimum $r \min_\alpha e_\alpha$, distinguishing all $r \ge 1$.

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `19/19` isolated physical subprocess mutations killed):

```bash
python -B -S verify_adamus_2612_39502_char2_order8.py
python -B -S -O verify_adamus_2612_39502_char2_order8.py
```

## References

- *Companion repository entry*: `results/144_adamus_hajto_tang_2612_39502_char2_ji3_collapses_and_infinite_order_counterexamples` (committed `2026-12-25T00:26:39Z`, `+6,271 s` later) establishes complementary degree/subspace collapse bounds and infinite-order counterexamples $H, SHS \in \operatorname{JI}_3(K)$ in characteristic $2$.

1. Elzbieta Adamus, Zbigniew Hajto, and Qiyue Tang, *Orders of polynomial automorphisms with constant Jacobian matrix in dimension three*, `arXiv:2612.39502v1` [math.AG] (23 Dec 2026), 32 pp. (Question 5.14, Section 7.3 Proposition 7.11, and Section 7.4 Example 7.17).
2. Heinrich W. E. Jung, *Uber ganze birationale Transformationen der Ebene*, Journal fur die reine und angewandte Mathematik **184** (1942), 161-174, DOI: `10.1515/crll.1942.184.161`.
3. W. van der Kulk, *On polynomial rings in two variables*, Nieuw Archief voor Wiskunde (3) **1** (1953), 33-41.
4. Jean-Pierre Serre, *Trees*, Springer-Verlag, Berlin-Heidelberg, 1980, DOI: `10.1007/978-3-642-61856-7`.
5. Arno van den Essen, *Polynomial Automorphisms and the Jacobian Conjecture*, Progress in Mathematics **190**, Birkhauser, Basel, 2000, DOI: `10.1007/978-3-0348-8440-2`.
6. Shreeram S. Abhyankar, William Heinzer, and Paul Eakin, *On the uniqueness of the coefficient ring in a polynomial ring*, Journal of Algebra **23** (1972), no. 2, 310-342, DOI: `10.1016/0021-8693(72)90134-2`.
7. Elzbieta Adamus, Pawel Bogdan, Teresa Crespo, and Zbigniew Hajto, *Pascal finite polynomial automorphisms*, Journal of Algebra and Its Applications **18** (2019), no. 7, 1950124, DOI: `10.1142/S021949881950124X`.
8. Shigeru Kuroda, *Polynomial Automorphisms of Characteristic Order and Their Invariant Rings*, Transformation Groups **30** (2025), no. 1, 299-329, DOI: `10.1007/s00031-022-09764-2`.
9. Stefan Maubach, *Invariants and conjugacy classes of triangular polynomial maps*, Journal of Pure and Applied Algebra **219** (2015), no. 12, 5206-5224, DOI: `10.1016/j.jpaa.2015.05.001`.

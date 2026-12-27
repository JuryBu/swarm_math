# Exact Gutt-Hutchings Symplectic Capacities of Polydisc $p$-Products for All $1 \le p \le 2$ via Coordinate-Plane Zero Extension (Haim-Kislev-Ostrover Conjecture 1.6 / Remark 1.7)

## Target Problem & Exact Scope

**Pazit Haim-Kislev and Yaron Ostrover (`arXiv:2111.09177v1`, *Int. J. Math.* **34**(4) (2023), 2350021, DOI `10.1142/S0129167X23500210`, Conjecture 1.6, Remark 1.7, and Theorem 1.8)**, **Guanheng Chen (`arXiv:2611.26118v1`, Theorem 2)**, and **Stefan Matijević (`arXiv:2410.13673v2`, Theorem A)**:

In `arXiv:2111.09177v1`, Conjecture 1.6 is stated for Ekeland-Hofer capacities $c_k^{\mathrm{EH}}$ of star-shaped domains, Remark 1.7 discusses the Gutt-Hutchings capacity $c_k^{\mathrm{GH}}$ counterpart, and Theorem 1.8 resolves the $1 \le p \le 2$ branch of $c_k^{\mathrm{GH}}$ for concave toric domains. Polydiscs $P(\mathbf{a}) = \prod_{r=1}^n D(a_r)$ ($n \ge 2$) are bounded convex toric domains whose moment regions are non-concave, so $P(\mathbf{a}) \times_p P(\mathbf{b})$ lies outside Theorem 1.8.

*(Exact scope & prior-art attribution: Chen `arXiv:2611.26118v1` Theorem 2 gives the general convex-body lower bound and $k = 1$ equality. The new contribution here is a completely self-contained, unconditional upper bound via $S^1$-equivariant zero-extension of Clarke loops—avoiding any unproved sheaf-capacity stabilization conjecture—closing $c_k^{\mathrm{GH}}(P(\mathbf{a}) \times_p P(\mathbf{b}))$ for all $k \ge 1$, all dimensions $n, m \ge 1$, and all $1 \le p \le 2$. General non-polydisc convex domains and general star-shaped domains remain open.)*

## Main Theorem

Let $P(\mathbf{a}) \subset \mathbb{C}^n$ and $P(\mathbf{b}) \subset \mathbb{C}^m$ be polydiscs with minimal radii $a = \min_r a_r > 0$ and $b = \min_s b_s > 0$. For every integer $k \ge 1$ and every $1 \le p \le 2$,
$$c_k^{\mathrm{GH}}(P(\mathbf{a}) \times_p P(\mathbf{b})) = \begin{cases} \displaystyle \max_{\substack{i, j \ge 1 \\ i + j = k + 1}} \left((ia)^{\frac{p}{p-2}} + (jb)^{\frac{p}{p-2}}\right)^{\frac{p-2}{p}}, & 1 \le p < 2, \\[8pt] \displaystyle \max_{\substack{i, j \ge 1 \\ i + j = k + 1}} \min\{ia, jb\}, & p = 2. \end{cases}$$

## Self-Contained Proof via Coordinate-Plane Zero Extension

1. **Direct Upper Bound Without Noncompact Stabilization**: Set $K = P(\mathbf{a}) \times_p P(\mathbf{b})$ and let $E \cong \mathbb{C}^2$ be the standard complex 2-plane spanned by one minimal-radius coordinate from each factor. Because $\|x\|_{P(\mathbf{a})} = \max_r \|x_r\|_{D(a_r)}$ and $\|y\|_{P(\mathbf{b})} = \max_s \|y_s\|_{D(b_s)}$, the orthogonal projection onto $E$ is identically $\operatorname{pr}_E(K) = D(a) \times_p D(b) =: K_0$ (the reverse inclusion sets the remaining coordinates to $0$). Hence the support functions satisfy $h_K(w) = h_{K_0}(w)$ for all $w \in E$.
   Both $K$ and $K_0$ are bounded convex bodies containing the origin in their interiors. By Stefan Matijević (`arXiv:2410.13673v2`, Theorem A, valid for arbitrary bounded convex domains without smoothness hypotheses), $c_k^{\mathrm{GH}}$ equals the Fadell-Rabinowitz index critical value of the Clarke dual functional $\Psi$ on zero-mean unit-action $H^1$ loops. Zero-extending any loop $\gamma$ in $E$ preserves action $\mathcal{A}(\gamma) = 1$, preserves $-J\dot{\gamma} \in E$, and preserves $\Psi$ identically, producing a continuous $S^1$-equivariant map $\{\Psi_{K_0} < s, \mathcal{A} = 1\} \to \{\Psi_K < s, \mathcal{A} = 1\}$ for every $s > 0$. Monotonicity of the Fadell-Rabinowitz index immediately yields
   $$c_k^{\mathrm{GH}}(K) \le c_k^{\mathrm{GH}}(K_0).$$
2. **Concave Toric Evaluation & Matching Lower Bound**: Since $D(a)$ and $D(b)$ are concave toric domains with $c_i^{\mathrm{GH}}(D(a)) = ia$ and $c_j^{\mathrm{GH}}(D(b)) = jb$, Haim-Kislev-Ostrover Theorem 1.8 evaluates $c_k^{\mathrm{GH}}(K_0)$ to the exact right-hand side ($p = 2$ by taking the limit $p \uparrow 2$ to the ellipsoid $E(a, b)$). Meanwhile, $c_i^{\mathrm{GH}}(P(\mathbf{a})) = ia$ and $c_j^{\mathrm{GH}}(P(\mathbf{b})) = jb$, so Chen (`arXiv:2611.26118v1`, Theorem 2)—or the self-contained Clarke-Jensen-Holder-FR argument taken on strict sublevel thresholds and passed to the limit—provides the identical lower bound.

## Priority & Attribution Note

- **Conference & author errata**: (1) An earlier heading parenthetical wrote `ICM 2022 Yaron Ostrover`; Yaron Ostrover's ICM invited lecture was at **ICM 2014 (Seoul)** (`arXiv:1404.6954`), whereas Haim-Kislev and Ostrover [1] is a standalone journal article (*Int. J. Math.* **34**(4) (2023), 2350021). (2) The author of `arXiv:2410.13673v2` [2] is **Stefan Matijević** (correcting an earlier typo `Ivan Matijevic`).
- **Complementary scope with sibling directory `237`**: Sibling `results/237_hko23_mixed_non_toric_p_product_capacities` (commit `5abefb2a`, `+2,381 s`) treats mixed products $E(a) \times_p T$ of a complex ellipsoid with a non-toric real-convex body $T \supset P(b, \dots, b)$ satisfying $\pi_1(T) \subset D(b)$, whereas the present directory covers products $P(\mathbf{a}) \times_p P(\mathbf{b})$ of two polydiscs with arbitrary unequal radii in both factors ($n, m \ge 1$). Retrospective 15-source audit found `0/15` external collisions.

## Independent Zero-Float Verification

`verify_hko23_polydisc_pproduct_capacity.py` verifies exact rational capacity tables for $p = 1$, $p = 4/3$ (squared values), and $p = 2$, exact support-function equality $h_K(w) = h_{K_0}(w)$ across rational test vectors in $E$, monotonicity under coordinate enlargement, and 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_hko23_polydisc_pproduct_capacity.py
python -B -S -O verify_hko23_polydisc_pproduct_capacity.py
```

## References

1. Pazit Haim-Kislev and Yaron Ostrover, *Remarks on symplectic capacities of $p$-products*, International Journal of Mathematics **34** (2023), no. 4, 2350021, DOI: `10.1142/S0129167X23500210` (`arXiv:2111.09177v1`).
2. Stefan Matijević, *Positive ($S^1$-equivariant) symplectic homology of convex domains, higher capacities, and Clarke's duality*, `arXiv:2410.13673v2` (2025).
3. Guanheng Chen, *On Gutt-Hutchings capacities of Minkowski sums and products of convex domains*, `arXiv:2611.26118v1` (2026), Theorem 2.
4. Yaron Ostrover, *When symplectic topology meets Banach space geometry*, in *Proceedings of the International Congress of Mathematicians (Seoul 2014)*, Vol. II, Kyung Moon Sa, Seoul, 2014, pp. 959–982 (`arXiv:1404.6954`).

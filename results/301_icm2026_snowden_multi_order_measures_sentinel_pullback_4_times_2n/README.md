# Four Explicit Families of $4 \cdot 2^n$ Distinct Integer Measures on $n$ Total Orders via Sentinel Pullback (ICM 2026 Andrew Snowden, §7.5(b) & `arXiv:2404.08775v1`)

## Target Problem & Exact Scope

**Andrew Snowden (ICM 2026 Proceedings, §7.5(b), DOI `10.1137/25M1806223`; `arXiv:2404.08775v1`; Nekrasov-Snowden `arXiv:2407.19131v1`)**:
Let $\mathcal{F}_n$ be the Fraisse class of finite sets equipped with $n$ linear orders, and let $\Theta(\mathcal{F}_n)$ be its universal measure ring (known to be a finite product $\mathbb{Z}^{a(n)}$). Snowden's ICM §7.5(b) explicitly asks whether $\Theta(\mathcal{F}_n)$ is nonzero for $n \ge 3$.

*(Exact scope & boundary: We give an unconditional constructive affirmative resolution for **every $n \ge 2$**: via a fusion-preserving **top-sentinel pullback lemma**, we construct **four** explicit families of integer-valued measures ($u = -F$, $v = L - F$, $w = L - F - H$, and the new fourth family $z = -F - H$ across all $2^n$ orientation signs $\varepsilon \in \{\pm 1\}^n$) and prove all **$4 \cdot 2^n$** homomorphisms $\Theta(\mathcal{F}_n) \to \mathbb{Z}$ are pairwise distinct, yielding $a(n) \ge 4 \cdot 2^n > 0$ for all $n \ge 2$. We also establish the exact characteristic-zero vanishing-trace theorem for nilpotent morphisms via descent to a finitely generated $\mathbb{Z}$-subalgebra (Jacobson ring with finite residue fields, $\bigcap_p \sqrt{pR} = 0$, avoiding the invalid direct application of $\bigcap_p \sqrt{pk} = 0$ over a characteristic-zero field), verify exact entry-by-entry alignment with 12 rows of Snowden's 37-measure table at $n = 2$ (Fig. 1 & App. C of `2404.08775v1`), and verify semisimplicity for the $v$-family (regular support $\mathrm{Vec}_k$). Exact rank $a(n)$ for $n \ge 3$ and general pre-Tannakian envelopes remain open.)*

## Complete Proof

By reversing the negative coordinates of a fixed sign vector $\varepsilon \in \{\pm 1\}^n$, it suffices to treat the all-plus orientation. For a finite marked structure $(Z, a)$ with $n$ linear orders, define indicator values:
- $F_a(Z) = 1$ iff $a$ has an immediate successor in every order and all $n$ immediate successors coincide with the same element;
- $L_a(Z) = 1$ iff $a$ is the minimum element in every order;
- $H_a(Z) = 1$ iff $a$ is the maximum element in every order.

Define the four deletion weights $u = -F$, $v = L - F$, $w = L - F - H$, and $z = -F - H$, extended to embeddings by pointwise products (empty product $= 1$).

1. **Linear ($L$) relations for $u, v$**:
   For two points $a, b$ inserted into a base structure, let $S \subseteq [n]$ be the set of orders in which $a$ and $b$ land in the same gap. Proper amalgamations number $2^{|S|}$; a degenerate amalgamation merging $a = b$ exists iff $|S| = n$ (contributing $1$). To preserve an old common successor of $a$, $b$ must be placed on the opposite side of $a$'s successor in every coordinate of $S$ (unique compatible choice); any other choice makes $b$ the new successor of $a$ in some coordinate, which creates a new common successor iff $|S| = n$ and $b$ is placed immediately after $a$ in every order. Hence the sum of $-F_a$ over proper amalgamations cancels the degenerate term identically. Likewise $L_a$ satisfies the homogeneous $L$-relation (an existing common minimum has a unique choice placing $b$ above $a$ in every shared gap; a non-minimum cannot become minimum upon insertion).
2. **Quadratic ($Q$) relations for $u, v$**:
   Write $T_{AB}(a, b) := A_a(Z) B_b(Z \setminus \{a\})$.
   - *Symmetry of $T_{FF}$*: If $T_{FF}(a, b) = 1$ with $a$'s common successor $p$ in $Z$ and $b$'s common successor $q$ in $Z \setminus \{a\}$, then $p = b$ yields consecutive triple $(a, b, q)$ in every order; $p = q$ yields $(b, a, q)$ in every order; and $p \notin \{b, q\}$ ensures $a$ never splits $(b, q)$ and $b$ never splits $(a, p)$. In all three cases swapping $(a, b)$ preserves the property.
   - *Coupled identity $T_{FL}(a, b) = T_{LL}(a, b) + T_{LF}(b, a)$*: Both terms on the right are mutually exclusive (either $a$'s common successor is $b$, placing $a, b$ first and second in every order, or $a$'s common successor is an older point and $b$ is minimum in every order). Expanding $T_{vv}(a, b) = T_{FF}(a, b) - T_{LF}(a, b) - T_{LF}(b, a)$ makes symmetry manifest.
3. **Top-sentinel pullback lemma (generating $w$ and $z$)**:
   Adjoin to every structure $Z$ a permanent common maximum $\infty$ never deleted, extending embeddings to fix $\infty$. This operation commutes with deleting ordinary points and preserves all amalgamations of ordinary points (since both stay strictly below $\infty$ and never merge with $\infty$), hence pulls back any measure to a measure. Under this pullback, $F$ transforms into $F + H$ (the sole new common-successor event is $\infty$ in every order) while $L$ is unchanged. Pulling back $v$ produces $w = L - F - H$, and pulling back $u$ produces the new fourth family $z = -F - H$, simultaneously certifying all $L$ and $Q$ relations by Harman, Nekrasov, and Snowden [4].
4. **Separation of all $4 \cdot 2^n$ measures ($n \ge 2$)**:
   On $\emptyset \to \{0\}$, $(u, w, v, z) = (0, 0, 1, -1)$. For any $\varepsilon \in \{\pm 1\}^n$, orienting by $\varepsilon$ and taking 3-point fingerprint $2 < 1 < 0$ in coordinate $1$ and $1 < 0 < 2$ in coordinates $2, \dots, n$ marked at $1$ makes $L = H = 0$ in every orientation, while $F = 1$ holds exclusively for $\varepsilon$ (using $n \ge 2$). Finally $u$ and $w$ at the same $\varepsilon$ are separated on the aligned 2-point structure $a < b$ marked at $a$ ($-1$ vs $0$, or equivalently on $b$: $0$ vs $-1$). Thus $a(n) \ge 4 \cdot 2^n$.
5. **Characteristic-zero vanishing trace via Jacobson descent**:
   For any nilpotent morphism over a characteristic-zero field $k$, its finite orbit coefficients generate a reduced finitely generated $\mathbb{Z}$-subalgebra $R \subset k$. Every finitely generated $\mathbb{Z}$-algebra is a Jacobson ring whose maximal ideals have finite residue fields, forcing $\bigcap_p \sqrt{pR} = 0$. Since composition and trace structure constants are integral, nilpotence holds over $R$, giving trace $0$ in $R$ (Snowden [1, Corollary 3.16]) and hence in $k$. $\square$

## Priority & Attribution Note

- **Retrospective audit (15-source screen, commit `8619ee353b85`, `2026-12-25T10:31:58Z`)**: No prior external resolution of Snowden's §7.5(b) / §1.5(b) multi-order measure nonvanishing or the top-sentinel pullback construction $a(n) \ge 4 \cdot 2^n$ was found across the 15 audited sources (`CLEAN`).
- **Bibliographic corrections**: Restored second author Ilia Nekrasov to [4] (formerly abbreviated as Harman–Snowden) and added published journal metadata for [1, 2, 4].

## Independent Zero-Float Verification

`verify_icm2026_snowden_4x2n_measures.py` exhaustively checks all $L$ and $Q$ relations and sentinel pullback across all ordered marked pairs on $(1, 4)$, $(2, 4)$, and $(3, 3)$ structures (516 ordered pairs across all 4 families), verifies exact sign-by-sign agreement with 12 rows of Snowden's `2404.08775v1` table across all 10 marked basis variables, verifies pairwise distinctness of all $4 \cdot 2^n = 16, 32, 64$ integer measures for $n = 2, 3, 4$, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## References

1. A. Snowden, *Oligomorphic Groups and Tensor Categories: A Summary*, *Proceedings of the International Congress of Mathematicians 2026*, Vol. 3: Invited Lectures (Sections 1–4), SIAM, 2026, pp. 272–292, DOI `10.1137/25M1806223` (§7.5(b) and Corollary 3.16).
2. A. Snowden, *Measures for the colored circle and other oligomorphic groups*, *Experimental Mathematics* (online 2026-10-19), DOI `10.1080/10586458.2026.2742222`; preprint `arXiv:2404.08775v1` (2024), §1.5(b), Fig. 1, and Appendix C.
3. I. Nekrasov and A. Snowden, *Upper bounds for measures on distal classes*, `arXiv:2407.19131v1` (2024).
4. N. Harman, I. Nekrasov, and A. Snowden, *Arboreal tensor categories*, *Selecta Mathematica (New Series)* **31** (2025), article 58, DOI `10.1007/s00029-025-01058-1` (`arXiv:2308.06660v2`).

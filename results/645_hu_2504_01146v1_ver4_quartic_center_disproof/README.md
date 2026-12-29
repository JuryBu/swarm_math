# 645 — Tensor-Square Obstruction to Quartic Central Polynomials in $\mathrm{Ver}_4^+$ (Hu, *J. Algebra* 2026, Conjecture 5.4 / MIT Thesis Conjecture 2.10.4)

## Target Problem

- **Source**: S. Hu, *Lie algebras in $\mathrm{Ver}_4^+$*, *Journal of Algebra* **689** (2026), 112–158 (`doi:10.1016/j.jalgebra.2025.09.038`, `arXiv:2504.01146v1`, Conjecture 5.4) and S. Hu, MIT Ph.D. thesis (2026, `hdl:1721.1/174601`, §2.10.1, Conjecture 2.10.4).
- **Statement**: In the symmetric tensor category $\mathrm{Ver}_4^+$ over a field of characteristic $2$, does every non-invariant $X \in \mathfrak{gl}(V)$ admit a degree-four central element in $U(\mathfrak{gl}(V))$ of the form $\iota(X)^4 + \iota(X^{[2]})^2 + F(\iota(X), \iota(X^{[2]}), \iota(X'))$?

## Main Result

- **Explicit counterexample family for every prescribed degree bound $h \ge 1$ (refuting the non-scalar / nonzero quartic-symbol / surviving-$\iota(X)^4$ reading at $h=4$)**:
  - Let $V = k[t,u]/(t^2, u^{h+1}) \simeq 2\mathbf{1} + hP$ with $D(t)=u, D(u)=0$, and let $X = L_t$ (so $X^{[2]}=0$, $B = X' = L_u \ne 0$, $B'=0$, $[\iota(X),\iota(B)]=0$).
  - On the tensor square $V\otimes V$, the braided diagonal action $T_a = a\otimes 1 + 1\otimes a + D\otimes a'$ satisfies $T_B = u_1+u_2$ and $T_X^2 = u_1u_2$.
  - Testing the single invariant projection $e$ ($e'=0$, necessary for ordinary, braided, and invariant centrality simultaneously) on the single vector $w = 1\otimes u$ produces linearly independent commutators for all $\frac{h(h+3)}{2}$ nonconstant commutative monomials $\iota(X)^i\iota(B)^j$ ($1\le i+j\le h$) via unit-pivot triangular leading terms over $\mathbb{F}_2$ (hence over every field of characteristic $2$).
  - At $h=4$ ($V \simeq 2\mathbf{1}+4P$), all $14$ nonconstant monomials are linearly independent, and the single coordinate $u^2\otimes u^3$ isolates $[T_e, T_X^4]w$ with coefficient $1$ (and $0$ on every other monomial of degree $\le 4$). Consequently, no scalar-coefficient correction of word length $\le 4$ (even depending on $X$) yields a non-scalar central element, and there is no uniform word-length bound across varying $(V,X)$.

## Independent Verification & Audit

- **Independent zero-code blind review**: Passed with **`0 P0`**; all `1 P1` (explicit separation of three "degree four" interpretations: syntactic cancellation vs. formal nonzero pre-specialization vs. post-specialization non-scalar value / nonzero quartic symbol / surviving $\iota(X)^4$) and `2 P2` (deriving the $b'a'$ derivative order from the braiding while explaining Hu v1 §7.1 vs. MIT thesis p. 70, and making the word-length vs. filtration-degree quantifiers explicit) were fully incorporated.
- **Dual clean-room offline Python 3.9+ standard-library verifiers** (byte-identical stdout under `-B -S` and `-B -S -O`, empty stderr):
  - `verify_ver4_central_poly.py`: 609 ordered matrix-unit exchange relations across 4 small $(m,n)$ cases, free special Lie weights 1–4 (465 PBW relations), exact tensor-square AND exact PBW normal-form rank `14/14` on the 100-generator $h=4$ witness, determinant-1 quartic minor, and `33/33` physical single-line source mutations rejected (`--mutate`).
  - `independent_verify_ver4.py`: independent blind-referee clean-room verifier checking all 609 ordered pairs under both braiding placements plus one-sided order-reversal negative controls, witnesses for $h=1..6$ (full ranks $2,5,9,14,20,27$), determinant-1 quartic minor, and enlarged 34-triple stress test.

## Files

- `paper.md` — Complete self-contained disproof manuscript.
- `verify_ver4_central_poly.py` — Primary offline verifier (`33/33` mutations killed).
- `independent_verify_ver4.py` — Independent blind-referee clean-room verifier.

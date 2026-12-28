# Cosemisimplicity and Noncommutative Cosemisimple Hopf Quotients of $H_1(n)$ (Buzaglo–Rogalski Q8.9 & Bichon Q8.4)

## Target Problems

- **Source 1**: L. Buzaglo and D. Rogalski, *Coactions of cocommutative Hopf algebras on skew polynomial rings*, [arXiv:2606.04917v1](https://arxiv.org/abs/2606.04917v1), Section 8.2, **Question 8.9** (`cocommutative.tex`, lines 1815–1817, PDF p. 39):
  > Let $n \ge 3$. Is $H_1(n)$ cosemisimple? If not, are there any noncommutative cosemisimple Hopf quotients of $H_1(n)$?
- **Source 2**: J. Bichon (**Question 8.4** in [arXiv:2606.04917v1](https://arxiv.org/abs/2606.04917v1), `cocommutative.tex`, lines 1755–1757; cf. Walton–Wang, Math. Z. 284 (2016), **Question 2.21**):
  > Is there an infinite-dimensional, noncommutative, cosemisimple, involutive Hopf algebra which coacts inner-faithfully on a commutative domain?

## Result Summary

Over any algebraically closed field $k$ of characteristic zero, we settle **both clauses** of Question 8.9 (and simultaneously provide an explicit affirmative answer to Bichon's Question 8.4 / Walton–Wang Question 2.21) (`proof.md`):

- **Clause 1 — Negative (Theorem 1, Direct Non-Splitting Over $H_1(n)$)**: For every $n \ge 3$, the finite-dimensional right $H_1(n)$-comodule extension $0 \to \ker(m) \to V \otimes V \xrightarrow{m} S^2 V \to 0$ (with $\ker(m)$ carrying its inherited comodule structure) does **not** split, so $H_1(n)$ is **not cosemisimple**. Corestricting a putative section $s$ to the classical quotient $\mathcal{O}(\mathrm{GL}_n)$ uniquely locks $s(x_i x_j) = \frac{1}{2}(x_i \otimes x_j + x_j \otimes x_i)$ by torus weights and elementary polarization, whereas corestricting the *same* section to Buzaglo–Rogalski's free-shear quotient $U(\mathfrak{f}_2)$ yields the nonzero free-word defect $(ab - ba)/2$ on $x_3^2$. (This proves non-splitting directly at the source without fallaciously lifting non-cosemisimplicity from a quotient.)
- **Clause 2 — Affirmative (Theorem 2, Explicit $\mathrm{SL}_3$ Abelian-Unipotent Two-Cocycle Quotient)**: Inflating the terminating exponential two-cocycle $J = \exp(-(E_{13}\otimes E_{23} - E_{23}\otimes E_{13}))$ from the commuting unipotent subgroup $\mathbb{G}_a^2 \subset \mathrm{SL}_3$ to $C = \mathcal{O}(\mathrm{SL}_3)$ yields an algebraic Hopf algebra $K$ with **unchanged coalgebra** (hence infinite-dimensional and cosemisimple by complete reducibility of rational $\mathrm{SL}_3$-representations in char $0$) and **unchanged antipode** $S_K = S_C$ (hence involutive, $S_K^2 = \mathrm{id}$). Its exact star commutator $[t_{ij}, t_{kl}]_\star = 2(\delta_{i1}\delta_{k2} - \delta_{i2}\delta_{k1})t_{3j}t_{3l} - 2\delta_{j3}\delta_{l3}(t_{i1}t_{k2} - t_{i2}t_{k1})$ is alternating in $(i,k)$—so ordinary polynomial relations $z_j z_l = z_l z_j$ hold identically—while $[t_{11}, t_{22}]_\star = 2 t_{31} t_{32} \ne 0$. Invertibility of $\exp(D)$ on the finite-dimensional spaces $C_d \otimes C_1$ proves $\{t_{ij}\}$ star-generate all of $K$, giving a surjective Hopf morphism $H_1(n) \twoheadrightarrow K$ for all $n \ge 3$ and an inner-faithful coaction on $k[x_1,\dots,x_n]$. (Over $\mathbb{C}$, $K$ admits no compact quantum group Hopf-$*$ structure, consistent with Etingof–Goswami–Mandal–Walton Cor. 2.8.)
- **Explicit Structural Identification Over $\mathbb{C}$**: Computing the transported volume tensors under $F_3 = \exp(r_{12}+r_{13}+r_{23})$ gives $e = v$, $E = \lambda - 2(x^3)^{\otimes 3}$, and $Q = I$, identifying $K$ over $\mathbb{C}$ (up to exchanging the two fundamental representations) with **case I.b in Ohn (1999, J. Algebra 213, §10.1)** (corresponding to **Ewen–Ogievetsky 1994, §4.1, $(B_2)$ at $u=1$**).

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript against the official arXiv v1 TeX source (`cocommutative.tex`, 150,327 bytes, SHA-256 `25d7ae8e01e63612501430723a007141b14d54be59d386af876a5c302fab8e2f`; v2 abs/src/pdf all confirmed HTTP 404) and public literature indexes, reporting **0 P0 (fatal), 1 P1 (major attribution/identification), and 2 P2 (minor)** items (priority classification: `OVERLAP_SUBSTANTIAL` via Ohn 1999 case I.b and Ewen–Ogievetsky 1994 $(B_2)$, with no prior resolution of the source non-splitting theorem or explicit connection to Questions 2.21/8.4/8.9 located). All three revisions are incorporated in `proof.md`:

1. **P1 (Identification with Ohn case I.b & Ewen–Ogievetsky $(B_2)$, Abstract & Section 3)**: Explicitly identified $K$ over $\mathbb{C}$ with Ohn (*J. Algebra* 213 (1999), 721–756, Def. 1.1, Lemma 5.1, Prop. 8.1, Thm. 9.1, §10.1 Case I.b) and Ewen–Ogievetsky (`q-alg/9412009`, §4.1, pp. 17–18, $(B_2)$ at $u=1$) via the exact volume-tensor transport $e = v$, $E = \lambda - 2(x^3)^{\otimes 3}$, $Q = I$, clearly distinguishing implicit complex existence from the source non-splitting proof, elementary char-0 twist realization, and explicit resolution of Questions 8.9/8.4/2.21 (and noting Kulish–Lyakhovsky–Samsonov's one-sided exponent difference).
2. **P2.1 (Inherited kernel comodule structure, Section 1)**: Stated explicitly that $\ker(m) \subset V \otimes V$ carries its inherited right $H$-comodule structure without assuming the ordinary tensor flip is an intertwiner.
3. **P2.2 ($D^2$ on tensors vs. after multiplication, Section 2)**: Distinguished the non-vanishing tensor derivative $D^2(t_{13}\otimes t_{23}) = -2(t_{31}\otimes t_{32} - t_{32}\otimes t_{31}) \ne 0$ from its exact cancellation under ordinary multiplication $m_C$ (while $D^m = 0$ on coordinate pairs for $m \ge 3$ already before multiplication).

## Exact Independent Verification

Two independently authored pure Python 3.9 standard-library exact-arithmetic scripts (zero shared code, zero floating point, zero assertions, zero true division, exact rational multivariate polynomial & free-word arithmetic and physical single-line source mutation killing) accompany the proof:

| Script | Size (bytes) | SHA-256 | Independent checks & physical mutants killed |
|---|---:|---|---|
| `verify_buzaglo_2606_04917v1_hopf_h1n.py` | 10,615 | `c300c82625a8db29d7a1d0f6c5d048634f18798ecf9ef76ae8d0291be21aa70e` | Free-word splitting defect $(ab-ba)/2$, all 81 coordinate-pair star brackets, 81 tensor-square conjugation entries, 81 coproduct pairs, 729 triple associativity checks, 16 divided-power pairs $t_{11}^m \star t_{22}^s$, 81 polynomial coaction relations, star determinant centrality and 18 left/right adjugate identities; **32/32** physical single-line mathematical mutants killed across both modes |
| `verify_buzaglo_2606_04917v1_referee.py` | 15,024 | `06863fdb7fa06688a5751527f1478458514fdbd9d034ba49890c3063224037e4` | Independent Leibniz derivation expansion on sparse commutative polynomials: both free-word orders, triple volume tensor transport $e = v$ & $E = \lambda - 2(x^3)^{\otimes 3}$, all 81 products, 729 triples, 9 polynomial coaction commutators, all row/minor/determinant/adjugate/counit/coproduct/antipode identities and exact $S^2(T) = T$ mod $\det T - 1$; **33/33** physical single-line mathematical mutants killed in fresh matching-mode interpreters |

Both scripts exit with code `0`, empty `stderr`, and byte-identical `stdout` across normal and optimized CPython 3.9 runs (`65/65` combined physical one-line mathematical mutants killed across both modes):

```bash
python -B -S verify_buzaglo_2606_04917v1_hopf_h1n.py
python -B -S -O verify_buzaglo_2606_04917v1_hopf_h1n.py
python -B -S verify_buzaglo_2606_04917v1_referee.py
python -B -S -O verify_buzaglo_2606_04917v1_referee.py
```

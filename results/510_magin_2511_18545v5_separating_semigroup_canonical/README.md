# Realizations of Separating Canonical Degree Partitions (Magin Questions 1 and 2)

## Target Problem

- **Source**: M. Magin, *The separating semigroup of a real curve*, [arXiv:2511.18545v5](https://arxiv.org/abs/2511.18545v5), Section 3, Question 1 and Question 2 (`main.tex`, lines 531–537, PDF p. 6).
- **Questions**:
  - **Question 1**: Does there exist a smooth real curve $X$ and a degree partition realized simultaneously by a special (canonical) separating divisor and a nonspecial separating divisor?
  - **Question 2**: Beyond total degree $2g-2$ and even degrees on every real oval (Magin Lemma 3), which degree partitions can be realized by separating canonical divisors?

## Result Summary

We settle Question 1 (in a stronger fixed-curve, arbitrary-pencil form) and the varying-curve numerical realization problem of Question 2 (`proof.md`):

- **Theorem 1 (Complete Varying-Curve Canonical Partition Classification, $g \ge 2$)**: Allowing the smooth real curve $X$ of genus $g \ge 2$ to vary, the degree partitions realized by separating canonical divisors are precisely the tuples
  \[(2a_1,\ldots,2a_r), \qquad a_i \ge 1, \quad \sum_{i=1}^r a_i = g-1, \quad r \equiv g-1 \pmod 2,\]
  with no separating canonical morphism for $g \in \{0,1\}$. Sufficiency combines the classical connected boundary-cover construction on a once-punctured torus (Edmonds–Kulkarni–Stong 1984; Droste–Rivin 2009) with real doubling over the genus-two separating canonical model $w^2 = (x^2+1)(x^2+4)(x^2+9)$, obtaining unramified real covers $p: X \to Y$ with $K_X = p^* K_Y$. By contrast, hyperelliptic curves realize only $(2g-2)$ (even $g$) and $(g-1,g-1)$ (odd $g$).
- **Theorem 2 (Fixed-Curve Perturbation of Every Separating Canonical Pencil, $g \ge 3$)**: On *any* fixed smooth real curve $X$ of genus $g \ge 3$, *every* separating canonical pencil can be deformed inside $\mathrm{Pic}^{2g-2}(X)$ into a nearby nonspecial separating pencil with the exact same degree partition, via the real inverse function theorem applied to evaluation at a real point $b$ (whose derivative at $K_X$ is the Serre-duality isomorphism). For $g = 2$, no nonspecial bundle of degree $2$ defines a pencil.
- **Explicit Smooth Plane Quartic Certificate**: On the smooth real hyperbolic quartic $F = 64(x^2-z^2)(x^2-9z^2) + 144y^2(y^2-5z^2) + 76x^2y^2 = 0$, projection $[x:y]$ gives a canonical separating $(2,2)$-pencil while the cancelled conic pencil $[xy : 4x^2+y^2-4z^2]$ gives a nonspecial separating $(2,2)$-pencil, certified algebraically by exact $5\times 5$ Sylvester resultants and first-order jet slopes at all four base points.
- **Scope Note**: Theorem 1 classifies canonical separating partitions across varying curves of genus $g$; it does not classify which canonical partitions arise on a single prescribed curve $X$.

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript against the official arXiv v5 TeX source (`main.tex`, 41,054 bytes, SHA-256 `4d70fe244a52a39c91780736c9711e165a966310e796c6453a90226a41dbf37d`; v6 confirmed HTTP 404) and public literature indexes, reporting **0 P0 (fatal), 1 P1 (attribution), and 2 P2 (minor)** items (priority classification: `OVERLAP_SUBSTANTIAL` in the punctured-torus cover lemma and existential Q1 corollaries; no prior all-genera fixed-pencil deformation theorem or varying-curve full canonical-partition theorem found). All three revisions are incorporated in `proof.md`:

1. **P1 (Direct attribution for the boundary-cover lemma, Section 2 & Section 5)**: Cited Edmonds–Kulkarni–Stong (1984, Cor. 3.2(ii), Prop. 3.3) and Droste–Rivin (`arXiv:0901.3594`, Thm. 3(2) & pp. 3–4) as direct precedents for the once-punctured-torus boundary-cover construction, clarifying that the novelty of Theorem 1 is the unramified real-doubling canonical pullback synthesis rather than the topological cover lemma itself.
2. **P2.1 (Journal vs. arXiv numbering, Section 5)**: Updated the Kummer–Shaw DOI citation to journal Example 3.8 while noting its arXiv numbering (Example 3.7 in `arXiv:1707.08227`).
3. **P2.2 (Earlier existential Q1 corollary, Section 5)**: Added the earlier even-genus hyperelliptic existential Q1 corollary from Orevkov (`arXiv:1712.03851`, Thm. 2 & Lemma 3.1) + Kummer–Shaw (Prop. 3.2), distinguishing it from both the 2026 Mikhalkin–Orevkov quartic corollary and the general fixed-pencil perturbation in Theorem 2.

## Exact Independent Verification

Two independently authored pure Python 3.9 standard-library exact-arithmetic scripts (zero shared code, zero floating point, zero assertions, zero true division, exact integer/Fraction arithmetic and physical single-line source mutation killing) accompany the proof:

| Script | Size (bytes) | SHA-256 | Independent checks & physical mutants killed |
|---|---:|---|---|
| `verify_magin_2511_18545v5_separating_canonical.py` | 5,697 | `5c6b21a0001d040bff6fa5cc17ae1c7ac01f2c0b8bb52a424802c4c152cd8e60` | Exact $3\times 3$ smoothness minors, radial discriminant positivity, 13-point exact interpolation of both $5\times 5$ Sylvester resultants, exact base-point jet slopes, all 473 sign-even partition factorizations for $n \le 16$; **37/37** physical single-line mathematical mutants killed across both modes |
| `verify_magin_2511_18545v5_referee.py` | 11,445 | `5d57b5f84cce7495404350c04853c117226ea9415067481e93c35619102eed08` | Independent sparse integer bivariate polynomial ring Sylvester resultant expansions (coefficientwise exact identities), Fraction jet slope checks, all 473 even partition types across two opposite labelings (946 covers) with exact commutator/transitivity/Euler checks, $g=4,5$ hyperelliptic selectors; **`--mutations` kills 34/34** physical single-line mathematical mutants across both modes |

Both scripts exit with code `0`, empty `stderr`, and byte-identical `stdout` across normal and optimized CPython 3.9 runs (`71/71` combined physical one-line mathematical mutants killed across both modes):

```bash
python -B -S verify_magin_2511_18545v5_separating_canonical.py
python -B -S -O verify_magin_2511_18545v5_separating_canonical.py
python -B -S verify_magin_2511_18545v5_referee.py
python -B -S -O verify_magin_2511_18545v5_referee.py
python -B -S verify_magin_2511_18545v5_referee.py --mutations
python -B -S -O verify_magin_2511_18545v5_referee.py --mutations
```

# Ganguli–Kumar Conjectures 5.1 & 5.2: Signed Mod-$p$ Determinant Formula for the Local-Constancy Matrix

## Problem Statement

Abhik Ganguli and Suneel Kumar (*Determination of certain mod $p$ Galois representations using local constancy*, *Journal de théorie des nombres de Bordeaux* **38**(1) (2026), pp. 111–161, DOI `10.5802/jtnb.1357`, `arXiv:2406.15600v1`, **Conjecture 5.1** & **Conjecture 5.2**) introduced an $(m+1)\times(m+1)$ binomial matrix $A = (\alpha(i,l))$ over $\mathbb{F}_p$ ($p \ge 5$, $2 \le b \le p$, $1 \le c \le p-1$, $1 \le m \le c-1-\epsilon$) governing the Hecke-operator reduction of crystalline representations. In Theorem 8.1 they proved that the image of $A$ contains the first $m$ standard basis vectors $e_1, \dots, e_m$ on four singular ranges, while computational evidence through $p \le 97$ (Remark 8.3) suggested that $A$ is actually invertible on the remaining complementary ranges. **Conjecture 5.1** asserts that $AX \equiv e_i \pmod p$ is solvable for all $1 \le i \le m$ across all valid parameters; **Conjecture 5.2** is the corresponding monomial membership assertion $q(j) \in V_r^{(m+1)} + \ker P$.

## Main Results

- **Complete resolution of Conjectures 5.1 and 5.2 (`manuscript.md`)**: On the exact complement of Theorem 8.1 (Remark 8.3), setting $h = b - m + (e-1)(p-1)$ and $C = c - e + 1$ gives $1 \le h \le m$ and $m + 2 \le C \le p - 1$. In $\mathbb{F}_p$, $A$ is invertible with the exact signed closed-form determinant
  \[
  \det A \equiv (-1)^{h+1}\binom{C-1}{h}
  \left(\prod_{a=1}^{h-1}\binom{C}{a}\right)
  \left(\prod_{a=h}^{m}\binom{C-1}{a}\right)
  \frac{\prod_{0 \le j < k \le m}(v_k - v_j)}{\prod_{a=0}^{m} a!} \pmod p,
  \]
  where $(v_0, \dots, v_m) = (C-1, 0, \dots, h-2, h, \dots, m)$. Every numerator and denominator factor is nonzero modulo $p$. Combined with Theorem 8.1 on the singular ranges, this proves **Conjecture 5.1** for all primes $p \ge 5$ and all valid parameters, and via Proposition 4.4 yields **Conjecture 5.2**.
- **Core mechanism**: Expressing rows via Lagrange cardinal polynomials at shifted nodes turns column evaluations into Hasse/Taylor jets at $y = 1$ of the congruence-class extraction $\sum_{j=1}^{C-1} [x^{h+j(p-1)}](1+x)^n P(x)\,y^j$. Reducing modulo $x^{p-1} = y$ via Frobenius collapses the extraction into two raw coefficients minus the endpoints $L + U y^C$; binomial inversion expresses $L = \sum_{k=0}^h (-1)^k \binom{C}{k} B(k-1)$, reducing the jet matrix by explicit row operations to a triangular matrix times the Newton/Vandermonde evaluation map on the $m+1$ distinct nodes $(v_0, \dots, v_m)$.

## Verification

Two independent zero-shared-code Python 3.9+ standard-library verifiers check exact parameter coverage, congruence invariance $r \mapsto s$, polynomial quotient folding, explicit linear-system solutions, the exact signed determinant formula (9), and physical single-line mutant rejection:

```bash
python -B -S verify_ganguli_kumar_modp.py
python -B -S -O verify_ganguli_kumar_modp.py
python -B -S verify_ganguli_kumar_modp.py --mutate
python -B -S independent_verify_ganguli_kumar_modp.py
python -B -S -O independent_verify_ganguli_kumar_modp.py
python -B -S independent_verify_ganguli_kumar_modp.py --mutate
```

## Files

- `manuscript.md`: Complete, self-contained proof resolving Conjectures 5.1 and 5.2 with exact version-aligned citations and full hypothesis verification for Proposition 4.4.
- `verify_ganguli_kumar_modp.py`: Primary verifier checking all 53,592 valid tuples across primes $p \in \{5,7,11,13,17,19,23,29,31,37\}$ (16,995 complementary invertible tuples matching formula (9) and 36,597 singular tuples), folded Hasse jets, low-endpoint inversion, and 27/27 physical mutants killed.
- `independent_verify_ganguli_kumar_modp.py`: Independent zero-shared-code verifier using explicit $\mathbb{F}_p[x]$ / $\mathbb{F}_p[x,y]/(x^{p-1}-y)$ polynomial arithmetic, exact `Fraction` Lagrange identities, explicit Theorem 8.1 vs. Remark 8.3 four/three-strip disjoint partition checks, explicit solved witness vectors $AX \equiv e_i \pmod p$, full matrix-factorization verification $E \cdot T \cdot A$, Conjecture 5.2 hypothesis checks across 5,328 tuples ($p \le 19$), and 24/24 physical mutants killed.

## Lean 4 Formalization (`Dir723MathlibFullLean4.tar.gz`)

- `Dir723MathlibFullLean4.tar.gz`: Self-contained Lean 4.34.1 + Mathlib4 (`d13f23b723b8a846827a245b89c10fc7d3f11612`) formalization (`FULL` for the mod-`p` finite-field determinant core: 5 modules, 64 exported theorems, proving `foldedJets.det = signedProduct`, `originalA.det = signedProduct`, and `originalA.det != 0` across all complementary Remark 8.3 parameters including boundary cases `h = 1` and `h = m`; Hecke/p-adic consequences remain external via Proposition 4.4 of the source paper). Verified on native Windows via `lake --wfail build Dir723FullCore Challenge` and `lake env leanchecker -v` across all 5 libraries with zero `sorry` and standard axioms only.

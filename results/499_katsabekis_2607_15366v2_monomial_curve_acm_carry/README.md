# Katsabekis (arXiv:2607.15366v2) Cases 2 & 3: Complete Finite Arithmetic Carry Criteria for ACM Projective Closures of Triangular Monomial Curves in P^4

## Problem Statement

In Anargyros Katsabekis, *On complete intersection projective closures of monomial curves* (`arXiv:2607.15366v2`, Theorem 2.3 and Sections 2–4), affine complete-intersection monomial curves in $\mathbb{A}^4$ are classified into three presentation families: Case 1 (two-pair gluing, whose projective arithmetically Cohen–Macaulay [ACM] property is completely classified in Section 2) and the two triangular families, Case 2 ($t_1 = t_2 = t_3 \neq t_4$) and Case 3 ($t_1 = t_2$ with no other pair equality), where Sections 3–4 classify projective *complete intersections* and give only a partial Gröbner-based *sufficient* ACM criterion in Case 2 (Theorem 3.10) plus the explicit `ACM7` family (Proposition 3.11). We provide the complete, explicit, relation-exponent-only necessary and sufficient arithmetic ACM classification across all endpoints of Cases 2 and 3 over any field.

## Main Results (`proof.md`)

For any distinct primitive positive integer tuple $A = (a_1, a_2, a_3, a_4)$ (allowing redundant nonatoms in $S = \langle A \rangle$, each listed $a_i$ carrying unit degree cost in $R$) governed by triangular binomial generators $B a_2 = A_0 a_1$, $C a_3 = X a_1 + Y a_2$, $E a_4 = F a_1 + G a_2 + T a_3$ with $D = \max A \in \{a_1, a_3, a_4\}$:

1. **Exact Local Length Criterion & Bounded One-Index Formulas for All Endpoints (Sections 2–3, Lemma 1 & Theorem 2)**:
   - Translating Cohen–Macaulayness of $R$ via the regular parameter pair $(s^D, t^D)$ into the finite residue-graph inequality $H_{r'} + (w_r + z - w_{r'})/D \le H_r + 1$ over all listed generators $z \in A \setminus \{D\}$.
   - Evaluating both the Apéry slice $(w_r)$ and shortest listed-generator lengths $H_r = L(w_r)$ directly on the free/telescopic bounded-digit box $0 \le i < B$, $0 \le j < C$, $0 \le k < E$: closed form for $D = a_1$, and bounded one-index minimization per Apéry row for $D = a_3$ and $D = a_4$.
2. **Constant-Size Corner Test for the First Endpoint $D = a_1$ (Section 4, Theorem 3)**:
   - After reversible normalization ($0 \le Y < B$, $0 \le G < B$, $0 \le T < C$), when $F > 0$ the entire ACM classification collapses to just two scalar inequalities: $V = C - X - Y \ge 0$ and $E \ge F + G + T$.
   - When $F = 0$ (hence $G, T > 0$), partitioning the $(i, j)$-rectangle by carry quotients $(m, n) \in \{0, 1\} \times \{0, 1, 2\}$ proves that every nonzero wrap resets the penalty $p(i, j) = Q \min(\lfloor i/G \rfloor, \lfloor j/T \rfloor)$ to zero (even when large $Y$ leaves $i' \ge G$, $m = 1$ forces $j' \le T - 1$), reducing ACM to a bounded list of upper-right cell-corner inequalities $n P + m V \ge g + p(i, j)$ independent of the sizes of $A$.
3. **Sharp Two-Wall Closed Form in Case 2 Interior & Strict Refinement of Theorem 3.10 (Section 5, Corollary 4)**:
   - Under Case 2, $D = a_1$, $G < B$, $T < C$, and $F = 0$, the projective closure is ACM **if and only if**
     $$Q \min(M + 1, N) \le B - A_0, \qquad Q \min(M, N + 1) \le C - A_0,$$
     where $M = \lfloor (B-1)/G \rfloor$, $N = \lfloor (C-1)/T \rfloor$, and $Q = (G + T - E)_+$.
   - Within the range of [1, Theorem 3.10] ($C > B, g > 0$), Corollary 4 coincides with Theorem 3.10 when $M \neq N$ and **strictly improves it on the tie $M = N = s$** from $(s+1)Q \le B - A_0$ down to $s Q \le B - A_0$, witnessed by both the redundant curve $(36, 12, 9, 17)$ and the irredundant curve $(75, 50, 30, 44)$, as well as wall-independence witnesses $(24, 8, 6, 13)$ and $(24, 8, 6, 17)$, and symbolically recovers the entire `ACM7` family [1, Proposition 3.11].

## Provenance and Literature Attribution

- A. Katsabekis (`arXiv:2607.15366v2`) classified affine CI monomial curves in $\mathbb{A}^4$ (Theorem 2.3), their projective CI closures, Case 1 ACM closures, the sufficient Case 2 ACM test Theorem 3.10, and the `ACM7` family Proposition 3.11.
- General ACM criteria for projective monomial curves via Gröbner bases and paired Apéry sets are classical: Cavaliere–Niesi (1983, Lemma 4.3 & Theorem 4.6), Herzog–Stamate (`arXiv:1803.08961`), Gimenez–González-Sánchez (2023, Prop. 2.6), and García-Marco–Gimenez–González-Sánchez (2025, Prop. 2.1).
- The universal shortest-length recurrence for atoms was analyzed by Baian Liu (`arXiv:2308.11602`, Theorem 2.5(2), Corollary 2.6(2), Theorem 3.19(2)) and Liu–Yap (`arXiv:2209.12113`, Theorem 3.3); the signed bounded-digit normal form for free/telescopic presentations (including nonminimal sequences) is classical (Shor 2019).
- The new contributions here are the explicit exponent-only evaluation of the ACM length criterion for all endpoints of triangular $\mathbb{P}^4$ presentations (including nonminimal sequences where listed nonatoms cost unit degree in $R$), the constant-size cell-corner reduction (Theorem 3), and the sharp two-wall closed form (Corollary 4) strictly improving [1, Theorem 3.10] on $M = N$.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code audit returned **`0 P0`, `1 P1`, and `2 P2`** (`MINOR_REVISION`), all three items fully resolved in `proof.md`:
- **P1**: Positioned the contribution explicitly against Baian Liu (`arXiv:2308.11602`) and Liu–Yap (`arXiv:2209.12113`), explicitly attributed the §6 paired-Apéry oracle to Cavaliere–Niesi and Gimenez–González-Sánchez / García-Marco et al., attributed the bounded-digit box normal form to free/telescopic normal forms (Shor 2019), and clearly distinguished listed-sequence lengths from atomic lengths.
- **P2-1**: Restricted Lemma 1's converse inequality explicitly to $x \in S$ and listed generators $z \in A$, and stated $F = 0$ (hence $G, T > 0$) explicitly inside Corollary 4.
- **P2-2**: Removed the unspecified 400+400 sample counts from Section 6, retaining only 100% reproducible exhaustive box and verified stress-suite counts.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_katsabekis_2607_15366v2_monomial_acm.py` | 15,259 | `b16bc34d255590633f9d47795f7cee1e1b7e46b203ec44a741b5ee8934111161` | Independent paired-Apéry oracle vs. triangular formulas across the exhaustive box (394 Case 2 / 200 ACM; 562 Case 3 / 257 ACM) & explicit witnesses (`397 B`, SHA-256 `a6c5bfa882b4132e...`) + **`49/49`** distinct physical mutant files killed in both `-B -S` and `-B -S -O` (`98` semantic refusals, `39 B`, SHA-256 `1e5f960c4785e102...`) |
| `verify_katsabekis_2607_15366v2_referee.py` | 16,372 | `e205c0b4917e3cfc40bf74dc823f9aa2eb69733c5d7affe9cffcf28ab3a298e0` | Clean-room weight-only DP oracle across exhaustive box (394/200 & 562/257), 120 additional Case 2 $D=a_3$ curves (71 ACM), 120 adversarial large-$Y$ Case 3 curves (3,056 double-wrap $i' \ge G$ cells, 2,995 $n=2$ cells, 0 violations), 64 unnormalized triangular presentations, all 17 `ACM7` $n \le 28$ + **`54/54`** physical single-line semantic mutants cleanly rejected (`384 B`, SHA-256 `982d330d5478e9f5...`) |

Total independent physical single-line source mutant files killed across both verifiers: **`103 / 103`** (`0` survivors).

```sh
python -B -S verify_katsabekis_2607_15366v2_monomial_acm.py
python -B -S -O verify_katsabekis_2607_15366v2_monomial_acm.py --mutate
python -B -S verify_katsabekis_2607_15366v2_referee.py
python -B -S -O verify_katsabekis_2607_15366v2_referee.py
```

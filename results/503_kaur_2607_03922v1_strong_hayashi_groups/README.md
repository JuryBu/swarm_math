# Kaur–Sharma–Singh (arXiv:2607.03922v1, Problem 4.3): Centralizer-Chain and Mark Characterization of Strong Hayashi Finite Groups

## Problem Statement

In Dilpreet Kaur, Uday Bhaskar Sharma, and Pushpendra Singh, *Hayashi property for conjugation quandles over finite Coxeter groups* (`arXiv:2607.03922v1`, Definitions 2.4–2.5, Example 2.8, and Problem 4.3), a finite group $G$ is called **strong** if for **every** nonempty conjugation-closed (normal) subset $C \subseteq G$, every element $x \in C$ acts on $C$ by conjugation with an orbit of length equal to the order of its induced permutation on $C$. Having established this property for all irreducible finite Coxeter groups while observing failure on $S_3 \times S_3$, the authors posed Problem 4.3: classify all finite groups $G$ with this property.

## Main Result (`proof.md`)

We resolve Problem 4.3 in the complete structural-recognition sense (without quantifying over subsets, quandles, or cycle lengths, and without computer assistance):

- **Theorem 1 (Centralizer-Chain & Selective Möbius Mark Criterion)**: Over cyclic subgroup representatives $A, B$ of $G$, set $H_B = C_G(B)$, $N_B = C_G(\langle B^G \rangle)$, $F = A \cap N_A$, $K_B = A \cap N_B$, and $J_A(B) = \sum_{K_B \le T \le A} \mu(|T : K_B|) M(T, H_B)$. Then $G$ is strong **if and only if** for every cyclic representative $A$: (1) every $K_B$ is comparable with $F$ by inclusion and those $K_B < F$ form a chain, and (2) $J_A(A) > 0$ and $J_A(B) > 0$ whenever $K_B < F$.
- **Corollary 2 (Sharp Three-Class Bound)**: $G$ is strong iff every union of **at most three** conjugacy classes has the Hayashi property; two classes do not suffice in general, witnessed by $D_8 \times \mathrm{UT}_3(\mathbb{F}_3)$ (order $216$, nilpotency class $2$).
- **Corollary 3 (Orbit-Data Arithmetic Criterion)**: Refutes replacing class action orders by numerical maximum cycle lengths (in $(D_{24} \times D_{24}) \rtimes C_2$ of order $1152$, all $54$ classes pass the maxima proxy while only $51$ pass genuinely).
- **Theorem 4 (Complete Nilpotent Classification)**: A finite nilpotent group $G$ is strong iff at most one Sylow subgroup is nonabelian (equivalently $G / Z(G)$ is trivial or a $p$-group).
- **Theorem 5 (Coprime Direct Products)**: For finite nonabelian groups $G, H$ of coprime orders, $G \times H$ is strong iff both $G$ and $H$ are anchor-full.
- **Proposition 6 (Frobenius Groups)**: Every finite Frobenius group whose kernel has at most one nonabelian Sylow subgroup is strong (via Thompson's nilpotence theorem).
- **Exhaustive Census (orders $1$–$128$)**: Across all $3,596$ groups of order $\le 128$, exactly $3,461$ are strong and $135$ fail (minimal order $36$, uniquely $S_3 \times S_3$), alongside independent full-inner-order anchor certificates for $S_3..S_8$, $A_4..A_8$, $B_2..B_6$, $D_3..D_6$, and all $266$ classes across $E_6, E_7, E_8, F_4, H_3, H_4$.

## Provenance and Literature Attribution

- Fixed-subset centralizer criteria and product/nilpotent goodness ingredients are explicitly credited to F. Filipi (`arXiv:2503.22377v2` / *J. Algebra Appl.* `10.1142/S0219498828501253`, Prop. 4.3, Cor. 4.4, Prop. 5.2, Cor. 5.4) and Kaur–Sharma–Singh (`arXiv:2607.03922v1`, Lemmas 2.7, 2.9, 3.12, 3.14, Thm. 3.15).
- Single-class connected quandle counterexamples to Hayashi's original conjecture are credited to P. Graham (`DOI:10.5281/zenodo.24027691`, concept `23990072`), and Frobenius kernel nilpotence to J. G. Thompson (1959, `DOI:10.1073/pnas.45.4.578`).
- The new contribution here is eliminating all normal-subset quantification via the two-level kernel chain and selective mark criterion (Theorem 1), the sharp $3$-class bound (Corollary 2), the nilpotent negative direction (Theorem 4), the coprime nonabelian product necessity (Theorem 5), and the Frobenius sufficiency theorem (Proposition 6).

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code audit returned **`0 P0`, `1 P1`, and `2 P2`** (`MINOR_REVISION`), all three items fully absorbed in `proof.md`:
- **P1**: Explicitly distinguished Filipi v2 Proposition 4.3 (fixed arbitrary conjugation quandle) vs. Corollary 4.4 (single-class goodness), credited KSS Lemmas 2.7/2.9/3.12/3.14 & Thm. 3.15 and Filipi Prop. 5.2 / Cor. 5.4, and cleanly delimited the new theorems.
- **P2-1**: Tightened wording in the Abstract (`centralizers of the normal closures of cyclic subgroups`), Section 1 (`the same conjugation map with opposite argument conventions`), and Theorem 1's proof (`the kernel, the lower bound for point stabilizers, is attained`).
- **P2-2**: Added an explicit citation to Thompson (1959, `DOI:10.1073/pnas.45.4.578`) in Proposition 6 and noted the fixed-point-free prime-order complement automorphism.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_kaur_2607_03922v1_hayashi.py` | 166,394 | `a1bb5e3fe12ccfda1f7785e337f47ad92f86842fa93b89d6c497bb21d5d310ff` | Complete 3,596-group census through order 128 (`3,461` pass / `135` fail, `130,404` rows, `5,928,474` class pairs), $S_3..S_8, A_4..A_8, B_2..B_6, D_3..D_6$, 6 exceptional Coxeter types (`266` full-order anchor certificates), order-1152 wreath separation (`51` vs `54`) + **`51/51`** physical single-line mathematical mutants killed (`299 B`, SHA-256 `b0cbf10a156dc48a...`) |
| `verify_kaur_2607_03922v1_referee.py` | 21,466 | `aeee40d7351cc1b97ecec09d85f0a4da9d12ea180aea52781472cea5b4092926` | Clean-room independent oracles across `111` direct group presentations (`1,153` actor rows, `19,237` exact stabilizer marks, `92,453` literal subset masks), independent reconstruction of Graham's size-1,890 class, $D_{24} \wr S_2$, order-$216$ sharpness, and order-$922,740$ coprime anchor-full witness $A_5 \times (\mathrm{Heis}_{13} : C_7)$ (`575` anchor witnesses) + adversarial component-deletion witnesses (`1242 B`, SHA-256 `3145fc37742991f4...`) |

```sh
python -B -S verify_kaur_2607_03922v1_hayashi.py
python -B -S -O verify_kaur_2607_03922v1_hayashi.py
python -B -S verify_kaur_2607_03922v1_referee.py
python -B -S -O verify_kaur_2607_03922v1_referee.py
```

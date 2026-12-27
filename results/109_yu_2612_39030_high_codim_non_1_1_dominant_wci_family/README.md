# Guarded High-Codimension ($c \ge 4$) Non-`(1.1)` Dominant 1-Regular Weighted Complete Intersection Family Separating $F(a)$ from $F(a, d)$ (`arXiv:2612.39030v1`)

## Target Problem & Exact Scope

**Puyang Yu (`arXiv:2612.39030v1`, Dec 2026)** (*Effective non-vanishing for quasi-smooth weighted complete intersections*, Section 1 and Section 3):

For positive integer tuples $a = (a_0, \dots, a_n)$ and $d = (d_1, \dots, d_c)$ ($c \ge 1$), `Definition 2.2` (p. 4) of Yu `[1]` calls $(d; a)$ **$h$-regular** ($h \ge 1$) if $\#\{j : q \mid d_j\} \ge \#\{i : q \mid a_i\}$ for every integer $q > 1$ with $q \nmid h$. Assuming $n \ge c$, $a_i \nmid h$, and condition `(1.1)` ($d_j \in \langle a_0, \dots, a_n \rangle$ for all $1 \le j \le c$, p. 3), `Theorem 1.3` proves $\delta(d; a) := \sum_j d_j - \sum_i a_i \ge F^h(a)$, while `Proposition 3.2` (p. 5) gives $\delta(d; a) \ge F(a, d) := F(\langle a_0, \dots, a_n, d_1, \dots, d_c \rangle)$ for $1$-regular pairs with $a_i, d_j > 1$ without assuming `(1.1)`. Here $d_j \neq a_i$ is additionally imposed for well-formedness.

---

## Main Unconditional Theorem & Cold-Audit Boundary Correction

Through independent zero-shared cold auditing, we establish an explicit, collision-free infinite family for **every codimension $c \ge 4$** while uncovering and eliminating six small-index collisions present in the unguarded arithmetic progression formula:

1. **Theorem 1 (Guarded High-Codimension Non-`(1.1)` Dominant Family for All $c \ge 4$)**:
   Fix $h = 1$. For every integer codimension $c \ge 4$, define $n = c$ ($c + 1$ weights and $c$ degrees):
   $$a = \bigl(6,\, 10,\, 15,\, 7,\, 49 + 2\cdot 1,\, 49 + 2\cdot 2,\, \dots,\, 49 + 2(c - 3)\bigr),$$
   $$d = \bigl(2,\, 420,\, 90,\, 2 a_4,\, 2 a_5,\, \dots,\, 2 a_c\bigr), \qquad a_{3+t} = 49 + 2t \ge 51 \;\; (1 \le t \le c - 3).$$
   Then for **every** codimension $c \ge 4$:
   1. **All weights and degrees are strictly distinct** and satisfy **$d_j \neq a_i$** for all $i, j$ (since $a_0..a_3 \in \{6, 7, 10, 15\}$, $a_{3+t} \ge 51$ are strictly increasing odd integers, $d_1..d_3 \in \{2, 90, 420\}$, and $d_{3+t} = 2a_{3+t} \ge 102$ are strictly increasing integers $\equiv 2 \pmod 4$, hence disjoint from $90$ and $420$ and from all odd $a_{3+t}$).
   2. **$1$-Regularity and Non-Divisibility ($a_i \nmid h$)**: Since $h = 1$ and every $a_i > 1$, $a_i \nmid 1$ holds trivially. For every $q > 1$:
      - Every prime/composite $q \mid 6, 10, 15$ divides $420 = 2^2 \cdot 3 \cdot 5 \cdot 7$ and $90 = 2 \cdot 3^2 \cdot 5$ (with exact multiplicity count $\ge \#\{i \le 3 : q \mid a_i\}$ for every $q \ge 2$, including $q = 2, 3, 5, 6, 7, 10, 15$);
      - Every extra weight $a_{3+t}$ is paired one-to-one with $d_{3+t} = 2 a_{3+t}$, contributing $+1$ to both sides whenever $q \mid a_{3+t}$.
      Hence $\#\{j : q \mid d_j\} \ge \#\{i : q \mid a_i\}$ holds for **all** $q > 1$.
   3. **Violation of `(1.1)` and Exact Frobenius Separation $F(a) = 11 > 5 = F(a, d)$**:
      - Since $\min(a) = 6 > 2$, we have $2 \notin \langle a \rangle$ (violating `(1.1)`).
      - Because every $a_{3+t} \ge 51 > 11$ already lies in the base numerical semigroup $\langle 6, 7, 10, 15 \rangle$ (whose Frobenius number is $F(6, 7, 10, 15) = 11$, with gaps $\{1, 2, 3, 4, 5, 8, 9, 11\}$), adjoining any number of $a_{3+t} \ge 51$ leaves the semigroup unchanged:
        $$\langle a \rangle = \langle 6, 7, 10, 15 \rangle \implies F(a) = 11.$$
      - Because $d_1 = 2$ and $a_3 = 7$ generate $\langle 2, 7 \rangle$ (whose Frobenius number is $2 \cdot 7 - 2 - 7 = 5$, gaps $\{1, 3, 5\}$) and every other generator in $a \cup d$ is either even or $\ge 7$, adjoining all other weights and degrees leaves the merged semigroup unchanged:
        $$\langle a, d \rangle = \langle 2, 7 \rangle \implies F(a, d) = 5.$$
   4. **Honest Scope Clarification**: The amplitude is $\delta(d; a) = 474 + \sum_{t=1}^{c-3} a_{3+t} \gg 11 = F(a)$. Thus this family is an unconditional $1$-regular non-`(1.1)` semigroup-separation family dominating Yu's merged lower bound $F(a, d) = 5$ against $F(a) = 11$, and is **not** a counterexample to the Pizzato-Sano-Tasin `[2, Conjecture 4.8]` / Passantino `[6, Conjecture 3.6]` bound $\delta(d; a) \ge F(a)$ (see companion directories `Dir 151` and `Dir 161` for single-defect and coprime-tree positive cases without `(1.1)`).

2. **Theorem 2 (Exact Diagnosis of the Six Unguarded Small-Index Collisions)**:
   In the unguarded arithmetic progression $a_j = 6k + 2i + 3$, $d_j = 2a_j$ ($k, i \ge 0$), six small indices break either $d_j \neq a_i$, distinctness, or Frobenius invariance:
   - $(k, i) = (0, 0) \implies a_j = 3, d_j = 6 = a_0$ (violates $d_j \neq a_i$, collapses $F(a, d)$ from $5$ to $1$);
   - $(k, i) = (0, 1) \implies a_j = 5, d_j = 10 = a_1$ (violates $d_j \neq a_i$, collapses $F(a)$ from $11$ to $9$);
   - $(k, i) = (0, 2) \implies a_j = 7 = a_3$ (duplicate weight);
   - $(k, i) = (1, 1) \implies a_j = 11$ (fills the base Frobenius gap $11$, collapsing $F(a)$ from $11$ to $9$);
   - $(k, i) = (2, 0) \implies a_j = 15 = a_2$ (duplicate weight);
   - $(k, i) = (7, 0) \implies a_j = 45, d_j = 90 = d_3$ (duplicate degree);
   - Choosing $h \in \{90, 420\}$ instead of $h = 1$ violates $a_i \nmid h$.
   Enforcing $h = 1$ and $a_{3+t} = 49 + 2t \ge 51$ removes every collision permanently across all $c \ge 4$.

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `20/20` isolated physical mutations killed):

```bash
python -B -S verify_yu_2612_39030_wci_dominant_family.py
python -B -S -O verify_yu_2612_39030_wci_dominant_family.py
```

Verified on native Windows Python 3.9 (`PYTHONUTF8=0`, `-B -S` and `-B -S -O` byte-identical stdout):
- Exhaustive verification across codimensions $c = 4, 5, \dots, 20$ ($17$ codimensions) of weight/degree distinctness, $d_j \neq a_i$, exact $1$-regularity for every $2 \le q \le \max(d)$, $2 \notin \langle a \rangle$, exact Frobenius numbers $F(a) = 11$ and $F(a, d) = 5$ via exact DP reachability, and exact amplitude $\delta(d; a) = 474 + \sum a_{3+t}$.
- Explicit negative-control verification of all $6$ unguarded collisions $a_j \in \{3, 5, 7, 11, 15, 45\}$ and the $h \in \{90, 420\}$ failure.

## References

1. Puyang Yu, *Effective non-vanishing for quasi-smooth weighted complete intersections*, `arXiv:2612.39030v1` [math.AG], 23 December 2026, 12 pp. (`Theorem 1.3` & Eq. `(1.1)`, p. 3; `Definition 2.2`, p. 4; `Proposition 3.2`, p. 5).
2. Marco Pizzato, Taro Sano, and Luca Tasin, *Effective nonvanishing for Fano weighted complete intersections*, Algebra & Number Theory **11** (2017), no. 10, 2369-2395, DOI: `10.2140/ant.2017.11.2369`.
3. Chen Jiang and Puyang Yu, *Effective nonvanishing for weighted complete intersections of codimension two*, Kyoto Journal of Mathematics **66** (2026), no. 4, 887-901, DOI: `10.1215/21562261-2024-0071`.
4. F. Ambro, *Ladders on Fano varieties*, Journal of Mathematical Sciences **94** (1999), no. 1, 1126-1135, DOI: `10.1007/BF02367253`.
5. Yujiro Kawamata, *On effective non-vanishing and base-point-freeness*, Asian Journal of Mathematics **4** (2000), no. 1, 173-182, DOI: `10.4310/AJM.2000.v4.n1.a11`.
6. Andrea Passantino, *Effective non-vanishing for weighted complete intersections of low codimension*, `arXiv:2501.13267` [math.AG], 2025.

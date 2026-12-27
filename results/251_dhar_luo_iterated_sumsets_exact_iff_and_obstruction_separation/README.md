# Exact Characterization of $(n - 1)(p - 1)$-Fold Sumset Coverage for Full-Dimensional $(n + 2)$-Point Sets in $\mathbb{F}_p^n$ and Separation from Quadratic Leading-Form Obstructions (Dhar-Luo `arXiv:2510.08857v1`)

## Target Problem & Exact Scope

**Manik Dhar and Sammy Luo (*Iterated sumset expansion in $\mathbb{F}_p^n$*, `arXiv:2510.08857v1`, pp. 2, 6)**:

Dhar and Luo prove $(p - 1)A = \mathbb{F}_p^2$ for four non-collinear points in the plane (Thm. 1.3, p. 2) and ask for deterministic geometric conditions governing iterated sumset expansion for $(n + 2)$-point sets in $\mathbb{F}_p^n$ (p. 2), while in §4 (p. 6) they discuss leading-form degree criteria for fixed-size point sets (such as $\binom{2n-1}{n} + 1$) in the group algebra $\mathbb{F}_p[\mathbb{F}_p^n]$. (*Author erratum*: an earlier revision of this file misspelled Sammy Luo's given name.)

*(Exact scope & boundary: For every odd prime $p$, $n \ge 2$, and affinely spanning $(n + 2)$-point set $A \subset \mathbb{F}_p^n$, we prove the **exact necessary and sufficient condition** for $(n - 1)(p - 1)A = \mathbb{F}_p^n$ (namely: no three points of $A$ are collinear), together with the exact covering number $(n - 1)(p - 1) + D$ in the collinear degenerate case. Furthermore, we strictly separate the **quadratic leading-form subspace barrier** from the **true sumset covering threshold** via the explicit counterexample $n = 4, p = 3, a = (1, 1, 1, 2)$, which covers all $81$ points in $4$ steps while the quadratic leading-form algebra requires $6$ steps. We explicitly distinguish this deterministic $(n - 1)(p - 1)$ characterization from Dhar-Luo's random $\lceil c p \rceil$ Theorem 1.4 and Klopsch-Lev's classical $n(p - 1)$ positive diameter bound.)*

## Main Theorems

Let $p$ be an odd prime, $n \ge 2$, and $A \subset \mathbb{F}_p^n$ be an affinely spanning set of $n + 2$ distinct points. After affine normalization, write $A = \{0, e_1, \dots, e_n, a\}$, with $t = |\mathrm{supp}(a)|$ and $s = \sum_i a_i \in \mathbb{F}_p$.

1. **Exact Covering Equivalence**:
   $$(n - 1)(p - 1)A = \mathbb{F}_p^n \iff A \text{ contains no three collinear points} \iff t - \mathbf{1}_{s = 1} \ge 2.$$
   If $A$ contains a collinear triple with positive additive diameter $D$ in $\mathbb{F}_p$, then the exact covering number of $A$ is $(n - 1)(p - 1) + D$.
2. **Strict Separation of Quadratic Leading-Form Obstruction from True Sumset Threshold**:
   - Inside the algebra generated solely by constants, linear leading forms, and the unique quadratic leading form $Q = x^T (a a^T - \mathrm{diag}(a)) x$ in $\mathbb{F}_p[x_1, \dots, x_n]/(x_i^p)$, reaching the top monomial requires at least $(n - 1)(p - 1)$ factors whenever $\operatorname{rank}(Q) \ge 2$ (since $Q^p = 0$).
   - By contrast, cycling $l \in \{0, \dots, p - 1\}$ copies of $a$ gives the exact averaging upper bound $\lfloor (n - (t - 1)/2)(p - 1) \rfloor$ for every target. At $n = 4, p = 3, a = (1, 1, 1, 2)$ ($t = 4$, no collinear triple), $|j A| = (1, 6, 21, 50, 81)$ for $j = 0, 1, 2, 3, 4$: true sumset coverage occurs in **$4$ steps** (averaging guarantees $5$), whereas the quadratic leading-form bound is **$6$ steps**.

## Proof Summary

In the augmentation filtration $x_i = [e_i] - 1$, $R = \mathbb{F}_p[x_i]/(x_i^p)$, the combination $[a] - \sum a_i [e_i] + (s - 1)[0]$ has quadratic leading part $\tfrac{1}{2} Q$ where $Q = x^T(a a^T - \mathrm{diag}(a))x$ has rank $t - \mathbf{1}_{s = 1}$. When $\operatorname{rank}(Q) \ge 2$, odd characteristic allows an invertible linear change of variables $Q = \sum c_i y_i^2$ with $c_1 c_2 \ne 0$. In $R$, the product $Q^{p - 1} \prod_{i=3}^n y_i^{p - 1}$ uses $(n - 1)(p - 1)$ lifts from $\operatorname{span}\{[v] : v \in A\}$ and has coefficient $\binom{p - 1}{(p - 1)/2} (c_1 c_2)^{(p - 1)/2} \not\equiv 0 \pmod p$ on the unique top-degree basis vector $\prod x_i^{p - 1} = \sum_{z \in \mathbb{F}_p^n} [z]$, forcing full coverage. Conversely, if three points are collinear, normalizing to $\{0, e_1, \lambda e_1, e_2, \dots, e_n\}$ forces $(n - 1)(p - 1)$ steps just to hit $(-1, \dots, -1)$ in the last $n - 1$ coordinates, leaving $(1, -1, \dots, -1)$ uncovered.

## Independent Zero-Float Verification

`verify_dhar_luo_sumsets_exact_iff.py` exhaustively checks all normal-form vectors $a \in \mathbb{F}_p^n$ for $(p, n) \in \{(3, 2), (3, 3), (5, 2)\}$ confirming exact equivalence between $(n - 1)(p - 1)$-step sumset coverage and $\operatorname{rank}(Q) \ge 2$, computes the exact sumset growth $|jA| = (1, 6, 21, 50, 81)$ for the separation counterexample $n = 4, p = 3, a = (1, 1, 1, 2)$, checks $\binom{p - 1}{(p - 1)/2} \not\equiv 0 \pmod p$ for all odd primes $3 \le p \le 47$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_dhar_luo_sumsets_exact_iff.py
python -B -S -O verify_dhar_luo_sumsets_exact_iff.py
```

## References

1. Manik Dhar and Sammy Luo, *Iterated sumset expansion in $\mathbb{F}_p^n$*, preprint (9 Oct 2025), `arXiv:2510.08857v1` [math.CO], DOI: `10.48550/arXiv.2510.08857` (Theorems 1.3–1.4 and deterministic $(n+2)$-point problem, p. 2; Section 4 leading-form discussion, p. 6).
2. Sammy Luo, *The shift operator polynomial method*, preprint (2023), `arXiv:2311.08873` [math.CO].
3. Benjamin Klopsch and Vsevolod F. Lev, *Generating abelian groups by addition only*, *Forum Mathematicum* **21** (2009), no. 1, 23–41, DOI: `10.1515/forum.2009.002` (`arXiv:0911.2966`).

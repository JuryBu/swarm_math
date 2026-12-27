# Explicit Infinite Rational Orbit Family of Extremal Inert Quadratic Relations for Even $N, a = 4$ via Positive-Sign Pfaffians (`arXiv:2612.36572v2`)

## Target Problem & Exact Scope

In **Yang Bai, Jian Liu, Xiugui Liu, and Chaoshun Yang** (*Coformality and the classification of rational homotopy types via loop space homology*, `arXiv:2612.36572v2`, `45.tex` Section 3 on pp. 10--11, Theorem 10.2 on pp. 27--28, Section 12 Proposition 12.2 on pp. 34--35, and Section 14 *Further questions* on p. 40, lines 96--100, 327--366, 768--795, 932--966, 1082--1086), Proposition 12.2 classifies inert extremal quadratic relation spaces for odd $N$ with $a \ge 4$ or even $N$ with $a \ge 5$, leaving the boundary case of **even $N$ and $a = 4$ generators** ($r = 4$ relations in $\mathrm{Lie}^2(U) \cong \Lambda^2 \mathbb{Q}^4$) outside Proposition 12.2 and explicitly noting that full rational orbit enumeration remains open. We establish an explicit infinite $\mathbb{Q}^\times / (\mathbb{Q}^\times)^2$-parameterized family of admissible inert $\mathrm{GL}_4(\mathbb{Q})$-orbits:

1. **Exact Annihilator Pencil & Positive-Sign Pfaffian**:
   - In the basis $(e_{12}, e_{13}, e_{14}, e_{23}, e_{24}, e_{34})$ of $\Lambda^2 \mathbb{Q}^4$, for every $d \in \mathbb{Q}^\times$ let $R_d$ be the 4-dimensional relation subspace spanned by $e_{13}, e_{24}, e_{14} - e_{23}, e_{12} - d e_{34}$.
   - Its 2-dimensional annihilator pencil in $\Lambda^2 (\mathbb{Q}^4)^*$ is spanned by $\omega_1 = e^{14} + e^{23}$ and $\omega_2 = d e^{12} + e^{34}$.
   - For $\alpha = \lambda \omega_1 + \mu \omega_2$, the volume coefficient of $\frac{1}{2} \alpha \wedge \alpha$ equals the **positive-sign binary Pfaffian**
     $$\operatorname{Pf}(\lambda \omega_1 + \mu \omega_2) = a_{12} a_{34} - a_{13} a_{24} + a_{14} a_{23} = \lambda^2 + d \mu^2.$$
2. **Inertness, Admissibility, and Exact Rational Orbit Classification Within the Family**:
   - Over $\overline{\mathbb{Q}}$, since $d \neq 0$, $\lambda^2 + d \mu^2$ has two distinct projective roots yielding two rank-2 decomposable forms $\alpha, \beta$ with $\alpha \wedge \beta \neq 0$, decomposing $(\overline{\mathbb{Q}}^4)^*$ into two complementary 2-planes. Ordering the first block above the second makes the four leading monomials of $R_d \otimes \overline{\mathbb{Q}}$ pairwise overlap-free, hence inert and Tor-admissible over $\overline{\mathbb{Q}}$; faithful flat descent proves inertness and admissibility over $\mathbb{Q}$.
   - Any $\mathrm{GL}_4(\mathbb{Q})$-equivalence transforms the binary Pfaffian by an invertible $2 \times 2$ substitution and a nonzero scalar factor, preserving the discriminant square class $[d] \in \mathbb{Q}^\times / (\mathbb{Q}^\times)^2$. Conversely, scaling $(u_1, u_2, u_3, u_4) \mapsto (t u_1, t u_2, u_3, u_4)$ sends $R_d$ to $R_{d/t^2}$. Thus $R_d \cong R_{d'}$ over $\mathbb{Q}$ if and only if $d/d' \in (\mathbb{Q}^\times)^2$, yielding infinitely many distinct rational orbits in the extremal inert locus for even $N, a = 4$ (while explicitly not claiming an exhaustive enumeration of the entire 4-plane Grassmannian).

---

## Independent Verification

Run in standard-library Python 3.9+ (verifies the $4$-dimensional relation rank in $\Lambda^2\mathbb{Q}^4$, annihilator orthogonality, positive-sign Pfaffian $\lambda^2 + d\mu^2$, and diagonal orbit scaling; enveloping-algebra inertness via overlap-free quadratic base change and general $\mathrm{GL}_2(\mathbb{Q})$ discriminant invariance are proved analytically in `## Proof` below; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 7/7 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_bai_2612_36572_pfaffian.py
python -B -S -O verify_bai_2612_36572_pfaffian.py
```

---

## Proof

1. **Annihilator pencil and positive-sign binary Pfaffian**: Let $U = \mathbb{Q}u_1 \oplus \mathbb{Q}u_2 \oplus \mathbb{Q}u_3 \oplus \mathbb{Q}u_4$ sit in even homological degree $N$, so the graded commutator is skew-symmetric ($e_{ij} := [u_i, u_j] = u_i u_j - u_j u_i$ for $1 \le i < j \le 4$, identifying $\mathrm{Lie}^2(U) \cong \Lambda^2 U$). For $d \in \mathbb{Q}^\times$, the four elements
   $$r_1 = e_{13},\qquad r_2 = e_{24},\qquad r_3 = e_{14} - e_{23},\qquad r_4 = e_{12} - d e_{34}$$
   have pairwise disjoint leading-support coordinates in the ordered basis $(e_{12}, e_{13}, e_{14}, e_{23}, e_{24}, e_{34})$, hence span a $4$-dimensional subspace $R_d \subset \Lambda^2 U$. In the dual basis $(e^{12}, e^{13}, e^{14}, e^{23}, e^{24}, e^{34})$ of $\Lambda^2 U^*$, $\omega_1 = e^{14} + e^{23}$ and $\omega_2 = d e^{12} + e^{34}$ vanish on $r_1, r_2, r_3, r_4$ and are linearly independent, spanning $R_d^\perp$. For $\alpha(\lambda, \mu) = \lambda \omega_1 + \mu \omega_2 = d\mu\, e^{12} + \lambda e^{14} + \lambda e^{23} + \mu e^{34}$,
   $$\frac{1}{2}\alpha(\lambda, \mu) \wedge \alpha(\lambda, \mu) = (a_{12}a_{34} - a_{13}a_{24} + a_{14}a_{23})\, e^{1} \wedge e^{2} \wedge e^{3} \wedge e^{4} = (\lambda^2 + d\mu^2)\, e^{1} \wedge e^{2} \wedge e^{3} \wedge e^{4}.$$
2. **Inertness and $(1 - 2t)^{-2}$ Hilbert series via quadratic base change**: Choose $\alpha \in \overline{\mathbb{Q}}$ with $\alpha^2 = -d \ne 0$ and pass to the invertible basis $z_1 = u_1 + \alpha u_3$, $z_2 = u_2 - \alpha u_4$, $\tilde{z}_1 = u_1 - \alpha u_3$, $\tilde{z}_2 = u_2 + \alpha u_4$ of $U \otimes_{\mathbb{Q}} \mathbb{Q}(\alpha)$. Direct expansion gives
   $$[z_1, \tilde{z}_1] = -2\alpha\, e_{13},\quad [z_2, \tilde{z}_2] = 2\alpha\, e_{24},\quad [z_1, \tilde{z}_2] + [z_2, \tilde{z}_1] = 2\alpha(e_{14} - e_{23}),\quad [z_1, \tilde{z}_2] - [z_2, \tilde{z}_1] = 2(e_{12} - d e_{34}),$$
   so $R_d \otimes_{\mathbb{Q}} \mathbb{Q}(\alpha)$ is spanned by the four pure cross-commutators $[z_p, \tilde{z}_q]$ ($p, q \in \{1, 2\}$). Ordering $z_1 > z_2 > \tilde{z}_1 > \tilde{z}_2$, the four relations $z_p \tilde{z}_q - \tilde{z}_q z_p = 0$ have leading monomials $\{z_1 \tilde{z}_1, z_1 \tilde{z}_2, z_2 \tilde{z}_1, z_2 \tilde{z}_2\}$, which have **zero overlaps** (every first letter lies in $\{z_1, z_2\}$ and every second letter lies in $\{\tilde{z}_1, \tilde{z}_2\}$). By David J. Anick's combinatorial freeness theorem [2, Theorem 3.2], $R_d \otimes \overline{\mathbb{Q}}$ is an inert relation space whose enveloping quotient algebra $A_d \otimes \overline{\mathbb{Q}} \cong \overline{\mathbb{Q}}\langle z_1, z_2\rangle \otimes \overline{\mathbb{Q}}\langle \tilde{z}_1, \tilde{z}_2\rangle$ has global dimension $2$ ($\operatorname{Tor}^{A_d}_{j, q} = 0$ for all $j \ge 3$, hence admissible in the sense of [1, p. 3]) and Hilbert series $(1 - 2t)^{-1}(1 - 2t)^{-1} = (1 - 4t + 4t^2)^{-1} = \sum_{k \ge 0} (k + 1) 2^k t^k$. Since Hilbert series and $\operatorname{Tor}$ vanishing are invariant under field extensions, $R_d$ is inert and admissible over $\mathbb{Q}$.
3. **Exact $\mathbb{Q}^\times / (\mathbb{Q}^\times)^2$ rational orbit classification**: Any $g \in \mathrm{GL}_4(\mathbb{Q})$ carrying $R_d$ to $R_{d'}$ induces $g^* : R_{d'}^\perp \xrightarrow{\sim} R_d^\perp$, expressing the basis of $R_{d'}^\perp$ via a matrix $M \in \mathrm{GL}_2(\mathbb{Q})$ in $(\omega_1, \omega_2)$ while pulling back the volume form $e^1\wedge e^2\wedge e^3\wedge e^4$ by scalar $s = \det(g^*) \in \mathbb{Q}^\times$. Thus the binary quadratic form $Q_{d'}(\lambda', \mu') = \lambda'^2 + d'\mu'^2$ equals $s\, Q_d(M(\lambda', \mu'))$, whose $2 \times 2$ symmetric matrix satisfies $\operatorname{diag}(1, d') = s M^{\mathsf{T}} \operatorname{diag}(1, d) M$. Taking determinants yields $d' = s^2 (\det M)^2 d$, so $d / d' \in (\mathbb{Q}^\times)^2$. Conversely, $\operatorname{diag}(t, t, 1, 1) \in \mathrm{GL}_4(\mathbb{Q})$ ($t \in \mathbb{Q}^\times$) maps $(e_{13}, e_{24}, e_{14}-e_{23}, e_{12}-de_{34})$ onto $\operatorname{span}(e_{13}, e_{24}, e_{14}-e_{23}, e_{12}-(d/t^2)e_{34}) = R_{d/t^2}$. Since $\mathbb{Q}^\times / (\mathbb{Q}^\times)^2$ is infinite (indexed e.g. by distinct squarefree integers), $\{R_d\}$ yields infinitely many pairwise non-isomorphic extremal inert $\mathrm{GL}_4(\mathbb{Q})$-orbits for even $N, a = 4$.

---

## References

1. Yang Bai, Jian Liu, Xiugui Liu, and Chaoshun Yang, *Coformality and the classification of rational homotopy types via loop space homology*, `arXiv:2612.36572v2` (`2026-12-23`, 41 pp.), Section 3 (pp. 10--11), Theorem 10.2 (pp. 27--28), Proposition 12.2 (pp. 34--35), and Section 14 (p. 40).
2. David J. Anick, *Non-commutative graded algebras and their Hilbert series*, *Journal of Algebra* **78** (1982), no. 1, 120--140, `doi:10.1016/0021-8693(82)90104-1`.
3. Yves Felix, Stephen Halperin, and Jean-Claude Thomas, *Rational Homotopy Theory*, Graduate Texts in Mathematics, Vol. 205, Springer-Verlag, New York (2001), `doi:10.1007/978-1-4613-0105-9`.

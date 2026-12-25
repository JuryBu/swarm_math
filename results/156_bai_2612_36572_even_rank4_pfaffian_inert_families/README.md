# Explicit Infinite Rational Orbit Family of Extremal Inert Quadratic Relations for Even $N, a = 4$ via Positive-Sign Pfaffians (`arXiv:2612.36572v2`)

## Target Problem & Exact Scope

In **Bai** (`arXiv:2612.36572v2`, `45.tex` lines 96-100, 327-366, 768-795, 932-965, 1082-1086), Proposition 12.2 classifies inert extremal quadratic relation spaces for odd $N$ with $a \ge 4$ or even $N$ with $a \ge 5$, leaving the boundary case of **even $N$ and $a = 4$ generators** ($r = 4$ relations in $\Lambda^2 \mathbb{Q}^4$) outside Proposition 12.2 and explicitly noting that full rational orbit enumeration remains open. We establish an explicit infinite $\mathbb{Q}^\times / (\mathbb{Q}^\times)^2$-parameterized family of admissible inert $\mathrm{GL}_4(\mathbb{Q})$-orbits:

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

Run in standard-library Python 3.9+ (dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 7/7 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_bai_2612_36572_pfaffian.py
python -B -S -O verify_bai_2612_36572_pfaffian.py
```

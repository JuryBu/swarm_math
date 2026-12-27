# Diagonal Saturation of Freese's Theorem IV.5 Hypothesis and Non-Lattice-Invariance of the Bifurcation $\sigma \wedge \eta_0 = 0$ Across Strict $\mathbf{E}_1$ Algebras (`arXiv:2612.39309v1`)

## Target Problem & Exact Scope

**Stefano Fioravanti, Claudia Fracchia, and Ludovica Lisi**, *On Some Applications of Freese's Technique* (`arXiv:2612.39309v1 [math.RA]`, submitted 20 November 2026, 6 pp.; `paper_Freese_Tech.tex` lines 180--207, 349--373, 1269--1389; Theorem IV.5 on pp. 4--5 and concluding remark on p. 5) study the Freese duplicate $A(\alpha)$ for an algebra whose congruence lattice embeds the six-element labeled lattice $\mathbf{E}_1$ ($\zeta < \alpha, \delta < \gamma < \omega$, $\zeta < \beta < \omega$, $\beta \wedge \gamma = \alpha \wedge \delta = \zeta$, $\beta \vee \alpha = \beta \vee \delta = \omega$, with $\zeta = 0$ in Figure 2), stating Theorem IV.5 under the hypothesis $\eta_0 \le \sigma$ where $\sigma = (\beta_0 \wedge \beta_1) \vee (\delta_0 \wedge \delta_1)$, and suspecting (p. 5, line 1387) that this condition cannot be expressed directly on the congruences of the base algebra.

We clarify the exact logical status of the Theorem IV.5 hypothesis and resolve the genuine duplicate bifurcation:

1. **Universal Diagonal Saturation ($\eta_0 \le \sigma$ Is Never Realized; Theorem IV.5 Is Vacuously True)**:
   For every algebra carrying a labeled $\mathbf{E}_1$-embedding (with arbitrary strict bottom $\zeta < \alpha$), $\eta_0 \not\le \sigma$ holds universally.
2. **Non-Lattice-Invariance of the Genuine Bifurcation $\sigma \wedge \eta_0 = 0$ vs. $\sigma \wedge \eta_0 \neq 0$**:
   Two finite unary algebras whose complete base congruence lattices are both strictly isomorphic to the labeled lattice $\mathbf{E}_1$ exhibit opposite duplicate behaviors: a $4$-element witness ($6$-element duplicate with $21$ congruences and $\sigma \wedge \eta_0 = 0$) and a $360$-element $S_6$-grid witness ($1080$-element duplicate with $\sigma \wedge \eta_0 \neq 0$ having $720$ blocks and $2993 = 2974 + 19$ congruences by subgroup-lattice parameterization).

## Proof

1. **Diagonal Saturation**:
   Let $\Delta_\zeta = \{(x, y) \in A(\alpha) : x\,\zeta\,y\}$. Both $\beta_0 \wedge \beta_1$ and $\delta_0 \wedge \delta_1$ saturate $\Delta_\zeta$: if $(u, v) \in A(\alpha)$ is $(\beta_0 \wedge \beta_1)$-related to $(x, y) \in \Delta_\zeta$, then $u\,\beta\,x\,\zeta\,y\,\beta\,v$ gives $u\,\beta\,v$ while $(u, v) \in A(\alpha)$ gives $u\,\alpha\,v$, forcing $u\,(\alpha \wedge \beta)\,v$, i.e., $u\,\zeta\,v$ (and symmetrically for $\delta$). Hence $\Delta_\zeta$ is a union of $\sigma$-blocks. Since $\zeta < \alpha$ strictly, choosing $(x, y) \in \alpha \setminus \zeta$ places $(x, x) \in \Delta_\zeta$ and $(x, y) \notin \Delta_\zeta$ in the same $\eta_0$-block but in distinct $\sigma$-blocks, proving $\eta_0 \not\le \sigma$ (so Theorem IV.5 holds vacuously as an implication and is not refuted).
2. **Strict $\mathbf{E}_1$ Witnesses Separating $\sigma \wedge \eta_0 = 0$ from $\sigma \wedge \eta_0 \neq 0$**:
   - *Negative witness ($\sigma \wedge \eta_0 = 0$)*: On $\{0, 1, 2, 3\}$ with $\alpha = 0012$, $\beta = 0101$, $\delta = 0122$ and all $10$ unary operations preserving $\{\alpha, \beta, \delta\}$, $\operatorname{Con}(A)$ is strictly the $6$-element lattice $\mathbf{E}_1$, the $6$-element duplicate has exactly $21$ congruences among all $203$ partitions, and $\sigma \wedge \eta_0 = 0$.
   - *Positive witness ($\sigma \wedge \eta_0 \neq 0$) and subgroup-lattice congruence count*: On the $360$ pairs $(T, c)$ of the $60$ unlabeled $2 \times 3$ grids $T$ in $6$ colors with color $c \in \{0, \dots, 5\}$, under $S_6$ color permutations and constant-color grid resets $(T, c) \mapsto (h(T), z)$, $\operatorname{Con}(A)$ is strictly $\mathbf{E}_1$, while on the $1080$-element duplicate $\sigma$ splits into blocks of sizes $360$ (diagonal) and $720$ (off-diagonal), yielding $720$ blocks for $\sigma \wedge \eta_0 \neq 0$. Parameterizing $S_6$-invariant reset-compatible partitions across the diagonal orbit $G/D$ ($|D| = 2$, grid stabilizer $|H| = 12$ with $16$ subgroups, $4$ containing $D$) and regular orbit $G/1$ ($1455$ subgroups of $S_6$ in $56$ conjugacy classes, $2$ overgroups $H_c, S_6$ of the order-$120$ color stabilizer contributing $[S_6 : H_c] + [S_6 : S_6] = 6 + 1 = 7$ nontrivial reset-coupled coset congruences alongside $\sum_{D \le K \le H} [H : K] = 6 + 3 + 2 + 1 = 12$) yields $2974 = 16 \cdot 4 + 2 \cdot 1455$ separated congruences and $19 = 12 + 7$ mixed congruences, totaling $2993$. (Disjoint union of unary operation symbols gives a single shared signature.)

## Independent Verification

Run in standard-library Python 3.9+ (exhaustive partition enumeration over all $15$ base and $203$ duplicate partitions of the $4$-element witness, explicit $360$-element base and $1080$-element duplicate $\sigma$-block and $\sigma \wedge \eta_0$ component verification, and exhaustive enumeration of all $1455$ subgroups of $S_6$ evaluating the $2974 + 19 = 2993$ subgroup-lattice congruence count; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, $8/8$ physical subprocess mutations on the $4$-element and $360$-element duplicate constructions killed in both modes; see also companion arbitrary-arity generalization in `results/165_fioravanti_2612_39309_arbitrary_arity_quasi_diagonal_saturation_and_iv5`):

```bash
python -B -S verify_fioravanti_2612_39309_e1_duplicate_congruences.py
python -B -S -O verify_fioravanti_2612_39309_e1_duplicate_congruences.py
```

## References

1. Stefano Fioravanti, Claudia Fracchia, and Ludovica Lisi, *On Some Applications of Freese's Technique*, `arXiv:2612.39309v1 [math.RA]`, submitted 20 November 2026, 6 pp. (Section III, pp. 1--2; Theorem IV.5 and remark, pp. 4--5). https://arxiv.org/abs/2612.39309
2. Paolo Agliano, Stefano Bartali, and Stefano Fioravanti, *On Freese's technique*, International Journal of Algebra and Computation **33**(08) (2023), 1599--1616. https://doi.org/10.1142/S0218196723500601
3. R. Freese, *Alan Day's early work: congruence identities*, Algebra Universalis **34**(1) (1995), 4--23. https://doi.org/10.1007/BF01200487
4. J. B. Nation, *Varieties whose congruences satisfy certain lattice identities*, Algebra Universalis **4**(1) (1974), 78--88. https://doi.org/10.1007/BF02485709
5. Stefano Fioravanti, *Commutator equations*, International Journal of Algebra and Computation **34**(08) (2024), 1273--1291. https://doi.org/10.1142/S0218196724500541

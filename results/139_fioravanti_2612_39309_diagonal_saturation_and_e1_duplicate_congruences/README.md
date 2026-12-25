# Diagonal Saturation of Freese's Theorem IV.5 Hypothesis and Non-Lattice-Invariance of the Bifurcation $\sigma \wedge \eta_0 = 0$ Across Strict $\mathbf{E}_1$ Algebras (`arXiv:2612.39309v1`)

## Target Problem & Exact Scope

**Stefano Fioravanti, Marco Fracchia, and Paolo Lisi (`arXiv:2612.39309v1`, submitted 20 Nov 2026)** (*paper_Freese_Tech.tex*, lines 180–207, 349–373, 1266–1389, Theorem IV.5) study the Freese duplicate $A(\alpha)$ for an algebra whose congruence lattice embeds the labeled lattice $\mathbf{E}_1$ ($\zeta < \alpha, \delta < \gamma < \omega$, $\zeta < \beta < \omega$, $\beta \wedge \gamma = \alpha \wedge \delta = \zeta$, $\beta \vee \alpha = \beta \vee \delta = \omega$), stating Theorem IV.5 under the hypothesis $\eta_0 \le \sigma$, where $\sigma = (\beta_0 \wedge \beta_1) \vee (\delta_0 \wedge \delta_1)$, and conjecturing (line 1387) that the hypothesis cannot be expressed directly in terms of base congruences.

We clarify the exact logical status of the original hypothesis and resolve the genuine non-lattice-invariance bifurcation:

1. **Diagonal Saturation: The Original Hypothesis $\eta_0 \le \sigma$ Is Always False (Vacuous Implication)**:
   - Let $\Delta_\zeta = \{(x, y) \in A(\alpha) : x\,\zeta\,y\}$. Both $\beta_0 \wedge \beta_1$ and $\delta_0 \wedge \delta_1$ preserve $\Delta_\zeta$: if $(u, v)$ is $\beta_0 \wedge \beta_1$-related to $(x, y) \in \Delta_\zeta$, then $u\,\beta\,x\,\zeta\,y\,\beta\,v$ and $u\,\alpha\,v$, forcing $u\,(\alpha \wedge \beta)\,v$, i.e., $u\,\zeta\,v$ (and identically for $\delta$). Hence $\Delta_\zeta$ is a union of $\sigma$-blocks.
   - Because $\zeta < \alpha$ strictly, picking $x\,\alpha\,y$ with $(x, y) \notin \zeta$ puts $(x, x)$ and $(x, y)$ in the same $\eta_0$-block but in different $\sigma$-blocks. Thus $\eta_0 \not\le \sigma$ holds universally for **every** algebra with a labeled $\mathbf{E}_1$-embedding. This renders Theorem IV.5 vacuously true as an implication (it does **not** refute Theorem IV.5).
2. **Non-Lattice-Invariance of the Genuine Bifurcation Predicate $\sigma \wedge \eta_0 = 0$ vs. $\sigma \wedge \eta_0 \neq 0$**:
   - We construct two finite unary algebras whose **complete** base congruence lattices are both strictly isomorphic to the labeled lattice $\mathbf{E}_1$ (preserving $\alpha, \beta, \delta, \gamma, \zeta, \omega$), yet whose duplicate bifurcations disagree:
     - **Negative Example ($\sigma \wedge \eta_0 = 0$)**: A $4$-element algebra on $\{0, 1, 2, 3\}$ with $\alpha = 0012$, $\beta = 0101$, $\delta = 0122$ and all $10$ unary operations preserving these three partitions. Its duplicate has $6$ elements, exact congruence count **`21`** (verified over all $203$ partitions), and $\sigma \wedge \eta_0 = 0$.
     - **Positive Example ($\sigma \wedge \eta_0 \neq 0$)**: The $360$-element algebra of pairs $(T, c)$ where $T$ ranges over all $60$ unlabeled $2 \times 3$ grids of $6$ colors $\{0, \dots, 5\}$ and $c$ is a color, with $S_6$ color permutations and all constant-color grid resets $(T, c) \mapsto (h(T), z)$. Its complete base congruence lattice is strictly labeled $\mathbf{E}_1$; its $1080$-element duplicate splits $\sigma$ into two blocks of sizes $360$ (diagonal) and $720$ (off-diagonal), yielding $720$ blocks for $\sigma \wedge \eta_0 \neq 0$.
   - **Complete Exhaustive Enumeration of All Duplicate Congruences on the $1080$-Element Duplicate**: Parameterizing $S_6$-invariant partitions on the two orbits $G/D$ (diagonal, $|D| = 2$) and $G/1$ (regular) compatible with all resets reduces the full duplicate congruence lattice to subgroup intervals and mixed cosets (enumerating all $1455$ subgroups of $S_6$ in $56$ conjugacy classes, $16$ subgroups of $H = S_2 \times S_3$ with $4$ containing $D$), yielding **`2993 = 2974 + 19`** congruences with zero omissions. (A shared unary signature is obtained via disjoint union of operation symbols interpreted as identities where unused.)

---

## Independent Verification

Run in standard-library Python 3.9+ (exhaustive base and duplicate partition checks for the $4$-element algebra, full $360$-element / $1080$-element duplicate connected-component check, and complete $S_6$ subgroup-lattice enumeration; pure 7-bit ASCII, LF, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `8/8` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_fioravanti_2612_39309_e1_duplicate_congruences.py
python -B -S -O verify_fioravanti_2612_39309_e1_duplicate_congruences.py
```

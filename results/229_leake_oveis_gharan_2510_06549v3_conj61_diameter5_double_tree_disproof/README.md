# Disproof of the Fixed-Killing-Rate Coloring Generating Polynomial Lorentzianity Conjecture via Diameter-5 Double Trees (Leake-Oveis Gharan `arXiv:2510.06549v3`, Conjecture 6.1)

## Target Problem & Exact Scope

**Jonathan Leake and Shayan Oveis Gharan (`arXiv:2510.06549v3`, PDF p. 28 / printed p. 26, Conjecture 6.1)**:

Let $G$ be a finite graph of maximum degree $\Delta > 1$ with list sizes $|S(v)| \ge \deg(v) + C$, let $\mu$ be the uniform distribution over proper list colorings, and attach to each vertex $u$ a separate absorbing vertex $b_u$ accessed with killing probability $\varepsilon \in (0, 1)$ (moving to each neighbor with probability $(1 - \varepsilon)/\deg(u)$). Conjecture 6.1 asks whether there exists a constant $C > 0$ such that the associated coloring generating polynomial $p_\emptyset$ is $\mathcal{C}_\emptyset$-Lorentzian.

*(Exact scope & boundary: For every **pre-fixed** positive killing rate $0 < \varepsilon < 1$ and every constant $C > 0$—even allowing $C$ to depend arbitrarily on $\varepsilon$—we construct explicit finite diameter-5 trees with identical color lists $[q]$ ($q = \Delta + \lceil C \rceil$) where $p_\emptyset$ violates the necessary closed-cone Hessian inertia condition of $\mathcal{C}_\emptyset$-Lorentzianity. This refutes the conjecture for every fixed $\varepsilon \in (0, 1)$ under the specified killing random walk; it does **not** rule out graph-dependent vanishing $\varepsilon \to 0$ or alternative walks, nor does it disprove rapid mixing of Glauber dynamics.)*

## Main Theorem (Unconditional Counterexample Family for All Fixed $0 < \varepsilon < 1$ and $C > 0$)

Fix any $0 < \varepsilon < 1$ (set $a = 1 - \varepsilon \in (0, 1)$) and any $C > 0$ (set $c = \lceil C \rceil$). For any integer $\Delta \ge 3$, let $T_\Delta$ be the two-level **double tree** of diameter $5$ obtained from a central edge $uv$ by attaching $\Delta - 1$ children to each of $u, v$ and $\Delta - 1$ leaves to each child (so $|V(T_\Delta)| = 2(1 + (\Delta - 1) + (\Delta - 1)^2)$ and $\max\deg = \Delta$). Equip every vertex with the identical list $S(w) = [q]$ where $q = \Delta + c$. Then:

1. **Exact Hitting Probability**: By first-step return recursion on trees ($r_0 = a$, $r_{j+1} = a/\Delta + a(\Delta - 1)r_j r_{j+1}/\Delta$), the hitting probability from $u$ to $v$ prior to absorption is identically
   $$h = r_2 = \frac{a\,[\Delta(1 - a^2) + a^2]}{\Delta^2(1 - a^2) + a^2}.$$
2. **Closed-Cone Inertia Violation**: Differentiating $p_\emptyset$ once along every $\alpha(w)$ ($w \notin \{u, v\}$) lying in the cone closure $\overline{\mathcal{C}_\emptyset}$ (Lemma 4.6 & Lemmas 4.11-4.13 of `arXiv:2510.06549v3`) yields the $(u, v)$ principal Hessian block (up to a positive scalar factor $q^{-1}$)
   $$\begin{pmatrix} 0 & B \\ B & 0 \end{pmatrix} - h I, \qquad B = \frac{J - I}{q - 1},$$
   whose eigenvalues are $1 - h$, $-1 - h$ (multiplicity $1$ each), and $\pm \frac{1}{q - 1} - h$ (multiplicity $q - 1$ each). Whenever $h < \frac{1}{q - 1}$, this principal block has **$q \ge 2$ strictly positive eigenvalues**, contradicting the necessary condition (Definition 2.1(Q) & Lemma 2.2) that every $\overline{\mathcal{C}_\emptyset}$-directional Hessian has at most one positive eigenvalue.
3. **Asymptotic & Concrete Witness**: Since $\Delta h \to a < 1$ while $\Delta/(q - 1) \to 1$, cross-multiplication gives leading term $(1 - a)(1 - a^2)\Delta^2 > 0$, so $h < 1/(q - 1)$ holds for all sufficiently large $\Delta$. Concrete minimal witnesses include:
   - $\varepsilon = 1/2, C = 3, \Delta = 3$: a **14-vertex tree**, $q = 6$, $h = 5/28 < 1/5$ (margin $3/140 > 0$).
   - $\varepsilon = 1/3, C = 3, \Delta = 12$: $h = 32/543 < 1/14$.
   - Complete-graph cross-check ($\varepsilon > 1/2$): $h = (1 - \varepsilon)/[1 + \varepsilon(d - 2)]$, together with a direct definition-level trilinear polarization check of Definition 4.4 on $K_3, q = 5, \varepsilon = 2/3$ yielding the strictly positive-definite $2 \times 2$ Hessian block $\operatorname{diag}(112/75, 14/375)$.

## Independent Zero-Float Verification

`verify_leake_oveis_gharan_double_tree_disproof.py` independently solves the exact rational hitting-probability linear system by Gaussian elimination on double trees ($\Delta = 2, 3, 4$) and complete graphs ($d = 2 \dots 6$), verifies exact agreement with the closed formula $h = r_2$, certifies $h < 1/(q - 1)$ across all $(a, c) \in \{1/3, 1/2, 3/4, 9/10, 99/100\} \times \{1, 3, 27\}$ (including the 14-vertex witness), independently verifies uniform adjacent color-pair marginals on a 4-vertex tree, directly evaluates the Definition 4.4 cubic polynomial on $K_3, q = 5, \varepsilon = 2/3$ by trilinear finite differences (`112/75, 0, 14/375`), and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_leake_oveis_gharan_double_tree_disproof.py
python -B -S -O verify_leake_oveis_gharan_double_tree_disproof.py
```

## Priority & Attribution Note

- **Primary source verification**: All theorem, definition, lemma, and page citations match **Jonathan Leake and Shayan Oveis Gharan**, *Trickle-down Theorems via $\mathcal{C}$-Lorentzian Polynomials II: Pairwise Spectral Influence and Improved Dobrushin's Condition*, `arXiv:2510.06549v3` (`2026-04-02T16:19:00Z`; Definition 2.1 & Lemma 2.2 on PDF p. 12 / printed p. 10, Definition 4.4 on PDF p. 19 / printed p. 17, Lemma 4.6 on PDF p. 20 / printed p. 18, Lemmas 4.11–4.13 on PDF p. 22 / printed p. 20, and Conjecture 6.1 on PDF p. 28 / printed p. 26).
- **External priority status**: Timestamped in commit `5abefb2a125124a51fb710bccff3f985fd9e044e` (`2026-12-25T07:57:53Z`) with `0/15` external collisions across all B656 registries.

## References

1. Jonathan Leake and Shayan Oveis Gharan, *Trickle-down Theorems via $\mathcal{C}$-Lorentzian Polynomials II: Pairwise Spectral Influence and Improved Dobrushin's Condition*, `arXiv:2510.06549v3` (2026), Conjecture 6.1 (printed p. 26 / PDF p. 28).
2. Jonathan Leake, Kasper Lindberg, and Shayan Oveis Gharan, *Optimal Trickle-Down Theorems for Path Complexes via $\mathcal{C}$-Lorentzian Polynomials with Applications to Sampling and Log-Concave Sequences*, 2025 IEEE 66th Annual Symposium on Foundations of Computer Science (FOCS), pp. 1666–1686, DOI: `10.1109/FOCS63196.2025.00097` (`arXiv:2503.01005v3`).
3. Petter Brändén and Jonathan Leake, *Lorentzian polynomials on cones*, Forum of Mathematics, Sigma **14** (2026), DOI: `10.1017/fms.2025.10154` (`arXiv:2304.13203`).
4. Petter Brändén and June Huh, *Lorentzian polynomials*, Annals of Mathematics (2) **192** (2020), no. 3, 821–891, DOI: `10.4007/annals.2020.192.3.4`.
5. Nima Anari, Kuikui Liu, Shayan Oveis Gharan, and Cynthia Vinzant, *Log-concave polynomials II: High-dimensional walks and an FPRAS for counting bases of a matroid*, Annals of Mathematics (2) **199** (2024), no. 1, 259–299, DOI: `10.4007/annals.2024.199.1.4`.

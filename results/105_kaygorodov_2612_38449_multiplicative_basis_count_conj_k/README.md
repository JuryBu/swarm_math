# Complete Resolution of Conjecture `conj:k` ($N(T_k(4, 4)) = k$ over $\mathbb{C}$), Compact 3D $N(A) = 5$, and Catalan Equal-Weight Law (`arXiv:2612.38449v1`)

> **External Priority & Ground-Field Scope Note (`PARTIAL_OVERLAP`)**: The first resolution of `Question 5` / `Conjecture 5` (`conj:k`) over $\mathbb{C}$ is due to **Pranav Bijwe**, `https://github.com/pranavbijwe/kaygorodov-conj5-exact-k-bases` (commit `5c9f1cea0edb`, `2026-12-24T14:42:37Z`, `-18,876 s` before commit `a7888e8d`; posted at `MBMath#3`, `2026-12-24T16:46:29Z`, `-11,444 s`). Bijwe's $k$-dimensional construction uses $(k - 1)(k - 2)$ complex structure constants algebraically independent over $\overline{\mathbb{Q}}$ ($\operatorname{trdeg}_{\overline{\mathbb{Q}}}(F) \ge (k - 1)(k - 2)$), whereas **Theorem 1** here achieves minimal dimension $k$ with explicit integer weights $w_d = 4^{k - d}$ valid over $\mathbb{Q}$, $\overline{\mathbb{Q}}$, and $\mathbb{C}$ without transcendence degree, and **Theorem 2** establishes the net-new equal-weight Catalan law $N(A_{(k, w=3)}) = C_k$ (giving a 3D realization $N(A) = 5$).

## Target Problem & Exact Scope

**Ivan Kaygorodov, Abror Khudoyberdiyev, and Ramziddin Yusupov (`arXiv:2612.38449v1`, 23 Dec 2026)** (*Algebras with a multiplicative basis: $2$-dimensional algebras, embeddings, and open questions*, Section 5, `Question 5` (`q:k`) and `Conjecture 5` (`conj:k`), p. 34):

For a finite-dimensional (not necessarily associative or commutative) $\mathbb{C}$-algebra $A$, a linear basis $\{e_1, \dots, e_n\}$ is a *multiplicative basis* if for all $1 \le i, j \le n$ there exist $k(i, j) \in \{1, \dots, n\}$ and $\lambda_{ij} \in \mathbb{C}$ (allowing $\lambda_{ij} = 0$) such that $e_i e_j = \lambda_{ij} e_{k(i, j)}$. Two multiplicative bases are equivalent if they differ by permutation and non-zero scalar rescaling of basis vectors (equivalently, they define the same unordered $n$-tuple of linearly independent projective lines in $\mathbb{P}(A)$). Let $N(A)$ denote the number of inequivalent multiplicative bases of $A$.

**`Question q:k` / `Conjecture conj:k`**: *Does there exist, for every positive integer $k \ge 1$, a finite-dimensional $\mathbb{C}$-algebra $A$ with exactly $N(A) = k$ inequivalent multiplicative bases?* (The authors note that 2-dimensional algebras realize only $N(A) \in \{0, 1, 2, 3, 4\}$ and that even $k = 5$ was open.)

---

## Main Unconditional Theorems

Independently verified across two zero-shared derivations over the full complex field $\mathbb{C}$ (explicitly ruling out non-real phases, roots of unity, and oblique multi-coordinate bases):

1. **Lemma 1 (Complex Large-Shift Finite Bilinear Closure Collapse)**:
   Let $\alpha \in \mathbb{C}$ satisfy $|\alpha| > 2$, and let $\emptyset \neq S \subset \mathbb{C}$ be a finite subset satisfying $s(t + \alpha) \in S$ for all $s, t \in S$. Then either $S = \{0\}$ or $S = \{1 - \alpha\}$ (in particular $|S| = 1$).
   *Proof*: If $M = \max_{x \in S} |x| > 0$ is attained at $s_0$, then $|t + \alpha| \le 1$ and hence $|t| \ge |\alpha| - 1 > 1$ for every $t \in S$; applying $s_0(\cdot + \alpha)$ to a diameter pair gives $D \ge |s_0| D$, forcing $D = 0$ and $s_0 = 1 - \alpha$.

2. **Theorem 1 (Complete Resolution of `Conjecture conj:k` over $\mathbb{C}$)**:
   For every integer $k \ge 1$, let $T_k(4, 4)$ be the $k$-dimensional upper-triangular idempotent $\mathbb{C}$-algebra with strictly decreasing distance weights $w_d = 4^{k - d}$ ($1 \le d \le k - 1$):
   $$e_i^2 = e_i \quad (1 \le i \le k), \qquad e_i e_j = w_{j - i} e_i \quad (1 \le i < j \le k), \qquad e_j e_i = 0 \quad (1 \le i < j \le k).$$
   Then over the full complex field $\mathbb{C}$,
   $$N\bigl(T_k(4, 4)\bigr) = k,$$
   uniquely represented by the standard basis $\mathcal{B}_0 = \{e_1, \dots, e_k\}$ together with the $k - 1$ two-support idempotent deformations $\mathcal{B}_r = \{e_1, \dots, e_{k - 1},\; e_k + (1 - w_{k - r}) e_r\}$ ($1 \le r \le k - 1$).
   - **No multi-top oblique complex bases**: Top-normalized basis elements $\mathcal{B}_{\mathrm{top}}$ ($v_k = 1$) are strictly closed under multiplication; reverse induction from the highest branching coordinate $i^*$ uses the geometric folding identity $\alpha_p = w_{q - p} - (w_{q - p} - 4^{-(q - p)})\alpha_q$ to enforce $|\alpha_p| \ge 4 > 2$ unconditionally, forcing $|\mathcal{B}_{\mathrm{top}}| = 1$ by Lemma 1.
   - **Strict weight monotonicity blocks cascading trees**: When the ideal basis $\mathcal{B}_H$ already has a deformation $u_* = e_{k - 1} + (1 - w_{k - 1 - r}) e_r$, compatibility with $u_* v$ and $v u_*$ forces $w_{k - r} = w_1$, contradicting $w_{k - r} < w_1$ for all $1 \le r \le k - 2$.

3. **Theorem 2 (Compact 3D Realization $N(A_{(3, w = 3)}) = 5$, Equal-Weight Catalan Law $C_k$, and Exact $\det \neq 0$ Degeneration Counterexamples)**:
   - Replacing strictly decreasing weights by equal large weights $w_1 = \dots = w_{k - 1} = 3$ unlocks the cascading idempotent tree while keeping Lemma 1 intact ($|\pm 3| > 2$), yielding **$N(A_{(k, w = 3)}) = C_k = \frac{1}{k + 1}\binom{2k}{k}$**; in particular **$k = 3$ gives a compact 3-dimensional realization of $N(A) = C_3 = 5$** (while $k = 4$ jumps to $C_4 = 14$).
   - Three sharp hypothesis-necessity counterexamples verified with exact Bareiss determinant $\det \neq 0$:
     1. Small equal pair-weight algebra $A_{(3, w=1)}$ with $(w_{12}, w_{13}, w_{23}) = (1, 1, 1)$ violates $|\alpha| > 2$, spawning oblique non-idempotent bases ($\det = +1$) and $\ge 4$ certified multiplicative bases ($N = 4 \neq 3$);
     2. Zero-weight algebra with $(w_{12}, w_{13}, w_{23}) = (0, 4, 4)$ decouples $e_1, e_2$, spawning dense 3-coordinate oblique bases $\{(1, 1, 0), (1, -1, 0), (-3, -3, 1)\}$ ($\det = -2 \neq 0$) and $\ge 10$ certified multiplicative bases ($N = 10$);
     3. Commutativization $T_4^{\mathrm{comm}}(4, 4)$ collapses the basis tree to $N = 2 < 4$.

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `20/20` isolated physical mutations killed):

```bash
python -B -S verify_kaygorodov_2612_38449_conj_k.py
python -B -S -O verify_kaygorodov_2612_38449_conj_k.py
```

Verified on native Windows Python 3.9 (`PYTHONUTF8=0`, `-B -S` and `-B -S -O` byte-identical stdout):
- Exact verification of all $k$ multiplicative bases of $T_k(4, 4)$ for $k = 1..6$ (including exact Bareiss non-zero determinant, pairwise projective non-equivalence, and multiplicative closure), plus exhaustive verification over idempotent/cascade trees confirming exact counts $N(T_k(4, 4)) = k$ for $k = 1..5$ and Catalan counts $N(A_{(k, w = 3)}) = C_k = 1, 2, 5, 14$ for $k = 1..4$.
- Exact Bareiss determinant and closure verification of the three degeneration witnesses ($w = (1, 1, 1)$ with $N = 4$, $w = (0, 4, 4)$ with $N = 10$, and commutative $T_4^{\mathrm{comm}}(4, 4)$ with $N = 2$).
- Exact verification of the reverse-induction geometric folding inequality $|\alpha_p| \ge 11$ across all branching depths.

## References

1. Ivan Kaygorodov, Abror Khudoyberdiyev, and Ramziddin Yusupov, *Algebras with a multiplicative basis: $2$-dimensional algebras, embeddings, and open questions*, `arXiv:2612.38449v1` [math.RA], December 23, 2026, 41 pp., DOI: `10.48550/arXiv.2612.38449` (Section 5, Question 5 & Conjecture 5, p. 34).
2. Pranav Bijwe, *kaygorodov-conj5-exact-k-bases: Complete proof and zero-Mathlib Lean 4 formalization of Conjecture 5 (conj:k)*, GitHub repository `https://github.com/pranavbijwe/kaygorodov-conj5-exact-k-bases` (commit `5c9f1cea0edb442b03a27f0d644342a880156178`, `2026-12-24T14:42:37Z`) and `https://github.com/khudoyberdiyevabror/MBMath/issues/3` (`2026-12-24T16:46:29Z`).
3. Elisabete Barreiro, Ivan Kaygorodov, and Jose M. Sanchez, *$k$-Modules Over Linear Spaces by $n$-Linear Maps Admitting a Multiplicative Basis*, Algebras and Representation Theory **22** (2019), no. 3, 615-626, DOI: `10.1007/s10468-018-9790-8`.
4. Elisabete Barreiro, Antonio Jesus Calderon, Ivan Kaygorodov, and Jose Maria Sanchez, *$n$-Ary Generalized Lie-Type Color Algebras Admitting a Quasi-multiplicative Basis*, Algebras and Representation Theory **22** (2019), no. 6, 1371-1386, DOI: `10.1007/s10468-018-9824-2`.

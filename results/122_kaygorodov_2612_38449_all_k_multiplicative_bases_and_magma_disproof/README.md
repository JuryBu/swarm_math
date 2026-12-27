# Complete Resolution of `Question 5 / Conjecture 5` ($N(A) = k$ for All $k \ge 1$) and All-Dimension Disproof of `Question 10 / Conjecture 10` (Magma Algebra Degenerations) (`arXiv:2612.38449v1`)

## Priority, Prior Solutions & Exact Residual Contribution

*Priority & Literature Disclosure*: Both target problems of **Ivan Kaygorodov, Abror Khudoyberdiyev, and Ramziddin Yusupov (`arXiv:2612.38449v1`, Dec 2026)** -- Question 5 / Conjecture 5 (`q:k`, `conj:k`, p. 34) and Question 10 / Conjecture 10 (`q:almost`, `conj:almost`, p. 37) -- were resolved prior to this directory's commit (`2026-12-24T23:05:27Z`), both externally on GitHub and in earlier directories of this repository:
1. **Prior External Disproof of Conjecture 10**: GitHub user `minimumnz` (`https://github.com/khudoyberdiyevabror/MBMath/issues/1`, `2026-12-24T04:42:42Z`) disproved Conjecture 10 in all dimensions $n \ge 2$ using the same cyclic-square $\{0, 1\}$-algebra $e_i^2 = e_{(i + 1) \bmod n}$, the Zariski-closed codimension-$1$ character/ideal obstruction on magma algebras, and the dimension inequality $n^2 < 2n^2 - n$. Within this repository, see also the earlier directory `../93_kaygorodov_2612_38449_multiplicative_basis_conj3_conj10/` (`2026-12-24T17:50:47Z`).
2. **Prior External Resolution of Conjecture 5 over $\mathbb{C}$**: Pranav Bijwe (`https://github.com/pranavbijwe/kaygorodov-conj5-exact-k-bases`, commit `5c9f1cea`, `2026-12-24T14:42:37Z`; see also `https://github.com/khudoyberdiyevabror/MBMath/issues/3`, `2026-12-24T16:46:29Z`) proved Conjecture 5 in every dimension $k \ge 3$ over $\mathbb{C}$ via commutative associative algebras with off-diagonal parameters algebraically independent over $\overline{\mathbb{Q}}$. Within this repository, an integer-coefficient $k$-dimensional family was also committed earlier in `../105_kaygorodov_2612_38449_multiplicative_basis_count_conj_k/` (`2026-12-24T19:57:13Z`).
3. **Residual Value of This Directory**: Relative to Bijwe's transcendental-parameter construction over $\mathbb{C}$, Theorem 1 below provides a transcendental-free, small-integer structure-constant family $A_r(2, \dots, k)$ defined over $\mathbb{Q}$ (and over $\mathbb{C}$) via character Fourier inversion, without claiming priority over the prior resolutions above.

## Target Problem & Exact Scope

**Ivan Kaygorodov, Abror Khudoyberdiyev, and Ramziddin Yusupov (`arXiv:2612.38449v1`, Dec 2026)** (*Algebras with a multiplicative basis: $2$-dimensional algebras, embeddings, and open questions*) define a **multiplicative basis** of a finite-dimensional algebra $A$ over $\mathbb{C}$ as a basis $\{e_1, \dots, e_n\}$ with $e_i e_j = \lambda_{ij} e_{k(i,j)}$ ($\lambda_{ij} \in \mathbb{C}$, zero allowed); it is **almost strictly multiplicative** if $\lambda_{ij} \in \{0, 1\}$, and **strictly multiplicative** if $\lambda_{ij} = 1$ (equivalently, a magma algebra $\mathbb{C}[S]$). The count $N(A) \in \mathbb{Z}_{\ge 0} \cup \{\infty\}$ enumerates multiplicative bases modulo permutation and nonzero scalar rescaling of basis vectors (not modulo $\operatorname{Aut}(A)$). An algebra $B$ is a **degeneration** of $A$ if $B \in \overline{\mathrm{GL}_n(\mathbb{C}) \cdot A} \subset \mathbb{C}^{n^3}$.

In Section 5 (*Open questions and conjectures*, pp. 33-37), the authors pose two main open conjectures:
- **`Question 5 / Conjecture 5` (`q:k`, `conj:k`, p. 34)**: Can every positive integer $k \ge 1$ be realized as $N(A) = k$ for some finite-dimensional complex algebra $A$? (The authors explicitly note that they do not know a construction realizing $k = 5$.)
- **`Question 10 / Conjecture 10` (`q:almost`, `conj:almost`, p. 37)**: Is every finite-dimensional complex algebra with a multiplicative basis a degeneration of an algebra with a strictly multiplicative basis (a magma algebra)?

Here we record an independent derivation realizing `Conjecture 5` over $\mathbb{Q}$ for every integer $k \ge 1$ (explicitly realizing $k = 5$ in dimension $5$ with integer structure constants) and disproving `Conjecture 10` in every dimension $n \ge 2$ via two proofs (see the Priority & Literature Disclosure above).

---

## Main Unconditional Theorems

Independently constructed and cross-verified via two zero-shared derivations:

1. **Theorem 1 (Unconditional Positive Resolution of `Question 5 / Conjecture 5` for Every $k \ge 1$)**:
   For $k = 1$, the $1$-dimensional idempotent algebra $\mathbb{C} e_0$ ($e_0^2 = e_0$) satisfies $N = 1$. For every integer $k \ge 2$, set $r = k - 1$ and $\alpha_i = i + 1 \in \{2, \dots, k\}$ ($1 \le i \le r$), and define the $k$-dimensional complex algebra $A_r(\boldsymbol{\alpha}) = \bigoplus_{m = 0}^r \mathbb{C} e_m$ by
   $$e_0^2 = e_0, \qquad e_0 e_i = \alpha_i e_0, \qquad e_i e_0 = 0, \qquad e_i^2 = e_i, \qquad e_i e_j = \alpha_j e_i \quad (1 \le i \neq j \le r).$$
   Then **$N(A_r(\boldsymbol{\alpha})) = 1 + r = k$** for every $k \ge 2$ (in particular, $A_4(2, 3, 4, 5)$ realizes $N = 5$):
   - **Diagonal Right-Multiplication & Invertible Principal Minors**: Writing $\alpha_0 = 0$, $c_i = \alpha_i - 1$, $w_i = \alpha_i / c_i$, and $\sigma(y) = \sum_{j = 1}^r \alpha_j y_j$, multiplication is $(xy)_i = x_i \ell_i(y)$ with $\ell_i(y) = \sigma(y) - c_i y_i$. For every nonempty $S \subseteq \{0, \dots, r\}$, $W_S = \sum_{i \in S} w_i \neq 1$ (either $0$ or $> 1$), so $\ell|_S : \mathbb{C}^S \to \mathbb{C}^S$ is invertible with unique full-$S$ idempotent $v_i = h / c_i$ ($h = 1 / (W_S - 1)$).
   - **Minimal Support Singleton Lemma (Finite Projective Diagonal Group + Full Character Inversion)**: Let $U$ be an arbitrary multiplicative basis (with no assumption that basis elements square to multiples of themselves) and $S$ an inclusion-minimal support of size $s = |S|$. Nonzero restrictions $(\ell_i(b))|_S$ for $b \in U$ generate a finite abelian subgroup $H$ of the projective diagonal torus acting faithfully on the full-$S$ lines of $U$, forcing $|H| \le s$. Coordinate characters $\chi_i : H \to \mathbb{C}^\times$ ($i \in S$) are pairwise distinct by invertibility of $\ell|_S$, so $s = |H|$ and $\{\chi_i : i \in S\} = \widehat{H}$. Choosing $v$ with $\ell_i(v) = 1$ gives lines $(v_i \chi_i(g))$ whose right-multiplication eigenvalues $h(T_g - \chi_i(g))$ ($T_g = \sum_{i \in S} w_i \chi_i(g)$) have constant modulus across all $i \in S$. If $\operatorname{ord}(g) \ge 3$, two circles in $\mathbb{C}$ intersect in at most $2$ points, forcing $T_g = 0$; if $\operatorname{ord}(g) = 2$, $w_i \in \mathbb{R} \implies T_g \in \mathbb{R}$ and $|T_g - 1| = |T_g + 1| \implies T_g = 0$. Fourier inversion forces $w_i$ constant on $S$, contradicting pairwise distinctness of $w_0 = 0$ and $w_i = 1 + 1/i$. Hence $s = 1$.
   - **Finite-Power Peeling & Complete Basis Classification**: If a singleton line is $e_m$ ($m \ge 1$), then $R_{e_m}$ permutes the lines of $U$ with eigenvalue $1$ on $e_m$ and $\alpha_m > 1$ on all complementary coordinates; taking a finite power $R_{e_m}^L$ fixing every line of $U$ forces every other basis line to have zero $m$-coordinate (since $1 \neq \alpha_m^L$). Induction gives $N(Q_r) = 1$ for $Q_r = A_r / \langle e_0 \rangle$ and $e_0 \in U$ for every multiplicative basis of $A_r$. Scaling projected lifts $v_i = e_i + t_i e_0$, closure under $v_i^2$ and $v_i v_j$ ($i \neq j$, where $v_i v_j$ has nonzero $e_i$-projection $\alpha_j e_i$) is equivalent to $t_i \in \{0, 1 - \alpha_i\}$ and $t_i t_j = 0$ ($i \neq j$), yielding exactly $1 + r = k$ pairwise distinct multiplicative bases.

2. **Theorem 2 (Purely Algebraic Incidence Dichotomy & Explicit $\{0, 1\}$ Counterexamples to `Question 10 / Conjecture 10` for Every $n \ge 2$)**:
   Over any algebraically closed field $K$ and $n$-dimensional space $V$, the condition
   $$\exists\, [f] \in \mathbb{P}(V^*) \quad \text{such that} \quad \operatorname{rank}\bigl[\mu^* f,\; f \otimes f\bigr] \le 1$$
   is Zariski closed in the algebra space $\operatorname{Hom}(V \otimes V, V)$ by projectivity of $\mathbb{P}(V^*)$. Every magma algebra $\mathbb{C}[S]$ satisfies it via the augmentation homomorphism $\varepsilon(f_s) = 1$, so every degeneration $B \in \overline{\mathcal{M}_n^{\mathrm{strict}}}$ must satisfy either:
   - **(I)** $B^2 \neq B$, or
   - **(II)** $B$ admits a nonzero algebra homomorphism $\chi : B \to K$.
   For every $n \ge 2$, the **cyclic-square $\{0, 1\}$-almost strictly multiplicative algebra** $C_n = \bigoplus_{i = 0}^{n - 1} K e_i$ defined by $e_i^2 = e_{(i + 1) \bmod n}$ and $e_i e_j = 0$ ($i \neq j$; for $n = 2$, this is $\mathcal{A}_{23}^{0,0}$ of `arXiv:2612.38449v1`) has $C_n^2 = C_n$ yet admits no nonzero homomorphism $\chi : C_n \to K$ (one nonzero $\chi(e_i)$ propagates around the cycle while $e_i e_{i + 1} = 0$ forces adjacent values to vanish). Thus $C_n \notin \overline{\mathcal{M}_n^{\mathrm{strict}}}$ for every $n \ge 2$, disproving `Conjecture 10` even within almost strictly multiplicative algebras.

3. **Theorem 3 (Independent Second Disproof via Strict Zariski Dimension Gap $2n^2 - n > n^2$)**:
   Since there are only $n^{n^2}$ labeled magmas of order $n$, $\dim \overline{\mathcal{M}_n^{\mathrm{strict}}} \le \dim \mathrm{GL}_n = n^2$ (for $n = 2$, exact differentiation of all $16$ labeled binary tables confirms maximum orbit dimension $4$). Conversely, the $n(n - 1)$-parameter slice $e_i^2 = e_i$, $e_i e_j = \alpha_{ij} e_i$ ($i \neq j$) has invertible right-multiplication matrix on a dense open set (containing $\alpha = 0$), forcing coordinate lines to be the unique common $1$-dimensional right ideals and hence $\operatorname{Aut}$ finite ($\le n!$) with zero intersection between orbit and parameter tangent spaces (explicitly verified at $\alpha = 0$ on $(e_i, e_i)$ slots; exact `(orbit, parameter, combined)` ranks are `(4, 2, 6)`, `(9, 6, 15)`, `(16, 12, 28)` for $n = 2, 3, 4$). Thus $\dim \overline{\mathcal{M}_n^{\mathrm{mult}}} \ge 2n^2 - n > n^2 \ge \dim \overline{\mathcal{M}_n^{\mathrm{strict}}}$ for all $n \ge 2$.

---

## Independent Verification

In `verify_kaygorodov_2612_38449_bases_and_magma.py`, `basis(n)` exhaustively enumerates $n$-element multiplicative bases among the $2^n - 1$ nonzero support-unique idempotent lines for $n = 1, \dots, 5$ (relying on the analytic Minimal Support Singleton Lemma and Finite-Power Peeling in Theorem 1 to reduce general multiplicative bases to idempotent lines), while `GEOM` certifies the exact tangent-space ranks of Theorem 3 for $n \in \{2, 3\}$ and all $16$ binary magma tables for $n = 2$ (Theorem 2 is purely algebraic).

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `14/14` isolated physical subprocess mutations killed):

```bash
python -B -S verify_kaygorodov_2612_38449_bases_and_magma.py
python -B -S -O verify_kaygorodov_2612_38449_bases_and_magma.py
```

## References

1. I. Kaygorodov, A. Khudoyberdiyev, and R. Yusupov, *Algebras with a multiplicative basis: $2$-dimensional algebras, embeddings, and open questions*, arXiv:2612.38449v1 (2026), https://doi.org/10.48550/arXiv.2612.38449; companion Lean 4 repository: https://github.com/khudoyberdiyevabror/MBMath.
2. GitHub user `minimumnz`, *Counterexample to Conjecture 10 (Question 10) for all dimensions $n \ge 2$*, Issue #1 on `khudoyberdiyevabror/MBMath` (24 Dec 2026), https://github.com/khudoyberdiyevabror/MBMath/issues/1.
3. P. Bijwe, *Exact $k$ Multiplicative Bases in Dimension $k$ (Resolution of Kaygorodov et al. Conjecture 5)*, GitHub repository `pranavbijwe/kaygorodov-conj5-exact-k-bases` (24 Dec 2026), https://github.com/pranavbijwe/kaygorodov-conj5-exact-k-bases (see also https://github.com/khudoyberdiyevabror/MBMath/issues/3).
4. R. Bautista, P. Gabriel, A. V. Roiter, and L. Salmeron, *Representation-finite algebras and multiplicative bases*, Inventiones Mathematicae 81 (1985), no. 2, 217-285, https://doi.org/10.1007/BF01389052.
5. A. J. Calderon Martin and F. J. Navarro Izquierdo, *Arbitrary algebras with a multiplicative basis*, Linear Algebra and its Applications 498 (2016), 106-116, https://doi.org/10.1016/j.laa.2015.01.021.
6. I. Kaygorodov and Yu. Volkov, *The variety of two-dimensional algebras over an algebraically closed field*, Canadian Journal of Mathematics 71 (2019), no. 4, 819-842, https://doi.org/10.4153/S0008414X18000056.
7. K. Fukova and J. Trlifaj, *Multiplicative bases and commutative semiartinian von Neumann regular algebras*, Journal of Pure and Applied Algebra 229 (2025), no. 10, Paper No. 108075, https://doi.org/10.1016/j.jpaa.2025.108075.

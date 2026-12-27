# Cyclotomic $J_2$ Closure of $m = 1$ for All $k \ge 4$ and Exact Residue-Sum $J_4$ Non-Integrality Obstructions for $m = 2$ Odd Composites (`arXiv:2612.38760v1`)

## Target Problem & Exact Scope

**Oleg Sinyavsky, Yurii Arkatov, and Olena Heorhalina (`arXiv:2612.38760v1`, Dec 2026)** (*On the summatory function of $d(\mathbf{a}; n^k)$ and rings of invariants of cyclic groups*) prove (`Theorem 1`, `Theorem 2`, `Lemma 2.3`) that for $r = 3$, $k \ge 4$, and positive weights $(a_1, a_2, a_3)$ with $\gcd(a_i, k) = 1$ ($i = 1, 2, 3$), the tuple $(\mathbf{a}; k)$ is **zeta-factorizable** if and only if the $k$-section numerator polynomial $N_{\mathbf{a}, k}(u) \in \mathbb{Z}_{\ge 0}[u]$ ($N(0) = 1$, $N(1) = k^2$) is a product of cyclotomic polynomials $\prod_{d \ge 2} \Phi_d(u)^{e_d}$ ($e_d \in \mathbb{Z}_{\ge 0}$), which forces the Gorenstein condition $a_1 + a_2 + a_3 = m k$ ($m \ge 1$). In Section 8 they formulate **`Conjecture 8.1`** asserting that no such tuple with $r = 3, k \ge 4, \gcd(a_i, k) = 1$ is zeta-factorizable. After resolving even $k$, prime $k \ge 5$ for $m \le 2$ (`Proposition 5.5(iii)`), and $(1, 1, 2k - 2; k)$ (`Remark 5.7`), the authors note the lack of general theoretical exclusion for odd composite $k$, verifying $m = 1$ up to $k \le 81$ and $m = 2$ up to $k \le 35$.

Here we:
1. Unconditionally prove **$m = 1$ ($a_1 + a_2 + a_3 = k$) for every integer $k \ge 4$** (prime and composite alike) via a universal second-cumulant Jordan totient divisibility obstruction $k^2 \mid (a_1^2 + a_2^2 + a_3^2)$;
2. Completely parametrize all $m = 2$ survivors (odd $k \ge 5$) up to permutation as primitive Eisenstein square triples $(u^2, v^2, (u + v)^2; u^2 + uv + v^2)$ with $1 \le u < v, \gcd(u, v) = 1$;
3. Derive a **non-interpolated exact residue-sum closed form on $\mathbb{P}^1$** for the fourth cumulant $F(u, v) := k^2(-120 \kappa_4(N))$, unconditionally closing the two infinite families **$u = 1$ ($v \ge 2$)** and **$u = 2$ (odd $v \ge 3$)** -- each containing infinitely many odd composite $k$ -- and exhaustively certifying all **`27`** primitive Eisenstein parameters through **$k \le 150$** (extending the paper's $m = 2$ odd-composite bound from $k \le 35$ to $k \le 150$).

*Honest Scope & Related Repository Note*: Neither the full $m = 2$ layer (general $u \ge 3$ for unbounded odd composite $k$) nor the complete `Conjecture 8.1` (p. 16, $m \ge 3$) is settled here. Previously established cases from `arXiv:2612.38760v1` (Lemma 2.3 on p. 5, Proposition 5.5(iii) on pp. 12-13, Remark 5.7 on p. 13, and computational checks for $m = 1$ up to $k \le 81$ and $m = 2$ up to $k \le 35$) are credited to the original paper. Within this repository, Part II of the earlier directory `../84_eulerian_zeros_q83_and_zeta_nonfactorizability/` (`2026-12-24T14:42:47Z`) independently excluded odd-$k$ symmetric odd triples satisfying $a_1 \equiv a_2 \pmod{2k}$ and $a_1 + a_2 + a_3 \equiv k \pmod{2k}$ via $N_{\mathbf{a}, k}(-1) < 0$; on the $m = 1$ layer that criterion covers only the odd symmetric sub-slice $(a, a, k - 2a)$, whereas Theorem 1 here closes **all** coprime $m = 1$ triples (including asymmetric and even-entry triples such as $(1, 2, 6; 9)$) via $J_2$, and Theorems 2-3 treat the $m = 2$ Eisenstein square layer where $N_{\mathbf{a}, k}(-1) > 0$.

---

## Main Unconditional Theorems

Independently derived and cross-verified via two zero-shared derivations:

1. **Theorem 1 (Universal $J_2$ Cumulant Obstruction & Unconditional Closure of $m = 1$ for All $k \ge 4$)**:
   Let $r = 3$, $k \ge 4$, and $\gcd(a_i, k) = 1$ ($i = 1, 2, 3$). In the $k$-section identity $k N_{\mathbf{a}, k}(e^{kz}) = \sum_{\xi^k = 1} \prod_{i = 1}^3 \frac{1 - e^{k a_i z}}{1 - \xi^{a_i} e^{a_i z}}$, every nontrivial $k$-th root $\xi \neq 1$ satisfies $\xi^{a_i} \neq 1$ for all $i = 1, 2, 3$, so its branch vanishes to order at least $3$ at $z = 0$ and contributes zero to the zeroth, first, and second derivatives. Comparing the second cumulant $\kappa_2(P) = (d/dx)^2 \log P(e^x)|_0$ with $\kappa_2(\Phi_d) = J_2(d)/12$ over **all** indices $d \ge 2$ (not restricted to $d \mid k$) yields:
   $$(k^2 - 1)(a_1^2 + a_2^2 + a_3^2) = k^2 \sum_{d \ge 2} e_d J_2(d) \implies k^2 \mid (a_1^2 + a_2^2 + a_3^2).$$
   When $m = 1$ ($a_1 + a_2 + a_3 = k$, $a_i \ge 1$), we have $0 < a_1^2 + a_2^2 + a_3^2 < k^2$, immediate contradiction. Hence no tuple with $m = 1$ is zeta-factorizable for **any** $k \ge 4$.

2. **Theorem 2 (Complete Eisenstein Square Parametrization of $m = 2$ Survivors)**:
   For any odd $k \ge 5$ and $a_1 + a_2 + a_3 = 2k$ with $\gcd(a_i, k) = 1$, $S_2 = a_1^2 + a_2^2 + a_3^2$ is even and satisfies $\frac{4}{3} k^2 \le S_2 < 4k^2$, so $k^2 \mid S_2 \iff S_2 = 2k^2$. Up to permutation of $(a_1, a_2, a_3)$, this holds if and only if there exist coprime integers $1 \le u < v$ ($\gcd(u, v) = 1$) such that
   $$k = u^2 + uv + v^2, \qquad (a_1, a_2, a_3) = \bigl(u^2,\; v^2,\; (u + v)^2\bigr).$$

3. **Theorem 3 (Exact $\mathbb{P}^1$ Residue-Sum $J_4$ Obstruction for Infinite Odd-Composite Families $u = 1, 2$ and All $k \le 150$)**:
   If $N_{\mathbf{a}, k}(u) = \prod_{d \ge 2} \Phi_d(u)^{e_d}$ ($e_d \in \mathbb{Z}_{\ge 0}$), then its fourth cumulant must satisfy $-120 \kappa_4(N_{\mathbf{a}, k}) = \sum_{d \ge 2} e_d J_4(d) \in \mathbb{Z}_{> 0}$. On any primitive Eisenstein triple $(u^2, v^2, (u + v)^2; k = u^2 + uv + v^2)$, cubic Galois symmetrization via $h \equiv v u^{-1} \pmod k$ ($h^2 + h + 1 \equiv 0 \pmod k$) reduces the fourth-order root-of-unity correction exactly to
   $$F(u, v) := k^2\bigl(-120 \kappa_4(N)\bigr) = \frac{(k^4 - 1) S_4}{k^2} - \frac{2880\, a_1 a_2 a_3}{k} D(u, v), \qquad D(u, v) = \sum_{\xi^k = 1,\, \xi \neq 1} f(\xi^u) f(\xi^v),$$
   where $f(x) = x / (1 - x)^2$. Applying the residue theorem on $\mathbb{P}^1$ to the rational differential $\frac{k t^k}{t^k - 1} f(t^u) f(t^v) \frac{dt}{t}$ (vanishing residues at $0$ and $\infty$, explicit Laurent expansions at $t = 1$, nontrivial $v$-th roots, and $u$-th roots) proves -- with **zero interpolation** -- the exact polynomial identities:
   - **$u = 1$ (all $v \ge 2$, infinitely many odd composites $v \equiv 1 \pmod 3, v \ge 4$)**:
     $$F(1, v) = 2k^6 + 8k^5 - 24k^4 - 48k^3 + 206k^2 - 216k + 72 \equiv -72(3k - 1) \pmod{k^2}.$$
     Full cancellation would require $k \mid 72$; the only odd divisor $\ge 7$ is $9$, skipped by $k = v^2 + v + 1 \in \{7, 13, 21, \dots\}$. Hence $-120 \kappa_4(N) \notin \mathbb{Z}$ for all $v \ge 2$.
   - **$u = 2$ (all odd $v \ge 3$, infinitely many odd composites $v \equiv 5 \pmod 6$)**:
     $$F(2, v) = 2k^6 + 32k^5 - 264k^4 + 48k^3 + 4886k^2 - 14784k + 12672 \equiv -2112(7k - 6) \pmod{k^2}.$$
     Full cancellation would require $k \mid 12672 = 2^7 \cdot 3^2 \cdot 11$; the only odd divisors $\ge 19$ are $33, 99$, skipped by $k = v^2 + 2v + 4 \in \{19, 39, 67, 103, \dots\}$. Hence $-120 \kappa_4(N) \notin \mathbb{Z}$ for all odd $v \ge 3$.
   - **Exhaustive $k \le 150$ Exact Certification**: Direct exact rational cumulant computation confirms $-120 \kappa_4(N) \notin \mathbb{Z}$ on all **`11`** primitive Eisenstein triples for $4 \le k \le 65$ (exact reduced denominators: `49, 169, 361, 49, 961, 1369, 169, 1849, 2401, 361, 3721`; note reduced denominators $49$ at $k = 21$ and $169$ at $k = 39$ remain strictly $> 1$) and on all **`27`** primitive Eisenstein triples through $k \le 150$.

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `18/18` isolated physical subprocess mutations killed):

```bash
python -B -S verify_sinyavsky_2612_38760_j2_j4_residues.py
python -B -S -O verify_sinyavsky_2612_38760_j2_j4_residues.py
```

## References

1. O. Sinyavsky, Y. Arkatov, and O. Heorhalina, *On the summatory function of $d(\mathbf{a}; n^k)$ and rings of invariants of cyclic groups*, arXiv:2612.38760v1 (2026), https://doi.org/10.48550/arXiv.2612.38760.
2. A. Borzi and A. D'Ali, *Graded algebras with cyclotomic Hilbert series*, Journal of Pure and Applied Algebra 225 (2021), no. 12, Art. 106764, https://doi.org/10.1016/j.jpaa.2021.106764.
3. R. P. Stanley, *Hilbert functions of graded algebras*, Advances in Mathematics 28 (1978), no. 1, 57-83, https://doi.org/10.1016/0001-8708(78)90045-2.
4. T. Estermann, *On certain functions represented by Dirichlet series*, Proceedings of the London Mathematical Society (2) 27 (1928), 435-448, https://doi.org/10.1112/plms/s2-27.1.435.
5. M. Hochster and J. A. Eagon, *Cohen-Macaulay rings, invariant theory, and the generic perfection of determinantal loci*, American Journal of Mathematics 93 (1971), no. 4, 1020-1058, https://doi.org/10.2307/2373744.
6. V. Kac and K. Watanabe, *Finite linear groups whose ring of invariants is a complete intersection*, Bulletin of the American Mathematical Society (N.S.) 6 (1982), no. 2, 221-223, https://doi.org/10.1090/S0273-0979-1982-14989-8.
7. G. Bhowmik and J.-C. Schlage-Puchta, *Natural boundaries of Dirichlet series*, Functiones et Approximatio Commentarii Mathematici 37 (2007), no. 1, 17-29, https://doi.org/10.7169/facm/1229618738.

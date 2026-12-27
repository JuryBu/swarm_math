# Affirmative Resolution of Ozawa Question 9.2 (Two-Bridge Subquestion): $c_3(K) \le (c(K)^2 - 1)/2$ and Torus-Knot Sharpness (`arXiv:2611.29175v4`)

## Target Problem & Exact Scope

**Makoto Ozawa (*Does every non-trivial knot have segment number three?*, `arXiv:2611.29175v4` [`math.GT`], pp. 1, 9, 23, Theorem 1.4, Remark 3.3 & Question 9.2)**:
Question 9.2 (p. 23) asks (1) whether there is a polynomial $P$ such that $c_3(K) \le P(c(K))$ for every knot $K$ with segment number $s(K) = 3$, and (2) specifically *"Does every two-bridge knot have an even expansion with $\sum_i n_i \le c(K) - 1$, which would give a quadratic bound for two-bridge knots (Remark 3.3)?"*

*(Exact scope & boundary: We resolve the **second subquestion of Question 9.2 (every two-bridge knot)** completely and unconditionally, proving both the literal even-expansion inequality $N = \sum_{i=1}^{2g} n_i \le c(K) - 1$—with exact equality $N = c(K) - 1$ holding iff $K$ is a $(2, 2g+1)$ torus knot up to mirror—and the resulting Remark 3.3 quadratic 3-segment crossing bound $c_3(K) \le (c(K)^2 - 1)/2$. We explicitly credit Masaaki Suzuki [2] and Masaaki Suzuki and Anh T. Tran [3, §2] for the even continued-fraction crossing-number identity $c(K) = 2N - s$, and explicitly note that Question 9.2's first subquestion (arbitrary non-two-bridge segment-number-3 knots) and sharpness of $c_3$ itself remain open.)*

## Complete Proof

Up to mirror image, represent any two-bridge knot $K = S(p, q)$ with odd $p \ge 3$, even $0 < q < p$, and $\gcd(p, q) = 1$. Iterating nearest-even-integer division on the positive remainder sequence produces the unique even continued fraction $[2a_1, 2a_2, \dots, 2a_{2g}]$ of even length $2g$: consecutive numerators and denominators have opposite parity, so no odd-integer tie occurs and $|r|$ strictly decreases until remainder $0$ at an even index. Set $n_i := |a_i| \ge 1$ and $N := \sum_{i=1}^{2g} n_i$.

Each negative remainder creates an adjacent sign change among the $a_i$; letting $s$ be the number of adjacent sign changes, the known Suzuki-Tran crossing-number identity gives $c(K) = 2N - s$. Since $s \le 2g - 1 \le N - 1$, we obtain
$$N \le c(K) - 1,$$
with equality **if and only if** $n_i = 1$ for all $i$ and every adjacent pair alternates sign ($s = 2g - 1$). Back-substituting $x \mapsto 2 - 1/x$ from the tail $2$ yields $p/q = (2g + 1)/(2g)$, precisely the torus knot $T(2, 2g+1)$ up to mirror (and conversely).

Partitioning $N = U + V$ into odd- and even-index partial sums $U = \sum_{i} n_{2i-1}$ and $V = \sum_{j} n_{2j}$, Ozawa Theorem 1.4 and Remark 3.3 give the 3-segment crossing bound
$$c_3(K) \le N + 2\sum_{i \le j} n_{2i-1} n_{2j} \le N + 2 U V \le N + \frac{N^2}{2} \le (c - 1) + \frac{(c - 1)^2}{2} = \frac{c^2 - 1}{2}. \quad \square$$

## Priority & Attribution Note

- **Retrospective audit (15-source screen, commit `c3f31d24669e`, `2026-12-25T09:39:59Z`)**: No prior external resolution of Question 9.2's two-bridge subquestion appeared before our commit (`ClosedMath` `2611.29175-02` lists it open with `prior: null`). Drew Carlson's Zenodo preprint (`10.5281/zenodo.25586623`, `2026-12-24`) studies knot pour numbers $p(K)$, and `the-omega-institute/trureturing` note `ozawa2026threewaydeadlock.md` addresses torus-knot ratio unboundedness (`v2` Question 10.4), neither overlapping Question 9.2.
- **Bibliographic & statement updates**: Aligned Question 9.2 verbatim with the even continued-fraction sum bound $\sum_i n_i \le c(K) - 1$ on p. 23 of [1], and added published journal metadata and DOIs for Suzuki [2] and Suzuki–Tran [3].

## Independent Zero-Float Verification

`verify_ozawa_q92_twobridge.py` cross-checks standard Euclidean crossing sum $c$ against signed nearest-even continued-fraction division for all coprime odd-even pairs $3 \le p < 100, 2 \le q < p$, certifies $2N - s = c$, verifies the exact torus-knot iff $(N = c - 1) \iff (p = q + 1)$, checks $2 c_3^{\mathrm{ub}} \le c^2 - 1$ for every pair, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## References

1. M. Ozawa, *Does every non-trivial knot have segment number three?*, `arXiv:2611.29175v4` [`math.GT`] (13 Dec 2026), pp. 1, 9, 23, Theorem 1.4, Remark 3.3, and Question 9.2 (cf. *Journal of Knot Theory and Its Ramifications* **35**(11) (2026), DOI `10.1142/S0218216526500215`).
2. M. Suzuki, *Epimorphisms between $2$-bridge knot groups and their crossing numbers*, *Algebraic & Geometric Topology* **17**(4) (2017), 2413–2428, DOI `10.2140/agt.2017.17.2413` (`arXiv:1606.04677v2`).
3. M. Suzuki and A. T. Tran, *Genera and crossing numbers of $2$-bridge knots*, *Fundamenta Mathematicae* **264**(2) (2024), 179–195, DOI `10.4064/fm208-8-2023` (`arXiv:2204.09238v1`, Section 2).

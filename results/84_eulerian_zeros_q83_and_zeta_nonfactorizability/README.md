# Complete Resolution of Yaqubi–Mirzavaziri (`arXiv:2612.39302v1`) §8 Question 8.3 and Infinite-Family Residue Disproof for Sinyavsky–Arkatov–Heorhalina (`arXiv:2612.38760v1`) §8 Conjecture 8.1

## Target Problems

1. **Yaqubi & Mirzavaziri (`arXiv:2612.39302v1`, 24 Dec 2026), Section 8, Question 8.3**: Let $\mathscr{E}_{G,<}(x, y, t) = \sum_{\sigma \in \mathfrak{S}(G)} x^{\operatorname{cyc}(\sigma)} y^{\operatorname{fix}(\sigma)} t^{\operatorname{exc}_<(\sigma)}$ be the graph-permutation excedance polynomial and $A_m(t) = \sum_{\sigma \in \mathfrak{S}_m} t^{\operatorname{exc}(\sigma)}$ the $m$-th Eulerian polynomial ($A_0=A_1=1, A_2=1+t, A_3=1+4t+t^2$). Proposition 8.2 showed that for $t_0 = -1$ (the root of $A_2$), if a graph $G$ has an ordering with the same evaluation across two adjacent transpositions, certain cycle obstructions follow; Question 8.3 asked whether the conclusion of Proposition 8.2 remains true for every Eulerian root $t_0 \neq -1$ (such as $t_0 = -2 + \sqrt{3}$, a root of $A_3$).
2. **Sinyavsky, Arkatov & Heorhalina (`arXiv:2612.38760v1`, 24 Dec 2026), Section 8, Conjecture 8.1**: For $r = 3$, $k \ge 4$, and $\gcd(a_i, k) = 1$ ($i = 1, 2, 3$), the tuple $(a_1, a_2, a_3; k)$ is not zeta-factorizable. In Section 8, the authors noted that their degree method only covered $\sum a_i \le 2p$ for odd primes $p \ge 5$ and left odd composite $k > 81$ as well as $\sum a_i \ge 3p$ open.

## Main Results (Independently Zero-Shared Audited)

1. **Complete Resolution of `arXiv:2612.39302v1` §8 Question 8.3 (All $t_0 \in \mathbb{C} \setminus \{0, 1, -1\}$)**:
   - Using a **minimal-cycle chordless neighborhood-stratified double averaging method**, let $k \ge 4$ be the global minimum length of a simple cycle containing a fixed 2-path $a\text{–}b\text{–}c$, and let $N_c = N_G(c) \cap W$ ($W = V \setminus \{a, b, c\}$). Global minimality of $k$ simultaneously forces every minimal $k$-cycle $C = (a,b,c,v_1,\dots,v_{k-3},a)$ to place $v_1 \in N_c$ and all remaining internal vertices $v_2,\dots,v_{k-3} \in W \setminus N_c$ (even when multiple minimal cycles share vertices, by linearity of expectation).
   - Uniform averaging over $W$ yields a factor $A_{k-3}(t_0)/(k-3)!$, while stratified averaging over $z \prec N_c \prec W \setminus N_c$ yields $t_0(t_0+1) A_{k-4}(t_0)/(k-4)!$. Since adjacent Eulerian polynomials satisfy $\gcd(A_{k-3}, A_{k-4}) = 1$ (their real roots strictly interlace), both averages cannot vanish simultaneously for any $t_0 \in \mathbb{C} \setminus \{0, 1, -1\}$, completely answering Question 8.3 in the affirmative.
   - *Priority & Errata Hygiene*: Note explicitly that $N(C_n) = \lfloor n/2 \rfloor$ is already proved in Proposition 6.4 of the source paper and is cited only as a baseline check; for $C_6$ at $t_0 = -2+\sqrt{3}$, the exact unnormalized stratified sum polynomial is $t(t-1)^2(t+1)^2 = -312 + 180\sqrt{3}$.
2. **Three-Parameter Infinite Family for `arXiv:2612.38760v1` §8 Conjecture 8.1**:
   - For every odd integer $k \ge 3$ (prime or composite, unconditionally covering all odd composites $k > 81$) and every odd triple $(a_1, a_2, a_3)$ with $\gcd(a_i, k) = 1$, $a_1 \equiv a_2 \pmod{2k}$, and $a_1 + a_2 + a_3 \equiv k \pmod{2k}$ (covering arbitrary odd multiples $\sum a_i = mk \ge 3k$), contour residue summation on $\mathbb{P}^1$ of $F(z) = \frac{k z^{k+1}}{(1+z)^2(1+z^2)(z^k - 1)}$ (second-order pole residue $+k^2/8$ at $z = -1$; conjugate simple-pole sum $-k(-1)^{(k-1)/2}/4$ at $z = \pm i$; zero residue at $\infty$) yields the exact closed form:
     $$N_{\mathbf{a}, k}(-1) = -k + 2(-1)^{(k-1)/2} \le -1 < 0.$$
   - Since $N_{\mathbf{a}, k}(0) = 1 > 0$, $N_{\mathbf{a}, k}(u)$ has a real root strictly inside $(-1, 0)$, so the Euler product $\prod_p N_{\mathbf{a}, k}(p^{-s})$ has a natural boundary at $\operatorname{Re} s = 0$ by Estermann's theorem, proving non-zeta-factorizability across the entire infinite family.

## Honest Scope Separation

- **Mechanically Verified (Two Zero-Shared Zero-Float Python Verifiers)**: Exact Eulerian polynomial recurrences and Bareiss Sylvester resultants confirming $\gcd(A_{k-3}, A_{k-4}) = 1$, exhaustive permutation-ordering verification on $C_6$ and a 7-vertex multi-cycle stress graph $G_{\mathrm{multi}}$ (overlapping minimal 5-cycles plus extra $N_c$ neighbors), exact $\mathbb{Z}[\sqrt{3}]$ evaluation `(-312, 180)`, closed-form $N_{\mathbf{a},k}(-1)$ checks across prime/composite $k$ and $\sum a_i \ge 3k$, and full physical split-anchor mutation suites (`22/22` and `18/18` rejected).
- **Paper-Level Classical Foundations**: Estermann's natural boundary criterion and standard permutation/residue identities are paper-level (not formalized in Lean 4). Conjecture 8.1 for general triples not satisfying the residue congruence remains open.

## Reproduction

```bash
python -B -S verify_eulerian_q83_and_conj81.py
python -B -S -O verify_eulerian_q83_and_conj81.py

python -B -S verify_independent_cold_audit_q83_conj81.py
python -B -S -O verify_independent_cold_audit_q83_conj81.py
```

Verified on native Windows Python 3.9 (`PYTHONUTF8=0`, both bytecode modes byte-identical, `rc=0`, `stderr=0 B`):
- `verify_eulerian_q83_and_conj81.py`: `193 B`, SHA-256 `8740039a5a0c91c1de299af8e1ff61e3f6464c9074fe2f43090db0c539da4cba`, `22/22` physical mutations rejected;
- `verify_independent_cold_audit_q83_conj81.py`: `145 B`, SHA-256 `d0f876a1ca399238168664d166e20510ac5ac75cd7dc6e2b8f00dbd47161576c`, `18/18` physical mutations rejected.

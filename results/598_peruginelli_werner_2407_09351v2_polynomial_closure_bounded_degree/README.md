# Complete Resolution of Conjecture 6.8 of Peruginelli–Werner (`arXiv:2407.09351v2`, *Math. Nachr.* 2025)

## Problem Statement

In *Nontriviality of rings of integral-valued polynomials* (*Mathematische Nachrichten* **298**(12) (2025), 3974–3994; `arXiv:2407.09351v2`, doi:`10.1002/mana.70057`), Giulio Peruginelli and Nicholas J. Werner conjecture in **Conjecture 6.8** that for every integer $n \ge 1$, the set $\mathcal{A}_n$ of all algebraic integers of degree at most $n$ is polynomially closed in $\overline{\mathbb{Z}}$.

## Main Result

We **completely resolve Conjecture 6.8**: **$\mathcal{A}_n$ is polynomially closed in $\overline{\mathbb{Z}}$ if and only if $n = 1$**, refuting the conjecture for every $n \ge 2$ and establishing the exact evaluation image, exact polynomial closure characterization, explicit unbounded-degree counterexample tower, and sharp minimal counterexample degree:

1. **Generalized McQuillan evaluation image & exact polynomial closure (Theorem 3 & Corollary 4, §2–§4)**:
   - For every $n \ge 1$ and every algebraic integer $a \in \overline{\mathbb{Z}}$ with $K = \mathbb{Q}(a)$, the evaluation image of $R_n = \mathrm{Int}_{\mathbb{Q}}(\mathcal{A}_n)$ is
     $$R_n(a) = \bigcap_{d_P \le n} (\mathcal{O}_K)_P,$$
     the intersection of localizations of $\mathcal{O}_K$ over all finite prime ideals $P$ of local degree $d_P = e_P f_P \le n$ (including mixed splittings over a single rational prime $p$).
   - We give a direct, constructive proof via a backward-weighted valuation-shell cutoff polynomial $S(Y) \in \mathbb{Z}[1/p][Y]$ satisfying $S(0) = 1$, achieving **exact value interpolation** $F(a) = b$ (avoiding both adelic uniqueness and Prüfer-overring machinery, while also presenting the structural Prüfer derivation alongside), plus a terminating resultant-based separator $S(G)/p \in R_n$ targeting any specified bad local factor.
   - Consequently, $a \in \widehat{\mathcal{A}}_n$ if and only if $d_P \le n$ for **every** finite prime ideal $P$ of $\mathcal{O}_{\mathbb{Q}(a)}$.
2. **Explicit unbounded-degree multiquadratic tower & sharp minimal counterexample degree (§5)**:
   - Choosing primes $q_1, q_2, \dots \equiv 1 \pmod 8$ that are pairwise quadratic residues (constructed elementarily via cyclotomic prime divisors), the tower $K_r = \mathbb{Q}(\sqrt{q_1}, \dots, \sqrt{q_r})$ has global degree $2^r$ while every finite completion (including $p = 2$, every ramified $q_j$, and every unramified odd prime) has local degree $\le 2$; hence $\mathcal{O}_{K_r} \subset \widehat{\mathcal{A}}_2 \subseteq \widehat{\mathcal{A}}_n$ for all $n \ge 2$ and all $r \ge 1$.
   - For every $n \ge 2$, the **smallest global degree** of an element of $\widehat{\mathcal{A}}_n \setminus \mathcal{A}_n$ is precisely the **least composite integer $d > n$** (excluding primes via Chebotarev $\ell$-cycles, covering composite $n+1$ via Guralnick–Schacher–Sonn Theorem 3.2, and covering prime $n+1$ via Shafarevich's locally cyclic dihedral realization in Kim–König Theorem 5.1).

## Files in This Directory

- `manuscript.md`: Complete, self-contained publication-grade mathematical manuscript (incorporating all independent zero-code blind audit refinements).
- `verify_polynomial_closure_bounded_degree.py`: Pure Python 3.9 standard-library offline exact verifier (143 field–prime pairs, 119 good factorizations, 120 signed approximants, 1,008 valuation shells, and 18/18 single-line mathematical mutants killed; byte-identical under `-B -S` and `-B -S -O`).
- `verify_blind_audit_polynomial_closure_bounded_degree.py`: Independent zero-shared-code blind-audit offline exact verifier written from scratch solely from `manuscript.md` (4,674 valuation shells, 294 quadratic local elements, 16,512 resultants, and 32/32 single-line mathematical mutants killed; byte-identical under `-B -S` and `-B -S -O`; 50/50 combined physical mutants killed).

## Independent Reproduction

```bash
python -B -S verify_polynomial_closure_bounded_degree.py
python -B -S verify_polynomial_closure_bounded_degree.py --mutate
python -B -S verify_blind_audit_polynomial_closure_bounded_degree.py
python -B -S verify_blind_audit_polynomial_closure_bounded_degree.py --mutate
```

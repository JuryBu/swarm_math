# Removal of the Perfect-Field Hypothesis: Atomic Factorizability of All Base-Ring Polynomials, Quasi-Atomicity, and Unique Binomial Factorization in $K[M]$ at Characteristic $q$ (Gotti `arXiv:1801.06779v4`, Conjecture 4.11)

## Target Problem & Exact Scope

**Felix Gotti (*Communications in Algebra* **50**(1) (2022), 3–18; `arXiv:1801.06779v4`, p. 13, Conjecture 4.11)** and **Mohamed Benelmekki, Brahim Boulayat, and Ali Tamoussit (`arXiv:2612.21246v1`, Section 3, pp. 9–11, Theorem 3.8 and Corollaries 3.9–3.10)**:

For coprime integers $1 < p < q$ with $q$ prime, let $r = p/q$ and $M = \langle r^j : j \ge 0 \rangle \subset \mathbb{Q}_{\ge 0}$ be the exponential Puiseux monoid (denoted $S_r$ with monoid algebra $F[S_r]$ in Gotti, and $M_r$ with $K[M_r]$ in Benelmekki–Boulayat–Tamoussit). Gotti's Conjecture 4.11 asks over an **arbitrary field** $K$ whether the monoid algebra $K[M]$ is atomic. Recently `arXiv:2612.21246v1` (Theorem 3.8 and Corollaries 3.9–3.10, pp. 10–11) proved atomic factorizability of base-ring polynomials $K[X]$ and quasi-atomicity of $K[M]$ when $\operatorname{char}(K) = q$ under the assumption that $K$ is **perfect**.

*(Exact scope & boundary: We **remove the perfect-field hypothesis completely**, proving for **every field $K$ of characteristic $q$ (including arbitrary imperfect fields)** that (1) every nonzero polynomial $f \in K[X]$ factors into atoms in $K[M]$ with an explicit length bound $q^{w + \lfloor \log_p e_0 \rfloor}$, (2) $K[M]$ is quasi-atomic, and (3) every pure binomial $X^{q^k} - a$ ($a \in K^\times$) has a **unique** factorization into atoms in $K[M]$ up to associates and order (namely $(X^{q^{k - s}} - c)^{q^s}$ where $s \le k$ is maximal with $a = c^{q^s}$, $c \in K$). We do **not** claim that $K[M]$ is globally atomic or a UFD; full Conjecture 4.11 for non-polynomial elements of $K[M]$ remains open.)*

## Main Theorem

Let $1 < p < q$ with $\gcd(p, q) = 1$, $q$ prime, $M = \langle (p/q)^j : j \ge 0 \rangle$, and let $K$ be **any** field (perfect or imperfect) with $\operatorname{char}(K) = q$.

1. **Base-Ring Polynomial Atomic Factorizability (Imperfect Fields Included)**: Every nonzero polynomial $f \in K[X]$ admits a factorization into atoms in $K[M]$. Specifically, if $f \in K[X]$ is monic irreducible with $f(0) \ne 0$ and least positive exponent $e = q^w e_0$ ($q \nmid e_0$), then any factorization $f = \prod_{i=1}^t h_i$ into nonunits in $K[M]$ has length at most $t \le q^{w + \lfloor \log_p e_0 \rfloor}$.
2. **Quasi-Atomicity of $K[M]$**: Every nonzero $h \in K[M]$ has a Frobenius power $h^{q^N} \in K[X]$, so $K[M]$ is quasi-atomic.
3. **Unique Atomic Factorization of Binomials**: For every $a \in K^\times$ and $k \ge 0$, let $0 \le s \le k$ be maximal with $a = c^{q^s}$ ($c \in K$). Then every nonunit factor of $X^{q^k} - a$ in $K[M]$ is associate to a power of $X^{q^{k - s}} - c$, which is an atom in $K[M]$; hence $(X^{q^{k - s}} - c)^{q^s}$ is the unique atomic factorization of $X^{q^k} - a$ in $K[M]$ up to associates.

## Proof Summary

1. **Monoid Valuation Bound (Field-Independent)**: If $e / q^u \in M$ with $u > w$, taking a representation of minimal top degree $d$ ensures the coefficient of $r^d$ is not divisible by $q$, forcing reduced denominator $q^d = q^{u - w}$ and $e / q^u \ge r^{u - w}$, hence $p^{u - w} \le e_0$, i.e. $u \le B := w + \lfloor \log_p e_0 \rfloor$.
2. **Imperfect-Field Factorization Bound**: Given $f = \prod h_i$ with $f \in K[X]$ monic irreducible ($f(0) \ne 0$), choose $N$ so all $h_i^{q^N} \in K[X]$. By UFD in $K[X]$, $h_i^{q^N} = f^{a_i}$ with $\sum a_i = q^N$. Writing $a_i = q^{v_i} t_i$ ($q \nmid t_i$), the least positive exponent of $f^{t_i}$ is $e$ with nonzero coefficient $t_i f(0)^{t_i - 1} [X^e] f$, so $h_i$ contains the exponent $e / q^{N - v_i} \in M$. Thus $N - v_i \le B$, giving $a_i \ge q^{N - B}$ and $t \le q^B$; taking a maximal-length factorization produces an atomic factorization without ever extracting $q$-th roots of field coefficients. For $f = X$, support-span additivity forces monomial factors and $1$ is an atom of $M$.
3. **Binomial Uniqueness**: Any monic factor $h$ of $X^{q^k} - a$ in $K[M]$ becomes $(Y - \gamma)^d$ in $\overline{K}[Y]$ ($Y = X^{1/q^N}$, $\gamma^{q^{N+k}} = a$). Writing $d = q^v t$ ($q \nmid t$), the ratio of constant and lowest nonconstant coefficients recovers $\gamma^{q^v} \in K$, while admissible support forces $q^{v - N} \in M \implies v \ge N$ and maximality of $s$ forces $v \ge N + k - s$, so $q^{N + k - s} \mid d$.

## Independent Zero-Float Verification

`verify_gotti_imperfect_char_q_atomicity.py` verifies with exact integer arithmetic the Frobenius lowest-nonzero-binomial-coefficient law $\min\{j \ge 1 : q \nmid \binom{d}{j}\} = q^{v_q(d)}$, verifies the monoid $M$ denominator bound $u \le v_q(d)$ or $p^{u - v_q(d)} \le d_0$ and absence of $q^{-t} \in M$ across $q \in \{3, 5, 7\}, n \in \{1, 2, 3\}$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_gotti_imperfect_char_q_atomicity.py
python -B -S -O verify_gotti_imperfect_char_q_atomicity.py
```

## References

1. Felix Gotti, *On semigroup algebras with rational exponents*, Communications in Algebra **50** (2022), no. 1, 3–18, DOI: `10.1080/00927872.2021.1949018` (`arXiv:1801.06779v4`, Conjecture 4.11, p. 13).
2. Mohamed Benelmekki, Brahim Boulayat, and Ali Tamoussit, *On the Atomicity of Exponential Puiseux Algebras*, `arXiv:2612.21246v1` (2026), Section 3, Theorem 3.8 (pp. 10–11) and Corollaries 3.9–3.10 (p. 11).

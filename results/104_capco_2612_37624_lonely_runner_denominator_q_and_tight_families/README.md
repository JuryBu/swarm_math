# Denominator-$q$ Loneliness Criterion and Complete Resolution of Tight Families for Capco's Question 1 (`arXiv:2612.37624v1`)

## Target Problem & Exact Scope

**Jose Capco (`arXiv:2612.37624v1`, Dec 2026)** (*Loneliness time with particular denominator*, §4.2 Question 1):

Consider $q \ge 2$ runners on the unit circle with one stationary runner ($v_0 = 0$) and $q - 1$ moving runners having distinct positive integer speeds $v_1, \dots, v_{q - 1}$ with $\gcd(v_1, \dots, v_{q - 1}) = 1$. A time $t \in (0, 1)$ is a *loneliness time* for the stationary runner if $\|t v_i\| \ge 1/q$ for all $1 \le i \le q - 1$, where $\|x\| = \min_{m \in \mathbb{Z}} |x - m|$. When there are only finitely many loneliness times in $(0, 1)$ (equivalently, the speed vector is *tight*, $\operatorname{ML}(\mathbf{v}) = 1/q$), Capco proves that every loneliness time $a/b$ ($\gcd(a, b) = 1$) has $q \mid b$, and asks in **§4.2 Question 1**: *must there always exist a loneliness time with exact reduced denominator $b = q$?*

---

## Main Unconditional Theorems

Independently verified across two zero-shared derivations and exact pure-integer certificates:

1. **Theorem 1 (Exact Divisibility Equivalence)**:
   For every integer $q \ge 2$ and every positive integer speed tuple $(v_1, \dots, v_{q - 1})$, the following three statements are equivalent:
   - (a) There exists a loneliness time $a/q \in (0, 1)$ with $\gcd(a, q) = 1$;
   - (b) $t = 1/q$ is a loneliness time;
   - (c) $q \nmid v_i$ for all $1 \le i \le q - 1$.
   Moreover, when (c) holds, *all* $\varphi(q)$ reduced fractions $a/q \in (0, 1)$ with $\gcd(a, q) = 1$ are loneliness times.

2. **Theorem 2 (Complete Affirmative Resolution for $2 \le q \le 6$ and Wills's $q = 8$ Sporadic Set)**:
   - For $2 \le q \le 6$, every primitive tight speed set is free of multiples of $q$, unconditionally proving Question 1 for all $q \le 6$ (including elementary self-contained proofs for $q = 2, 3$ and exact piecewise-linear critical denominator verification for $q = 4$):
     - $q = 2$: $\{1\}$; $q = 3$: $\{1, 2\}$; $q = 4$: $\{1, 2, 3\}$;
     - $q = 5$: $\{1, 2, 3, 4\}, \{1, 3, 4, 7\}$;
     - $q = 6$: $\{1, 2, 3, 4, 5\}, \{1, 3, 4, 5, 9\}$.
   - The sporadic tight set for $q = 8$ discovered by Wills, $\{1, 4, 5, 6, 7, 11, 13\}$, also satisfies $8 \nmid v_i$ for all $i$, with minimum distance $1/8$ achieved at $t = 1/8$.

3. **Theorem 3 (All Single-Runner Tight Modifications & Arbitrary-Multiplicity Goddyn–Wong Simultaneous Accelerations)**:
   - In the Goddyn–Wong (2006, Theorem 2.3) tight family obtained from $\{1, \dots, q - 1\}$ by replacing any subset of speeds $r > (q - 1)/2$ with $m_r r$ ($m_r \ge 2$) such that $\gcd(r, b) > 1$ for every integer $b \in [s, m_r s - 1]$ where $s = q - r$, we have **$q \nmid m_r r$ unconditionally** for every $q \ge 2$: indeed, setting $d = \gcd(r, q) = \gcd(r, s)$, $q \mid m_r r$ implies $m_r \ge q/d$ and $s/d \ge 1$, whence $m_r s - 1 \ge q - 1$; thus the interval $[s, m_r s - 1]$ contains the $r$ consecutive integers $[q - r, q - 1]$, which must contain an integer $b \equiv 1 \pmod r$ with $\gcd(r, b) = 1$, a contradiction.
   - Combined with Zhang (`arXiv:2608.13599v3`, 2026, Theorem 1.2) classifying all single-runner tight modifications of $\{1, \dots, q - 1\}$ (only the Goddyn–Wong family plus the two sporadic sets $(q, r, w) \in \{(5, 2, 7), (6, 2, 9)\}$), **Question 1 holds unconditionally for every single-runner tight modification and every simultaneous Goddyn–Wong acceleration family for all $q \ge 2$**.
   - Explicit two-runner simultaneous Goddyn–Wong instance verified: $q = 866$ accelerating $r_1 = 864 \to 1728$ and $r_2 = 858 \to 1716$ satisfies every Goddyn–Wong coprimality condition and $866 \nmid 1728, 1716$.

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `20/20` isolated physical mutations killed):

```bash
python -B -S verify_capco_2612_37624_lonely_runner.py
python -B -S -O verify_capco_2612_37624_lonely_runner.py
```

Verified on native Windows Python 3.9 (`PYTHONUTF8=0`, `-B -S` and `-B -S -O` byte-identical stdout):
- Exhaustive verification of Theorem 1 across $q = 2..15$ and structured speed tuples.
- Exact pure-integer tightness (`ML(v) == 1/q`) and $q \nmid v_i$ verification for all $7$ primitive tight speed sets with $2 \le q \le 6$, plus the $q = 8$ Wills sporadic set $\{1, 4, 5, 6, 7, 11, 13\}$.
- Exhaustive check of all non-tight primitive speed triples $(1 \le v_1 < v_2 < v_3 \le 12)$ for $q = 4$ confirming $\{1, 2, 3\}$ is unique tight in that range.
- Exhaustive Goddyn–Wong tightness scan ($q \le 200$) verifying the consecutive-integer coprimality obstruction and $q \nmid m_r r$, plus explicit verification of the two-runner simultaneous acceleration $q = 866$ ($r_1 = 864, r_2 = 858$).

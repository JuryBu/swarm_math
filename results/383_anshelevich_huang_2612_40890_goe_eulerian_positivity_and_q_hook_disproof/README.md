# GOE-Eulerian Positive Integrality and Doubled-Diagram $q$-Hook Disproof (`arXiv:2612.40890v1`)

## Target Problems & Exact Scope

**Source**: Michael Anshelevich and Yi-Chieh Huang, *Gaussian Ensembles, Jack Extreme Characters, and Jack Positivity*, [`arXiv:2612.40890v1`](https://arxiv.org/abs/2612.40890v1) (December 2026), §§3.1–3.3 and §7.

1. **Open Problem 1 (Integrality part — completely proved; unweighted model — open)**: Prove that the GOE-Eulerian numbers $a_{n,j}$ ($n \ge 1, 0 \le j < n$) are positive integers, and give a natural unweighted combinatorial interpretation.
2. **Open Problem 2 (Both specializations — completely disproved)**: Prove that the doubled-diagram $q$-hook quotients $D_q(\lambda, |\lambda|)$ and $D_q(\lambda, |\lambda|+1)$ belong to $\mathbb{N}[q]$ and are palindromic, together with the companion integrality conjecture for the refined shape coefficients $R_{\lambda,j}$ following Corollary 3.1.3.

**Honest Scope Boundaries**:
- We prove strict positive integrality in **all degrees $n \ge 1$** for both $a_{n,j}$ and the aggregate descent-class masses $b_{n,j} = \frac{2(2n+1)}{2n+1-j} a_{n,j}$ appearing in the rescaled predecessor branching recurrence of [AH, Prop. 3 & Cor. 3.1.1]. We do **not** supply a new natural unweighted combinatorial model for $a_{n,j}$, nor an all-degree real-rootedness theorem (Sturm verification covers $n = 2, \dots, 14$).
- We disprove **both** proposed universal specializations of Open Problem 2 ($k=n$ and $k=n+1$) and the integrality conjecture for $R_{\lambda,j}$ following [AH, Cor. 3.1.3], while leaving the two rational identities of Corollary 3.1.3 and reciprocal symmetry as rational functions unaffected. Problems 3–5 of [AH, §7] are not addressed here.

## Main Results (`proof.md`)

1. **All-Degree Strict Positive Integrality (Theorem 1)**:
   - Establishes two exact partial-fraction dual expansions of the same rational functional $L_j(x^{n-1})$ on the polynomial basis $B_{n,s}(x)$: the positive-pole expansion $\sum_{r=1}^{j+1} U_r$ has denominators restricted to powers of $2$ (every odd prime $p$ loses at most one carry unit at each power level $q=p^e$, repaired simultaneously by $h=2n-j+1$ and $2(2n+1)$), while the negative-pole expansion $\sum_{m=1}^{n-j} V_m$ has odd denominators via exact binary digit-sum accounting $v_2(t!) = t - s_2(t)$.
   - Consequently both $a_{n,j}$ and $b_{n,j}$ lie in $\mathbb{Z}_{>0}$ for all $n \ge 1, 0 \le j < n$ (with $a_{1,0}=1, b_{1,0}=2$), and the two summands in $a_{n,j} = (j+1)b_{n-1,j} + (n-j)b_{n-1,j-1}$ are individually positive integers.
2. **All-Prime Local Obstruction & Disproof of Open Problem 2 (Theorem 2)**:
   - For every prime $p \ge 5$, $m = (p+1)/2$, two-row shape $\lambda = (2m, m)$ of size $n = 3m$, and $k = pL + r \ge n$ ($0 \le r < p$), the cyclotomic polynomial $\Phi_p$ has exact exponent $-1$ in the factorwise $q$-quotient $D_q(\lambda, k)$ of [AH, Def. 21] if and only if $m < r < p$ (and $0$ otherwise), with scalar valuation $v_p(D(\lambda,k)) = -1 + v_p(L+1)$ on bad residues.
   - In particular, $v_p(D(\lambda,n)) = -1$ for all $p \ge 5$ and $v_p(D(\lambda,n+1)) = -1$ for all $p \ge 7$: nonintegral scalars rule out *every* integer polynomial specializing to $D(\lambda,k)$ at $q=1$ regardless of $q$-analogue convention, while $L \equiv -1 \pmod p$ separates cyclotomic poles from scalar valuations and $p=19, k\in\{30,31\}$ exhibits composite reduced denominator $323 = 17 \cdot 19$.
   - Exhaustive exact census across all $271$ nonempty partitions for $1 \le n \le 12$ proves that the earliest failures occur at $n=9$ for $k=n$ (all $6$ failing shapes over denominator $5$, e.g. $D((6,3),9)=2658936/5$ with refined witnesses $R_{(6,3),2}=1476552/5$ and $R_{(6,3),3}=753984/5$) and at $n=12$ for $k=n+1$ (all $6$ failing shapes over denominator $7$).

## Independent Verification

Run the standalone pure-Python 3.9+ exact-arithmetic verifier (zero floating-point operations, zero external dependencies):

```bash
python3 -B -S verify_goe_eulerian_2612_40890.py
python3 -B -S -O verify_goe_eulerian_2612_40890.py
python3 -B -S verify_goe_eulerian_2612_40890.py --mutate
python3 -B -S -O verify_goe_eulerian_2612_40890.py --mutate
```

All four invocations pass with byte-identical outputs across `-B -S` and `-B -S -O`, killing 20/20 physical source-file mathematical mutations and independently verifying basis interpolation, dual localizations, Sturm real-root counts for $n=2,\dots,14$, the complete $271$-partition exact polynomial census for $k \in \{n, n+1\}$, refined shape marginals, and the all-prime family including the multi-prime $323 = 17 \cdot 19$ witness.

## Files

- [`proof.md`](proof.md): Complete self-contained mathematical proof of Theorems 1 and 2 and exact finite certificates.
- [`verify_goe_eulerian_2612_40890.py`](verify_goe_eulerian_2612_40890.py): Standalone exact-arithmetic verification and 20-mutant physical mutation harness.

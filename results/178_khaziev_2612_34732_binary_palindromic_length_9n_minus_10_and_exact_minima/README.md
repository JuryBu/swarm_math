# Explicit `9n - 10` Binary Extremal Family and Exact Small Minima for Prefix vs. Factor Palindromic Length (`arXiv:2612.34732v1`)

## Target Problem & Exact Scope

For a binary word $w$, let $\mathrm{PL}(w)$ be its palindromic length, $P(w) = \max_{u \preceq_{\mathrm{pref}} w} \mathrm{PL}(u)$, and $F(w) = \max_{v \preceq_{\mathrm{fac}} w} \mathrm{PL}(v)$. **Khaziev** (`arXiv:2612.34732v1`) proved $F(w) \le 2P(w) - 1$, constructed binary witnesses of length $1$ ($n=1$), $7$ ($n=2$), and an all-$n$ family of length $9n - 7$ achieving $(P(w), F(w)) = (n, 2n - 1)$, and asked for the minimum length $L_2(n)$ of such binary extremal words.

We improve the all-$n$ upper bound by $3$, tighten $n = 4, 5$, and exhaustively certify the exact minima for $n = 1, 2, 3$:

1. **All-$n$ Explicit Family of Length $9n - 10$ ($n \ge 5$)**: Set $T = (010110)^\omega$, $U = T[0 : 3n - 8]$, and central 9-letter palindrome $M = 011010110$. Define
   $$W_n = U^R M T[0 : 6n - 11] = U^R M U B, \qquad |W_n| = 9n - 10.$$
   For the four phase shifts $s \in \{010110, 001101, 100101, 101100\}$, $s^\omega$ contains no palindrome of length $5$ or $6$, so $\mathrm{PL}(s^\omega[0 : j + 6]) = \mathrm{PL}(s^\omega[0 : j]) + 2$ for all $j \ge 24$. Combined with direct DP checks for $5 \le n \le 12$ and handling the unique length-6 prefix of $M$ by borrowing the trailing `0` of $U^R$ (`00|11|010`), every $W_n$ ($n \ge 5$) satisfies $(P(W_n), F(W_n)) = (n, 2n - 1)$.
2. **Shorter Witnesses for $n = 4, 5$**: Length $25$ for $n = 4$ (`1001101001011001011001011`) and length $33$ for $n = 5$ (`101001101001011001011001011001011`).
3. **Exact Minima $L_2(1) = 1$, $L_2(2) = 7$, $L_2(3) = 14$**: Exhaustive depth-first suffix-DP search up to length $14$ (fixing the first bit to `0` by complement symmetry and pruning only when $P > 3$) proves $L_2(1) = 1$, $L_2(2) = 7$, and $L_2(3) = 14$ (witness `01101011001011`; note that $n = 1, 2$ witnesses were already given in the original paper).

## Verification

Run `python -B -S verify_khaziev_2612_34732_palindromic_length.py` and `python -B -S -O verify_khaziev_2612_34732_palindromic_length.py` (standard library only, zero floating-point arithmetic, 8 physical source-level mutations verified and rejected).

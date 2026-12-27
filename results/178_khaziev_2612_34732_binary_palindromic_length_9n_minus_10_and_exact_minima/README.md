# Explicit `9n - 10` Binary Extremal Family and Exact Small Minima for Prefix vs. Factor Palindromic Length (`arXiv:2612.34732v1`)

## Target Problem & Exact Scope

For a binary word $w$, let $\mathrm{PL}(w)$ be its palindromic length, $P(w) = \max_{u \preceq_{\mathrm{pref}} w} \mathrm{PL}(u)$, and $F(w) = \max_{v \preceq_{\mathrm{fac}} w} \mathrm{PL}(v)$. **Georgii Khaziev** (*A Sharp Bound on the Palindromic Length of Factors and Binary Extremal Words*, `arXiv:2612.34732v1`, submitted 21 Dec 2026; Theorem 1, pp. 2--3; Theorem 3, pp. 3--5; Section 5, *Discussion*, p. 6) proved $F(w) \le 2P(w) - 1$, constructed binary witnesses of length $1$ ($n=1$), $7$ ($n=2$), and an all-$n \ge 5$ family of length $9n - 7$ achieving $(P(w), F(w)) = (n, 2n - 1)$, and posed the extremal problem of determining the minimum length (denoted $L_2(n)$ here) of such binary witnesses.

We improve the all-$n$ upper bound by $3$, tighten $n = 4, 5$, and exhaustively certify the exact minima for $n = 1, 2, 3$:

1. **All-$n$ Explicit Family of Length $9n - 10$ ($n \ge 5$)**: Set $T = (010110)^\omega$, $U = T[0 : 3n - 8]$, and central 9-letter palindrome $M = 011010110$. Define
   $$W_n = U^R M T[0 : 6n - 11] = U^R M U B, \qquad |W_n| = 9n - 10.$$
   For the four phase shifts $s \in \{010110, 001101, 100101, 101100\}$, $s^\omega$ contains no palindrome of length $5$ or $6$, so $\mathrm{PL}(s^\omega[0 : j + 6]) = \mathrm{PL}(s^\omega[0 : j]) + 2$ for all $j \ge 24$. Combined with direct DP checks for $5 \le n \le 12$ and handling the unique length-6 prefix of $M$ by borrowing the trailing `0` of $U^R$ (`00|11|010`), every $W_n$ ($n \ge 5$) satisfies $(P(W_n), F(W_n)) = (n, 2n - 1)$.
2. **Shorter Witnesses for $n = 4, 5$**: Length $25$ for $n = 4$ (`1001101001011001011001011`) and length $33$ for $n = 5$ (`101001101001011001011001011001011`).
3. **Exact Minima $L_2(1) = 1$, $L_2(2) = 7$, $L_2(3) = 14$**: Exhaustive depth-first suffix-DP search up to length $14$ (fixing the first bit to `0` by complement symmetry and pruning only when $P > 3$) proves $L_2(1) = 1$, $L_2(2) = 7$, and $L_2(3) = 14$ (witness `01101011001011`; note that $n = 1, 2$ witnesses were already given in the original paper).

## Verification

Run `python -B -S verify_khaziev_2612_34732_palindromic_length.py` and `python -B -S -O verify_khaziev_2612_34732_palindromic_length.py` (standard library only, zero floating-point arithmetic, 8 physical source-level mutations verified and rejected).

## Priority, Prior-Art & Internal Cross-Reference Note

- **Primary source verification**: Verified against **Georgii Khaziev**, `arXiv:2612.34732v1` (`2026-12-21T13:08:53Z`; `Khaziev_PalLen2026.tex`, Section 5, `L392--394`, p. 6; line `L410--412` discloses that the proof of Theorem 1 was obtained with the help of Google Gemini 4 Neon).
- **External partial overlap (`LyLyTM/palfactor-lab`)**: Prior to commit `11016dff767f994f28d1526af30ccd70d1456f1d` (`2026-12-25T02:43:35Z`), `LyLyTM/palfactor-lab` (commit `fdaa6359`, `2026-12-22T20:48:39Z`, `-194,096 s`) independently exhausted binary words of length $\le 20$ to certify $L_2(2) = 7$, $L_2(3) = 14$ (`01101011001011` and complement), and $L_2(4) > 20$, and benchmarked a periodic concatenation of length $9n - 10$ for odd $5 \le n \le 23$ ($9n - 9$ for even $n$, without an all-$n$ proof; simulated annealing gave length $30$ at $n = 4$). Separately, `google-deepmind/formal-papers-2026` PR `#75` (`2026-12-23T02:09:04Z`) formalizes Khaziev's original $9n - 7$ Theorem 3 in Lean 4.
- **Repository sibling cross-reference & unique net contribution**: Earlier commits in this repository--[Dir 130](../130_khaziev_2612_34732_binary_palindrome_l3_14_and_9n_minus_11/README.md) (`2026-12-24T23:38:03Z`) and [Dir 153](../153_khaziev_2612_34732_exact_binary_l4_24_and_u9_endpoint_wall/README.md) (`2026-12-25T01:09:21Z`)--establish the stronger all-$n \ge 4$ upper bound $L_2(n) \le 9n - 11$ and the exact optimum $L_2(4) = 24$. Within this directory, the explicit **33-bit witness for $n = 5$** (`101001101001011001011001011001011`, proving **$L_2(5) \le 33 < 9 \cdot 5 - 11 = 34$**) and the unreplaced periodic $M = 011010110$ proof of $9n - 10$ for all $n \ge 5$ (including even $n$) remain distinct contributions.

## References

1. Georgii Khaziev, *A Sharp Bound on the Palindromic Length of Factors and Binary Extremal Words*, `arXiv:2612.34732v1` [math.CO] (2026), Theorems 1 and 3, Section 5 (p. 6). https://arxiv.org/abs/2612.34732v1
2. A. E. Frid, S. Puzynina, and L. Q. Zamboni, *On palindromic factorization of words*, Advances in Applied Mathematics **50** (2013), no. 5, 737--748, DOI: `10.1016/j.aam.2013.01.002`.
3. Aleksi Saarela, *Palindromic Length in Free Monoids and Free Groups*, in *Combinatorics on Words (WORDS 2017)*, Lecture Notes in Computer Science **10432**, Springer, Cham, 2017, pp. 203--213, DOI: `10.1007/978-3-319-66396-8_19`.
4. Josef Rukavicka, *Palindromic length of infinite aperiodic words*, European Journal of Combinatorics **131** (2026), 104237, DOI: `10.1016/j.ejc.2025.104237`.

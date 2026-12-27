# Exact Binary Minimal Lengths $L_2 = 7$, $L_3 = 14$ and Unconditional All-$n \ge 5$ Upper Bound $9n - 11$ for Maximal Factor-to-Prefix Palindrome-Length Ratio (`arXiv:2612.34732v1`)

## Target Problem & Exact Scope

**Georgii Khaziev (`arXiv:2612.34732v1`, Dec 2026)** (*A Sharp Bound on the Palindromic Length of Factors and Binary Extremal Words*, Theorems 1 and 3, pp. 2-3; Tables 1-2, pp. 4-5; Section 5, p. 6; ancillary Lean 4 file `anc/SharpFactorPalindromicLength.lean`) studies the palindromic length $\mathrm{PL}(w)$ (minimum number of non-empty palindromic factors partitioning $w$), the prefix maximum $P(w) = \max_{u \preceq_{\mathrm{pref}} w} \mathrm{PL}(u)$, and the factor maximum $F(w) = \max_{u \preceq_{\mathrm{fac}} w} \mathrm{PL}(u)$. Every non-empty word satisfies $F(w) \le 2 P(w) - 1$; equality $(P(w), F(w)) = (n, 2n - 1)$ is extremal. In `arXiv:2612.34732v1` (pp. 4-5), Khaziev gives binary witnesses of lengths $1, 7, 17, 29$ for $n = 1, 2, 3, 4$ and proves an all-$n \ge 5$ upper bound of **$9n - 7$** via the unoverlapped template $W = A A^R B$ on $T = (010110)^\infty$ with $c = 3n - 2$, $e = 6n - 5$, $A = T[0:c]^R$, $B = T[c:e]$, posing the determination of minimal binary witness lengths $L_n$ in Section 5 (p. 6). (Overlapping the length-$3$ prefix palindrome `010` of $T$ would reduce $9n - 7$ only to $9n - 10$, since no phase of $T$ has a prefix palindrome of length $\ge 4$, and no palindromic factor of length $5$ or $6$ occurs anywhere in $T$.)

We establish the following unconditional results and exact binary enumerations (noting prior independent computational work for $n = 2, 3$):
1. **Exhaustive Binary Census for $\ell \le 14$ ($L_2 = 7$, $L_3 = 14$) and Improved $n = 4$ Upper Bound $L_4 \le 25$**:
   - Exhausting all $32,766$ ordered binary words of length $1 \le \ell \le 14$ (without reversal-symmetry collapsing, since $P(w)$ is not reversal-invariant) yields exact hit counts for $(P, F) = (2, 3)$: `0` for $\ell \le 6$ and `(8, 22, 32, 56, 90, 112, 150, 204)` for $\ell = 7..14$ (matching Khaziev's length-$7$ witness `0010011`), confirming **$L_2 = 7$**.
   - For $(P, F) = (3, 5)$, there are `0` binary words of length $\le 13$ and exactly **`2`** words of length $14$: `01101011001011` and its bitwise complement `10010100110100`, confirming **$L_3 = 14$**. (*Prior-work attribution*: the minimal lengths $L_2 = 7$ with $8$ witnesses and $L_3 = 14$ with the unique complementary pair `01101011001011` / `10010100110100` were independently found earlier via length-$\le 20$ exhaustive search in `LyLyTM/palfactor-lab`, 22 Dec 2026.)
   - For $n = 4$, the explicit word `1001101001011001011001011` of length **$25$** achieves $(P, F) = (4, 7)$, proving **$L_4 \le 25$** (strictly improving `29` in `arXiv:2612.34732v1` and `30` in `LyLyTM/palfactor-lab`; exact optimality of $L_4$ is left open here).
2. **Unconditional All-$n \ge 5$ Upper Bound $9n - 11$ (a $4$-Bit Improvement Over `9n - 7`) via $9$-Bit Prefix Replacement & Finite Induction Certificate**:
   - **Overlap Lemma**: If $A = X S$ with non-empty palindrome $S = S^R$, $P(A) \le n$, $P^-(X) \le n - 1$, $P(B) \le n - 1$, and $\mathrm{PL}(A^R B) \ge 2n - 1$, then $W = X S X^R B$ satisfies $(P(W), F(W)) = (n, 2n - 1)$ and saves $|S|$ letters over $A A^R B$.
   - **Prefix Replacement & Length-$4$ Core `0110`**: Replace the first $9$ bits of $T = (010110)^\infty$ to form $U = \mathtt{011000101} \cdot T[9:] = \mathtt{011000101(110010)}^\infty$, with $A = U[0:c]^R$, $B = U[c:e]$, $S = \mathtt{0110}$, and $X = A[:-4]$, giving $|W| = c + e - 4 = \mathbf{9n - 11}$ for every $n \ge 5$.
   - **Finite Induction Certificate (Zero Extrapolation)**: Any palindrome in $U$ starting at $h < 9$ and crossing index $9$ strips $9 - h$ letters from both wings into the periodic tail, where every palindrome has length $\le 4$, forcing its right endpoint $j \le 22 - h$. Thus for all $j \ge 23$, every palindromic suffix lies strictly inside the periodic tail with length $\le 4$ and period-$6$ allowed lengths. Setting $D_i(j) = \mathrm{PL}(U[i:j])$, exact evaluation on $j = 24..27$ and $j = 30..33$ for $i = 0..8$ certifies $D_i(j + 6) = D_i(j) + 2$ for all $j \ge 24$. Together with direct base checks for $n = 5..12$ (entering the inductive regime at $n = 9, 10$ with $c = 25, 28$ and step $n \mapsto n + 2$ advancing $(c, e)$ by $(+6, +12)$), we prove $P(A) \le n$, $P^-(X) \le n - 1$, $P(B) \le n - 1$, and $\mathrm{PL}(U[0:e]) = 2n - 1$ for **every $n \ge 5$**.

We explicitly do **not** claim optimality of $9n - 11$ for $n \ge 5$ or exactness of $L_4 = 25$.

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `12/12` isolated physical subprocess arithmetic mutations killed in both modes):

```bash
python -B -S verify_khaziev_2612_34732_pal_9n_minus_11.py
python -B -S -O verify_khaziev_2612_34732_pal_9n_minus_11.py
```

## References

1. Georgii Khaziev, *A Sharp Bound on the Palindromic Length of Factors and Binary Extremal Words*, arXiv:2612.34732v1 [math.CO], 21 Dec 2026, https://arxiv.org/abs/2612.34732v1 (DOI: https://doi.org/10.48550/arXiv.2612.34732), including ancillary Lean 4 formalization `anc/SharpFactorPalindromicLength.lean`.
2. LyLyTM, *palfactor-lab: Exhaustive and heuristic search for binary extremal words maximizing factor-to-prefix palindromic length*, GitHub repository, commit `fdaa6359ff4949b1f7cb0354fe2b9c563e0d0dea` (22 Dec 2026), https://github.com/LyLyTM/palfactor-lab.
3. Anna E. Frid, Svetlana Puzynina, and Luca Q. Zamboni, *On palindromic factorization of words*, Advances in Applied Mathematics 50(5) (2013), 737-748, https://doi.org/10.1016/j.aam.2013.01.002.
4. Aleksi Saarela, *Palindromic length in free monoids and free groups*, in Combinatorics on Words (WORDS 2017), Lecture Notes in Computer Science, vol. 10432, Springer (2017), 203-213, https://doi.org/10.1007/978-3-319-66396-8_19.
5. Josef Rukavicka, *Palindromic length of infinite aperiodic words*, European Journal of Combinatorics 131 (2026), 104237, https://doi.org/10.1016/j.ejc.2025.104237.

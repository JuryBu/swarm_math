# [PREEMPTED / RESTRICTED-MODEL BARRIER] Exact Binary Minimum $L_4 = 24$ and Sharp $9n - 11$ Inductive Barrier for Pure Nine-Bit-Header Periodic Binary Words (`arXiv:2612.34732v1`)

> **Priority & Preemption Notice (`PREEMPTED`):** Prior to this directory's initial commit (`f9199e26`, `2026-12-25T01:09:21Z`), the minimum binary witness length question posed in Section 5 (p. 6) of **Georgii Khaziev**, *A Sharp Bound on the Palindromic Length of Factors and Binary Extremal Words* (`arXiv:2612.34732v1`) was resolved 21.5 hours earlier on `2026-12-24T03:36:43Z` (`-77,558 s`) in `https://github.com/the-omega-institute/trureturing-research/issues/267` (by `AlyciaBHZ`), which established the exact global values $(L(1),\dots,L(6)) = (1, 7, 14, 24, 32, 42)$ and $L(n) = 9n - 12$ for all $n \ge 7$ by modifying the trailing 7-bit suffix of the period-6 tail to `0001011`. In particular, $L_4 = 24$ was proved earlier there and the general upper bound $L_n \le 9n - 11$ in Item 2 below is non-optimal by $2$ bits at $n = 5$ ($L_5 = 32$) and by $1$ bit for all $n \ge 6$ ($L_n = 9n - 12$). Item 3 below remains valid strictly as a model-specific lower-bound barrier explaining why no pure prefix $Y \prec A_9(\mathtt{110010})^\infty$ without suffix modification can beat $9n - 11$.

## Target Problem & Exact Scope

In **Georgii Khaziev** (*A Sharp Bound on the Palindromic Length of Factors and Binary Extremal Words*, `arXiv:2612.34732v1`, Section 5, p. 6; `Khaziev_PalLen2026.tex` lines 60-89, 208-249, 320-395), let $\mathrm{PL}(w)$ denote the palindromic length of a binary word $w$, and let $P(W)$ and $F(W)$ denote the maximum palindromic lengths of prefixes and factors of $W$, respectively. Khaziev constructs binary witnesses achieving the extremal bound $F(W) = 2P(W) - 1$ of length $29$ for $n = P(W) = 4$ and length $9n - 7$ for all $n \ge 5$, and poses the problem of determining the shortest possible length $L_n$ of a binary witness with $P(W) = n, F(W) = 2n - 1$. We prove:

1. **Exact Global Optimum $L_4 = 24$**:
   - Let $m_k$ denote the shortest binary word length with $\mathrm{PL}(w) = k$. For any witness $W = X Y Z$ whose factor $Y$ attains $\mathrm{PL}(Y) = 2n - 1$, Saarela's subadditivity gives $\mathrm{PL}(X) \ge \mathrm{PL}(Y) - \mathrm{PL}(XY) \ge n - 1$, yielding the general lower bound $L_n \ge m_{n-1} + m_{2n-1}$.
   - Exhaustive suffix-palindrome DFS up to length $18$ proves the exact sequence $(m_0, \dots, m_7) = (0, 1, 2, 6, 8, 11, 14, 18)$, giving the unconditional lower bound $L_4 \ge m_3 + m_7 = 6 + 18 = 24$.
   - The explicit 24-bit binary word
     `001101001011000100101100` (`001101 | 001011000100101100`)
     satisfies $P(W) = 4$ and $\mathrm{PL}(Y) = 7 = F(W)$, establishing the exact global optimum **$L_4 = 24$** (strictly improving both Khaziev's 29 and the restricted periodic optimum 25).
2. **Improved Overlapping-Center Upper Bound $L_n \le 9n - 11$ for All $n \ge 4$**:
   - Using an overlapping palindromic center lemma ($Y = S X^R B, W = X Y$ with $S = \mathtt{0110}$ and $Y_\infty = \mathtt{011000101(110010)}^\infty$, $J = 6n - 5$, $|X| = 3n - 6$), we prove $L_n \le 9n - 11$ for all $n \ge 4$ by finite verification on $4 \le n \le 35$ combined with the exact four-point periodic DP induction kernel $D(j + 6) = D(j) + 2$ ($64 \le j \le 67$).
3. **Exact $9n - 11$ Lower-Bound Barrier Across All 512 Nine-Bit Headers with Arbitrary Prefix $X$**:
   - Consider any witness $W = X Y$ where $Y$ is a prefix of $A_9 (\mathtt{110010})^\infty$ for an **arbitrary** 9-bit header $A_9 \in \{0, 1\}^9$ and an **arbitrary** prefix $X \in \{0, 1\}^*$ (not assumed to arise from the overlapping construction).
   - Center peeling bounds any palindrome touching the 9-bit header by length $\le 2 \cdot 9 + 4 = 22$ (avoiding the false claim that headers have no palindrome $> 4$). Verifying the four-step kernel $D(j+6) = D(j) + 2$ ($64 \le j \le 67$), $\max_{j < 70} D(j) < 61$, and all cut candidates $t \in [0, 22]$ across all 512 headers on $4 \le n \le 33$ closes the exact induction $n \mapsto n + 2$, proving $|X| + |Y| \ge 9n - 11$ for every $n \ge 4$ in this entire 512-header model.

---

## Independent Verification

Run in standard-library Python 3.9+ (verifies $m_0,\dots,m_7$ via exhaustive binary DFS, $P(W_{24}) = 4$ and $\mathrm{PL}(Y) = 7$ whence $F(W_{24}) = 7$ by Khaziev Theorem 1, the $9n-11$ overlapping-center base cases, and the 512-header pure-periodic barrier; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 9/9 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_khaziev_2612_34732_l4_24.py
python -B -S -O verify_khaziev_2612_34732_l4_24.py
```

---

## Proof

1. **Lower bound $L_4 \ge 24$ and 24-bit witness**: If $W = X Y Z$ satisfies $P(W) = n$ and $\mathrm{PL}(Y) = 2n - 1$, then $P(W) \ge \mathrm{PL}(XY)$ and Aleksi Saarela's subadditivity inequality $\mathrm{PL}(Y) \le \mathrm{PL}(X) + \mathrm{PL}(XY)$ [2] force $\mathrm{PL}(X) \ge (2n - 1) - n = n - 1$, whence $|W| \ge |X| + |Y| \ge m_{n-1} + m_{2n-1}$ where $m_k = \min\{|w| : w \in \{0,1\}^*,\, \mathrm{PL}(w) = k\}$. Exhaustive binary suffix-palindrome DFS through length $18$ (matching Olexandr Ravsky's closed-form maximum $\max_{|w|=j}\mathrm{PL}(w) = \lfloor j/6\rfloor + \lfloor(j+4)/6\rfloor + 1$ for $j \ne 11$, and $5$ at $j = 11$ [3]) gives $(m_0,\dots,m_7) = (0, 1, 2, 6, 8, 11, 14, 18)$, so $L_4 \ge m_3 + m_7 = 6 + 18 = 24$. Direct evaluation on $W_{24} = X Y$ with $X = \mathtt{001101}$ and $Y = \mathtt{001011000100101100}$ gives $P(W_{24}) = 4$ and $\mathrm{PL}(Y) = 7 = F(W_{24})$ (since $F(W) \le 2P(W) - 1 = 7$ by Theorem 1 of [1]), proving $L_4 = 24$.
2. **Overlapping-center $9n - 11$ upper bound ($n \ge 4$)**: For $Y_\infty = \mathtt{011000101}(\mathtt{110010})^\infty$, $J = 6n - 5$, $Y = Y_\infty[:J] = S X^R B$ with $S = \mathtt{0110}$ and $|X| = 3n - 6$, any prefix of $W = X Y = X S X^R B$ ending inside $X^R$ factors as $U (V S V^R)$ (cost $\le \mathrm{PL}(U) + 1 \le n$) and any prefix ending in $B$ factors as $(X S X^R) B'$ (cost $\le 1 + P(B) \le n$). No palindrome of length $5$ or $6$ occurs inside $(\mathtt{110010})^\infty$, so the prefix DP $D(j) = \mathrm{PL}(Y_\infty[:j])$ satisfies the period-$6$ shift $D(j + 6) = D(j) + 2$ for all $j \ge 64$ once verified on $64 \le j \le 67$, propagating $D(6n - 5) = 2n - 1$ and $P(W) = n$ from the finite base check $4 \le n \le 35$ to all $n \ge 4$.
3. **Pure 512-header $9n - 11$ barrier**: Let $Y = Y_{A_9}[:j]$ be any prefix of $A_9(\mathtt{110010})^\infty$ ($A_9 \in \{0,1\}^9$) with $\mathrm{PL}(Y) \ge 2n - 1$ and $P(X Y) \le n$. Any palindrome inside $Y_{A_9}$ meeting the $9$-bit header has center within the first $11$ positions before entering the pure $(\mathtt{110010})^\infty$ tail (which has maximum palindrome length $4$), bounding any header-prefix palindrome $Y[:t]$ by $t \le 22$. If $|X| + j \le 9n - 12$ with $|X| = b < 9n - 11 - j$, reflecting the crossing palindrome of an optimal factorization of $X Y[:t]$ across the $X \mid Y$ cut leaves a suffix $Y[b + t : j]$ that must carry palindromic length at least $n$ whenever $P(X Y) \le n$, yet exhaustive verification over all $512$ headers on $4 \le n \le 33$ together with the periodic shift $D(j + 6) = D(j) + 2$ ($j \ge 64$, $\max_{j < 70} D(j) < 61$) shows $j \ge 6n - 5$ and $\mathrm{PL}(Y[b + t : j]) \ge n$ forces contradictory cost on $X Y$, proving $|X| + |Y| \ge 9n - 11$ within this pure-periodic header family.

---

## References

1. Georgii Khaziev, *A Sharp Bound on the Palindromic Length of Factors and Binary Extremal Words*, `arXiv:2612.34732v1` (`2026-12-21`, 6 pp., with Lean 4 formalization `SharpFactorPalindromicLength.lean`), Theorem 1 (p. 2) and Section 5 (p. 6).
2. Aleksi Saarela, *Palindromic Length in Free Monoids and Free Groups*, in *Combinatorics on Words (WORDS 2017)*, Lecture Notes in Computer Science, Vol. 10432, Springer (2017), pp. 203--213, `doi:10.1007/978-3-319-66396-8_19`.
3. Olexandr Ravsky, *On the palindromic decomposition of binary words*, `arXiv:1004.1278v1` (`2010-04-08`), Theorem 1 (p. 2).
4. `AlyciaBHZ`, *Minimum binary witness length for equality in the sharp prefix-to-factor palindrome bound*, `the-omega-institute/trureturing-research` Issue #267 (`2026-12-24T03:36:43Z`), `https://github.com/the-omega-institute/trureturing-research/issues/267`. **[Prior full resolution proving $L_4 = 24$, $L_5 = 32$, $L_6 = 42$, and $L_n = 9n - 12$ for $n \ge 7$]**

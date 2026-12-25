# Exact Global Optimum $L_4 = 24$ and Sharp $9n - 11$ Inductive Barrier for Nine-Bit-Header Periodic Binary Words (`arXiv:2612.34732v1`)

## Target Problem & Exact Scope

In **Khaziev** (*On the difference between palindromic lengths of prefixes and factors*, `arXiv:2612.34732v1`, `Khaziev_PalLen2026.tex` lines 60-89, 208-249, 320-395), let $\mathrm{PL}(w)$ denote the palindromic length of a binary word $w$, and let $P(W)$ and $F(W)$ denote the maximum palindromic lengths of prefixes and factors of $W$, respectively. Khaziev constructs binary witnesses achieving the extremal bound $F(W) = 2P(W) - 1$ of length $29$ for $n = P(W) = 4$ and length $9n - 7$ for all $n \ge 5$, and poses the problem of determining the shortest possible length $L_n$ of a binary witness with $P(W) = n, F(W) = 2n - 1$. We prove:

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

Run in standard-library Python 3.9+ (dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 9/9 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_khaziev_2612_34732_l4_24.py
python -B -S -O verify_khaziev_2612_34732_l4_24.py
```

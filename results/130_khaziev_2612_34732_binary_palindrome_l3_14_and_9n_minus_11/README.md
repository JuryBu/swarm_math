# Exact Binary Minimal Lengths $L_2 = 7$, $L_3 = 14$ and Unconditional All-$n \ge 5$ Upper Bound $9n - 11$ for Maximal Factor-to-Prefix Palindrome-Length Ratio (`arXiv:2612.34732v1`)

## Target Problem & Exact Scope

**Khaziev (`arXiv:2612.34732v1`, Dec 2026)** (*Khaziev_PalLen2026.tex*, TeX lines 108–359) studies the palindrome length $\mathrm{PL}(w)$ (minimum number of non-empty palindromic factors partitioning $w$), the prefix maximum $P(w) = \max_{u \preceq_{\mathrm{pref}} w} \mathrm{PL}(u)$, and the factor maximum $F(w) = \max_{u \preceq_{\mathrm{fac}} w} \mathrm{PL}(u)$. Every non-empty word satisfies $F(w) \le 2 P(w) - 1$; equality $(P(w), F(w)) = (n, 2n - 1)$ is extremal. Using the unoverlapped template $A A^R B$ on the periodic word $T = (010110)^\infty$ with $c = 3n - 2$, $e = 6n - 5$, $A = T[0:c]^R$, $B = T[c:e]$, overlapping the length-$3$ prefix palindrome `010` yields length $9n - 10$ for $n \ge 5$, while $T$ itself has no length-$\ge 4$ prefix palindrome (in fact, no length-$5$ or length-$6$ palindromic factor exists in any phase of $T$).

We establish two unconditional improvements over `arXiv:2612.34732v1`:
1. **Complete Exhaustive Determination of Exact Binary Minima $L_2 = 7$ and $L_3 = 14$**:
   - Exhausting all $32,766$ ordered binary words of length $1 \le \ell \le 14$ (without reversal-symmetry collapsing, since $P(w)$ is not reversal-invariant) yields exact hit counts for $(P, F) = (2, 3)$: `0` for $\ell \le 6$ and `(8, 22, 32, 56, 90, 112, 150, 204)` for $\ell = 7..14$ (witness `0010011`), proving **$L_2 = 7$**.
   - For $(P, F) = (3, 5)$, there are `0` binary words of length $\le 13$ and exactly **`2`** words of length $14$: `01101011001011` and its bitwise complement `10010100110100`, proving **$L_3 = 14$**.
   - For $n = 4$, the explicit word `1001101001011001011001011` of length $25$ achieves $(P, F) = (4, 7)$, giving $L_4 \le 25$; exact optimality of $L_4$ is left open.
2. **Unconditional All-$n \ge 5$ Upper Bound $9n - 11$ via $9$-Bit Prefix Replacement & Finite Induction Certificate**:
   - **Overlap Lemma**: If $A = X S$ with non-empty palindrome $S = S^R$, $P(A) \le n$, $P^-(X) \le n - 1$, $P(B) \le n - 1$, and $\mathrm{PL}(A^R B) \ge 2n - 1$, then $W = X S X^R B$ satisfies $(P(W), F(W)) = (n, 2n - 1)$ and saves $|S|$ letters over $A A^R B$.
   - **Prefix Replacement & Length-$4$ Core `0110`**: Replace the first $9$ bits of $T = (010110)^\infty$ to form $U = \mathtt{011000101} \cdot T[9:] = \mathtt{011000101(110010)}^\infty$, with $A = U[0:c]^R$, $B = U[c:e]$, $S = \mathtt{0110}$, and $X = A[:-4]$, giving $|W| = c + e - 4 = \mathbf{9n - 11}$ for every $n \ge 5$.
   - **Finite Induction Certificate (Zero Extrapolation)**: Any palindrome in $U$ starting at $h < 9$ and crossing index $9$ strips $9 - h$ letters from both wings into the periodic tail, where every palindrome has length $\le 4$, forcing its right endpoint $j \le 22 - h$. Thus for all $j \ge 23$, every palindromic suffix lies strictly inside the periodic tail with length $\le 4$ and period-$6$ allowed lengths. Setting $D_i(j) = \mathrm{PL}(U[i:j])$, exact evaluation on $j = 24..27$ and $j = 30..33$ for $i = 0..8$ certifies $D_i(j + 6) = D_i(j) + 2$ for all $j \ge 24$. Together with direct base checks for $n = 5..10$ (entering the inductive regime at $n = 9, 10$ with $c = 25, 28$ and step $n \mapsto n + 2$ advancing $(c, e)$ by $(+6, +12)$), we prove $P(A) \le n$, $P^-(X) \le n - 1$, $P(B) \le n - 1$, and $\mathrm{PL}(U[0:e]) = 2n - 1$ for **every $n \ge 5$**.

We explicitly do **not** claim optimality of $9n - 11$ for $n \ge 5$ or exactness of $L_4 = 25$.

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical LF stdout, `12/12` isolated physical subprocess arithmetic mutations killed in both modes):

```bash
python -B -S verify_khaziev_2612_34732_pal_9n_minus_11.py
python -B -S -O verify_khaziev_2612_34732_pal_9n_minus_11.py
```

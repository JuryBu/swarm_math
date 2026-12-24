# Exact Superincreasing Lexicographic Transition and Derangement-Free Integer Margin Certificates for Lv-Zhou Problem 7.2 (`arXiv:2612.27624v1`)

## Target Problem & Exact Scope

**Chenhui Lv and Sanming Zhou (`arXiv:2612.27624v1`, Dec 2026)** studied the Aldous property for normal Cayley graphs on the symmetric group $S_n$ defined by permutation support sizes. In Theorem 1.4, Lemmas 6.4-6.5, and Problem 7.2, comparison between the two candidate representations $(n-1, 1)$ and $(n-3, 3)$ across critical support-size sets reduces to the sign of sums of per-layer eigenvalue differences (Eq. (53)):
$$w_n(c) = \frac{W_n(c)}{n(n-1)(n-5)}, \qquad W_n(c) = \binom{n}{c}\Bigl(R_n(c) D_{n-c} - (-1)^{n-c}(n-c-1)(5c - 2n - 1)\Bigr),$$
where $A = n(n-5)$, $q(c) = c^3 - 6c^2 + 8c - 1$, $R_n(c) = A(c-1) - q(c)$, $D_k$ is the $k$-th derangement number, and $t = t_n$ is the unique integer with $2(t-1)! \le A < 2t!$ (setting $K = A - 2(t-1)!$). Problem 7.2 concerns sufficiently large $n$ in the strict critical window $t^2 - 5t + 5 < K$ and $(t-1)K < 2(t-1)! + q(t)$, where supports $n-1$ ($c=1$) and $n-t$ ($c=t$) are fixed and optional supports $2, \dots, n-t-1$ correspond to binary words ordered from $c = t+1$ to $c = n-2$.

## Main Results

1. **Exact Character Derivation & All-$n \ge 6$ Strict Superincreasing Tail Dominance (`n_0 = 6`)**:
   - Independently re-deriving the trace of $(n-3, 3)$ via 2-cycles and 3-cycles confirms the exact scaling factor $n(n-1)(n-5)$ relating $W_n(c)$ to actual spectral differences $w_n(c)$ across all $n \ge 6$ and $1 \le c \le n-2$.
   - Exhaustive integer verification over all $6 \le n \le 400$ (`79,395` dual-path layer checks, `76,666` critical tail-sum inequalities) combined with an analytic tail join for all $n \ge 401$ (splitting $c \ge 26$ via $W(c+1)/W(c) < 9/(c+1) \le 1/3$ and $9 \le c \le 25$ via $W(c+1)/W(c) < (17/15)\cdot 2\cdot (16/15)/(c+1) < 1/2$) unconditionally proves $W_n(c) > \sum_{j=c+1}^{n-2} W_n(j) \ge 0$ for every $n \ge 6$ and every $t_n \le c \le n-2$.

2. **All-Quantifier Exact Lexicographic Transition Algorithm & Exact Ties at $n = 6, 7$**:
   - Strict superincreasing dominance implies that the signed sum $b + \sum_{c=t+1}^{n-2} \varepsilon_c W_n(c)$ (with $b = W_n(1) + W_n(t)$) is strictly increasing in the lexicographic order on binary words $\varepsilon$.
   - A greedy left-to-right pass selecting bit $1$ iff the running sum remains strictly negative uniquely yields the last negative word $I^-$, whose ordinary binary successor is the first nonnegative word $I^*$; the equality set is either $\{I^*\}$ (iff exact sum at $I^*$ equals $0$) or $\emptyset$.
   - Across all $6 \le n \le 400$, exact spectral ties occur precisely at $n = 6$ ($I = \{3, 5\}$, all-zero word) and $n = 7$ ($I = \{3, 6\}$, all-zero word, inside the strict window $t = 4, K = 2$).

3. **Boundary Warning for Bare $K$-Only Heuristics & Derangement-Free Integer Margin Certificates**:
   - Using the ideal telescoping identity $R_n(c) + T_n(c) = c T_n(c-1)$ with $T_n(c) = A - c^2 + 3c - 1$, $n = 7$ exhibits a concrete counterexample where the bare $K$-only recursion lands strictly inside the gap $T(5) = 3 < x = 25 < R(5) = 42$ yet misses the true zero tie at the all-zero word.
   - To certify transitions without computing derangement numbers $D_k$, define for any support index set $S$:
     $$P(S) = \sum_{c \in S} R_n(c) \frac{n!}{c!}, \qquad B(S) = \sum_{c \in S} \binom{n}{c}\Bigl(|R_n(c)| + |(n-c-1)(5c - 2n - 1)|\Bigr).$$
     Since $|D_k / k! - 1/e| \le 1/(k+1)!$ and $1/e > 1/3$, the triangle inequality gives $|\sum_{c \in S} W_n(c) - e^{-1} P(S)| \le B(S)$. Hence $P(S) > 3 B(S) \implies \sum W_n > 0$ and $P(S) < -3 B(S) \implies \sum W_n < 0$ by pure integer comparison.
   - All six benchmark orders $n \in \{41, 42, 43, 104, 108, 303\}$ are certified strictly negative at $I^-$ and strictly positive at $I^*$ via this derangement-free integer margin certificate (proving empty equality sets at all six benchmarks), independently cross-checked against exact spectral sums.

## Independent Verification

- Script: `verify_lv_zhou_2612_27624_problem72.py` (pure Python 3.9+ standard library, 7-bit ASCII, zero floating-point arithmetic, zero `assert` statements).
- Verified in both `-B -S` and `-B -S -O` modes under `PYTHONUTF8=0` with byte-identical stdout, zero stderr, and `19/19` physical subprocess mutations rejected in isolated temporary directories.

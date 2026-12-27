# Unconditional Three-Valued $36a \pm 1 \mapsto 32a \pm 1$ Equivalence, Predecessor-Stripe Dichotomy, and Full-Height Exclusion of Draw Cycles of Length $\le 24$ in Althofer's Alternating $3n \pm 1$ Game

## Target Problem & Exact Scope

**Ingo Althofer** (`https://althofer.de/collatz-prizes.html`, Prize 3, July 2023; updated 26 November 2026) defines the alternating two-player **$3n \pm 1$ game** on positive odd integers: from odd $n > 1$, the player to move chooses either $\mathrm{odd}(3n - 1)$ or $\mathrm{odd}(3n + 1)$; reaching $1$ wins immediately. Althofer conjectures that optimal play terminates in $1$ from every odd starting state (leaving no draws $D$).

We prove unconditional structural theorems on the infinite game graph (without assuming global termination, and explicitly **not** claiming a resolution of Althofer's EUR 500 termination prize, as longer draw cycles $> 24$ and acyclic infinite draw paths remain open).

## Proof

1. **Unconditional Three-Valued Equivalence $V(32a + e) = V(36a + e)$**:
   - Assigning terminal sentinel $V(1) = L$ ($L = -1 < D = 0 < W = 1$), the exact infinite-game minimax recurrence $V(n) = -\min\{V(u) : u \in \mathrm{moves}(n)\}$ holds unconditionally.
   - For every integer $a \ge 1$ and $e \in \{-1, +1\}$, two plies from $32a + e$ reach $\{A, B\}$ and $\{B, C\}$ where $(A, B, C) = (18a+e, 36a+e, 72a+e)$, giving value $\min(b, \max(a_0, c))$. Both moves from $B$ ($\mathrm{odd}(27a+e)$ and $54a+e$) are also legal moves from $A$ or $C$ respectively, forcing $b \le \max(a_0, c)$ and hence
     $$V(32a + e) = V(36a + e) \in \{L, D, W\}.$$
   - Iterating on $n = 4M + e$ ($M \ge 1$, $j = \max\{t : 9^t \mid M\}$) yields an equal-value normal form $R(n) = 4 \cdot 8^j (M / 9^j) + e \not\equiv \pm 1 \pmod{36}$, unconditionally excluding any minimal draw state from $\pm 1 \pmod{36}$, with unbounded reduction depth realized by $w_t = (2^{2 + 2 \cdot 9^t} - 1)/3$ (since $2^{2 \cdot 9^t} \equiv 4 \pmod{27}$ and $v_3(2^{2 \cdot 9^t} - 4) = t + 2$ by lifting-the-exponent on $4^{9^t} - 4 = 4(4^{9^t - 1} - 1)$, giving $w_t \equiv 1 \pmod 4$ and $v_9((w_t - 1)/4) = t$; note that value equality does not preserve shortest-win distance).
   - *Prior-art attribution (`PARTIAL_OVERLAP`)*: The three-valued equivalence $V(32a + e) = V(36a + e)$ for $a \ge 1, e \in \{-1, +1\}$ (together with the exact remoteness shift $R(32a + e) = R(36a + e) + 2$ on determined states and modulo-$36$ minimal-draw exclusion) was independently established earlier in `1337isnot1337/solved-conjectures` (Issue #224 and `exact-remoteness.md`, 22 November 2026) [3] and formalized in Lean 4 by Yuanhongde Wang (Zenodo `10.5281/zenodo.25120759`, 12 December 2026) [4]. The unbounded normal-form depth family $w_t$, the $2^k 3^j q + e$ alternating-stripe dichotomy (item 2), and the full-height exclusion of all $63,441$ simple non-terminal cycles of length $h \le 24$ (item 3) are new here.
2. **No Isolated Strict High Points Along $2^k Q + e$ Rows & Draw-Predecessor Dichotomy**:
   - For odd $Q \ge 1$, $e = \pm 1$, $k \ge 2$ with $2^{k-1} Q + e > 1$, both moves of $x_k = 2^k Q + e$ belong to the moves of $x_{k-1}$ and $x_{k+1}$, forcing $V(x_k) \le \max(V(x_{k-1}), V(x_{k+1}))$.
   - Consequently, any draw state $q$ with $3 \nmid q$ either possesses **infinitely many draw direct predecessors**, or satisfies rigid alternating stripes for both signs $e = \pm 1$: eventually every even $j$-row has $V(2^k 3^j q + e) = L$ for all $k \ge 2$ and every odd $j$-row has $V(2^k 3^j q + e) = W$ for all $k \ge 1$.
3. **Full-Height Exhaustive Exclusion of All All-Draw Simple Non-Terminal Cycles of Length $h \le 24$**:
   - Using the exact integer inequality $(3m - 1)^h \le 2^S m^h \le (3m + 1)^h$ tested against the two powers of $2$ straddling $3^h$ (since $2^s < 3^h < 2^{s+1}$ for $s = \lfloor h \log_2 3 \rfloor$, convexity of $[(3 - 1/m)^h, (3 + 1/m)^h] \ni 3^h$ forces any feasible power $2^S$ in the interval to be accompanied by $2^s$ or $2^{s+1}$, and strict shrinking in $m \ge 3$ gives $\max_{1 \le h \le 24} m_{\max}(h) = 295$, attained at $h = 12$ and $h = 24$), every simple non-terminal cycle of length $h \le 24$ has minimum odd vertex $m \le 295$ (with zero arbitrary vertex-height cutoff).
   - Exhaustive search enumerates all **`63,441`** directed simple non-terminal cycles of length $h \le 24$ (`1, 6, 4, 2, 634, 1641, 178, 1221, 59754` at lengths `2, 5, 7, 10, 12, 17, 19, 22, 24`; maximum realized vertex `27,307`).
   - An independent finite-rank strategy certificate on $\{1, \dots, 40001\}$ certifies **`63,441 / 63,441`** cycles possess an external edge to either a certified non-terminal losing state $L$ or an immediate winning move to terminal `1` (note the exact boundary case: the $2$-cycle $5 \leftrightarrow 7$ exits only to `{1, 11}` where `11` is $W$, proving that immediate terminal victory `1` must be included alongside non-terminal external $L$).

---

## Independent Verification

Run in standard-library Python 3.9+ (exact two-ply minimax/reduction checks on $4 \cdot 9^j \pm 1$, local row-move inclusion and modulo-$3$ predecessor checks, exact cycle-minimum bounds for $1 \le h \le 20$ and full-height $h \le 24$ cycle enumeration, independent finite-rank tree verification up to $40,001$, and `63,441`-cycle escape certification; pure 7-bit ASCII, LF, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `11/11` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_althofer_3n_pm1_reduction_and_cycles_le_24.py
python -B -S -O verify_althofer_3n_pm1_reduction_and_cycles_le_24.py
```

---

## References

1. Ingo Althofer, *Collatz Prizes* (Prize 3: Two-person $3n \pm 1$ game, July 2023; updated 26 November 2026), `https://althofer.de/collatz-prizes.html`.
2. Grisha Pochuev, *Audited Structural Results for the Two-Player $3n \pm 1$ Game*, Zenodo, 2 September 2026, `https://doi.org/10.5281/zenodo.22240166`.
3. `1337isnot1337`, *Althofer's optimal-play Collatz game* (`exact-remoteness.md` and Issue #224), GitHub repository `1337isnot1337/solved-conjectures`, 22 November 2026, `https://github.com/1337isnot1337/solved-conjectures/issues/224`. **[Prior resolution of item 1 equivalence]**
4. Yuanhongde Wang, *Lean 4 Structural Reductions and Drift Obstructions for Althofer's $3n \pm 1$ Game and Stochastic $\pm$ Collatz Variant*, Zenodo, 12 December 2026, `https://doi.org/10.5281/zenodo.25120759`. **[Prior Lean 4 formalization of item 1 equivalence]**

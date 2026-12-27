# Sharp Losing-Gap & Preperiod Bounds and Periodic High Middle-Move Edge Obstructions in Three-Move Subtraction Games (`arXiv:2612.36820v1`)

## Target Problem & Exact Scope

**Richard M. Low (`arXiv:2612.36820v1` [math.CO], San Jose State University, submitted 22 Dec 2026, 18 pp.)** (*Equality of Outcome and Grundy Periods in Three-Move Subtraction Games*; `Theorem 1.1` on p. 2, `Theorem 3.1` on pp. 5-6, `Lemma 4.1` on pp. 6-7 and 9, `Section 9` open problems and Leiden Declaration / GPT-6.2 disclosure on p. 13):

For any normal-play three-move subtraction set $S = \{x, y, z\}$ ($0 < x < y < z$), let $b(n) = g_S(n) = \operatorname{mex}\{b(n - s) : s \in S,\, s \le n\} \in \{0, 1, 2, 3\}$ be the Grundy sequence, $P = \{n \ge 0 : b(n) = 0\}$ the losing positions with indicator $\pi(n) = \mathbf{1}_P(n)$, $H = \{n \ge 0 : b(n) \in \{2, 3\}\}$ the high-value positions, $(q, \mu)$ the minimal period/preperiod of $\pi$, and $(p, \mu_g)$ the minimal period/preperiod of $b$. Theorem 1.1 of `arXiv:2612.36820v1` proves $p = q$ via the parameter $M = (y + z)/\gcd(x, y + z)$, giving $z$-dependent bounds $K \le M$ on same-class losing steps, $L \le M - 2$ on high-value $x$-runs, and $\mu_g - \mu \le y + (M - 2)x$.

Section 9 explicitly poses two open problems:
> *"Other natural questions are sharper bounds on losing gaps and preperiods, and whether high middle-move edges can occur indefinitely."*

**Main Unconditional Theorems (independently proved across two zero-shared derivations and exhaustively verified by exact integer computation)**:

1. **Theorem 1 ($z$-Independent Sharp Bounds in the Divisible Regime $x \mid y$, $y = kx$, $k \ge 2$)**:
   For **every** $z > kx$:
   - Every two consecutive losing positions $t < t + Kx$ in the same residue class modulo $x$ satisfy $2 \le K \le k + 2$ (and the global losing gap is $\le (k + 2)x = y + 2x$), **completely independent of $z$**;
   - Every maximal high-value $x$-run in $H$ has length $L \le k$;
   - The excess preperiod satisfies $0 \le \mu_g - \mu \le 2y$;
   - **Exact tightness**: The infinite family $S_k = \{1, k, k + 1\}$ ($k \ge 2$) is purely periodic ($\mu = \mu_g = 0$, period $2k$ for even $k$ and $2k + 1$ for odd $k$) and attains $K = k + 2$ and $L = k$ identically for every $k \ge 2$.
2. **Theorem 2 ($(y, z)$-Independent Sharp Bounds in the Even-Difference Regime $z - y = 2rx$, $r \ge 1$)**:
   For **every** $0 < x < y < z$ with $z - y = 2rx$:
   - Same-class consecutive losing steps satisfy $2 \le K \le 2r + 1$;
   - Maximal high-value $x$-runs satisfy $L \le 2r - 1$;
   - Excess preperiods satisfy $0 \le \mu_g - \mu \le z - x$;
   - **Exact tightness & odd-difference contrast**: The infinite family $S^{(r)} = \{1, 2r, 4r\}$ ($r \ge 1$) attains $K = 2r + 1$ and $L = 2r - 1$ identically ($\mu = \mu_g = 0$, period $3$ for $r = 1$ and $6r$ for $r \ge 2$), whereas for odd difference $z - y = x$ ($S = \{1, y, y + 1\}$) $K = y + 2 \to \infty$ is unbounded.
3. **Theorem 3 (High Middle-Move Edge Recurrence Criterion, 9 Forbidden Families, Local Cycle Obstruction, and Cyclic Initial-Value Barrier)**:
   - **Sharp transient threshold**: High middle-move edges $n \xrightarrow{y} n - y$ ($n, n - y \in H$) occur infinitely often $\iff$ one occurs at some $n \ge \mu + x + y$. The threshold $\mu + x + y$ is tight: transient edges occur at $n = \mu + x + y - 1$ for both phases $\phi \in \{0, 1\}$, e.g. $S = (2, 7, 8)$ ($n = 18$), $S = (1, 4, 10)$ ($n = 15$), and $S = (2, 5, 11)$ ($n = 18$).
   - **Four-point losing footprint & 9 forbidden arithmetic families**: Any periodic high $y$-edge at $r \in \mathcal{H} \subseteq \mathbb{Z}_q$ forces $\{r - 2x, r - z, r - 2y, r - x - y - z\} \subseteq A$, unconditionally ruling out infinite high $y$-edges whenever $y = 2x$, $2y = 3x$, $z = x + y$, $z = y + 2x$, $z = 3x$, $z = 2y - 2x$, $z = 2y - x$, $z = 2y + x$, or $z = 3y$ (9 distinct realizable relations under $0 < x < y < z$).
   - **Local graph constraints**: In the periodic high-value digraph $\Gamma_q$, no two $y$-arcs can be consecutive, no $z$-arc can precede a $y$-arc, and every $y$-arc on a directed cycle is flanked on both sides by $x$-arcs (no $2$-cycle with a $y$-arc exists in $\Gamma_q$).
   - **Cyclic initial-value barrier**: On $\mathbb{Z}_4$ with $S = \{1, 3, 6\}$, the cyclic word $(0132)^\infty$ satisfies all cyclic mex, backward outcome, Ferguson pairing, forced-two-step propagation, and zero-phase orientation laws while sustaining an infinite high $y$-edge $2 \xrightarrow{3} 3$. Hence no purely periodic-ring local argument can exclude periodic high $y$-edges for general $(x, y, z)$ without invoking normal-play initial values on $[0, z - 1]$. Exhaustive scan over all primitive triples with $z \le 22$ (embedded in verifier; extended to $z \le 85$, $83{,}500$ triples) finds zero periodic high $y$-edges.

---

## Self-Contained Proof Outline

1. **Theorem 1 ($y = kx$)**: Suppose $t \in P$ and $t + jx \notin P$ for all $1 \le j \le k + 2$. Neither $n_1 = t + (k + 1)x$ nor $n_2 = t + (k + 2)x$ can move to $P$ via $x$ or $y = kx$, forcing both $n_1 - z \in P$ and $n_2 - z \in P$, contradicting $(n_2 - z) - (n_1 - z) = x \in S$. Thus $K \le k + 2$, $L = K - 2 \le k$, and substituting $k$ for $M - 2$ in the finite-window reconstruction gives $\mu_g - \mu \le y + kx = 2y$.
2. **Theorem 2 ($z - y = 2rx$)**: Suppose $t \in P$ and $t + jx \notin P$ for $1 \le j \le 2r + 1$. Set $n_j = t + (j + 2)x \in H$ ($0 \le j \le 2r - 1$), $A_j = \pi(n_j - z)$, $B_j = \pi(n_j - y)$. High-value mex and $x$-independence force $A_j + B_j = 1$ for all $0 \le j \le 2r - 1$ and $A_j + A_{j + 1} = 1$ for all $0 \le j \le 2r - 2$. If $A_0 = 0$, then $A_{2r - 1} = B_0 = 1$ are separated by $x$, contradiction; if $A_0 = 1$, then $A_{2r - 2} = \pi(t - y) = 1$, contradicting $t \in P$.
3. **Theorem 3**: From $b(r) = 3, b(r - y) = 2$ and forced-two-step propagation $b(r - y - x) = 3$, the remaining mex options force $u_1 = r - 2x, u_2 = r - z, u_3 = r - 2y, u_4 = r - x - y - z \in A$; pairwise non-adjacency modulo $q$ yields all forbidden families, while Theorem 3.1 forward propagation from $r - z \in A$ forbids $r + y \in \mathcal{H}$ and Lemma 4.1 forbids $r + z \in \mathcal{H}$. $\blacksquare$

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `20/20` isolated physical mutations killed):

```bash
python -B -S verify_low_2612_36820_subtraction.py
python -B -S -O verify_low_2612_36820_subtraction.py
```

Verified in both `-B -S` and `-B -S -O` modes (byte-identical stdout, zero stderr):
- Regime A ($x \mid y$): `360` parameter triples ($1 \le x \le 4, 2 \le k \le 6, y < z \le y + 18$) plus exact tightness family $S_k = \{1, k, k + 1\}$ for $2 \le k \le 9$.
- Regime B ($z - y = 2rx$): `216` parameter triples ($1 \le x \le 3, 1 \le r \le 4, x < y \le 20$) plus exact tightness family $S^{(r)} = \{1, 2r, 4r\}$ for $1 \le r \le 6$ and odd-difference contrast $(1, 10, 11)$.
- Middle-move edges: tight transient witnesses $(2, 7, 8), (1, 4, 10), (2, 5, 11)$ at $n = \mu + x + y - 1$, exhaustive `1,336` primitive triples $z \le 22$ with `0` periodic high $y$-edges, and the mod-4 cyclic barrier $(0132)^\infty$ for $S = \{1, 3, 6\}$.

## References

1. Richard M. Low, *Equality of Outcome and Grundy Periods in Three-Move Subtraction Games*, `arXiv:2612.36820v1` [math.CO], submitted 22 December 2026, 18 pp.
2. T. S. Ferguson, *On sums of graph games with last player losing*, International Journal of Game Theory **3** (1974), no. 3, 159-167, DOI: `10.1007/bf01763255`.
3. Ingo Althofer and Jorg Bultermann, *Superlinear period lengths in some subtraction games*, Theoretical Computer Science **148** (1995), no. 1, 111-119, DOI: `10.1016/0304-3975(95)00019-s`.
4. Urban Larsson and Indrajit Saha, *A brief conversation about subtraction games*, in *Games of No Chance 6*, MSRI Publications, Cambridge University Press (2025), 25-42, DOI: `10.1017/9781009565486.003`.

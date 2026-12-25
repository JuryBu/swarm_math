# Exact Single-Variable Rook-Polynomial Cluster-Expansion Upper Bounds for Uniform Turán Densities of Complete Hypergraphs (Schacht ICM 2022, EMS Prob. 3.7 / Preprint Prob. 3.6)

## Target Problem & Exact Scope

**Mathias Schacht, ICM 2022 Survey** (`EMS Proceedings Vol. 6, p. 4651, Problem 3.7`; `Hamburg preprint p. 6, Problem 3.6`—explicitly recording the numbering shift where EMS Prob. 3.6 covers $t = 4$ and EMS Prob. 3.7 covers all $t \ge 4$):

Determine the uniform Turán density $\pi_{k-2}(K_t^{(k)})$ of complete $k$-uniform hypergraphs $K_t^{(k)}$.

*(Exact scope & boundary: Combining the palette equivalence of Lamaison (`arXiv:2408.09643v1`, Thm. 1.1 for $k = 3$; `arXiv:2605.15105v1`, Thm. 1.4 for $k \ge 3$) with the $k \times (t - k)$ chessboard rook independent-set polynomial and the Bissacot-Fernández-Procacci-Scoppola cluster-expansion LLL (`arXiv:0910.1824`), we derive the **exact single-variable optimization equation** $\sum_{j \ge 2} (j - 1)\binom{k}{j}\binom{s}{j} j! y^j = 1$ governing the palette-LLL upper bound $\pi_{k-2}(K_t^{(k)}) \le 1 - \sup_{y > 0} y / Y(y)$ for all $k \ge 3$ and $s = t - k \ge 1$, and prove that the explicit specialization $k = 3$, $y = 1/(2s)$ beats the classical de Caen bound $1 - 2/((s+2)(s+1))$ for **every** $t \ge 14$ ($s \ge 11$). We do not determine the exact uniform Turán density and do not claim dominance over all other literature upper bounds; BFPS, rook polynomials, palette equivalence, and $\pi_{\therefore}(K_4^{(3)}) = 1/2$ are cited as prior art.)*

## Main Proposition (Exact Rook-Polynomial LLL Optimization)

Let $k \ge 3$, $t \ge k + 1$, and $s = t - k \ge 1$. Define the closed-neighborhood independence polynomial
$$Y_{k, s}(y) := y + \sum_{j=0}^{\min(k, s)} \binom{k}{j} \binom{s}{j} j!\, y^j.$$
Then:

1. **General Palette-LLL Bound**:
   $$\pi_{k - 2}(K_t^{(k)}) \le 1 - \sup_{y > 0} \frac{y}{Y_{k, s}(y)}.$$
   For $s = 1$, the supremum is $1/(k + 1)$ (as $y \to \infty$). For $\min(k, s) \ge 2$, the supremum is uniquely attained at the unique positive root $y^*$ of
   $$\sum_{j=2}^{\min(k, s)} (j - 1)\binom{k}{j}\binom{s}{j} j!\, y^j = 1.$$
2. **Explicit $k = 3$ Rational Bound Beating de Caen for All $t \ge 14$**: Substituting $y = 1/(2s)$ yields
   $$\pi_{\therefore}(K_t^{(3)}) \le 1 - \frac{4s}{27 s^2 - 5 s + 2},$$
   which strictly exceeds the de Caen gap $2/((s + 2)(s + 1))$ for every $s \ge 11$ ($t \ge 14$), since $4s(s + 2)(s + 1) - 2(27s^2 - 5s + 2) = 4s^3 - 42s^2 + 18s - 4 > 0$ for all $s \ge 11$ (whereas at $s = 10, t = 13$ it gives $10/663 < 1/66$).

## Proof Sketch

For a $k$-palette of density $1 - q$, color every $(k - 1)$-face of $K_t$ independently and uniformly. A bad event $B_e$ (an ordered $k$-edge $e$ receives a forbidden color vector) has probability $q$ and depends only on bad events $B_f$ sharing a $(k - 1)$-face with $e$. Fixing $e$, the open neighborhood graph of $B_e$ is isomorphic to the $k \times s$ rook's graph ($k$ omitted vertices of $e$ times $s$ external vertices, adjacent iff sharing a row or column). Independent sets of size $j$ in this open neighborhood are placements of $j$ non-attacking rooks on a $k \times s$ board, counted by $\binom{k}{j}\binom{s}{j} j!$; adding the term $y$ accounts for choosing $B_e$ itself in the closed neighborhood. Applying the BFPS cluster-expansion LLL yields a valid coloring whenever $q \le y / Y_{k, s}(y)$, and differentiating $Y_{k, s}(y)/y$ yields the unique positive optimality equation.

## Independent Zero-Float Verification

`verify_schacht_prob37_rook_lll.py` exhaustively counts non-attacking rook placements on $3 \times 2$ and $4 \times 3$ boards confirming $\binom{k}{r}\binom{s}{r} r!$, verifies the exact rational gap $4s/(27s^2 - 5s + 2)$ vs. de Caen at $s = 10$ ($<$) and all $11 \le s \le 200$ ($>$), verifies the exact polynomial identity $y = Y_{3,11}(y) \cdot \text{gap}(11)$ at $y = 1/22$, brackets the unique optimality root $y^*$ for $k = 3, s = 11$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_schacht_prob37_rook_lll.py
python -B -S -O verify_schacht_prob37_rook_lll.py
```

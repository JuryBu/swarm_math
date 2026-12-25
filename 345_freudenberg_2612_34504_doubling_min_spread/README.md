# Exact Minimal Reachable Spread Under the Doubling Rule (Resolution of Open Problem 4 in Freudenberg and Schürenberg, arXiv:2612.34504v1)

## Target Problem
- **Source**: Tom Freudenberg and Torben Schürenberg (University of Bremen), *Fair balancing of numbers under the doubling rule*, `arXiv:2612.34504v1` (posted 21 December 2026, 19 pages; Section 6, p. 18, bullet 4, `main.tex` lines 1417-1418).
- **Open Problem 4 (*Other targets*)**: *When an initial distribution $d$ cannot be made fair, what is the smallest difference between a maximal and a minimal count in a state reachable from $d$?*

## Main Results
For any $k \ge 2$ and positive initial distribution $d \in \mathbb{Z}_{>0}^k$ with sum $N$, let $\Delta(d)$ (resp. $\Delta^+(d)$) denote the minimum of $\max(s) - \min(s)$ over all reachable states $s \in \mathbb{Z}_{\ge 0}^k$ (resp. strictly positive reachable states $s \in \mathbb{Z}_{>0}^k$). Let $G := \gcd(d_1, \dots, d_k)$ be the **full** GCD (including its $2$-adic factor), $\hat{d} := d / G$, and $\hat{N} := N / G = \hat{q} k + \hat{r}$ ($0 \le \hat{r} < k$).
1. **Exact Full-GCD Scaling Isomorphism (Lemma 1)**: $\Delta(d) = G \cdot \Delta(\hat{d})$ and $\Delta^+(d) = G \cdot \Delta^+(\hat{d})$ (distinguished from $\operatorname{odd}(\gcd d)$ by e.g. $d = (2, 2, 14)$ with $\operatorname{odd}(\gcd) = 1$ yet $\Delta(d) = 4$).
2. **Complete Resolution for $k \ge 3$ (Theorem 1)**: $\Delta(d) = \Delta^+(d) = G \cdot \delta(\hat{d})$, where $\delta(\hat{d}) = 0$ if $\hat{r} = 0$ and $\operatorname{odd}(\hat{q}) = 1$; $\delta(\hat{d}) = 1$ if $\hat{r} > 0$ and $k_{\mathrm{odd}}(\hat{d}) \ge k_{\mathrm{odd}}(\hat{T})$; and **$\delta(\hat{d}) = 2$ otherwise**. Every unreachable primitive initial distribution on $k \ge 3$ fields has minimal reachable spread strictly equal to $2$, achieved constructively without ever emptying a field in $\mathcal{O}(\hat{N}\log k \log \hat{N})$ moves (odd $\hat{N}$) and $\mathcal{O}(\hat{N}^2 \log \hat{N})$ moves (even $\hat{N}$).
3. **Complete Unified Resolution for $k = 2$ (Theorem 2)**: Writing $\hat{N} = 2^e M$ ($e \ge 0$, $M$ odd), $\Delta(d) = \Delta^+(d) = 0$ if $M = 1$, and for $M > 1$ equals $G$ times the minimum over the nonempty union of pre-periodic tail spreads $\{|\hat{N} - 2(2^t \hat{x} \bmod \hat{N})| : 0 \le t < e\}$ and periodic cycle spreads $\{2^e |M - 2(2^j \hat{x} \bmod M)| : 0 \le j < \operatorname{ord}_M(2)\}$.
4. **Extremal Worst-Case Spread for $k \ge 3$ (Theorem 3)**: Exact closed form for $\Delta_{\max}(N, k) = \max_{G \mid N,\, G \le \lfloor N/k \rfloor} G \cdot \delta_{\max}(N/G, k)$ with explicit witnesses.

## Files
- `proof.md`: Complete proof with exact source cross-references (Section 4.4 Lemmas 4.3-4.5, Section 4.5 Lemma 4.6 & Algorithm 2, Section 4.6 Lemma 4.7), nonempty-union $k=2$ formula, and prior-art boundaries.
- `verify_doubling_other_targets.py`: Self-contained pure Python 3.9+ stdlib-only exact integer verifier (zero floats, zero bare `assert`, pure 7-bit ASCII, pure LF, `<=115` cols, zero `/`, `\`, `**`). Verifies `3,600` $k=2$ states, `730` exhaustive BFS states ($k=3,4,5$), `387` exhaustive + `10` large constructive spread-$2$ move sequences, `71` extremal $(N, k)$ pairs, the `(1, 1) -> (0, 2)` equal-emptying edge, the `(2, 2, 3, 4)` reverse-retirement counterexample, and `15/15` true-source physical mutants under both normal and `-O` modes.

## Verification
```sh
python -B -S verify_doubling_other_targets.py
python -B -S -O verify_doubling_other_targets.py
```
Both runs exit `0` with identical byte-for-byte stdout and `15/15` physical mutants killed.

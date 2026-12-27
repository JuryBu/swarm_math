# Infinite Tight-Equality Families and Dilaton Invariance for the Witten $r$-Spin Balancing Conjecture (`arXiv:2612.38730v1`)

## Target Problem & Exact Scope

In **Kefeng Liu, Kaige Wei, and Hao Xu**, *Two conjectures on Lorentzian polynomial and balancing inequality for Witten $r$-spin numbers* (`arXiv:2612.38730v1 [math.AG]`, Dec 2026), Conjecture 1.2 proposes $\langle \tau_{p,a}\tau_{q,b} P \rangle_g \le \langle \tau_{p+1,a}\tau_{q-1,b} P \rangle_g$ for $q \ge p+2$. The general conjecture remains **open**; in the previously open genus-$0$ frontier ($r \ge 6$, $p=0, q=2$, extreme spin gap $a = r-2, b = 0$, codimension $c \ge 3$), we establish exact closed-form tight-equality families and boundary ratios:

1. **Unified $\mathfrak{sl}_2$ Three-Step Matrix Formula**:
   For $m$ identical primary insertions $\tau_{0, r-d}$ ($md = 3r$), $A_0 = F \sum_h T_h / (m-h)$ and $A_1 = F \sum_h T_h / h$ where $F = (m-1)! / r^{m-3}$ and $T_h = N_h(2r-2-hd) N_{m-h}(hd-r)$ counts $\mathfrak{sl}_2$ tensor multiplicities of $V_{d-2}$.
2. **Two Infinite Even-Spin Tight-Equality Families & Arbitrary Dilaton Extensions**:
   For every integer $k \ge 3$ ($r = 2k$), inequality (1.3) attains **exact equality** ($A_0 = A_1 > 0$):
   - Family I ($P = \tau_{0,k}^6$): $A_0 = A_1 = \frac{5(k-1)(k-2)}{k^3}$;
   - Family II ($P = \tau_{0,2k-3}^{2k}$, unbounded codimension $c = 2k-3$): $A_0 = A_1 = \frac{(2k-1)!(k-1)}{k(2k)^{2k-3}}$.
   Inserting any $t \ge 0$ dilaton operators $\tau_{1,0}$ multiplies both sides identically by $m(m+1)\cdots(m+t-1)$, preserving exact equality with descendant insertions.
3. **Odd-Spin Family Ratio & Non-Universality Boundary**:
   For odd $r = 2k+1$ and $P = \tau_{0,2k-2}^{2k+1}$, strict separation holds with $A_1 / A_0 = (k+1)/k > 1$. This ratio is specific to the $x = r-3$ family: at $r=15, m=9, x=10$, $A_1/A_0 = 248/229 \neq 8/7$ (still satisfying the balancing inequality).

## Verification

Run `python -B -S verify_witten_rspin_tight_equalities.py` and `python -B -S -O verify_witten_rspin_tight_equalities.py` (standard library only, exact rational $\mathfrak{sl}_2$ multiplicity and direct subset-TRR cross-checks including dilaton insertion, 11 physical source-level mutations verified and rejected in both modes).

## Subsequent Related Work & References

- Subsequent to this commit (`2026-12-25T04:09:13Z`), **Henry Chan Jung** (`2026-12-26T00:25:41Z`, https://doi.org/10.5281/zenodo.25643634) studied the genus-one primary-background balancing inequality up to spin-label gap $a - b \le 4$, and **Zackary Loevseth** (`2026-12-27T18:09:37Z`, `hexagon:2612.09514`) gave a computer-assisted certificate proof of genus-zero balancing at fixed order $r = 6$ together with an odd-$d$ all-ones equality family $P = \tau_{0,1}^{6d}$ at $r = 6$.

1. Kefeng Liu, Kaige Wei, and Hao Xu, *Two conjectures on Lorentzian polynomial and balancing inequality for Witten $r$-spin numbers*, `arXiv:2612.38730v1`, December 23, 2026. https://arxiv.org/abs/2612.38730v1
2. Henry Chan Jung, *How far does the genus-one balancing inequality for Witten $r$-spin numbers reach?*, Zenodo preprint, December 26, 2026. https://doi.org/10.5281/zenodo.25643634
3. Zackary Loevseth, *Balancing genus-zero Witten 6-spin descendant numbers*, HexagonMath `hexagon:2612.09514`, December 27, 2026. https://hexagonmath.org/abs/2612.09514

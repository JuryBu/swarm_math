# Fourfold Sharpening of the One-Sided Asymptotic Rate for Elton's Near-Unconditionality Constant From $8$ to $2$ (Zhu `arXiv:2612.38235v1`, Remark 3.8)

## Target Problem & Exact Scope

**Yunpeng Zhu (*Elton's near unconditionality constant*, `arXiv:2612.38235v1`, pp. 2, 11–13, Remark 3.8 & Eq. (43))**:
Equation (43) gives the one-sided asymptotic upper estimate $\limsup_{\delta \to 0^+} (2 - K(\delta)) \frac{\log(1/\delta)}{\log\log(1/\delta)} \le 8$ for Elton's near-unconditionality constant $K(\delta)$ (with $K'$ denoting the alternative unit-norm normalization $\|u\| \le 1$).

*(Exact scope & boundary: We unconditionally sharpen the one-sided asymptotic upper constant **by a factor of 4, from $8$ down to $2$**, proving $\limsup_{\delta \to 0^+} (2 - K(\delta)) \frac{\log(1/\delta)}{\log\log(1/\delta)} \le 2$ (and likewise $\le 2$ for $K'$ after rescaling the threshold by $1/D_0$, explicitly avoiding the invalid transfer of finite-scale $K$ values directly to $K'$ at the same threshold). No matching lower bound or optimality of the constant $2$ is claimed.)*

## Proof Outline (Sparse Repeated Averages, Exact Periodic LCS & 5-Parameter Decoupled Renorming)

1. **$M$-sparse repeated averages column-sum bound $C = M / (M - 1)$**:
   For $M$-sparse block hierarchies of a given rank, the first block overlapping a coordinate contributes at most $1$, and all later overlapping blocks start at $\ge M \min F$; partitioning lower-rank sub-blocks yields $C = 1 + C/M$, i.e. $C = M / (M - 1)$.
2. **Exact nested periodic-word LCS identity**:
   For words of length $L = m q^{t+1}$ over $\{0, \dots, q-1\}$ with periods $q^{s+1}$ and $q^{t+1}$ ($s < t$), matching any single color block of length $q^t$ uses an interval of length $b$ containing at most $b/q + (1 - 1/q) q^s$ occurrences of that color, yielding the exact identity
   $$\mathrm{LCS}(w_s, w_t) = \frac{L}{q} + \left(1 - \frac{1}{q}\right)\frac{L}{q^{t - s}},$$
   attained by cycling all $q$ colors in the first short period and taking only the final color thereafter. Applying Dilworth/longest-chain layering to the weighted overlap matrix bounds same-center different-code mass by $C(q^{-1} + q^{-k})$.
3. **5-parameter decoupled $c_0(D)$ renorming and asymptotic constant $2$**:
   Setting $\alpha = r^{-q} q^{-p}$, $R = q^{2p} r^q$, and choosing a sparse subset $D$ (identifying $c_0(D) \cong c_0$), the decoupled functional family controls all cross-center norms by
   $$D_0 := 1 + C(q^{-1} + q^{-k}) + r^{-1} + 2 q^{-p},$$
   giving $K(r^{-q}) \ge 2 / D_0$ (and $K'(r^{-q} / D_0) \ge 2 / D_0$ after dividing $u$ by $D_0$). Taking $M = q^2$, $k = p = 3$, $r = \lceil q \log q \rceil$, $T = \log(1/\delta)$, and $q = \lfloor T / ((1 + \eta)\log T) \rfloor$ yields $D_0 \le 1 + 1/q + 1/r + 5/q^3$ and $q \log r < T$, whence $\limsup_{\delta \to 0^+} (2 - K(\delta)) T / \log T \le 2$ (and identically $\le 2$ for $K'$ since $\log D_0 = o(1)$). $\square$

## Priority & Attribution Note

- **Retrospective audit (15-source screen, commit `126cd3d669a6`, `2026-12-25T09:26:18Z`)**: `0/15` external collisions, `0` target poses on Remark 3.8 (`IsItSolved` `posed-7168`/`7169` scrape Questions 2–3 already solved inside Zhu Corollaries 3.11–3.12), and exact page/equation fidelity (`CLEAN`).

## Independent Zero-Float Verification

`verify_zhu_elton_constant_rate2.py` computes exact dynamic-programming LCS lengths on nested periodic words across $(q, s, t, \text{copies}) \in \{(2,1,2,1), (2,1,3,2), (3,1,2,2), (4,1,2,1)\}$, certifies the exact rational finite-scale bounds $K(16^{-4}) \ge 960/661$ and $K(100^{-10}) \ge 12375/6893$, verifies the fixed-point identity $1 + C/M = C$ for $2 \le M \le 19$, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## References

1. Y. Zhu, *Elton's near unconditionality constant*, `arXiv:2612.38235v1` [`math.FA`] (23 Dec 2026), 20 pp., Remark 3.8 and Eq. (43) (p. 13).
2. B. Maurey and H. P. Rosenthal, *Normalized weakly null sequence with no unconditional subsequence*, *Studia Math.* **61**(1) (1977), 77–98, DOI `10.4064/sm-61-1-77-98`.
3. S. A. Argyros, S. Mercourakis, and A. Tsarpalias, *Convex unconditionality and summability of weakly null sequences*, *Israel J. Math.* **107** (1998), 157–193, DOI `10.1007/BF02764008`.
4. S. J. Dilworth, E. Odell, T. Schlumprecht, and A. Zsák, *Partial unconditionality*, *Houston J. Math.* **35**(4) (2009), 1251–1311.
5. R. M. Causey and S. J. Dilworth, *Almost isometric constants for partial unconditionality*, *Proc. Amer. Math. Soc.* **144**(8) (2016), 3397–3404, DOI `10.1090/proc/13004`.
6. F. Albiac, J. L. Ansorena, and M. Berasategui, *Linear versus nonlinear forms of partial unconditionality of bases*, *J. Funct. Anal.* **287**(9) (2024), 110594, DOI `10.1016/j.jfa.2024.110594`.

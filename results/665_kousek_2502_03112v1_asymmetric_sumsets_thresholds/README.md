# Sharp Upper-Density Thresholds for Both Orientations of an Asymmetric Infinite Sumset (Kousek, *Forum Math. Sigma* 14 (2026), Question 7.3)

## Target Problem
- **Source**: I. Kousek, *Asymmetric infinite sumsets in large sets of integers*, *Forum of Mathematics, Sigma* **14** (2026), e7, `doi:10.1017/fms.2025.10157` (`arXiv:2502.03112v1`), **Question 7.3 (i)–(ii)** (pp. 30–31).
- **Questions**: Fix integers $\ell > m \ge 1$ and let $A \subset \mathbb{N}$ be arbitrary. Write $P_{\ell,m}(B) = \{m b_i + \ell b_j : i \ne j\}$ for the off-diagonal asymmetric sumset in **both** orientations simultaneously.
  - **(i)** Does $\overline{d}(A) > \frac{\ell}{\ell + m}$ guarantee an infinite strictly increasing sequence $B \subset \mathbb{N}$ and a single translate $t \in \mathbb{N}$ such that $t + P_{\ell,m}(B) \subseteq A$?
  - **(ii)** Does $\overline{d}(A) > 1 - \frac{m}{(\ell + m)^2}$ guarantee an infinite strictly increasing sequence $B \subset \mathbb{N}$ such that $P_{\ell,m}(B) \subseteq A$ (without translation)?

## Main Results (`paper.md`)
1. **Complete Affirmative Resolution of Question 7.3 (i) and (ii)**:
   - For all integers $\ell > m \ge 1$ and every $A \subset \mathbb{N}$ with $\overline{d}(A) > \ell/(\ell+m)$ — more generally, whenever the coupled-prefix density sum satisfies $\limsup_{N\to\infty}\bigl(D(N) + D(\lfloor mN/\ell\rfloor)\bigr) > 1$ — there exist an infinite strictly increasing sequence $B \subset \mathbb{N}$ and a single positive translate $t \in \mathbb{N}$ such that both $t + m b_i + \ell b_j \in A$ and $t + \ell b_i + m b_j \in A$ for all $i \ne j$.
   - Pulling back along multiples of $s = \ell + m$ yields $\overline{d}(C) \ge 1 - s(1 - \overline{d}(A)) > \ell/s$ whenever $\overline{d}(A) > 1 - m/s^2$; lifting $sB + t$ gives $P_{\ell,m}(sB+t) \subseteq A$ without translation. Both strict thresholds are sharp (Kousek, Proposition 7.1).
2. **Shared-Weight Two-Speed Kronecker Synchronization**:
   - Encodes the two asymmetric speeds via $S = (T^\ell, T^m)$ with $q = \ell m$ and contiguous block averages $H_1, H_2$, forming an $S^q$-ergodic tail-orbit measure $\mu_0$ with $\int(H_1+H_2)\,d\mu_0 > 1$ and its $S$-ergodic symmetrization $\mu = q^{-1}\sum_{j=0}^{q-1} S_*^j\mu_0$.
   - Establishes a weighted first-moment $L^2$-limit along translated generic intervals $I_k$ for $w_h = 1_U(S^{qh}a)\psi(h\alpha)$ (orthogonal continuous-spectrum part killed via atomless spectral-measure Cesàro decay for arbitrary bounded weights) and localizes on the arbitrary compact monothetic Kronecker factor $K$ via $L^1(K)$ translation continuity and finite-index domination of $w \mapsto k w$ — avoiding any Euclidean differentiation theorem.
   - Weighting $f_1(S^{d_1 h}x) + f_2(S^{d_2 h}x) - 1 \le 1_{\{f_1=f_2=1\}}$ by the **same** nonnegative orbit-neighborhood cutoff forces infinitely many synchronized simultaneous returns, enabling recursive cylinder extension of a single sequence $B$ with both orientations and a single translate $t$.

## Independent Offline Verification
Two independently authored, zero-shared-code pure Python 3.9+ standard-library exact-arithmetic scripts verify exact threshold and lifting identities, coupled-prefix hole inequalities (including finite floor boundary behavior), adjacent symmetrized block identities, finite cyclic/torsion Kronecker fibers and shared-weight union-bound synchronization, continuous-spectrum toy covariances, finite-horizon all-history recursive cylinder extraction, residue-lift densities, trimmed geometric gap obstructions, and physical single-line mathematical mutations (`48/48` combined mutants killed: `18/18` primary + `30/30` independent):
- `python -B -S verify_asymmetric_sumsets_thresholds.py` (byte-identical under `-O`; `--mutate` kills `18/18` physical mutants)
- `python -B -S independent_verify_asymmetric_sumsets_thresholds.py` (byte-identical under `-O`; `--mutate` kills `30/30` physical mutants)

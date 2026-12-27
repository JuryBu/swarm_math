# Strict Separation of Unbalanced vs. All Balanced Bridge Graphs for Maximum Normalized Algebraic Connectivity (`arXiv:2612.39064v1`, Section 5, Problem 2)

## Target Problem & Exact Scope

In **Shaowei Sun, Ziao Zhang, and Kinkar Chandra Das** (*Nordhaus--Gaddum-type problems for the normalized algebraic connectivity: optimal bounds and extremal graphs*, `arXiv:2612.39064v1`, submitted 23 Dec 2026; Section 5, *Concluding remarks*, **Problem 2**, `\label{prob:extremal}`, printed p. 20 / PDF p. 20), Problem 2 asks for a characterization of the graphs attaining the extremal quantities $F_n = \min \max\{\lambda_2(G), \lambda_2(\overline{G})\}$ and $S_n = \min (\lambda_2(G) + \lambda_2(\overline{G}))$ over $n$-vertex graphs $G$ with both $G$ and $\overline{G}$ connected, where $\lambda_2$ denotes the normalized Laplacian algebraic connectivity, and specifically whether the balanced bridge family $\mathcal{H}_n$ joining a clique $K_k$ to a balanced complete bipartite block $K_{b,b}$ via a path of $\ell$ internal vertices contains the only extremal graphs up to isomorphism.

We strictly refute the uniqueness question for the **maximum objective** $\max\{\lambda_2(G), \lambda_2(\overline{G})\}$ across an infinite sequence of even orders (without claiming to determine the global minimizer or the sum objective):

- **Explicit Unbalanced Family**: For every integer $r \ge 100$, set $s = 6r - 1$, $D = 16r^2 - 4r + 1$, $T = 2rD$, $n = 2sT$, and $m = n - s = 2b_1 + 1$. Let $H^\natural$ attach a clique $K_{4r}$ via a path of $2r - 1$ internal vertices to the smaller side of the unbalanced complete bipartite graph $K_{b_1, b_1+1}$. Both $H^\natural$ and $\overline{H^\natural}$ are connected, and $H^\natural \notin \mathcal{H}_n$.
- **Upper Bound on $H^\natural$**: Explicit test vectors yield $\max\{\lambda_2(H^\natural), \lambda_2(\overline{H^\natural})\} < U := (2s + 1/4)/n$.
- **Four-Zone Rational Separation Against Every Balanced Bridge Graph**: For any same-order balanced bridge graph $H(k, \ell, b) \in \mathcal{H}_n$ ($h = k + \ell = n - 2b$ is even, hence $h \ne s$):
  1. **Zone 1 ($h \le s - 1, \ell \le 3r$)** and **Zone 2 ($h \le s - 1, \ell > 3r$)**: Direct variational energy-variance bounds on $H$ give $Q/E \le A < T - r^2$, hence $\lambda_2(H) \ge 1/A > U$.
  2. **Zone 3 ($h \ge s + 1, b \ge n/4$)** and **Zone 4 ($h \ge s + 1, 2 \le b < n/4$)**: Restoring the $\ell + 1$ bridge edges in $\overline{H}$ produces an ideal graph $J$ whose antisymmetric bipartite eigenvector $v$ isolates edge-deletion loss to $O(1/b)$, yielding $\lambda_2(\overline{H}) \ge \min\{(h - 1/b)/(h + b - 1), 1 - 4e\} > U$ (covering all $b \ge 2$ without any asymptotic assumption on $b$).

## Verification

Run `python -B -S verify_sun_zhang_das_2612_39064_bridge_separation.py` and `python -B -S -O verify_sun_zhang_das_2612_39064_bridge_separation.py` (standard library only, zero floating-point arithmetic, 8 physical source-level mutations verified and rejected).

## Priority & Attribution Note

- **Primary source & numbering verification**: In `arXiv:2612.39064v1` (`Final.tex`, 5 sections total), `\newtheorem{problem}[example]{Problem}` prints `\label{prob:extremal}` in Section 5 (*Concluding remarks*, printed p. 20 / PDF p. 20) as **Problem 2** (previously referred to as Problem 7.2). Source line `L1236` discloses that GPT-6.1 Pro and DeepSeek V4.1 were used solely for language checking and improvement.
- **External priority & adjacent-work boundary**: Timestamped in commit `11016dff767f994f28d1526af30ccd70d1456f1d` (`2026-12-25T02:43:35Z`). IsItSolved lists Problem 2 as open (`posed-7105`, `2026-12-24T07:10:12.579Z`, `status="open"`). Neither Xianhao Meng and Zhiyuan Zhang (`arXiv:2612.41195v1`, `2026-12-24T16:10:52Z`, first two global minima over all graphs) nor Henry Chan Jung (Zenodo `10.5281/zenodo.25620550`, `2026-12-25T04:41:14Z`, `+7,059 s` post-commit, lowering Conjecture 1's threshold to $n \ge 32$) addresses Problem 2 or the balanced bridge family $\mathcal{H}_n$.

## References

1. Shaowei Sun, Ziao Zhang, and Kinkar Chandra Das, *Nordhaus--Gaddum-type problems for the normalized algebraic connectivity: optimal bounds and extremal graphs*, `arXiv:2612.39064v1` [math.CO] (2026), Section 5, Problem 2 (printed p. 20 / PDF p. 20). https://arxiv.org/abs/2612.39064v1
2. Fan Chung, *Spectral Graph Theory*, CBMS Regional Conference Series in Mathematics, Vol. 92, American Mathematical Society, Providence, RI, 1997, DOI: `10.1090/cbms/092`.
3. E. A. Nordhaus and J. W. Gaddum, *On Complementary Graphs*, The American Mathematical Monthly **63** (1956), no. 3, 175--177, DOI: `10.2307/2306658`.
4. Mustapha Aouchiche and Pierre Hansen, *A survey of Nordhaus--Gaddum type relations*, Discrete Applied Mathematics **161** (2013), no. 4--5, 466--546, DOI: `10.1016/j.dam.2011.12.018`.
5. Mostafa Einollahzadeh and Mohammad Mahdi Karkhaneei, *On the lower bound of the sum of the algebraic connectivity of a graph and its complement*, Journal of Combinatorial Theory, Series B **151** (2021), 235--249, DOI: `10.1016/j.jctb.2021.06.007`.
6. J. Nolan Faught, Mark Kempton, and Adam Knudson, *A Nordhaus-Gaddum type problem for the normalized Laplacian spectrum and graph Cheeger constant*, Applied Mathematics and Computation **480** (2024), 128920, DOI: `10.1016/j.amc.2024.128920`.
7. Sooyeong Kim and Neal Madras, *A Nordhaus--Gaddum Problem for the Spectral Gap of a Graph*, Journal of Graph Theory **110** (2025), no. 2, 132--144, DOI: `10.1002/jgt.23253`.
8. Pei Liu, Shaowei Sun, and Kinkar Chandra Das, *A Sharp Nordhaus--Gaddum--type Lower Bound for the Normalized Algebraic Connectivity of a Graph*, `arXiv:2612.32121v1` [math.CO] (2026). https://arxiv.org/abs/2612.32121v1

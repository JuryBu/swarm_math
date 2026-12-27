# Upward Non-Monotonicity, Independence Bound, and Split-Graph Characterization for $k$-Leaf-Connectedness (`arXiv:2612.38278v1`)

## Target Problem & Exact Scope

In **Gabriel de Azevedo, Lucas Colucci, and Yoshiko Wakabayashi**, *On the non-downward monotonicity of $k$-leaf-connectedness and related results* (`arXiv:2612.38278v1 [math.CO]`, Dec 2026), strong $k$-leaf-connectedness $P(k)$ and weak $k$-leaf-connectedness $W(k)$ are studied together with downward non-monotonicity (Theorem 4.3, Proposition 5.3) and cross-level implications $P(k) \Rightarrow W(k \pm 1)$ (Theorem 5.1, Proposition 5.2).

Using a general universal-leaf exchange operation, we establish three sharp infinite-family theorems (explicitly noting that Moon/Harary-type witnesses for $P(k) \not\Rightarrow P(k+1)$ are cited in the paper's introduction, and keeping non-adjacent two-step implications clearly separated from adjacent-level closures):

1. **Weak Upward Non-Monotonicity & Sharpness of Fixed-Leaf Degree Threshold**:
   For all $k \ge 2$ and $m \ge \max(4, k+1)$, $G_{k,m} = K_{k-2} \vee C_m$ ($\delta = k$) belongs to $W(k) \setminus W(k+1)$, proving that the fixed-leaf augmentation degree threshold $\delta \ge k+1$ cannot be lowered to $k$ (and noting that even $W(k)$ with arbitrarily large $\delta$ does not force $W(k+1)$, as witnessed by $K_k \vee (K_m \sqcup K_m)$).
2. **Simultaneous Two-Clique Exclusion of $P(k+1)$ and $W(k+2)$**:
   For all $k \ge 2$ and $m \ge 1$, $H_{k,m} = K_{k+1} \vee (K_m \sqcup K_m)$ satisfies $P(k)$ while failing both $P(k+1)$ and (for $n \ge k+3$) $W(k+2)$ via the single vertex cut $V(K_{k+1})$.
3. **Universal Independence Bound & Exact Split-Graph Characterization**:
   Every non-complete $n$-vertex graph satisfying $P(k)$ ($2 \le k < n$) obeys $\alpha(G) \le \lfloor (n-1)/2 \rfloor$. Furthermore, for every $v \ge 2$, the split graph $K_u \vee \overline{K}_v$ satisfies $P(k)$ **if and only if** $u \ge k+1$ and $v \le u-1$, achieving exact tightness at $K_{k+1} \vee \overline{K}_k \in P(k)$ vs. $K_{k+1} \vee \overline{K}_{k+1} \notin P(k)$.

## Verification

Run `python -B -S verify_leaf_connected_nonmonotonicity_indep.py` and `python -B -S -O verify_leaf_connected_nonmonotonicity_indep.py` (standard library only, exact spanning-tree leaf-mask DP and exhaustive check over all $1,024$ labeled graphs on $5$ vertices, 10 physical source-level mutations verified and rejected in both modes).

## References

1. Gabriel de Azevedo, Lucas Colucci, and Yoshiko Wakabayashi, *On the non-downward monotonicity of $k$-leaf-connectedness and related results*, `arXiv:2612.38278v1` (`math.CO`, cross-listed `cs.DM`), submitted 23 December 2026, 16 pp. (Lemma 2.1, p. 4; Theorem 4.3, p. 7; Theorem 5.1, p. 8; Propositions 5.2--5.3, p. 9). https://arxiv.org/abs/2612.38278
2. M. A. Gurgel and Y. Wakabayashi, *On $k$-leaf-connected graphs*, Journal of Combinatorial Theory, Series B **41**(1) (1986), 1--16. https://doi.org/10.1016/0095-8956(86)90023-7
3. Frank Harary, *The maximum connectivity of a graph*, Proceedings of the National Academy of Sciences of the USA **48**(7) (1962), 1142--1146. https://doi.org/10.1073/pnas.48.7.1142
4. J. W. Moon, *On a problem of Ore*, The Mathematical Gazette **49**(367) (1965), 40--41. https://doi.org/10.2307/3614234

# Explicit 16-Vertex Counterexample to Theorem 1.4 (`arXiv:2603.10766v1`) and Upgraded Lower Bound $f^*(k) \ge 4k + 2\lfloor(k-2)/2\rfloor - 1$

## Target Problem & Exact Scope

**Hao Lin, Guanghui Wang, Wenling Zhou, and Yiming Zhou (`arXiv:2603.10766v1`, 2026-03-11, *Extremal problems in uniformly dense hypergraphs and digraphs*, Theorem 1.4 & Section 5 Question 5.1)**:

For digraphs $D, D'$, $D \oplus D'$ retains all internal arcs and adds both opposite arcs between every pair of vertices from distinct parts. An $r$-vertex digraph $D \in \mathcal{F}_r$ iff $\mathrm{ex}(n, D) = 2\,\mathrm{ex}(n, K_r)$ for all $n \ge 1$, and $\mathcal{F}_r^* := \{D \in \mathcal{F}_r : \text{the underlying graph of } D \text{ is } K_r\}$. Theorem 1.4 of `v1` (citing W. G. Brown and F. Harary, 1970) asserted without exception that $D_1 \oplus D_2 \in \mathcal{F}_r^*$ for all $r \ge 6$ and all two-tournament decompositions, implying $f^*(2) \le 6$ in Question 5.1 (indexed as open `posed-1461` on IsItSolved). *(Erratum & scope: An earlier version of this README misattributed the $\vec{C}_3 \oplus \vec{C}_3$ exception to a nonexistent "Brown–Erdos–Simonovits 1978, Theorem C" and wrote "Problem 5.1" instead of Question 5.1; `1.tex` of `2603.10766v1` cites Brown and Harary (1970). This note refutes the unconditioned `v1` formulation and strictly upgrades the Question 5.1 lower bound for all $k \ge 4$.)*

## Main Theorem

1. **Explicit 16-vertex counterexample to `v1` Theorem 1.4 and $f^*(2) \le 6$**: For $D_6 = \vec{C}_3 \oplus \vec{C}_3$ ($r = 6$), three transitive blocks of sizes $(6, 5, 5)$ with full cross-block double arcs contain `0` copies of $D_6$ yet have $|A(H_{16})| = 205 > 204 = 2\,\mathrm{ex}(16, K_6)$ (asymptotic density $5/6 > 4/5$).
2. **Unified transitive-partition lemma**: Letting $d(P)$ be the minimum number of transitive subtournaments partitioning a nonempty tournament $P$ and $s = \sum_i d(P_i)$ (empty parts contribute $0$), $r \le 2s - 2 \implies D \notin \mathcal{F}_r$.
3. **Upgraded Question 5.1 lower bound**: Combining $t = \lfloor (k-2)/2 \rfloor$ copies of Paley $Q_7$ ($d(Q_7) = 3$) with $k - t$ copies of $\vec{C}_3$ yields
   $$f^*(k) \ge 4k + 2\left\lfloor \frac{k-2}{2} \right\rfloor - 1 \qquad (\forall\, k \ge 2).$$
   In particular, for $k = 4$, $D_{16} = \vec{C}_3^{\oplus 3} \oplus Q_7$ ($s = 9$) is avoided by 8 transitive blocks of size 30 on $240$ vertices with $53{,}880 > 53{,}760 = 2\,\mathrm{ex}(240, K_{16})$, proving **$f^*(4) \ge 17 > 15$**.

## Independent Exact Verification

`verify_lin_2603_10766v1_tournament_join.py` verifies $H_{16}$ ($205 > 204$, brute-force `0` copies of $\vec{C}_3 \oplus \vec{C}_3$), $Q_7$ $T_4$-freeness, the $240$-vertex $k=4$ witness ($53{,}880 > 53{,}760$), the general formula for $k = 2 \dots 50$, and 7 physical source-level mutations in both `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_lin_2603_10766v1_tournament_join.py
python -B -S -O verify_lin_2603_10766v1_tournament_join.py
```

## References

1. Hao Lin, Guanghui Wang, Wenling Zhou, and Yiming Zhou, *Extremal problems in uniformly dense hypergraphs and digraphs*, `arXiv:2603.10766v1` (2026-03-11), Theorem 1.4 and Section 5 Question 5.1.
2. William G. Brown and Frank Harary, *Extremal digraphs*, in *Combinatorial Theory and Its Applications, I–III (Balatonfüred, 1969)*, Colloq. Math. Soc. János Bolyai **4**, North-Holland, Amsterdam, 1970, pp. 135–198.

# Eventual period spectra of parallel chip-firing on a digraph

## Abstract

For a finite nonempty digraph, the minimum eventual period attainable with at least a prescribed number of chips has at most one jump. Its final value is the smallest of the maximum entries of the primitive firing vectors of the terminal strongly connected components, with a singleton sink contributing one. This value occurs at every sufficiently large *exact* chip count. In fact the whole set of possible periods stabilizes, generalizing the strongly connected Eulerian theorem of Prisner. It need not become a singleton, even on a simple strongly connected digraph: a six-vertex example realizes both two and four at every total of at least sixteen, refuting the universal high-density gloss that appeared in the first preprint version of Ji, Li, and Wang. The proof constructs a periodic orbit at the primitive lower bound by comparing cumulative firing counts a block of rounds apart. A separate maximum principle bounds periods independently of the chip count.

## 1. Three statements about periods

Write \(a_{uv}\) for the number of arcs from \(u\) to \(v\), \(d_v=\sum_w a_{vw}\), and \(m=\sum_v d_v\). All configurations are nonnegative integer vectors on a finite nonempty vertex set. In each synchronous round, a vertex with at least \(d_v\) chips fires once, sending one chip along every outgoing arc. A zero-outdegree vertex can be counted as firing or as idle: its outgoing transfer is identically zero. A loop, when present, counts once toward the threshold and returns a chip. The results below permit such loops, parallel arcs and disconnected graphs; none of these extensions is needed for the counterexample.

With total \(N\) fixed, conservation and finiteness give a least eventual **state** period \(P\ge1\). Let \(S_N\) be the set of these least periods, over all initial configurations of total \(N\). Ji, Li and Wang [1, §3, immediately before Theorem 3.10] define
\[
 T_c=\min\bigcup_{N\ge c} S_N.
\]
It is neither \(\max S_c\) nor the period of every configuration. Three distinct symbolic readings arise from §5 of the arXiv versions [1, 1a]: (i) eventual constancy of the tail minimum \(T_c(D)\); (ii) exact-total existential realizability \(\exists T\,\forall N\gg 0\,\exists x\text{ of total }N,\ P(x)=T\); and (iii) universal high-density least-period collapse \(\exists T\,\forall N\gg 0\,\forall x\text{ of total }N,\ P(x)=T\). Without a theorem, (i) yields only *arbitrarily large* counts realizing the limiting minimum, not *all sufficiently large* counts. Notably, the first preprint version [1a, p. 16] explicitly appended a universal gloss asserting (iii) after Conjecture 5.1; that extra sentence was removed in `arXiv:2407.15889v2` and `v3` (§5), although `v3` retains the English phrasing "a possible period of any parallel chip-firing game" rather than an unambiguous existential quantifier (verbatim wording comparisons here are verified against public `arXiv:2407.15889v1`–`v3`, while Crossref confirms the journal bibliographic record [1] without claiming inspection of the paywalled publisher body text). We prove (i) and (ii) with the same limiting period \(T=p_*\), and disprove (iii) even if "any" in `v3` is read universally.

The source [1] describes \(E\) as a set of ordered pairs (no repeated arcs), describes degree using other vertices, and does not specify a separate rule for loops. Antiparallel arcs are excluded for *orientations*, not by the general definition of a digraph. There is a wording discrepancy: §2 says “exceeds its out-degree”, but the introductory threshold, the one-chip directed cycles of §3, and the equal-to-threshold firing in §4 implement the weak inequality. We use the operational rule, which is also explicit in Prisner [2, §1]. The authors number round zero *after* the transient and generally assume strong connectivity following Proposition 2.1 unless otherwise indicated. Conjecture 5.1 says “any directed graph”. We treat both choices of scope.

For each terminal strongly connected component \(C\) (no arc from \(C\) to its complement) with positive outdegrees, put \(A=(a_{uv})_{u,v\in C}\), \(D=\operatorname{diag}(d_v)\), \(L=D-A^{\mathsf T}\). Let \(q_C\) be the positive integral generator of \(\ker L\) with relatively prime entries, and let \(p_C=\max_v (q_C)_v\). Indeed \(A^{\mathsf T}D^{-1}\) is irreducible and column-stochastic, so elementary Perron–Frobenius theory gives a one-dimensional positive stationary space. The rationality of \(L\) gives the stated integral normalization upon applying \(D^{-1}\) to the stationary vector. For a singleton of outdegree zero set \(p_C=1\). Write \(p_*=\min_C p_C\).

**Theorem 1.** If a zero-outdegree vertex exists, \(T_c=1\) for every \(c\). Otherwise put \(M=m-|V|\). Then
\[
 T_c=\begin{cases}1,&0\le c\le M,\\p_*,&c>M.\end{cases}
\]
In all cases \(p_*\in S_N\) for every sufficiently large \(N\). In particular both stabilization of the defined quantity and eventual exact-total realizability hold.

**Theorem 2.** For every fixed digraph there are a finite nonempty set \(S_\infty\) and an integer \(N_0\) with \(S_N=S_\infty\) whenever \(N\ge N_0\). Its minimum is \(p_*\). Thus even the maximum at *exactly* \(N\) chips stabilizes, though it is not the quantity defined in [1]. In the strongly connected Eulerian special case, Prisner [2, Theorem 6.1, p. 378] already proved the sharper conclusion \(S_N=\{1\}\) for every \(N>2m-|V|-\delta^-\); in general, however, \(S_\infty\) need not be a singleton.

## 2. Attaining the primitive lower bound

For the moment work on one strongly connected component with no outgoing arcs and \(d_v>0\) throughout. Omit the component subscript from \(q,p\). On a periodic orbit of length \(P\), the vector \(f\) of firing counts over a period satisfies \(Lf=0\), by conservation at each vertex. Thus either the orbit is passive or \(f=kq\) for a positive integer \(k\), and \(P\ge kp\). This balance principle and the primitive lower bound are due to Prisner [2, Proposition 3.1 and Corollary 3.3]. His latter corollary shows that **if** period \(p\) occurs then it persists when a chip is added. The missing existence implication follows as below.

**Lemma 3 (primitive block).** Start with \(x_v=p d_v\) chips at each vertex. The trajectory has least eventual period \(p\), and every vertex with \(q_v=p\) fires in every round of the eventual cycle.

*Proof.* Let \(h_v(t)\) count the firings in the first \(t\) rounds, \(h(0)=0\). The current state is \(x-Lh(t)\). In particular,
\[
 h(t+1)=F_x(h(t)),\qquad
 (F_x(h))_v=\min\left\{h_v+1,\left\lfloor
 \frac{x_v+(A^{\mathsf T}h)_v}{d_v}\right\rfloor\right\}.
\]
On the actual trajectory the second term is at least \(h_v\); the minimum enforces the one-firing-per-round rule. The displayed map is order preserving and \(F_x(h+q)=F_x(h)+q\). Every vertex can pay for the first \(p\) rounds even without incoming chips. Hence \(h(p)=p\mathbf1\ge q\), and iteration yields
\[
 h(t+p)\ge h(t)+q\qquad(t\ge0).
\]
In the periodic regime let \(P\) be the least period. Summing the last inequality over the \(P\) sliding length-\(p\) windows starting at \(t,t+1,\ldots,t+P-1\) counts each round modulo \(P\) exactly \(p\) times (even when \(p>P\)), giving \(p f\ge Pq\), where \(f=kq\). At a vertex with \(q_v=p\), the bound of one firing per round forces equality. It follows that \(pk=P\) and \(pf=Pq\) in every coordinate. Each of the \(P\) nonnegative window excesses is therefore zero. In particular \(h(t+p)-h(t)=q\) at every periodic phase \(t\). As \(Lq=0\), the state repeats after \(p\) rounds. The primitive lower bound \(P\ge p\) gives \(P=p\); the maximizing vertices fire in all \(p\) rounds. ∎

Adding any number of chips at a vertex that fires throughout a cycle leaves the translated state sequence synchronized with the original at every round: all firing decisions, and therefore all increments, agree by induction. Translation is injective and does not shorten the least period. Thus \(p\) is attainable at every exact total \(N\ge p\sum_{v\in C}d_v\). This is not a claim that a large pile at an arbitrary vertex is harmless.

*Proof of Theorem 1.* Depositing every chip at a zero-outdegree vertex is fixed (compare Prisner [2, Corollary 2.3 and Theorem 2.9] for acyclic digraphs and fixed-state classification). In its absence, the greatest size of a totally passive configuration is \(M=\sum_v(d_v-1)\), achieved by filling all vertices to one below threshold. That one configuration witnesses \(T_c=1\) for all \(c\le M\).

On a periodic orbit all vertices outside terminal components are passive [2, Proposition 2.2]. Indeed, for an edge \(u\to v\) leaving its strongly connected component, the set of vertices that can reach \(u\) has no incoming edge and does not contain \(v\); conservation over a period precludes firings across this edge. Balance then propagates zero firing counts backward through the component. When \(N>M\), the orbit cannot be totally passive. Some terminal component consequently has positive firing counts; its counts over the global period give \(P\ge p_C\ge p_*\). Conversely, use Lemma 3 on a terminal component minimizing \(p_C\), keep all other vertices empty, and add surplus chips at a maximizing vertex on the resulting cycle. There are no transfers out of the chosen component. This produces period \(p_*\) at every sufficiently large exact count, hence also the claimed upper bound on the tail minimum at all thresholds. ∎

**Corollary 4.** The additional conjectured equality immediately following [1, Conjecture 5.1] holds for the useful orientations there, where the stated integer cutoffs are precisely the *tail-minimum* threshold \(M+1\) (not asserted to be the first exact total attaining the final spectrum or even \(p_*\); when a useful core has \(p_*=1\) there is no numerical jump). Specifically, for \(K_n\) [1, Theorem 3.10] one has \(M+1=n(n-3)/2+1\); for \(K_{a,a}\) [1, Theorem 3.15] one has \(M+1=a(a-2)+1\); and for the unbalanced \(K_{a,b}\) extension [1, Corollary 3.17] one has \(M+1=ab-a-b+1=(b-a)(a-1)+a(a-2)+1\). The designated cores have a directed cycle through all vertices, and the extra vertices in the unbalanced construction have positive outdegree, so Theorem 1 applies directly. This does not supply the asymptotic upper bounds on extremal periods over *all orientations* in Conjectures 3.8 and 3.13.

## 3. A uniform finite set of periods

We prove Theorem 2 to distinguish genuine nonuniqueness at high density from indefinite oscillation of the maximum. First consider a strongly connected digraph in isolation, or a terminal component in the periodic regime, with all \(d_v>0\), starting at a periodic state \(x\) of total \(N\) and period \(P\) (for a nonterminal principal submatrix, column sums need not vanish). Its average firing vector \(r=f/P\) satisfies \(Lr=0\); allow \(r=0\). The cumulative counts minus \(t r\) are \(P\)-periodic. Floors below are ordinary real floors; their discarded parts belong to \([0,1)\). Whereas Prisner [2, Proposition 4.2 and Corollary 4.3, p. 375] obtained upper bounds depending on the period or activity statistics, the two lemmas below depend solely on the digraph.

**Lemma 5 (saturation).** If no vertex fires every round, then \(N<2m\).

*Proof.* Set \(\beta=N/m\). As \(L\) has rank \(|V|-1\) and zero column sums, solve \(Lw=x-\beta d\) over the reals. Let \(g(t)=h(t)-tr-w\) and \(B=D^{-1}A^{\mathsf T}\). Thus \(Bq=q\). In coordinate \(v\), the next \(g_v\) is the smaller of
\[
 g_v(t)+1-r_v,\qquad (Bg(t))_v+\beta-r_v-\epsilon_v(t),\quad 0\le\epsilon_v(t)<1,
\]
by the cumulative-count formula. Minimize \(g_v(t)/q_v\) over vertices and periodic phases; call the minimum \(b\). At a minimizing successor, the first branch is strictly larger than \(bq_v\), since \(r_v<1\). Nonnegativity of \(B\) gives \((Bg(t))_v\ge bq_v\) in the second branch. Consequently \(\beta\le r_v+\epsilon_v(t)<2\). ∎

**Lemma 6 (bounded nonsaturated part).** On periodic orbits with at least one vertex firing every round, the chip counts at the remaining vertices have a bound depending only on the graph, uniformly over all phases and all totals.

*Proof.* The rate vector is proportional to \(q\), so \(r=q/p\); let \(R=\{v:r_v=1\}\) and \(U=V\setminus R\). If \(U\) is empty the assertion is vacuous. Otherwise let \(D_U\) and \(A_U\) be the principal submatrices, let \(K=D_U-A_U^{\mathsf T}\), and set \(B_U=D_U^{-1}A_U^{\mathsf T}\). The full matrix \(B\) is similar, by diagonal scaling with \(q\), to an irreducible row-stochastic matrix. Its restriction to \(U\) is transient: from each vertex in \(U\) a positive-probability path hits \(R\) within \(|V|\) steps, so all row sums of that power of the restricted stochastic matrix are strictly less than one. Hence \(\sum_{j\ge0}B_U^j\) converges, \(K\) is invertible, and
\(a=(I-B_U)^{-1}\mathbf1>0\) satisfies \(B_Ua=a-\mathbf1\).

Take \(w=K^{-1}x_U\), \(g(t)=h_U(t)-t r_U-w\). Since \(h_R(t)=t\mathbf1\) and \(Lr=0\), the two successor branches on \(U\) are now
\[
 g_v(t)+1-r_v,\qquad (B_Ug(t))_v-r_v-\epsilon_v(t).
\]
Write \(b_-,b_+\) for the minimum and maximum of \(g_v(t)/a_v\) over all phases and \(v\in U\). At a maximizing successor we always have
\(b_+a_v\le b_+(a_v-1)-r_v\), whence \(b_+\le0\). At a minimizing successor the first branch cannot realize the minimum because \(r_v<1\). Thus
\(b_-a_v\ge b_-(a_v-1)-r_v-\epsilon_v(t)\), giving \(b_->-2\). Finally the actual chip vector at time \(t\) on \(U\) is exactly \(-K g(t)\). Since \(-2a_v<g_v(t)\le0\), it lies coordinatewise between zero and \(2d_va_v\). All bounds are independent of \(N\). ∎

*Proof of Theorem 2.* In a strong component, orbits without an always-firing vertex have bounded total by Lemma 5, so their periods are bounded. Otherwise the vertices of \(R\) provide constant input to \(U\); the latter evolves autonomously on a bounded finite set by Lemma 6. If its state returns after \(s\) rounds, the firing activity word (and hence the increments on \(R\)) repeats in \(s\)-blocks; their net vector per block must be zero since the full orbit is periodic, so \(s\) is also a return time of the full state (the same activity-return lift appears in Prisner [2, Lemma 2.8, p. 371]). When \(U\) is empty all vertices fire every round, and periodicity forces a fixed state. This proves a uniform bound on all periods in a strong component. A singleton sink is fixed. On an arbitrary digraph the nonterminal coordinates are constant on a periodic orbit, and the terminal components evolve independently. The least common multiple of their periods is the global period, so a finite graph-dependent bound \(P_D\) exists.

Let \(H=(P_D+1)\max(1,\max_v d_v)\). For every \(N\ge N_1:=|V|H\), any periodic phase of any orbit has some vertex holding at least \(H\) chips. It cannot run below its threshold during that whole period, losing at most \(d_v\) per round (if \(d_v=0\), extra chips do not affect any transfer). Permanently adding one chip there translates the full orbit without changing its least period. Therefore \(S_N\subseteq S_{N+1}\) holds explicitly for all \(N\ge N_1\). Since this is an increasing chain of subsets of the finite universe \(\{1,\ldots,P_D\}\), it can have at most \(P_D-1\) strict inclusions; beyond some finite index \(N_0\ge N_1\) (not located explicitly by this pigeonhole argument) no further addition occurs and \(S_N=S_\infty\) is constant. Its minimum is given by Theorem 1. ∎

## 4. Two clocks at the same arbitrarily large total

Let \(u_0,u_1,u_2,u_3\) form a directed cycle in that order. Add vertices \(a,b\) and arcs \(u_i\to a,b\) for each \(i\), together with \(a\to u_0,u_1\) and \(b\to u_2,u_3\). This is a simple, strongly connected, loopless digraph. If \(a,b\) fire continuously, each ring vertex receives one chip from its feeder at every round. Its update is
\[
 x_i'=x_i+1+\mathbf1_{\{x_{i-1}\ge3\}}-3\mathbf1_{\{x_i\ge3\}} .
\]
The word \((2,4,2,4)\) rotates by one place at each step, giving least period two. So does \((1,3,4,2)\), with least period four. In both words exactly two ring vertices fire each round, so each feeder receives exactly the two chips it sends. Giving both feeders at least two chips makes their stipulated behavior legal and their balances constant. The base totals are sixteen and fourteen; for every \(N\ge16\) put the surplus on either feeder. Thus the universal assertion in the first preprint version [1a, p. 16] that *every* sufficiently large game shares one prescribed least period is false even under strong connectivity; this refutes that historical gloss without contradicting the tail-minimum (i) or exact-count existential (ii) readings of Conjecture 5.1 in `arXiv:2407.15889v3` [1], while also ruling out a literal universal reading of "any" in `v3` §5. A common nonminimal return time would be a different assertion.

## 5. Finite checks

Direct decomposition of the finite configuration graph gives these sample spectra. Entries run from exact total zero upward; repetitions at the end of a displayed interval are *observations*, not the proof of stabilization.

| Digraph | Exact totals | Observed least periods |
|---|---:|---|
| Directed 2-cycle | 0–12 | \(\{1\},\{2\}\), then \(\{1\}\) |
| \(0\to1,2;\ 1\to0;\ 2\to1\) | 0–12 | \(\{1\},\{1\},\{3\}\), then \(\{2\}\) |
| Source \(0\to1,2\), sink \(1\), \(2\leftrightarrow3\) | 0–12 | \(\{1\}\), then \(\{1,2\}\) |
| Four-vertex tournament (forward consecutive pairs, all other edges backward) | 0–12 | \(\{1\}\) through 2; then \(\{7\},\{5\}\), then \(\{4\}\) |
| Analogous five-vertex tournament | 0–12 | \(\{1\}\) through 5; then \(\{21\},\{18\}\), then \(\{17\}\) |
| Four-cycle and triangle sharing one vertex | 0–12 | \(\{1\},\{1\},\{4\},\{3\},\{2,4\},\{3\},\{4\}\), then \(\{1\}\) |
| Six-vertex graph of §4 | 14–18 | \(\{2,3,4,5,7\},\{2,4,7\},\{2,4\},\{2,4\},\{2,4\}\) |

The companion verifiers cover all labelled loopless digraphs on two and three vertices at totals 0–6, the full spectra in the seven displayed examples (totals 0–12 for the first six and 0–18 for the last), Tarjan terminal-component decomposition with exact rational nullspace computation, direct rational matrix-potential verification of Lemma 6, and the Eulerian collapse of Prisner's Theorem 6.1. They do not purport to enumerate all digraphs of orders four through six.

## References

1. D. Ji, M. Li and D. Wang, *Periods and Atomic Firing Sequences of Parallel Chip-Firing Games on Directed Graphs*, Annals of Combinatorics **29**(4) (2025), 1155–1175, DOI `10.1007/s00026-025-00760-3` (bibliographic record via Crossref); verbatim text audited from [arXiv version 3](https://arxiv.org/abs/2407.15889v3) (8 April 2025) and [arXiv version 2](https://arxiv.org/abs/2407.15889v2).
1a. D. Ji, M. Li and D. Wang, *Parallel Chip-Firing Games on Directed Graphs*, [arXiv:2407.15889v1](https://arxiv.org/abs/2407.15889v1) (21 July 2024), p. 16 (initial preprint title and text containing the explicit universal high-density gloss removed in `arXiv:2407.15889v2` and `v3`).
2. E. Prisner, *Parallel Chip Firing on Digraphs*, Complex Systems **8** (1994), 367–383. [Original article](https://content.wolfram.com/sites/13/2018/02/08-5-5.pdf). Contains the nonterminal passivity reduction (Prop. 2.2), acyclic and fixed-state results (Cor. 2.3, Thm. 2.9), activity-word period lift (Lem. 2.8), primitive firing-vector lower bound and conditional persistence (Prop. 3.1, Cor. 3.3), activity/period-dependent bounds (Prop. 4.2, Cor. 4.3), and the strongly connected Eulerian high-count theorem \(S_N=\{1\}\) for \(N>2m-n-\delta^-\) (Thm. 6.1).

# Two-sided persistence on a path: the first disconnected fibers and a constructive repair

## Abstract

The ordinary, relative, and essential pairs of an interval signal do not determine its orbit under the persistence transpositions and reversal of Blake and Khasawneh. For a word of distinct alternating critical values, the first failure occurs at length seven: an eight-word fiber splits into two orbits of four, and explicit sealed extensions produce disconnected fibers at every larger length. In natural relaxations of the domain, allowing equal critical levels lowers the threshold to five, while retaining arbitrary regular samples lowers it to four (fixed sample multiset) or three (unrestricted samples). We give a complete, effective orbit invariant obtained by finite Knuth–Bendix completion of five-letter relations, and an interval-tree recursion that counts realizations directly from both filtrations and supplies explicit adjacent-production pivots connecting every fiber. We also specify exactly which counting and connectivity statements survive when raw samples, rather than only extrema, are retained.

## 1. Signals and conventions

Write a signal on the fixed path $I_n=\{1,\dots,n\}$ as $w=w_1\cdots w_n$, with edges connecting consecutive samples (equivalently, piecewise-linear interpolation on the interval). We follow the interval extended persistence diagram of Blake and Khasawneh [1] (`Signals_Paper.tex`, lines 175, 183–189, 235–240, 249–251, 260–262, 436–445, 480–493, 889–900, 967–970, and Appendix A lines 1462–1478).

To distinguish explicit definitions in [1] from immediate consequences of their conventions:
- In the increasing sublevel sweep (`Signals_Paper.tex`, lines 235–240, 249–251), each local minimum births a component, and at an interior merging maximum $q$ the younger (higher-born) component dies, recording an ordinary pair $(p,q)$ with $p<q$; this yields the finite ordinary multiset $O$.
- In the descending superlevel sweep (`lines 260–262, 436–445, 1462–1478`), repeating the sublevel sweep on $-w$ and negating **both** coordinates (without interchanging them) yields the finite relative pairs $R$, with birth exceeding death (one surviving global peak is omitted).
- The essential part is the singleton $E=(\min w,\max w)$, and the full diagram is $D=(O,R,E)$ (`\dgm(f) := \ord(f) \sqcup \rel(f) \sqcup \ess(f)`).
- While [1] does not set up a separate theory of "ephemeral pairs" in those lines, strictly positive lifespan for finite bars in $O$ and $R$ follows from their strict half-plane feature convention, whereas the diagonal essential point $(c,c)$ for a constant word follows directly from their interval essential formula $(\min w,\max w)$.

A *reduced word* consists only of its successive extrema (including both endpoints): coalesce consecutive equal samples, then delete interiors of strictly monotone runs. A constant word reduces to one letter; a nonconstant reduced word alternates strictly between local minima and maxima. It is *separating* (generic) if all critical values are distinct; equal nonadjacent extrema are permitted when separation is not assumed. Reduction preserves $D=(O,R,E)$ because repeated values and regular interior points neither alter component connectivity nor change extremum birth heights (see also Lemma 3 below).

On a reduced word, the persistence transposition of [1, `prop:Swap`, lines 889–900] at $2\le i\le n-3$ exchanges $w_i$ and $w_{i+2}$ while fixing all other entries. On the five-letter factor $a\,b\,c\,d\,e$, its condition and action are exactly
$$a\,b\,c\,d\,e \longleftrightarrow a\,d\,c\,b\,e,\qquad \max(b,d) < c < \min(a,e) \quad\text{or}\quad \min(b,d) > c > \max(a,e). \tag{1}$$
The flank inequalities are **strict**; endpoints cannot be swapped, and reversal $J$ reflects the whole word $i\mapsto n+1-i$ (conjugating (1) to its reflected instance). Move (1) preserves reducedness, ordered endpoint values, and the full two-sided ported summary of §3 (hence $D$ in any ambient context).

*Remark on raw samples.* The conditional clauses of `prop:Swap` in [1, lines 889–900] specify tests when the middle entry is a local maximum or minimum, and its proof assumes alternating extrema. Taken as vacuous implications at a regular sample, they would permit $12345\mapsto 14325$, changing the diagram from $O=R=\emptyset$ to $O=\{(2,4)\}, R=\{(4,2)\}$. Below we use the sound extremum-window guard (1); §6 also explains how to classify the literal reading explicitly. Our principal counterexamples involve no vacuous guards.

## 2. Sharp obstructions

**Theorem 1.** *Blake and Khasawneh's preimage conjecture [1, `conj:Pers_Diag_Preimage`, lines 967–970] is false even on generic alternating extremum words, where the first disconnected fiber occurs at length $7$. For the original conjecture and three natural model extensions at fixed grid length, the exact minimal thresholds are:*

| Model domain | First length | Obstruction |
|---|---:|---|
| Reduced, separating extrema (original generic setting of [1]) | 7 | Same complete extended diagram, two nontrivial orbits ($4+4$) |
| Extended model: reduced, equal nonadjacent extrema allowed | 5 | A tie blocks the strict flank inequality |
| Extended model: all raw samples, fixed sample multiset | 4 | A regular sample can sit on either side of a peak |
| Extended model: all raw real samples, unrestricted multiset | 3 | A regular sample is invisible to the diagram |

*Each failure persists at every larger length in its row. (The bottom three rows record sharp thresholds for natural relaxations beyond the generic setting rather than four separate conjectures posed by [1].)*

*Proof, separating case ($n=7$).* Take
$$f=(1,4,3,6,5,7,2),\qquad h=(1,6,5,7,3,4,2).$$
Both have $O=\{(2,7),(3,4),(5,6)\}$, $R=\{(4,3),(6,5)\}$, and $E=(1,7)$. In any separating reduced word, every interior extremum appears twice across the coordinates of $O\sqcup R\sqcup E$ while boundary extrema appear once, fixing the endpoint set $\{1,2\}$. Orienting with $1$ on the left leaves interior valleys $3$ and $5$: if ordered $(3,5)$, peak $4$ cannot neighbor $5$ and must come first; if ordered $(5,3)$, peak $4$ must come last; the remaining peaks $6,7$ may appear in either order. This gives four oriented words paired by $J$ with their four reversals. Testing all three five-letter windows on every member shows that only $6\leftrightarrow 7$ across $5$ is legal. Thus the eight-word fiber splits into two orbits of size $4$:
$$\{1436572,\ 1437562,\ 2657341,\ 2756341\}\quad\text{and}\quad\{1657342,\ 1756342,\ 2436571,\ 2437561\}.$$

*Proof, tied case ($n=5$).* Take $u=(1,4,2,3,2)$ and $v=(1,3,2,4,2)$, both with $O=\{(2,3),(2,4)\}$, $R=\{(3,2)\}$, and $E=(1,4)$. The only five-window has center $2$ equal to its right flank $2$, violating strictness in (1). Thus $\{14232,23241\}$ and $\{13242,24231\}$ are distinct orbits.

*Sealed infinite extensions ($t\ge 1$).* In either witness, the oriented last height is $2$ and the penultimate peak is at least $3$. For any $t\ge 1$, put $s=2t+6$, multiply all prefix values by $s$, and append for $j=1,\dots,t$:
$$z_j = \begin{cases} 3s - j & \text{if } j \text{ is odd},\\ 2s + j & \text{if } j \text{ is even}. \end{cases} \tag{2}$$
All appended values lie strictly in $(2s,3s)$ with strictly decreasing peaks, strictly increasing valleys, and every tail peak above every tail valley, preserving separation when the prefix is separating. Upward, below $3s$ the tail belongs to the surviving terminal birth $2s$, adding exactly the ordinary pairs $(z_{2r},z_{2r-1})$ ($1\le 2r\le t$); downward, the tail is isolated above $2s$, adding exactly the relative pairs $(z_{2r+1},z_{2r})$ ($1\le 2r+1\le t$, including $z_1$ dying at $2s$ against an older peak $\ge 3s$), leaving $E$ unchanged (simultaneous old deaths at $2s$ preserve all multiplicities). At the junction and throughout the tail, $z_1<3s$, the terminal valley $2s$ is below its right flank valley, tail peaks strictly decrease, and tail valleys strictly increase; hence no move (1) acts across the junction or inside the tail. Any sequence connecting the two extended words conjugates all reversals to the end, forcing an even count of reversals by distinct fixed endpoints, and therefore restricts to a forbidden connection of the prefixes.

*Raw-sample cases.* For unrestricted raw samples at $n=3$, $(0,1,4)$ and $(0,2,4)$ share only $E=(0,4)$ while permutations preserve value multisets (extend by any common strictly increasing tail); at $n\le 2$, $(\min,\max)$ fixes the word up to reversal. For fixed sample multiset at $n=4$, $(2,3,4,1)$ and $(2,4,3,1)$ both reduce to $(2,4,1)$ (pad with copies of terminal $1$ for $n>4$): every transposition preserves odd-position and even-position multisets separately, distinct endpoints force an even number of reversals, and their odd-position multisets $\{2,4\}\neq\{2,3\}$ disagree. At $n=3$, any monotone or adjacent-equal word with fixed multiset is unique up to reversal, and a strict middle peak/valley is fixed by the nonessential bar.

*Finite minimality certificate.* Enumerating all alternating permutations of $\{1,\dots,n\}$ ($n\le 7$) and all alternating surjections onto $\{1,\dots,k\}$ ($1\le k\le n\le 5$), grouping by exact $D=(O,R,E)$, and computing orbits under (1) and $J$ yields exact counts `(diagrams, disconnected diagrams)`:

| $n$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Separating alternators | (1, 0) | (1, 0) | (2, 0) | (5, 0) | (14, 0) | (43, 0) | (142, 6) |
| Ties allowed (onto rank) | (1, 0) | (1, 0) | (4, 0) | (11, 0) | (50, 2) | — | — |

In the executable sweep (implemented in `verify_extended_persistence_preimage.py`), path vertices are admitted in order of `(height, position)`; each admitted neighbor is unioned while retaining the lower component birth height, and the losing (higher) birth together with the current merge level is recorded precisely when **the losing component's birth is strictly smaller than the current merge level** (equivalently, a candidate pair is discarded precisely when the losing component's birth equals the merge level—not merely when the processed edge has equal endpoints or when two merging components share a birth height: for instance, in `1,3,3,2` joining the equal-height edge `(3,3)` can record the positive bar `(2,3)`, and in `1,3,1` two equal births still yield the positive bar `(1,3)`). Repeating on $-w$ and negating both coordinates produces $R$. Because every finite critical order type has a unique order-preserving onto rank labeling, this exhaustive finite census proves minimality. $\square$

## 3. Reading the diagram with two colors

Let $A=\{1,\dots,m\}$ be a finite ordered alphabet covering all sample levels under consideration, with cut $0$ below $1$. For $0\le i\le j\le m$, replace letters $\le i$ by $L$, letters $>j$ by $H$, and erase letters in $(i,j]$. Record the colors of the first and last surviving letters (the *ports*) and the counts of monochrome $L$-runs and $H$-runs (an empty projection has empty ports and zero counts). Let $S(w)$ denote the array of ported summaries over all $0\le i\le j\le m$, and $C(S)$ the array of counts without ports.

**Lemma 2 (composition).** *There is an associative monoid product $S(uv)=S(u)\star S(v)$: at each cut $(i,j)$, an empty side acts as identity; otherwise keep the outer ports, sum both run counts, and subtract $1$ from the common color's count precisely when the touching inner ports agree.*

*Proof.* Concatenating two projections merges at most the final run on the left with the initial run on the right. Associativity follows from word concatenation. $\square$

**Lemma 3 (two-direction rank test).** *For nonempty words on a common alphabet $A$, their complete extended diagrams agree if and only if $C(S)$ agrees. For $D=(O,R,(m_0,M_0))$, the low-run and high-run counts at $(i,j)$ are*
$$A_{ij} = \mathbf{1}_{m_0\le i} + \#\{(u,v)\in O : u\le i,\ v>j\},\qquad B_{ij} = \mathbf{1}_{M_0>j} + \#\{(u,v)\in R : u>j,\ v\le i\}. \tag{3}$$

*Remark on precursors.* For continuous interval functions with prescribed endpoint side conditions, Baryshnikov [2, §2.4, Definition 2.8 and Lemma 2.9] already relates the ordinary one-direction quadrant count at regular cuts to alternating level crossings (with an endpoint-straddling convention that requires adjustment at critical cuts here); recovering bar multiplicities from persistent rank functions by Möbius/rectangular differencing is classical (cf. Patel [3]). Lemma 3 adapts this two-level statistic simultaneously to both sublevel and superlevel filtrations on arbitrary finite words (including ties and arbitrary endpoints) and couples it with the ported concatenation monoid of Lemma 2.

*Proof.* An $L$-run is a connected component of $\{x:w_x\le j\}$ intersecting $\{x:w_x\le i\}$, since $H$-letters separate components and erased letters cannot disconnect them; its elder birth is $\le i$, so every surviving finite bar $(u,v)\in O$ with $u\le i<j<v$ contributes $1$, plus $1$ for the global minimum once $m_0\le i$. Symmetrically, an $H$-run is a component of $\{x:w_x>i\}$ containing a point $>j$, giving $B_{ij}$ (with one permanent global peak whenever $M_0>j$). Conversely, $m_0$ is the least $i$ with $A_{ii}>0$ and $M_0$ is one plus the largest $j$ with $B_{jj}>0$. For $1\le u<v\le m$, the multiplicity of $(u,v)\in O$ is $(A_{u,v-1}-A_{u,v})-(A_{u-1,v-1}-A_{u-1,v})$, and for $1\le v<u\le m$, the multiplicity of $(u,v)\in R$ is $(B_{v,u-1}-B_{v,u})-(B_{v-1,u-1}-B_{v-1,u})$, where the one-variable permanent indicators cancel identically. $\square$

## 4. Exact count and interval-tree repair

**Theorem 4 (counting and generation).** *Fix a nonempty finite multiset $M$ of ordered sample heights. Formulas (3)–(5) compute the exact cardinality of the fiber $\mathcal F_M(D)$ of all words with content $M$ and extended diagram $D$, and yield an explicit deterministic family of adjacent-production pivots on balanced interval trees that connects $\mathcal F_M(D)$ without invoking a connectivity oracle or enumerating transpositions.*

Write $T(M,s)$ for the number of words with multiset content $M$ and ported summary $s$. For $|M|=1$, $T(M,s)=1$ at the singleton's summary and $0$ elsewhere. For $n=|M|>1$ and $\ell=\lfloor n/2\rfloor$,
$$T(M,s)=\sum_{\substack{P+Q=M,\ |P|=\ell\\ a\star b=s}} T(P,a)\,T(Q,b), \tag{4}$$
summing once per distinct submultiset $P$ of $M$, and with $c(D)$ given by (3),
$$|\mathcal F_M(D)| = \sum_{s:\ C(s)=c(D)} T(M,s). \tag{5}$$

*Proof and construction.* Splitting positions at $\ell$ assigns every word a unique balanced binary parse with production $(P,a;Q,b)$, proving (4) inductively and (5) by Lemma 3 without distinctness assumptions. In the same recursion, assign each positive state $(M,s)$ its canonical word $K(M,s)$, defined as the lexicographically least concatenation $K(P,a)K(Q,b)$ over valid productions, and order productions by these concatenations (strictly without ties, since splitting at $\ell$ recovers $(P,a;Q,b)$). At the root only, pool all productions with $C(a\star b)=c(D)$ before ordering.

An allowed *pivot* at a node changes between two **consecutive** productions in that order, **only when both current children equal their canonical words**, replacing their concatenation with the adjacent production's canonical children. Interior pivots preserve $(M,s)$ and hence every ambient diagram; root pivots preserve $C(s)=c(D)$. Inductively normalizing both children and walking along consecutive pivots reduces every realization in $\mathcal F_M(D)$ to the unique least realization; reversing paths connects the entire fiber. When $|M|$ equals the reduced extremum count $k$ of $D$ (§6), every intermediate realization is automatically reduced. (Note that pivots are nonlocal tree rewrites, not bounded-radius geometric swaps.) $\square$

**Minimal augmentation.** In a finite fiber with $c$ original BK components, exactly $c-1$ individual undirected edges are necessary and sufficient to connect the fiber: sorting all admissible pivot edges lexicographically by endpoint pair and accepting each edge joining distinct §5 components yields a canonical spanning tree.

## 5. A complete invariant for the original components

Fix a finite alphabet $A$ and length bound $N$. Orient all nonidentity instances of (1) on $A$ from lexicographically larger five-letter factor to smaller, and apply classical Knuth–Bendix critical-pair completion [4] truncated at host length $N$:
1. For every overlapping or contained pair of left-hand sides forming a host of length $\le N$, apply both one-step rules and reduce both outputs to irreducibles under a fixed deterministic strategy.
2. Whenever the two irreducibles differ, add the rule from the lexicographically larger to the smaller and recheck overlaps until every critical fork of length $\le N$ joins.

**Theorem 5 (normal forms).** *The length-$N$ completion terminates and assigns a unique normal form $\nu(w)$ to every word of length $\le N$. For reduced words of length $\le N$,*
$$I(w)=\min\{\nu(w),\ \nu(Jw)\} \tag{6}$$
*is a complete invariant of the original persistence-transposition plus reversal orbit.*

*Proof.* Every rule preserves length and strictly decreases lexicographic order in any context; each added rule has a previously irreducible left-hand side of length $\le N$, ensuring termination. Soundness follows from common hosts; local confluence at saturation holds because disjoint redexes commute while overlapping/contained redexes join in context without increasing length. Well-founded induction on lexicographic order gives unique normal forms $\nu(w)$, equal to the least word in each local-move class. Because every elementary move (1) preserves reducedness in both directions, completing over the full alphabet introduces no spurious paths on reduced words. Conjugating local moves by $J$ yields (6). $\square$

For length $N=7$ over $7$ letters, completion starts from $154$ length-$5$ rules, adds $147$ length-$6$ rules (e.g. $153426$ creates the fork $143526$ vs. $152436$, forcing $152436\to 143526$), requires $0$ length-$7$ rules, and saturates all $2,205$ critical overlaps (this establishes completeness through length $7$, without claiming that length-$6$ rules suffice for $N\ge 8$). Pairing local orbits under $J$ gives the exact component count $(Z+F)/2$, where $Z$ counts words accepted by (5) avoiding all forbidden left-hand sides (trackable during (4) via the standard suffix-transition automaton storing transitions from every entry state) and $F$ counts fixed local orbits $\nu(Jv)=v$.

## 6. Raw samples, repeated levels and varying lengths

For a nonconstant reduced word with $l$ valleys and $p$ peaks (including endpoints by their one-sided type), $|O|=l-1$ and $|R|=p-1$. The valley multiset is the birth multiset of $O$ plus one global minimum, and the peak multiset is the birth multiset of $R$ plus one global maximum; thus $D$ determines both the reduced length $k=|O|+|R|+2$ and the exact reduced multiset (for a constant diagram, $k=1$).

On a fixed raw grid length $n$: the fiber is empty for $n<k$; equals (5) for $n=k$; and has cardinality continuum for $n>k$ when $D$ is nonconstant (one strict intermediate sample on any nonconstant edge plus endpoint duplicates; a constant diagram has one word per $n$). Over a finite alphabet or fixed multiset, summing (5) gives the exact count, and (6) classifies components under the sound guard (1). If the literal implication reading of `prop:Swap` is adopted on raw words, one may classify induced-fiber components within each fixed-content stratum via the nullspace projection $\lim_{t\to 0^+} t(tI+L)^{-1}$ of the induced graph Laplacian $L=\sum(e_u-e_v)(e_u-e_v)^T$ (entries $1/|C|$ on each component $C$).

To connect arbitrary real raw realizations at fixed $n$, adjoin *redundant-slot transfers* (deleting a duplicate or interior monotone sample and reinserting a redundant sample on any monotone edge or as a duplicate) to move all $n-k$ redundant slots into a terminal pad copying the final value, apply Theorem 4 to the reduced core while updating all terminal pad copies after each pivot (*padded pivot*), and reverse the transfers. For varying lengths, adjoin single redundant-sample insertion/deletion.

## 7. Relation to known inverse theorems

Curry [5, Thm. 4.8, Cor. 5.5, Thm. 6.12] enumerates merge trees, chiral merge trees, and graph-equivalence classes of Morse-like interval functions for a single **sublevel** barcode ($2^{b-1}\prod_{j=2}^b\mu_B(I_j)$), without a second descending filtration or move set (1). Cyranka–Mischaikow–Weibel [6, Thm. 1.3] show that ordinary degree-$0$ persistence preimages in real sample space are finite unions of disjoint contractible polytope unions (topological components rather than fixed-content discrete swap orbits). Catanzaro et al. [7] study equivalences and fundamental moves on spheres. Baryshnikov [2, §§2.4, 5.1] relates alternating level crossings to ordinary two-level bar counts (Definition 2.8 and Lemma 2.9, a direct precursor to the one-direction statistic in Lemma 3) and studies chiral couplings in time series; Belton and Essl [8] analyze opposing sublevel/superlevel filtrations on finite domains. None of these resolves the extended-diagram preimage conjecture under the local persistence transpositions and reversal of Blake and Khasawneh [1, §5.3]. All finite censuses, sealed-tail checks, DP counts, pivot normalizations, and Knuth–Bendix completions through length $7$ are independently reproducible via the companion pure-integer script `verify_extended_persistence_preimage.py`.

## References

[1] B. Blake and F. A. Khasawneh, *Extended persistence of one-dimensional signals and permutation equivalence*, [arXiv:2610.31391v1](https://arxiv.org/abs/2610.31391v1), 2026 (`Signals_Paper.tex`, §5.3, `prop:Swap`, `conj:Pers_Diag_Preimage`).

[2] Y. Baryshnikov, *Time Series, Persistent Homology and Chirality*, preprint, December 2022 ([PDF](https://ymb.web.illinois.edu/wp-content/uploads/2022/12/r.pdf)), §§2.4 (Def. 2.8, Lem. 2.9), 5.1.

[3] A. Patel, *Generalized persistence diagrams*, J. Appl. Comput. Topol. **1** (2018), 397–419 ([arXiv:1601.03107](https://arxiv.org/abs/1601.03107)).

[4] D. E. Knuth and P. B. Bendix, *Simple word problems in universal algebras*, in *Computational Problems in Abstract Algebra*, Pergamon Press, 1970, pp. 263–297.

[5] J. Curry, *The fiber of the persistence map for functions on the interval*, J. Appl. Comput. Topol. **2** (2018), 301–321 ([arXiv:1706.06059](https://arxiv.org/abs/1706.06059)).

[6] J. Cyranka, K. Mischaikow, and C. Weibel, *Contractibility of a persistence map preimage*, J. Appl. Comput. Topol. **4** (2020), 509–523 ([arXiv:1810.12447](https://arxiv.org/abs/1810.12447)).

[7] M. J. Catanzaro, J. M. Curry, B. T. Fasy, J. Lazovskis, G. Malen, H. Riess, B. Wang, and M. Zabka, *Moduli spaces of Morse functions for persistence*, J. Appl. Comput. Topol. **4** (2020), 353–385 ([arXiv:1909.10623](https://arxiv.org/abs/1909.10623)).

[8] R. Belton and F. Essl, *Opposing filtrations and extended persistence on finite domains*, [arXiv:2501.17794v2](https://arxiv.org/abs/2501.17794v2), 2025.

# A unit rank for minimal droops, and why pattern embeddings fail

**Abstract.** A single insertion into a permutation can turn the four-leaf star of reduced bumpless pipe dreams into a tree of maximum degree three. Thus classical pattern containment does not preserve even ordinary subgraphs of the minimal-droop graph, even though vertex-count monotonicity holds unconditionally. A different family contains arbitrarily many occurrences of 2413 while keeping only a single edge. In contrast, the bipartiteness question has a positive answer in every order: subtracting a northwest flux from the coordinate sum at each blank gives a potential that decreases by exactly one under every minimal droop. Its normalization gives the graph distance from the Rothe tiling. We address the two questions of Problem 4.1 and the bipartiteness clause of Problem 4.2 in §4.3 of [1, v1, p. 18]. We do not determine the diameter.

## 1. The local rule

Coordinates start at one and increase down and to the right. A pipe enters from the south and leaves to the east; the labels at the south boundary are the column indices, and reading exits from top to bottom gives the permutation. A *reduced* tiling has no pair of pipes crossing twice. Write `.` for a blank, `r` for the elbow south-to-east, `j` for west-to-north, `H,V` for straight pipes, and `+` for a crossing. The Rothe tiling of a permutation $v$ has its only elbows at $(i,v(i))$, with straight lines drawn east and south from them. We use undirected simple graphs; an ordinary subgraph embedding need not preserve nonadjacency.

Here is the exact form of the min-droop in [1, Def. 2.1, Props. 2.2 and 2.4, §§2.3–2.5; Def. 2.6]. Throughout, the prohibitions on other turns or blanks apply strictly *inside* the active rectangle, and the corner indices in the opening line of [1, §2.5] are normalized in accordance with its proof so that opposite corners are $(a,c)$ and $(b,d)$ on $[a,b]\times[c,d]$ ($a<b$, $c<d$). The northwest corner is `r`, the northeast is `H` or `j`, the southwest is `V` or `j`, and the southeast is blank. Every noncorner top or left boundary tile is `+`, every noncorner bottom tile is `V`, every noncorner right tile is `H`, and every strict interior tile is `+`. Indeed, the active-rectangle rule prohibits other turns inside the rectangle for a droop. Its bottom and right edges have no other blanks for a *minimal* droop, so a vertical through each interior column and a horizontal through each interior row traverse the rectangle. The converse follows by rerouting the northwest pipe along the bottom and right instead of the left and top. At the northeast corner `H,j` become `r,V`, respectively; at the southwest corner `V,j` become `r,H`; the northwest and southeast become `.,j`. The changed open boundaries lose or gain the moving strand; the interior is unchanged. This description also covers adjacent rows or columns (empty open boundaries). In particular, for each possible northwest `r`, only the **first noncrossing tile to its right and the first noncrossing tile below it** can be the other two corners. Orient such an edge from before to after.

Reducedness is automatically preserved by every such local move without any extra global double-crossing check. Denote the moving pipe by $p$. In each strict intermediate column $j \in (c,d)$, the unturned vertical strand crossing $p$ at the top boundary tile $(a,j)$ is the very same labelled strand that now crosses $p$ at the bottom boundary tile $(b,j)$. In each strict intermediate row $i \in (a,b)$, the unturned horizontal strand crossing $p$ at the left boundary tile $(i,c)$ is the very same labelled strand that now crosses $p$ at the right boundary tile $(i,d)$. Corners carry turns, straight tiles, or blanks and never transverse crossings, while every crossing strictly inside or outside the rectangle is untouched. Hence the multiset of unordered crossing pairs of labelled pipes is preserved identically, so no pair of pipes can cross a second time.

Every reduced tiling is reachable from the Rothe tiling by *forward* droops [2, Prop. 5.3], hence by forward min-droops [1, Lemma 2.5]. This standard fact suffices for the compact finite certificates below. For an independent verification not using reachability, see §5.

## 2. A distance formula and a two-colouring

For a tiling $B$, let $E_B(i,j)$ be the indicator of a pipe crossing the east side of tile $(i,j)$, and $S_B(i,j)$ the indicator on its south side. Put
$$
P_B(i,j)=\sum_{t=1}^i E_B(t,j),\qquad
F(B)=\sum_{B(i,j)=\text{blank}}\big(i+j-P_B(i,j)\big).
$$
The flux $P$ is the familiar northwest corner sum of the associated alternating sign matrix (place $+1$ at each `r` and $-1$ at each `j`; compare [5, §2]). The specific statistic here sums its coordinate-corrected value **only at blanks**. No properties of an ASM order are needed.

**Theorem 1.** If $B\to B'$ is a min-droop, $F(B')=F(B)-1$. Consequently $F\bmod 2$ properly colours $H_w$ for every $w$. More precisely, if $B_0$ is the Rothe tiling then $d_{H_w}(B_0,B)=F(B_0)-F(B)$.

*Proof.* With zero boundary values at row or column zero, conservation of flow in the first $i$ tiles of column $j$ gives
$$
P_B(i,j)-P_B(i,j-1)=S_B(i,j),\qquad
P_B(i,j)-P_B(i-1,j)=E_B(i,j).
$$
Fix the rectangle of the move. Along the top from column $c+1$ through $d$, the south-side indicators are $1$ at each interior column and $0$ at the northeast corner (of either allowed type). Down the right side from $a+1$ to $b$, the east-side indicators are $1$ at each interior row and $0$ at the blank southeast corner. Hence
$$
P_B(b,d)-P_B(a,c)=(d-c-1)+(b-a-1).
$$
For each column $j=c,\ldots,d-1$ precisely one east-going segment is moved from row $a$ to row $b$. In all other columns the east-side indicators are unchanged, including column $d$ for both northeast corner types. Taking the row prefix, we get the full update
$$
P_{B'}(i,j)=P_B(i,j)-\mathbf1_{\{a\le i<b,\ c\le j<d\}}.
$$
In particular $P_B(b,d)-P_{B'}(a,c)=(d-c)+(b-a)-1$. The only old blank in the closed rectangle is $(b,d)$; the only new one there is $(a,c)$. All other blanks and their fluxes are unchanged. Subtracting the contribution at the new corner from that at the old corner now gives precisely $1$, as required. Any path from $B_0$ to $B$ has length at least the potential difference; a forward path exists and realizes equality. ∎

Thus forward reachability has a rank $F(B_0)-F(B)$; its cover graph is exactly $H_w$, because every generator increments the rank by one and any forward chain of length at least two has an intermediate element. This does not imply a lattice, or that all maximal chains ending at *different* sinks have equal length.

## 3. Failure after a single insertion

**Theorem 2.** Let $u=321465$ and $w=3241576$. Then $u\le w$, but $H_u$ does not embed as a subgraph, induced or otherwise, of $H_w$.

*Proof.* Delete the third letter of $w$ and standardize the remaining sequence $3,2,1,5,7,6$. We give a complete certificate of both graphs. Row zero below means the **state** numbered 0, not a grid row. In each table it is the Rothe tiling. An entry $j:(a,c;b,d)$ indicates the target state and the northwest and southeast cells, respectively, in one-based coordinates. Successor lists are exhaustive, not only spanning trees.

|State|Forward min-droops for $321465$|Forward min-droops for $3241576$|
|---:|---|---|
|0|1:(4,4;5,5)|1:(5,5;6,6)|
|1|2:(1,3;4,4), 3:(2,2;4,4), 4:(3,1;4,4)|2:(3,4;5,5), 3:(4,1;5,5)|
|2|none|4:(1,3;3,4), 5:(2,2;3,4)|
|3|none|none|
|4|none|none|
|5|not a state|none|

For convenient hand checking, here are the complete state grids, with slashes separating rows. To check a row of the table, take each `r` in the corresponding grid, stop at the first non-`+` tile to the right and below, and apply the corner and boundary tests of §1. This accounts for all candidates, including sinks.

```text
321465
0 ..rHHH/.r+HHH/r++HHH/VVVrHH/VVVV.r/VVVVr+
1 ..rHHH/.r+HHH/r++HHH/VVV.rH/VVVrjr/VVVVr+
2 ...rHH/.rH+HH/r+H+HH/VVrjrH/VVVrjr/VVVVr+
3 ..rHHH/..VrHH/rH++HH/Vr+jrH/VVVrjr/VVVVr+
4 ..rHHH/.r+HHH/.VVrHH/r++jrH/VVVrjr/VVVVr+

3241576
0 ..rHHHH/.r+HHHH/.VVrHHH/r+++HHH/VVVVrHH/VVVVV.r/VVVVVr+
1 ..rHHHH/.r+HHHH/.VVrHHH/r+++HHH/VVVV.rH/VVVVrjr/VVVVVr+
2 ..rHHHH/.r+HHHH/.VV.rHH/r++H+HH/VVVrjrH/VVVrjr/VVVVVr+
3 ..rHHHH/.r+HHHH/.VVrHHH/.VVVrHH/r+++jrH/VVVrjr/VVVVVr+
4 ...rHHH/.rH+HHH/.VrjrHH/r++H+HH/VVVrjrH/VVVrjr/VVVVVr+
5 ..rHHHH/..VrHHH/.r+jrHH/r++H+HH/VVVrjrH/VVVrjr/VVVVVr+
```

Completeness follows from forward reachability. The first graph has degree sequence $(4,1,1,1,1)$, the second $(3,3,1,1,1,1)$. The four neighbours of the first graph's centre would have to map to distinct neighbours of a single vertex of the second graph, which is impossible. ∎

The obstruction survives appending any number of new largest fixed points. Indeed, when appending one, the new last pipe is forced to turn in the southeast corner, where it both enters and exits. Every former pipe is then straight across the new right column in its exit row and straight through the new bottom row in its entrance column: proceeding up the final column from the forced corner, a pipe cannot turn up because all right exits are required, and no vertical segment enters from below; the analogous induction proceeds leftwards from the forced southeast elbow, whose west side is empty. Thus deleting the forced boundaries is a bijection. Since there are no blanks there, the moves are exactly the original moves.

Note that vertex-count monotonicity $|V(H_u)| \le |V(H_w)|$ does hold for every classical pattern $u \le w$: by Fink, Mészáros and St. Dizier [6, Thm. 1.2], the Schubert polynomial of a host equals a monomial times the reindexed Schubert polynomial of a single deletion plus a coefficientwise nonnegative remainder, so specializing all variables to $1$ and iterating gives $|V(H_u)| \le |V(H_w)|$. Theorem 2 shows that edge monotonicity fails despite this unconditional vertex-count monotonicity; likewise, a bijection of models such as [4] does not supply adjacency preservation.

## 4. Multiplicity and the common rectangle

**Theorem 3.** For $k\ge1$ let $w_k=(k+1),(k+3),1,2,\ldots,k,(k+2)$. There are exactly $k$ occurrences of $2413$ in $w_k$, but $H_{w_k}\cong H_{2413}\cong K_2$.

*Proof.* An occurrence of $2413$ must begin with two entries greater than the third. The increasing suffix $1,\ldots,k,k+2$ cannot supply either of those first two entries, so they are the initial $k+1,k+3$. Its last entry must lie strictly between these, hence is $k+2$. Any and only one of $1,\ldots,k$ can then be the third. In the Rothe tiling of $w_k$ the blanks are precisely the first $k$ cells in each of the first two rows and the cell $(2,k+2)$. Indeed below the first two rows all columns to the left of each row's elbow already carry vertical pipes, and all columns to its right carry a horizontal pipe. Only $(2,k+2)$ has an `r` strictly northwest of it, namely $(1,k+1)$. The resulting $2\times2$ rectangle is a min-droop. Afterwards the extra blank is at $(1,k+1)$; the sole first-row `r` is at $(1,k+2)$ and is not northwest of any remaining blank. Thus there is just one edge. For $k=1$ the permutation is $2413$; for $k=2$ it is $35124$. ∎

We note that the two-vertex count $|V(H_{w_k})|=2$ (and hence $H_{w_k}\cong K_2$ by connectedness [1, Cor. 2.7]) also follows from the classical $132$-pattern criterion of Stanley [7, §4] and Weigandt [8, Cor. 1.3], since the unique occurrence of $132$ in $w_k$ is $(k+1,k+3,k+2)$. What Theorem 3 and the anchor criterion below supply is the unbounded multiplicity of $2413$ collapsing onto a single edge, the explicit shared moving rectangle, and the general coincidence characterization for Rothe-anchored edges.

The $k=2$ example $35124$ is smallest in host order **if one requires a pattern graph having an edge** (§5); without that qualification the literal assertion already fails for $u=1,w=12$, both having a unique tiling. The $35124$ example also gives $\mathfrak S_{35124}(1,\ldots,1)=2$ by the reduced-tiling formula [2].

The collapse has a local description even outside this family. Consider any occurrence with rows $a<b<t<e$ and values $w(t)<c=w(a)<d=w(e)<w(b)$. The unique edge of the pattern's own Rothe tiling has corners $(1,2;2,3)$, so the occurrence prescribes the **candidate** rectangle $[a,b]\times[c,d]$ in the host Rothe tiling. It is an actual min-droop precisely when
$$
w(i)<c\quad(a<i<b),\qquad w^{-1}(j)<a\quad(c<j<d).
$$
Indeed each intermediate row must contain a horizontal pipe throughout the rectangle, hence its only elbow is strictly to the left; similarly every intermediate column must carry a vertical pipe throughout, hence its elbow is strictly above. Conversely these inequalities give every required through strand. The occurrence itself fixes all four corner types to `r,H,V,.`. For two occurrences passing these tests, their prescribed Rothe edges coincide **if and only if** their first, second and fourth rows agree: equality of rectangles gives $a,b,d$ and hence $e=w^{-1}(d)$; distinct rectangles cannot produce the same new tiling since the two changed blank positions recover their northwest and southeast corners. The third row is irrelevant. This characterizes coincidence of these anchored edges, not a classification of all possible subgraph embeddings for arbitrary patterns.

## 5. Finite checks, separate from the general proof

The small grids in §3 also admit a direct exhaustive certificate independent of min-droop generation. Fill rows from bottom to top, each from left to right, tracking labelled inputs from the south and west. With neither incoming pipe, the tile must be blank; with both it must be a crossing and is rejected if that pair already crossed. With only the south input the alternatives are `V,r`; with only the west input they are `H,j`. Check the east label at the end of every row and the empty north boundary at the end. These mutually exclusive alternatives enumerate precisely the reduced tilings with the required exits. The resulting **sets of labelled-by-position tile grids**, not just their sizes, agree with the two displayed lists. The same test reproduces the two-vertex multiplicity example.

For minimum host order in Theorem 2, the accompanying integer verifier checks every immediate deletion through order six using exhaustive ordinary-subgraph backtracking. It assigns one pattern vertex at a time, preserving adjacency with all assigned neighbours and forbidding repeated images; extra target edges are allowed. Hence composition proves ordinary containment for every pattern through that host order. The numbers of distinct ordered host/pattern pairs at orders two through six are $2,10,60,408,3120$. This is a finite minimality check, not an enumeration claim for induced subgraphs. For the nontrivial minimum in Theorem 3, all hosts through order four were checked: the only proper pattern graph having an edge in that range is $H_{132}=K_2$, and any host with two occurrences of that pattern has at least two edges.

As a separate crosscheck of Theorem 1, the numbers of vertices and undirected edges summed over all permutations of each order were as follows. Every directed edge in each enumerated graph satisfied the signed unit law, not merely a parity test.

|Order|1|2|3|4|5|6|7|8|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|Vertices|1|2|7|41|393|6,080|150,371|5,903,710|
|Edges|0|0|1|18|343|8,731|319,750|17,376,462|

## References

1. J. Arroyo, A. Gregory and P. Poudel, *A Graph on Reduced Bumpless Pipe Dreams*, [arXiv:2611.39375v1](https://arxiv.org/abs/2611.39375v1), 29 November 2026. Definitions 2.1, 2.6; Propositions 2.2, 2.4; Lemma 2.5; Corollary 2.7; Problems 4.1 and 4.2.
2. T. Lam, S. J. Lee and M. Shimozono, *Back stable Schubert calculus*, Compos. Math. **157** (2021), 883–962. [doi:10.1112/S0010437X21007028](https://doi.org/10.1112/S0010437X21007028), §5.
3. Y. Gao, *Principal specializations of Schubert polynomials and pattern containment*, European J. Combin. **94** (2021), 103291. [Preprint](https://arxiv.org/abs/1910.08872). Pattern-count bounds for specializations concern counts rather than edges.
4. Y. Gao and D. Huang, *The canonical bijection between pipe dreams and bumpless pipe dreams*, Int. Math. Res. Not. IMRN **2023** (21), 18629–18663. [arXiv:2108.11438](https://arxiv.org/abs/2108.11438).
5. L. Escobar, P. Klein and A. Weigandt, *Weak order: Alternating sign matrices, monotone triangles, and bumpless pipe dreams*, [arXiv:2606.13518](https://arxiv.org/abs/2606.13518), §2 (corner sums), §§4–5 (weak-order operators). This is a different order.
6. A. Fink, K. Mészáros and A. St. Dizier, *Zero-one Schubert polynomials*, Math. Z. **297** (2021), 1023–1042. [arXiv:1903.10332](https://arxiv.org/abs/1903.10332), Theorem 1.2.
7. R. P. Stanley, *Some Schubert shenanigans*, [arXiv:1704.00851](https://arxiv.org/abs/1704.00851), §4.
8. A. Weigandt, *Prism tableaux for alternating sign matrix varieties*, Algebr. Comb. **1** (2018), no. 4, 415–435. [doi:10.5802/alco.27](https://doi.org/10.5802/alco.27), Corollary 1.3.

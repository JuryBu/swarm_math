# Bottom-row refinement of the compact queue-inversion formula

## Abstract

The bottom row of a sorted queue-inversion tableau prescribes a species configuration. We show that on each such configuration the tableau generating function equals the corresponding ASEP polynomial. The issue for repeated species is that a potential vertical match may be taken by an earlier particle of the same species. A two-arrival identity equates the total weight with the vertical match made early to the sum of the two possible histories when it is left until later. This compares the two queue rules before summing over configurations or particle positions. We also describe a reversible tableau model for the resulting Jack components, distinguishing the tableau dynamics from a process on the ring itself.

## 1. Statement

Work over $K=\mathbb Q(q,t)$. Let $\alpha$ be a weak composition of length $n$. The positive parts of its decreasing rearrangement $\lambda$ are column heights $h_1\ge\cdots\ge h_k>0$, with rows numbered upwards starting at one. Put $m_r=\#\{j:h_j\ge r\}$. A filling with entries in $[n]$ is nonattacking here if entries in each row are distinct and an upper entry never equals an entry strictly to its right in the row immediately below. It is sorted if the tops of the columns of any one height increase from left to right.

Write $x^\sigma=\prod_u x_{\sigma(u)}$. For a cell $(r,j)$ above the bottom row put $a=\sigma(r,j)$, $b=\sigma(r-1,j)$, $e=h_j-r+1$ and $F=m_{r-1}-j+1$. Sites are arranged on a circle in the order $1,\ldots,n$. Let $s$ be the number of entries strictly to the right of $b$ in its row which lie in the open clockwise arc from $a$ to $b$; put $s=0$ if $a=b$. The tableau weight is $x^\sigma$ times the product, over these cells, of
\[
 1\quad(a=b),\qquad
 q^{e[b<a]}t^s\frac{1-t}{1-q^e t^F}\quad(a\ne b).                 \tag{1}
\]
Indeed, the $q$-exponent counts the major-index contribution. Each indicated skipped entry is one nondegenerate coqueue inversion: for entries $a,b,c$, the complementary queue inversion condition is $a\le b<c$, $c<a\le b$ or $b<c<a$. The nonattacking inequalities exclude $a=c$ and $b=c$. The degenerate coqueue inversions are inversions of the top entries within equal-height blocks; none occur after sorting. Thus (1) matches the operational tableau weight of Mandelshtam [M, §§2–3, 5]: while the introductory display [M, (1.3)] abbreviates the product over diagram cells without writing out the restriction that the southern neighbor lie inside the diagram, the actual two-row and full nonattacking weights and queue pairings in [M, §§2–3, 5] exclude bottom cells exactly as in (1).

Let $\beta(\alpha)$ consist of the orders of the *distinct indices of all positive parts* such that the corresponding parts form $(h_1,\ldots,h_k)$. Write $g_\alpha$ for the sum of (1), with the monomial factor included, on sorted tableaux with bottom word in $\beta(\alpha)$.

**Theorem.** For every weak composition, $g_\alpha(X_n;q,t)=f_\alpha(X_n;q,t)$, with the usual monic ASEP normalization. This proves the bottom-row formula attributed to Mandelshtam and stated as [M, Conjecture 5.6] (earlier announced as Corollary 5.5 in [M, preprint v2] and in the 2024 IPAM lecture abstract [M-IPAM], before the journal version [M] recorded it as a conjecture because the class-by-class comparison between the delayed-vertical and vertical-first pairing rules had not been written out).

The empty diagram has one filling, empty product and polynomial $1$. We henceforth assume $k>0$.

## 2. A two-arrival identity on a circle

Let $S$ be the currently free service sites. An arrival at $v\in S$ must remove $v$ and has weight one. Otherwise, for $y\in S$ it can remove $y$ with weight
\[
  K_S(v,y)=C_m W_S(v,y),\qquad
  C_m=\frac{1-t}{1-zt^m},\qquad
  W_S(v,y)=z^{[y<v]}t^{|S\cap(v,y)|},\qquad m=|S|.               \tag{2}
\]
Here $(v,y)$ is the open clockwise arc and $z$ is an indeterminate. For an available vertical site write $K_S(v,y)=[y=v]$ instead. We do not assume that the coefficients in (2) sum to one.

**Lemma.** Given distinct arrivals $u,v$ with the same $z$ and $m\ge2$, the coefficient of every unordered pair of removed sites is unchanged on interchanging the arrivals.

*Proof.* If both arrivals have a service at their own site, both verticals are forced in either order.

Suppose next $u\in S$, $v\notin S$. The removed set must be $\{u,y\}$, $y\ne u$, in either order: either $u$ is still free when its owner arrives or it has been removed already. Writing $S'=S\setminus\{u\}$, the claimed identity is
\[
 K_{S'}(v,y)=K_S(v,y)+K_S(v,u)K_{S'}(u,y).                       \tag{3}
\]
Divide by $W_{S'}(v,y)$. If $u\in(v,y)$ the right side is $tC_m+C_m C_{m-1}$. If $u\notin(v,y)$ it is $C_m+zt^{m-1}C_m C_{m-1}$. In the first case, concatenating the two arcs at $u$ makes the original arc; in the second case, it makes one extra full turn, passing all $m-1$ sites of $S'$ once more (the initial passage through $y$ counts). In both cases the expression equals $C_{m-1}$ by (2). This also proves the case with the arrivals reversed. The second term of (3) must not be discarded.

Finally suppose neither arrival is in $S$, and fix distinct target sites $c,d\in S$. Put
\[
 A=W_S(v,c)W_S(u,d),\qquad B=W_S(v,d)W_S(u,c).
\]
Let $I_w$ be one if a clockwise scan from $w$ sees $c$ before $d$, and zero otherwise. After removing the common factor $C_mC_{m-1}$, processing $v$ first gives
$A t^{-I_u}+B t^{-(1-I_u)}$; processing $u$ first gives
$A t^{-(1-I_v)}+B t^{-I_v}$. The corrections remove the first target from the second scan. If $I_u\ne I_v$ these agree term by term. If $I_u=I_v$, then $A=B$. For example, when both scans encounter $c$ first, extending either scan from $c$ to $d$ adds the same seam crossings and the same free sites, namely $c$ and the free sites in $(c,d)$. Hence $W_S(v,d)/W_S(v,c)=W_S(u,d)/W_S(u,c)$. The other order of $c,d$ is identical with their roles exchanged. This proves the lemma. $\square$

Corteel, Mandelshtam and Williams [CMW, Lemma 2.1] already give an interchange for nontrivially paired arrivals, and the signed-tableau interpolation construction of Ben Dali and Williams [BDW, §6, Definition 6.11 and Lemma 6.12] likewise removes trivial vertical pairings first before permuting nontrivial arrivals. Relation (3) addresses the complementary interchange needed for [M, Conjecture 5.6]: it permits the owner of a currently available vertical site to be delayed. At $z=1$ order freedom is also part of Martin's circular service algorithm [JM, Algorithms 1–2 and §4.2].

**Corollary.** Fix distinct inputs $U$ of a single species, free set $S$ with $|S|\ge|U|$, and desired output set $D\subseteq S$ of size $|U|$. The sum of products of (2) over histories emitting precisely $D$ does not depend on the input order.

Indeed, transpose two consecutive inputs. Condition on the earlier history. Group the next two steps by their unordered removed pair. The remaining inputs see exactly the same free sites; thus their continuation weight is the same. The lemma proves invariance under the transposition. Such transpositions generate every order. In particular, one may first process $U\cap S$ and then the remaining inputs in decreasing site order.

## 3. Identification of each component

Fix the occupied set of sites in each row of the queue, with $m_r$ sites in row $r$. Row sets remember the monomial $x^\sigma$ without remembering the pairings. In the sorted-tableau rule traverse the rows from top to bottom. A chain starting in row $h$ has label $h$. Chains are processed in decreasing label order. Among the chains born in the same row place their top sites in increasing order and keep their chain identities in that order on subsequent rows. Unmatched sites in the current row begin new chains of that row's label.

Reading sites along these chains produces the columns of a tableau. Conversely a tableau determines all the pairings by following its columns. More precisely, at column $j$ between rows $r$ and $r-1$, the free sites in the lower row are precisely the entries in its suffix starting at column $j$. If the upper site occurs in that suffix, nonattack forces its occurrence to be in position $j$. If it does not, any free site is permitted. Thus nonattack is equivalent to the vertical rule, and ordering the births removes the arbitrary names of same-height columns. This gives a bijection, not a sum over multiple choices of an ordering for the same filling. With $z=q^{h-r+1}$, (2) is exactly (1). This is the queue interpretation of [M, Definition 5.1, Lemma 5.3, and the discussion preceding Proposition 5.4] (noting that [M, Definition 5.1] prints row population $\lambda_j$ in prose, whereas the mapping to row $j$ of the diagram and its label multiplicities use the conjugate row length $\lambda'_j = m_j$, matching our notation).

In a second construction, use the same occupied rows and the same species priority, but within each species make *all* currently possible verticals first, then process the other arrivals from right to left. Definition 1.7 of [CMW] excludes the verticals of the current class from the nontrivial pairings' free count; this is precisely what removing them first achieves. Other classes' unclaimed sites are still free. Hence the second construction is the CMW queue, with its usual weights.

To compare, fix in addition the **species at each occupied site of every row**. At each row and species the required set $D$ of endpoints is now prescribed; sites claimed by higher species are known. The corollary gives the same coefficient for this block in both constructions. Although the input order inherited by tableau chains can depend on earlier matchings, for *every* such inherited order the block coefficient is the same. Formally, induct backwards on the remaining blocks: their total continuation coefficient, for the prescribed species rows, does not depend on the identities of the chains. This is trivial with no blocks left. At the next block multiply that continuation coefficient by the corollary's order-independent sum for $D$. This proves the induction, including zero coefficients for impossible transitions. Births introduce no ordering multiplicity. Summing over the unobserved species rows and occupied sites therefore preserves equality even after prescribing the bottom species at every site.

A column ending at site $b_j$ gives it label $h_j$; unused bottom sites have label zero. Thus prescribing bottom species $\alpha$ is equivalent to $(b_1,\ldots,b_k)\in\beta(\alpha)$, including *all* orders within each equal positive block. It follows that $g_\alpha$ is the CMW sum of type $\alpha$. By [CMW, Theorem 1.25 and Lemma 1.26] it has the ASEP exchange and rotation relations and the partition normalization. Explicitly, set
\[
 T_i=t-\frac{t x_i-x_{i+1}}{x_i-x_{i+1}}(1-s_i),\qquad
 \rho\alpha=(\alpha_n,\alpha_1,\ldots,\alpha_{n-1}).
\]
Then $T_i g_\alpha=g_{s_i\alpha}$ for $\alpha_i>\alpha_{i+1}$, $T_i g_\alpha=tg_\alpha$ for equal parts, and
\[
 g_{\rho\alpha}(qx_n,x_1,\ldots,x_{n-1})=q^{\alpha_n}g_\alpha(x_1,\ldots,x_n).
\]
For a partition $g_\lambda=E_\lambda$. Applying adjacent descent exchanges from $\lambda$ identifies every rearrangement, proving the theorem. For an ascent it is $T_i^{-1}$ that sends $g_\alpha$ to $g_{s_i\alpha}$ in this convention.

## 4. A tableau model at the Jack limit

Here is one probabilistic interpretation of the component weights. It concerns a tableau model, not an assertion of integrability or a nearest-neighbor exclusion process on bottom words.

Take $x_i>0$, $\kappa>0$, and $q=t^\kappa$ as $t\uparrow1$. In (1) a vertical has weight one, and each nonvertical factor tends to $(\kappa e+F)^{-1}$. Denote by $H_\alpha$ the resulting bottom-class sum, including $x^\sigma$. The contribution to the integral Jack normalization is $J_{\lambda,\alpha}=C_\lambda H_\alpha$, where
$C_\lambda=\prod_{u\in\lambda}(\kappa\operatorname{leg}(u)+\operatorname{arm}(u)+1)$ in the paper's column convention (the ordinary arm in the same row). This common factor follows from the integral normalization in [M, §2] and cancels in ratios.

Use prefixes of the diagram filled row by row from bottom to top, left to right. Keep the partial nonattack and top-order constraints as soon as both entries involved are present. These prefixes form a finite rooted tree; even a prefix with no legal completion causes no difficulty. Append an allowed value $a$ at the next cell. Let $w=x_a$ for a bottom entry or a vertical, and $w=x_a/(\kappa e+F)$ otherwise. Let $s$ be the number of skipped lower-row sites as in (1), zero on bottom entries and verticals. Give the forward edge rate $w/(1+s)$ and its reverse rate $1/(1+s)$. The rates require no partition function or component polynomial. The common clock factor slows moves crossing more free service sites. On a full tableau these $s$ sum to its coqueue-inversion statistic, complementary to the queue-inversion statistic.

The chain is irreducible: deletion reaches the root, and each allowed prefix can be grown back. Its reversible mass at a prefix is the product of the $w$'s on its root path, by detailed balance on every edge. Observe the chain in its *occupation-time trace* on the complete tableaux (erase time spent at shorter prefixes). The trace is an irreducible continuous-time chain with stationary law the normalized restriction of that mass: stationary time fractions in subsets of full states are divided by the time fraction in all full states. It follows that the stationary probability that the bottom labels are $\alpha$ is
\[
 \frac{H_\alpha}{\sum_\gamma H_\gamma}
 =\frac{J_{\lambda,\alpha}}{J_\lambda(x;\kappa)} .
\]
One can also obtain an actual Markov chain on compositions. Give each adjacent bond of the ring a rate-one clock. When a bond rings in configuration $\alpha$, let $\beta$ be the configuration with the two sites interchanged. Draw an independent filling by drawing each of its entries $i$ with probability $x_i/X$, $X=\sum_i x_i$. Reject unless the filling is nonattacking, sorted, and has bottom species $\beta$. For each nonvertical cell retain it independently with probability $(\kappa e+F)^{-1}$; reject the proposal unless all are retained. Otherwise perform the swap. Each test is explicit, and every displayed acceptance probability lies in $[0,1]$. The rate contributed by this bond to a distinct $\beta$ is $H_\beta/X^{|\lambda|}$, by summing over the proposal fillings. The stationary flux from $\alpha$ to $\beta$ is therefore symmetric when the mass at $\alpha$ is $H_\alpha$. Every configuration has positive mass (fill each column constantly, ordering equal-height columns by site), and adjacent exchanges connect the composition orbit. Thus the normalized Jack components are the unique stationary probabilities of this chain on the compositions themselves. The *moves* exchange neighbors, but the test of a proposed move uses a full auxiliary tableau, not just the neighboring species.

This provides a finite reversible model in the literal stationary-marginal sense of [M, Question 6.3]. Its dynamics are on partial tableaux, or on full tableaux after tracing; the bottom observable need not be Markov. The choice of clock is not forced by the Jack measure: the coqueue exponent disappears in the limit, and the clock connects the dynamics, rather than the equilibrium exponent, to that statistic. Neither construction claims a canonical ASEP-type ring rule whose rates depend only on local ring data.

## References

[BDW] H. Ben Dali and L. Williams, *Interpolation Macdonald polynomials and signed tableaux* (interpolation ASEP polynomials and signed tableaux), [arXiv:2510.02587v2](https://arxiv.org/abs/2510.02587v2).

[CMW] S. Corteel, O. Mandelshtam and L. Williams, *From multiline queues to Macdonald polynomials via the exclusion process*, Amer. J. Math. 144 (2022), 395–436. [Preprint, version 4](https://arxiv.org/abs/1811.01024v4).

[JM] J. B. Martin, *Stationary distributions of the multi-type ASEP*, Electron. J. Probab. 25 (2020), paper 43. [Preprint, version 3](https://arxiv.org/abs/1810.10650v3).

[M] O. Mandelshtam, *Probabilistic operators for non-attacking tableaux and a compact formula for the symmetric Macdonald polynomials*, Forum Math. Sigma 13 (2025), e146. [Journal article](https://doi.org/10.1017/fms.2025.10090); [preprint, version 3](https://arxiv.org/abs/2401.17223v3).

[M-IPAM] O. Mandelshtam, *A compact formula for the symmetric Macdonald polynomials*, IPAM workshop lecture abstract (16 April 2024), [IPAM abstract](https://www.ipam.ucla.edu/abstract/?pcode=GSIWS2&tid=19748); see also [arXiv:2401.17223v2](https://arxiv.org/abs/2401.17223v2), Corollary 5.5.

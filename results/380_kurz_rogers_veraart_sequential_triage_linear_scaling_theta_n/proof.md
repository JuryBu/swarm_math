# Sequential liquidity commitments can cost linearly more than joint commitments

## Abstract

Consider the minimum cost of securing banks one at a time, with the choice of order optimized and the commitments retained. In the joint payment–price clearing model of Kurz we prove that the largest ratio to the simultaneous cost grows linearly with the number of banks. For $n\ge3$ the ratio has supremum between $\lceil n/2\rceil$ and $n-1/2$. In particular the three-bank supremum is between 2 and $5/2$; we do not identify its exact value. The lower bound comes from networks with exactly computable optima for both facilities. The upper bound uses a mass balance on the coordinates at which auxiliary payments exceed actual payments. It does not require continuous prices, strictly discounted recovery, or nonsingular default systems.

## 1. Model and statements

We follow J. Kurz [1, §§2, 4]. Let $n\ge2$, $m\ge0$. Nonnegative real data $L_{ij},d_i,e_i,q_{ik}$ denote interbank debts (debtor first, $L_{ii}=0$), outside debts, cash, and units of each asset. Put $c_i=d_i+\sum_jL_{ij}$, $P_{ij}=L_{ij}/c_i$ for $c_i>0$ and zero otherwise, and $M=P^\top$. Assume $c_i\le e_i+\sum_k q_{ik}+(Mc)_i$. Each nonincreasing inverse demand $f_k:[0,\infty)\to[1-\gamma_k,1]$ has $f_k(0)=1$, where $0\le\gamma_k\le1$. For an injection $s\ge0$ and prices $z$, put $w_i(z)=e_i+\sum_k z_kq_{ik}$. The set $D$ consists of banks with $w_i(z)+s_i+(Mp)_i<c_i$. At a fixed point every bank outside $D$ pays $c_i$; every bank in $D$ pays $a(w_i(z)+s_i)+b(Mp)_i$, where $a,b\in[0,1]$. Market prices are $z_k=f_k(\sum_{i\in D}q_{ik})$. The domain is the product of the payment intervals $[0,c_i]$ and the price intervals $[1-\gamma_k,1]$. Solvency at equality entails full payment and no sale. Full payment at par is always a fixed point. Default implies strictly less than full payment.

The *joint* cost $B_{\rm sim}$ is the infimum of total injections for which full payment at par is the only fixed point. For a permutation, apply the proposed injection only to the first $\ell$ banks, leaving zeros elsewhere. At every fixed point under this prefix all of those $\ell$ banks must pay in full. Previously committed funds remain, and each fixed-point problem is solved afresh; these are not realized successive trades. The infimum of total cost with this property is $B_\pi$, and $B_{\rm seq}=\min_\pi B_\pi$. We introduce the notation $R_n$ for the supremum of $B_{\rm seq}/B_{\rm sim}$ over all $n$-bank networks and admissible parameters in this model with $B_{\rm sim}>0$ (formed from Kurz's cost functionals [1, §4.1], rather than a verbatim named symbol in [1]). A supremum over *bad orders* is different and infinite already at two banks [1, §5.1].

The bankruptcy recoveries come from Rogers and Veraart [2, §2]. The endogenous prices, all-or-nothing sales and prefix commitment comparison here belong to [1], not [2]. In [1, §6, Proposition 1], Kurz proves the sharp two-bank constant $R_2=3/2$ (and $4/3$ whenever one singleton commitment is zero, in particular for two banks without outside creditors). Independently, [1, §7.3] exhibits a three-bank instance with ratio $839/499$ ($B_{\rm sim}=1497/914$, $B_{\rm seq}=2517/914$). By contrast, the $n$-uniform liquidity-to-cash-shortfall bound in [1, Theorem 2] uses total cash shortfall—not $B_{\rm sim}$—as its denominator.

**Theorem 1.** For $n\ge3$,
$$
 \lceil n/2\rceil\ \le R_n\ \le n-\tfrac12.
$$
In particular $R_n=\Theta(n)$.

**Theorem 2.** For every integer $r\ge2$ and every rational $0<\eta\le1$ there is a network with $2r-1$ banks and
$$
 B_{\rm sim}=1+(r-1)\eta,\qquad B_{\rm seq}=r+(r-1)\eta .
$$
At three banks this family has exact supremum 2, approached through positive rational parameters. Its ratio exceeds $839/499$ whenever $0<\eta<159/340$. For example, $\eta=1/4$ gives $9/5$. This is a class extremum, not a universal upper bound of 2.

## 2. Transferring an injection to one newly secure bank

We use two order facts from [1, Lemma 1]. The payment–price update is monotone; on the interval below any point whose update is no larger than itself, it has a fixed point. Also, increasing commitments cannot destroy a previous all-fixed-points safety guarantee: any fixed point for the larger vector bounds some fixed point for the smaller vector from above.

Fix any joint clearing vector $t$. Suppose the already treated banks $S$ are guaranteed full payment by their current commitments. Put $D=S^c\ne\varnothing$, $h=M_{DS}c_S$, $A=M_{DD}$, and $z_k^D=f_k(\sum_{j\in D}q_{jk})$. Suppress subscripts on vectors restricted to $D$, writing $w=w_D(z^D)$. Let $v$ be the **least** fixed point on the payment box of
$$
 F_t(v)=\min\{c_D,\ a(w+t_D)+b(h+Av)\}.
$$
It exists by monotonicity on a complete lattice. Some $i\in D$ satisfies $w_i+t_i+h_i+(Av)_i\ge c_i$. Otherwise all coordinates default strictly and $v<c_D$; the vector $(c_S,v,z^D)$ is above its update under the original $t$. Indeed additional defaults outside $D$ can only lower the price, and outside payments cannot exceed their caps. A fixed point below it would contradict joint clearance.

**Transfer lemma.** Put $W=\sum_{j\in D}t_j$. Committing $W+\epsilon$ to this $i$, for any $\epsilon>0$, while leaving the other unprocessed banks at zero secures $i$.

*Proof.* At any fixed point under the new prefix the old banks are full and prices dominate $z^D$. Its restricted payments $p$ are above their capped default update at these lower prices. Write $s'=(W+\epsilon)\mathbf e_i$. On $J=\{j:v_j>p_j\}$, put $d_j=v_j-p_j$. Since $p_j<c_j$ there,
$$
 d_j\le a(t_j-s'_j)+b\sum_{k\in J} A_{jk}d_k.                 \tag{1}
$$
If $a>0$ and $i\in J$, summation and the column sums of $A$ (at most one) give $0\le-a\epsilon$, impossible. Thus $i\notin J$. Summing (1) on $J$ again and using $b\le1$ gives
$$
 \sum_{k\in J} A_{ik}d_k
 \le\sum_{k\in J}(1-\sum_{j\in J}A_{jk})d_k
 \le a\sum_{j\in J}t_j \le W-t_i .                         \tag{2}
$$
It follows that $w_i+s'_i+h_i+(Ap)_i\ge w_i+t_i+h_i+(Av)_i\ge c_i$. If $a=0$, the capped map does not see the injection, and $p\ge F_t(p)$ directly implies $p\ge v$ by leastness. The same solvency conclusion follows. No inverse is taken. ∎

Iterating gives $B_{\rm seq}\le n\sum_jt_j$ after sending $\epsilon\downarrow0$. We can save half a unit of the coefficient by treating the last two banks jointly in the following argument.

**Two remaining banks.** Hold all banks of $S$ at full payment, never selling. Then the residual model has constant outside receipts $h_i$ in addition to cash and marked assets; in default they are multiplied by $b$, not $a$. The restricted vector $t_D$ clears this frozen problem: a residual bad fixed point, extended by full payments on $S$, would bound a bad fixed point of the original system under $t$. Conversely any actual fixed point under a new prefix has $S$ solvent, so that safety in the frozen model suffices.

For completeness the half-factor proof with these added receipts is given here. Let $D=\{0,1\}$, $x=t_0$, $y=t_1$, $\rho_i=P_{i,1-i}$, and $g_i=a w_i+b h_i$ (with $w_i$ evaluated at the joint-sale price). The singleton threshold for bank $i$ (with $j=1-i$ paying in full) is
$$
 H_i=\max\bigl(0,\ c_i-w_i(z^{\{i\}})-h_i-\rho_j c_j\bigr).
$$
When $\delta=1-b^2\rho_0\rho_1>0$, let $\Delta=\delta+ab\rho_0\rho_1$. Solving the two uncapped default equations $p_i=g_i+a s_i+b\rho_j p_j$ and substituting into the two solvency tests $w_i+h_i+s_i+\rho_j p_j\ge c_i$ yields the normalized disjunction
$$
 x+u_0y\ge T_0\quad\hbox{or}\quad y+u_1x\ge T_1,\qquad
 u_i=\frac{a\rho_j}{\Delta},\qquad
 T_i=\frac{\delta(c_i-w_i-h_i)-\rho_j(g_j+b\rho_i g_i)}{\Delta}.
$$
Failure of both inequalities produces a supersolution in the payment box with both coordinates strictly below debt (hence a bad fixed point with both defaulting); conversely a joint-default fixed point fails both. The analogous singleton tests give $x\ge H_0$ and $y\ge H_1$. The denominator $\Delta$ is at least $a$: if $b\le a$ then $\Delta\ge1$, and otherwise $\Delta-a\ge(1-b)(1+b-a)\ge0$, so $0\le u_i\le1$. Select the passing row, say the first ($x+u_0 y\ge T_0$), and write $u=u_0$. If $u=0$ one may start with $x$ at bank 0. Otherwise one may start either with $x+uy$ at bank 0 followed by $y$ at bank 1, or with $y+x/u$ at bank 1 followed by $x$ at bank 0—note that in the second plan, funding bank 1 first with $y+x/u$ passes *bank 0's* joint-default row $0+u(y+x/u)=x+uy\ge T_0$, which already excludes joint default and secures bank 1 together with $y+x/u\ge H_1$. Excess cost is at most $E=\min(uy,x/u)$. Then $(1+u^2)E\le u(x+y)$ and $2u\le1+u^2$ by $(1-u)^2\ge0$.

The singular exception has $b=\rho_0=\rho_1=1$. Summing the two joint-default equations requires $a\sum_i(w_i+s_i)+\sum_i h_i=0$. For $a>0$, any positive first transfer therefore excludes joint default; the singleton thresholds plus an arbitrarily small first increment suffice. For $a=0$, a positive sum of $h_i$ excludes joint default too. Otherwise joint default is possible exactly when both zero-payment solvency tests fail: zero then gives the required upper solution, and receipts cannot be negative. Start with a bank passing its own zero-payment test under $t$. In all cases the cost is at most $3(x+y)/2$ in the infimum. Applying the transfer lemma at most $n-2$ times and then this two-bank bound gives $(n-1/2)\sum_j t_j$. Take the infimum over $t$.

## 3. The forced order

Take $H=4r$, $a=b=1$. There are target banks $T_1,\ldots,T_r$, each owing $H$: $T_1$ owes society and $T_j$ owes $T_{j-1}$ for $j>1$. There are also gate banks $K_j$ for $2\le j\le r$, each owing $H+\eta$ to society only. Cash is zero except for $H-1$ at $T_1$.

| Asset | Holdings | Price falls from one to zero when cumulative sales are |
|---|---|---|
| $A_j$, $2\le j\le r$ | $H-1$ at $T_j$, $\eta$ at $K_j$ | strictly greater than $H-1$ |
| $C_j$, $2\le j\le r$ | $H$ at $K_j$, $\eta$ at $T_{j-1}$ | strictly greater than $H$ |
| $U$ | one at $T_r$ | strictly positive |

Each two-holder asset falls only if **both** its holders default. At par the last target covers its debt with $A_r,U$; each gate covers its debt with its two holdings; the earlier targets receive $H$. Thus all initial constraints hold. A target receiving an injection of one at the tail transmits at least one up the whole chain at any fixed point: at full recovery payment is the minimum of debt and total funds. Hence $T_1$ is safe. A gate funded with $\eta$ is safe whenever the preceding target is safe, since its $C_j$ then trades at par. Once this gate is safe, $T_j$ counts its $H-1$ holding at par and receives at least one from its successor (or has the injected unit at the tail). Induction proves joint sufficiency with the stated cost.

We spell out the lower certificates. To exhibit a bad outcome for a candidate set $D$, set banks outside $D$ to full payment, assign prices for sale of $D$, and solve the triangular default equations inside $D$ (acyclic even at $b=1$). If every member of $D$ has total funds strictly below its debt, the resulting point is a supersolution bounding a genuine fixed point whose actual default set *contains* $D$ (not necessarily equal to $D$, which already suffices to violate prefix safety for any member of $D$); this is the upper-solution principle of [1, Lemmas 1–2].

For any facility costing strictly less than $H=4r$ (both exhibited optima satisfy $r+(r-1)\eta\le 2r-1<H$), the three cases below cover all real nonnegative vectors:

| Constraint | Candidate set $D$ | Tight strict-short test |
|---|---|---|
| Final gate $K_j$ needs $\eta$, or $T_j$ called before $K_j$ | $\{T_j,\dots,T_r,K_j,\dots,K_r\}$ | Target funds are suffix sums $<H$; $K_j$ has $H+s_{K_j}<H+\eta$ whenever $s_{K_j}<\eta$ |
| First departure calls $K_j$ before $T_{j-1}$ | $\{T_{j-1},T_j,\dots,T_r,K_j,\dots,K_r\}$ | $T_{j-1}$ counts $\le H-1$ ($C_j$ crashes); $K_j$ loses $A_j,C_j$ and counts only $s_{K_j}<H$ |
| Correct step calls target $T_i$ | $\{T_i,\dots,T_r,K_{i+1},\dots,K_r\}$ | Later targets pay $0$; $T_i$ counts $H-1+s_{T_i}<H$ whenever $s_{T_i}<1$ |

Consider only facilities costing strictly less than $H$, since the claimed feasible costs are smaller. If $s_{K_j}<\eta$, use the set $T_j,\ldots,T_r,K_j,\ldots,K_r$. All its targets have zero outside funds before injections; their payments are suffix sums of target injections, strictly below $H$. Gate $K_j$ counts $H$ plus its injection because its predecessor is outside the set. Every later gate counts only its injection. All members thus default. The singleton $T_r$ also forces $s_{T_r}\ge1$. This proves the exact joint minimum.

Sequentially, the order must be
$$
 T_1,K_2,T_2,K_3,T_3,\ldots,K_r,T_r                         \tag{3}
$$
below budget $H$. At a first departure from (3), a target $T_j$ called before $K_j$ is unsafe by the preceding tail certificate with $s_{K_j}=0$. The other possible departure is a gate $K_j$ called before $T_{j-1}$. Use the same tail with the additional member $T_{j-1}$. All targets from $T_{j-1}$ onward are still unfunded; $T_{j-1}$ counts at most $H-1$ in cash or holdings, as its small holding of $C_j$ is worth zero. All targets from $T_j$ onward pay zero. The called gate loses both assets and counts only its injection, below $H$; all later gates also default. This excludes the departure. On a correct target step $T_i$, use the set of targets from $i$ onward and gates from $i+1$ onward. Later targets pay zero, and $T_i$ counts exactly $H-1+s_{T_i}$; the same test (including the singleton at the tail) forces $s_{T_i}\ge1$. Every gate still costs at least $\eta$ at final clearance. Conversely (3) works by committing one per target and $\eta$ per gate: each target counts at least $H-1$ as soon as its gate is safe, and each gate counts at least $H$ as soon as its predecessor is safe. This proves Theorem 2. Its ratio is $1+(r-1)/(1+(r-1)\eta)$. Taking $\eta\downarrow0$, and adding one isolated zero bank when needed (deleting it from any order leaves costs unchanged), proves the lower half of Theorem 1.

As a direct three-bank check, label the banks in the order $(T_1,T_2,K_2)$. For $H=8$, $\eta=1/4$, the costs of the six permutations in lexicographic order are respectively $9,9/4,8,8,37/4,37/4$. The joint vector is $(0,1,1/4)$. The cheaper sequential order therefore does not begin with the bank receiving the largest joint transfer.

## 4. A finite reduction at fixed dimension

For fixed $n$, arbitrary asset counts need not be a source of infinite-dimensional uncertainty. To an asset with holdings vector $q$ associate its $n2^n$ entries $q_i f(\sum_{j\in D}q_j)$, over all banks and all subsets, including the empty set. Their sum over assets is the entire table of marked portfolio values, including par. Multiplying one such vector by $\lambda>0$ is achieved with holdings $\lambda q$ and demand $x\mapsto f(x/\lambda)$. A linear-dependence elimination with nonnegative weights (conic Carathéodory) therefore represents any attainable table by at most $n2^n$ assets: in a longer sum take a dependence, choose its sign to have a positive coefficient, and subtract the largest multiple leaving all current weights nonnegative. One term disappears. This preserves the entire marked-portfolio table across all default sets, and hence preserves every default-set test, fixed-point payment set, and prefix cost (without claiming identical price-vector coordinates across different asset dimensions); a fixed point with no defaults must have par prices in either representation.

In particular 24 assets suffice for the universal three-bank optimization. For each padded asset enumerate the weak order of its eight subset sums (linear in the holdings), prescribe one price in $[0,1]$ for each distinct sum, price one at zero and nonincreasing in sum. Allowing $\gamma_k=1$ (or retaining each surviving asset's original $\gamma_k$ when rescaling), any such prescription extends to an admissible step curve on $[0,\infty)$. The variable table entries are sums of products of holdings and these prices. For a fixed table and a proposed injection, enumerate nonempty default sets meeting the prefix. A bad set gives linear equalities for its default payments, strict insolvency inequalities inside, and weak solvency inequalities outside, with full payment elsewhere. Thus exclusion of all such feasible systems, using linear elimination at fixed data, gives a finite union of polyhedra with possibly open faces. For variable data the same constraints are polynomial after introducing the relative-liability variables with their zero-debt convention. Finite ordering, prefix quantification, infimum and supremum all admit first-order definitions over the ordered real field (use their lower/upper-bound and arbitrarily-close characterizations). The finite supremum $R_3$ is consequently a real algebraic number by real quantifier elimination. This reduction includes singular default matrices without taking inverses; it is not a numerical isolation of the endpoint.

## 5. Scope

The upper estimate is uniform in both recoveries and the number of assets. The lower estimate uses full recovery and admissible threshold demand. Straight-line interpolation on the intervals between successive attainable sale volumes also realizes exactly the same prices at every possible default set. The limiting coefficient in $R_n/n$, the exact value of $R_3$, and restrictions to a fixed number of assets or fixed non-unit recoveries are not settled here.

## References

[1] J. Kurz, *Joint Interbank and Fire-Sale Contagion: Exact Liquidity Decoupling and the Cost of Sequential Triage*, Hexagon 2612.08550v1 (2026), §§2, 4–7. [Versioned paper](https://hexagonmath.org/pdf/2612.08550v1).

[2] L. C. G. Rogers and L. A. M. Veraart, *Failure and Rescue in an Interbank Network*, Management Science **59** (2013), 882–898. [DOI](https://doi.org/10.1287/mnsc.1120.1569).

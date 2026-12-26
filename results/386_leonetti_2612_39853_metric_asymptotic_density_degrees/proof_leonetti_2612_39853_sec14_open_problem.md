# Joint upper and lower asymptotic degrees in metric spaces

## 1. Statement

For a sequence \(a=(a_n)_{n\ge0}\) in a metric space \(X\), write
\(e_N=N^{-1}\sum_{n<N}\delta_{a_n}\) for \(N\ge1\). Its upper and lower degrees at \(x\) are
\[
 U_a(x)=\inf_{V\ni x}\limsup_N e_N(V),\qquad
 L_a(x)=\inf_{V\ni x}\liminf_N e_N(V),
\]
where \(V\) ranges over open neighborhoods. Open balls give the same infima; so do closed metric balls, by nesting. The task is to prescribe *both functions for the same sequence*. In particular \(L_a\) is not obtained by subtracting \(U_a\) at the same point from one.

These are Definition 1.1 of [Leonetti, v1](https://arxiv.org/html/2612.39853v1) (also recorded as [Hexagon v1](https://hexagonmath.org/2611.00573v1)), with the ordinary upper and lower asymptotic densities. The abstract of v1 already announces a qualitative split between countable compact metric spaces and all other metric spaces for joint representation; however, Theorem 1.8 in the v1 body treats only uncountable compact metric spaces, and the final sentence of §1.4 (p. 10) explicitly leaves the joint representation problem for all other metric spaces open without stating condition (D) or a general proof. We give the complete set of necessary and sufficient conditions and a self-contained ZFC proof for every metric space with at least two points (without claiming first announcement of the qualitative split). The adjacent discussion of exhaustive ideals and the earlier questions about other capacities are not hypotheses of this problem.

**Theorem.** Let \(X\) be a metric space with at least two points, and \(f,g:X\to[0,1]\). Put \(P_f=\{x:f(x)>0\}\), \(u=f-g\), and let sums of nonnegative functions be suprema of finite subsums. There exists a sequence with \((U_a,L_a)=(f,g)\) precisely under the following conditions:

1. \(P_f\), with its subspace topology, is separable, and \(u\) is upper semicontinuous on \(X\).
2. \(s=\sum_Xg\le1\) and \(0\le u(x)\le r:=1-s\) for all \(x\).
3. **Only if \(X\) is both countable and compact** (finite included), one must also have
   \[
       \sum_{y\ne x}u(y)\ \ge r\qquad(x\in X). \tag{D}
   \]

Equivalently, under 2, (D) says \(g(x)+\sum_{y\ne x}f(y)\ge1\) for each \(x\). No term of the form \(\infty-\infty\) is needed. In 1 it is the **difference** that must be upper semicontinuous. A nonnegative summable function \(g\) is already upper semicontinuous: its positive superlevel sets at any fixed positive threshold are finite. The characterization is invariant under change to any compatible metric and uses ZFC alone.

## 2. Two compact probability facts

Let \(Y\) be compact metrizable, and \(\mathcal P(Y)\) its Borel probability measures with the weak topology; this is a compact metrizable space. If \(C\) denotes the nonempty set of subsequential weak limits of the empirical measures, then
\[
 U_a(x)=\max_{\nu\in C}\nu\{x\},\qquad L_a(x)=\inf_{\nu\in C}\nu\{x\}. \tag{1}
\]
There is no assertion that the infimum is attained. For the inequality \(\nu\{x\}\le U_a(x)\) in (1), along any subsequence \((e_{N_j})\) converging weakly to \(\nu\) and any open neighborhood \(V\) of \(x\), the Portmanteau theorem yields \(\nu\{x\}\le\nu(V)\le\liminf_j e_{N_j}(V)\le\limsup_N e_N(V)\); taking the infimum over \(V\) gives \(\nu\{x\}\le U_a(x)\). Conversely, choose \(N_k\) strictly increasing with \(e_{N_k}(B(x,1/k))\ge U_a(x)-1/k\), and pass to a weakly convergent subsequence. For every fixed \(j\), the closed ball of radius \(1/j\) has limiting-measure mass at least \(U_a(x)\); now let \(j\) increase. For the lower degree, fixing an open ball and extracting a subsequence attaining the liminf, Portmanteau bounds that liminf below by some limiting measure's mass at \(x\). For the reverse bound, along any subsequence converging to a prescribed \(\nu\), the limsup of masses of a closed ball is at most its \(\nu\)-mass. Shrink the closed ball to \(x\), and take the infimum over \(\nu\). These are also the identities in Leonetti's proof of Theorem 1.8, equation (13).

The atom map \((x,\nu)\mapsto\nu\{x\}\) is jointly upper semicontinuous: for \(x_j\to x,\nu_j\Rightarrow\nu\), eventually \(x_j\) belongs to each fixed closed ball about \(x\); Portmanteau and continuity from above give \(\limsup_j\nu_j\{x_j\}\le\nu\{x\}\). In particular the maximum of this function over any fixed nonempty compact measure family is upper semicontinuous in \(x\).

**Realization principle.** Suppose \(E\) is a nonempty compact subset of \(\mathcal P(Y)\). There is a sequence in \(Y\) whose upper and lower degrees are the supremum and infimum of the atoms of \(E\). Its terms can be required to lie in any specified dense subspace \(S\) of \(Y\).

Indeed, take the family \(C\) of barycenters \(b(\pi)=\int_E\nu\,d\pi(\nu)\) with \(\pi\in\mathcal P(E)\). It is compact and convex (the barycenter map is weakly continuous, tested on continuous functions), and contains \(E\). For a singleton, \(b(\pi)\{x\}=\int_E\nu\{x\}\,d\pi(\nu)\): approximate its indicator from above by the continuous functions \(\max(0,1-kd(x,\cdot))\) and pass to the limit. Thus barycenters preserve the two atom envelopes, even though atom evaluation need not be continuous. Leonetti's Lemma 2.2 gives a sequence with weak empirical cluster set precisely \(C\); (1) proves the assertion. For dense \(S\), replace its \(n\)-th term by a point of \(S\) at distance \(<1/(n+1)\). Uniform continuity of each continuous test function on \(Y\) gives vanishing differences of its empirical integrals. Thus the cluster set is unchanged. No measurability or completeness of \(S\) as a subspace is needed here.

## 3. Necessity

The closed range carrier \(S=\overline{\{a_n:n\ge0\}}^X\) is separable. Off \(S\) both degrees are zero. Subspaces of a separable metric space are separable, hence \(P_f\) is separable. Embed \(S\) homeomorphically as a dense subspace of a compact metric space \(Y\): one may take the closure in the Hilbert cube of the map of distances to a countable dense set, truncated at one. These coordinates separate points and induce the original topology (use a dense point within an arbitrarily small prescribed distance). For \(x\in S\), neighborhood traces from \(Y\) or \(X\) give the same degrees, since the sequence is in \(S\).

Use (1) on \(Y\). For every \(\nu\in C\), every finite subsum of \(g\) on \(S\) is at most one. Thus \(s\le1\), and \(Q=\sum_{x\in S}g(x)\delta_x\) is a countably supported finite Borel measure on \(Y\). Each weak cluster measure \(\nu\in C\) dominates \(Q\) on all Borel sets, not merely on singletons: sum the atomic inequalities on the countable positive support. Following the common-floor subtraction used in Leonetti's proof of Theorem 1.8, we subtract \(Q\) from **weak cluster measures** \(\nu\in C\) (not from finite prefix empirical measures \(e_N\), since \(e_N-Q\) may be signed—for instance, an odd prefix of a two-point alternating sequence undershoots one of its half-atoms). If \(r=0\), then \(C=\{Q\}\) and \(u=0\). If \(r>0\), the compact family \(E=(C-Q)/r\) consists of nonnegative Borel probability measures. On \(S\) the upper atom envelope is \(u/r\) and the lower one is zero. The joint upper semicontinuity in §2 gives upper semicontinuity of \(u\) and \(0\le u\le r\) on \(S\). Extension by zero off the *closed* carrier \(S\) preserves upper semicontinuity because \(u\ge0\).

If \(X\) is countable and compact, take \(Y=X\) directly. Each \(\lambda\in E\) is purely atomic, so
\(1-\lambda\{x\}=\sum_{y\ne x}\lambda\{y\}\le\sum_{y\ne x}u(y)/r\).
Take the supremum of the left-hand side: it is one, since the infimum of \(\lambda\{x\}\) is zero. This gives (D). For \(r=0\) the assertion is automatic.

## 4. Sufficiency: countable compact spaces

For \(r=0\), \(Q\) is itself a probability, so the realization principle for \(\{Q\}\) suffices. Otherwise put \(h=u/r\). Using the same weak-cluster floor translation \(Q+rE\) as in Leonetti's proof of Theorem 1.8, we seek a compact family \(E\) of probabilities with atom envelopes \(h\) and zero; applying the realization principle to \(Q+rE\) then gives \(f,g\).

**Summable caps.** If \(H=\sum h<\infty\), let \(M=\sum h(x)\delta_x\) and take \(E=\{\nu\in\mathcal P(X):\nu\le M\}\). It is weakly closed, by the inequalities against all nonnegative continuous functions and regularity of finite measures. For each \(x\), the capacity \(H_x=\sum_{y\ne x}h(y)\) is at least one by (D). Write \(M_x=\sum_{y\ne x}h(y)\delta_y\). For either \(t=0\) or \(t=h(x)\), the probability
\[
       t\delta_x+(1-t)M_x/H_x
\]
belongs to \(E\) and has atom \(t\) at \(x\). This proves nonemptiness and both envelopes, including when a bound is met only by an infinite sum.

**Nonsummable caps.** If \(\sum h=\infty\), choose disjoint finite sets \(A_1,A_2\) with \(\sum_{a\in A_i}h(a)\ge1\). This is possible twice since deleting a finite set leaves infinite total. Normalizing the cap masses on each \(A_i\) gives a probability \(p_i\) supported there with \(p_i\{z\}\le h(z)\). Let \(\delta=\operatorname{dist}(A_1,A_2)>0\). For each \(i\) consider all probabilities
\[
 t\delta_x+(1-t)p_i,\qquad d(x,A_i)\ge\delta/2,\quad 0\le t\le h(x). \tag{2}
\]
Their union, together with \(p_1,p_2\), is compact: the parameter sets are closed in \(X\times[0,1]\) by upper semicontinuity, and the maps into measures are continuous. Every atom obeys the cap, since the moving point and the chosen support are disjoint. At each \(x\), at least one \(A_i\) is at distance \(\ge\delta/2\) by the triangle inequality. That choice in (2) realizes \(h(x)\); one of \(p_1,p_2\) has atom zero there. This proves both envelopes without silently assuming that an unrestricted pointwise cap survives a weak limit of moving atoms.

## 5. Sufficiency: all other metric spaces

For uncountable compact \(X\) this case is already established in full by Leonetti's Theorem 1.8. For completeness, an alternate realization makes the distinction transparent: take a nonatomic probability \(p\) on \(X\) (an uncountable compact metrizable space contains a Cantor set; use the image of fair product measure). For \(r>0\), use \(E=\{t\delta_x+(1-t)p:x\in X,\ 0\le t\le h(x)\}\). Compactness follows from the closed hypograph; the two envelopes are \(h,0\) since \(p\) has no atoms. Translate by \(Q\) and scale by \(r\) on weak cluster measures as above. The case \(r=0\) is immediate.

Let \(X\) be noncompact. Escaping leftover mass along a sequence with no cluster points already appears in Leonetti's proof of Theorem 1.4 (and in another representation problem in §3 of v1); here we combine that mechanism with a single closed separable carrier and metrizable compactification to obtain joint realization in arbitrary noncompact metric spaces. There exists a sequence with no convergent subsequence in \(X\) by the metric equivalence of compactness and sequential compactness. Adjoin its range to \(P_f\) and take closure in \(X\) to get a closed separable **noncompact** carrier \(S\). Choose a metrizable compactification \(Y\) as in §3. Since \(S\) is not compact, \(Y\setminus S\) has a point \(b\). The measure \(Q\) is defined on \(Y\) by its countably many atoms in \(S\). For \(r=0\), use \(\{Q\}\) and choose the realizing sequence in \(S\). Suppose \(r>0\). In \(Y\times[0,1]\) close the set \(\{(x,t):x\in S,\ 0\le t\le h(x)\}\), obtaining \(T\). Its slice over every \(x\in S\) remains exactly \([0,h(x)]\), by upper semicontinuity in the subspace topology. Use the compact family
\[
       E=\{t\delta_z+(1-t)\delta_b:(z,t)\in T\}.
\]
On \(S\), \(\delta_b\) has no atoms. The upper atom at \(x\) is \(h(x)\) and the lower atom is zero: take \((z,t)=(x,h(x))\) and \((x,0)\) respectively; all other parameters obey the bound. Realize \(Q+rE\) with terms in \(S\), not at the point \(b\). The trace argument of §3 gives the prescribed degrees on \(S\); its closedness gives zero elsewhere in \(X\). This proof covers incomplete, non-locally-compact, and nonseparable ambient metric spaces. In particular it does not presume local compactness for a one-point compactification. This finishes the proof.

## 6. The convergent sequence, higher ranks, and discrete checks

Write \(x_0=0,\ x_n=1/n\) for \(n\ge1\). On this space the test is quite explicit: besides 2, require
\[
 u(x_0)\ge\limsup_{n\to\infty}u(x_n),\quad
 \sum_{n\ge1}u(x_n)\ge r,\quad
 u(x_0)+\sum_{n\ge1,\ n\ne k}u(x_n)\ge r\quad(k\ge1).
\]
Every other point is isolated. For \(g=0,\ f=\mathbf1_{\{0\}}\), upper semicontinuity and \(0\le f\le1\) hold, but (D) fails at zero. Mass going down the sequence is not invisible: it contributes at zero. In contrast \(g=0,\ f(0)=1/2,\ f(1/n)=2^{-n}\) is attainable, with equality on deleting zero or \(1\). No finite initial segment of the positive tail has total one. These examples separate the compact deletion bound from the simple presence of an accumulation point: the same punctured sequence \(\{1/n:n\ge1\}\) is noncompact and admits the identically zero pair, witnessed by its natural enumeration.

No induction on Cantor–Bendixson rank is required. Every countable compact metric space of any countable height is covered uniformly by §4. Here one should distinguish the Cantor–Bendixson rank of an individual point (which may be a limit ordinal, as for \(\omega^\omega\) in \([0,\omega^\omega]\)) from the first empty-derivative height of a nonempty compact scattered space (which, by the finite intersection property for nested nonempty compact derivatives, is always a successor ordinal and can never be a limit ordinal). The convergent sequence has nonempty first derivative \(\{0\}\) and empty second derivative. Any compact metric space containing a Cantor set is in the nonatomic case; noncompact spaces containing one are already covered. These statements specialize without change to Polish and separable metric spaces.

On a discrete space of size \(m\ge2\), upper semicontinuity is automatic. For finite \(m\), (D) and the upper bound in 2 become respectively \(g_i+\sum_{j\ne i}f_j\ge1\) and \(f_i+\sum_{j\ne i}g_j\le1\). **Retain \(g\le f\) as a separate condition.** The two displayed mixed inequalities alone do not imply \(g\le f\): on four points, \(g=(1/10,0,0,0)\) and \(f=(0,1/2,1/2,1/2)\) satisfy both mixed systems as well as \(\sum g\le1\le\sum f\) while reversing the first interval; on two points, \(g=(1,1)\) and \(f=(0,0)\) satisfy both mixed systems with equality while even violating both total bounds. Together with \(g\le f\), the two mixed inequalities imply \(\sum g\le1\le\sum f\), recovering the classical reachable finite probability-interval characterization (De Campos, Huete and Moral 1994; Benítez, Mantas and Abellán 2026). For countably infinite discrete \(X\) discard (D); for uncountable discrete \(X\) also require \(P_f\) countable. Thus the three discrete tests agree with the finite simplex and escaping-mass conditions. A singleton is outside the source's standing assumption; directly only \(f=g=1\) occurs there.

**Scope and attribution.** This is a ZFC mathematical proof for the two ordinary asymptotic densities, not a joint characterization for arbitrary ideals, Banach densities, or capacities. The proof does not use CH, MA, or any cardinal-invariant hypothesis. As noted in §1–§5, the compact atom-envelope identities (1), compact-convex realization (Lemma 2.2), weak-cluster floor subtraction, uncountable compact theorem (Theorem 1.8), and basic escape technique are due to Leonetti, while the finite-simplex mixed inequalities are classical reachable probability-interval conditions; the new proof contribution here is the complete countable-compact deletion-bound characterization (§3–§4) and the unified noncompact closed-carrier realization (§5). Finite computational checks illustrate and stress-test the constructions; they do not establish the infinite theorem.

**References.** P. Leonetti, *Representation of Degrees of Convergence by Nonadditive Measures*, [arXiv:2612.39853v1](https://arxiv.org/abs/2612.39853v1) and [Hexagon v1](https://hexagonmath.org/2611.00573v1), Definition 1.1, Theorem 1.4, Theorem 1.8, Lemma 2.2, §1.4, equation (13). L. Mišík and J. T. Tóth, [*On partial limits of sequences*](https://doi.org/10.1016/j.fss.2019.01.013), Fuzzy Sets and Systems 375 (2019), 179–190. L. M. de Campos, J. F. Huete, and S. Moral, [*Probability intervals: a tool for uncertain reasoning*](https://doi.org/10.1142/S0218488594000146), Int. J. Uncertainty, Fuzziness and Knowledge-Based Systems 2 (1994), 167–196. R. Benítez, C. J. Mantas, and J. Abellán, [*A review of interval-valued probability models*](https://www.mdpi.com/1099-4300/28/6/633), Entropy 28 (2026), §2.2, (6)–(10). P. Billingsley, *Convergence of Probability Measures*, 2nd ed. (1999), Theorem 2.1.

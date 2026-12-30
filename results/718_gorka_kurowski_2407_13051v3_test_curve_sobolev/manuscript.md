# Completeness and Lipschitz approximation in Newtonian spaces defined by test curves

## Abstract

Let a metric space carry a positive measure on a σ-algebra containing its Borel sets. For every $1\le p<\infty$, the ordinary and generalized test-curve Newtonian spaces of Górka and Kurowski are canonically isometric Banach spaces. Boundedly supported Lipschitz functions belonging to them are dense in their full norm. No assumption on balls, Borel hulls of measurable null sets, completeness or separability of the metric is required. Convergence almost everywhere alone does not justify evaluating limits at curve endpoints. We transfer agreement at finite-gradient points to endpoints using the symmetrized variation of each curve. For approximation we apply a known bounded Hajłasz-to-test-curve estimate to a *difference* of Lipschitz extensions with a gradient supported on a shrinking tail.

## 1. Setting

Let $(X,d)$ be a metric space and $m$ a positive measure on a σ-algebra $\mathcal A\supseteq\mathcal B(X)$. In [GK, §2] this is a Borel measure; Borel regularity would mean that every measurable set has a Borel superset of equal measure. It is not assumed. All representatives evaluated at endpoints are finite real functions on the entire space.

We use [GK, Definitions 3.19, 3.23, 3.25, 3.30, 5.1, 5.5, 5.7 and §§5.10–5.15]. A test curve $\gamma:[0,1]\to X$ has bounded variation, is right continuous on $[0,1)$, is left continuous at 1, and has a left limit in $X$ at each interior time. Write $V_\gamma(t)$ for its variation up to $t$, $\mu_\gamma=dV_\gamma$ with zero mass at 0, and $\check\gamma(t)=\gamma((1-t)^-)$ with $\gamma(0^-)=\gamma(0)$. Its symmetrized occupation measure and integral are
$$
 \nu_\gamma=\tfrac12(\gamma_\#\mu_\gamma+\check\gamma_\#\mu_{\check\gamma}),\qquad
 I_\gamma(g)=\int_X g\,d\nu_\gamma .
$$
For a family of curves of positive variation, its $p$-modulus is the infimum of $\int\rho^p\,dm$ over nonnegative extended Borel densities such that $I_\gamma(\rho)\ge1$ throughout the family. A Borel $g\ge0$ is an upper $S$-gradient of $u$ if
$$
 |u(\gamma(1))-u(\gamma(0))|\le I_\gamma(g). \tag{1}
$$
A weak gradient may fail on a modulus-zero family. Write $N=\mathcal N^{1,p}_{TC}(X)$: take measurable real $u\in L^p(m)$ admitting a weak gradient in $L^p$, and quotient by the zero space of the seminorm
$$
 \|u\|_N=\|u\|_p+\inf_{g\ {\rm weak\ for}\ u}\|g\|_p .
$$
This is not *defined* as the quotient by equality almost everywhere.

The hat in $\widehat N=\mathcal N^{1,p}_{\widehat{TC}}(X)$ does not restrict to smoother curves. Representatives are Borel. Tests are Borel measures $\pi$ on the metric test-curve space of [GK, §4] giving zero mass to zero-variation curves. In the generalized modulus, admissibility uses $\int I_\gamma(\rho)\,d\pi(\gamma)\ge1$. For almost every test measure in this modulus, the integral of the left side of (1) must not exceed the integral of the right side. Use the same seminorm and quotient with this gradient class. For any Borel representative $u$ and Borel $g\ge0$, the endpoint evaluations and the map $\gamma\mapsto I_\gamma(g)$ are Borel by [GK, Theorem 4.10], so the exceptional curve set for (1) is Borel as required by [GK, Lemma 5.13]. Applying [GK, Theorem 5.17] solely to Borel representatives and Borel differences therefore requires neither σ-finiteness nor Borel regularity of $m$, and yields a canonical isometric inclusion $\widehat N\hookrightarrow N$.

In [GK, Theorem 7.3, p. 63], without extra assumptions, $\widehat N\hookrightarrow N\to M^{1,p}$ and $\widehat N\hookrightarrow M^{1,p}$; injectivity of $N\to M^{1,p}$ is not asserted there (footnote 13). Borel regularity gives embeddings throughout. Under σ-finiteness and Borel regularity, $\widehat N\cong N\cong M^{1,p}\hookrightarrow G^{1,p}$; under doubling and Borel regularity, all four spaces are equivalent. Here $M^{1,p}$ is the Hajłasz space, not the classical rectifiable-curve Newtonian space. Corollary 7.4 gives completeness unconditionally for $G^{1,p}$, for $\widehat N$ if the **restriction** of $m$ to Borel sets is σ-finite, and for $N$ if $m$ is σ-finite and Borel regular.

**Theorem.** For every $(X,d,\mathcal A,m)$ as above and $1\le p<\infty$, the inclusion $\widehat N\hookrightarrow N$ is a surjective isometry, both spaces are complete, and their common subspace of bounded, boundedly supported Lipschitz functions belonging to the spaces is norm dense. Neither assertion concerning the two test-curve spaces in [GK, Remark 7.5, p. 64] needs an additional assumption. We make no density assertion about the separate space $G^{1,p}$.

## 2. From curve occupation to endpoint values

**Removing a null family.** For a modulus-zero family $F$ and $\delta>0$, choose admissible $\rho_i$ with $\|\rho_i\|_p<2^{-i}\delta$, $i\ge1$. Their Borel sum has norm at most $\delta$ (finite Minkowski and monotone convergence) and infinite integral on every curve of $F$ (monotone convergence for $\nu_\gamma$). Conversely $\{I_\gamma(w)=\infty\}$ has zero modulus for nonnegative Borel $w\in L^p$, by using $w/n$. These facts from [GK, Proposition 5.2] let us add an arbitrarily small-norm density to any weak gradient to obtain one valid on **all** curves. No measurability of $F$ is used. The empty family has modulus zero. If $m=0$, the constant infinity has zero base norm and infinite integral on every nonconstant curve, so both normed quotients are zero.

**Subarcs.** On the time interval, denote by $C_w$ the positive measure of symmetrized cost: its continuous part is $w(\gamma(t))\,dV_\gamma^c(t)$, and its atom at a jump is
$$
 \tfrac12 d(\gamma(t^-),\gamma(t))\,[w(\gamma(t^-))+w(\gamma(t))]. \tag{2}
$$
This follows by reversing the Stieltjes measure and using its jump sizes [GK, Proposition 3.15, Lemma 3.24, Proposition 3.32]. Its total is $I_\gamma(w)$, and $C_1=dV_\gamma$. For an all-curve gradient $w$ of $v$, the difference from $v(\gamma(0))$ to $v(\gamma(s))$ costs at most $C_w((0,s])$; to $\gamma(s^-)$ omit the terminal atom. Indeed take the subarc ending at the left limit and reparametrize it affinely [GK, Proposition 3.29]. Add the cost of the single-jump curve from the left limit to the right value if needed. A constant part has zero increment. Reversal gives the same statement from the other endpoint. In particular, the difference from either endpoint to *either trace value at any time* costs at most $I_\gamma(w)$. Using the unmodified restriction at a jump would not respect the terminal left-continuity condition.

**Endpoint transfer.** Let $A:X\to[0,\infty]$ be Borel and $E=\{A=\infty\}$. Let $u,U_j$ all have all-curve gradients bounded by $cA$ for a fixed finite $c>0$. If $U_j(y)\to u(y)$ everywhere off $E$, then convergence holds at both endpoints of each nonconstant curve with $I_\gamma(A)<\infty$.

Indeed $\nu_\gamma(E)=0$. Consider $x=\gamma(0)\in E$ and $s_0=\inf\{s:V_\gamma(s)>0\}$. The curve is constant up to its first variation. If $V_\gamma(s_0)>0$, the first variation is a jump whose left value is $x$, contradicting $\nu_\gamma(E)=0$ by (2). Thus $V_\gamma(s_0)=0$, $\gamma(s_0)=x$, and arbitrarily close to the right of $s_0$ there are $t$ with $V_\gamma(t)>0$. A nonconstant curve cannot first jump at 1. Since $\gamma_\#dV_\gamma\le2\nu_\gamma$, some $s\in(s_0,t]$ has $y=\gamma(s)\notin E$. The bound from the preceding paragraph applied to both functions and convergence at this fixed $y$ yield
$$
 \limsup_j |U_j(x)-u(x)|\le2c\,C_A((s_0,t]).
$$
The right side tends to zero as $t\downarrow s_0$ because $C_A$ is finite. Reverse the curve for the terminal endpoint. For an endpoint outside $E$ there is nothing to prove.

## 3. Approximation in the full norm

For a representative $u$ in $N$, choose a Borel all-curve gradient $g\in L^p$. A single jump between distinct $x,y$ gives
$$
 |u(x)-u(y)|\le\tfrac12 (g(x)+g(y))d(x,y). \tag{3}
$$
Consequently $u$ is Lipschitz on each Borel layer $\{g\le n\}$ and therefore is Borel relative to their union $\{g<\infty\}$. Define $A=\max(g,|u|)$ on the union and $A=\infty$ elsewhere. This is Borel and belongs to $L^p$. This construction does not require a Borel hull for an arbitrary measurable null set.

Following the joint sublevel and clipping template of Hajłasz [H, §4, Theorem 5, pp. 408–409] and the McShane extension in [GK, proof of Theorem 6.9, (6.4)–(6.9)], let $D_k=\{A\le k\}$ for each positive integer $k$. Extend $u|_{D_k}$ by $x\mapsto\inf_{y\in D_k}(u(y)+kd(x,y))$, then project to $[-k,k]$ to obtain $U_k$. If $D_k$ is empty use zero. By (3) this is a $k$-Lipschitz extension; it equals $u$ on $D_k$, and $|U_k|\le A$ everywhere, so $U_k\in L^p$ even when all balls have infinite measure.

We invoke [GK, **Lemma 6.8**, pp. 52–55]: if a bounded Borel $b\ge0$ satisfies $|v(x)-v(y)|\le(b(x)+b(y))d(x,y)$ everywhere for a measurable real $v$, then $18b$ is an all-curve upper $S$-gradient of $v$. This lemma uses no hypothesis on the base measure $m$. Note one minor printing slip in [GK, p. 55]: the final jump gluing display writes a factor $1/2$ in front of the jump size $\phi(b_-+b_+)$, whereas the hypothesis gives $\phi(b_-+b_+)$; combining this with the two one-sided endpoint penalties $8\phi b_\pm$ still yields $(8+1)\phi(b_-+b_+)=9\phi(b_-+b_+)=18 C_b(\{t\})$, leaving the constant $18$ unchanged. Independently, for any $\eta>0$, cutting $\gamma$ at the finitely many jumps of length $h>\eta$ and applying [GK, Lemma 6.7, pp. 49–52] with $M=\eta$ on each complementary subarc gives $16$ times the subarc cost plus $8\eta b$ at each cut end; at each removed jump of length $h>\eta$, the two penalties $8\eta(b_-+b_+)\le 8h(b_-+b_+)$ plus the pair bound $h(b_-+b_+)$ contribute at most $9h(b_-+b_+)=18 C_b(\{t\})$, and letting $\eta\downarrow 0$ sends the outer endpoint penalties $8\eta(b(\gamma(0))+b(\gamma(1)))$ to zero by boundedness of $b$.

For $v=U_k$ take $b=\min(A,k)$: when both points belong to $D_k$, use (3); otherwise use the Lipschitz bound. Thus $18A$ is a common all-curve gradient. Off $E=\{A=\infty\}$ the extensions eventually agree with $u$. Endpoint transfer with $c=18$ applies to each curve of finite $A$-cost.

For $j\ge k$ set $v=U_j-U_k$, and set $B_k=4A$ on $\{A>k\}$ and zero elsewhere. If both points belong to $D_k$, $v$ is zero at both. If both are outside, the pair bounds for $U_j,U_k$ give $2(A(x)+A(y))d(x,y)$. If only $x$ is outside, this is at most $4A(x)d(x,y)$. Thus $B_k$ satisfies the pair bound for $v$. It can be capped at $j+k$: if either value exceeds the cap, the global $(j+k)$-Lipschitz bound suffices. Lemma 6.8 gives
$$
 |v(\gamma(1))-v(\gamma(0))|\le18 I_\gamma(B_k).
$$
For $I_\gamma(A)<\infty$, take the endpoint limits as $j\to\infty$. The excluded curves have modulus zero. Hence $18B_k$ is a weak gradient of $u-U_k$. Also $|u-U_k|\le2A\,\mathbf1_{\{A>k\}}$, giving
$$
 \|u-U_k\|_N\le74\|A\,\mathbf1_{\{A>k\}}\|_p\longrightarrow0. \tag{4}
$$
The limit follows by dominated convergence for $A^p$. For Borel $u$ this is also the estimate in $\widehat N$ by Theorem 5.17. It bounds a gradient of the **error**, not the difference of two gradient norms.

For bounded support fix such a $U=U_k$, a base point $o$, and $R\ge1$. Put $\zeta_R=\min(1,\max(0,d(o,\cdot)/R-1))$. The approximant $U(1-\zeta_R)$ is bounded, Lipschitz and supported in the closed $2R$-ball; the error $U\zeta_R$ has pair gradient
$$
 H_R=(A+|U|/R)\,\mathbf1_{\{d(o,\cdot)>R\}},
$$
defined to be zero on the complementary set. When both points are exterior, use the product difference, the pair gradient $A$ of $U$, and the $1/R$-Lipschitz bound for $\zeta_R$. For a mixed pair with exterior point $x$, use $|U(x)|\zeta_R(x)\le |U(x)|d(x,y)/R$. For two interior points the error vanishes. Cap $H_R$ at the global Lipschitz bound $k+k/R$ of the product and apply Lemma 6.8. Dominated convergence gives $\|H_R\|_p+\|U\zeta_R\|_p\to0$. This proves density in each space. The empty space is immediate.

## 4. Completeness and coincidence of the spaces

It suffices to treat Cauchy sequences from the common Lipschitz subspace, since any Cauchy sequence can be approximated termwise with errors tending to zero. Select a subsequence $f_1,f_2,\ldots$ whose differences $v_i=f_{i+1}-f_i$ have all-curve Borel gradients $q_i$ satisfying $\|v_i\|_p+\|q_i\|_p\le2^{-i}$; reserve slack in selecting the subsequence and use the small-cost lift. Put
$$
 W=\sum_{i\ge1}(|v_i|+q_i),\qquad Q_k=\sum_{i\ge k}q_i.
$$
Both are Borel. Finite Minkowski and monotone convergence give $\|W\|_p\le1$ and $\|Q_k\|_p\le2^{1-k}$, with the analogous bound for the tail of $\sum |v_i|$. Define $f=f_1+\sum_i v_i$ where the series converges absolutely and $f=0$ elsewhere. This defines a finite Borel function. Absolute convergence holds almost everywhere and $\|f-f_k\|_p\le2^{1-k}$.

Fix any nonconstant $\gamma$ with $I_\gamma(W)<\infty$. There is a trace value $y$ on one orientation with $W(y)<\infty$: indeed $\nu_\gamma(X)=V_\gamma(1)>0$ and $\nu_\gamma(\{W=\infty\})=0$. For either endpoint $x$, the subarc bounds give
$$
 \sum_i |v_i(x)|\le \sum_i |v_i(y)|+\sum_i I_\gamma(q_i)
 \le W(y)+I_\gamma(W)<\infty .
$$
The representative $f$ therefore uses the actual series at both endpoints. Summing (1) over finite tails and passing to the endpoint limits proves that $Q_k$ is a weak gradient of $f-f_k$; the exceptional curves have zero modulus. Thus $\|f-f_k\|_N\le2^{2-k}$, and the same holds in $\widehat N$ since all these functions are Borel. The whole Cauchy sequence converges. In particular, $\widehat N$ is complete and its image is closed in $N$; Section 3 puts a dense subspace in this image, proving surjectivity.

All base integrals used only Minkowski for $p\ge1$, monotone convergence and dominated convergence; continuity from above was used only for a finite *curve cost*. No product measure or Fubini interchange involving $m$ occurs. The same proof works at $p=1$ without uniform convexity, reflexivity or a different approximation argument.

## 5. Scope and examples

**Energy versus norm and prior genealogy.** For classical rectifiable-curve Sobolev spaces, Ambrosio–Gigli–Savaré [AGS, Theorem 7.3, §§8.2–8.3] prove approximation in energy for $1<p<\infty$, including the complete separable locally finite setting discussed there. Convergence of slopes of approximants to a weak gradient is not convergence in Sobolev norm of the error. Eriksson-Bique [EB, Theorem 1.1 and Remark 1.2] proves energy approximation for $1\le p<\infty$ for complete separable spaces with Radon measure positive and finite on balls and explicitly distinguishes the two modes of convergence. Hajłasz [H, §4, Theorem 5] introduced joint value/gradient sublevels, clipping, and tail-supported control in the pointwise-pairwise norm; Jiang, Shanmugalingam, Yang, and Yuan [JSYY, Theorem 1.3] studied the relation between Hajłasz and classical rectifiable-curve upper gradients; and Górka and Kurowski [GK, Theorem 6.9, (6.4)–(6.9)] used McShane extensions and finite-cost traces in the test-curve setting under regularity and σ-finiteness. Here single-jump tests give the Borel layers without regularity, while applying the bounded pair-to-curve lemma to the *difference* $U_j-U_k$ together with endpoint transfer yields unrestricted full-norm density and completeness.

**What fails under stronger interpretations.** The theorem rules out a counterexample to ordinary Lipschitz density in its stated class. However, bounded support cannot be replaced by compact support. Let $X=(0,1)\cap\mathbb Q$, enumerate it by $x_n$ for $n\ge1$, and give $x_n$ mass $2^{-n}$. The constant one belongs to both spaces and has norm one. Any nonzero continuous function forces its support to contain a relatively open rational interval. A sequence in that interval converging to an interior irrational in $\mathbb R$ has no convergent subsequence in $X$. Thus every compactly supported continuous function is zero; distance from one to the compactly supported Lipschitz functions is exactly one.

The absence of regularity assumptions can be witnessed nontrivially. Adjoin to the preceding rational component the interval $J=[2,3]$ at its usual Euclidean distance, and choose a non-Borel subset $S$ of $J$ (one exists by the cardinality of the Borel σ-algebra). On the full power set keep the rational atom masses and add a measure which is zero on sets disjoint from $J\setminus S$ and infinite on sets meeting it. This is countably additive: a union meets the fixed set if and only if one of its summands does. Singletons in $J\setminus S$ prevent σ-finiteness. The null set $S$ has no Borel null hull: intersecting such a hull with $J$ would give exactly $S$. Nevertheless the indicator of the rational component is a nonzero Lipschitz Sobolev function: it has finite base norm and its own indicator is a bounded pair gradient because the two components are at distance at least one; use Lemma 6.8. The theorem applies to this nonregular measure itself, not to a tacit regularization of it.

For another distinction let $X=\{0\}\cup\{1/n:n\ge1\}$, with Euclidean distance, $m(\{0\})=1$, $m(\{1/n\})=n^{-2}$. Continuous curves are constant because the space is totally disconnected. Thus the classical rectifiable-curve Newtonian space is $L^p$ with zero gradient. Give $1/n$ alternating values 0 and 1 and put $u(0)=0$. Every atom fixes its value. By a one-jump test any all-curve gradient must satisfy $g(1/n)+g(1/(n+1))\ge2n(n+1)$. At least one value is at least $n(n+1)$; the disjoint pairs for odd $n$ each contribute at least $[n(n+1)]^p/(n+1)^2\ge n/(n+1)$ to its $p$-energy. This diverges even for $p=1$. By the small-cost lift no weak gradient lies in $L^p$. Classical and test-curve spaces differ even on this compact, finite-measure atomic space.

**Quantitative windows.** In a finite metric space every BV curve has only finitely many jumps and is otherwise constant: any change between distinct values costs at least the minimum separation. Pair inequalities therefore suffice. For a single jump of length $d$ between atoms of masses $a,b>0$, admissibility reads $r+s\ge2/d$. Linear minimization yields modulus $2\min(a,b)/d$ for $p=1$; for $p=2$ completing the square gives $4ab/[d^2(a+b)]$, attained at $(2b/[d(a+b)],2a/[d(a+b)])$. Exactly the same minima hold for the generalized modulus of the singleton Dirac test at this curve. For coordinates $(0,2,5,9)$, weights $(1,2,3,4)$, values $u=(1,-2,4,0)$ and gradient $g=(3,1,3,1)$, every pair satisfies (1). The error of $f_n=(1-2^{-n})u$ has gradient $2^{-n}g$.

On positive integers with unit discrete distance and masses $2^{-i}$, take $u(i)=i$ and $g(i)=2i$. For $A=\max(g,|u|)$, the layer $A\le2k$ is $\{1,\ldots,k\}$. The clipped extension equals $i$ there and $2k$ elsewhere. At $p=1$ the integral of $A$ over the tail is $2(k+2)2^{-k}$; at $p=2$ the integral of $A^2$ there is $4(k^2+4k+6)2^{-k}$, by the geometric-series moments. Thus (4) gives explicit norm error bounds. Finite rational checks exemplify these identities and do not substitute for the proof on arbitrary spaces.

## References

[GK] P. Górka and K. Kurowski, *New characterizations of first order Sobolev spaces*, Ann. Funct. Anal. **17**, article 47 (2026), [published article](https://doi.org/10.1007/s43034-026-00519-8).

[H] P. Hajłasz, *Sobolev spaces on an arbitrary metric space*, Potential Anal. **5** (1996), 403–415, [author's copy](https://sites.pitt.edu/~hajlasz/OriginalPublications/Hajlasz-Sobolev-PotAnal-5-1996-403-415.pdf).

[JSYY] R. Jiang, N. Shanmugalingam, D. Yang and W. Yuan, *Hajłasz gradients are upper gradients*, J. Math. Anal. Appl. **422** (2015), no. 1, 397–407, [preprint](https://arxiv.org/abs/1307.5134).

[AGS] L. Ambrosio, N. Gigli and G. Savaré, *Density of Lipschitz functions and equivalence of weak gradients in metric measure spaces*, Rev. Mat. Iberoam. **29** (2013), 969–996, [publisher](https://ems.press/journals/rmi/articles/12165), [preprint](https://arxiv.org/abs/1111.3730).

[EB] S. Eriksson-Bique, *Density of Lipschitz functions in energy*, Calc. Var. Partial Differential Equations **62**, article 60 (2023), [publisher](https://doi.org/10.1007/s00526-022-02395-1), [preprint](https://arxiv.org/abs/2012.01892).

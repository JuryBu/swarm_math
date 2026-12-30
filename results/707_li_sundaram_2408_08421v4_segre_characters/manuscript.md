# Three diagonal character questions for Boolean Segre powers

**Abstract.** Li and Sundaram asked whether the coefficient of $e_n$ in the diagonal homology characteristic of a Boolean Segre power is one, whether increasing the number of factors induces an equivariant inclusion, and whether the irreducible support stabilizes at the square [2, Conjectures 4.24–4.26]. We derive the first and third assertions from their character formulas and split the inclusion in the second by a poset retraction. The mechanism behind full support is an explicit regular sector: for $t\ge 2$, projecting onto the sign-isotypic component of the first factor yields $\varepsilon\boxtimes R^{\boxtimes(t-1)}$, which restricts on the diagonal to $(n!)^{t-2}$ copies of the regular representation. Using fixed-chain Euler traces, we also record rank-selected character formulas for powers of a long cycle and for multiplication by field elements on subspace lattices, and we reconcile a discrepancy in the quartic coefficient formula between the published ECA paper [2] and its earlier FPSAC extended abstract [4] (which already printed the correct closed form).

## 1. What the long cycle detects

Fix $n,t\ge1$. Write $B_n$ for the Boolean lattice of subsets of $[n]$. The Segre power $B_n^{(t)}$ consists of $t$-tuples of subsets of equal cardinality, ordered by coordinatewise inclusion [2, Definition 2.1]. For $J\subseteq[n-1]$, take the order complex on the proper elements whose common rank belongs to $J$. Denote its reduced rational homology in degree $|J|-1$ by $V_t(J)$, and write $V_t=V_t([n-1])$, with the augmented convention $\widetilde H_{-1}(\{\varnothing\})=\mathbb Q$ when $J=\varnothing$. The equal-rank construction preserves Cohen–Macaulayness [1, Theorem 1], so the rank-selected complexes have reduced homology concentrated in top degree $|J|-1$ [2, §§4–5]. The product group $S_n^t$ permutes $[n]$ independently in each coordinate. Throughout, $\operatorname{ch}$ denotes the ordinary Frobenius characteristic after restriction to the diagonal subgroup $S_n\le S_n^t$.

**Proposition 1 (coefficient detector).** For every $S_n$-character $\chi$, with $c$ an $n$-cycle,
$$
 [e_n]\operatorname{ch}(\chi)=(-1)^{n-1}\chi(c).
$$
*Proof.* In the Frobenius expansion $\operatorname{ch}(\chi)=\sum_{\mu\vdash n}\chi(\mu)p_\mu/z_\mu$ (where $z_\mu=\prod_i i^{m_i}m_i!$), if $\ell(\mu)>1$ then every factor $p_{\mu_j}$ lies in $\mathbb Q[e_1,\ldots,e_{n-1}]$ and cannot contribute to $e_n$. By Newton's identities $[e_n]p_n=(-1)^{n-1}n$, and $z_{(n)}=n$. Equivalently, under the Hall inner product $\{h_\lambda\}$ is dual to $\{m_\lambda\}$, so applying the involution $\omega$ gives the dual element of $e_n$ as $\omega m_{(n)}=(-1)^{n-1}p_n$. $\square$

**Corollary 2 (Conjecture 4.24 of [2]).** $[e_n]\operatorname{ch} V_t=1$.

*Proof.* By [2, Theorem 4.20(3), p. 15], the diagonal trace at $c$ is $\sum_{\lambda\vdash n} c_\lambda M^\lambda(c)^t$, where $M^\lambda$ is the permutation character on ordered set partitions with block sizes $\lambda_i$. Since the long cycle $c$ has a single orbit on $[n]$, the only fixed ordered block decomposition is the single-block partition $\lambda=(n)$. Hence $\chi_{V_t}(c)=c_{(n)}=(-1)^{n-1}$ by [2, Definition 4.11, p. 12]. Proposition 1 yields $[e_n]\operatorname{ch} V_t=1$. (Thus Conjecture 4.24 is a direct specialization of [2, Theorem 4.20(3)].) $\square$

A fixed-chain argument (following Stanley's Lefschetz trace framework [5, Theorem 1.1, eqs. (3)–(4)]) yields the rank-selected sign simultaneously. A strict chain fixed setwise by $c$ is fixed vertex by vertex because ranks are strictly increasing, so there is no orientation sign on fixed simplices. Because $c$ fixes no proper nonempty subset of $[n]$, the proper part has no $c$-fixed vertices, and only the augmented chain in degree $-1$ contributes (with trace $-1$). Comparing alternating traces on augmented chains and reduced homology concentrated in degree $|J|-1$ gives
$$
 \chi_{V_t(J)}(c)=(-1)^{|J|},\qquad
 [e_n]\operatorname{ch} V_t(J)=(-1)^{n-1+|J|},
$$
including the empty rank set $J=\varnothing$ and $n=1$.

## 2. A split inclusion and a regular summand

**Proposition 3 (Conjecture 4.25 of [2]).** Repeating the last coordinate defines $s(x_1,\ldots,x_t)=(x_1,\ldots,x_t,x_t)$ and forgetting the last coordinate defines $r(x_1,\ldots,x_t,x_{t+1})=(x_1,\ldots,x_t)$. Both maps preserve common ranks and strict order, send proper elements to proper elements, commute with the diagonal $S_n$-action, and satisfy $rs=\mathrm{id}$. Passing to order complexes and reduced homology gives $r_*s_*=\mathrm{id}$ on every rank-selected homology group $V_t(J)$ (yielding a diagonal-equivariant direct-sum splitting $V_{t+1}(J)=\operatorname{im}s_*\oplus\ker r_*$).

This retraction works for any bounded graded poset with rank-preserving automorphisms and over any coefficient ring (in particular $\mathbb Z$), without requiring shellability or averaging.

**Proposition 4 (a regular sector; Conjecture 4.26 of [2]).** Let $R=\mathbb Q[S_n]$ be the regular representation and $\varepsilon$ the sign representation of $S_n$. For every $t\ge 2$, the full sign-isotypic summand of $V_t$ with respect to the *first* coordinate action of $S_n$ inside $S_n^t$ is
$$
 \varepsilon\boxtimes R^{\boxtimes(t-1)}.
$$
*Proof.* By [2, Theorem 4.13(1), p. 12], the product characteristic of $V_t$ is $\sum_{\lambda\vdash n} c_\lambda \prod_{i=1}^t h_\lambda(X^{(i)})$. Applying the sign-isotypic projector in the first factor alone uses Frobenius reciprocity: $\langle \varepsilon, M^\lambda\rangle = \dim \varepsilon^{S_\lambda}$ vanishes whenever $\lambda$ has a block of size at least $2$ (as a transposition in that block acts by $-1$ on $\varepsilon$), and equals $1$ for $\lambda=(1^n)$ (note that [2, p. 14] already uses $\langle h_\lambda, e_n\rangle = \delta_{\lambda,1^n}$ simultaneously in all factors to recover Corollary 4.3; here we project only in the first alphabet while leaving the remaining $t-1$ alphabets intact). The surviving coefficient is $c_{(1^n)}=1$, and each of the remaining $t-1$ factors contributes $h_1^n=\operatorname{ch}(R)$. In characteristic zero this projection yields an actual $S_n^t$-direct summand of $V_t$, without assuming positivity of individual signed terms in the expansion. $\square$

Restricting $\varepsilon\boxtimes R^{\boxtimes(t-1)}$ to the diagonal $S_n\le S_n^t$ gives a character equal to $(n!)^{t-1}$ at the identity and $0$ off the identity, i.e., precisely $(n!)^{t-2}$ copies of the regular representation $R$. Since $\mathbb Q[S_n]$ splits completely, already at $t=2$ every irreducible Specht module $S^\lambda$ occurs in $V_2$ with multiplicity at least $\dim S^\lambda$ (cf. [8, Theorem 4.1] for an earlier recursive approach to $t=2$). This proves Conjecture 4.26 for all $t\ge 3$ with an explicit uniform multiplicity lower bound (while not claiming that $V_t$ is purely regular; e.g., $\dim V_2=19$ for $n=3$, whereas $|S_3|=6$).

## 3. Cyclic restriction and general elementary coefficients

For $d\mid n$, write $m=n/d$, $J_d=\{r/d:r\in J,\ d\mid r\}$, and $b_m^{(t)}(K)=\dim V_t(K)$ for the ground set $[m]$. If $g\in S_n$ has cycle type $(d^m)$, its invariant subsets are precisely unions of its $m$ orbits, multiplying cardinality by $d$; hence the fixed subposet at ranks $J$ is isomorphic to the rank-$J_d$ subposet of $B_m^{(t)}$. Comparing reduced Euler characteristics [5, Theorem 1.1] gives
$$
 \chi_{V_t(J)}(g)=(-1)^{|J|-|J_d|} b_m^{(t)}(J_d).
$$
For any power $c^a$ of an $n$-cycle, taking $m=\gcd(a,n)$ and $d=n/m$ determines the entire cyclic-subgroup restriction from smaller Boolean Betti numbers (with sign $(-1)^{n-m}$ for full rank $J=[n-1]$).

For an arbitrary permutation of cycle type $\mu\vdash n$ and $I\subseteq J$, let $\alpha(I)$ be the sequence of successive positive gaps from $0$ through $I$ to $n$, and let $A_{\mu,\alpha}$ count assignments of the *distinguishable* cycles of $\mu$ to ordered bins of capacities $\alpha_i$ (each cycle occupying its length). Fixed flags of ranks $I$ correspond bijectively to such assignments independently in each coordinate (matching the brick-tabloid interpretation in [2, Remark 4.21] and rank-selection in [2, Theorems 4.20 and 5.1]), giving
$$
 T_\mu=\chi_{V_t(J)}(\mu)=\sum_{I\subseteq J}(-1)^{|J|-|I|} A_{\mu,\alpha(I)}^t.
$$
Setting $P_r(E)=\sum_{\eta\vdash r}(-1)^{r-\ell(\eta)}\frac{r(\ell(\eta)-1)!}{\prod_i m_i(\eta)!}\prod_j E_{\eta_j}$ (from expanding $\log(1+\sum_{i\ge1}e_i u^i)=\sum_{r\ge1}(-1)^{r-1}p_r u^r/r$), every elementary-basis coefficient is given by the change-of-basis identity
$$
 [e_\lambda]\operatorname{ch} V_t(J) = [E_\lambda]\sum_{\mu\vdash n}\frac{T_\mu}{z_\mu}\prod_{r\in\mu} P_r(E),\qquad E_\lambda=\prod_i E_{\lambda_i}.
$$
In general $\operatorname{ch} V_t(J)$ is not $e$-positive: for $n=4$, $t=2$, and full rank $J=[3]$, the coefficient of $e_{211}$ is $-1$.

## 4. Reconciliation of the quartic coefficient formula

Set $n=4$, $J=[3]$, and $k=2^{t-1}-1$. In conjugacy-class order $(1^4, 211, 22, 31, 4)$, the five Young permutation characters $M^\lambda$ indexed by $(4, 31, 22, 211, 1^4)$ have rows $(1,1,1,1,1)$, $(4,2,0,1,0)$, $(6,2,2,0,0)$, $(12,2,0,0,0)$, and $(24,0,0,0,0)$, with coefficients $c_\lambda=(-1,2,1,-3,1)$. Taking $t$-th powers entrywise gives
$$
 (\chi(1^4),\chi(211),\chi(22),\chi(31),\chi(4))=(D_t,-1,2^t-1,1,-1),\qquad
 D_t=24^t-3\cdot 12^t+6^t+2\cdot 4^t-1.
$$
Since $\operatorname{ch}(\varepsilon\otimes M^\lambda)=e_\lambda$, solving the resulting triangular system directly yields
$$
 \operatorname{ch} V_t=e_4+k(e_{22}-e_{211})+\gamma(t)e_{1111},\qquad
 \gamma(t)=\frac{D_t-1+6k}{24}.
$$
For $t\ge 2$, collecting terms by base gives
$$
 \gamma(t)=\frac{4^{t-1}-1}{3}+\frac{3\cdot 6^{t-2}+2^{t-2}}{2}-18\cdot 12^{t-2}+24^{t-1},
$$
which agrees identically with the closed formula already published by Li and Sundaram in their FPSAC 2025 extended abstract [4, Proposition 4.13(3), p. 10] (values $\gamma(1),\ldots,\gamma(7)=0,9,375,11309,301085,7591669,186637045$). In the journal version [2, Proposition 4.23(3) and proof, p. 16] (and similarly in arXiv v4, p. 19), three typographical errors entered during transcription from [4]: (i) the $t$-th internal power of the regular characteristic $h_1^4$ is printed as $24^t h_1^4$ rather than $24^{t-1} h_1^4$; (ii) the dimension formula omits the factor $24$ multiplying $\gamma(t)$; (iii) the printed closed formula for $\gamma(t)$ differs from the true value (and from [4]) by $12^{t-2}-2^{t-2}$ (evaluating to $385$ at $t=3$, whereas the sequence in [2] correctly prints $375$ and drops the leading digit `3` of `301085` as `01085`). These typographical slips affect only Proposition 4.23(3) and do not affect Theorems 4.13 or 4.20 of [2].

## 5. Subspace-lattice cyclic trace and coordinate-swap contrast

Replace $B_n$ by the subspace lattice of $\mathbb F_q^n$, and let $U_{n,q,t}(J)$ denote its rank-selected top homology under the diagonal action of $\operatorname{GL}_n(q)$ (which is Cohen–Macaulay by [1, Theorem 1], [2, §2], and [3, Theorems 2.7–2.8, 3.4], with single-factor Betti numbers from Stanley [6, Theorem 3.1, p. 345]). Identify $\mathbb F_q^n$ with the extension field $\mathbb F_{q^n}$, let $g$ be multiplication by $a\in\mathbb F_{q^n}^\times$, and set $d=[\mathbb F_q(a):\mathbb F_q]$, $m=n/d$. As already noted in the single-coordinate cyclic sieving analysis of Reiner, Stanton, and White [7, §9, eq. (9.1) and Theorem 9.4], an $\mathbb F_q$-subspace is $a$-invariant if and only if it is an $\mathbb F_{q^d}$-subspace, so the fixed flags of dimension-set $I\subseteq J_d$ in one coordinate are counted by the Gaussian multinomial coefficient ${m\brack\alpha(I)}_{q^d}$. Passing to the $t$-fold simultaneous rank-selected Segre power and comparing reduced Euler traces [5, Theorem 1.1] gives
$$
 \operatorname{tr}(g\mid U_{n,q,t}(J))=(-1)^{|J|-|J_d|}\dim U_{m,q^d,t}(J_d),
 \qquad \dim U_{m,q^d,t}(K)=\sum_{I\subseteq K}(-1)^{|K|-|I|}{m\brack\alpha(I)}_{q^d}^{\,t}.
$$
For a Singer generator ($d=n$), the full-rank trace is $(-1)^{n-1}$, and the split retraction of Proposition 3 persists $\operatorname{GL}_n(q)$-equivariantly.

However, this Singer trace does *not* imply $[e_n]=1$ upon restriction to the coordinate-permutation subgroup $S_n\le\operatorname{GL}_n(q)$. Already for $n=2$, swapping the two basis vectors fixes two eigenlines $\langle(1,1)\rangle,\langle(1,-1)\rangle$ in odd characteristic and one line $\langle(1,1)\rangle$ in characteristic two; the trace on $\widetilde H_0$ is therefore $2^t-1$ (odd $q$) or $0$ (even $q$), so Proposition 1 yields $[e_2]=1-2^t$ or $0$, never $1$.

## References

1. A. Björner and V. Welker, *Segre and Rees products of posets, with ring-theoretic applications*, Journal of Pure and Applied Algebra **198** (2005), nos. 1–3, 43–55. DOI: [10.1016/j.jpaa.2004.11.013](https://doi.org/10.1016/j.jpaa.2004.11.013).
2. Y. Li and S. Sundaram, *Homology of Segre powers of Boolean and subspace lattices*, Enumerative Combinatorics and Applications **5** (2025), no. 3, Article S2R19, 1–21. DOI: [10.54550/ECA2025V5S3R19](https://doi.org/10.54550/ECA2025V5S3R19); [arXiv:2408.08421v4](https://arxiv.org/abs/2408.08421v4) (11 Dec 2025; Proposition 4.23(3) typos unamended there).
3. Y. Li and S. Sundaram, *Segre powers of posets preserve EL-shellability*, Order **43** (2026), no. 1, Article 16. DOI: [10.1007/s11083-026-09730-7](https://doi.org/10.1007/s11083-026-09730-7); [arXiv:2512.10297v1](https://arxiv.org/abs/2512.10297v1).
4. Y. Li and S. Sundaram, *Rank-selected Segre powers of the Boolean lattice*, Séminaire Lotharingien de Combinatoire **93B** (2025), Article 151, 12 pp. (FPSAC 2025).
5. R. P. Stanley, *Some aspects of groups acting on finite posets*, Journal of Combinatorial Theory, Series A **32** (1982), no. 2, 132–161.
6. R. P. Stanley, *Binomial posets, Möbius inversion, and permutation enumeration*, Journal of Combinatorial Theory, Series B **20** (1976), no. 3, 336–356.
7. V. Reiner, D. Stanton, and D. E. White, *The cyclic sieving phenomenon*, Journal of Combinatorial Theory, Series A **108** (2004), no. 1, 17–50.
8. Y. Li, *A $q$-analogue of a result of Carlitz, Scoville and Vaughan via the homology of posets*, Algebraic Combinatorics **6** (2023), no. 2, 457–469. DOI: [10.5802/alco.265](https://doi.org/10.5802/alco.265).

# The exact eventual period of the rational Frege map

**Abstract.** In the modified Frege allocation rule, add a fixed probability vector to the scores, select a largest coordinate, and subtract one from it. If the probabilities are positive rationals with least common denominator \(Q\), every real initial state has least eventual period \(Q\), for every fixed single-valued selection. This resolves Problem 6.3 of Conze, Janson and Öberg [1, v1] in full generality across all dimensions, all real initial vectors, and all fixed state-dependent selectors. The proof uses an extremal round on a finite cycle: at the round with the lowest winning score, all pre-election scores lie in one half-open interval of length one, enabling a zero-sum integer-difference closure without assuming zero initialization, ergodicity, small-cube attraction, or integer-translation equivariance.

## Setting

Let \(m\ge2\), let \(q_1,\ldots,q_m\) be positive integers of collective gcd one, put \(Q=\sum_i q_i\), and set \(p_i=q_i/Q\). Write \(e_i\) for the coordinate unit vectors. Fix any function
\[
 \theta:\mathbb R^m\longrightarrow\{1,\ldots,m\},\qquad
 s_{\theta(s)}=\max_i s_i.
\]
The post-election state starts at any \(z(0)=u\in\mathbb R^m\). In round \(t\ge1\) let
\[
 s(t)=z(t-1)+p,\quad w(t)=\theta(s(t)),\quad
 z(t)=s(t)-e_{w(t)}=T(z(t-1)).
\]
Thus \(s(t)\) is the pre-election state. A function of the entire score vector is allowed: this includes a choice depending only on the set of maximizers and, more particularly, a fixed priority order. Since \(s=z+p\) is a bijective change of input, a state-dependent selection formulated for \(z\) is equally covered. We do not allow an external clock, mutable memory, or fresh random choices that can yield different winners on repeated visits to the identical score vector. The distinction is explicit in [1, §2.3, Remark 2.3]. We do not normalize the sum of the initial scores.

**Theorem.** For these data there is an \(N\ge0\) such that \(T^{n+Q}u=T^n u\) for every \(n\ge N\). The least positive integer with this eventual-period property is \(Q\).

### 1. A finite orbit and a necessary period

Two-sided boundedness for arbitrary initial states is already established in [1, Theorem 5.2(i)]; for self-containedness, the argument below adapts the winning-score lower-bound observation in [1, proof of Theorem 3.1] directly to arbitrary initial sums. Write \(S=\sum_i u_i\). Every post-election sum is \(S\) and every pre-election sum is \(S+1\): the added coordinates sum to one and exactly one unit is removed. In every round the winner's pre-election score is at least \((S+1)/m\). After the deduction its score is therefore at least \(B=(S+1)/m-1\). Unselected coordinates increase. Induction gives \(z_i(t)\ge L_i:=\min(u_i,B)\) at all times. The fixed sum also gives \(z_i(t)\le S-\sum_{j\ne i}L_j\).

Let \(r_i(a,b)\) count wins of \(i\) in rounds \(a+1,\ldots,b\) for integers \(0\le a\le b\). Telescoping the update gives
\[
 z_i(b)-z_i(a)=(b-a)p_i-r_i(a,b). \tag{1}
\]
In particular, the bounded coordinate \(z_i(t)\) belongs to \(u_i+Q^{-1}\mathbb Z\), a discrete translate even if \(u_i\) is irrational. Each coordinate takes only finitely many values. The deterministic orbit must enter a cycle. Let \(P\) be its least period, and extend the cycle and its chosen winners periodically to all integral times. Over one turn, (1) gives \(r_i(t,t+P)=Pq_i/Q\). Thus every coordinate wins at least once per turn, and \(Q\mid Pq_i\) for all \(i\). Integers \(a_i\) exist with \(\sum_i a_iq_i=1\), so \(Q\mid\sum_i a_iPq_i=P\). This recovers the divisibility part of [1, Theorem 6.4] without appealing to bounds on an attractor.

### 2. The least winning score pins one phase

On this bi-infinite cycle define
\[
 M=\min_{1\le t\le P}\max_i s_i(t).
\]
Choose \(t_*\) attaining the minimum. We first claim that **at every round of the cycle**,
\[
 s_i(t)>M-1 \qquad (1\le i\le m). \tag{2}
\]
Fix \(t,i\). There is a last round \(h<t\) at which \(i\) won, since there is at least one such round in \([t-P,t-1]\). It had \(s_i(h)=\max_j s_j(h)\ge M\). After losing one unit there, coordinate \(i\) suffers no further deduction before the pre-election state in round \(t\). Consequently
\[
 s_i(t)=s_i(h)-1+(t-h)p_i\ge M-1+(t-h)p_i>M-1 .
\]
The strict inequality uses both \(h<t\) and \(p_i>0\); \(t\) itself is not included in the previous wins.

By the definition of the pivot \(t_*\), we also have \(s_i(t_*)\le M\) for every \(i\). Thus \(s_i(t_*)\in(M-1,M]\) simultaneously. On the other hand, (1) applied between the pre-election states, or equivalently between the post-election states one step earlier, shows
\[
 s_i(t_*+Q)-s_i(t_*)=Qp_i-r_i(t_*-1,t_*+Q-1)\in\mathbb Z. \tag{3}
\]
Equation (1) here is understood on the periodic extension; its telescoping proof is unchanged. By (2), the first score in the difference is strictly greater than \(M-1\), while the subtracted score is at most \(M\). The integer in (3) is therefore strictly greater than \(-1\), hence nonnegative. As in the closing step of [1, proof of Theorem 6.1], because both pre-election sums equal \(S+1\), these nonnegative integers sum to zero and therefore vanish coordinatewise. Subtracting the fixed vector \(p\) yields
\[
 z(t_*+Q-1)=z(t_*-1).
\]
These are states on the same cycle. Determinism propagates their equality through every subsequent iterate. In particular the least period divides \(Q\) (divide \(Q\) by \(P\) with remainder, using distinctness of the \(P\) cycle states). Together with \(Q\mid P\) this gives \(P=Q\). This proves the theorem.

## Two consequences and a boundary

* **One cycle per projected orbit and sum, for a fixed selection.** Suppose two eventual cycles have the same post-election sum and their projections in \(\mathbb R^m/\mathbb Z^m\) traverse the same orbit under addition of \(p\). Take \(M\) to be the smaller of their least winning scores. Inequality (2) holds on both cycles by the same last-win argument. At a pivot on the cycle attaining \(M\), take a pre-election state on the other cycle with the same projection; such a phase exists since pre-election projections are post-election projections translated by \(p\). Every coordinate of the second state differs from the first by a nonnegative integer, and the two sums agree. The states are equal; since the selection is fixed and common, the cycles coincide up to phase. This need not identify the same phase for two arbitrary initial states unless their projected phases also agree. In dimension \(m\in\{2,3\}\) on the zero-sum hyperplane under standard boundary conventions, an analogous uniqueness within a single absorbing fundamental tile also follows from the error-diffusion theorem of Adler, Kitchens, Martens, Pugh and Shub [7, Theorem VII.2]; the argument above establishes the uniqueness across all dimensions \(m\ge2\), all initial sums \(S\in\mathbb R\), and all fixed state-dependent selectors \(\theta\).
* **Transients need not have zero block displacement.** With \(p=(1/3,2/3)\) and \(u=(10,-10)\), candidate 1 wins the first three rounds, giving \(T^3u-u=(-2,2)\). Nor does \(T\) commute with all integer shifts: for \(p=(1/2,1/2)\) and smallest-index priority, \(T(0,0)=(-1/2,1/2)\), whereas \(T(0,1)=(1/2,1/2)\). The proof requires equality only at one recurrent phase and obtains it from the strict floor and total sum, not from equivariance.
* **Without a fixed map.** With equal two-coordinate votes and start zero, choose winner 1 on one visit to zero and winner 2 on the next, alternately. The post-election walk repeats the block \((0,0),(-1/2,1/2),(0,0),(1/2,-1/2)\). Its least period is four rather than two. This is an admissible history-dependent walk in the multivalued relation, not a counterexample to the theorem and not a claim about the orbit of a set under the set-valued operator.

## Context, precedents, and references

Several partial precedents and related techniques exist in the literature and must be clearly separated from the full answer to Problem 6.3:

* **Conze, Janson and Öberg [1]** prove two-sided boundedness for arbitrary initial states (Theorem 5.2(i)), exact period \(Q\) from zero and from the small initial cube \([0,1/m)^m\) (Theorem 6.1), and divisibility \(Q\mid P\) for every initial state (Theorem 6.4), identifying the gap as the integer lift \(T^Q x - x\) over the torus (Remark 6.5). Notably, the final step of [1, proof of Theorem 6.1] already employs the zero-sum integer-difference closure ("integers strictly greater than \(-1\) summing to zero vanish") once the state stays inside a unit-width coordinate window. The new contribution here is not that integer-closure device itself, nor the local last-win comparison (which also appears in the discrepancy upper bound of Coppersmith et al. [3, §3]), but rather the construction of an **intrinsic cycle-level pivot \(t_*\) attaining the minimal winning peak \(M\) and the uniform strict cycle floor \(s_i(t) > M-1\)**, which supplies the unit-width window on any eventual cycle (and simultaneously across any two cycles of equal sum) for arbitrary dimension, real initial state, and fixed selector.
* **Harrenstein, Lackner and Lackner [2]** analyze both the original and modified Frege election rules. Their Proposition 1 gives eventual periodicity (existence of some period \(P\), not the minimal denominator \(Q\)) for the original rule with fixed voters; more importantly, for the modified rule starting from the standard zero initialization \(z(0)=0\), their Definition 2 and upper-quota Theorem 3 give \(r_i(Q)\le \lceil Q p_i\rceil = q_i\), which together with \(\sum_i r_i(Q)=Q\) forces \(r_i(Q)=q_i\) and exact return to \(0\) after \(Q\) steps (hence minimal period \(Q\) for any fixed selector). Thus the zero-initialization special case is already implicit in [2] and is not claimed as new here; the open question in [1, Problem 6.3] concerns arbitrary real initial states \(u\in\mathbb R^m\) outside the zero-start quota regime.
* **Error diffusion on the simplex (Adler et al. [6, 7])** studies the nearest-vertex greedy lift on a simplex. For the standard simplex vertices \(e_1,\ldots,e_m\), the identity \(\|s-e_i\|^2=\|s\|^2+1-2s_i\) shows that nearest-vertex selection coincides with maximal-coordinate selection, and the integer difference lattice \(\{n\in\mathbb Z^m:\sum_i n_i=0\}\) matches our equal-sum shifts. In [7, §VI.2.2], the authors discuss rational inputs, noting that the lifted period is a multiple of the torus period and equals it inside a reflected-simplex region; without assuming ergodicity, [7, Theorem VII.2] constructs a minimal absorbing fundamental tile for non-obtuse triangles (\(d=m-1=2\), i.e. \(m=3\), and similarly \(m=2\)) and interior inputs, which implies exact period \(Q\) and fiber uniqueness in those low-dimensional zero-sum regimes. By contrast, their all-dimensional theorem [7, Theorem I.16] requires ergodicity of the torus rotation, which fails for every fixed rational vector \(p\in\mathbb Q_{>0}^m\). Hence the low-dimensional \(m\in\{2,3\}\) interior zero-sum regime has a substantial prior precedent in [6, 7], whereas the theorem here covers arbitrary dimension \(m\ge2\), arbitrary real initial state \(u\in\mathbb R^m\), and arbitrary fixed state-dependent tie-breaking \(\theta\).
* **Chairman assignment and discrepancy ([3, 4, 5]).** Coppersmith and coauthors [3] studied the same greedy update in online chairman assignment from \(z(0)=0\) and bounded its discrepancy (ordering coordinates by their most recent selection in their upper-bound proof). Meijer [4] and Tijdeman [5] studied the related optimal-distribution problem: existence of a low-discrepancy assignment uses a different feasibility rule and does not by itself force a prescribed rational greedy orbit to have minimal period \(Q\).

Our proof concerns a fixed positive rational vector and all stationary single-valued selectors; none of the computational experiments is used as a lemma, and we make no claim to being the first result on rational exact periodicity in special regimes.

1. J.-P. Conze, S. Janson and A. Öberg, [Frege's election method: discrepancy, invariant polygons and Farey geometry](https://arxiv.org/abs/2611.13996v1), arXiv:2611.13996v1 (2026), §§2, 3, 5, and 6.
2. P. Harrenstein, M.-L. Lackner and M. Lackner, [A mathematical analysis of an election system proposed by Gottlob Frege](https://doi.org/10.1007/s10670-020-00318-0), Erkenntnis **87** (2022), 2609–2644 (preprint [arXiv:1907.03643](https://arxiv.org/abs/1907.03643)), Definition 2, Proposition 1, and Theorem 3.
3. D. Coppersmith, T. Nowicki, G. Paleologo, C. Tresser and C. W. Wu, [The optimality of the online greedy algorithm in carpool and chairman assignment problems](https://doi.org/10.1145/1978782.1978792), ACM Transactions on Algorithms **7** (2011), article 37.
4. H. G. Meijer, [On a distribution problem in finite sets](https://doi.org/10.1016/1385-7258%2873%2990015-2), Indagationes Mathematicae **35** (1973), 9–17.
5. R. Tijdeman, [The chairman assignment problem](https://www.sciencedirect.com/science/article/pii/0012365X80902691), Discrete Mathematics **32** (1980), 323–330.
6. R. Adler, T. Nowicki, G. Świrszcz and C. Tresser, [Error diffusion on the simplex](https://doi.org/10.1017/S0143385709000595), Ergodic Theory and Dynamical Systems **30** (2010), 957–972.
7. R. Adler, B. Kitchens, M. Martens, C. Pugh and M. Shub, [Error diffusion on the simplex](https://www.math.stonybrook.edu/preprints/ims14-04.pdf), Stony Brook Institute for Mathematical Sciences Preprint IMS14-04 (2014), §§I.2–I.3, Theorem I.16, §VI.2.2, and Theorem VII.2.

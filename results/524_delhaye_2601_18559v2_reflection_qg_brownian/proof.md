# Escaping colours and a logistic lower bound for Brownian motion on free reflection quantum groups

## Abstract

For the standard Brownian convolution semigroup on the free reflection quantum group with colours in the integers, we prove that no finite-time marginal is normal in the Haar representation. At rank $N\ge4$ we obtain the finite-time total variation lower bound
$$
 \frac{N e^{-t/N}}{1+(N-1)e^{-t/(N-1)}} .
$$
In particular the lower limit at $t=N\log N+cN$ is at least $1/(1+e^c)$ for every real $c$. Building on the constant nonzero one-letter coefficients and symmetric colour averages proposed in Delhaye's 2025 dissertation (Conjecture 9.28, Remark 9.29) and preprint (Conjecture 5.1, Remark 5.2), our proof supplies the uniform operator-norm bound and $L^1$ truncation excluding normal densities, exact arithmetic-average normalization and two-moment estimates, and the complete limiting spectral laws of these symmetric averages at fixed rank and time: Haar sees zero, whereas Brownian motion sees a two-point distribution. This proves both assertions of Conjecture 5.1 in Delhaye's paper (and Conjecture 9.28 of his dissertation) for $N\ge4$, without giving an upper bound for the full distance.

## 1. Setup

Let $A=C^u(H_N^{\infty+})$, with polynomial Hopf algebra $\mathcal A$, Haar trace $h$, and Haar von Neumann algebra $M=\pi_h(A)''$. The entries $u_{ij}$ are normal partial isometries, with support $p_{ij}=u_{ij}^*u_{ij}$. Negative powers below denote powers of the adjoint (inverse on the support), not inverses on the whole space. We work with $N\ge4$, the range of the fusion theorem [1, Def. 6.1, Thm. 7.3, Cor. 8.4] (independently confirmed for arbitrary discrete colour groups in [3, Thm. 2.25]). Absolute continuity means extension from $\mathcal A$ to a normal state on $M$; since $h$ is a faithful finite trace there, this is equivalent to a positive density of trace one in $L^1(M,h)$. Total variation of two states of $A$ is half the dual norm of their difference. In particular each positive contraction tests this distance without a factor of two: apply the norm definition to twice the contraction minus the identity.

Label the irreducible characters by words $w=(r_1,\ldots,r_j)$ of integers, the empty word by $1$, and the one-letter characters by $R_r$. In the notation of [1,2] the word is the concatenation of $az^{r_i}a$. In particular
$$
 R_r=\sum_i u_{ii}^{r}\ (r\ne0),\qquad R_0=\sum_i p_{ii}-1.
$$
The empty word and the zero letter are different. Write $R_w$ for a general character. Schur orthogonality gives $h(R_v^*R_w)=\delta_{v,w}$. The append-one-letter fusion rule [1, Thm. 7.3] for $v=(v',b)$ is
$$
 R_v R_r=R_{(v',b,r)}+R_{(v',b+r)}
          +\mathbf1_{b+r=0}R_{v'} .                                      \tag{1}
$$
For empty $v$, the product is simply $R_r$. No commutativity of the character algebra is assumed.

For completeness, let $P_0=1,P_1=x,P_{j+1}=xP_j-P_{j-1}$; if the positive lengths of the maximal $a$-runs in the monoid word are $\ell_i$, put $Q_w(X)=\prod_iP_{\ell_i}(\sqrt X)$, a polynomial [3, Prop. 2.1]. Here $X=\sum_i p_{ii}$ denotes the **uncentered** permutation character at the $S_N^+$ quotient $\pi$, whose counit value is $N$. We note a minor notation slip in [2, §3]: the irreducible character $\chi_1=\sum_i p_{ii}-1$ is centered, and while [2, Prop. 3.1] prints $Q(\chi_1)$, the displayed polynomials $Q_w$ and endpoint evaluation at $N$ correspond to the uncentered variable $X=1+\chi_1$, i.e., $\pi(R_w)=Q_w(1+\chi_1)$ (equivalently, in the centered coordinate $Y=X-1$, one uses $\widetilde Q_w(Y)=Q_w(Y+1)$ at $Y=N-1$, whose derivative equals $Q_w'(N)$). The quotient forgets the colours: it sends $u_{ij}$ to $p_{ij}$, not a formal alphabet generator to an element of $A$. The Brownian semigroup built by centralizing the pullback of the permutation-group endpoint-derivative generator [4, Thm. 6.2, §10.4, Thm. 10.10; 2, Def. 3.4 & §5] satisfies
$$
 \varphi_t(R_w)=Q_w(N)\exp[-t Q'_w(N)/Q_w(N)] .                          \tag{2}
$$
Here is also a direct justification for using the finite-colour polynomial formula in (2) for each integer word. Fix $w$, and choose an integer $s>\sum_i|r_i|$. In the quotient reducing colours modulo $s$, its character restricts to the character of the reduced word of the same length. Indeed this holds for letters (including zero); solve (1) for its first summand and induct on the word length. The shorter terms use only sums of consecutive original letters, whose vanishing is unchanged by reduction. The quotient to $S_N^+$ factors through this finite quotient, so its restriction polynomial is the finite one, and the counit gives the same dimension $Q_w(N)$. For a matrix of coefficients of an irreducible of dimension $d$, centralization (via the Kac conditional expectation of [4, Thm. 6.2]) makes the generator matrix scalar, its scalar being the generator on the character divided by $d$. The pullback generator on that character is $-Q'_w(N)$ [4, Thm. 10.10]. Convolution exponentiation of this scalar matrix gives (2). This argument stabilizes one fixed character; it does not transport the infinite-colour Haar state through a subgroup quotient.

For the specific words needed below the quotient polynomials can also be read directly from Equation (1). For a word consisting of $j\ge1$ nonzero letters its $a$-runs are $1,2,\ldots,2,1$ with $j-1$ twos, so $Q_w(X)=X(X-1)^{j-1}$. The single zero letter has polynomial $X-1$. We therefore set
$$
 A_t=N e^{-t/N},\qquad B_t=(N-1)e^{-t/(N-1)}.
$$
Equation (2) equals $A_t B_t^{j-1}$ on every all-nonzero word of length $j$, and equals $B_t$ on $R_0$. At small ranks $N\le3$, $S_N^+=S_N$ is finite: the polynomial vanishing on all distinct fixed-point counts has a simple root at $N$, so the endpoint derivative in the prescribed generator does not descend to this finite function algebra [4, §10.4]. The theorem does not postulate a small-rank substitute process.

## 2. Nonnormality and a two-moment test

Delhaye already observed in [5, Conj. 9.28 & Rem. 9.29, pp. 116--117] and [2, Conj. 5.1 & Rem. 5.2] that the one-letter Brownian Fourier coefficients $\varphi_t(R_r)=A_t>0$ ($r\ne0$) are constant and therefore not square-summable—ruling out an $L^2(M,h)$ density—and proposed symmetric finite colour sums as test observables. To rule out an $L^1(M,h)$ density (i.e., any normal extension to $M$) and to extract the finite-time total variation lower bound, we supply the uniform operator-norm bound with $L^1$ truncation together with arithmetic-average normalization and exact two-moment control.

**Theorem.** For every $N\ge4$ and every finite $t\ge0$, $\varphi_t$ is not normal in the Haar representation, and
$$
 d_{\rm TV}(\varphi_t,h)\ \ge\ \frac{A_t}{1+B_t}.                         \tag{3}
$$

*Proof of nonnormality.* The sequence $(R_r)_{r\ge1}$ is orthonormal in Haar $L^2$ and uniformly bounded by $N$ in universal, hence also reduced, operator norm. For $g\in L^2(M,h)$ its pairings $h(gR_r)$ tend to zero by Bessel's inequality. For $g\in L^1(M,h)$, truncate the polar decomposition to approximate $g$ in $L^1$ by bounded elements: the error in every pairing is at most $N\|g-g_K\|_1$. Consequently $R_r\to0$ ultraweakly in $M$. But $\varphi_t(R_r)=A_t>0$ independently of $r\ge1$ (including $t=0$, where $\varphi_0=\varepsilon$ and $A_0=N$). This rules out an $L^1$ density, not merely an $L^2$ density.

*Proof of the lower bound.* Write $W_m=\{-m,\ldots,-1,1,\ldots,m\}$, $L=2m$, $X_m=L^{-1}\sum_{r\in W_m}R_r$. This is a self-adjoint element of $A$, with norm at most $N$. Let $\mu_m,\nu_m$ be its spectral laws under $\varphi_t,h$, respectively. Here $N,t$ are fixed. Orthogonality and Equation (1) give
$$
 \nu_m(x)=0,\quad \nu_m(x^2)=1/L,\quad \mu_m(x)=A_t,
$$
$$
 \mu_m(x^2)= A_t B_t+(1-L^{-1})A_t+L^{-1}(B_t+1).                       \tag{4}
$$
Indeed every ordered pair contributes the two-letter term with expectation $A_t B_t$; exactly $L$ pairs have zero sum, with a zero-letter and a vacuum term instead of a nonzero merged letter.

For $0<\epsilon<A_t$, let $E=(\epsilon,\infty)$. The spectral probabilities satisfy
$$
 \nu_m(E)\le (L\epsilon^2)^{-1},\qquad
 A_t\le \epsilon+\sqrt{\mu_m(x^2)\mu_m(E)} .
$$
Restriction to the universal unital commutative subalgebra $C^*(X_m,1)$ cannot increase the dual distance; there it is ordinary total variation of regular Borel spectral laws, so Borel sets can be tested even though $\varphi_t$ is not normal in $M$. Inserting Equation (4) and sending $m\to\infty$, then $\epsilon\downarrow0$, gives inequality (3). At $t=0$ the right side is one. This argument uses neither a comparison of subgroup Haar states nor an identification of the full character algebra with functions of one variable. $\square$

## 3. The entire limiting law of the test

**Proposition.** At fixed rank and time,
$$
 \nu_m\Rightarrow\delta_0,\qquad
 \mu_m\Rightarrow(1-p)\delta_0+p\delta_{1+B_t},
 \qquad p=\frac{A_t}{1+B_t}.                                               \tag{5}
$$
The total variation of this *pair of limiting laws* is $p$; this is not an assertion of total variation convergence of the individual laws.

*Proof.* Haar convergence follows from its second moment. For fixed $k\ge1$ call a tuple of $k$ colours generic if no nonempty consecutive sublist sums to zero. At most $k(k+1)L^{k-1}/2$ tuples are exceptional, since a specified zero sum fixes one letter after the others are chosen. Expand a generic product $R_{r_1}R_{r_2}\cdots R_{r_k}$ using Equation (1), starting with $R_{r_1}$ and right-multiplying successively by $R_{r_2},\ldots,R_{r_k}$ (left-associative evaluation, respecting noncommutativity such as $R_1R_2-R_2R_1=R_{(1,2)}-R_{(2,1)}\ne0$). At each step append a singleton block or merge the new colour into the last block. Every block sum is nonzero and the contraction term never occurs. Inductively, the terms, counted with multiplicity, are precisely the ordered decompositions into consecutive blocks, each labelled by its block sums. Of these, $\binom{k-1}{j-1}$ have $j$ blocks. Their expectations from Equation (2) sum to $A_t(1+B_t)^{k-1}$. Every product has norm at most $N^k$; thus for fixed $N,t,k$ exceptional tuples contribute $o(1)$ to the normalized moment. This gives the displayed two-point moments in every positive degree. To see $p\le1$ directly, $1+B_t-A_t$ is zero at $t=0$ and has derivative $e^{-t/N}-e^{-t/(N-1)}\ge0$. All laws have support in $[-N,N]$, which also contains $1+B_t$; polynomial approximation completes the proof. The two limiting laws differ by $p(\delta_{1+B_t}-\delta_0)$. $\square$

## 4. The profile window and the limits of this test

Take $t_N=N\log N+cN$ (eventually nonnegative) for fixed real $c$. Then $A_{t_N}=e^{-c}$, and
$$
 B_{t_N}=(1-N^{-1})e^{-c}
 \exp[-(\log N+c)/(N-1)]\ \longrightarrow e^{-c}.
$$
Thus inequality (3) gives $\liminf_N d_{\rm TV}(\varphi_{t_N},h)\ge e^{-c}/(1+e^{-c})$. The colour limit has already been taken at each rank, so no uniform moment estimate in $N$ or exchange of limits is required.

The finite-colour theorem [2, Thm. 1.1] uses $N\log(\sqrt s N)+dN$, corresponding to $d=c-\log\sqrt s$ in the unshifted window. Here the colour count is the size of a test inside a *single* infinite-colour algebra; division by this count, not its square root, leaves the first Brownian moment unchanged. Finite cyclic reduction is unnecessary. In fact the subgroup quotient sending colours modulo $s$ sends $R_s$ to $R_0^{(s)}+1$, of subgroup Haar mean one instead of zero. Its Brownian pullback also need not agree: on the same character the value is $1+B_t$, rather than $A_t$ for every $t>0$. The quotient does not contract the desired pair of states to the corresponding finite-colour pair.

The symmetric sums proposed in [5, Conj. 9.28] and [2, §5] therefore do work after changing the comparison and normalizing arithmetically: their exceptional colour collisions disappear in the increasing-window average. There is no need for the finite-colour radial recurrence or for a vanishing odd-moment assumption. Already $R_1 R_1 R_{-2}$ has Haar moment one. Finally, one test, even with an exact limiting law, gives only a lower bound for the unrestricted distance, and nonnormality of $\varphi_t$ does not assert mutual singularity with $h$. The finite-colour proof of a matching upper bound after its shifted transition uses square-summability of the central Fourier coefficients. That mechanism fails here for every finite time. No equality or upper bound matching inequality (3) is asserted.

## References

1. T. Banica and R. Vergnioux, *Fusion rules for quantum reflection groups*, Journal of Noncommutative Geometry **3** (2009), 327--359. [Author preprint](https://arxiv.org/abs/0805.4801), especially Definition 6.1, Theorems 7.3, 8.1, and 8.2, and Corollary 8.4.
2. J. Delhaye, *Brownian motion on reflection quantum groups. Construction and cutoff*, [arXiv:2601.18559v2](https://arxiv.org/abs/2601.18559v2), especially Sections 2--5 (Conjecture 5.1 and Remark 5.2).
3. F. Lemeux, *Haagerup approximation property for quantum reflection groups*, Proceedings of the American Mathematical Society **143** (2015), 2017--2031 ([arXiv:1303.2151](https://arxiv.org/abs/1303.2151), Proposition 2.1); and *Fusion rules of free wreath products of quantum groups*, [arXiv:1311.6115](https://arxiv.org/abs/1311.6115), Theorem 2.25.
4. U. Franz, A. Kula, and A. Skalski, *Lévy processes on quantum permutation groups*, in *Noncommutative Analysis, Operator Theory and Applications*, Birkhäuser (2016) ([arXiv:1510.08321](https://arxiv.org/abs/1510.08321), Theorem 6.2, §10.4, and Theorem 10.10).
5. J. Delhaye, *Cutoff phenomenon for random walks and Brownian motions on compact quantum groups*, Ph.D. thesis, Université Paris-Saclay (2025), NNT `2025UPASM026`, [HAL tel-05383125v1](https://theses.hal.science/tel-05383125v1/document), Conjecture 9.28 and Remark 9.29 (pp. 116--117).

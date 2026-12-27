# An elementary exponent bound for Terai’s equation at hypotenuses congruent to five modulo eight

**Abstract.** Fix a primitive Pythagorean triangle with even leg $a$, odd leg $b$, and hypotenuse $c\equiv5\pmod8$. For any nonstandard positive solution of $x^2+b^y=c^z$, write $y=2r,z=2k$. We prove $k<2r$ and $3^r<2rc$. A proper subset of the primes of $b$ must occur on a Gaussian diagonal $D$, with prescribed valuations of $k$ at each prime dividing $D$. These facts give a terminating test for each individual hypotenuse and prove uniqueness for the radical-nondegenerate class without a primitive-divisor theorem. Both conjugation choices are covered in a two-prime-power family; the sum-branch leg has unboundedly many prime factors along an explicit sequence. For all 159,158 triples with $c\le2,000,000$ the elementary sieve leaves 15 representation-tagged $(c,b,D,r,k)$ exponent candidates (distributed over 10 triples and 6 distinct $(r,k)$ pairs), all eliminated modulo 13. A complementary rank calculation explains the exceptions to the previous radical criterion. No proof for all hypotenuses is asserted.

## 1. From one triangle to two

All sides and exponents are positive integers. Assume $a^2+b^2=c^2$, $\gcd(a,b)=1$, $2\mid a$, and $c\equiv5\pmod8$. Write
$$
 a=2mn,\quad b=m^2-n^2,\quad c=m^2+n^2,\quad
 m>n\ge1,\quad\gcd(m,n)=1,\quad m+n\text{ odd}.
$$
This parametrization follows by splitting the coprime integers $(c+b)/2,(c-b)/2$, whose product is $(a/2)^2$. In particular $b\ge3$, $\gcd(b,c)=1$, and the even member of $m,n$ is $2\bmod4$, not necessarily the first. Consequently $b\equiv3,5\pmod8$.

**Lemma 1.** Every solution has $v_2(x)=2$, $y=2r$, $z=2k$, with $r,k$ odd. Either $(x,r,k)=(a,1,1)$, or $r,k\ge3$ and
$$ b^r<c^k<b^{2r},\qquad k<2r. \tag{1} $$

*Proof.* Following the standard Jacobi-symbol parity reduction (cf. Keskin–Şiar [3]), both $\gcd(x,b)=\gcd(x,c)=1$ follow from the equation and $x$ is even. For Jacobi symbols the supplementary laws give $(-1/c)=1$ and $(2/c)=(2/b)=-1$. As $b\equiv-2n^2\pmod c$ and $c\equiv2n^2\pmod b$, taking symbols of $x^2\equiv-b^y\pmod c$ and $x^2\equiv c^z\pmod b$ gives $(-1)^y=(-1)^z=1$. In particular $y=1$ is excluded. The second primitive triangle has even leg $x=2UV$, odd leg $b^r=U^2-V^2$, and hypotenuse $c^k=U^2+V^2$, with $U>V$ coprime of opposite parity. Taking symbols in $2U^2=c^k+b^r$ modulo $c$, and in $2V^2=c^k-b^r$ modulo $b$, gives $-1=(-1)^r=(-1)^k$. Both symbols are nonzero since $b,c$ are coprime. Now $U^2+V^2\equiv5\pmod8$ forces the even coordinate to have valuation one; hence $v_2(x)=2$.

For any primitive triangle with odd leg $s=fg$ and hypotenuse $h=(f^2+g^2)/2$, where $f=U-V,g=U+V$, one has $2h\le s^2+1$ since $(f^2-1)(g^2-1)\ge0$. Thus
$$2c\le b^2+1,\qquad 2c^k\le b^{2r}+1. \tag{2}$$
Both hypotenuses exceed their odd legs; (1) follows since $b<c$. If $r=1$, then $k<2$. If $k=1$, then $b^r<c<b^2$. Either case gives $r=k=1$ and the positive $x=a$. ∎

A representation of $c$ means $u>v\ge1$, $u^2+v^2=c$, $\gcd(u,v)=1$. Write
$$D=u^2-v^2,\quad E=2uv,\quad A=D+iE,\quad T_j=\operatorname{Re}(A^j).$$
Then $3\le D<c$, $\gcd(D,E)=1$, and $T_0=1,T_1=D,T_{j+2}=2DT_{j+1}-c^2T_j$.

**Lemma 2.** Some representation satisfies $b^r=|T_k|$ and $D\mid b^r$. Conversely an equality $|T_k|=b^r$ for odd positive $r,k$ produces a solution with $x=|\operatorname{Im}(A^k)|>0$.

*Proof.* In the Euclidean domain $\mathbb Z[i]$, $U+iV,U-iV$ are coprime: a common prime would divide $2U,2V$, hence 2, whereas their norms are odd. Their product is $c^k$. Unique factorization makes each a $k$th power up to a unit, and the units are themselves $k$th powers since $k$ is odd. A root of $U+iV$ has norm $c$ and primitive nonzero coordinates; any common integer prime would divide $U,V$, and an axis root would give an axis power. Normalize by units and conjugation to $u+iv$. Squaring and taking absolute real parts gives $b^r=|T_k|$; the normalization changes only signs or conjugation after squaring. The real binomial expansion of $A^k$ has $D$ in each term since $k$ is odd. The converse follows by taking norms. A real power of $A$ would equate the ideals of powers of $u+iv$ and its conjugate; they are coprime nonunits by the same argument. ∎

## 2. Lifting on the diagonal

Write $S(t)=\{p:p\text{ prime},\ p\mid t\}$.

**Lemma 3.** For every $p\mid D$ and odd positive $k$,
$$v_p(T_k)=v_p(D)+v_p(k). \tag{3}$$

*Proof.* Each such $p$ is odd and $p\nmid E$. The term of first degree in $D$ is $kD(iE)^{k-1}$. For an odd degree $3\le j\le k$, the identity $j\binom{k}{j}=k\binom{k-1}{j-1}$ and the strict inequality $(j-1)v_p(D)>v_p(j)$ give a strictly larger valuation. Indeed $3^{j-1}>j$. This accounts for every other real term. ∎

**Theorem 4.** A nonstandard solution exists if and only if some representation and some odd $r,k\ge3$ satisfy
$$
\begin{gathered}
 S(D)\subsetneq S(b),\quad 3^r<2rc,\quad k<2r,\quad b^r<c^k<b^{2r},\\
 v_p(k)=r v_p(b)-v_p(D)\quad(p\mid D),\qquad T_k^2=b^{2r}.
\end{gathered}\tag{4}
$$
In particular the search terminates for each input, and $r<2\log_3(2c)$.

*Proof.* Lemmas 1–3 give the size and valuation conditions. For any $p\mid D$, which exists since $D\ge3$,
$$3^r\le p^{r v_p(b)}=p^{v_p(D)}p^{v_p(k)}\le Dk<2rc.$$
The ratio $3^r/r$ increases for $r\ge1$, and $r\le3^{r/2}$ gives the logarithmic estimate. If $S(D)=S(b)$, multiplying (3) over these primes gives $b^r\le Dk$. But $D\le c-1\le(b^2-1)/2$ by (2), so $b^r<rb^2$. This contradicts $b^{r-2}\ge3^{r-2}\ge r$ for $r\ge3$. Thus inclusion is strict. The converse is Lemma 2. ∎

The radical-nondegenerate criterion (no representation with strictly contained support) therefore requires neither a Pell descent nor a primitive-divisor theorem. A further sufficient condition allowing strict inclusions is this: **every strict-support diagonal has some prime $p$ of valuation one**. In that case $k\ge p^{r-1}\ge3^{r-1}>2r$. More generally the product of $p^{r v_p(b)-v_p(D)}$ over $p\mid D$ must divide $k$, all exponents being nonnegative.

## 3. Both orbits and an infinite family

**Theorem 5.** Suppose $c=q_1^{e_1}q_2^{e_2}\equiv5\pmod8$, where $q_1,q_2$ are distinct odd split primes and $e_j\ge1$. Normalize primitive representatives $w_j=u_j+iv_j$ of norm $q_j^{e_j}$ with $u_j>v_j>0$. Write $A_j=u_j^2-v_j^2,\ B_j=2u_jv_j$. If $\gcd(A_1,u_2v_2)=\gcd(A_2,u_1v_1)=1$, then each odd leg
$$b_-=\left|A_1A_2-B_1B_2\right|,\qquad b_+=A_1A_2+B_1B_2$$
gives only the standard solution. No bound on $\omega(b)=|S(b)|$ is assumed.

*Proof.* For $q_j=\pi_j\bar\pi_j$, primitivity requires the full exponent $e_j$ on one conjugate. Modulo units and simultaneous conjugation there are two choices; squaring their products and taking absolute real parts gives exactly $b_-,b_+$. Their gcd is odd and divides both $2A_1A_2$ and $2B_1B_2$. The within-pair and cross coprimalities forbid an odd common prime. Both legs exceed one. Indeed (2) gives $D^2\ge2c-1$; the only norm below 85 with two distinct split prime factors is 65, not $5\bmod8$. Thus $D\ge13$, attained at $c=85$. Neither support contains the other. Apply Theorem 4 to both legs. ∎

**Proposition 6.** On the sum branch for $c=5\cdot17^n$, $n$ positive odd, $\omega(b_+)$ is unbounded.

*Proof.* As noted in Xie [5, proof of Proposition 4.4 and following remark], the hypotenuses $c = 5\cdot 17^n$ ($n$ odd) with $w_1 = 2+i$ and $w = (4+i)^n$ satisfy both cross-coprimality conditions via the mod-$3$ coordinate check below; our contribution here is the BHV-free closure of both conjugate legs and the proof that $\omega(b_+)$ is unbounded along the sum branch. Explicitly, normalize $w=(4+i)^n$ for the second factor. Its coordinates are coprime since $4+i$ and $4-i$ are nonassociate primes. Modulo 3, $w\equiv(1+i)(-i)^{(n-1)/2}$; neither coordinate is zero. The other cross condition just says $A_2$ is odd. Write $X_n+iY_n=(4+i)^{2n}$. Then $b_n=3|X_n|+4|Y_n|\ge3\cdot17^n$. Both coordinates are nonzero by unique factorization (an axis value is associated to its conjugate). Also $17\nmid b_n$ since $b_n$ is a primitive leg.

Fix an odd $n_0$ and form $M=\prod_{p\mid b_{n_0}}p^{v_p(b_{n_0})+1}$. Since its norm is invertible modulo $M$, $4+i$ is a unit modulo $M$. Choose an even multiple $L$ of its order in this finite group. For $n=n_0+tL$ both signed coordinates agree with their old values modulo $M$. Infinitely many such indices have the original pair of signs: powers of $\eta=((4+i)/\sqrt{17})^{2L}$ return arbitrarily near 1 at unbounded indices, by taking a convergent subsequence of powers with increasing index gaps and dividing successive terms. The quadrant of $X_{n_0}+iY_{n_0}$ is open. Thus $b_n\equiv b_{n_0}\pmod M$ on an unbounded subsequence, despite the absolute values. All old prime valuations are fixed exactly. Since $b_n>b_{n_0}$ eventually, a new prime occurs. Iteration gives strictly increasing support. ∎

## 4. The rank test: hypotheses and exceptions

For comparison, take $P=-2v,\ Q=c$ and $U_0=0,U_1=1,U_{j+2}=PU_{j+1}-QU_j$. The $U_j$ are sequence values, distinct from the triangle parameter $U$. Put $g=-v+iu=i(u+iv)$, so $\bar g$ is the other characteristic root. For a fixed ordered pair $(b, D)$, define the set of *defect primes* by $\Delta(b,D) = S(b) \setminus S(D)$ (membership in $\Delta(b,D)$ is necessary, not sufficient, for a primitive-divisor witness). For an odd prime $q\nmid c$, let $\alpha(q)$ denote the first positive zero index modulo $q$.

If $q\mid u$, the recurrence gives $U_j\equiv j(-v)^{j-1}\pmod q$ for $j\ge1$, with $q\nmid v$. Hence $\alpha(q)=q$. Otherwise $g,\bar g,g-\bar g$ are units in $\mathbb F_q[i]$, even in the split algebra. The identity $(g-\bar g)U_j=g^j-\bar g^j$ identifies $\alpha(q)$ with the order of $g/\bar g$; in particular $q\mid U_j$ iff $\alpha(q)\mid j$. Frobenius fixes $i$ for $q\equiv1\pmod4$ and negates it for $q\equiv3\pmod4$. Thus, **only in the distinct-root case** ($q \nmid cu$, avoiding the repeated-root case $q \mid u$ of the recurrence discriminant $-4u^2$; note that $q \mid u$ is not field ramification in $\mathbb{Q}(i)$),
$$\alpha(q)\mid q-\chi_4(q),\qquad \chi_4(q)=(-1)^{(q-1)/2}.$$
For general Lucas parameters with $q\nmid Q$, the first-index divisibility criterion also follows by taking the companion matrix $H$ with off-diagonal entry 1. For $n\ge1$, $H^n=U_nH-QU_{n-1}I$ is scalar iff $q\mid U_n$; the order modulo scalar matrices proves the assertion. For our parameters the sequence modulo 2 alternates $0,1$; 2 is not a defect prime. Primes of $c$ never divide $b$.

The following *alternative* exclusion uses Bilu–Hanrot–Voutier [4], not Theorem 4. The roots form a Lucas pair: their sum and product are nonzero coprime integers and a root-of-unity ratio would identify powers of coprime nonunit Gaussian ideals. At $4k$ with odd $k\ge5$ there is a primitive prime divisor: the index exceeds 30 by [4, Thm. 1.4, p. 80] except at 20 and 28, neither of which occurs among the defective Lucas pairs [4, Thm. C and Table 1, pp. 77–78]. Such a prime avoids the discriminant $-4u^2$ and all earlier terms. Since
$$U_{4k}=U_{2k}(g^{2k}+\bar g^{2k})=-2T_kU_{2k},\qquad U_4=4vD,$$
it must divide $b$ but not $D$, with $\alpha(q)=4k$. A defect prime is only a *possible* witness, not necessarily primitive. If the odd part of $q-\chi_4(q)$ is 1 or 3, it cannot witness $k\ge5$. This excludes every Fermat prime and Mersenne prime without asserting either set infinite. The condition forbids every odd divisor at least five, including nine; forbidding only prime divisors at least five is insufficient. If all defect primes are of this kind, the only further index to test is $k=3$, via $|D(4D^2-3c^2)|=b^r$. Otherwise also test the actual first indices of the required shape at the remaining primes, separately for each representation. The elementary criterion (4) needs neither these computations nor [4].

## 5. Finite theorem and certificate

**Theorem 7.** For every primitive triangle in the domain of Section 1 with $c\le2,000,000$, the only positive solution is $(a,2,2)$.

The unbounded proof and the bounded enumeration are distinct. The following exact bounds, counts and terminal certificate specify the finite calculation. No list of degenerate triples is assumed.

| Inclusive bound | Represented hypotenuses | Triples | Strict-support pairs | Affected triples | Tagged $(c,b,D,r,k)$ candidates |
|---:|---:|---:|---:|---:|---:|
|720,000|32,025|57,302|46|46|10|
|2,000,000|85,810|159,158|77|77|15|

**Enumeration.** For $2\le u\le\lfloor\sqrt B\rfloor$ take all $1\le v\le\min(u-1,\lfloor\sqrt{B-u^2}\rfloor)$ of opposite parity and coprime to $u$. Keep $c=u^2+v^2\equiv5\pmod8$, storing $(u,v,D)$ under $c$. Factor $D=(u-v)(u+v)$ by trial division; the two factors are coprime, since a common divisor divides $2u,2v$ and they are odd. Independently, for every $c=5,13,\ldots$ up to $B$ the number of rows is zero if an inert prime divides $c$, otherwise precisely $2^{\omega(c)-1}$. This follows from the conjugate assignments of Theorem 5, now with one binary choice for each split prime, modulo simultaneous conjugation. None of these primitive representatives is on an axis or a diagonal. For each ordered pair of rows in a group take the first leg for $b$, the second for $D$. Only strict inclusions need testing by Theorem 4. For odd $r=3,5,\ldots$ stop when $3^r\ge2rc$; take odd $k=3,5,\ldots,2r-1$ and retain (1) and (3). The complete terminal list of all 15 representation-tagged $(c,b,D,r,k)$ candidates—lying on 10 affected triples and comprising 6 distinct $(r,k)$ pairs $(3,3),(3,5),(5,5),(5,7),(5,9),(7,9)$—follows. Its last column consists of $T_k^2-b^{2r}\bmod13$, obtainable by the recurrence in Section 1.

| $c$ | $b$ | $D$ | $(r,k)$ in order | residues in order |
|---:|---:|---:|:---|:---|
|365|357|27|(3,5), (5,9)|2, 10|
|7,813|5,635|125|(3,3)|11|
|29,525|16,077|243|(5,5), (5,7), (7,9)|5, 7, 10|
|59,189|57,939|9,261|(3,5)|5|
|66,637|2,555|42,875|(3,3)|2|
|224,837|172,995|151,875|(5,5)|5|
|227,813|128,355|675|(3,5)|2|
|885,781|315,469|1,331|(3,3), (3,5)|11, 5|
|944,605|341,803|456,533|(3,3), (3,5)|2, 2|
|1,151,501|653,499|970,299|(3,5)|5|

No entry is zero. For a second terminal check, on each affected triple run the same bounds $3^r<2rc,\ 3\le k<2r$, with both exponents odd and at least three, *without* the diagonal valuation test or lower size cut. For every positive $N=c^{2k}-b^{2r}$ verify $\lfloor\sqrt N\rfloor^2\ne N$. This gives 1,148 and 2,233 nonsquares respectively. There is no probabilistic primality, power or square test. ∎

**Earlier benchmark.** At the lower bound the cross-coprime two-prime-power family with $\omega(b)\ge3$ contributes 1,836 difference legs and 2,204 sum legs. The latter were outside the *specialized family statement*, not outside the previous overall 57,256 radical successes. For the 46 strict inclusions the cubic test rejects every case. Eleven defect sets contain only primes of the excluded odd-part class. Ten further representations give no eligible first index. The remaining 25 provide 29 prime/representation witnesses to test, none giving an odd power. For $(76,357,365)$ the second representation is $14^2+13^2$ with $D=27$; defect primes $7, 17 \in \Delta(357, 27)$ have respective first indices $7$ (repeated-root case modulo $7$ since $7 \mid u = 14$, not field ramification as $7$ is inert in $\mathbb{Q}(i)$) and $8$ (distinct-root case). The cubic value 10,712,493 lies strictly between $357$ and $357^3$. An unconditional claim that every rank divides $q-\chi_4(q)$ would be false in this very example.

## 6. Scope and attribution

Terai’s problem has a *variable square* and an odd fixed leg [1]; it is not the fixed-base three-exponent equation of Jeśmanowicz. Cao–Dong [2] proved uniqueness at $c\equiv5\pmod8$ when $b$ or $c$ is a prime power. Keskin–Şiar [3, Thm. 1] assume that both $m-n,m+n$ are prime, not simply that $b$ has at most two prime divisors. The parity reduction and Gaussian factorization have substantial precedents [3,5]. Xie [5] gives the radical criterion using [4], treats $\omega(b)\le2$ and prime-power hypotenuses, and explicitly describes the conjugate orbit in the proof of Proposition 4.4 and the following remark. Its specialized two-prime-power theorem selects the difference orbit. Our symmetric deduction extends the statement, not the underlying factorization. Miyazaki [6, proof of Thm. 3.2, pp. 311–312] already uses Gaussian binomial lifting at an odd prime and combines the resulting valuation identity with a size bound for exponents in a fixed-base equation. That mechanism, Frobenius, and lifting the exponent are not new. Here the useful point is the combination of lifting on a diagonal with the size of the *second* triangle.

For unrestricted $c$ it remains to exclude the last equality in (4) whenever a proper-support diagonal satisfies the other conditions; each of its primes must occur to exponent at least two. The 15 representation-tagged candidates (across 10 triples and 6 distinct $(r,k)$ pairs) in Section 5 already show that size and valuations alone are insufficient. A bound growing with $c$ is not a uniform exclusion. We make no claim that an analytic obstruction is necessary or that these tests are optimal.

**References**

1. N. Terai, *The Diophantine equation $x^2+q^m=p^n$*, Acta Arith. **63** (1993), 351–358. [DOI](https://doi.org/10.4064/aa-63-4-351-358).
2. Z. Cao and X. Dong, *On Terai’s conjecture*, Proc. Japan Acad. Ser. A **74** (1998), 127–129. [DOI](https://doi.org/10.3792/pjaa.74.127).
3. R. Keskin and Z. Şiar, *A note on Terai’s conjecture concerning the exponential Diophantine equation $x^2+b^y=c^z$* (2021). [Author preprint](https://arxiv.org/abs/2105.14814).
4. Y. Bilu, G. Hanrot and P. M. Voutier, *Existence of primitive divisors of Lucas and Lehmer numbers*, J. reine angew. Math. **539** (2001), 75–122. [Publisher](https://doi.org/10.1515/crll.2001.080). See also M. Abouzaid, *Les nombres de Lucas et Lehmer sans diviseur primitif*, J. Théor. Nombres Bordeaux **18** (2006), 299–313. [DOI](https://doi.org/10.5802/jtnb.545).
5. W. Xie, *Terai’s Conjecture for Primitive Pythagorean Triples with $c\equiv5\pmod8$: Radical Obstruction, Arbitrary Prime-Factor Families, and Lean 4 Formalization* (25 December 2026), Hexagon 2612.07743v1, PALOMAR-2026-12-25-000208, Zenodo concept DOI `10.5281/zenodo.25627047` (v1.0.0 `25627048`, v1.0.1 `25637528`), §§1–4. [Version-pinned author source](https://github.com/xiewenhan228-create/terai-conjecture-lean4/blob/ac816d3822826411bd10896733628ddcb1bf221b/paper/main.tex) (subsequent documentation commits through `778ed0ac` leave `paper/main.tex` unchanged).

6. T. Miyazaki, *Upper bounds for solutions of an exponential Diophantine equation*, Rocky Mountain J. Math. **45** (2015), 303 ff., §3. [Primary text](https://doi.org/10.1216/RMJ-2015-45-1-303).

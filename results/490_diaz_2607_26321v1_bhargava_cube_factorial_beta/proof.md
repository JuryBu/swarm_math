# The finite-place mean of the factorial of the integer cubes

## Abstract

Let \(C=\{m^3:m\in\mathbb Z\}\), and let \(n!_C\) be its Bhargava factorial. We prove the formula conjectured by Diaz for the linear term in \(\log(n!_C/\sqrt{n!(3n)!})\). The local renewal limits are special cases of theorems of Fares and Johnson, the finite character splitting follows Diaz's character decomposition, and the total mass limit of the prime-factorial upper envelope is known from M. Diaz's weak Stirling theorem for primes. Our contribution is to combine the nonlinear cubic merge comparison with a direct, self-contained quantitative moving-tail bound and the classical prime number theorem modulo three to establish the global cube formula unconditionally. Above the square-root scale the upper and lower envelopes differ only on intervals of length one in the prime variable, bounding the moving prime tail without any short-interval prime number theorem or invocation of prime-factorial asymptotics.

## 1. Statement and conventions

Write \(V_p(n)=v_p(n!)\), with \(v_p(p)=1\). For a prime \(p\), choose \(a_0\in C\) and successively choose \(a_n\in C\) to minimize
\[
 v_p\left(\prod_{i<n}(a_n-a_i)\right)=:\nu_p(n).
\]
The initial cost is zero (the product at \(n=0\) is one). These costs do not depend on the choices of minimizers, by the ordering theorem of Bhargava [1]. The integer \(n!_C\) is \(\prod_p p^{\nu_p(n)}\); it is the valuation at index \(n\), not the product of the valuation data up to index \(n\). Set \(\chi=\chi_{-3}\), with values \(0,1,-1\) in the residue classes \(0,1,2\) modulo 3. Throughout, a sum over inert primes means \(p\equiv2\bmod 3\).

**Theorem.** Put
\[
 c_p=\frac{-3+\sqrt{9+12p/(p-1)^2}}{2}\quad(p\equiv2\bmod3).
\]
Then the following unconditional limit exists:
\[
 \lim_{N\to\infty}\frac{1}{N}\log\frac{N!_C}{\sqrt{N!(3N)!}}
 =(\sqrt6-5/2)\log3-\frac{L'(1,\chi)}{L(1,\chi)}
   +\sum_{p\equiv2\bmod3}
       \left(c_p-\frac1{p-1}-\frac2{p^2-1}\right)\log p .
\]
The last series converges absolutely.

This is Conjecture 7.7 in [3]. The estimates below concern factorial values at integer arguments; they do not construct the analytic determinant section in Problem 7.6 of that work. Fares and Johnson [2, Theorems 2, 3 and 5] give the local power-set results used here; we include their specializations with proofs to make both the normalizations and the uniform estimates transparent. As noted in Section 3, qualitative tightness of the upper envelope also follows from M. Diaz [5, Theorem 2], while our proof supplies an explicit quantitative tail bound directly.

## 2. The local merge

Passing from \(C\) to its closure in \(\mathbb Z_p\) does not change its costs: a finite nonzero product has locally constant valuation at a minimizer, so each finite minimum is attainable in the dense subset, and a greedy ordering chosen there is also greedy in the closure. Nonnegative cubes are equally dense. Legendre's identity is \(V_p(t)=\sum_{j\ge1}\lfloor t/p^j\rfloor\). The ordinary ordering \(0,1,\ldots\) has cost \(V_p(t)\) at index \(t\), since \(\binom{x}{t}\) takes integral values on the integers, hence \(p\)-integral values on their closure.

The cubic units fill \(m\) balls in distinct nonzero classes modulo \(p\), each of radius \(p^{-b}\), with
\[
 (m,b)=
 \begin{cases}
 ((p-1)/3,1)&p\equiv1\bmod3,\\
 (p-1,1)&p\equiv2\bmod3,\\
 (2,2)&p=3 .
 \end{cases}
\]
Indeed the multiplicative group of the residue field is cyclic, and each unit root lifts to all targets in its image class when \(p\ne3\), because its cubic derivative is a unit (also at \(p=2\)). At 3 the two balls are \(\epsilon+9\mathbb Z_3\), \(\epsilon=\pm1\): writing the root \(\epsilon+3t\) gives its cube as \(\epsilon+9(t+3\epsilon t^2+3t^3)\). The polynomial in parentheses is the identity modulo 3 with derivative a unit, so every target lifts. The nonunit sector is precisely \(p^3\overline C\).

Products of differences between different sectors contribute valuation zero. Within a unit ball, translation and scaling show that the successive minimal costs are
\[
 U(k)=bk+V_p(k),\qquad k=0,1,\ldots.
\]
In the nonunit sector scaling gives costs \(Z(k)=3k+\nu_p(k)\). It follows that \(\nu_p\), indexed from zero, is the sorted multiset union of \(m\) copies of \(U\) and one copy of \(Z\). Indeed each sector supplies its own next minimal cost independently of all others, and the least next cost is selected; costs are nondecreasing since adding an integral factor cannot decrease the minimum. Multiplicities, including all initial zeroes, must be retained. This is also a causal recursion: choose a unit first in a zero tie; for \(n\ge1\), the as-yet-unneeded entry \(Z(n)\) lies after \(Z(0),\ldots,Z(n-1)\) and at least one unit zero. The initial value and the merge thus determine each new entry from previous ones.

For a split prime one obtains exactly \(\nu_p(n)=V_p(3n)\). To see this directly, write \(p=3m+1\), \(n=pj+s\), \(0\le s<p\). Legendre's recursion gives \(V_p(3n)=h+V_p(h)\), where \(h=3j+\lfloor3s/p\rfloor\). At \(s=0\) this is \(3j+V_p(3j)\). At \(s=1,\ldots,p-1\), the three values \(3j,3j+1,3j+2\) of \(h\) occur exactly \(m\) times each. Thus the nondecreasing sequence \(V_p(3n)\) satisfies exactly the required merge and initial condition. In the notation of [3], for \(P_3(n)=(3n)(3n-1)(3n-2)\) and \(a_p(n)=\nu_p(n)-\nu_p(n-1)\), the squared relative increment is \(d_p(n)=2a_p(n)-v_p(n)-v_p(P_3(n))\). In the split case this is \(v_p(3n-1)+v_p(3n-2)\), or the sum of the indicators of \(3n=1,2\bmod p^j\) over \(j\ge1\), as in [3, Proposition 7.5].

For the slopes put \(u=b+1/(p-1)\). The \(n\)-th merged entry is at most \(U(\lfloor n/m\rfloor)\), obtained by discarding all nonunits, so its ratio to \(n\) is bounded. Let \(a,B\) be the liminf and limsup of that ratio. Define \(F(x)=(m/u+1/(3+x))^{-1}\). Then
\[
 a\ge F(a),\qquad B\le F(B).
\]
For completeness, a stream with positive lower asymptotic slope \(s\) has at most \(t/(s-\varepsilon)+O_\varepsilon(1)\) entries of value at most \(t\); a positive upper slope gives the corresponding lower count with \(s+\varepsilon\). Apply these bounds to the \(m\) unit streams of slope \(u\) and the last stream of lower and upper slopes \(3+a,3+B\). Adding the counts and inverting the resulting linear bounds gives the displayed inequalities upon taking \(\varepsilon\) to zero. Since \(x\ge F(x)\) for \(x\ge0\) is equivalent to \(x(x+3)\ge3u/m\), and likewise for the reversed inequalities, \(a=B\) is the positive root of
\[
 c(c+3)=3u/m.
\]
In particular, the inert slopes are the \(c_p\) in the theorem; at 3 one gets \(c_3=\sqrt6-3/2\).

## 3. A uniform inert tail

Let \(E_p(N)=\nu_p(N)-V_p(N)\). For inert \(p\), put \(k=\lfloor N/(p-1)\rfloor\). We claim the two-sided envelope
\[
 0\le E_p(N)\le k+V_p(k)-V_p(N).                         \tag{1}
\]
The upper bound is the unit-stream comparison above. For the lower bound, the Newton polynomials
\[
 B_j(X)=p^{-\nu_p(j)}\prod_{i<j}(X-a_i)
\]
are \(p\)-integral on \(C\) by minimality, with unit value at \(a_j\) and zero at preceding points. Expand \(\binom{X}{N}=\sum_{j=0}^N b_j B_j(X)\). Successive evaluation at the \(a_j\) shows \(b_j\in\mathbb Z_p\), since the left hand side is integral at all integers. Comparing leading terms gives \(b_N=p^{\nu_p(N)}/N!\), proving (1).

As \(V_p(k)\le k/(p-1)\) and \(V_p(N)\ge N/p-1\), (1) gives, for all \(N\),
\[
 E_p(N)\le 1+N\left(\frac{p}{(p-1)^2}-\frac1p\right)
          \le 1+6N/p^2 .                                    \tag{2}
\]
The last inequality reduces to \((p-2)(4p-3)\ge0\). The constant 1 must not be summed up to \(N\) without further argument.

For \(p>2\sqrt N\), both \(k<p\) and \(N<p^2\), so (1) reduces to the difference of two floors:
\[
 E_p(N)\le \lfloor N/(p-1)\rfloor-\lfloor N/p\rfloor
 =\#\{j\ge1:N/j<p\le N/j+1\}.                             \tag{3}
\]
For each \(j\) the half-open interval has exactly one integer; if occupied by such a prime, then \(j\le N/(p-1)\le\sqrt N\) and \(p\le N+1\). Hence the total contribution from \(p>2\sqrt N\), with weight \(\log p\), is at most \(\sqrt N\log(N+1)\). For \(Y<p\le2\sqrt N\) sum (2), estimating the constant term by counting all integers. Uniformly for \(Y\ge2\) and \(N\ge2\),
\[
 \frac1N\sum_{\substack{p>Y\\p\equiv2\bmod3}} E_p(N)\log p
 \le 6\sum_{p>Y}\frac{\log p}{p^2}
        +O\left(\frac{\log(2N)}{\sqrt N}\right).            \tag{4}
\]
This proves tightness for the nonnegative excess.

*Relation to prime-factorial asymptotics.* For every prime \(p\) and \(k=\lfloor N/(p-1)\rfloor\), write \(G_{N,p}=k+V_p(k)-V_p(N)\). The first two terms equal \(\sum_{j\ge0}\lfloor N/((p-1)p^j)\rfloor=v_p((N+1)!_{\mathbb P})\), where \(\mathbb P\) is the set of primes (not the cubes), and levelwise comparison with \(V_p(N)\) shows \(G_{N,p}\ge0\). By M. Diaz [5, Theorem 2] (weak Stirling asymptotics for prime factorials),
\[
 \frac1N\sum_p G_{N,p}\log p \longrightarrow \sum_p \frac{\log p}{(p-1)^2}.
\]
Since each fixed-\(p\) summand converges to \(\log p/(p-1)^2\), subtracting a finite initial segment yields qualitative tightness of the full upper envelope \(G_{N,p}\), which transfers immediately to \(0\le E_p(N)\le G_{N,p}\) at inert primes. This observation does not equate prime factorials with cube factorials and does not supply the explicit uniform remainder \(O(\log(2N)/\sqrt N)\) in (4); our elementary interval-counting proof of (4) is kept self-contained and quantitative without appealing to [5].

Taking the fixed-prime limits in (1)-(2) gives \(0\le c_p-1/(p-1)\le6/p^2\). Thus (4), first with \(N\to\infty\) and then \(Y\to\infty\), proves
\[
 \lim_{N\to\infty}N^{-1}\sum_{p\equiv2\bmod3} E_p(N)\log p
 =\sum_{p\equiv2\bmod3}(c_p-1/(p-1))\log p.               \tag{5}
\]

## 4. The conditional character sum

Write \(H(M)=\sum_p\chi(p)V_p(M)\log p\). On positive integers \(q\), put \(f(p^j)=\chi(p)\log p\) for \(j\ge1\), and \(f(q)=0\) otherwise. Note carefully that the character is evaluated at the prime, not the prime power. For \(A(x)=\sum_{q\le x}f(q)\), the classical fixed-modulus prime number theorem in arithmetic progressions [4] gives
\[
 A(x)=O(x\exp(-c\sqrt{\log x}))\quad (x\ge2)
\]
with some \(c>0\): this holds for the difference of the weighted prime counts in the two reduced classes, and all higher prime powers contribute \(O(\sqrt{x}(\log(2x))^2)\) absolutely. Consequently \(\sum_q f(q)/q\) converges by partial summation: the tail integral is majorized by a constant times \(\int_Y^\infty e^{-c\sqrt{\log t}}\,dt/t\).

By Legendre's formula \(H(M)=\sum_{q\le M} f(q)\lfloor M/q\rfloor\). Put \(Y=\sqrt M\). The terms \(q\le Y\) divided by \(M\) differ from \(\sum_{q\le Y}f(q)/q\) by \(O(Y\log(2Y)/M)\). For the others, before division by \(M\), the sum is exactly
\[
 \sum_{j\le M/Y}\{A(M/j)-A(Y)\}.
\]
As \(M/j\ge Y\), this is \(O(M(1+\log M)e^{-c\sqrt{\log Y}})=o(M)\), including the subtracted terms. We have proved \(H(M)/M\to S=\sum_q f(q)/q\), without an absolute-convergence assumption on the prime terms.

For \(s>1\), compare the absolutely convergent Dirichlet series \(\sum_q f(q)q^{-s}\) with the logarithmic derivative of the Euler product for \(L(s,\chi)\). At split primes the powers agree, and at inert primes the difference is supported on even powers with coefficient \(-2\log p\). Thus
\[
 \sum_q f(q)q^{-s}
 =-L'(s,\chi)/L(s,\chi)-2\sum_{p\equiv2\bmod3}\frac{\log p}{p^{2s}-1}.
\]
Let \(s\downarrow1\). Abel continuity of the convergent series at 1 (or the preceding partial-summation bound), absolute convergence of the last sum uniformly for \(s\ge1\), and nonvanishing of \(L(1,\chi)\) give
\[
 S=-L'(1,\chi)/L(1,\chi)-2\sum_{p\equiv2\bmod3}\frac{\log p}{p^2-1}.
                                                                    \tag{6}
\]

## 5. Assembly

Summing the character decomposition of Diaz [3, Proposition 7.3, (34)-(35)], or checking prime by prime using the split identity of Section 2, gives the finite equality
\[
 \log\frac{N!_C}{\sqrt{N!(3N)!}}
 =\tfrac12(H(3N)-H(N))+\sum_{p\equiv2\bmod3}E_p(N)\log p
 +\left[\nu_3(N)-\tfrac12(V_3(N)+V_3(3N))\right]\log3.
\]
Indeed the split character coefficient is positive, the inert one negative, and the ramified one zero. After division by \(N\) the first term tends to \((3-1)S/2=S\); the last tends to \((c_3-1)\log3\). Substituting (5) and (6) proves the theorem. Finally, the absolute value of the residual coefficient is at most \(6/p^2+2/(p^2-1)\); comparison with \(\sum_{n\ge2}\log(n)/n^2\) proves the asserted absolute convergence (note that the leading asymptotic of the inert residual is \(-4/(3p^2)+8/(9p^3)+O(p^{-4})\), so the \(O(p^{-2})\) bound is sharp in order).

## References

1. M. Bhargava, P-orderings and polynomial functions on arbitrary subsets of Dedekind rings, Journal fuer die reine und angewandte Mathematik 490 (1997), 101-127.
2. Y. Fares and K. Johnson, The characteristic sequence and p-orderings of the set of d-th powers of integers, Integers 12 (2012), A25. https://math.colgate.edu/~integers/m25/m25.pdf
3. B. Diaz, Bhargava Gamma functions for determinant-admissible sets, arXiv:2607.26321v1 (2026), Section 7 (Proposition 7.3, Proposition 7.5, Conjecture 7.7). https://arxiv.org/abs/2607.26321v1
4. H. Davenport, Multiplicative Number Theory, third edition, revised by H. L. Montgomery, Springer, 2000 (the prime number theorem for arithmetic progressions).
5. M. Diaz, Asymptotics on a Class of Legendre Formulas, Amer. Math. Monthly 129 (2022), DOI 10.1080/00029890.2022.2128041, arXiv:2010.13645v4 (Theorem 2). https://arxiv.org/abs/2010.13645v4

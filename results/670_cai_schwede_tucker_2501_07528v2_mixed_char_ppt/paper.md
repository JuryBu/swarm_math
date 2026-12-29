# Two plus-pure thresholds on arithmetic surfaces

## Abstract

We compute the plus-pure thresholds of the cubic \(x^3+27\) over the 3-adic integers and the quartic \(x^4+16\) over the 2-adic integers. They are \(1/2\) and \(3/8\), respectively. Each lies strictly between the two numerical candidates proposed by Cai, Pande, Quinlan-Gallego, Schwede and Tucker. For the cubic, a relation between the first cube roots of three linear factors converts the problem into a recursion on parameter ideals. For the quartic, the four branches split into two pairs; the parity of a single coefficient controls the boundary. Both computations take place in absolute integral closures of regular local surfaces.

## 1. The questions and the criterion

Write \(R_p=\mathbb Z_p[[x]]\), \(\mathfrak m=(p,x)\), and let \(C=R_p^+\) be the integral closure of \(R_p\) in a fixed algebraic closure of its fraction field. For \(0\ne f\in\mathfrak m\) the plus-pure threshold is the supremum of the nonnegative rational \(a/b\) such that the map \(R_p\to C,\ 1\mapsto f^{a/b}\), is pure. Here \((f^{a/b})^b=f^a\), and choices differ by units. By [1, Definition 2.1 and Lemma 2.2], regularity gives the criterion
\[
 \operatorname{ppt}(R_p,f)=\sup\{s\in\mathbb Q_{\ge0}:f^s\notin\mathfrak m C\}.
\]
The nonmembership set is downward closed. The same purity condition can be tested by module splittings in **every** finite intermediate extension containing the chosen root. For a single such extension \(S\), the functional needed is an element of \(\operatorname{Hom}_{R_p}(S,R_p)\) taking the root to 1, not necessarily an unweighted field trace. For example, adjoining $s$ with $s^2=2$ to $R_2$ gives the free basis $1,s$; projection onto 1 splits the inclusion whereas the field trace of $a+bs$ is $2a$. None of the arguments below requires a Galois-closure or trace-surjectivity assertion.

**Theorem.** The exact values are
\[
 \operatorname{ppt}(R_3,x^3+27)=\tfrac12,\qquad
 \operatorname{ppt}(R_2,x^4+16)=\tfrac38 .
\]
In particular, the answer to the numerical dichotomy in [1, Question 5.2] is negative.

Benozzo, Jagathese, Pandey, Ramírez-Moreno, Schwede and Sridhar [2, Theorem 4.10 and Remark 4.11] already proved the strict lower bound \(1/3\) for the cubic. Their value \(1/3\) after replacing the base and the constant by a ramified uniformizer is for a different equation. Their Remark 4.7 gives a counterexample to a higher-dimensional analogue, not to the two-term question as stated. Likewise, Yamaguchi [3, Corollary 5.5] treats two independent variables \(x^a+y^b\) in \(\mathbb Z_p[[x,y]]\) (which does not specialize to \(y=p\) while preserving purity), and applying [3, Theorem 5.18] to \(x^4+16\in\mathbb Z_2[[x]]\) (with Frobenius lift \(\varphi(x)=x^2\) and \(\delta(x^4+16)=-16x^4-120\equiv 0\pmod 2\), giving \(s_1=1,s_2=2\)) yields only the interval \(0<\operatorname{ppt}(R_2,x^4+16)\le 1/2\), leaving the exact value \(3/8\) open.

## 2. Two elementary tools

**Parameter rectangles.** Finitely many elements of \(C\) lie in a module-finite normal local domain \(S\) over \(R_p\): take the normalization in a finite field extension, using excellence, completeness and Henselianity. Such a domain has dimension two and is Cohen–Macaulay by normality. Every system of parameters \((a,b)\) in it remains a regular sequence in every larger such domain. In particular in \(C\), for integers \(0\le i<A,0\le j<B\),
\[
 ((a^A,b^B):a^i b^j)=(a^{A-i},b^{B-j}),\qquad a^i b^j\notin(a^A,b^B).       \tag{1}
\]
Indeed in each finite normal ring one cancels a power of \(a\) modulo \(b^B\), then a power of \(b\) modulo \(a^{A-i}\). The resulting ideal is proper. Passing to the directed union is legitimate because any ideal membership uses finitely many coefficients. Fractional roots of parameters can be used the same way, by first including them in a finite ring. Thus a monomial with coefficient a unit can be detected by killing terms of larger degree in either variable in a suitable rectangle. Units below can be checked in the local ring containing the finitely many elements in use, or in the local ring \(C\).

**Taking roots.** Put \(Q=p^e\). For integral elements \(A,B\in C\),
\[
 (A+B)^{1/Q}\equiv A^{1/Q}+B^{1/Q}\pmod{p^{1/Q} C}.                       \tag{2}
\]
In fact the \(Q\)-th power of the difference is zero modulo \(p\) by Frobenius, so dividing the difference by \(p^{1/Q}\) gives an element integral over \(C\), hence in \(C\). The congruence is valid for any choices. We will also use a two-term refinement of the single-step binomial expansion in [1, Lemma 2.4(i), proof]. For rational \(0<r\le p/(p-1)\) and elements \(y,t\in C\) with \(y^Q-t^Q\in p^r C\), we have
\[
 y-t\in p^{r/Q}C.                                                          \tag{3}
\]
Substitute \(y=t+p^{r/Q}D\) and divide the equation by \(p^r\). The resulting polynomial in \(D\) is monic with integral coefficients. Indeed, indexing the expansion by the degree \(i\) of \(D\), for each \(0<i<Q\) we have \(v_p\binom{Q}{i}=e-v_p(i)=k\), using \(\binom{Q-1}{i-1}\not\equiv0\bmod p\) (expand \((1+X)^{Q-1}\) modulo \(p\)). Then \(i/Q\ge p^{-k}\), and \(r(1-i/Q)\le(p/(p-1))(1-p^{-k})\le k\). When \((y^Q-t^Q)/p^r\) is a unit and \(t\) is in the maximal ideal, \(D\) is a unit: modulo that maximal ideal the leading term of its equation equals a unit. The case \(Q=1\) is immediate.

## 3. The cubic: a repeating rectangle

Let \(p=3\), \(\rho^2=3\), and let \(\zeta\) be a primitive cube root of unity. Put \(u=x+3=t^3\). The three factors of \(f=x^3+27\) are \(u,u+c_1,u+c_2\), where \(c_i=3(\zeta^i-1)\). In the coefficient field \(v_3(c_i)=3/2\), since \((\zeta-1)^2=-3\zeta\). Also \(c_1+c_2=-9\). Thus \(d_i=c_i/\rho^3\) are units and \(d_1+d_2=-\rho\).

Using (3), choose cube roots \(t+\rho b_i\) of \(u+c_i\), and put \(U=b_1+b_2\). Expansion gives
\[
 b_i^3+\rho t b_i^2+t^2 b_i=d_i,\qquad
 U^3+t^2U=\rho V,\quad V=-1-t(b_1^2+b_2^2)+\rho b_1 b_2 U.                  \tag{4}
\]
Here \(V\) is a unit. Thus \((\rho,t)=(U^3,t)\), so \((U,t)\) is a parameter system in any finite normal local extension containing these elements. Notice that the three factors have a common residue tangent; no transversality is being assumed.

Choose \(z=t(t+\rho b_1)(t+\rho b_2)\), so \(z^3=f\). Modulo \(\mathfrak m C=(\rho^2,t^3)C\) it is \(\rho t^2 U\). By (1) and (4),
\[
 (\mathfrak m C:z)=((\rho,t):U)C=(U^2,t)C.                                 \tag{5}
\]
In this formula and below colons are taken in \(C\). In particular \(z\notin\mathfrak m C\).

For \(n\ge0\) put \(I_n=(t^{1/3^n},U^{2/3^n})C\). We claim
\[
 (I_n:z^{1/3^{n+1}})=I_{n+1},\qquad z^{2/3^{n+1}}\in I_n.                 \tag{6}
\]
To prove this put \(L=3^{n+1}\), \(T=t^{1/L}\), \(H=U^{1/L}\), and \(P=\rho^{1/L}\). Thus \(I_n=(T^3,H^6)C\), and \(P^2\) generates \(3^{1/L}C\). By (2) applied to \(\rho=V^{-1}(U^3+t^2U)\), there exist units \(v_1,v_2\) and an integral element \(d\) with
\[
 P=v_1 H^3+v_2T^2H+P^2d.
\]
As \(1-Pd\) is a unit, we have an **exact** expression \(P=E H^3+F T^2H\), with \(E\) a unit. It follows that \(TP^2\in(T^3,H^6)\): in the square the cross term acquires \(T^3\) after multiplication by \(T\).

Write \(B_i=b_i^{1/L}\). Formula (2) gives
\[
 (t+\rho b_i)^{1/L}\equiv T+P B_i\pmod{P^2},\qquad B_1+B_2\equiv H\pmod{P^2}.
\]
Multiplying the two congruences **with the prefactor \(T\)** gives, up to the immaterial unit coming from root choices,
\[
 z^{1/L}\equiv T^3+PT^2H\pmod{TP^2}.
\]
Consequently \(z^{1/L}\equiv E T^2H^4\pmod{(T^3,H^6)}\), up to a unit. The exponent pair \((2,4)\) is strictly inside the rectangle \((3,6)\), its double is outside, and its colon leaves the rectangle \((1,2)\), namely \(I_{n+1}\). This proves (6).

Set \(s_n=\sum_{i=1}^n3^{-i}\). Iterating (6) gives \((I_0:z^{s_n})=I_n\), a proper ideal; for \(n\ge1\), combining \(z^{2/3^n}\in I_{n-1}=(I_0:z^{s_{n-1}})\) from (6) with multiplication by \(z^{s_{n-1}}\) gives \(z^{s_n+3^{-n}}=z^{s_{n-1}+2/3^n}\in I_0\). By (5), the corresponding exponents \((1+s_n)/3\) and \((1+s_n+3^{-n})/3\) for \(f\) give nonmembership and membership in \(\mathfrak m C\), respectively. Both tend to \(1/2\), proving the first assertion. This computation of the supremum does not need a decision at the endpoint. Replacing \(x\) by \(-x\) and multiplying by a unit also gives the same threshold for \(x^3-27\).

## 4. The quartic: two pairs of branches

Let \(p=2\), let \(\xi\) be a primitive eighth root of unity, \(i=\xi^2\), and put \(w_j=x+2\xi i^j\) for \(j=0,1,2,3\). Their product is \(f=x^4+16\); \((2,w_0)C=(2,x)C\). Between the first two branches the normalized 2-adic valuation of the constant difference is \(3/2\), since \((i-1)^2=-2i\). Across each pair \((w_0,w_2)\) and \((w_1,w_3)\) it is 2.

Let \(Q=2^e\), \(e\ge2\), and take \(T=w_0^{1/Q}\), \(\lambda=2^{1/(2Q)}\). Formula (3) gives representatives for the four roots in the order \(0,2,1,3\) of the form
\[
 T,\quad T+\lambda^4 b,\quad T+\lambda^3 a,\quad T+\lambda^3 a+\lambda^4 c, \tag{7}
\]
where \(a\) is a unit. Indeed for the third entry the constant difference divided by \(2^{3/2}\) is a unit. The coefficient pairs \((T,\lambda)\) are parameters after adjoining constants and radicals: \((\lambda^{2Q},T^Q)=(2,w_0)\) has maximal-ideal radical in each finite normal extension. No comparison of thresholds over ramified base rings is involved.

For an integer \(m\ge1\) multiply the four expressions in (7) and raise to \(m\). Group terms by the total number \(j\) of non-\(T\) factors. The group is \(T^{4m-j}\lambda^{3j}D_j\), where
\[
 D_j\equiv \binom{2m}{j}a^j\pmod{\lambda}.                                \tag{8}
\]
Only the last two entries supply minimum-cost corrections, each equal to \(\lambda^3a\); all others add at least one further \(\lambda\). The product is \(f^{m/Q}\) up to a unit.

For \(Q=8,m=3\), the parameter rectangle for \(\mathfrak m C\) is \((T^8,\lambda^{16})\). Terms with \(j\le4\) or \(j\ge6\) vanish there. For \(j=5\), the nominal powers are \(T^7\lambda^{15}\), but \(\binom65=6\) is even. By (8) the extra \(\lambda\) kills that group too. This proves actual containment at \(3/8\); the finitely many roots and integral normalized differences used in (7) already give a finite witness.

Conversely take \(1/4\le m/Q<3/8\), and put \(J=Q/2\), \(h=4m-J\), \(k=3J\). Then \(0\le h<Q\), \(k<2Q\). The coefficient \(\binom{2m}{J}\) is odd: \(J\le 2m<Q=2J\), and in characteristic 2, \((1+X)^{2m}=(1+X^J)(1+X)^{2m-J}\). Thus \(D_J\) is a unit. Modulo \((T^{h+1},\lambda^{k+1})C\), groups with \(j<J\) vanish by their \(T\)-degree and groups with \(j>J\) by their \(\lambda\)-degree. The remaining term is a unit times \(T^h\lambda^k\) and is nonzero by (1). Since \(\mathfrak m C\) is contained in that rectangle, \(f^{m/Q}\notin\mathfrak m C\). Such dyadic exponents approach \(3/8\) from below. This proves the second assertion.

## 5. The two endpoints in the proposed dichotomy

For \(d=3\) in characteristic 3 and \(d=4\) in characteristic 2, \(y^d+x^d=(y+x)^d\). In coordinates \((x,y+x)\) the largest power of this form outside the Frobenius parameter ideal \((x^{p^e},(y+x)^{p^e})\) is \(\lfloor(p^e-1)/d\rfloor\), so its \(F\)-pure threshold is \(1/d\). The second number in [1, Question 5.2] is explicitly \(1/a+1/b=2/d\); it is the log canonical threshold of the **characteristic-zero** diagonal model (one blow-up separates the \(d\) distinct lines). It should not be interpreted as the log canonical threshold of the literal nonreduced divisor in characteristic \(p\). The comparisons are thus
\[
 \tfrac13<\tfrac12<\tfrac23,\qquad \tfrac14<\tfrac38<\tfrac12 .
\]
Either binomial on its own disproves the proposed list of values.

## References

1. H. Cai, S. Pande, E. Quinlan-Gallego, K. Schwede and K. Tucker, *Plus-pure thresholds of some cusp-like singularities in mixed characteristic*, J. Commut. Algebra **18** (2026), no. 3, 263–281. [DOI](https://doi.org/10.1216/jca.2026.18.263); [arXiv:2501.07528v2](https://arxiv.org/abs/2501.07528v2).
2. M. Benozzo, V. Jagathese, V. Pandey, P. Ramírez-Moreno, K. Schwede and P. Sridhar, *Bounds on the plus-pure thresholds of some hypersurfaces in (ramified) regular rings*, Math. Z. **313** (2026), article 32. [DOI](https://doi.org/10.1007/s00209-026-04045-0); [arXiv:2509.07217v2](https://arxiv.org/abs/2509.07217v2).
3. T. Yamaguchi, *BCM-regularity of diagonal hypersurfaces and plus-pure thresholds in mixed characteristic*, [arXiv:2605.22419v1](https://arxiv.org/abs/2605.22419v1) (2026).

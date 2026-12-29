# Smooth counterexamples to a numerical criterion for quasi-Frobenius splitting

**Abstract.** The Fermat quartic in seven variables over the field of three elements answers Question 4.11 of Garzella and Jagathese negatively: its two numerical invariants are 162 and 357, but its quasi-Frobenius-split height is infinite. There are also smooth index-one counterexamples in every prime characteristic at least eleven, with degree smaller than the characteristic. In contrast, the smooth interpretation of the proposed Corollary 4.11.1 concerning quartic threefolds in characteristics five and seven already follows from Tanaka's work combined with field descent, whereas the unrestricted literal wording (if singular geometrically integral quartic threefolds are allowed) fails in both characteristics. We also give a length-two Witt-vector witness for the exceptional Fano case of the Fermat height calculation.

## 1. A fivefold and its height

Write \(S=\mathbb F_p[x_1,\ldots,x_n]\), \(\mathfrak m=(x_1,\ldots,x_n)\), and \(\mathfrak m^{[p]}=(x_1^p,\ldots,x_n^p)\). Let
\[
 L(n,d)=\binom{n+d-1}{d}-n^2+1,\qquad
 W(n,d,p)=[t^{d(p-1)}](1+t+\cdots+t^{p-1})^n .
\]
We use the numerical hypothesis exactly as printed in [GJ, Question 4.11]. It counts potential equations; it does not assert their independence. In particular, the argument does not require interpreting \(L\) as the actual dimension of a coarse moduli space. With projectivized coefficients and finite stabilizer the parameter count after division by \(\mathrm{PGL}_n\) is instead \(\binom{n+d-1}{d}-n^2\). The strict inequalities below hold for either convention.

**Theorem 1.** The hypersurface \(X:\sum_{i=1}^7 x_i^4=0\) in \(\mathbb P^6_{\mathbb F_3}\) is smooth, geometrically integral and Fano. It satisfies \(L(7,4)=162<357=W(7,4,3)\), but is not quasi-Frobenius-split.

**Proof.** The partial derivatives are \(x_i^3\), so they have no common projective zero, even over an algebraic closure. A reducible homogeneous form of positive degree in at least three variables gives intersecting positive-degree projective components over an algebraically closed field; their intersection is singular. A repeated factor likewise gives singularities. Thus smoothness here implies geometric integrality. By adjunction \(-K_X=\mathcal O_X(3)\). The left side is \(\binom{10}{4}-49+1\). On the right a tuple with \(j\) entries equal to two has \(8-2j\) entries equal to one. Its contributions for \(j=1,2,3,4\) are seven, 105, 210 and 35.

For the height, use [KTY I, Corollary 4.19(1)]: for a hypersurface at the origin, \(f^{p-2}\in\mathfrak m^{[p]}\) implies infinite height. The graded and projective comparisons in Corollary 5.4 and Theorem 5.16(1) of the same paper apply over an \(F\)-finite field to a homogeneous regular sequence with positive-dimensional projective intersection. Hence the conclusion is about the projective variety itself. Here \(p-2=1\) and every term \(x_i^4=x_i x_i^3\) belongs to \(\mathfrak m^{[3]}\). This is an obstruction for **every** Witt length, not merely failure of ordinary Frobenius splitting. ∎

For clarity, the structural reason behind the obstruction is the following. Let \(u:F_*S\to S\) be the standard Frobenius trace, taking \(x^{p v+(p-1)\mathbf1}\) to \(x^v\) and killing the other monomials. Put \(g=f^{p-1}\). In the hypersurface criterion the initial ideal is \((g)\); the next ideal is obtained by adjoining to \((g)\) the values \(u(F_*(\Delta_1(g)z))\) for \(z\) in the preceding ideal and in the kernel of the trace [GJ, Theorem 3.1; KTY I, Theorem 4.11, Corollary 5.4]. The congruence \(\Delta_1(g)\equiv-f^{p(p-2)}\Delta_1(f)\) modulo the additive subgroup \(F(S)\) implies that all these values are multiples of \(f^{p-2}\): whenever \(u(F_*z)=0\) we have \(u(F_*(s^p z))=s\,u(F_*z)=0\) for every \(s\in S\). Consequently no ideal ever escapes \(\mathfrak m^{[p]}\) under the stated obstruction.

## 2. Counting the inequality

For a general total \(s\ge0\) the bounded composition count is
\[
 B(n,s,p)=\sum_{j=0}^{\min(n,\lfloor s/p\rfloor)}(-1)^j
 \binom nj\binom{s-jp+n-1}{n-1}.
\]
Indeed, in \((1-t^p)^n(1-t)^{-n}\) the coefficient of \(t^s\) is the displayed sum. Reflection of each part in \(p-1\) gives \(B(n,s,p)=B(n,n(p-1)-s,p)\) on the support. Thus \(W=0\) for \(d>n\), and \(W=1\) for \(d=n\). For \(n\ge3,d\ge n\), one has \(L\ge\binom{n+2}3-n^2+1=\binom n3+1\ge2\). For \(n=2\), \(L=d-2\); the sole non-Fano numerical exception is \(n=d=2\), for every prime. A smooth degree-two divisor on a projective line is not geometrically integral. For \(n=1\) the strict inequality never holds.

For each \(1\le d<n\), the inequality is an upper ray in the primes, calculable by the displayed sum. In fact, writing \(b=p-1\), a tuple in \([0,b]^n\) of sum \(db\) maps injectively to the next dilate by increasing each of its first \(d\) components by one. This misses the tuple with entries \(b+1\) in positions \(2,\ldots,d+1\) and zeros elsewhere. Growth is \(\Theta(b^{n-1})\): choose the first \(n-1\) entries independently in an interval of radius \(\epsilon b\) centered at \(db/n\); for small fixed \(\epsilon>0\) the last entry then stays in \([0,b]\). The upper bound follows from the first \(n-1\) entries alone. At \(p=2\) and \(1\le d<n\), precisely \(d\le2\) works. Here \(W=\binom nd\). For \(d=3\) the number of nonsquarefree degree-three monomials is \(n^2\); multiplication by a fixed variable embeds them in the nonsquarefree degree-\(d\) monomials for every \(d\ge3\), giving \(L\ge W+1\). The cases \(d=1,2\) follow by substitution.

For \(d=4,p=3\) the fivefold is the first counterexample in this Fermat family with increasing \(n\): the margins \(W-L\) for \(n=4,5,6,7\) are \(-19,-31,-1,195\). In fact every \(n\ge7\) works. To see this without extrapolating a finite search, use
\[
 W(n,4,3)=\sum_{j=0}^4\binom nj\binom{n-j}{8-2j}.
\]
For \(n\ge7\) this is a polynomial of degree at most eight. In the basis \(\binom{n-7}{k}\), \(0\le k\le8\), the coefficients of \(W-L\) are its forward differences at seven:
\[
 (195,645,1007,998,665,297,85,14,1).
\]
All are positive. The same gradient and height arguments still apply.

**Theorem 2.** For every prime \(p\ge11\), put \(d=(p+1)/2\), \(n=d+1\). The Fermat hypersurface of degree \(d\) in \(\mathbb P^{n-1}_{\mathbb F_p}\) is a smooth, geometrically integral index-one Fano counterexample.

**Proof.** By complementing the exponents,
\[
 W(n,d,p)=\binom{n+p-2}{n-1}>\binom{n+d-1}{n-1}>L(n,d).
\]
The first equality holds because the complementary total is \(p-1\) and its coordinate bounds are automatic. Since \(d<p\), each partial \(d x_i^{d-1}\) is nonzero on the chart \(x_i\ne0\). Adjunction gives \(-K_X=\mathcal O_X(1)\), and the same component argument gives geometric integrality. To confirm that the Fano index is strictly one (without invoking Picard–Lefschetz machinery), note that over \(\overline{\mathbb F}_p\) the hypersurface contains the projective line \([s:\alpha s:t:\alpha t:0:\cdots:0]\) where \(\alpha^d=-1\); the hyperplane class \(H\) has degree one on this line, so \(-K_X=H\) cannot be a nontrivial multiple of any Cartier divisor class. A term of \(f^{p-2}\) outside \(\mathfrak m^{[p]}\) would allocate \(p-2\) copies of the pure powers to \(n\) coordinates with at most \(\lfloor(p-1)/d\rfloor=1\) copy each. But \(n=(p+3)/2<p-2\). The height obstruction proves the result. At \(p=11\) the two sides are 876 and 8008. ∎

There are examples at fixed odd characteristic as well. Fix \(p>2\) and \(d\ge p\) prime to \(p\). Then \(f\in\mathfrak m^{[p]}\) regardless of \(n\). For \(M=d(p-1)\), the squarefree tuples alone give \(W\ge\binom nM\) for \(n\ge M\); this polynomial of degree \(M>d\) eventually exceeds \(L\). Thus increasing dimension always gives smooth counterexamples in this range.

## 3. The borderline for Fermat hypersurfaces

Let \(p>2,\ n\ge3,\ 1\le d<n\), \(p\nmid d\), and \(f=\sum x_i^d\). Set \(a=\lfloor(p-1)/d\rfloor\). The height of this smooth Fano hypersurface is
\[
 \begin{cases}
  1,&na\ge p-1,\\
  2,&na=p-2,\\
  \infty,&na<p-2.
 \end{cases}
\]
The outer cases are [GJ, §4, Lemmas 4.2–4.3 and Theorem 4.4(2)]: for \(k<p\), every multinomial coefficient of \(f^k\) is nonzero, so a surviving term modulo \(\mathfrak m^{[p]}\) exists exactly when \(na\ge k\). Use ordinary Fedder at \(k=p-1\) and the all-length obstruction at \(k=p-2\). We give the length-two argument for the remaining case, which is the Fano range of [GJ, Question 4.5].

Suppose \(na=p-2\); then \(a\ge1\) and \(d<p\). Write \(y_i=x_i^d\) and work over the integers before reduction. Put \(G=(\sum y_i)^{p-1}=\sum_m A_m y^m\), with reduction \(g=f^{p-1}\), and let \(\phi(y_i)=y_i^p\) fix integer coefficients. The mixed Witt polynomial on the monomials of \(G\) has integral numerator \(G^p-\sum_m A_m^p y^{pm}\), whereas replacing \(A_m^p\) by \(A_m\) uses \(G^p-\phi(G)=G^p-\sum_m A_m y^{pm}\). Their difference after integral division by \(p\) is supported solely on \(p\)-th power monomials, hence lies in the **additive subgroup** \(F(S)\) of \(S\) after reduction modulo \(p\) (note that we never quotient by an ideal generated by Frobenius elements). Thus
\[
 D=(G^p-\phi(G))/p\pmod p
\]
is a valid representative of \(\Delta_1(g)\) modulo the additive subgroup \(F(S)\). Whenever \(z\in\ker u\), the projection identity \(u(F_*(s^p z))=s\,u(F_*z)=0\) shows that adding any element of the additive subgroup \(F(S)\) to \(D\) leaves \(u(F_*(Dz))\) unchanged.

Set \(h_i=2a+1\) for the first three indices and \(h_i=2a\) otherwise. Then \(0\le h_i<p\) and \(\sum h_i=2p-1\). Let \(b_i\) be the least nonnegative residue of \(p-1-dh_i\) modulo \(p\). We claim that \(z=x^b g\) is in the trace kernel. For a term \(y^k\) of \(g\) to survive, \(k_i\equiv h_i\pmod p\) for every \(i\), as \(p\nmid d\). This would give \(\sum k_i\ge2p-1>p-1\). Since \(z\in(g)\), its image under the twisted trace belongs to the second Fedder ideal.

Take \(E_i=pa+h_i\), with \(\sum E_i=p^2-1\). The coefficient of \(y^E\) in \(G\phi(G)\) vanishes: the degree-\(p-1\) factor \(G\) would have to supply residues \(h_i\) of total \(2p-1\). Its coefficient in \(G^{p+1}\) is
\[
 Q=\frac{(p^2-1)!}{\prod_i E_i!},\qquad
 v_p(Q)=(p-1)-\sum_i a=1,
\]
because \(E_i<p^2\) and \(\lfloor E_i/p\rfloor=a\). Thus \(G D\) has coefficient \(Q/p\not\equiv0\pmod p\) at that monomial. Applying \(u\) to \(x^bGD\) sends it to exponents
\[
 T_i=da+\lfloor dh_i/p\rfloor.
\]
No other monomial maps to this same output. Now \(ad\le p-1\) and \(d<p\), whence \(d(2a+1)<3p\); and \(p-1-ad=a(n-d)+1\ge2\). Hence every \(T_i\le p-1\). The second ideal escapes \(\mathfrak m^{[p]}\), whereas the first does not. By [KTY I, Theorem 5.16(1)] the projective height equals two. ∎

For \((n,p)=(9,11)\) and \(d=6,7,8\), the indicated coefficients of the traces are all \(4\bmod11\). The exponent vectors are respectively \((7^9)\), \((8^9)\), and \((10^3,9^6)\), with superscripts here denoting repetition. These examples were left uncomputed after [GJ, Example 4.7]. The same height classification applies to diagonal forms with all coefficients nonzero by rescaling over the algebraic closure and using [KTY II, Corollary 2.9]. In characteristic two the smooth Fermat cases are already covered by [GJ, Lemma 4.1]: for \(n\ge3\), height one when \(d=1\), height two when \(d=3\), and infinite for odd \(d\ge5\). In characteristic two none of the non-ordinarily-split smooth Fermat examples satisfies the numerical inequality; linear hypersurfaces (\(d=1\)) do satisfy it, since \(L(n,1)=n-n^2+1<n=W(n,1,2)\) for \(n\ge3\).

## 4. Quartic threefolds: smooth theorem vs. literal singular boundary

For \(n=5,d=4\), one has \(L=46\) and \(W=\binom{p+3}{4}\); the values at \(p=5,7\) are 70 and 210. Although Question 4.11 is false, the **smooth interpretation** of its proposed Corollary 4.11.1 (which follows a moduli discussion of smooth hypersurfaces in [GJ]) already follows from Tanaka's work plus descent. In [T, Proposition 3.2(3), pp. 8–9], every smooth quartic in projective four-space over an algebraically closed field of characteristic \(p>3\) is quasi-Frobenius-split. For \(k=\mathbb F_p\), the extension to \(\bar k\) is algebraic separable and both fields are perfect, hence \(F\)-finite. The variety is of finite type, so [KTY II, Corollary 2.9] gives equality of heights before and after extension. This establishes the smooth finite-field cases directly from the literature. The ordinary splitting bound in [T, Proposition 3.2(4)] is \(p>7\), not \(p>3\); there is no claim here that every smooth quartic threefold is ordinarily Frobenius-split in characteristic five.

We emphasize that the printed wording of [GJ, Corollary 4.11.1] omits the adjective “smooth”, and one must not attribute an unrestricted statement to Tanaka. Indeed, if singular geometrically integral quartic threefolds are permitted, the literal assertion fails in both \(p=5\) and \(p=7\): consider \(X=V(x^3y-z^4)\subset\mathbb P^4_{\mathbb F_p}\). Because \(x^3y-z^4\) is linear in \(y\) and primitive over the fraction field of the remaining variables, Gauss's lemma implies geometric integrality, while \(X\) is singular along \(x=z=0\). In \(f^{p-2}\), each term has exponents \((3k,k,4(p-2-k))\) in \((x,y,z)\); avoiding \(\mathfrak m^{[p]}\) would force simultaneously \(k\le 1\) and \(k\ge 2\) at \(p=5\), and \(k\le 2\) and \(k\ge 4\) at \(p=7\). Thus \(f^{p-2}\in\mathfrak m^{[p]}\) in both characteristics, and [KTY I, Corollary 4.19(1) and Theorem 5.16(1)] (which do not require smoothness) yield infinite projective height.

## References

- **[GJ]** J. Garzella and V. Jagathese, *On F-pure thresholds and quasi-F-purity of hypersurfaces*, Nagoya Mathematical Journal **261** (2026), e67, 1–13. [Journal article](https://doi.org/10.1017/nmj.2026.10150); [arXiv version 3](https://arxiv.org/pdf/2509.06211v3).
- **[KTY I]** T. Kawakami, T. Takamatsu and S. Yoshikawa, *Fedder type criteria for quasi-F-splitting I*, [arXiv:2204.10076v3](https://arxiv.org/pdf/2204.10076v3), especially Corollary 4.19(1) and Theorem 5.16(1).
- **[KTY II]** T. Kawakami, T. Takamatsu and S. Yoshikawa, *Fedder type criteria for quasi-F-splitting II*, [arXiv:2511.17270v1](https://arxiv.org/pdf/2511.17270v1), Corollary 2.9.
- **[T]** H. Tanaka, *Frobenius splitting for Fano threefolds*, [arXiv:2609.23639v1](https://arxiv.org/pdf/2609.23639v1), Proposition 3.2.

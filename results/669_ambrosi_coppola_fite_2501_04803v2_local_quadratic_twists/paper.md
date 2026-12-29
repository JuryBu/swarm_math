# Quadratic twists over residue fields need not lift up to isogeny

## Abstract

We construct two abelian fourfolds over \(\mathbf Q(\sqrt{-2},\sqrt3)\) whose good reductions are quadratic twists up to isogeny outside a finite set, but whose base changes to the completions fail this condition at a set of primes of density \(1/2\). This answers negatively the converse asked immediately after Definition 1.3 of Ambrosi, Coppola and Fité. Dimension four is minimal by a theorem of Fité. The construction uses two geometrically nonisogenous elliptic curves: their reductions sometimes become isogenous, permitting a permutation of factors forbidden in characteristic zero.

## 1. Two notions of local twisting

For a field \(k\) and abelian varieties \(X,Y/k\), write \(X\sim_k Y\) for \(k\)-isogeny. Write \(X^\chi\) for the ordinary scalar twist by a continuous character \(\chi:G_k\to\{\pm1\}\), including the trivial character. We call \(X,Y\) quadratic twists **up to isogeny** if \(Y\sim_k X^\chi\) for some such \(\chi\). This is exactly the notion of [1, §1.2]: the cocycle class must come from the sign subgroup of \((\mathrm{End}^0 X_{\bar k})^\times\), where the superscript \(0\) means tensoring with \(\mathbf Q\). No polarization or integral isomorphism is required. In particular a \(k\)-isogenous but nonisomorphic pair does not of itself furnish a counterexample. In general, density-one potential isogeny of reductions forces geometric isogeny, not geometric isomorphism [1, §1.1; 4].

Let \(k\) be a number field, \(\kappa_v\) its residue field, and \(k_v\) its completion. The weak local condition is the condition just defined over \(\kappa_v\) for the good reductions at a density-one set of finite places. The strong condition instead uses \(k_v\), again on a density-one set. These are the definitions in the body of [1], not an everywhere-local condition. The question here concerns weak versus strong, not strong versus global.

**Theorem.** Let
\[
 K=\mathbf Q(\sqrt{-2},\sqrt3),\quad L=K(\zeta_{16}),\quad
 E_1:y^2=x^3-x,\qquad E_2:y^2=x^3+1 .
\]
Take the curves over \(K\). The group \(G=\mathrm{Gal}(L/K)\) is cyclic of order four; let \(\sigma\) send \(\zeta_{16}\) to \(\zeta_{16}^3\). Let \(W_j\) be the \(K\)-form of \(E_j^2\) defined by the cocycle sending \(\sigma\) to
\[
 R=\begin{pmatrix}0&-1\\1&0\end{pmatrix}.
\]
Put \(A=E_1^2\times W_2\), \(B=W_1\times E_2^2\). Then:

1. At every \(v\nmid6\), the reductions \(A_v,B_v\) are quadratic twists up to \(\kappa_v\)-isogeny.
2. At every \(v\nmid6\), the fourfolds are quadratic twists up to \(K_v\)-isogeny **if and only if** the Frobenius in \(G\) has order at most two. Hence the set of failures has density \(1/2\).
3. No pair in smaller dimension can satisfy the first condition and fail the strong density-one condition.

The example is geometrically reducible. It asserts nothing negative about the converse restricted to geometrically simple varieties. It is likewise distinct from the four-dimensional counterexamples of Fité [2, §6.2], Ambrosi–Coppola–Fité [1, §1.4], and Mauri [6, Remark 4.27], all of which satisfy the strong local condition over completions while failing global quadratic twisting; here minimality of dimension four attaches specifically to the weak-versus-strong implication.

## 2. Fields and descent

Write \(z=\zeta_{16}\). The three quadratic subfields of \(\mathbf Q(z)\) are \(\mathbf Q(i),\mathbf Q(\sqrt2),\mathbf Q(\sqrt{-2})\): they are contained there and exhaust the index-two subgroups of \((\mathbf Z/16)^\times\simeq C_4\times C_2\). The quadratic subfields of \(K\) are \(\mathbf Q(\sqrt{-2}),\mathbf Q(\sqrt3),\mathbf Q(\sqrt{-6})\). Thus \(K\cap\mathbf Q(z)=\mathbf Q(\sqrt{-2})\). Inside \(\mathbf Q(z)\) choose \(\sqrt{-2}=z^2+z^6\); multiplication of the exponents by 3 fixes it. The residues \(1,3,9,11\) are the four powers of 3 modulo 16. This proves the assertions about \(G\). Its unique quadratic subextension is
\[
 F=K(i)=K(\sqrt{-3}),
\]
since \(i=z^4\) is negated by \(\sigma\) and fixed by \(\sigma^2\), and \(\sqrt3\in K\).

The action of \(R\) sends \((P,Q)\) to \((-Q,P)\). It preserves the product principal polarization, has square \(-I\), and is defined over \(K\). Finite Galois descent therefore gives the indicated abelian varieties over \(K\) (one may descend the effective ample divisor \(\{0\}\times E_j + E_j\times\{0\}\), equivalently the external tensor product of the two origin line bundles, which is \(R\)-invariant). Alternatively, \(W_j\) is the Weil restriction from \(F\) of the quadratic twist of \((E_j)_F\) belonging to \(L/F\): on the two cosets the induced sign representation has matrix \(R\) in a signed basis. This also provides a construction using only the displayed curves and fields.

For any \(\ell\), on the rational Tate module of \(W_j\), a Galois element \(h\) above \(\sigma^e\) acts by \(R^e\otimes\rho_j(h)\), where \(\rho_j\) is the action on \(V_\ell E_j\). This follows by transporting the ordinary action on \(E_j^2\) through descent. Using the inverse convention replaces \(R\) by \(R^{-1}\), conjugate to \(R\) over \(\mathbf Z\). The displayed curves have good reduction outside \(2,3\), and \(L/K\) is unramified away from 2 as a base change of a cyclotomic extension. Thus all four factors have good reduction at \(v\nmid6\), by unramified descent or the good reduction criterion.

## 3. The special fiber

Fix \(v\nmid6\); put \(q=\#\kappa_v\) and write its arithmetic Frobenius as \(\sigma^e\) in \(G\). We use the Frobenius operator on the covariant Tate module and the characteristic polynomial \(\det(TI-\mathrm{Frob})\).

If \(e=0\), both matrix twists are trivial over \(K_v\). If \(e=2\), the two matrix twists are each scalar, given by the unramified sign character \(\eta\) taking Frobenius to \(-1\). Then \(A^\eta_{K_v}\simeq B_{K_v}\), since \(\eta^2=1\). In both cases the same relations hold on reduction.

Suppose \(e\) is odd. Frobenius acts by conjugation on both \(i\) and a primitive cube root of unity, hence \(q\equiv3\bmod4\) and \(q\equiv2\bmod3\). Both curves have trace zero over \(\kappa_v\). Indeed, in the quadratic-character sum for \(x^3-x\) the terms at \(x,-x\) cancel because \(-1\) is nonsquare. In the sum for \(x^3+1\), cubing permutes \(\kappa_v\), so the sum is the character sum over all of \(\kappa_v\), namely zero. Take the character value at zero to be zero. Thus either elliptic factor has characteristic polynomial \(T^2+q\).

For odd \(e\), \(R^e\) has eigenvalues \(i,-i\). If \(\alpha,\beta\) are the elliptic Frobenius eigenvalues, then \(\alpha+\beta=0,\ \alpha\beta=q\). The polynomial for \(W_j\) is
\[
 (T^2+\alpha^2)(T^2+\beta^2)=(T^2-q)^2,
\]
while that of \(E_j^2\) is \((T^2+q)^2\). Both fourfolds consequently have polynomial \((T^4-q^2)^2\). By Tate's finite-field isogeny theorem [3], their reductions are isogenous over the residue field itself. This uses the full polynomial, not only the trace. Equivalently, \(E_{1,v}\sim_{\kappa_v}E_{2,v}\) and this isogeny, repeated twice, respects the common signed permutation in the twisted factors. This proves part 1.

## 4. Why no lift exists

Over an algebraically closed field of characteristic zero the endomorphism algebra of \(E_1\) is \(D_1=\mathbf Q(i)\), and that of \(E_2\) is \(D_2=\mathbf Q(\sqrt{-3})\). Indeed their automorphisms \((x,y)\mapsto(-x,iy)\) and \((x,y)\mapsto(\zeta_3x,y)\) generate the respective fields; a characteristic-zero elliptic endomorphism algebra is either \(\mathbf Q\) or an imaginary quadratic field [5, III.9]. The fields are nonisomorphic, so there are no nonzero geometric homomorphisms between the two curves in either direction: such a map would be an isogeny and identify the algebras by conjugation. This argument applies without change over \(\overline{K_v}\). The Galois action on the entries of \(\mathrm{End}^0(E_j^2)=\operatorname{Mat}_2(D_j)\) factors through \(\mathrm{Gal}(F/K)\), by the explicit automorphisms.

Let \(e\) be odd and \(h\in G_{K_v}\) any lift of arithmetic Frobenius. Suppose there is a scalar character \(\chi:G_{K_v}\to\{\pm1\}\) and an isogeny from \(A^\chi\) to \(B\). After untwisting over \(\overline{K_v}\), a quasi-isogeny would have an invertible first block \(U:E_1^2\to E_1^2\) in \(\operatorname{Mat}_2(D_1)\), since the two geometric isotypic factors cannot mix. Apply descent for \(h^2\). It acts trivially on every entry of \(U\) because it fixes \(F\). The source has first-block cocycle \(\chi(h^2)I=I\); the target has \(R^{2e}=-I\). Hence \(U=-U\), forcing \(U=0\). This rules out every \(\chi\), including ramified ones. In fact no quadratic extension of \(K_v\) makes \(A,B\) isogenous here: its absolute Galois subgroup contains \(h^2\), so the same first-block test applies even after base change. It uses characteristic-zero geometric homomorphisms, not a supposed local analogue of Faltings' theorem deduced from a single Frobenius polynomial.

Thus precisely the two odd classes in \(C_4\) obstruct the strong condition outside the excluded finite set. Chebotarev's density theorem gives density \(2/4\). Finally Fité [2, Theorem 1.1] proves that in dimensions at most three the weak condition implies a single global quadratic twist up to isogeny, which implies the strong condition. This proves parts 2 and 3. \(\square\)

The mechanism is a change in which factors can be interchanged by an isogeny: the weak condition permits matching two special fibers whose characteristic-zero progenitors have zero geometric Hom. Enlarging the finite-field endomorphism algebra alone, without such a matching or an equally explicit descent failure, does not prove non-lifting.

## References

1. E. Ambrosi, N. Coppola and F. Fité, *Geometrically simple counterexamples to a local-global principle for quadratic twists*, Math. Z. **311**, article 64 (2025), [DOI](https://doi.org/10.1007/s00209-025-03858-9); [arXiv:2501.04803v2](https://arxiv.org/abs/2501.04803v2), §§1.1–1.5.
2. F. Fité, *On a local-global principle for quadratic twists of abelian varieties*, Math. Ann. **388**, 769–794 (2024), [DOI](https://doi.org/10.1007/s00208-022-02535-0).
3. J. Tate, *Endomorphisms of abelian varieties over finite fields*, Invent. Math. **2**, 134–144 (1966), [DOI](https://doi.org/10.1007/BF01404549).
4. C. B. Khare and M. Larsen, *Abelian varieties with isogenous reductions*, C. R. Math. **358**, 1085–1089 (2020), [DOI](https://doi.org/10.5802/crmath.129).
5. J. H. Silverman, *The Arithmetic of Elliptic Curves*, 2nd ed., Graduate Texts in Mathematics **106**, Springer (2009), [DOI](https://doi.org/10.1007/978-0-387-09494-6).
6. L. Mauri, *Automorphism groups of curves with simple Jacobians*, [arXiv:2607.20397v1](https://arxiv.org/abs/2607.20397v1) (2026), Remark 4.27.

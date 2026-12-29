# Steenrod generators for finite special orthogonal and special unitary groups

## Abstract

On the defining module, the invariant ring of the ternary special unitary group over the field of order \(q^2\) requires exactly three generators as an algebra under the field-linear Steenrod operations. Its full unitary group requires exactly two. In every dimension at least three the special unitary group needs at least three. In odd characteristic every special orthogonal group in dimension at least three requires at least three; in fact passing from the full to the special orthogonal group increases the minimum by precisely one. The derived orthogonal groups likewise require at least three. These results disprove the proposed two-generator bound for finite classical groups in its usual unrestricted sense. They do not disprove a bound restricted to the full isometry groups. As a positive comparison, we also give alternative norm-one orbit constructions and sharp two-generator lower bounds for the full ternary unitary group and the full four-dimensional orthogonal group of minus type in every characteristic (their polynomial presentations and resulting two-generator upper bounds are already contained in Kemper and Malle [9]).

## 1. Generators and indecomposables

Let \(k=\mathbb F_b\), \(V\) a finite-dimensional vector space over \(k\), and \(S=k[V]=\operatorname{Sym}(V^*)\). Write \(P^i f=[t^i]f(X+X^{[b]}t)\), where square brackets on a vector denote coordinatewise powers. These operations commute with linear substitutions over \(k\), are additive, satisfy the Cartan product formula, and increase polynomial degree by \(i(b-1)\). We use \(b=q\) for orthogonal groups and \(b=q^2\) for unitary groups. Using the smaller field in the latter substitution would in general destroy equivariance.

Throughout this paper, a relative invariant of character \(\chi\colon G\to k^\times\) means a polynomial \(f\in S\) satisfying the forward-substitution identity \(f(gX)=\chi(g)f(X)\) for all \(g\in G\). Under the standard left action \((gf)(X)=f(g^{-1}X)\), the corresponding character is \(\chi^{-1}\) (equivalently negating all unitary character exponents below), which affects neither the weight-space decompositions nor any generator degree.

For a connected graded, operation-stable subalgebra \(R\), let \(I=R_{>0}\) and put
\[
 K(R)=I/\left(I^2+\sum_{i>0}P^i(I)\right),\qquad \mu(R)=\dim_k K(R).
\]
This is the minimum number of Steenrod-algebra generators, even if inhomogeneous generators are permitted. Subtract the constant terms from any proposed generators. In the quotient both products of positive elements and all positive operations disappear, so their classes must span it. Conversely, lift a homogeneous basis; induction by degree, using products of smaller positive degrees and images from strictly smaller degrees, generates every homogeneous piece. This also shows it suffices to count the images of the individual operations, not all their composites. All invariant rings considered below are finitely generated.

Campbell, Shank and Wehlau [1, Introduction, p. 2] asked whether \(\mu(k[V]^G)\le 2\) on the defining module of every finite classical group. That introduction gives no exhaustive convention on the term; it explicitly includes the special linear groups. Our examples use standard special orthogonal and special unitary groups, not a different module for a group already treated in [1]. In particular one may take the simple group \(\mathrm{SU}_3(3)\) on its defining space over \(\mathbb F_9\). The counterexample below for \(\mathrm{SO}_3(3)\) is modular even though its matrices are signed permutation matrices.

## 2. A determinant contribution in odd characteristic

**Theorem 1.** Let \(Q\) be nonsingular on \(V=\mathbb F_q^n\), where \(q\) is odd and \(n\ge3\). Write \(G=O(Q)\), \(H=SO(Q)\), \(B=S^G\), and \(R=S^H\). Then
\[
 \mu(R)=1+\mu(B)\ge3,\qquad \mu(S^{[G,G]})\ge3 .
\]

**Proof.** For every nonsingular rational line \(L=kv\), the orthogonal reflection in \(L^\perp\) has determinant \(-1\). Choose one defining covector \(\ell_L\) of \(L^\perp\). Partition the lines by the square class of \(Q(v)\), and let \(D_0,D_1\) be the products of the covectors in the two classes. Put \(D=D_0D_1\). Each product spans a one-dimensional representation since its distinct factors are permuted up to scalar.

The character of \(D_j\) on a reflection in \(L^\perp\) is \(-1\) if \(L\) has class \(j\) and \(+1\) otherwise. Indeed a reflection acts identically modulo \(\ell_L\); when the factor occurs, remove it once and use its eigenvalue \(-1\). This argument takes place in the polynomial ring, not in the algebra of functions on rational points. By Cartan–Dieudonné [2], reflections generate \(G\), so \(D_j^2\in B\) and \(D\) has determinant character. Every determinant-relative invariant vanishes identically modulo each \(\ell_L\), since 2 is invertible. Unique factorization gives divisibility by \(D\), and the quotient is invariant. Splitting into the two eigenspaces of \(G/H\) yields \(R=B\oplus DB\).

The two factors of \(D\) are nonconstant. Indeed \(Q\) contains a hyperbolic plane: on a diagonal ternary subspace \(a x^2+b y^2+c z^2\), the sets of possible \(a x^2\) and \(-c-b y^2\) have sizes \((q+1)/2\) each, so intersect. Splitting off the hyperbolic plane, a ternary subspace now has form \(xy+cz^2\). For each \(a\ne0\) the vectors \((1,a-cz^2,z)\) give \(q\) distinct projective lines of norm \(a\). In particular \(\deg D_j\ge q\).

The invariant component of \(I_R^2\) is \(I_B^2+D^2B=I_B^2\), since \(D^2=D_0^2D_1^2\). Operations preserve characters. In the determinant component all positive-degree classes except the span of \(D\) are products modulo \(I_R^2\); no positive operation can hit this lowest degree in that character. Hence \(K(R)=K(B)\oplus k[D]\) as graded vector spaces (the last summand denotes the one-dimensional span of the class).

There are no linear \(G\)-invariants because \(-1_V\in G\). Thus \(Q\) is a nonzero element of lowest positive degree in \(B\) and survives in \(K(B)\). If \(\mu(B)=1\), then \(K(B)\) would be one-dimensional and spanned by the class of \(Q\), so all invariants would be generated from \(Q\) (even allowing an inhomogeneous single generator, by §1). On the rational isotropic line just constructed, \(Q\) and its entire positive Steenrod algebra restrict to zero, by naturality. Yet the image of \(B\) on that line cannot consist only of constants: \(S\) is finite over \(B\) (use monic orbit polynomials), so its quotient \(k[t]\) on the line is finite over the image. This proves \(\mu(B)\ge2\).

For the derived group, reflections of the same norm square class are conjugate by Witt's extension theorem. The abelianization is therefore generated by at most two involutions; the two characters of \(D_0,D_1\) show it is exactly \(C_2^2\). Let \(N=[G,G]\). Decomposing under this quotient and repeating the divisibility argument gives
\[
 S^N=B\oplus BD_0\oplus BD_1\oplus BD_0D_1 .
\]
The classes of \(D_0,D_1\) survive in their respective characters. A product in the character of \(D_0\) either includes a positive invariant times a multiple of \(D_0\), or contains the factors \(D_1\) and \(D_0D_1\); either way its degree exceeds \(\deg D_0\). The same applies to \(D_1\). Positive operations preserve characters and raise degree. Since \(\deg D_j\ge3\) there are no linear invariants of \(N\), and \(Q\) survives as well. The three characters are distinct. \(\square\)

This proves, in particular, that the special even-dimensional groups of either Witt type fail the bound in odd characteristic. For full split groups the upper bound in [1, Introduction] and [3] gives equality three for the special groups in dimension at least four. For odd \(q\) in dimension three, the full invariant ring is polynomial on degrees \(2,q+1,q(q-1)\); the second generator is obtained from \(Q\) by \(P^1\) [4, Example 6.1; 5]. Consequently the full group has minimum two and the special group minimum three.

**Example.** Take \(q=3\) and \(Q=x^2+y^2+z^2\). Precisely the signed coordinate vectors have norm one, so \(G\) is the full signed permutation group. Its polynomial invariants \(e_i\) are the elementary symmetric functions in \(x^2,y^2,z^2\). One has \(P^1e_1=2(e_1^2-2e_2)\). A determinant-relative generator is \(D=xyz(x^2-y^2)(x^2-z^2)(y^2-z^2)\). Thus \(e_1,e_3,D\) are minimal Steenrod generators of \(S^{SO_3(3)}\), in degrees \(2,6,9\). Here the two orbit products separately are \(xyz\) and the Vandermonde in the squares; the square of the former is \(e_3\). For the derived group these two products and \(e_1\) therefore suffice, and the last part of Theorem 1 proves minimality. The ordinary algebra generators and the Steenrod generators are not the same.

## 3. A unitary counterexample in every field size

**Theorem 2.** Let \(k=\mathbb F_{q^2}\) for any prime power \(q\), and equip \(V=k^3\) with the standard nonsingular Hermitian form \(H(X,w)=\sum_i X_i w_i^q\). If \(G=U(V)\) and \(H_0=SU(V)\), then
\[
 \mu(k[V]^G)=2,\qquad \mu(k[V]^{H_0})=3 .
\]
Generator degrees for \(G\) are \(q+1,q^3(q^2-1)\); for \(H_0\) add \(q^2(q^2-q+1)\).

**Remark on attribution.** For the full ternary unitary group \(G=U_3(q)\), Kemper and Malle [9, Proposition 3.3] already constructed a polynomial presentation on \(h\), \(P^q h\), and a third invariant of degree \(q^3(q^2-1)\) built from symmetric functions of isotropic powers; thus the upper bound \(\mu(k[V]^G)\le 2\) is immediate from [9, Proposition 3.3]. Below we give an alternative self-contained construction of the top-degree generator from norm-one vectors together with the sharp lower bound \(\mu(k[V]^G)=2\), which feeds directly into the special unitary calculation. While [9, Proposition 3.1] proves that \(k[V]^{SU_3(q)}\) (and higher-rank special unitary rings) are not polynomial rings, ordinary nonpolynomiality does not count Steenrod indecomposables or imply \(\mu\ge 3\).

**Proof.** Put \(h=\sum X_i^{q+1}\), \(j=\sum X_i^{q^3+1}=P^q h\). Let \(M=\{w\in V:H(w,w)=1\}\), \(e=q^3(q^2-1)\), and let \(E\) be the coefficient of \(T^{|M|-e}\) in
\[
 \prod_{w\in M}\bigl(T+H(X,w)\bigr).
\]
This is invariant. In a hyperbolic pair and a perpendicular line, write a vector as \((a,b,c)\) with norm \(ab^q+a^q b+c^{q+1}\). At a nonzero rational isotropic vector, one can take this vector to be the first member of the hyperbolic pair. For prescribed \(b\ne0\) and arbitrary \(c\), the norm equation on \(a\) is a nonzero trace equation with \(q\) solutions. Each prescribed nonzero value of \(H(X,w)\) consequently occurs \(q^3\) times. For \(b=0\) there are \(q^2(q+1)\) choices. Thus \(|M|=q^2(q^3+1)\); at this isotropic vector the polynomial becomes
\[
 T^{|M|-e}(T^{q^2-1}-1)^{q^3}.
\]
In particular \(E\) is nonzero there. This works in characteristic two also, since the quadratic field extension is separable and its trace is onto.

Over the algebraic closure, suppose \(h(v)=j(v)=0\). On the span of \(v,v^{[q^2]}\) the form \((s,t)\mapsto\sum s_i t_i^q\) vanishes: the four pairings are \(h,j,h^q,h^{q^2}\). Although conjugation on the algebraic closure is not an involution, the dimension argument still holds: the span and its coordinatewise \(q\)-th power have the same dimension and are orthogonal for the ordinary dot product. In dimension three this dimension is at most one. A nonzero solution therefore lies on a \(k\)-rational line (normalize one nonzero coordinate); the line is isotropic. By homogeneity \(E\) cuts out the origin on each such line.

We recall the degree-product argument. Homogeneous polynomials \(f_1,\dots,f_n\in S^G\) of positive degree with only the origin as common geometric zero form a homogeneous system of parameters. Over \(A=k[f_1,\dots,f_n]\), \(S\) is finite free with rank \(\prod\deg f_i\): a homogeneous system of parameters of the polynomial ring is a regular sequence and division of Hilbert series gives the rank. If this product is \(|G|\), Artin's fixed-field theorem gives \(\operatorname{Frac}A=\operatorname{Frac}(S)^G\); integrality and the normality of \(A\) then give \(A=S^G\). For \(h,j,E\) the product is \((q+1)(q^3+1)q^3(q^2-1)=|U_3(q)|\) [2]. In particular \(B=S^G=k[h,j,E]\). This gives an alternative norm-one orbit construction to Kemper and Malle [9, Proposition 3.3]; ordinary unitary invariant rings in higher dimension are treated by Chu and Jow [6]. Because \(h\) has strictly smallest positive degree \(q+1\) among the polynomial generators \(h,j,E\), it defines a nonzero class of lowest positive degree in \(K(B)\). Consequently, if \(\mu(B)=1\), then \(K(B)\) would be spanned by the class of \(h\), forcing every invariant (even from an inhomogeneous single generator, by §1) to lie in the Steenrod subalgebra generated by \(h\); restricting to a rational isotropic line where \(h\) vanishes contradicts the finiteness of \(k[t]\) over the image of \(B\), proving \(\mu(B)=2\).

For each anisotropic rational line \(L=kw\) choose a defining linear form of its perpendicular plane and take their product \(D\). Every such line has exactly \(q+1\) unit vectors, since the norm on \(k^\times\) is onto. Hence \(d=\deg D=|M|/(q+1)=q^2(q^2-q+1)\). We claim \(D(gX)=\det(g)D(X)\) in our forward-substitution convention. The scalar character of \(D\) is trivial on unipotents. On an isometry acting by \(\lambda\) on one nonsingular line and fixing its perpendicular, the corresponding factor of \(D\) has eigenvalue \(\lambda\), and after removing it the residual polynomial is nonzero modulo that factor and fixed there. The character thus agrees with the determinant.

For completeness these tests generate the group. To take a unit vector \(u\) to another \(v\), first choose a norm-one scalar \(c\) such that \(H(u,u-cv)\ne0\); at most one scalar is excluded. Write \(w=u-cv\). The transformation
\[
 s(z)=z-\frac{H(z,w)}{H(u,w)}w
\]
is an isometry taking \(u\) to \(cv\): in the expansion of \(H(s(z),s(t))\) use \(H(w,w)=H(u,w)+H(w,u)\). If \(w\) is singular this map is unipotent; otherwise it is one of the line isometries above. A scalar isometry on \(kv\) then takes \(cv\) to \(v\). Induct on the dimension of its nondegenerate perpendicular complement, extending each transformation by the identity.

The determinant quotient is cyclic of order \(q+1\), split over \(k\) and of order prime to its characteristic. In the forward-substitution eigenspace for \(\det^a\), \(0\le a\le q\) (or \(\det^{-a}\) under the left action, which leaves the decomposition and degrees unchanged), every polynomial is divisible by the \(a\)-th power of each factor of \(D\). In fact one may expand in the normal variable for that line: a primitive norm-one scalar fixes the other variables, so all occurring exponents are \(a\bmod(q+1)\). Division by \(D^a\) gives an invariant. Consequently
\[
 R=S^{H_0}=\bigoplus_{a=0}^{q} B D^a .
\]
Products of nontrivial opposite characters contribute to the invariant part of \(I_R^2\) only multiples of \(D^{q+1}\). Its degree \(q^2(q^3+1)\) exceeds every one of the degrees \(q+1,q^3+1,q^3(q^2-1)\) of the polynomial generators of \(B\). Hence it is already in \(I_B^2\). The only new Steenrod indecomposable is \(D\): all higher \(D^a\) are products, and the class \(D\) cannot be hit by a positive operation of its character or by a positive product (inspect character exponents). This gives \(K(R)=K(B)\oplus k[D]\) as vector spaces and proves the assertion. \(\square\)

For \(q=2\) the three degrees are \(3,12,24\); for \(q=3\) they are \(4,63,216\). This construction uses the natural three-dimensional Hermitian module, not a projective action on points or a restriction of scalars to dimension six.

**Corollary.** For all \(n\ge3\) and all prime powers \(q\), the natural \(\mathrm{SU}_n(q)\) requires at least three Steenrod generators.

**Proof.** The unit-vector reduction, the character calculation for the product \(D\) of anisotropic polar linear forms, and the decomposition \(R=\bigoplus_{a=0}^{q}BD^a\) in the proof of Theorem 2 were dimension-independent. In \(B\) the central norm-one scalars force every positive homogeneous degree to be a multiple of \(q+1\). Thus the defining Hermitian form \(h\), of degree \(q+1\), survives in the invariant character of \(K(R)\): mixtures of opposite nontrivial characters can only add multiples of \(D^{q+1}\), whose degree is greater since there are at least the \(n\) coordinate anisotropic lines. And \(D\) survives in determinant character as before.

There is a rational isotropic line, for the norm on the quadratic extension is onto. In an adapted hyperbolic splitting its perpendicular contains a nonsingular rational vector, since the residual nondegenerate Hermitian space has dimension \(n-2\ge1\). Thus one of the linear factors of \(D\) vanishes on the line. Both \(h\) and \(D\) restrict to zero, whereas \(k[t]\) on the line is finite over the image of \(R\). Hence the two surviving classes cannot span \(K(R)\), by the homogeneous lifting argument in §1. \(\square\)

## 4. A full orthogonal comparison

**Theorem 3.** If \(G=O^-_4(q)\) on its natural space over \(k=\mathbb F_q\), then \(\mu(k[V]^G)=2\) for every prime power \(q\).

**Remark on attribution.** Polynomial generators for the full four-dimensional minus orthogonal group \(O^-_4(q)\), with the two higher polar forms obtained by the same Steenrod operations \(P^1\) and \(P^q\) from \(Q\), were already established in Kemper and Malle [9, Proposition 4.1 (odd \(q\)) and Proposition 4.3 (even \(q\), where the final case denotes the full form stabilizer rather than the Dickson-invariant kernel)]. Thus the upper bound \(\mu(k[V]^{O^-_4(q)})\le 2\) follows directly from [9]. Their top-degree generator uses symmetric functions of isotropic powers; below we present a uniform alternative construction using norm-one vectors together with the sharp lower bound \(\mu=2\).

**Proof.** Write \(B_Q\) for the polar form and \(Q\) for the given quadratic form. Put \(\xi_i=B_Q(X,X^{[q^i]})\) for \(i=1,2\). The coefficient rule gives \(P^1 Q=\xi_1\) and \(P^q\xi_1=\xi_2\). Let \(e=q^2(q-1)\) and let \(E\) be the degree-\(e\) coefficient of \(\prod_{Q(w)=1}(T+B_Q(X,w))\), indexed by its polynomial degree in \(X\). A rational isotropic vector extends to a hyperbolic pair. In coordinates \(Q(a,b,z)=ab+Q_0(z)\) with \(z\in k^2\), fixing \(b\ne0\) and \(z\) uniquely determines \(a\) on this orbit. Thus each nonzero value of \(B_Q(X,w)\) occurs \(q^2\) times there. The coefficient \(E\) is nonzero, as the specialization is a power of \(T\) times \((T^{q-1}-1)^{q^2}\).

At a geometric common zero of \(Q,\xi_1,\xi_2\), the span of \(v,v^{[q]},v^{[q^2]}\) is totally singular. All three norms vanish and all three pairings vanish, also in characteristic two. Its dimension is at most two. If \(v,v^{[q]}\) are independent, their plane equals the span of \(v^{[q]},v^{[q^2]}\) and descends to \(k\) (its unique reduced row echelon basis is Frobenius-fixed). This contradicts rational Witt index one. Otherwise a nonzero \(v\) lies on a rational isotropic line. The four indicated invariants therefore form parameters. Their degree product \(2(q+1)(q^2+1)q^2(q-1)=|O^-_4(q)|\) [2] proves that they generate the polynomial invariant ring. Since \(Q\) has strictly smallest positive degree \(2\) among the polynomial generators \(Q,\xi_1,\xi_2,E\), it defines a nonzero class of lowest positive degree in \(K(S^G)\). If \(\mu(S^G)=1\), then \(K(S^G)\) would be spanned by the class of \(Q\), forcing every invariant (even from an inhomogeneous single seed, by §1) to lie in the Steenrod subalgebra generated by \(Q\); restricting to a rational isotropic line where \(Q\) vanishes contradicts the finiteness of \(k[t]\) over the image of \(S^G\), proving \(\mu(S^G)=2\). \(\square\)

For contrast, \(O^+_4(2)\) also has minimum two, in degrees 2 and 4. Realize its space as the orthogonal sum of two anisotropic binary planes. The wreath product of their isometry groups with the plane interchange is the full group by its order \(6^2\cdot2=72\). Each binary plane has Dickson invariants \(a=x^2+xy+y^2,\ b=x^2y+xy^2\), with \(Sq^1a=b\), and write \(c,d\) for their counterparts in the second plane. The interchange invariants are generated by \(a+c,b+d,ac,bd,ad+bc\). Indeed the fixed monomials are products of \(ac,bd\). In any two-term orbit sum first extract common powers of these; then reduce the exponents in each pair using the monic quadratics with roots \(a,c\) and \(b,d\). The residual orbit sums are generated by the five displayed expressions, since \(ab+cd=(a+c)(b+d)+(ad+bc)\). Now \(Sq^1(ac)=ad+bc\) and \(Sq^2(ac)=ac(a+c)+bd\), so the seeds \(a+c,ac\) suffice. In degree four \(ac\) is not a multiple of \((a+c)^2\); \(Sq^1(b+d)=0\) and \(Sq^2(a+c)=(a+c)^2\), so both seeds are necessary.

This alternative norm-one construction is compatible with Kemper and Malle [9] and with the earlier four-dimensional invariant calculations and conjectural presentations [7,8]; it does not identify the last generator with a particular normalized Dickson root. None of these arguments classifies the Steenrod generators of all full classical isometry groups, nor is such a classification needed for the counterexample.

## References

1. H. E. A. Campbell, R. J. Shank and D. L. Wehlau, *Invariants of the finite orthogonal groups in odd dimension and even characteristic*, arXiv:2507.18579v1 (2025), §§1–2, 8; J. Lond. Math. Soc. (2) **113** (2026), no. 6, e70597. DOI: 10.1112/jlms.70597.
2. D. E. Taylor, *The Geometry of the Classical Groups*, Sigma Series in Pure Mathematics 9, Heldermann, 1992. See the chapters on unitary and orthogonal groups (orders, reflections, Witt extension).
3. H. E. A. Campbell, R. J. Shank and D. L. Wehlau, *Invariants of finite orthogonal groups of plus type in odd characteristic*, Proc. Lond. Math. Soc. **132** (2026), no. 5, e70153. DOI: 10.1112/plms.70153.
4. Y. Chen, R. J. Shank and D. L. Wehlau, *Modular invariants of finite gluing groups*, J. Algebra **566** (2021), 405–434, Example 6.1. DOI: 10.1016/j.jalgebra.2020.08.034. [Author manuscript](https://kar.kent.ac.uk/82909/1/gluing_2020.pdf).
5. L. Smith, *The ring of invariants of \(O(3,\mathbb F_q)\)*, Finite Fields Appl. **5** (1999), 96–101. DOI: 10.1006/ffta.1998.0230.
6. H. Chu and S.-Y. Jow, *Polynomial invariants of finite unitary groups*, J. Algebra **302** (2006), 686–719. DOI: 10.1016/j.jalgebra.2006.04.002.
7. H. Chu, *Polynomial invariants of four-dimensional orthogonal groups*, Comm. Algebra **29** (2001), 1153–1164. DOI: 10.1081/AGB-100001673.
8. S. Barnes, *Aspects of the Ring of Invariants of the Orthogonal Group over Finite Fields in Odd Characteristic*, Ph.D. thesis, University of Glasgow (2008), §8.1, Conjecture 8.2. [Thesis](https://theses.gla.ac.uk/300/1/2008barnesphd.pdf.pdf).
9. G. Kemper and G. Malle, *The finite irreducible linear groups with polynomial ring of invariants*, Transform. Groups **2** (1997), 57–89. DOI: 10.1007/BF01234631.

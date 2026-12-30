# A discriminant test for strongly non-self-polar triangles of involutions

## Abstract

Let \(q\) be an odd prime power. With the side sets of Tranchida's Question 6.1 (arXiv version), a strongly non-self-polar triangle generating \(\mathrm{PSL}_2(q)\) exists if and only if \(q\ne3\). One can require in addition that no group automorphism induce a nonidentity permutation of its vertices if and only if \(q\notin\{3,5,7\}\). We give matrices over the ground field. The construction uses two different square classes: one realizes a Gram matrix; the other obstructs a rational fixed point of a projectivity between three lines. It also accounts for the central involution of an even dihedral rotation subgroup, whose center need not lie on the line. A finite exact criterion, without genericity assumptions, tests any proposed triangle. The symmetry-free construction does not prescribe an order-three field orbit.

## 1. The question and the matrix model

Write \(k=\mathbb F_q\), \(q=p^f\), with \(p\) odd, \(L=\mathrm{PSL}_2(k)\), and \(V=\mathfrak{sl}_2(k)\). Give \(V\) the nonsingular pairing \((U,V')=\operatorname{tr}(UV')\). Its isotropic conic in \(\mathbb P(V)\) consists of the nilpotent lines, since \(U^2=-\det(U)I\). Conjugation preserves this conic. The point of the plane corresponding to a projective involution is precisely the line of a traceless representative \(U\): conjugation fixes that line and negates its orthogonal complement since \(UV'+V'U=(U,V')I\). Thus the axis is its polar. The involution lies in \(L\) iff the determinant is a square; in that case choose either of the lifts of determinant one. Denote three such lifts by \(A,B,C\) and put
\[
x=(A,B),\quad y=(B,C),\quad z=(C,A),\qquad
g=4-x^2-y^2-z^2-xyz.
\]
The Gram matrix \(M\) has diagonal \(-2\) and off-diagonal \(x,y,z\); its determinant is \(-2g\). In the basis \(\operatorname{diag}(1,-1),E_{12},E_{21}\) the ambient determinant is \(-2\). Hence a given triple is a triangle (its centers are not collinear) iff \(g\ne0\); for an actual triangle \(g\) is a nonzero square.

Here and below the three side sets are the centers of **all involutions** in the three two-generator subgroups. The original question asks for no self-polar triple with one vertex in each of those sets. This does not require that the three generators generate \(L\); we impose this as a strengthening. It is not the assertion that no automorphism exchanges generators. Indeed a self-polar transversal is three pairwise orthogonal anisotropic lines, or equivalently the three nonidentity elements of a Klein four-group assigned to distinct sides. Distinct commuting involutions have anticommuting lifts and their product is the unique third orthogonal line. To see the necessity of anticommutation, commuting lifts in the centralizer algebra \(k[U]\) have proportional traceless parts. Conversely projective commutation is commutation or anticommutation of the determinant-one lifts. In the latter case the trace of the product is zero.

As a useful boundary check, a commuting original pair can never certify this literal side condition: its two members may be taken on the two sides through the third generator, and their product on their common side. Thus the regular-polyhedron existence theorem for string generating sets is not a shortcut to this problem.

We work with the definitions in §3 (where the projective center of an involution \(g\) is denoted \(C(g)\)) and Question 6.1 of [1, preprint]; we handle all side-set involutions directly from the definition without relying on the preprint's outside-\(\mathrm{PSL}_2\) parity argument in Proposition 4.4. Its following question asks for a Frobenius orbit of length three with no type transposition, a different restriction. Even characteristic is not part of the definition here: the trace form on \(\mathfrak{sl}_2\) then has a radical, and the \(q^2-1\) nonidentity involutions cannot correspond bijectively to the \(q^2\) off-conic points. They lift to nonidentity unipotents of determinant one and trace zero. One may still test a transversal Klein group in an abstract finite group, but it is not the odd-characteristic polarity.

## 2. An exact test for any triangle

For each cyclic ordered pair \((U,V')\), set \(t=(U,V')\) and let \(n\) be the projective order of \(UV'\). Form \(F_0=0,F_1=1,F_{j+1}=tF_j-F_{j-1}\). The side consists exactly of the following lines:
\[
 [F_{j+1}U+F_j V']\quad(0\le j<n),
 \qquad [(UV'-V'U)/2]\quad\text{also if }2\mid n.
\]
Indeed the two involutions generate a dihedral group. Its reflections are \([(UV')^j U]\); Cayley–Hamilton gives the displayed formula, first for \(j=0,1\) and then recursively. The only other possible involution is the rotation \([(UV')^{n/2}]\). Its lift has trace zero and belongs to \(k[UV']\), whose traceless line is spanned by \(UV'-tI/2\); this equals the displayed commutator half. The side plane is nonsingular when \(n\) is even: \(t^2=4\) for distinct involutions would give a nontrivial unipotent projective product of odd order \(p\). Thus the added line is also the unique orthogonal complement of the side plane.

An exact trace test is now to form these lists in the coordinate basis \(A,B,C\) and ask whether a triple of listed vectors has all three mutual products zero for \(M\). Return strongly non-self-polar precisely when none does. The extra vector can be computed as the kernel of the two rows for the pair. For \(t^2\ne4\), \(n\) is the least positive integer with \(F_n=0\): \((UV')^n=F_n UV'-F_{n-1}I\) and \(UV'\) is nonscalar. Equivalently, for an eigenvalue \(\lambda\) of the lift, \(n\) is the order of \(\lambda^2\); it divides \((q-1)/2\) or \((q+1)/2\) according as the two eigenlines split or not. For \(t^2=4\), \(n=p\). Thus this test needs just the signed traces and finite-field arithmetic, also in tangent or commuting cases. It is invariant under independent lift signs. If generation is required for arbitrary input, simultaneously compute the generated group of three linear maps
\[
v\longmapsto 2(e_i,v)e_i/(e_i,e_i)-v
\]
in the Gram basis. They are the adjoint actions of the generators, with no projective kernel on \(L\). Closure has size \(q(q^2-1)/2\) exactly for a generating triple.

For a triangle generating \(L\), its possible permutations induced by group automorphisms can likewise be read exactly. A permutation is allowed iff its Gram matrix is a simultaneous field conjugate of \(M\), up to multiplying its \(i\)-th row and column by an independent sign \(\epsilon_i\). Necessity follows from \(\operatorname{Aut}(L)=\mathrm P\Gamma\mathrm L_2(q)\) for odd \(q>3\) [2, Appendix A]. Conversely the indicated basis map after field conjugation is an isometry; changing all signs together makes the determinant of its linear part equal to \(+1\). Such an isometry comes from conjugation by \(\mathrm{PGL}_2(k)\). One elementary justification: the induced action on the smooth conic is an automorphism of its parametrizing projective line, hence is in \(\mathrm{PGL}_2(k)\). The latter group's action on the nilpotent conic by conjugation is its ordinary action on the kernel lines in \(k^2\). Agreement on the conic gives agreement projectively on the plane (already four conic points form a frame); determinants and isometry then remove the scalar. For a regular coset hypertope, a type-permuting correlation can be made base-chamber-preserving by composing with the type-preserving regular group. It then permutes the distinguished chamber-adjacency involutions; conversely such a permutation induces a correlation on the cosets. This explains the symmetry test without identifying it with polarity.

## 3. A parameter sieve without side enumeration

Define
\[
\begin{split}
D={}&(x-y-z-2)(x-y+z+2)(x+y-z+2)(x+y+z-2),\\
m_1={}&xy+2z,\qquad m_2=yz+2x,\qquad m_3=zx+2y.
\end{split}
\]

**Obstruction lemma.** Suppose \(g\) is a nonzero square, \(xyz\,m_1m_2m_3\ne0\), no trace is \(\pm2\), and \(D\) is a nonsquare. Every realization is strongly non-self-polar.

**Proof.** First enlarge the reflections on each side to its entire projective line. From \(X\in AB\) the unique perpendicular point on \(BC\) is obtained, in the two indicated ordered side bases, by the matrix
\[
T(x,y,z)=\begin{pmatrix}-z&-y\\x&-2\end{pmatrix}.
\]
The mixed pairing between the bases is \(\left(\begin{smallmatrix}x&z\\-2&y\end{smallmatrix}\right)\); taking a perpendicular gives the displayed matrix. Its determinant is \(xy+2z\). The other two maps are its cyclic analogues, hence all are invertible. A mutually perpendicular transversal on the three lines must give a rational fixed point of \(S=T(z,x,y)T(y,z,x)T(x,y,z)\). Multiplication gives
\[
\operatorname{tr}S=-2g,\quad \det S=m_1m_2m_3,\quad
(\operatorname{tr} S)^2-4\det S=4D.
\]
There is no rational eigenline. Finally, include the possible extra rotational centers. Two side poles cannot be perpendicular: their pairing, up to nonzero factors, is an off-diagonal entry of \(M^{-1}\); its numerator is one of the three \(m_i\). If precisely the pole of \(AB\) is used, each of the other two points must belong to \(AB\); intersecting with \(BC,CA\) forces them to be \(B,A\). They are not perpendicular since \(x\ne0\). The cyclic cases are the same. This proves the lemma. ∎

**Explicit realization.** Suppose \(g=s^2\ne0\) and \(x^2\ne4\). Choose \(a,b\in k\) with \(a^2+b(b+x)=-1\). This is always possible: it is the equation \((2a)^2+(2b+x)^2=x^2-4\), and every nonzero element is a sum of two squares (the two translates of the set of squares, including zero, both have size \((q+1)/2\)). Take
\[
 A=\begin{pmatrix}a&b\\ b+x&-a\end{pmatrix},\
 B=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\
 K=AB-xI/2,\quad
 C=\frac{-(2z+xy)A-(xz+2y)B+2sK}{4-x^2}.
\]
Then \(\operatorname{tr}(AB)=x,\operatorname{tr}(BC)=y,\operatorname{tr}(CA)=z\). Indeed \(K\) is perpendicular to \(A,B\) and \((K,K)=(x^2-4)/2\). The coordinates given along \(A,B\) solve the two pairing equations. The determinant of the Gram matrix of \(A,B,K\) is \(-(4-x^2)^2/2\); the prescribed coefficient of \(K\) changes it to \(-2g\). Since the pair minor is nonzero, this forces \((C,C)=-2\) and hence \(\det C=1\). All three determinants are one and the centers are independent.

**Generation and asymmetry lemma.** Add the following restrictions to the obstruction lemma:
* \(x^2\) has degree \(f\) over the prime field and \(x^2\notin\{0,1,2\}\), \(x^4-3x^2+1\ne0\);
* the Frobenius orbits of \(x^2,y^2,z^2\) are pairwise disjoint.

Then the constructed involutions generate \(L\), and only the identity permutation is induced on them.

**Proof.** The order of the product with trace \(x\) exceeds five. Indeed a semisimple eigenvalue ratio of order \(2,3,4,5\) respectively forces \(x=0\), \(x^2=1\), \(x^2=2\), or \(x^4-3x^2+1=0\), from \(x^2=2+\lambda^2+\lambda^{-2}\). Order one or an inseparable characteristic polynomial was excluded by \(x\ne\pm2\). In Dickson's classification [2, Theorem A.1], this rules out the exceptional groups \(A_4,S_4,A_5\). A point stabilizer would simultaneously triangularize the lifts, contradicting independence in the three-dimensional traceless space. In a torus normalizer, either one of our involutions is in the torus, in which case it centralizes the other two projectively, contrary to nonzero mutual traces, or all three interchange the eigenlines and hence are off-diagonal in the same basis over the algebraic closure, again contradicting independence. For a subfield subgroup isomorphic to \(\mathrm{PSL}_2(k_0)\) or \(\mathrm{PGL}_2(k_0)\) with proper subfield \(k_0=\mathbb F_r\subsetneq k\), the semisimple element \(AB\) has projective order \(n\) coprime to \(p\), hence lies in a split or nonsplit torus of that subgroup, forcing \(n\mid(r-1)\) or \(n\mid(r+1)\). For its eigenvalue ratio \(h\) in \(\bar k\), this gives \(h^r=h\) or \(h^{-1}\), so \(x^2=2+h+h^{-1}\) is fixed by the \(r\)-th power Frobenius and thus lies in \(k_0\), contradicting \([\mathbb F_p(x^2):\mathbb F_p]=f\). (This directly excludes even-index \(\mathrm{PGL}_2(k_0)\) subfield subgroups by isomorphism type alone, without assuming projective conjugacy to a standard matrix embedding.) This exhausts the list. The squared edge traces of any permuted generating set must be simultaneous field conjugates of the old squared traces; disjoint orbits force each edge, hence each vertex, fixed. ∎

## 4. Existence of sieve parameters

We prove existence for all odd \(q\ge400\). Search for \(x\) first. Elements \(x\) with \(x^2\) in any proper subfield number at most \(2\sum_{i=1}^{\lfloor f/2\rfloor}p^i\le3\sqrt q\). The exceptional trace restrictions, including \(x=0,\pm2\), exclude at most eleven further values. Choose any remaining \(x\); choose \(y\notin\{0,\pm2\}\) outside the at most \(2f\) signed field conjugates of \(x\).

View \(g,D\) as polynomials in \(z\). The first is squarefree quadratic, with discriminant \((x^2-4)(y^2-4)\). The second is squarefree quartic: its four roots are \(x-y-2,-x+y-2,x+y+2,2-x-y\), distinct by \(x\ne\pm y,\ x,y\ne\pm2\). They are not roots of \(g\). Substitution at the four roots gives respectively
\[
-(x-2)(x-y)(y+2),\ (x+2)(x-y)(y-2),\
-(x+2)(x+y)(y+2),\ (x-2)(x+y)(y-2).
\]
With \(\chi(0)=0\) for the quadratic character, sum \((1+\chi(g))(1-\chi(D))/4\) over \(z\). The quadratic sum has absolute value one (complete the square; the identity \(\sum_u\chi(u^2-h)=-1\) for \(h\ne0\) counts the solutions of \((u-v)(u+v)=h\)). Because \(D\) and \(gD\) have respectively \(4\) and \(6\) distinct roots in \(\bar k\) (neither being a scalar multiple of a square), the multiplicative Weil bound [3, Ch. 5, Th. 5.41] bounds the two remaining sums in absolute value by \(3\sqrt q\) and \(5\sqrt q\). Remove up to six polynomial roots, \(z=0,\pm2\), up to three zeros of the \(m_i\), and up to \(4f\) signed field conjugates of \(x,y\). At least
\[
(q-1-8\sqrt q)/4-12-4f
\]
values remain. This is positive: \(f\le\log_3 q\le\sqrt q/3\) for \(q\ge400\), as follows at 400 and by differentiating; the resulting quadratic lower bound is positive and increasing for \(\sqrt q\ge20\). This proves the assertion constructively: enumerate \(x,y,z\) in any fixed field order, check the stated scalar tests and use the realization formula above. Square classes may be tested by Euler's criterion.

## 5. The finite range and the exceptions

For reproducibility the following compressed certificate covers **every** odd prime power \(13\le q<400\). For the prime \(13\) take \((x,y,z)=(5,1,6)\). For all other primes, \(x=3,y=1\); the left column gives \(z\).

| (z) | Primes |
|---:|---|
| 4 | 19, 23, 37, 43, 61, 67, 71, 89, 109, 137, 167, 181, 257, 277, 281, 307, 311, 331, 353, 397 |
| 5 | 31, 41, 53, 107, 127, 193, 229, 233, 251, 271, 373 |
| 7 | 47, 149, 157, 197, 199, 239, 263, 313, 347, 359, 367 |
| 8 | 79, 97, 163, 179, 293, 317, 337, 349, 383 |
| 9 | 113, 139, 191, 223, 227, 283, 389 |
| 10 | 29, 83, 173 |
| 11 | 211, 379 |
| 12 | 17, 101, 151 |
| 13 | 59, 131, 241, 269 |
| 14 | 73 |
| 18 | 103 |

For nonprime \(q=p^f\), entries are base-\(p\) coefficient encodings (least significant digit is the constant term). The modulus is \(T^f+\sum d_i T^i\) with the lower coefficients listed in increasing order.

| \(q\) | \((d_i)\) | \((x,y,z)\) |
|---:|---|---|
|25|2,0|6,1,7|
|27|1,2,0|3,9,10|
|49|1,0|8,1,3|
|81|2,1,0,0|3,4,19|
|121|1,0|12,1,11|
|125|1,1,0|5,1,6|
|169|2,0|14,1,3|
|243|1,2,0,0,0|3,4,15|
|289|3,0|18,1,10|
|343|2,0,0|7,1,4|
|361|1,0|20,1,8|

The entries can be checked without generating any matrix group: compute \(g,D,m_i\), test \(g^{(q-1)/2}=1,\ D^{(q-1)/2}=-1\), and the exclusions in the two lemmas. Orbit tests are repeated \(p\)-th powers, stopping on return. The displayed moduli can be checked by trial division by monic polynomials through degree \(\lfloor f/2\rfloor\).

For \(q=5,7,9,11\) the following **projective** matrices work; within a matrix entries are ordered by rows. In order nine use \(T^2+1\) over \(\mathbb F_3\) and the same coefficient encoding.

| \(q\) | \(A;\ B;\ C\) | orders \(AB,BC,CA\) | induced permutation group order |
|---:|---|---|---:|
|5| \((1,0,0,4);(1,0,1,4);(1,1,3,4)\) | 5,3,3 | 2 |
|7| \((1,1,2,6);(1,1,4,6);(1,2,6,6)\) | 3,4,3 | 2 |
|9| \((1,0,0,2);(1,0,1,2);(1,3,5,2)\) | 3,4,5 | 1 |
|11| \((1,1,1,10);(1,1,5,10);(1,3,3,10)\) | 5,6,3 | 1 |

Here are small, independent enumeration instructions for both the witnesses and the impossibility statement at five and seven. Normalize each nonzero matrix by its first nonzero entry. Enumerate all normalized nonsingular matrices with square determinant; this is \(L\). Extract the nonscalar traceless ones, a set \(I\). Fix the first displayed \(A\), as all of \(I\) is conjugate under \(\mathrm{PGL}_2\): scaling to determinant one gives the same nonscalar rational canonical form. For each unordered pair \(B,C\) of the other involutions perform the following finite loops:
1. Reject dependent triples. Starting at the identity close under right multiplication by \(A,B,C\) with normalization after each step. Require closure of size \(q(q^2-1)/2\).
2. Similarly close each pair, retain the trace-zero nonidentity elements, and call the resulting sets \(U,V,W\) in cyclic order. Reject if \(uv\in W\) for some \(u\in U,v\in V\); this is equivalent to a transversal Klein group.
3. For each permutation of \(A,B,C\) test the signed Gram rule of §2 or simply compare with all invertible conjugating matrices and field powers.

At five the histogram of accepted pairs by permutation group order is \(\{2:24\}\); at seven it is \(\{2:48,6:8\}\). An order-two subgroup of \(S_3\) contains a transposition, as does \(S_3\) itself. As a cross-check, taking the quotient of unordered triples by the whole semilinear group gives histograms \(\{2:2\}\) and \(\{2:2,6:1\}\), respectively. In order three \(L=A_4\); its three involutions are the nonidentity elements of one Klein group. They do not give a strongly non-self-polar triangle, even if one drops generation. This completes the existence and exception claims of the abstract.

The sieve uses three distinct Frobenius orbits on edges. Consequently it expressly forbids the triality sought in the neighboring question; failing to solve that separate problem by this construction is not a failure of the polarity test. Nor does the existence proof assert a density for successful choices.

## References

1. P. Tranchida, *Triples of involutions in PGL(2,q) and their incidence geometries*, Innovations in Incidence Geometry **22** (2025), 25–46, [DOI](https://doi.org/10.2140/iig.2025.22.25); definitions and question numbering as in [arXiv:2411.10299v1](https://arxiv.org/abs/2411.10299v1).
2. R. M. Guralnick and M. E. Zieve, *Polynomials with PSL(2) monodromy*, Annals of Mathematics **172** (2010), no. 2, 1315–1359, Appendix A, [DOI](https://doi.org/10.4007/annals.2010.172.1315).
3. R. Lidl and H. Niederreiter, *Finite Fields*, second ed., Encyclopedia of Mathematics and its Applications **20**, Cambridge University Press, 1997 (publisher/Crossref release metadata 1996), Chapter 5, Theorem 5.41, [DOI](https://doi.org/10.1017/CBO9780511525926).
4. M. Conder, P. Potočnik and J. Širáň, *Regular hypermaps over projective linear groups*, Journal of the Australian Mathematical Society **85** (2008), no. 2, 155–175, [DOI](https://doi.org/10.1017/S1446788708000827). This work studies generating triples and their orders; a transversal Klein obstruction is an additional test.
